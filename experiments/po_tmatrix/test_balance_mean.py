"""Independent Haar average of the explicit adjusted operator."""

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from balance_mean import apply, coefficients, invariants, update
from correct_lossless import extinction, power
from project import groups, modes, save
from run import csv
from so3 import angular_mean


def fixture(lin=10, lout=6, dtype=complex):
    rng = np.random.default_rng(16)
    ms = modes(lin)
    sectors = {}
    file = {"modes": ms}
    for s, h, ids in groups(ms):
        if s >= 4:
            continue
        n = len(ids)
        r = np.count_nonzero(ms[0, ids] <= lout)
        z = rng.normal(size=(r, n)) + 1j * rng.normal(size=(r, n))
        b = 0.023 * z + (-0.1 + 0.02j) * np.eye(r, n)
        # Residues 0 and 3 are their own vertical mirror. The reduced
        # integration domain requires this even for synthetic operators.
        if s in (0, 3):
            rev = np.searchsorted(ids, ids - 4 * ms[1, ids])
            sign = 1 - 2 * ms[2, ids]
            b = (b + b[np.ix_(rev[:r], rev)] * sign[:r, None] * sign) * 0.5
        file[f"s{s}p{h}"] = sectors[s, h] = b.astype(dtype)
    return ms, sectors, file


class BalanceTests(unittest.TestCase):
    def test_explicit(self):
        for lin, lout in ((6, 6), (11, 6)):
            ms, sectors, f = fixture(lin, lout)
            d, p = invariants(f, lin, lout)
            self.assertAlmostEqual(p, power(sectors), places=11)
            angles = np.r_[0.0, 0.0001, 0.65, 35.1, 55.0, 89.99, 144.0, 179.85, 180.0]
            raw = angular_mean(ms, sectors, angles, 0.593)
            for style in ("trace", "amplitude"):
                with self.subTest(lin=lin, style=style):
                    m, delta, report = update(angles, raw, d, p, 0.593, style)
                    full = {}
                    for s, h, ids in groups(ms):
                        if s < 4:
                            a = report["alpha"] * sectors[s, h]
                            ell, _, pol = ms[:, ids[: len(a)]]
                            a[np.diag_indices(len(a))] += delta[ell - 1, pol]
                            full[s, h] = a
                    ref = angular_mean(ms, full, angles, 0.593)
                    np.testing.assert_allclose(m, ref, rtol=2e-10, atol=1e-12)
                    self.assertAlmostEqual(power(full), extinction(sectors), places=10)
                    self.assertAlmostEqual(
                        extinction(full), extinction(sectors), places=10
                    )

    def test_file(self):
        ms, blocks, _f = fixture(dtype=np.complex64)
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            save(folder / "T.npz", ms, blocks)
            csv(folder / "mueller.csv", angular_mean(ms, blocks))
            meta = {
                "group": "D6h",
                "index": 1.3116,
                "lin": 10,
                "lout": 6,
                "wavelength_um": 0.532,
            }
            path = folder / "run.json"
            path.write_text(json.dumps(meta))
            dest = folder / "updated"
            info = apply(folder, dest, "trace")
            self.assertAlmostEqual(
                info["scattering_after"], extinction(blocks), places=11
            )
            self.assertTrue((dest / "mueller.csv").is_file())
            with np.load(dest / "isotropic.npz") as a:
                self.assertEqual(a["delta"].shape, (6, 2))
            with self.assertRaises(FileExistsError):
                apply(folder, dest, "trace")
            csv(folder / "mueller.csv", 1.01 * angular_mean(ms, blocks))
            with self.assertRaisesRegex(ValueError, "angular power"):
                apply(folder, dest / "invalid", "trace")
            for changes in (
                {"shape": {"kappa": 1.0}},
                {"coherent": False},
                {"group": "C6v"},
            ):
                path.write_text(json.dumps({**meta, **changes}))
                with self.assertRaises(ValueError):
                    apply(folder, dest / "invalid", "trace")
                self.assertFalse((dest / "invalid").exists())

    @unittest.skipUnless(
        importlib.util.find_spec("torch"), "native band reader uses PyTorch"
    )
    def test_positive_bands(self):
        from bands import filename, layout, mode_ids
        from project import expand

        ms, blocks, archive = fixture()
        om = modes(6)
        matrix = np.zeros((om.shape[1], ms.shape[1]), complex)
        for ids, a in expand(ms, blocks):
            matrix[np.ix_(ids[: len(a)], ids)] = a
        rows, cols = mode_ids(om), mode_ids(ms)
        files = layout(om, ms)
        nbyte = sum(8 * n for n, pieces in files.values())
        meta = {
            "format": "po-q-positive-v1",
            "layout": 1,
            "index": 1.3116,
            "lin": 10,
            "lout": 6,
            "wavelength_um": 0.532,
            "T_bytes": nbyte,
        }
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            (folder / "matrix.json").write_text(json.dumps(meta))
            for key, (n, pieces) in files.items():
                h = key[1]
                data = np.empty(n, np.complex64)
                for start, end, tiles in pieces:
                    for tile in tiles:
                        a = matrix[np.ix_(rows[tile.m, h], cols[tile.source, h])]
                        data[tile.offset : tile.offset + a.size] = a.ravel()
                data.tofile(filename(folder, key))
            raw = angular_mean(ms, blocks)
            csv(folder / "mueller.csv", raw)
            d, p = invariants(archive, 10, 6)
            for flag in (True, False):
                dest = folder / str(flag)
                info = apply(folder, dest, "trace", power_from_angles=flag)
                self.assertAlmostEqual(info["scattering_before"] / p, 1, places=6)
                with np.load(dest / "isotropic.npz") as file:
                    np.testing.assert_allclose(file["original_diagonal"], d, atol=1e-8)
            csv(folder / "mueller.csv", raw)
            path = folder / "mueller.csv"
            lines = path.read_text().splitlines()
            path.write_text("\n".join([lines[0]] + lines[1::30]) + "\n")
            with self.assertRaisesRegex(ValueError, "uniform angles"):
                apply(folder, folder / "short", "amplitude", power_from_angles=True)

    def test_bad_input_and_no_solution(self):
        _ms, _blocks, file = fixture()
        with self.assertRaises(ValueError):
            invariants(file, 10, 5)
        file["s3p1"][0, 0] += 0.001
        with self.assertRaisesRegex(ValueError, "symmetry"):
            invariants(file, 10, 6)
        file["s3p1"][0, 0] -= 0.001
        file.pop("s2p1")
        with self.assertRaises(ValueError):
            invariants(file, 10, 6)
        for t, p in ((-1.2, 8.64), (-0.1, 0.06), (0.25, 1.0)):
            with self.assertRaises(ValueError):
                coefficients(np.full((1, 2), t, complex), p, "trace")
        d = np.full((1, 2), -0.5 + 0.5j)
        a, b, _ = coefficients(d, 3.0, "amplitude")
        self.assertEqual(a, 1.0)
        np.testing.assert_array_equal(b, np.zeros_like(d))
        with self.assertRaises(ValueError):
            update(np.array([0.0]), np.ones((1, 8)) * 1e-7, d, 3.0, 0.532)


if __name__ == "__main__":
    unittest.main()
