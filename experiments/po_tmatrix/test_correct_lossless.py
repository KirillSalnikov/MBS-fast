"""Small CPU checks of the physical constraints and the two input formats."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from correct_lossless import correct, diagnostics, packet_blocks, power, validate
from local_mean import fine_mean, local_curves, vector_curve
from project import expand, groups, load, modes, save
from so3 import angular_mean


def fixture():
    rng = np.random.default_rng(132)
    ms = modes(12)
    full = {}
    for s, h, ids in groups(ms):
        if s >= 4:
            continue
        n = np.count_nonzero(ms[0, ids] <= 7)
        a = rng.normal(size=(n, len(ids))) + 1j * rng.normal(size=(n, len(ids)))
        full[s, h] = 0.02 * a - 0.12 * np.eye(n, len(ids))
    return ms, full


class LosslessTests(unittest.TestCase):
    def test_vector_constraints(self):
        rng = np.random.default_rng(42)
        local, projected = rng.normal(size=(2, 181, 8))
        local[:, 0] = rng.uniform(0.1, 2, len(local))
        projected[:, 0] = rng.uniform(0.1, 2, len(local))
        expected = local.copy()
        result = vector_curve(40, local, projected)
        np.testing.assert_array_equal(local, expected)
        np.testing.assert_array_equal(result[:, 0], expected[:, 0])
        _, f, g, j, u, m, n, v = (result / result[:, :1]).T
        np.testing.assert_array_equal(f, g)
        np.testing.assert_array_equal(m, -n)
        np.testing.assert_array_equal([f[0], f[-1], m[0], m[-1]], np.zeros(4))
        np.testing.assert_allclose([u[0], u[-1], v[-1]], [j[0], -j[-1], 1 - 2*j[-1]])
        self.assertTrue(np.all(abs(u - v) <= 1 - j + 1e-12))
        self.assertTrue(np.all((u + v)**2 + 4*(f**2 + m**2) <= (1+j)**2 + 1e-12))

    def test_local_profiles(self):
        ms, blocks = fixture()
        a = fine_mean(ms, blocks, .532, 7)
        expected = angular_mean(ms, blocks, np.linspace(0, 180, 1801))
        np.testing.assert_allclose(a, expected, rtol=1e-10, atol=1e-12)
        local, extra, stats = local_curves(20, a, 1.2 * a)
        for curve in (local, extra):
            np.testing.assert_allclose(curve[-1], 1.2 * a[-1])
            self.assertTrue(np.all(curve[:, 0] > 0))
        self.assertAlmostEqual(stats["residual_fraction_of_target"], 0, places=12)
        self.assertGreater(stats["added_fraction_of_target"], 0)
        local, extra, stats = local_curves(20, a, 0.9 * a)
        np.testing.assert_array_equal(local, extra)
        self.assertGreater(stats["residual_fraction_of_target"], 0)
        np.testing.assert_allclose(local_curves(20, a, a)[1], a)
        for bad in (0, -1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                local_curves(bad, a, a)
        with self.assertRaises(ValueError):
            local_curves(20, a, a[:-1])

    def test_local_cli(self):
        ms, b = fixture()
        with tempfile.TemporaryDirectory() as temp:
            src = Path(temp)
            dest = src / "result"
            meta = dict(ka=5, lin=12, lout=7, index=1.31, wavelength_um=.72, group="D6h")
            (src / "run.json").write_text(json.dumps(meta))
            save(src / "T.npz", ms, b)
            cmd = [sys.executable, str(Path(__file__).with_name("correct_lossless.py")),
                   src, dest, "--mean-only", "--local-mean"]
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            subprocess.run(cmd + ["--method", "rows"], check=True, capture_output=True)
            self.assertFalse((dest / "T.npz").exists())
            m, result, _ = correct(ms, b, method="rows")
            base = np.loadtxt(dest / "mueller.csv", delimiter=",", skiprows=1)
            np.testing.assert_allclose(base[:, 1:], angular_mean(m, result, wavelength=.72),
                                       atol=1.e-12)
            for tag in ("local", "deficit"):
                x = np.loadtxt(dest / f"mueller_{tag}.csv", delimiter=",", skiprows=1)
                self.assertEqual(x.shape, (1801, 9))
                np.testing.assert_allclose(x[-1], base[-1], atol=1.e-12)

    def test_constraints(self):
        ms, b = fixture()
        for method in ("square", "rows"):
            for target in ("power", "extinction"):
                with self.subTest(method=method, target=target):
                    m, t, report = correct(ms, b, method=method, target=target)
                    self.assertAlmostEqual(report["power"], report["input_" + target], places=9)
                    self.assertAlmostEqual(report["extinction"], report["power"], places=9)
                    self.assertEqual(m[0, -1], 12 if method == "rows" else 7)
                    for s, h, ids in groups(m):
                        if s >= 4:
                            continue
                        block = t[s, h]
                        q = np.eye(*block.shape) + 2 * block
                        np.testing.assert_allclose(q @ q.conj().T, np.eye(len(q)), atol=1e-10)
                        if method == "square":
                            sign = (-1.0) ** m[2, ids]
                            np.testing.assert_allclose(block * sign, (block * sign).T, atol=1e-11)

    def test_fixed_point_and_transparency(self):
        ms, b = fixture()
        m, t, _ = correct(ms, b)
        _, again, _ = correct(m, t)
        for k in t:
            np.testing.assert_allclose(again[k], t[k], atol=1e-12)
        _, _, check = correct(ms, {k: 0 * v for k, v in b.items()})
        self.assertEqual(check["power"], 0)

    def test_reject_invalid(self):
        ms, b = fixture()
        bad = b.copy()
        bad[1, 0] = bad[1, 0][:-1]
        with self.assertRaises(ValueError):
            correct(ms, bad)
        with self.assertRaises(ValueError):
            correct(ms, {k: -v for k, v in b.items()})
        for conflict in (
            dict(ri=[1.31, .1]), dict(shape=dict(kappa=.05)), dict(kappa=1),
            dict(group="C6v"), dict(method="go"), dict(lossless_projection={"scale": 1}),
        ):
            with self.assertRaises(ValueError):
                validate(dict(lin=12, lout=7, wavelength_um=.532, index=1.31, **conflict))

    def test_cpu_packets(self):
        from bands import apply_matrix, layout
        from packet_basis import initialize, write_sector
        from rings import ring_ranks

        ms, b = fixture()
        om = modes(7)
        values = np.zeros((om.shape[1], ms.shape[1]), complex)
        for ids, v in expand(ms, b):
            values[np.ix_(ids[:len(v)], ids)] = v
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            c = initialize(path, dict(lin=12, lout=7, max_m=5), 4, 1.e-6, 4)
            from bands import mode_ids
            out, src = mode_ids(om), mode_ids(ms)
            for key, (size, pieces) in layout(om, ms, ring_ranks(c)).items():
                a = np.empty(size, dtype='c8')
                h = key[1]
                for _, _, tiles in pieces:
                    for tile in tiles:
                        v = values[np.ix_(out[tile.m, h], src[tile.source, h])]
                        a[tile.offset:tile.offset+v.size] = v.ravel()
                write_sector(path, key, c, a, pieces)
            ref = apply_matrix(path, np.eye(ms.shape[1], dtype=complex))
            for rows in (False, True):
                m, data, p = packet_blocks(path, rows)
                self.assertAlmostEqual(p / np.linalg.norm(ref)**2, 1, places=5)
                for ids, value in expand(m, data):
                    expected = ref[np.ix_(ids[:len(value)], ids)]
                    np.testing.assert_allclose(value, expected, atol=4e-6)

    def test_cli_writes_new_folder(self):
        ms, b = fixture()
        with tempfile.TemporaryDirectory() as temp:
            src = Path(temp)
            dest = src / "result"
            meta = dict(lin=12, lout=7, index=1.31, wavelength_um=.72, group="D6h")
            (src / "run.json").write_text(json.dumps(meta))
            save(src / "T.npz", ms, b)
            cmd = [sys.executable, str(Path(__file__).with_name("correct_lossless.py")), src, dest]
            subprocess.run(cmd, check=True, capture_output=True)
            m, result = load(dest / "T.npz")
            angle_data = np.loadtxt(dest / "mueller.csv", delimiter=",", skiprows=1)
            np.testing.assert_allclose(angle_data[:, 1:], angular_mean(m, result, wavelength=.72))
            self.assertLess(diagnostics(m, result)["row_error"], 1e-10)
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(power(load(src / "T.npz")[1]), power(b))


if __name__ == "__main__":
    unittest.main()
