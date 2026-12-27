"""Dense mirror I/O and operator checks. No scattering solver or GPU required."""

import io
import json
import tempfile
import unittest
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import numpy as np

from balance_mean import invariants
from cli import main
from mirror_storage import INDEX, MirrorArchive, apply_matrix, write
from optics import C6V, D6H
from project import expand, groups, load, modes, save


def fixture(sym, lin, lout, dtype):
    rng = np.random.default_rng(42)
    ms = modes(lin)
    sectors = {}
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        n = int(np.sum(ms[0, ids] <= lout))
        m, p = ms[1:, ids]
        shape = (n, len(ids))
        a = (rng.normal(size=shape) + 1j * rng.normal(size=shape)).astype(dtype)
        if s in (0, 3):
            rev = np.searchsorted(ids, ids - 4 * m)
            sign = 1 - 2 * p
            a = (a + a[np.ix_(rev[:n], rev)] * sign[None, :] * sign[:n, None]).astype(
                dtype
            )
            # Roundoff, including the sign of a component which is zero.
            neg = np.flatnonzero(m[:n] < 0)
            if len(neg):
                a[neg[0], 0] = complex(-0.0, 0.0)
                a[neg[0], 1] = (
                    np.nextafter(a[neg[0], 1].real, np.array(2, dtype=a.real.dtype))
                    + 1j * a[neg[0], 1].imag
                )
        sectors[s, h] = a
    return ms, sectors


class MirrorTests(unittest.TestCase):
    def test_roundtrip_and_panel_action(self):
        for sym in (C6V, D6H):
            for dtype, lo in ((np.complex64, 7), (np.complex128, 13)):
                with (
                    self.subTest(sym=sym, dtype=dtype),
                    tempfile.TemporaryDirectory() as name,
                ):
                    path = Path(name) / "T.npz"
                    ms, blocks = fixture(sym, 13, lo, dtype)
                    # Emulate a pinned copy buffer reused after every tile.
                    buffer = np.empty(max(a.size for a in blocks.values()), dtype=dtype)

                    def host(a, buffer=buffer):
                        dst = buffer[: a.size].reshape(a.shape)
                        dst[:] = a
                        return dst

                    with zipfile.ZipFile(path, "w") as archive:
                        write(archive, ms, blocks, host=host, panel_bytes=1)
                    restored, b = load(path)
                    np.testing.assert_array_equal(ms, restored)
                    for key, v in blocks.items():
                        self.assertEqual(v.dtype, b[key].dtype)
                        self.assertEqual(v.tobytes(), b[key].tobytes())
                    rng = np.random.default_rng(8)
                    x = rng.normal(size=(ms.shape[1], 3)) + 1j * rng.normal(
                        size=(ms.shape[1], 3)
                    )
                    expected = np.zeros((2 * lo * (lo + 2), 3), dtype=complex)
                    for ids, a in expand(ms, blocks):
                        expected[ids[: len(a)]] = a @ x[ids]
                    np.testing.assert_allclose(
                        apply_matrix(path, x), expected, atol=2e-12
                    )
                    np.testing.assert_allclose(
                        apply_matrix(path, x[:, 0]), expected[:, 0], atol=2e-12
                    )
                    with self.assertRaises(ValueError):
                        apply_matrix(path, x[:-1])

    def test_invariants_and_normal_format(self):
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "T.npz"
            ms, blocks = fixture(D6H, 12, 8, np.complex128)
            for s in (0, 3):
                for h in (0, 1):
                    blocks[s, h].fill(0)
            save(path, ms, blocks)
            with np.load(path) as old:
                v = invariants(old, 12, 8)
            save(path, ms, blocks, compact_mirror=True)
            with np.load(path) as new:
                w = invariants(new, 12, 8)
            for a, b in zip(v, w):
                np.testing.assert_array_equal(a, b)
            before = path.read_bytes()
            with self.assertRaises(ValueError):
                save(path, ms, {(0, 0): blocks[0, 0]}, compact_mirror=True)
            self.assertEqual(before, path.read_bytes())

    def test_bad_index_and_missing_or_wrong_residual(self):
        ms, blocks = fixture(D6H, 12, 8, np.complex128)
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "T.npz"
            save(path, ms, blocks, compact_mirror=True)
            with np.load(path) as src:
                data = dict(src)
        delta = next(k for k in data if k.endswith("_xor"))
        with self.assertRaises(ValueError):
            MirrorArchive({k: v for k, v in data.items() if k != delta})
        with self.assertRaises(ValueError):
            dict(MirrorArchive({**data, delta: data[delta][:1, :1]}))
        bad = data[INDEX].copy()
        bad[0, 2] = 1
        with self.assertRaises(ValueError):
            MirrorArchive({**data, INDEX: bad})

    def test_command_line_estimate_and_rejection(self):
        cmd = ["--ka", "20", "--output", "unused", "--dry-run", "--compact-mirror"]
        for backend in ("cpu", "cuda"):
            for extra, sym in (([], D6H), (["--particle", "2", "1.3", "1"], C6V)):
                out = io.StringIO()
                with redirect_stdout(out):
                    main(backend, cmd + extra)
                d = json.loads(out.getvalue())
                ms = modes(d["lin"])
                n = sum(
                    len(ids)
                    * np.sum(
                        (ms[0, ids] <= d["lout"])
                        & ((ms[1, ids] >= 0) if s in (0, 3) else True)
                    )
                    for s, h, ids in groups(ms, sym)
                    if s < 4
                )
                self.assertEqual(
                    d["T_mirror_payload_bytes"], n * (8 if backend == "cuda" else 16)
                )
        for args in (
            ["--mean-only"],
            ["--pilot", "1"],
            ["--symmetry", "none"],
            ["--hybrid", ".01"],
        ):
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main("cuda", cmd + args)


if __name__ == "__main__":
    unittest.main()
