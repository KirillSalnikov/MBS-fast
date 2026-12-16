"""Path-basis checks for quantization, projection, mirrors and persisted sectors."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import path_basis as paths

try:
    import torch
except ImportError:
    torch = None


class PathTest(unittest.TestCase):
    def test_codec(self):
        rng = np.random.default_rng(42)
        for n in (1, 16, 19, 64):
            x = (rng.normal(size=n) + 1j * rng.normal(size=n)).astype(np.complex64)
            if n > 16:
                x[:16] = 0
            for bits, limit in [(32, 1.0e-7), (16, 0.0006), (8, 0.01)]:
                raw = paths.encode(x, bits)
                y = paths.decode(raw, bits)
                self.assertLess(np.linalg.norm(x - y[:n]) / np.linalg.norm(x), limit)
                self.assertTrue(np.all(y[n:] == 0))
        with self.assertRaises(FloatingPointError):
            paths.encode([np.nan], 8)
        with self.assertRaises(ValueError):
            paths.check_options(1, 8)

    def test_mirror(self):
        w, V = paths.right_modes(np.eye(7, dtype=np.complex64), 0)
        np.testing.assert_array_equal(w, np.ones(7))
        self.assertTrue(np.all((V[::2] == 0).all(0) | (V[1::2] == 0).all(0)))
        self.assertEqual(paths.select_ranks({0: (w, V)}, 0.15)[0], 7)

    @unittest.skipUnless(torch is not None and torch.cuda.is_available(), "CUDA PyTorch required")
    def test_sectors(self):
        from band_mean import angular_mean_bands
        from bands import apply_matrix, build, matrix_info
        from pack_paths import pack
        from rings import acquire

        if not Path(__file__).with_name("po_cuda").exists():
            self.skipTest("Build po_cuda")
        tf32 = torch.backends.cuda.matmul.allow_tf32
        self.addCleanup(setattr, torch.backends.cuda.matmul, "allow_tf32", tf32)
        torch.backends.cuda.matmul.allow_tf32 = False
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            cache = root / "cache"
            acquire(cache, 5, 4, 12, 16, 22, 48, 4, "fp32", face_tol=1.0e-4)
            ref = root / "ref"
            build(cache, ref, 15, panel=13)
            _, _, im, _ = matrix_info(ref)
            x = np.eye(im.shape[1], dtype=np.complex64)
            M = apply_matrix(ref, x)
            direct = root / "direct"
            opts = {"panel": 13, "path_tol": 1.0e-4, "path_bits": 8}
            build(cache, direct, 15, stop_after=2, **opts)
            with self.assertRaises(ValueError):
                matrix_info(direct)
            with self.assertRaises(ValueError):
                build(cache, direct, 15, path_tol=0, path_bits=8)
            build(cache, direct, 15, **opts)
            self.assertFalse(list(direct.glob("*.c64")))
            for tol, bits, limit in [
                (0, 32, 1.0e-5),
                (1.0e-4, 32, 0.0101),
                (1.0e-4, 16, 0.011),
                (1.0e-4, 8, 0.02),
            ]:
                with self.subTest(bits=bits, tol=tol):
                    d = root / f"packed-{tol}-{bits}"
                    pack(ref, d, tol, bits)
                    M2 = apply_matrix(d, x)
                    self.assertLess(np.linalg.norm(M - M2) / np.linalg.norm(M), limit)
                    # Compare the new GPU projection with an independent CPU
                    # contraction, including reconstruction of the reflected bands.
                    from project import groups
                    from so3 import angular_mean

                    for lin in (12, 15):
                        sub = im[:, : 2 * lin * (lin + 2)]
                        b = {
                            (s, h): M2[np.ix_(ids[ids < len(M2)], ids)]
                            for s, h, ids in groups(sub)
                            if s < 4
                        }
                        check = angular_mean(sub, b)
                        avg, _ = angular_mean_bands(d, lin)
                        self.assertLess(np.max(abs(avg - check) / check[:, :1]), 2.0e-5)
                    if bits == 8:
                        np.testing.assert_allclose(
                            apply_matrix(direct, x), M2, rtol=2e-5, atol=2.0e-6
                        )
                        vec = x[:, 1] + 1j * x[:, -10]
                        np.testing.assert_allclose(
                            apply_matrix(d, vec), M2 @ vec, rtol=1.0e-4, atol=1.0e-6
                        )
                        (d / "s0p0.path").write_bytes(b"short")
                        with self.assertRaises(ValueError):
                            matrix_info(d)


if __name__ == "__main__":
    unittest.main()
