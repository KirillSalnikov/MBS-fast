"""Checks of the streamed T operator, its reflection, cutoffs and azimuthal integral."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
from project import expand, groups, project
from so3 import angular_mean

try:
    import torch
except ImportError:
    torch = None


@unittest.skipUnless(torch is not None and torch.cuda.is_available(), "CUDA PyTorch required")
class BandsTest(unittest.TestCase):
    def test_operator(self):
        from band_mean import angular_mean_bands
        from bands import apply_matrix, build, matrix_info
        from rings import acquire

        for binary in ("po_cuda", "po_jones"):
            if not Path(__file__).with_name(binary).is_file():
                self.skipTest(f"Build {binary} for CPU/GPU comparison")
        tf32 = torch.backends.cuda.matmul.allow_tf32
        self.addCleanup(setattr, torch.backends.cuda.matmul, "allow_tf32", tf32)
        torch.backends.cuda.matmul.allow_tf32 = False
        ms, b, _ = project(5, 5, 14, 24, 48, 14, Lout=11)
        matrix = np.zeros((2 * 11 * 13, len(ms[0])), dtype=complex)
        for ids, v in expand(ms, b):
            matrix[np.ix_(ids[: len(v)], ids)] = v
        for storage, tol in (("fp32", 2e-5), ("fp16", 5e-4)):
            with self.subTest(storage=storage), tempfile.TemporaryDirectory() as temp:
                cache = Path(temp) / "rings"
                d = Path(temp) / "matrix"
                args = (cache, 5, 5, 11, 14, 24, 48, 3, storage)
                acquire(*args, stop_after=2)
                acquire(*args)
                build(cache, d, 14, panel=7, stop_after=1)
                with self.assertRaises(ValueError):
                    matrix_info(d)
                build(cache, d, 14, panel=7)
                actual = apply_matrix(d, np.eye(len(ms[0]), dtype=np.complex64))
                self.assertLess(np.linalg.norm(matrix - actual) / np.linalg.norm(matrix), tol)
                for lin in (11, 14):
                    sub = ms[:, : 2 * lin * (lin + 2)]
                    ref = angular_mean(
                        sub, {(s, h): b[s, h][:, : len(ids)] for s, h, ids in groups(sub) if s < 4}
                    )
                    avg, _ = angular_mean_bands(d, lin)
                    self.assertLess(np.max(abs(ref - avg) / ref[:, :1]), tol)


if __name__ == "__main__":
    unittest.main()
