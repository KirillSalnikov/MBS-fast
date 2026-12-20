"""Adaptive outgoing transform. Reference is a separate complex128 CPU projection."""

import unittest
from unittest.mock import patch

import numpy as np
from fields import DEFAULT_ASPECT
from optics import DEFAULT_SHAPE
from outgrid import outgoing, contract
from polar import meridian
from project import modes
import gpu_project as gp

try:
    import torch
except ImportError:
    torch = None


@unittest.skipIf(torch is None, "requires torch")
class Adaptive(unittest.TestCase):
    def compare(self, lout, device):
        ka, nout = (20, 43) if lout == 38 else (40, 100)
        plan = outgoing(ka, nout, lout, DEFAULT_SHAPE, DEFAULT_ASPECT, False, 1.0e-6)
        to, weights, grid, rings, info = plan
        self.assertLess(info["detectors"], 2 * nout**2)
        self.assertGreater(len(rings), 1)
        self.assertLess(min(m for m, n in rings), 2 * lout + 1)
        rng = np.random.default_rng(426)
        a = rng.standard_normal((3, len(grid), 2, 2, 2)).view(np.complex128)[..., 0]
        ms = modes(lout)
        b = meridian(to, lout, dtype=np.complex128) * weights[:, None, None]
        left = [
            (az, ids, b[:, :, ids].reshape(2 * len(to), -1).conj().T.copy())
            for az in range(-lout, lout + 1)
            for ids in [np.flatnonzero(ms[1] == az)]
        ]
        ref = np.empty((ms.shape[1], 6), dtype=np.complex128)
        contract(a, rings, left, ref, 0)
        empty = torch.empty

        def alloc(*args, **kwargs):
            if kwargs.get("device") == "cuda":
                kwargs["device"] = device
            return empty(*args, **kwargs)

        def data(x, dtype):
            return torch.as_tensor(np.ascontiguousarray(x), device=device, dtype=dtype)

        with (
            patch.object(gp, "idx", lambda a: data(a, torch.int64)),
            patch.object(gp, "gpu", lambda a: data(a, torch.complex64)),
            patch.object(torch, "empty", alloc),
        ):
            detectors, transform = gp.output_transform(lout, nout, adaptive=plan)
            np.testing.assert_array_equal(grid, detectors)
            y = transform(data(a, torch.complex64)).cpu().numpy()
            self.assertLess(np.linalg.norm(y - ref) / np.linalg.norm(ref), 2.0e-6)

    def test_on_cpu(self):
        for l in (38, 96):
            with self.subTest(lout=l):
                self.compare(l, "cpu")

    @unittest.skipUnless(torch is not None and torch.cuda.is_available(), "no CUDA")
    def test_on_gpu(self):
        for l in (38, 96):
            with self.subTest(lout=l):
                self.compare(l, "cuda")

    @unittest.skipUnless(torch is not None and torch.cuda.is_available(), "no CUDA")
    def test_scattering(self):
        from pathlib import Path
        from optics import Shape
        from project import project

        if not all(Path(__file__).with_name(k).exists() for k in ("po_cuda", "po_jones")):
            self.skipTest("build both optical workers")
        torch.backends.cuda.matmul.allow_tf32 = False
        for shape in (Shape(), Shape((10, 1, 0.7, 48.81407483429036))):
            for eps in (None, 1.0e-6):
                with self.subTest(particle=shape.kind, eps=eps):
                    opts = {"shape": shape, "aspect": shape.aspect or DEFAULT_ASPECT}
                    args = (5, 6, 12, 20, 36, 24)
                    ms, m, _ = project(
                        *args, Lout=9, **opts, diffraction="surface-paired", outgoing_eps=eps
                    )
                    plan = (
                        None
                        if eps is None
                        else outgoing(5, 24, 9, shape, opts["aspect"], False, eps)
                    )
                    # Multiple queued batches and a short final batch. A stale
                    # increment from i+1 would corrupt both sides of the axis.
                    gs, g, _ = gp.gpu_project(*args, 9, **opts, batch=7, paired=True, adaptive=plan)
                    np.testing.assert_array_equal(ms, gs)
                    self.assertEqual(m.keys(), g.keys())
                    for key in m:
                        r = m[key]
                        d = r - g[key].cpu().numpy()
                        self.assertLess(np.linalg.norm(d) / np.linalg.norm(r), 3.0e-5)

    @unittest.skipUnless(torch is not None and torch.cuda.is_available(), "no CUDA")
    def test_strict_baseline(self):
        from pathlib import Path
        from optics import Shape
        from project import project

        if not all(Path(__file__).with_name(k).exists() for k in ("po_cuda", "po_jones")):
            self.skipTest("build both optical workers")
        shape = Shape((10, 1, 0.7, 48.81407483429036))
        torch.backends.cuda.matmul.allow_tf32 = False
        args = (5, 6, 12, 20, 36, 24)
        _, m, _ = project(*args, Lout=9, shape=shape, diffraction="surface-strict")
        _, g, _ = gp.gpu_project(*args, 9, shape=shape, strict=True, batch=7)
        for key in m:
            r = m[key]
            self.assertLess(np.linalg.norm(r - g[key].cpu().numpy()) / np.linalg.norm(r), 3.0e-5)

    def test_pair_restrictions(self):
        from optics import Shape

        for opts in (
            dict(ipc=False),
            dict(shape=Shape(kappa=0.1)),
            dict(beam_importance=0.001),
            dict(index=0.7),
            dict(shape=Shape((2, 1, 0.7))),
        ):
            with self.assertRaises(ValueError):
                gp.CudaSource.launch(5, 4, 20, 2, paired=True, **opts)


if __name__ == "__main__":
    unittest.main()
