"""Regression cases for passive complex indices, both hemispheres and general particles."""

import subprocess
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np
from fields import lab_grid, sample
from optics import Shape
from project import project
from so3 import angular_mean

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CPU = ROOT / "cpu/bin/mbs_po_mpi"


class Shapes(unittest.TestCase):
    def test_matched_medium(self):
        particle = Shape((2, 1.3, 1))
        ms, blocks, _ = project(4, 1, 4, 6, 12, 5, Lout=3, shape=particle, index=1.0)
        self.assertTrue(particle.valid_mean(1.0, angular_mean(ms, blocks)))
        self.assertFalse(any(np.any(z) for z in blocks.values()))
        absorbing = replace(particle, kappa=0.025)
        ms, blocks, _ = project(4, 1, 4, 6, 12, 5, Lout=3, shape=absorbing, index=1.0)
        self.assertTrue(absorbing.valid_mean(1.0, angular_mean(ms, blocks)))

    @unittest.skipUnless(CPU.exists(), "build tmatrix-cpu")
    def test_native_absorbing_jones(self):
        for spec, k in (((2, 1.3, 1), 0.025), ((4, 1), 10), ((), 0.025)):
            with self.subTest(particle=spec), tempfile.TemporaryDirectory() as tmp:
                file = "" if spec else str(ROOT / "tests/data/phase_dust15.dat")
                shape = Shape(spec, filename=file, kappa=k, samples=-1)
                args = ["--particle", *map(str, spec)] if spec else ["--particle-file", file]
                folder = Path(tmp) / "fixed"
                subprocess.run(
                    [
                        CPU,
                        "--method",
                        "po",
                        "--backend",
                        "cpu",
                        *args,
                        "--k-eq",
                        "5",
                        "--ri",
                        "1.3116",
                        str(k),
                        "--wavelength-um",
                        ".532",
                        "--max-reflections",
                        "3",
                        "--cutoff-profile",
                        "off",
                        "--threads",
                        "1",
                        "--abs-points",
                        "all",
                        "--jones-output",
                        "--fixed-orientation",
                        "122",
                        "28",
                        "--scattering-grid",
                        "0",
                        "180",
                        "6",
                        "12",
                        "--output",
                        folder,
                    ],
                    capture_output=True,
                    check=True,
                    timeout=30,
                )
                v = np.loadtxt(folder / "fixed_jones.dat")
                ref = v[:, 2:].copy().view(np.complex128).reshape(-1, 2, 2)
                b, g = np.deg2rad([122, 28])
                det = lab_grid(b, g, *np.deg2rad(v[:, :2].T))
                got = sample(5, 3, [(np.pi - b, -g)], det, shape=shape)[0]
                self.assertLess(np.linalg.norm(got - ref) / np.linalg.norm(ref), 1.0e-5)

    def test_reduced_vs_full_sphere(self):
        def mean(shape):
            m, b, _ = project(5, 3, 11, 14, 36, 10, Lout=7, shape=shape)
            return angular_mean(m, b)

        for spec in ((2, 1.3, 1), (4, 1), (10, 1, 0.8, 20)):
            with self.subTest(particle=spec):
                shape = Shape(spec, kappa=0.025)
                a, b = mean(shape), mean(replace(shape, full=True))
                ref = b[:, [0, 1, 4, 5, 10, 11, 14, 15]]
                self.assertLess(np.max(abs(a - ref) / ref[:, :1]), 1.0e-3)

    @unittest.skipUnless((HERE / "po_cuda").exists(), "build tmatrix-gpu")
    def test_hybrid_large_polygon(self):
        import torch

        if not torch.cuda.is_available():
            self.skipTest("requires CUDA")
        from gpu_mean import angular_mean_cuda
        from gpu_project import gpu_project

        # A regular 36-gon has more vertices than the compact GPU aperture.
        t = np.arange(36) * 2 * np.pi / 36
        x, y, z = np.cos(t), np.sin(t), np.ones_like(t)
        a, b = [np.column_stack((x, y, u)) for u in (-z, z)]
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "polygon.dat"
            with f.open("w") as stream:
                stream.write("0\n0\n180 360\n")
                for poly in [
                    a[::-1],
                    b,
                    *[[a[k - 1], a[k], b[k], b[k - 1]] for k in range(len(t))],
                ]:
                    stream.write("\n")
                    np.savetxt(stream, poly, fmt="%.12f")
            shape = Shape((), filename=str(f))
            m, c, _ = project(4, 1, 4, 6, 12, 5, Lout=3, shape=shape)
            mg, g, _ = gpu_project(4, 1, 4, 6, 12, 5, 3, batch=11, shape=shape)
            ref = angular_mean(m, c)
            value, _ = angular_mean_cuda(mg, g)
            self.assertEqual(value.shape, (181, 16))
            self.assertLess(np.max(abs(value - ref) / ref[:, :1]), 1.0e-3)
