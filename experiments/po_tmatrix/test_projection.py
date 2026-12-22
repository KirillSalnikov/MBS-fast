"""Small CPU regression checks. Build po_jones first."""

import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from fields import detectors, geometry, lab_grid, mapped_fields, sample
from optics import Shape
from project import basis, excite, groups, incident, modes, project
from so3 import angular_mean
from validate import elements, plane_detectors


class ProjectionTest(unittest.TestCase):
    @unittest.skipUnless(hasattr(os, "memfd_create"), "requires Linux memfd")
    def test_worker_reuses_slots(self):
        rng = np.random.default_rng(543)
        inc = np.column_stack((rng.uniform(1.7, 3.0, 17), rng.uniform(0, 0.51, 17)))
        # Reuse both slots, starting a partial final batch. Exercise both
        # parallel tracing strategies, including a non-divisible SIMD tail.
        with patch.dict(os.environ, OMP_NUM_THREADS="4", OMP_DYNAMIC="FALSE"):
            for name in ("PO_CPU_PIPE", "PO_CPU_SCALAR", "PO_REPORT_BEAMS"):
                os.environ.pop(name, None)
            for n, batch in [(1041, 4), (16387, 2)]:
                grid = detectors(rng.uniform(0, np.pi, n), rng.uniform(0, 2 * np.pi, n))
                with patch.dict(os.environ, PO_CPU_PIPE="1"):
                    expected = sample(20, 3, inc, grid)
                stream = mapped_fields(20, 3, inc, grid, 0.532, batch)
                if stream is None:
                    self.skipTest("memfd unavailable")
                total = 0
                for start, block in stream:
                    self.assertEqual(start, total)
                    self.assertFalse(block.flags.writeable)
                    np.testing.assert_array_equal(block, expected[start : start + batch])
                    total += len(block)
                self.assertEqual(total, len(inc))

    def test_cpu_field_batches(self):
        rng = np.random.default_rng(44)
        t = np.linspace(1.7, 3.0, 8)
        p = np.linspace(-0.3, 0.4, 8)
        inc = np.column_stack((t, p))
        # Forward, backward, grazing and near-pole detectors alongside a
        # partial SIMD vector. The shared grid exercises the mapped buffer.
        grid = detectors(
            np.r_[t, np.pi - t, 0.0, 1e-14, np.pi, np.pi / 2, rng.uniform(0, np.pi, 2033)],
            np.r_[p, p + np.pi, np.zeros(4), rng.uniform(0, 2 * np.pi, 2033)],
        )
        individual = np.stack([np.roll(grid[:31], i, axis=0) for i in range(len(t))])
        with patch.dict(os.environ, OMP_NUM_THREADS="4", OMP_DYNAMIC="FALSE"):
            os.environ.pop("PO_CPU_SCALAR", None)
            for g in (grid, individual, grid[:3]):
                with patch.dict(os.environ, PO_CPU_SCALAR="1"):
                    ref = sample(20, 8, inc, g)
                got = sample(20, 8, inc, g)
                for a, b in zip(got, ref):
                    self.assertLess(np.linalg.norm(a - b) / np.linalg.norm(b), 1e-10)

    def test_projection_against_direct_quadrature(self):
        for law in ("surface", "surface-paired", "fresnel-paired"):
            for shape in (Shape(), Shape((10, 1, 0.7, 48.81407483429036))):
                with self.subTest(law=law, kind=shape.kind):
                    self.check_quadrature(law, shape)

    def check_quadrature(self, law, shape):
        # Force multiple slabs. Compute the reference with the full angular
        # basis, without FFT, polar recurrences or factoring the m dependence.
        with patch("project.SLAB_BYTES", 2 * 32 * 48 * 3), patch("project.MAX_JONES_PAIRS", 2 * 72):
            ms, blocks, _ = project(3, 4, 7, 12, 36, 6, Lout=4, shape=shape, diffraction=law)
        inc, w = incident(12, 36)
        x, weights = np.polynomial.legendre.leggauss(6)
        theta, phi = np.arccos(x)[:, None], np.arange(12) * np.pi / 6
        b = basis(theta, phi, modes(4))
        b *= np.repeat(weights * np.pi / 6, 12)[:, None, None]
        # The independent reference samples the whole scattered field.
        # This also tests the split analytical paired term with Lin != Lout.
        opts = {} if law == "surface" else {"pair_order": 4}
        j = sample(3, 4, inc, detectors(theta, phi), shape=shape, diffraction=law, **opts)
        out = b.reshape(-1, b.shape[-1]).conj().T @ j.transpose(1, 2, 0, 3).reshape(
            -1, 2 * len(inc)
        )
        right = (basis(*inc.T, ms) * w[:, None, None]).reshape(2 * len(inc), -1)
        for s, h, ids in groups(ms):
            if s >= 4:
                continue
            rev = ids - 4 * ms[1, ids]
            sign = 1 - 2 * ms[2, ids]
            nr = np.count_nonzero(ids < len(out))
            ref = out[ids[:nr]] @ right[:, ids]
            ref += sign[:nr, None] * (out[rev[:nr]] @ right[:, rev]) * sign
            np.testing.assert_allclose(blocks[s, h], ref * (6j / 0.532), rtol=1e-10, atol=1e-12)

    def test_native_jones(self):
        binary = Path(__file__).resolve().parents[2] / "cpu/bin/mbs_po_mpi"
        if not binary.exists():
            self.skipTest("build the standard CPU executable for this check")
        for beta, gamma in [(38, 11), (64, 25), (123, 73)]:
            with tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp) / "fixed"
                subprocess.run(
                    [
                        binary,
                        "--method",
                        "po",
                        "--backend",
                        "cpu",
                        "--particle",
                        "1",
                        *map(str, geometry(10)),
                        "--ri",
                        "1.3116",
                        "0",
                        "--wavelength-um",
                        ".532",
                        "--max-reflections",
                        "8",
                        "--cutoff-profile",
                        "off",
                        "--threads",
                        "2",
                        "--jones-output",
                        "--fixed-orientation",
                        str(beta),
                        str(gamma),
                        "--scattering-grid",
                        "0",
                        "180",
                        "12",
                        "18",
                        "--output",
                        folder,
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                )
                v = np.loadtxt(folder / "fixed_jones.dat")
                ref = v[:, 2:].copy().view(np.complex128).reshape(-1, 2, 2)
                b, g = np.deg2rad([beta, gamma])
                j = sample(10, 8, [(np.pi - b, -g)], lab_grid(b, g, *np.deg2rad(v[:, :2].T)))[0]
                self.assertLess(np.linalg.norm(j - ref) / np.linalg.norm(ref), 1e-6)

    def test_symmetry(self):
        t, p = 2.315, -0.1498
        rng = np.random.default_rng(42)
        u = np.arccos(rng.uniform(-1, 1, 100))
        v = rng.uniform(-np.pi, np.pi, 100)
        inc = [(t, p), (t, p + np.pi / 3), (t, -p), (np.pi - t, p)]
        grid = [
            detectors(u, v),
            detectors(u, v + np.pi / 3),
            detectors(u, -v),
            detectors(np.pi - u, v),
        ]
        a = sample(10, 8, inc, grid).copy()
        a[2:] *= np.array([[1, -1], [-1, 1]])
        for b in a[1:]:
            self.assertLess(np.linalg.norm(b - a[0]) / np.linalg.norm(a[0]), 1e-8)

    def test_so3(self):
        for shape in (Shape(), Shape((2, 1.3, 1), kappa=0.025), Shape((999, 1), full=True)):
            with self.subTest(shape=shape):
                self.check_so3(shape)

    def check_so3(self, shape):
        # Numerical integration over the entire rotation group using synthesized
        # fields, independent of Wigner rotations and mirror reduction in so3.py.
        ms, b, _ = project(3, 4, 6, 12, 24, 7, Lout=4, shape=shape)
        angles = np.array([0.0, 37.0, 119.0, 180.0])
        ref = angular_mean(ms, b, angles)
        np.testing.assert_allclose(
            angular_mean(ms, b, angles, coefficient_bytes=1), ref, atol=1.0e-12
        )
        x, w = np.polynomial.legendre.leggauss(12)
        t, p, a = np.meshgrid(
            np.arccos(x), np.arange(24) * np.pi / 12, np.arange(12) * np.pi / 6, indexing="ij"
        )
        inc = np.stack([t.ravel(), p.ravel()], axis=1)
        grid, rot = plane_detectors(inc, a.ravel(), angles)
        c = excite(ms, b, inc)
        d = grid[:, :, :3]
        f = grid[:, :, 3:]
        theta = np.arccos(np.clip(d[:, :, 2], -1, 1))
        phi = np.arctan2(d[:, :, 1], d[:, :, 0])
        ep = detectors(theta, phi)[:, 3:].reshape(d.shape)
        et = np.cross(ep, d)
        U = np.stack((np.cross(f, d), f), axis=-2) @ np.stack((et, ep), axis=-1)
        H = basis(theta, phi, ms[:, : len(c)]).reshape(len(inc), len(angles), 2, -1)
        j = U @ np.einsum("itam,mib->itab", H, c) @ rot
        avg = np.einsum(
            "i,itk->tk", np.repeat(w / (2 * 24 * 12), 24 * 12), elements(j, shape.symmetry.vertical)
        )
        np.testing.assert_allclose(avg, ref, rtol=1.0e-9, atol=2.0e-11)


if __name__ == "__main__":
    unittest.main()
