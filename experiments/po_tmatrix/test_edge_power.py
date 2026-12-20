"""Independent power tests for the finite TIR footprint (CPU)."""

import ctypes
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
CXX = shlex.split(os.environ.get("CXX", "g++"))

# Isolate the same C++ code as po_fresnel. Pass flat arrays so neither
# std::complex nor the scattering library's vector types cross the ABI.
WRAPPER = r"""
#include "PoEdgePower.h"
extern "C" int power(double n, double u, const double *xy, int nv,
                     double area, double *out) {
    if (nv < 3 || nv > 64) return -1;
    po_edge::Point p[64];
    for (int j=0; j<nv; ++j) p[j] = {xy[2*j], xy[2*j+1]};
    try {
        auto g = po_edge::gram(p,nv,area,n,u);
        for (auto v: {g, g.emission(), g.reflection()}) {
            *out++=v.pp; *out++=v.ps; *out++=v.ps; *out++=v.ss;
        }
    } catch (...) { return 1; }
    return 0;
}
"""


def rectangle_limit(n, u, width):
    """Real-axis integration of the strip, no contour, no spectral clipping."""
    t, w = roots_legendre(600)
    psi = (1 + t) * (np.pi / 2)
    a = np.sin(psi)
    q = np.sqrt(n * n - u * u) - np.cos(psi)
    b = np.sqrt(n * n - 1 + a * a)
    transmission = a * (u + b) * np.array([n / (b + n * n * a), 1 / (b + a)])
    spectrum = np.sinc(q * width / (2 * np.pi))
    g = (transmission**2 * spectrum**2) @ w * width / (4 * u)
    return np.diag(g)


@unittest.skipUnless(CXX and shutil.which(CXX[0]), "requires a C++ compiler")
class EdgePowerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        lib = Path(tmp.name) / "check.so"
        subprocess.run(
            [
                *CXX,
                "-std=c++14",
                "-O2",
                "-fPIC",
                "-shared",
                "-I",
                HERE.parents[1] / "src/scattering",
                HERE / "po_flux.cpp",
                "-x",
                "c++",
                "-",
                "-o",
                lib,
            ],
            input=WRAPPER,
            text=True,
            check=True,
        )
        cls.lib = ctypes.CDLL(str(lib))
        arr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        cls.lib.power.argtypes = [
            ctypes.c_double,
            ctypes.c_double,
            arr,
            ctypes.c_int,
            ctypes.c_double,
            arr,
        ]
        cls.lib.power.restype = ctypes.c_int

    def matrices(self, polygon, n=1.3116, u=0.80):
        xy = np.ascontiguousarray(polygon, dtype=float)
        x, y = xy.T
        area = abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2
        out = np.empty((3, 2, 2))
        self.assertEqual(self.lib.power(n, u, xy, len(xy), area, out), 0)
        self.assertTrue(np.all(np.isfinite(out)))
        g, e, r = out
        self.assertGreaterEqual(np.linalg.eigvalsh(out).min(), -1e-14)
        np.testing.assert_allclose(r.T @ r + e.T @ g @ e, np.eye(2), atol=2e-14, rtol=0)
        return out

    def test_strip_against_real_quadrature(self):
        for width, n, u in [
            (20, 1.3116, 0.80),
            (82, 1.3116, 0.846),
            (250, 1.5, 1.10),
            (170, 1.05, 0.32),
        ]:
            v = np.array([[0, 0], [width, 0], [width, 800], [0, 800]])
            g, _, _ = self.matrices(v, n, u)
            np.testing.assert_allclose(g, rectangle_limit(n, u, width), atol=2e-5, rtol=0)

    def test_mirror_origin_and_winding(self):
        v = np.array([[-35.0, -40.0], [43.0, -27.0], [80.0, 30.0], [15.0, 55.0], [-55.0, 24.0]])
        h = self.matrices(v)
        self.assertGreater(abs(h[0, 0, 1]), 1e-5)
        np.testing.assert_allclose(h, self.matrices(v[::-1] + [10.0, -92.0]), atol=1e-13)
        m = np.diag([1.0, -1.0])
        np.testing.assert_allclose(m @ h @ m, self.matrices(v @ m), atol=1e-13)

    def test_multiple_intervals_and_grazing_limit(self):
        v = np.array(
            [
                [0.0, 0.0],
                [8.0, 0.0],
                [8.0, 9.0],
                [5.0, 9.0],
                [5.0, 5.0],
                [1.0, 5.0],
                [1.0, 8.0],
                [0.0, 8.0],
            ]
        )
        for scale in [1.0e-6, 1.0, 100.0]:
            for u in [1e-6, 0.8, np.sqrt(1.3116**2 - 1) - 1e-12]:
                g, e, r = self.matrices(v * scale, u=u)
                np.testing.assert_allclose(
                    self.matrices(v[::-1] * scale, u=u), [g, e, r], rtol=1e-10, atol=1e-12
                )


if __name__ == "__main__":
    unittest.main()
