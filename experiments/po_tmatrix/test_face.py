"""Independent surface quadrature and direct-vs-projected PO operator checks."""

import tempfile
import unittest
from pathlib import Path

from face_basis import load_basis, matrices, spectrum, surface_spectrum

try:
    import torch
except ImportError:
    torch = None

import numpy as np
from face_basis import Prism, grams
from fields import detectors
from project import basis, modes
from scipy.special import roots_legendre


def brute(prism, L, n=10):
    # Direct Gauss quadrature on one cap sector and one side including both mirrors.
    r, h = prism.radius, prism.half
    x, w = roots_legendre(n)
    y = x * r / 2
    a = np.sqrt(0.75) * r
    side = np.array(np.meshgrid([a], y, h * x, indexing="ij")).reshape(3, -1).T
    t, b = np.meshgrid((x + 1) * 0.5, y, indexing="ij")
    cap = np.stack([a * t, b * t, np.full_like(t, h)], axis=-1).reshape(-1, 3)
    xyz = np.vstack([side, cap, cap * [1, 1, -1]])
    dw = 6 * (w[:, None] * w[None, :]).ravel() * (r / 2)
    wt = np.concatenate([h * dw, dw * a * 0.5 * t.ravel(), dw * a * 0.5 * t.ravel()])
    proj = np.repeat(np.array([[0, 1, 1], [1, 1, 0], [1, 1, 0]]), n * n, axis=0)
    mu, ww = roots_legendre(18)
    nang = 36
    theta, phi = np.meshgrid(np.arccos(mu), np.arange(nang) * 2 * np.pi / nang, indexing="ij")
    g = detectors(theta, phi)
    s = g[:, :3]
    ep = g[:, 3:]
    et = np.cross(ep, s)
    ms = modes(L)
    B = basis(theta, phi, ms)
    F = np.einsum("qji,qjk->qik", np.stack([et, ep], axis=1), B)
    H = np.cross(s[:, :, None], F, axis=1)
    spread = np.exp(1j * xyz @ s.T) * np.repeat(ww * 2 * np.pi / nang, nang)
    gram = 0
    for u in (F, H):
        v = (spread @ u.reshape(len(s), -1)).reshape(len(xyz), 3, -1)
        t = (v * np.sqrt(wt[:, None, None] * proj[:, :, None])).reshape(-1, ms.shape[1])
        gram = gram + t.conj().T @ t
    return ms, gram


class FaceTest(unittest.TestCase):
    def test_mean_error(self):
        from face_check import measure

        ref = np.ones((181, 9))
        ref[:, 0] = np.arange(181)
        ref[:, 1] = 2
        ref[:, 2] = 0
        test = ref.copy()
        test[123, 2] = 0.03
        test[:, 1] += 0.01
        result = measure(test, ref)
        self.assertAlmostEqual(result["max8_pct"], 1.5)
        self.assertAlmostEqual(result["integral_M11_pct"], 0.5)
        self.assertEqual((result["element"], result["theta_deg"]), ("M12", 123))
        with self.assertRaises(ValueError):
            measure(test[::-1], ref)

    def test_surface(self):
        p = Prism.column(3)
        r = p.radius
        actual = surface_spectrum([0.0], p)[0]
        np.testing.assert_allclose(
            actual, [3 * np.sqrt(3) / 2 * r * r, 3 * r, 3 * r, 6 * r], rtol=1.0e-12
        )
        L = 7
        ms, g = brute(p, L)
        for m, b in grams(p, L):
            for h in range(2):
                ids = np.where((ms[1] == m) & ((ms.sum(0) % 2) == h))[0]
                u = (1j) ** ms[0, ids]
                ref = g[np.ix_(ids, ids)]
                v = u[:, None] * b * u.conj()
                self.assertLess(np.linalg.norm(v - ref) / np.linalg.norm(ref), 2e-7)
        _w, U = spectrum(p, L)[0]
        np.testing.assert_allclose(U.T @ U, np.eye(L), atol=2.0e-7)
        self.assertTrue(np.all((U[::2] == 0).all(0) | (U[1::2] == 0).all(0)))

    @unittest.skipUnless(torch is not None and torch.cuda.is_available(), "CUDA PyTorch required")
    def test_direct(self):
        from band_mean import angular_mean_bands
        from bands import apply_matrix, build, matrix_info
        from project import expand, groups, project
        from ring_mean import direct_rings
        from rings import acquire
        from so3 import angular_mean

        for binary in ("po_cuda", "po_jones"):
            if not Path(__file__).with_name(binary).is_file():
                self.skipTest("Build both CUDA and CPU workers")
        tf32 = torch.backends.cuda.matmul.allow_tf32
        self.addCleanup(setattr, torch.backends.cuda.matmul, "allow_tf32", tf32)
        torch.backends.cuda.matmul.allow_tf32 = False
        lo, li = 14, 17
        im, blocks, _ = project(5, 5, li, 24, 48, 18, Lout=lo)
        om = modes(lo)
        dense = np.zeros((om.shape[1], im.shape[1]), complex)
        for ids, v in expand(im, blocks):
            dense[np.ix_(ids[: len(v)], ids)] = v
        with tempfile.TemporaryDirectory() as temp:
            cache = Path(temp) / "rings"
            d = Path(temp) / "matrix"
            args = cache, 5, 5, lo, 18, 24, 48, 3, "fp32"
            acquire(*args, face_tol=1.0e-4, full_azimuth=True, stop_after=2)
            with self.assertRaises(ValueError):
                acquire(*args, face_tol=1.0e-5, full_azimuth=True)
            acquire(*args, face_tol=1.0e-4, full_azimuth=True)
            with self.assertRaises(ValueError):
                direct_rings(cache)
            build(cache, d, li, panel=7, stop_after=1)
            build(cache, d, li, panel=7)
            config, _, _, _ = matrix_info(d)
            table = matrices(om, load_basis(d, config))
            ref = np.zeros_like(dense)
            for ids, u in table.values():
                ref[ids] = u @ (u.conj().T @ dense[ids])
            self.assertLess(sum(u.shape[1] for ids, u in table.values()), len(dense))
            actual = apply_matrix(d, np.eye(im.shape[1], dtype=np.complex64))
            self.assertLess(np.linalg.norm(ref - actual) / np.linalg.norm(ref), 2.0e-5)
            compressed = {
                (s, h): ref[np.ix_(ids[ids < len(ref)], ids)] for s, h, ids in groups(im) if s < 4
            }
            direct = angular_mean(im, compressed)
            avg, _ = angular_mean_bands(d)
            self.assertLess(np.max(abs(direct - avg) / direct[:, :1]), 2.0e-5)
            (d / "face.npz").write_bytes(b"corrupt")
            with self.assertRaises(ValueError):
                apply_matrix(d, np.ones(im.shape[1]))


if __name__ == "__main__":
    unittest.main()
