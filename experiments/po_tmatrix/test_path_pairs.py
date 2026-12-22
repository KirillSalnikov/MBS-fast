"""Physics and projection tests for the opt-in paired Jones field."""

import os
import unittest
from unittest.mock import patch

import numpy as np
from fields import detectors, sample
from optics import Shape
from project import basis, modes
from scipy.special import roots_legendre

HOLLOW = Shape((10, 1, 0.7, 48.81407483429036))


def amplitude(x, inc, obs, order, shape, index=1.3116):
    return sample(
        x, 6, inc, obs, index=index, diffraction="fresnel-paired", pair_order=order, shape=shape
    ).copy()


class PairsTest(unittest.TestCase):
    def setUp(self):
        self.inc = np.array([[0.46, 1.21], [1.01, 0.52], [2.41, -0.21], [1.81, 0.02]])
        self.back = self.inc.copy()
        self.back[:, 0] = np.pi - self.inc[:, 0]
        self.back[:, 1] += np.pi
        self.endpoints = detectors(*np.concatenate([self.inc, self.back]).T)

    def test_domain(self):
        for shape in [Shape(), HOLLOW]:
            self.assertFalse(np.any(amplitude(6, self.inc, self.endpoints, 6, shape, index=1.0)))
        for kw in [
            dict(shape=Shape(kappa=0.1)),
            dict(beam_importance=1.0e-5),
            dict(shape=Shape((2, 1, 0.7))),
            dict(pair_order=2.5),
            dict(pair_order=0),
        ]:
            with self.assertRaises(ValueError):
                sample(6, 8, self.inc, self.endpoints, diffraction="fresnel-paired", **kw)
        with self.assertRaises(ValueError):
            sample(6, 31, self.inc, self.endpoints, diffraction="fresnel-paired")
        with self.assertRaises(ValueError):
            sample(6, 8, self.inc, self.endpoints, diffraction="surface", pair_order=4)
        with self.assertRaises(ValueError):
            sample(6, 8, self.inc, self.endpoints, diffraction="surface", split_pair=True)
        for kw in [dict(shape=Shape(kappa=0.1)), dict(beam_importance=1.e-4), dict(pair_order=True)]:
            with self.assertRaises(ValueError):
                sample(6, 8, self.inc, self.endpoints, diffraction="surface-paired", **kw)

    def test_split_reuses_only_the_reserved_slot(self):
        for shape, law in ((Shape(), "surface"), (HOLLOW, "surface-strict")):
            kw = dict(ka=5, depth=4, inc=self.inc, grid=self.endpoints, shape=shape)
            base = sample(**kw, diffraction=law).copy()
            observed = sample(**kw, diffraction="surface-paired", pair_order=4).copy()
            padded = dict(kw, grid=np.vstack((self.endpoints, self.endpoints[:1])))
            field = sample(**padded, diffraction="surface-paired", pair_order=4, split_pair=True)
            np.testing.assert_allclose(field[:, :-1], base, rtol=2.e-10, atol=1.e-11)
            i = np.arange(len(self.inc))
            delta = (observed-base)[i, len(i)+i] * np.array([[1.], [-1.]])
            self.assertGreater(np.linalg.norm(delta), 1.e-7)
            np.testing.assert_allclose(field[:, -1], delta, rtol=2.e-9, atol=1.e-11)

    def test_equality_and_transport(self):
        # Direct evaluation of Phi(s) Phi(-i)^H is independent of the Jacobi
        # recurrence in the C++ detector loop. Both vector families are required.
        for shape in [Shape(), Shape((1, 0.5, 1.0)), HOLLOW]:
            for order in [1, 2, 5, 11]:
                with self.subTest(kind=shape.kind, order=order):
                    c, w = roots_legendre(order + 2)
                    nphi = 2 * (order + 2)
                    t, p = np.meshgrid(
                        np.arccos(c), np.arange(nphi) * (2 * np.pi / nphi), indexing="ij"
                    )
                    inc = self.inc
                    nt = len(inc)
                    ix = np.arange(nt)
                    grid = np.vstack([inc, self.back, np.column_stack((t.ravel(), p.ravel()))])
                    obs = detectors(*grid.T)
                    raw = sample(10, 6, inc, obs, shape=shape, diffraction="fresnel-edge").copy()
                    with patch.dict(os.environ, {"MBS_DISABLE_TRACK_IDS": "1"}):
                        trial = amplitude(10, inc, obs, order, shape)
                    np.testing.assert_allclose(
                        trial[ix, ix], raw[ix, ix], atol=2.0e-12, rtol=2.0e-12
                    )
                    common = trial[ix, nt + ix] * np.array([[1.0], [-1.0]])
                    np.testing.assert_allclose(
                        common, common.transpose(0, 2, 1), atol=2.0e-11, rtol=2.0e-10
                    )
                    diff = trial - raw
                    delta = diff[ix, nt + ix]
                    self.assertGreater(np.linalg.norm(delta), 1.0e-6)
                    ms = modes(order)
                    kappa = order * (order + 2) / (4.0 * np.pi)
                    src = np.einsum("pam,pab->pmb", basis(*self.back.T, ms).conj(), delta) / kappa
                    field = np.einsum("sam,pmb->psab", basis(*grid.T, ms), src)
                    self.assertLess(np.linalg.norm(diff - field) / np.linalg.norm(field), 2.0e-9)
                    energy = np.sum(abs(diff[:, 2 * nt :]) ** 2, axis=(-1, -2)) @ np.repeat(
                        w * 2 * np.pi / nphi, nphi
                    )
                    np.testing.assert_allclose(
                        energy,
                        np.sum(abs(delta) ** 2, axis=(-1, -2)) / kappa,
                        rtol=5.0e-9,
                        atol=1.0e-13,
                    )


if __name__ == "__main__":
    unittest.main()
