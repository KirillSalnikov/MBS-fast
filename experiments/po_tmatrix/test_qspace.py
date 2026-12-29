"""Checks of the momentum-transfer coordinates and their finite-band contraction."""
import unittest
import numpy as np

from optics import D6H, C6V, FULL
from project import excite, modes, synthesis, groups
from qspace import Transfer, frame, rays, mean_error_pct, stokes, synthesize
from so3 import angular_mean


def fixture(sym, li=6, lo=4):
    rng = np.random.default_rng(413)
    ms = modes(li)
    blocks = {}
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        shape = (np.count_nonzero(ms[0, ids] <= lo), len(ids))
        block = (rng.normal(size=shape) + 1j*rng.normal(size=shape))*0.025
        if sym.vertical and s in (0, 3):
            rev = np.searchsorted(ids, ids - 4*ms[1, ids])
            sign = 1 - 2*ms[2, ids]
            rows = shape[0]
            block = (block + block[np.ix_(rev[:rows], rev)]*sign[:rows, None]*sign)*.5
        blocks[s, h] = block
    return ms, blocks


def spherical(triads):
    x, y, z = triads[:, 2].T
    phi, t = np.arctan2(y, x), np.arctan2(np.hypot(x, y), z)
    ey = np.c_[-np.sin(phi), np.cos(phi), 0*z]
    axes = np.stack((np.cross(ey, triads[:, 2]), ey), axis=1)
    return np.c_[t, phi], triads[:, :2] @ axes.transpose(0, 2, 1)


class QSpace(unittest.TestCase):
    def test_roundtrip(self):
        spin = np.array([-.8, 0., 1.4, 3.2, 5.1])
        for sym in (D6H, C6V, FULL):
            ms, blocks = fixture(sym)
            solve = Transfer(ms, blocks, .532)
            for direction in ([1., 2., -3.], [0., 0., 1.]):
                axes = frame(direction)
                for t in (0., 62., 147., 179.1, 180.):
                    inc, out = [rays(axes, t, spin, side) for side in (-1, 1)]
                    q = 2*np.sin(np.radians(t/2))*axes[-1]
                    np.testing.assert_allclose(out[:, 2]-inc[:, 2]-q, 0, atol=1e-14)
                    ki, ui = spherical(inc)
                    ks, us = spherical(out)
                    J = synthesis(ms, excite(ms, blocks, ki), ks)
                    expected = us @ J[np.arange(len(spin)), np.arange(len(spin))] @ ui.transpose(0, 2, 1)
                    coeff, ni, no, err = solve.spectrum(axes, t)
                    self.assertEqual((ni, no, err), (1, 1, 0.) if t == 180 else (13, 9, 0.))
                    np.testing.assert_allclose(synthesize(coeff, spin), expected, atol=2e-13)
                    x = np.arange(48)*(2*np.pi/48)
                    tab = solve.product(axes, t, x, x, paired=True)
                    np.testing.assert_allclose(stokes(coeff, mean=True)[0], stokes(tab).mean(0), atol=1.e-13)

    def test_three_dimensional_average(self):
        # qhat with two angles and spin about q give the full rotation measure.
        # FULL checks all 16 entries, including mirror-odd terms.
        ms, blocks = fixture(FULL, 2, 2)
        solver = Transfer(ms, blocks, .532)
        angles = np.array([30., 101., 177.])
        ref = angular_mean(ms, blocks, angles)
        x, w = np.polynomial.legendre.leggauss(5)
        val = np.zeros_like(ref)
        for z, weight in zip(x, w):
            r = np.sqrt(1-z*z)
            for a in np.arange(9)*2*np.pi/9:
                axes = frame([r*np.cos(a), r*np.sin(a), z])
                for i, t in enumerate(angles):
                    c = solver.spectrum(axes, t)[0]
                    val[i] += stokes(c, mean=True).ravel() * (weight/18)
        np.testing.assert_allclose(ref, val, atol=2.e-13)

    def test_bound(self):
        axes = frame([2, 1, .2])
        for sym in (D6H, C6V, FULL):
            s = Transfer(*fixture(sym, 13, 9), .532)
            for t in (132, 175, 179, 180):
                full = s.spectrum(axes, t)[0]
                c, ni, no, eta = s.spectrum(axes, t, .002)
                self.assertLess(ni+no, len(full)+1)
                psi = np.arange(31)*.7438
                errors = synthesize(c, psi) - synthesize(full, psi)
                self.assertLessEqual(np.linalg.norm(errors, axis=(1, 2)).max(), eta+1e-13)
                exact = stokes(full, mean=True)[0]
                diff = abs(stokes(c, mean=True)[0] - exact)
                self.assertLessEqual(100*diff.max()/exact[0, 0], mean_error_pct(c, eta)+1.e-10)

    def test_invalid_inputs(self):
        for q, p in (([0, 0, 0], None), ([1, 2, 3], [2, 4, 6]), ([1, np.nan, 0], [1, 1, 0])):
            with self.assertRaises(ValueError):
                frame(q, p)
        sol = Transfer(*fixture(FULL), .5)
        for t, tail in ((-.1, .5), (180.1, .1), (10, 1.), (10, -.01)):
            with self.assertRaises(ValueError):
                sol.spectrum(frame([1., 2., -1.]), t, tail)


if __name__ == "__main__":
    unittest.main()
