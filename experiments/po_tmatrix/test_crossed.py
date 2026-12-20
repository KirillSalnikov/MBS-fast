"""Physics and interface checks for the optional isotropic residual experiment."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
from optics import Shape
from crossed import (
    CODES,
    angular_weights,
    apply,
    min_eigenvalue,
    native_faces,
    paired_positions,
    profile,
    read_mean,
)
from validate import elements


def roll_average(j):
    # j uses common transverse axes. Flip the first output axis into an RH basis.
    u = np.arange(8) * np.pi / 4
    a, b = np.cos(u), np.sin(u)
    r = np.stack((a, -b, b, a), axis=1).reshape(8, 2, 2)
    s = np.swapaxes(r, -2, -1) @ j[:, None, :, :] @ r
    s[..., 0, :] *= -1
    return elements(s.reshape(-1, 1, 2, 2), True).mean(axis=0)[0]


class CrossedTests(unittest.TestCase):
    def setUp(self):
        self.theta = np.linspace(0, 180, 181)
        self.raw = np.tile([5.0, 0.0, 0.0, 2.0, -2.0, 0.0, 0.0, 0.0], (181, 1))
        self.raw[:-1] = [5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

    def test_pole_identity(self):
        rng = np.random.default_rng(86346)
        j = rng.normal(size=(64, 2, 2)) + 1j * rng.normal(size=(64, 2, 2))
        m = roll_average(j)
        anti = np.mean(abs(j[:, 0, 1] - j[:, 1, 0]) ** 2) / 4
        self.assertAlmostEqual(m[0] - 2 * m[3] - m[7], 4 * anti, places=11)
        # Exact ladder covariance with four independent unit-variance channels.
        u = 2.0 * np.eye(4, dtype=complex).reshape(4, 2, 2)
        r = (u + u.swapaxes(1, 2)) / np.sqrt(2)
        np.testing.assert_allclose(
            roll_average(r) - roll_average(u), [1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, 1.0], atol=1e-14
        )
        self.assertAlmostEqual(min_eigenvalue(roll_average(u)), 1.0)

    def test_energy_and_feasibility(self):
        k = np.linspace(0, 1, len(self.raw)) ** 10
        b, stats = apply(self.theta, self.raw, k)
        w = angular_weights(self.theta)
        self.assertAlmostEqual(stats["pole_increment"], 0.5)
        self.assertAlmostEqual(w @ b[:, 0], w @ self.raw[:, 0])
        self.assertAlmostEqual(b[-1, 0] - 2 * b[-1, 3] - b[-1, 7], 0.0)
        self.assertGreaterEqual(float(min_eigenvalue(b).min()), -1.0e-14)
        c, _ = apply(self.theta, b, k)
        np.testing.assert_allclose(c, b, rtol=3e-15, atol=1e-15)
        exact = self.raw.copy()
        exact[-1, 7] = 1.0
        np.testing.assert_array_equal(apply(self.theta, exact, k)[0], exact)
        bad = self.raw.copy()
        bad[52, 7] = 10.0
        with self.assertRaises(ValueError):
            apply(self.theta, bad, k)
        with self.assertRaises(ValueError):
            apply(self.theta, self.raw, k[::-1])

    def test_geometry_and_kernel(self):
        for kind, nf in [
            ((1, 1, 0.7), 8),
            ((10, 1, 0.7, 48.81407483429), 18),
            ((2, 1.75, 1), 13),
            ((4, 1), 20),
        ]:
            s = Shape(kind)
            p = native_faces(20.0, s, 1.3116, 0.532)
            self.assertEqual(len(p), nf)
            dist = paired_positions(p, 11)
            k = profile(self.theta, 0.532, dist)
            self.assertTrue(((0 <= k) & (k <= 1)).all())
            self.assertAlmostEqual(k[-1], 1.0)
            t = 4 / 0.532 * np.cos(np.deg2rad(self.theta / 2.0))
            np.testing.assert_allclose(
                k, np.clip(np.sinc(t[:, None] * dist).mean(axis=1), 0.0, 1.0), atol=5.0e-6
            )
            np.testing.assert_allclose(profile(self.theta, 1.064, dist * 2.0), k)

    def test_command(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            src = d / "mueller.csv"
            np.savetxt(
                src,
                np.column_stack([self.theta, self.raw]),
                delimiter=",",
                header="theta_deg," + ",".join(CODES),
                comments="",
            )
            info = dict(ka=12.0, shape=Shape().info(), wavelength_um=0.532, index=1.3116)
            (d / "run.json").write_text(json.dumps(info))
            cmd = [
                sys.executable,
                Path(__file__).with_name("crossed.py"),
                "--input",
                src,
                "--output",
                d / "corrected",
                "--ka",
                "12",
                "--power",
                "12",
            ]
            a = json.loads(subprocess.check_output(cmd))
            self.assertAlmostEqual(a["integrated_change"], 0.0)
            self.assertGreater(a["back_after"], a["back_before"])
            self.assertTrue((d / "corrected/mueller_crossed.csv").is_file())
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            for kv in [{"ka": 13.0}, {"diffraction": "volume"}]:
                (d / "run.json").write_text(json.dumps(info | kv))
                with self.assertRaises(ValueError):
                    read_mean(src, 12.0, Shape(), 1.3116, 0.532)


if __name__ == "__main__":
    unittest.main()
