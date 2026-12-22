"""Independent check of paired plane samples, uncertainties and safe restart."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from compare_diffraction import grid, pole_mean
from hybrid import half_width
from optics import Shape
from validate import direct_average


class SurveyTest(unittest.TestCase):
    def test_constant_grid(self):
        for name, n in (("integer", 181), ("poles", 3), ("fine", 436)):
            a = grid(name)
            self.assertEqual(len(a), n)
            self.assertTrue(np.all(np.diff(a) > 0) and a[0] == 0 and a[-1] == 180)
            self.assertTrue(90.0 in a)

    def test_cross_worker(self):
        from types import SimpleNamespace
        from compare_diffraction import scramble
        a = SimpleNamespace(ka=5., depth=3, power=4, ri=(1.3116, 0), wavelength_um=.532)
        th = np.r_[0., 4.5, 68., 150., 179.1, 180.]
        for shape in (Shape(), Shape((10, 1, .7, 48.81407483429036))):
            for law in ("surface", "surface-strict", "volume", "fresnel-tir", "fresnel-edge", "fresnel-paired"):
                actual = scramble(a, shape, law, th, 707)
                ref = direct_average(a.ka, a.depth, a.power, reps=1, angles=th,
                                     shape=shape, diffraction=law)[0]
                np.testing.assert_allclose(actual, pole_mean(ref), rtol=2e-10, atol=1e-12)

    def test_resume_and_pairing(self):
        tool = Path(__file__).with_name("compare_diffraction.py")
        with tempfile.TemporaryDirectory() as root:
            d = Path(root) / "paired"
            cmd = [sys.executable, str(tool), "--ka", "5", "--grid", "poles",
                   "--threads", "1", "--depth", "4", "--seed", "888", "--power", "3",
                   "--replicas", "3", "--laws", "surface", "volume", "--output", str(d)]
            subprocess.run(cmd, check=True, capture_output=True)
            data = json.loads((d / "summary.json").read_text())
            self.assertEqual(data["orientations_per_law"], 24)
            def table(s):
                return np.loadtxt(d / s, delimiter=",", skiprows=1)[:, 1:]
            def reps(law):
                q = []
                for i in range(3):
                    with np.load(d / f"{law}_{i:03}.npz") as r:
                        q.append(r["m"])
                return np.stack(q)
            dv = reps("volume") - reps("surface")
            np.testing.assert_allclose(table("volume.delta.csv"), dv.mean(axis=0))
            np.testing.assert_allclose(table("volume.delta.half95.csv"), half_width(dv))
            old = (d / "volume_000.npz").stat().st_mtime_ns
            (d / "surface_001.npz").rename(d / "removed.npz")
            subprocess.run(cmd + ["--resume"], check=True, capture_output=True)
            np.testing.assert_allclose(table("volume.delta.csv"), dv.mean(axis=0))
            self.assertEqual((d / "volume_000.npz").stat().st_mtime_ns, old)
            for extra in ([], ["--resume", "--power", "4"], ["--resume", "--ri", "1.3", ".1"]):
                self.assertEqual(subprocess.run(cmd+extra, capture_output=True).returncode, 2)


if __name__ == "__main__":
    unittest.main()
