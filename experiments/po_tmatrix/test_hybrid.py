"""Cross-check paired traces, control synthesis, statistics and actual output files."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.stats import qmc

from fields import detectors, sample
from hybrid import allocate, directions, fieller, planes
from hybrid_control import Control
from optics import DEFAULT_SHAPE, Shape
from project import basis, excite, project
from validate import plane_detectors

HERE = Path(__file__).resolve().parent
OPTICS = {
    "shape": DEFAULT_SHAPE,
    "index": 1.3116,
    "wavelength": 0.532,
    "aspect": DEFAULT_SHAPE.aspect,
}


class HybridTests(unittest.TestCase):
    def test_budget_and_covariance(self):
        np.testing.assert_array_equal(
            allocate(np.array([0, 0.01, 1, np.inf]), 16, 512, 0.01), [16, 64, 512, 512]
        )
        x = np.arange(10.0, 18.0)
        bound = fieller(np.stack([x, -0.2 * x, np.ones_like(x)], axis=1)[:, None])
        self.assertAlmostEqual(bound[0, 1], 0.0)
        self.assertGreater(bound[0, 2], 0.0)
        self.assertTrue(np.isinf(fieller(np.zeros((8, 1, 8)))[0, 1]))

    def test_paired_fields(self):
        x = directions(
            4, [qmc.Sobol(3, seed=i) for i in (737, 738)], DEFAULT_SHAPE.symmetry
        ).reshape(-1, 3)
        inc = x[:, :2]
        grid, _ = plane_detectors(inc, x[:, 2], np.arange(0.0, 181.0, 9.0))
        for low, high, cutoff in ((0, 6, 0.0), (4, 9, 1e-4), (34, 42, 1e-8)):
            data = planes(20, high, inc, grid, lower=low, beam_importance=cutoff, **OPTICS)
            for value, depth in zip(data, (high, low)):
                ref = sample(20, depth, inc, grid, beam_importance=cutoff, **OPTICS)
                np.testing.assert_allclose(value, ref, rtol=2e-11, atol=1e-11)

    def test_synthesis(self):
        for shape in [DEFAULT_SHAPE, Shape((2, 1.3, 1)), Shape(full=True)]:
            ms, b, _ = project(3, 3, 8, 12, 24, 7, Lout=5, shape=shape)
            control = Control(ms, b, dict(OPTICS, shape=shape), {})
            x = directions(4, [qmc.Sobol(3, seed=i) for i in (318, 319)], shape.symmetry).reshape(
                -1, 3
            )
            inc = x[:, :2]
            grid, _ = plane_detectors(inc, x[:, 2], np.array([0, 3, 83, 115, 180.0]))
            grid[:, 0, :] = [0, 0, 1, 1, 0, 0]
            grid[:, -1, :] = [0, 0, -1, 0, 1, 0]
            d, f = grid[:, :, :3], grid[:, :, 3:]
            theta = np.arccos(np.clip(d[:, :, 2], -1, 1))
            phi = np.arctan2(d[:, :, 1], d[:, :, 0])
            ep = detectors(theta, phi)[:, 3:].reshape(d.shape)
            rot = np.stack((np.cross(f, d), f), axis=-2) @ np.stack((np.cross(ep, d), ep), axis=-1)
            c = excite(ms, b, inc)
            h = basis(theta, phi, ms[:, : len(c)]).reshape(len(inc), 5, 2, -1)
            ref = rot @ np.einsum("itam,mib->itab", h, c)
            np.testing.assert_allclose(control.field(inc, grid), ref, atol=1.0e-11, rtol=1.0e-11)

    def test_cli_and_reload(self):
        with tempfile.TemporaryDirectory() as name:

            def invoke(folder, flags, code=0):
                dest = Path(name) / folder
                args = [
                    sys.executable,
                    HERE / "cli.py",
                    "--output",
                    dest,
                    "--ka",
                    "3",
                    "--threads",
                    "2",
                ]
                r = subprocess.run(
                    [*args, *flags.split()],
                    capture_output=True,
                    text=True,
                    check=False,
                    env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
                    timeout=90,
                )
                self.assertEqual(r.returncode, code, r.stderr + r.stdout)
                return dest

            grid = " --lin 15 --lout 8 --nt 24 --nphi 60 --nout 10"
            args = (
                "--depth 3 --hybrid .2 --pilot-per-seed 8 --max-per-seed 32 --rolls 2 --replicas 4"
            )
            x = invoke("test", args + grid)
            y = invoke("reuse", args + " --control-from " + str(x / "control"))

            def read(f):
                return np.loadtxt(f, delimiter=",", skiprows=1)[:, 1:]

            np.testing.assert_allclose(
                read(x / "mueller.csv"), read(x / "control" / "mueller.csv") + read(x / "delta.csv")
            )
            np.testing.assert_allclose(read(x / "mueller.csv"), read(y / "mueller.csv"))
            self.assertTrue((y / "ratio_width95.csv").is_file())
            self.assertFalse((y / "control" / "T.npz").exists())
            z = invoke(
                "limit", "--depth 4 --hybrid 1e-10 --max-per-seed 4 --pilot-per-seed 2" + grid, 3
            )
            self.assertFalse((z / "mueller.csv").exists())
            self.assertTrue((z / "mueller_partial.csv").is_file())
            self.assertEqual(json.loads((z / "run.json").read_text())["status"], "unresolved")
            q = invoke("pair", args + " --depth-pair 2 --ri 1 0")
            self.assertFalse((q / "mueller.csv").exists())
            np.testing.assert_array_equal(read(q / "delta.csv"), 0.0)
            for bad in (
                "--hybrid 1",
                "--hybrid .01 --rolls 0",
                "--hybrid .01 --pilot-per-seed 3",
                "--depth 4 --depth-pair 4 --hybrid .01",
                "--depth-pair 1",
                "--hybrid .01 --particle 2 1 1 --depth-pair 2",
                "--hybrid .01 --depth 42 --ri 1.31 0.01",
            ):
                invoke("invalid", bad, 2)


if __name__ == "__main__":
    unittest.main()
