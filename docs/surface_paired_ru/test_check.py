"""Verify the bundled numerical examples with 'make check'."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
from check import diagnostics, read, select, weights

DATA = Path(__file__).parent / "data"


class GuideTests(unittest.TestCase):
    def test_examples(self):
        for x, before, after in ((20, -39.445, -6.489), (40, -46.665, -27.763), (80, -30.064, -14.669)):
            with self.subTest(ka=x):
                t, ref = read(DATA / f"iitm{x}.csv")
                for name, aim in [("surface", before), ("paired", after)]:
                    a, m = read(DATA / f"{name}{x}.csv")
                    d = diagnostics(a, m, select(t, ref, a))
                    self.assertLess(abs(d["back_pct"] - aim), .001)
                    self.assertAlmostEqual(d["I11_pct"], d["M11_integral_pct"])
                    self.assertLess(d["cone_pct"], 30.)

    def test_reference_symmetry(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "six.csv"
            f.write_text("angle,M11,M12,M22,M33,M34,M44\n"
                         "0,1,0,1,1,0,1\n90,1,.2,.3,.1,-.4,.1\n180,1,0,.4,-.4,0,.2\n")
            _, a = read(f, symmetric=True)
            self.assertEqual(a[1, 2], .2)
            self.assertEqual(a[1, 6], .4)
            with self.assertRaises(ValueError):
                read(f)

    def test_weights_and_mismatch(self):
        t = np.linspace(0, 180, 181)
        h = np.pi / 180
        self.assertAlmostEqual(weights(t).sum(), h / np.tan(h / 2), places=13)
        ref = np.ones((181, 8))
        ref[:, 3] = 0.5
        a = diagnostics(t, 1.15 * ref, ref)
        for key in ["E8_pct", "I11_pct", "back_pct", "cone_pct"]:
            self.assertAlmostEqual(a[key], 15.)
        self.assertAlmostEqual(a["LDR"], 1/3)
        with self.assertRaises(ValueError):
            select(t, ref, t + .5)


if __name__ == "__main__":
    unittest.main()
