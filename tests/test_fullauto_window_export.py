"""Regression for direct-grid export and physical solid angles across a missing cone."""

import csv
import importlib.util
import json
import math
from pathlib import Path
import tempfile
import unittest

script = Path(__file__).resolve().parents[1] / "scripts/run_fullauto_windows.py"
spec = importlib.util.spec_from_file_location("windows", script)
windows = importlib.util.module_from_spec(spec)
spec.loader.exec_module(windows)


class WindowExport(unittest.TestCase):
    def test_poles_gap_and_restore(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            angles = [[0, 3], [176, 180]]
            matrix = [
                "ScAngle 2pi*dcos "
                + " ".join(f"M{i}{j}" for i in range(1, 5) for j in range(1, 5))
            ]
            with (root / "mueller_fullauto_annotated.csv").open("w", newline="") as out:
                rows = csv.writer(out)
                rows.writerow(
                    ["theta_deg", "point_type", "value_source", "max_combined95"]
                )
                for theta in [0, 3, 176, 180]:
                    rows.writerow([theta, "support", "direct", 0.01])
                    matrix.append(f"{theta} 999 " + " ".join(["2.5"] * 16))
            (root / "mueller_fullauto.dat").write_text("\n".join(matrix))
            dest = root / "windows"
            windows.publish(root, dest, angles)
            windows.publish(root, dest, angles)
            summary = json.loads((dest / "summary.json").read_text())
            for window, row in zip(angles, summary):
                solid_angle = (
                    2
                    * math.pi
                    * (
                        math.cos(math.radians(window[0]))
                        - math.cos(math.radians(window[-1]))
                    )
                )
                self.assertAlmostEqual(
                    row["angular_scattering_integral"], 2.5 * solid_angle
                )
            touching = root / "touching"
            windows.publish(root, touching, [[0, 3, 176], [176, 180]])
            left = (
                (touching / "window_01/mueller.dat")
                .read_text()
                .splitlines()[-1]
                .split()
            )
            right = (
                (touching / "window_02/mueller.dat").read_text().splitlines()[1].split()
            )
            self.assertEqual(left[0], right[0])
            self.assertEqual(left[2:], right[2:])
            self.assertNotEqual(left[1], right[1])
            (dest / "window_02/mueller.dat").write_text("")
            with self.assertRaises(ValueError):
                windows.publish(root, dest, angles)
            f = root / "mueller_fullauto_annotated.csv"
            f.write_text(
                f.read_text().replace("support,direct", "guard,interpolated", 1)
            )
            with self.assertRaises(ValueError):
                windows.publish(root, root / "bad", angles)
            self.assertFalse((root / "bad").exists())


if __name__ == "__main__":
    unittest.main()
