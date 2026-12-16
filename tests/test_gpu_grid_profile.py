"""Check CUDA build isolation without requiring nvcc or a local GPU."""
from pathlib import Path
import subprocess
import unittest

GPU = Path(__file__).resolve().parents[1] / "gpu"

def make_profile(*args):
    return subprocess.run(
        ["make", "-s", "--no-print-directory", "-C", str(GPU), "-f", "Makefile",
         "-f", "-", "profile_probe", "GPU_ARCH=86", "GIT_DESCRIBE=probe",
         "ARCH_FLAGS=-march=x86-64-v3", "GPU_PRECISION=float",
         "GPU_PHASE_TRIG=double_single", "GPU_FAST_MATH=0", "USE_MPI=0", *args],
        input="profile_probe:\n\t@echo '$(CXXFLAGS)'\n\t@echo '$(NVCCFLAGS)'\n"
              "\t@echo '$(OBJDIR)'\n\t@echo '$(TARGET)'\n",
        capture_output=True, text=True, timeout=30)

class GridProfiles(unittest.TestCase):
    def test_isolated_contour_profile(self):
        baseline = make_profile()
        contour = make_profile("GPU_DS_APERTURE=contour")
        for result in (baseline, contour):
            self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("MBS_GPU_PO_CONTOUR", baseline.stdout)
        for flags in contour.stdout.splitlines()[:2]:
            self.assertIn("-DMBS_GPU_PO_CONTOUR", flags)
        for column in (2, 3):
            self.assertNotEqual(baseline.stdout.splitlines()[column],
                                contour.stdout.splitlines()[column])
        for option in ("GPU_DS_PHASE=legacy", "GPU_PHASE_TRIG=precise", "GPU_PHASE_EDGES=local"):
            self.assertNotEqual(make_profile("GPU_DS_APERTURE=contour", option).returncode, 0)

    def test_isolated_legacy_grid(self):
        default = make_profile()
        legacy = make_profile("GPU_DS_PHASE=legacy")
        early = make_profile("GPU_DS_PHASE=legacy", "GPU_GRID_ANGLES=legacy_fp32")
        rows = []
        for run in (default, legacy, early):
            self.assertEqual(run.returncode, 0, run.stderr)
            rows.append(run.stdout.splitlines())
        for flags in rows[0], rows[1]:
            self.assertNotIn("MBS_GPU_LEGACY_GRID_ANGLES", " ".join(flags))
            self.assertNotIn("-grid-fp32", flags[0])
        self.assertIn("probe-grid-fp32", rows[2][0])
        for flags in rows[2][:2]:
            self.assertIn("-DMBS_GPU_DS_LEGACY_PHASE", flags)
            self.assertIn("-DMBS_GPU_LEGACY_GRID_ANGLES", flags)
        for column in (2, 3):
            self.assertEqual(len({x[column] for x in rows}), 3)

    def test_invalid_combinations(self):
        for other in ([], ["GPU_DS_PHASE=legacy", "GPU_PHASE_EDGES=local"],
                      ["GPU_PHASE_TRIG=precise", "GPU_DS_PHASE=legacy"],
                      ["GPU_DS_PHASE=legacy", "GPU_GRID_ANGLES=typo"]):
            with self.subTest(other=other):
                run = make_profile("GPU_GRID_ANGLES=legacy_fp32", *other)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn("GPU_GRID_ANGLES", run.stderr)

if __name__ == "__main__":
    unittest.main()
