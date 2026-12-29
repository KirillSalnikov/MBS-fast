"""Public T-matrix CLI, including small end-to-end checks when built."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CPU = ROOT / "cpu/bin/mbs_po_mpi"
GPU = ROOT / "gpu/bin/mbs_po_gpu_float_ds_contour"
SMALL = [
    "--ka",
    "7",
    "--lin",
    "13",
    "--lout",
    "7",
    "--nt",
    "16",
    "--nphi",
    "60",
    "--nout",
    "10",
    "--threads",
    "4",
]
OPTICS = ["--particle", "1", "1.2", "1.1", "--ri", "1.42", "0", "--wavelength-um", "0.661"]


class CliTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def invoke(self, *args, name="T test", binary=None, fail=False):
        cmd = [binary, "--tmatrix"] if binary else [sys.executable, HERE / "cli.py"]
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        run = subprocess.run(
            [*cmd, *args, "--output", name],
            cwd=self.root,
            env=env,
            capture_output=True,
            check=False,
            text=True,
            timeout=90,
        )
        self.assertEqual(run.returncode, 2 if fail else 0, run.stdout + run.stderr)
        return run.stdout

    def test_trace_cutoff(self):
        opt = ["--ka", "10", "--depth", "24", "--dry-run", "--trace-cutoff-jones"]
        for backend in ("cpu", "cuda"):
            args = ["--backend", backend, *opt]
            self.assertEqual(json.loads(self.invoke(*args, "1e-8"))["trace_jones"], 1e-8)
            for value in ("nan", "-0.1", "inf", "1"):
                self.invoke(*args, value, fail=True)
            self.invoke(*args, "1e-8", "--diffraction", "surface-paired", fail=True)
        self.invoke(*opt, "1e-8", "--diffraction", "volume", fail=True)

    def test_cuda_surface_options(self):
        opt = ["--ka", "20", "--backend", "cuda", "--dry-run", "--outgoing-eps", "1e-6"]
        for law in ("surface", "surface-strict", "surface-paired"):
            m = json.loads(self.invoke(*opt, "--diffraction", law))
            self.assertEqual(m["detectors"], 3088)
        pair = [*opt, "--diffraction", "surface-paired"]
        self.invoke(*pair, "--ri", "1.31", ".03", fail=True)
        self.invoke(*pair, "--particle", "2", "1.3", "1", fail=True)
        self.invoke(*pair, "--depth", "31", fail=True)
        self.invoke(*pair, "--hybrid", ".01", fail=True)
        self.invoke(*opt, "--diffraction", "volume", fail=True)

    def test_preset(self):
        a = json.loads(self.invoke("--dry-run", "--k-eq", "40", "--backend", "cuda"))
        self.assertEqual(
            [a[k] for k in ("lin", "lout", "nt", "nphi", "nout")], [232, 72, 300, 600, 76]
        )
        self.assertEqual(a["incidences"], 7500)
        b = json.loads(self.invoke("--dry-run", "--ka", "20", "--particle", "2", "1.3", "1"))
        self.assertEqual(
            [b[k] for k in ("lin", "lout", "nt", "nphi", "nout")], [180, 50, 280, 564, 58]
        )
        self.assertEqual(b["incidences"], 280 * 564 // 12)
        self.assertFalse(any(self.root.iterdir()))

    def test_reject_unsupported_and_ambiguous_jobs(self):
        for bad in (
            "--ri 1.31 -0.1",
            "--ri nan 0",
            "--ri 0 0",
            "--abs-points 0",
            "--particle 10 1 1 50",
            "--particle 12 1 1 3",
            "--rosette-joined",
            "--particle-file missing.dat",
            "--particle 2 1",
            "--fullauto .01",
            "--batch 0",
            "--lin 25",
            "--nt 17",
            "--threads 0",
            "--pilot 1",
            "--build-only --mean-only",
        ):
            with self.subTest(bad=bad):
                self.invoke(*SMALL, *bad.split(), fail=True)
        self.invoke("--ka", "200", fail=True)
        self.assertFalse(any(self.root.iterdir()))

    def test_symmetry_cost(self):
        def plan(*args):
            return json.loads(self.invoke(*SMALL, "--dry-run", *args))

        prism = plan()
        bullet = plan("--particle", "2", "1.3", "1", "--ri", "1.31", ".025")
        full = plan("--symmetry", "none")
        self.assertEqual([x["group"] for x in (prism, bullet, full)], ["D6h", "C6v", "C1"])
        self.assertEqual(2 * prism["incidences"], bullet["incidences"])
        self.assertEqual(2 * prism["T_bytes"], bullet["T_bytes"])
        self.assertEqual(full["incidences"], 24 * prism["incidences"])
        self.assertEqual(full["T_bytes"], 16 * 4 * 7 * 9 * 13 * 15)

    @unittest.skipUnless(CPU.is_file() and (HERE / "po_jones").is_file(), "make tmatrix-cpu")
    def test_cpu_modes(self):
        plan = json.loads(self.invoke(*SMALL, "--dry-run", binary=CPU))
        self.invoke(*SMALL, "--build-only", binary=CPU)
        folder = self.root / "T test"
        meta = json.loads((folder / "run.json").read_text())
        self.assertEqual(meta["T_bytes"], plan["T_bytes"])
        self.assertTrue((folder / "T.npz").is_file())
        self.assertFalse((folder / "mueller.csv").exists())
        self.invoke(*SMALL, binary=CPU, fail=True)
        self.invoke(*SMALL, "--mean-only", binary=CPU, name="mean")
        self.assertFalse((self.root / "mean/T.npz").exists())
        self.assertEqual(
            np.loadtxt(self.root / "mean/mueller.csv", delimiter=",", skiprows=1).shape, (181, 9)
        )

    @unittest.skipUnless(
        all(p.is_file() for p in (CPU, GPU, HERE / "po_jones", HERE / "po_cuda")),
        "build both backends",
    )
    def test_custom_column(self):
        import torch

        if not torch.cuda.is_available():
            self.skipTest("requires CUDA")
        self.invoke(*SMALL, *OPTICS, binary=CPU, name="cpu")
        self.invoke(*SMALL, *OPTICS, "--batch", "7", binary=GPU, name="gpu")
        cpu, gpu = [self.root / x for x in ("cpu", "gpu")]
        for d in (cpu, gpu):
            meta = json.loads((d / "run.json").read_text())
            h, diameter = meta["height_diameter_um"]
            self.assertAlmostEqual(h / diameter, 1.2 / 1.1)
            self.assertAlmostEqual(meta["index"], 1.42)
            self.assertAlmostEqual(meta["wavelength_um"], 0.661)
        a, b = [np.loadtxt(d / "mueller.csv", delimiter=",", skiprows=1) for d in (cpu, gpu)]
        np.testing.assert_array_equal(a[:, 0], np.arange(181))
        np.testing.assert_array_equal(a[:, 0], b[:, 0])
        self.assertLess(np.max(np.abs(a[:, 1:] - b[:, 1:]) / a[:, 1:2]), 5e-5)
        with np.load(cpu / "T.npz") as x, np.load(gpu / "T.npz") as y:
            np.testing.assert_array_equal(x["modes"], y["modes"])
            diff = sum(np.linalg.norm(x[k] - y[k]) ** 2 for k in x if k != "modes")
            scale = sum(np.linalg.norm(x[k]) ** 2 for k in x if k != "modes")
            self.assertLess(np.sqrt(diff / scale), 5e-6)


if __name__ == "__main__":
    unittest.main()
