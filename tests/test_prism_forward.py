#!/usr/bin/env python3
"""Check that the scalar angular pilot remains coupled to the polarization pilot."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        grid = root / "grid"
        grid.write_text("0\n1\n3\n5\n9\n12\n14\n16\n20\n25\n")
        cmd = [str(args.binary.resolve()), "--backend", args.backend, "--method", "po",
               "--particle", "1", "112.2", "73.72", "--ri", "1.2906", "0.00042407",
               "--wavelength-um", "1.55", "--max-reflections", "6", "--threads", "3",
               "--symmetry", "2", "6", "--close", "--fullauto", ".15",
               "--theta-grid-file", str(grid), "--fullauto-theta-start", "10",
               "--phi-points", "16", "--fullauto-mirror", "on",
               "--fullauto-symmetry-checks", "off", "--fullauto-workers", "persistent",
               "--fullauto-initial", "256", "--max-orientations", "32768",
               "--fullauto-resources", "off", "--prism-azimuth", "--checkpoint",
               "--fullauto-storage", "memory", "--fullauto-final-checks", "off",
               "--fullauto-analytic-controls", "on", "--fullauto-local-orientations", "off"]
        cmd += (["--fullauto-gpus", "0", "--fullauto-gpu-workers", "1", "--orientation-pipeline"]
                if args.backend == "cuda" else ["--fullauto-cpu-workers", "1"])
        for switch in ("on", "off"):
            out = root / switch
            lines = subprocess.run(cmd + ["--output", str(out), "--fullauto-polarization-controls",
                                          switch], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   text=True, timeout=360)
            assert lines.returncode == 0, lines.stdout[-2000:]
            s = json.loads((out / "fullauto_status.json").read_text())
            assert s["status"] == "converged" and s["analytic_controls"]
            w = np.loadtxt(out / "polarization_weights.tsv", skiprows=1)[:, 1:].reshape(-1, 16, 2)
            assert np.any(w[:, 0]), "test did not exercise a nonzero fitted control"
            if switch == "on":
                assert s["prism_forward_controls"] == "identity-25-45-v1"
                for element in (5, 10, 15):
                    np.testing.assert_array_equal(w[:, 0], w[:, element])
                assert not np.any(w[:, [i for i in range(16) if i % 5]])
                m = np.loadtxt(out / "mueller_evaluated.dat", skiprows=1)[:, 2:]
                assert np.all(m[:, 0] > 0) and np.isfinite(m).all()
                margin = (m[:, 0] - m[:, 5] + m[:, 10] - m[:, 15]) / m[:, 0]
                assert margin.min() > -1.e-6, margin
            else:
                assert "prism_forward_controls" not in s
                assert not np.any(w[:, 1:])
        print("PASS", args.backend, "matched forward controls and explicit override")


if __name__ == "__main__":
    main()
