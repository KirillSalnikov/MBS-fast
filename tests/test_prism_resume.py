#!/usr/bin/env python3
"""A real FullAuto checkpoint must restore the same prism sampling law."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from test_orientation_prefix import matrix_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--azimuth", action="store_true", help="Also test the conditional detector rule")
    parser.add_argument("--pair-bins", type=int, default=0, help="Enable coherent pair control")
    args = parser.parse_args()
    if args.pair_bins:
        args.azimuth = True
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        grid = root / "grid"
        grid.write_text("160\n175\n178\n179\n179.98\n179.99\n180\n")
        gpu = args.backend == "cuda"
        common = [str(args.binary.resolve()), "--backend", args.backend, "--method", "po",
                  "--particle", "1", "32", "12", "--ri", "1.3116", "0",
                  "--wavelength-um", ".532", "--max-reflections", "6", "--threads", "3",
                  "--symmetry", "2", "6", "--close", "--fullauto", ".15",
                  "--theta-grid-file", str(grid), "--fullauto-theta-start", "7",
                  "--phi-points", "4", "--fullauto-mirror", "on",
                  "--fullauto-symmetry-checks", "off", "--fullauto-workers", "persistent",
                  "--fullauto-initial", "128", "--max-orientations", "16384",
                  "--fullauto-resources", "off", "--prism-backscatter", "--checkpoint",
                  "--fullauto-storage", "memory", "--fullauto-final-checks", "off"]
        common += (["--fullauto-gpus", "0", "--fullauto-gpu-workers", "1", "--orientation-pipeline"]
                   if gpu else ["--fullauto-cpu-workers", "1"])

        if args.azimuth:
            # A single level isolates restoration from the cost-based
            # allocation between several depths. Pairing is checked at 6/8
            # in test_prism_sampling.py, using identical sample counts.
            common[common.index("--max-reflections")+1] = "1"
            common.extend(["--prism-azimuth", "--fullauto-local-orientations", "off"])
        if args.pair_bins:
            # At one physical reflection, the six-event pilot has a larger
            # residual than on production ladders. Resolve its azimuth.
            common[common.index("--phi-points")+1] = "16"
            common.extend(["--pair-control", str(args.pair_bins)])

        def invoke(cmd, expected=""):
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  text=True, timeout=360)
            assert expected in proc.stdout, proc.stdout[-2000:]
            return proc

        def read(out):
            status = json.loads((out / "fullauto_status.json").read_text())
            assert status["status"] == "converged" and status["combined_error95"] <= .15
            assert status["prism_incidence"]["version"] == 1
            if args.pair_bins:
                assert status["prism_pair_control"]["bins"] == args.pair_bins
                assert status["prism_pair_control"]["pilot_depth"] == 6
            if args.azimuth:
                assert status["prism_azimuth"] == "axial-pairs-v2"
            return np.loadtxt(out / "mueller_evaluated.dat", skiprows=1)

        continuous, split = root / "continuous", root / "split"
        live = invoke(common + ["--output", str(continuous)])
        assert live.returncode == 0, live.stdout[-1500:]
        interrupted = common + ["--output", str(split), "--fullauto-max-rounds", "1"]
        invoke(interrupted, "requires_further_sampling")
        assert (split / "fullauto_checkpoint.bin").stat().st_size > 0
        audit = interrupted + ["--fullauto-check-resume"]
        assert invoke(audit, "resume configuration verified").returncode == 0
        if args.pair_bins:
            mismatch = audit.copy()
            mismatch[mismatch.index("--pair-control")+1] = "32" if args.pair_bins != 32 else "64"
            assert invoke(mismatch, "resume configuration differs").returncode != 0
            pos = audit.index("--pair-control")
            assert invoke(audit[:pos]+audit[pos+2:], "resume configuration differs").returncode != 0
        elif args.azimuth:
            no_azimuth = [v for v in audit if v != "--prism-azimuth"]
            assert invoke(no_azimuth, "resume configuration differs").returncode != 0
        audit.remove("--prism-backscatter")
        assert invoke(audit, "resume configuration differs").returncode != 0
        resumed = invoke(interrupted + ["--fullauto-extend-rounds", "32"], "restored cached index")
        assert resumed.returncode == 0, resumed.stdout[-2000:]
        error = matrix_error(read(split), read(continuous))
        assert error <= (5e-6 if gpu else 5e-10), error
        print(f"PASS {args.backend} prism checkpoint round trip and incompatible proposal guard, error {error:.3g}")


if __name__ == "__main__":
    main()
