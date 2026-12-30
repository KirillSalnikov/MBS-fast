#!/usr/bin/env python3
"""Verify angular refinement accounting on both independent and shared optical grids."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile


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
               "--theta-grid-file", str(grid), "--fullauto-theta-start", "5",
               "--fullauto-theta-audit-count", "32", "--phi-points", "16",
               "--fullauto-mirror", "on", "--fullauto-symmetry-checks", "off",
               "--fullauto-workers", "persistent", "--fullauto-initial", "256",
               "--max-orientations", "32768", "--fullauto-resources", "off",
               "--prism-azimuth", "--checkpoint", "--fullauto-storage", "memory",
               "--fullauto-final-checks", "off", "--fullauto-local-orientations", "off"]
        cmd += (["--fullauto-gpus", "0", "--fullauto-gpu-workers", "1", "--orientation-pipeline"]
                if args.backend == "cuda" else ["--fullauto-cpu-workers", "1"])
        for shared in (False, True):
            output = root / ("shared" if shared else "independent")
            env = dict(os.environ, MBS_ANALYTIC_SHARED_RADIAL=str(int(shared)),
                       MBS_ANALYTIC_BINNED_EDGES="0")
            result = subprocess.run(cmd + ["--output", str(output)], env=env, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=360)
            assert result.returncode == 0, result.stdout[-2000:]
            status = json.loads((output / "fullauto_status.json").read_text())
            assert status["status"] == "converged" and status["analytic_controls"]
            assert status["prism_control_budget"] == "validated-row-or-packet-v1"
            with (output / "fullauto_history.jsonl").open() as stream:
                pilots = [e["data"] for e in map(json.loads, stream) if e["event"] == "analytic_mean_pilot"]
            assert {p["stage"] for p in pilots} == {"phi_validation", "dense_theta"}
            for p in pilots:
                assert p["budget"] == .15/64 and p["keep_candidate"]
                assert p["certified_rows"] == (0 if shared else p["theta_rows"]), p
                assert 0 < p["weighted_error_over_upper_M11"] <= p["packet_maximum"], p
                if shared:
                    assert p["weighted_error_over_upper_M11"] == p["packet_maximum"]
            if not shared:
                assert any(p["weighted_error_over_upper_M11"] < p["packet_maximum"] for p in pilots)
    print("PASS", args.backend, "angle-local control refinement and packet fallback")


if __name__ == "__main__":
    main()
