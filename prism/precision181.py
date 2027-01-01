#!/usr/bin/env python3
"""Compare mixed, double, mixed on a 181-point grid. Python 3, standard library only."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time


def command(executable, grid, mode):
    # L = D, V = 3 sqrt(3) D³ / 8, ka = 200 for the equal-volume sphere.
    # Pin the exact decimal input across Python and libm versions.
    diameter = "31.520565300555543"
    # fmt: off
    return [
        str(executable), "--method", "po", "--backend", "cuda",
        "--particle", "1", diameter, diameter, "--wavelength-um", "0.532",
        "--ri", "1.3116", "0", "--symmetry", "2", "6",
        "--fullauto", "0.01", "--theta-grid-file", str(grid),
        "--fullauto-depth-search", "on", "--fullauto-depth-max", "192",
        "--fullauto-final-checks", "on", "--fullauto-final-audit", "off",
        "--fullauto-max-rounds", "8192", "--fullauto-cutoffs", "staged",
        "--fullauto-resources", "off", "--fullauto-workers", "persistent",
        "--fullauto-memory-mib", "1024", "--fullauto-checkpoint-seconds", "0",
        "--fullauto-rotation-symmetry", "off", "--fullauto-mirror", "auto",
        "--fullauto-symmetry-checks", "off", "--fullauto-trace-backend", "cuda",
        "--trace-cutoff-jones", "1e-7", "--prism-fem", "--prism-depth-tail", "--close",
        "--fullauto-gpus", "0", "--fullauto-dispatch-threads", "4", "--output", "result",
        "--prism-precision", mode,
    ]
    # fmt: on


def check(ok, text):
    if not ok:
        raise ValueError(text)


def read_case(folder, mode):
    path = folder / "result"
    status = json.loads((path / "fullauto_status.json").read_text())
    check(
        status["transport_backend"] == "cuda"
        and status["precision"] == mode
        and status["status"] == "converged"
        and status["accuracy_resolved"],
        "The solver did not converge in " + str(folder),
    )
    check(
        status["direct_theta"] == status["accepted_theta"] == 181
        and not status["interpolated_theta"]
        and not status["checkpoint"]
        and 0 <= status["combined_error95"] <= 0.01
        and status["epsilon"] == 0.01,
        "Unexpected solver settings in " + str(folder),
    )
    lines = (path / "mueller_fullauto.dat").read_text().splitlines()[1:]
    matrix = [[float(x) for x in line.split()] for line in lines if line.strip()]
    with (path / "prism_counts.csv").open() as countfile:
        reader = csv.DictReader(countfile)
        keys = (
            "theta_deg",
            "depth",
            "check_depth",
            "phi_points",
            "seeds",
            "low_per_seed",
            "middle_per_seed",
            "full_per_seed",
            "depth_check_per_seed",
            "combined95",
        )
        plan = [[float(row[key]) for key in keys] for row in reader]
    check(len(matrix) == len(plan) == 181, "Wrong row count")
    for index, (m, p) in enumerate(zip(matrix, plan)):
        check(
            len(m) == 18
            and m[0] == p[0] == index
            and m[2] > 0
            and all(math.isfinite(x) for x in m)
            and all(math.isfinite(x) for x in p)
            and 0 <= p[-1] <= 0.01,
            "Invalid Mueller row or failed error check at angle %d" % index,
        )
    return status, matrix, [p[:-1] for p in plan]


def compare(results):
    ref = results[1][1]
    worst = (0, 0, "")
    norm = (0, 0, "")
    for _, m, _ in results[::2]:
        for row, standard in zip(m, ref):
            for i, (x, y) in enumerate(zip(row[2:], standard[2:])):
                elem = "M%d%d" % (1 + i // 4, 1 + i % 4)
                worst = max(worst, (100 * abs(x - y) / standard[2], row[0], elem))
                norm = max(norm, (100 * abs(x / row[2] - y / standard[2]), row[0], elem))
    return {
        "same_plan_counts": all(r[2] == results[0][2] for r in results[1:]),
        "same_seeds": all(r[0]["seeds"] == results[0][0]["seeds"] for r in results[1:]),
        "same_beam_azimuth": all(
            r[0]["beam_azimuth"] == results[0][0]["beam_azimuth"] for r in results[1:]
        ),
        "worst_pct_of_M11_angle_element": worst,
        "worst_ratio_pp_angle_element": norm,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path, help="path to the CUDA mbs_prism_fem executable")
    parser.add_argument("output", type=Path, help="new directory to retain all three results")
    args = parser.parse_args()
    exe = args.solver.resolve(strict=True)
    check(os.access(exe, os.X_OK), "The executable is not runnable")
    digest = hashlib.sha256(exe.read_bytes()).hexdigest()
    dest = args.output.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    grid = dest / "theta.txt"
    grid.write_text("".join("%d\n" % i for i in range(181)))
    env = dict(
        os.environ,
        OMP_NUM_THREADS="3",
        OMP_THREAD_LIMIT="3",
        OPENBLAS_NUM_THREADS="1",
        OMP_WAIT_POLICY="PASSIVE",
    )
    durations = []
    results = []
    for i, mode in enumerate(["mixed", "double", "mixed"]):
        folder = dest / ("%d_%s" % (i + 1, mode))
        folder.mkdir()
        cmd = command(exe, grid, mode)
        (folder / "command.json").write_text(json.dumps(cmd, indent=2))
        with (folder / "console.log").open("wb") as log:
            t = time.perf_counter()
            subprocess.run(
                cmd, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, check=True
            )
            durations.append(time.perf_counter() - t)
        results.append(read_case(folder, mode))
        print(mode, round(durations[-1], 3), "seconds", flush=True)
    check(hashlib.sha256(exe.read_bytes()).hexdigest() == digest, "Executable changed")
    check(len(set(t[0]["mbs_revision"] for t in results)) == 1, "Mismatched builds")
    out = compare(results)
    out.update(
        dict(
            seconds=durations,
            revision=results[0][0]["mbs_revision"],
            solver_sha256=digest,
            ratio=durations[1] * 2 / (durations[0] + durations[2]),
        )
    )
    (dest / "summary.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    if not (out["same_plan_counts"] and out["same_seeds"] and out["same_beam_azimuth"]):
        raise SystemExit(
            "Sampling differs between runs. See summary.json before comparing arithmetic."
        )


if __name__ == "__main__":
    main()
