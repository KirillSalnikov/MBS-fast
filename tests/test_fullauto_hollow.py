#!/usr/bin/env python3
"""CUDA integration test for the hollow-column FullAuto controller and its restart."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def verify_terms(folder):
    """Reconstruct every stored compensated estimate from native worker files."""
    def read(job):
        args = (job / "command.args").read_text().splitlines()
        i = args.index("--sobol-seed")
        series = (args[i + 2], args[args.index("--haar-focus") + 1],
                  args[args.index("--sobol-offset") + 1] if "--sobol-offset" in args else "0")
        values = np.loadtxt(job / "result/result.dat", skiprows=1, ndmin=2)
        return int(args[i + 1]), series, values, args

    checked = 0
    for metadata in (folder / "jobs").glob("*/cutoff_sources.tsv"):
        n, series, main, _ = read(metadata.parent)
        rows = [r.split() for r in metadata.read_text().splitlines()]
        assert [(d, sign) for d, sign, _ in rows] == [("8", "1"), ("8", "1"), ("8", "-1")]
        combined = np.zeros_like(main[:, 2:])
        for i, (_, sign, path) in enumerate(rows):
            count, subseries, matrix, args = read(Path(path))
            assert subseries == series
            assert count == (n if i == 0 else max(16, n // 8))
            if i == 1:
                assert args[args.index("--cutoff-profile") + 1] == "off"
            else:
                for flag in ("--beam-cutoff-importance", "--trace-cutoff-importance"):
                    assert float(args[args.index(flag) + 1]) == 1e-5
            np.testing.assert_allclose(matrix[:, 0], main[:, 0], atol=1e-10, rtol=0)
            combined += int(sign) * matrix[:, 2:]
        np.testing.assert_allclose(combined, main[:, 2:], rtol=5e-12, atol=1e-11)
        checked += 1
    assert checked >= 8, checked
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("gpu/bin/mbs_po_gpu_float_ds_contour"))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--lattice", action="store_true", help="Force the shifted rank-one rule.")
    parser.add_argument("--require-halves", action="store_true",
                        help="Require sm86 double-single prefix reuse at both depths.")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        grid = Path(work) / "theta.txt"
        grid.write_text("".join(f"{i}\n" for i in range(181)))
        output = Path(work) / "hollow"
        cmd = [str(args.binary.resolve()), "--backend", "cuda", "--method", "po",
               "--particle", "10", "1", ".7", "48.81407483429036", "--k-eq", "20",
               "--ri", "1.3116", "0", "--wavelength-um", ".532", "--max-reflections", "8",
               "--threads", str(args.threads), "--fullauto", ".08", "--fullauto-hollow",
               "--fullauto-theta-start", "181", "--theta-grid-file", str(grid), "--phi-points", "8",
               "--fullauto-pilot", "64", "--fullauto-kernel-count", "64",
               "--fullauto-initial", "512", "--fullauto-min-correction", "256",
               "--fullauto-analytic-controls", "off", "--fullauto-storage", "legacy",
               "--output", str(output), "--close"]
        if args.lattice:
            cmd.extend(["--fullauto-hollow-rule", "lattice"])

        def run():
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if res.returncode:
                raise RuntimeError(res.stdout[-2000:])
            status = json.loads((output / "fullauto_status.json").read_text())
            assert status["status"] == "converged" and status["combined_error95"] <= .08
            assert status["hollow_sampling_rule"] == ("lattice" if args.lattice else "sobol")
            assert status["cutoff_estimator"] == "importance-1e-5_paired_off_min16_v1"
            assert status["cutoff_correction_minimum_count"] == 16
            return status["configuration_fnv1a64"], (output / "mueller_fullauto.dat").read_bytes()

        initial = run()
        with (output / "orientation_budget.csv").open() as fp:
            budget = list(csv.DictReader(fp))
        assert len(budget) == 181
        assert [k for k in budget[0] if k.startswith("N_level")] == ["N_level0", "N_level1"]
        terms = verify_terms(output)
        events = [json.loads(x) for x in (output / "fullauto_history.jsonl").read_text().splitlines()]
        reused = {e["data"]["depth"] for e in events if e["event"] == "level_half_reuse"}
        if args.require_halves:
            assert reused == {4, 8}, reused
        assert run() == initial, "restart changed the recipe or final matrix"
        print(f"PASS hollow fullauto, {terms} compensated jobs, reused depths {sorted(reused)}, restart")


if __name__ == "__main__":
    main()
