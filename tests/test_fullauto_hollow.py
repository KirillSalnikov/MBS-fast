#!/usr/bin/env python3
"""CUDA integration test for the hollow-column FullAuto controller and its restart."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def verify_terms(folder, depth=8):
    """Reconstruct every stored compensated estimate from native worker files."""
    def read(job):
        args = (job / "command.args").read_text().splitlines()
        i = args.index("--sobol-seed")
        series = (args[i + 2], args[args.index("--haar-focus") + 1],
                  args[args.index("--sobol-offset") + 1] if "--sobol-offset" in args else "0")
        values = np.loadtxt(job / "result/result.dat", skiprows=1, ndmin=2)
        return int(args[i + 1]), series, values, args

    deep = depth > 8
    floor, divisor = (2, 512) if deep else (16, 8)
    kind = "jones" if deep else "importance"
    threshold = 1e-6 if deep else 1e-5
    checked = 0
    for metadata in (folder / "jobs").glob("*/cutoff_sources.tsv"):
        n, series, main, _ = read(metadata.parent)
        rows = [r.split() for r in metadata.read_text().splitlines()]
        assert [(d, sign) for d, sign, _ in rows] == [(str(depth), s) for s in ("1", "1", "-1")]
        combined = np.zeros_like(main[:, 2:])
        for i, (_, sign, path) in enumerate(rows):
            count, subseries, matrix, args = read(Path(path))
            assert subseries == series
            assert count == (n if i == 0 else max(floor, n // divisor))
            if i == 1:
                assert args[args.index("--cutoff-profile") + 1] == "off"
            else:
                for flag in ("--beam-cutoff-" + kind, "--trace-cutoff-" + kind):
                    assert float(args[args.index(flag) + 1]) == threshold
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
    parser.add_argument("--depth", type=int, default=8, choices=range(8, 31))
    parser.add_argument("--lattice", action="store_true", help="Force the shifted rank-one rule.")
    parser.add_argument("--require-halves", action="store_true",
                        help="Require sm86 double-single prefix reuse at both depths.")
    parser.add_argument("--large-prefix", action="store_true",
                        help="Exercise a saved half with 1024 orientations on a narrow grid at depth 12.")
    args = parser.parse_args()
    if args.large_prefix and (args.depth != 12 or not args.lattice):
        parser.error("--large-prefix requires --depth 12 --lattice")
    stride = 6 if args.large_prefix else 1
    rows = len(range(0, 181, stride))
    with tempfile.TemporaryDirectory() as work:
        grid = Path(work) / "theta.txt"
        grid.write_text("".join(f"{i}\n" for i in range(0, 181, stride)))
        output = Path(work) / "hollow"
        cmd = [str(args.binary.resolve()), "--backend", "cuda", "--method", "po",
               "--particle", "10", "1", ".7", "48.81407483429036", "--k-eq", "40" if args.large_prefix else "20",
               "--ri", "1.3116", "0", "--wavelength-um", ".532", "--max-reflections", str(args.depth),
               "--threads", str(args.threads), "--fullauto", ".08", "--fullauto-hollow",
               "--fullauto-theta-start", str(rows), "--theta-grid-file", str(grid), "--phi-points", "8",
               "--fullauto-pilot", "64", "--fullauto-kernel-count", "64",
               "--fullauto-initial", "512", "--fullauto-min-correction", "2048" if args.large_prefix else "256",
               "--fullauto-analytic-controls", "off", "--fullauto-storage", "legacy",
               "--output", str(output), "--close"]
        if args.large_prefix:
            cmd.extend(["--fullauto-resources", "off", "--orientation-chunk", "16"])
        if args.lattice:
            cmd.extend(["--fullauto-hollow-rule", "lattice"])

        def run():
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if res.returncode:
                raise RuntimeError(res.stdout[-2000:])
            status = json.loads((output / "fullauto_status.json").read_text())
            assert status["status"] == "converged" and status["combined_error95"] <= .08
            assert status["hollow_sampling_rule"] == ("lattice" if args.lattice else "sobol")
            assert status["target_depth"] == args.depth
            if args.depth == 8:
                assert status["cutoff_estimator"] == "importance-1e-5_paired_off_min16_v1"
                assert status["cutoff_correction_minimum_count"] == 16
                assert status["cutoff_correction_fraction"] == 1 / 8
            else:
                assert status["cutoff_estimator"] == "jones-1e-6_paired_off_deep_m2_div512_v1"
                assert status["cutoff_correction_minimum_count"] == 2
                assert status["cutoff_correction_fraction"] == 1 / 512
            return status["configuration_fnv1a64"], (output / "mueller_fullauto.dat").read_bytes()

        initial = run()
        with (output / "orientation_budget.csv").open() as fp:
            budget = list(csv.DictReader(fp))
        assert len(budget) == rows
        assert [k for k in budget[0] if k.startswith("N_level")] == ["N_level0", "N_level1"]
        terms = verify_terms(output, args.depth)
        events = [json.loads(x) for x in (output / "fullauto_history.jsonl").read_text().splitlines()]
        reused = {e["data"]["depth"] for e in events if e["event"] == "level_half_reuse"}
        if args.require_halves:
            assert reused == {4, args.depth}, reused
            if args.large_prefix:
                saved = {e["data"]["depth"] for e in events
                         if e["event"] == "level_half_reuse" and e["data"]["count"] == 1024}
                assert saved == {4, args.depth}, saved
        assert run() == initial, "restart changed the recipe or final matrix"
        print(f"PASS hollow fullauto, {terms} compensated jobs, reused depths {sorted(reused)}, restart")


if __name__ == "__main__":
    main()
