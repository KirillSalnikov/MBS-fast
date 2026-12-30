#!/usr/bin/env python3
"""Exercise the native deep prism worker, shared prefixes and a failed FullAuto pilot."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--backend", choices=["cpu", "gpu"], default="cpu")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    grid = root / "angles.txt"
    grid.write_text("179.99\n180\n")
    program = [str(args.binary.resolve()), "--method", "po", "--backend", args.backend,
               "--ri", "1.3116", "0", "--wavelength-um", ".532",
               "--particle", "1", "1000", "220.1", "--threads", "4", "--close"]

    def call(tag, extra):
        out = root / tag
        with (root / (tag + ".log")).open("w") as log:
            result = subprocess.run(program + extra + ["--output", str(out)], stdout=log,
                                    stderr=subprocess.STDOUT, timeout=360)
        return out, result.returncode

    fixed = ["--sobol-seed", "64", "373", "--haar-alpha", "--theta-grid-file", str(grid),
             "--phi-points", "4", "--orientation-chunk", "16", "--full-only"]
    matrices = {}
    for d, lower in [(26, None), (192, None), (192, 26), (240, 192)]:
        name = f"n{d}" + (f"_n{lower}" if lower else "")
        out, code = call(name, fixed + ["--max-reflections", str(d)] +
                         (["--paired-depth", str(lower)] if lower else []))
        assert code == 0, name
        high = np.loadtxt(out / (name + ".dat"), skiprows=1)[:, 2:]
        assert np.isfinite(high).all() and (high[:, 0] > 0).all()
        if lower:
            low = np.loadtxt(out / f"{name}_depth{lower}.dat", skiprows=1)[:, 2:]
            for depth, matrix in [(lower, low), (d, high)]:
                if depth in matrices:
                    ref = matrices[depth]
                    err = np.max(np.abs(matrix-ref)/ref[:, 0, None])
                    assert err < (1e-10 if args.backend == "cpu" else 1e-5), (name, err)
        matrices[d] = high
    assert np.abs(matrices[192][-1, 0]/matrices[26][-1, 0] - 1.) > .05
    out, code = call("too_deep", fixed + ["--max-reflections", "241"])
    assert code != 0 and not (out / "too_deep.dat").exists()
    if args.backend == "cpu":
        auto = ["--scattering-grid", "179", "180", "4", "2", "--fullauto", ".01",
                "--fullauto-theta-start", "3", "--fullauto-max-rounds", "1",
                "--max-orientations", "128", "--fullauto-analytic-controls", "off",
                "--fullauto-resources", "off", "--fullauto-cutoffs", "off",
                "--fullauto-mirror", "off", "--fullauto-rotation-symmetry", "off",
                "--fullauto-depth-sharing", "on", "--fullauto-depth-pilot", "32",
                "--fullauto-initial", "64", "--fullauto-orientation-block", "32",
                "--fullauto-depth-start", "26", "--fullauto-depth-max", "26"]
        out, code = call("plateau", auto)
        assert code == 4 and not (out / "final_outputs.fnv").exists()
        selection = json.loads((out / "depth_selection.json").read_text())
        assert selection["production_blocked"] and selection["target_depth"] is None
        assert not selection["pilot_passed"] and not selection["fallback_maximum"]
        assert not (out / "automatic_depth.tsv").exists()
        with (out / "prism_depth_guard.csv").open() as f:
            rows = {float(r["theta_deg"]): r for r in csv.DictReader(f)}
        assert {179., 179.9, 179.99, 180.} <= rows.keys()
        assert rows[180.]["cycle"] == "32" and int(rows[180.]["anchor"]) >= 192
        assert float(rows[180.]["step_upper95"]) < .0025 < float(rows[180.]["depth_to_anchor_upper95"])
    print("PASS deep column, all 16 elements, joint and independent traces", args.backend)


if __name__ == "__main__":
    main()
