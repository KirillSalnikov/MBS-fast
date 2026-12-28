#!/usr/bin/env python3
"""Compare terminal clipping at two depths with two independent hollow traces."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from test_orientation_prefix import integrals, matrix_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("bin/mbs_po"))
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    tolerance = 2.e-6 if args.backend == "cuda" else 1.e-10
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        grid = root / "angles.txt"
        grid.write_text("0\n1\n30\n68\n90\n109\n140\n154\n170\n179\n180\n")
        base = [str(args.binary.resolve()), "--method", "po", "--backend", args.backend,
                "--threads", str(args.threads), "--wavelength-um", ".532",
                "--particle", "10", "1", ".7", "48.81407483429036", "--k-eq", "40",
                "--symmetry", "2", "6", "--haar-alpha", "--sobol-offset", "64",
                "--theta-grid-file", str(grid), "--phi-points", "4", "--close"]
        if args.backend == "cuda":
            base += ["--orientation-pipeline"]
        for label, flags in [
                ("off", ["--ri", "1.3116", "0", "--cutoff-profile", "off"]),
                ("loss", ["--ri", "1.3116", ".002", "--cutoff-profile", "balanced"]),
                ("incoherent", ["--ri", "1.3116", "0", "--cutoff-profile", "off",
                                "--incoherent"])]:
            def trace(name, depth, count, extra=()):
                path = root / (label + "_" + name)
                run = subprocess.run(base + flags + ["--max-reflections", str(depth),
                                     "--sobol-seed", str(count), "8123", *extra,
                                     "--output", str(path)], cwd=root, text=True,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                if run.returncode:
                    raise RuntimeError(run.stdout)
                return str(path / path.name)

            paired = trace("paired", 8, 64, ["--paired-depth", "6",
                                            "--orientation-prefix-output", "32"])
            worst = 0.
            for count, suffix in ((64, ""), (32, "_prefix32")):
                for depth, sub in ((8, ""), (6, "_depth6")):
                    single = trace(f"single_{depth}_{count}", depth, count)
                    shared = paired + suffix + sub
                    reference = np.loadtxt(single + ".dat", skiprows=1)
                    actual = np.loadtxt(shared + ".dat", skiprows=1)
                    assert reference.shape == (11, 18)
                    assert np.isfinite(actual).all() and np.isfinite(reference).all()
                    assert (reference[:, 2] > 0).all() and (actual[:, 2] > 0).all()
                    error = matrix_error(actual, reference)
                    assert error <= tolerance, (label, depth, count, error)
                    worst = max(worst, error)
                    u = integrals(Path(single + "_integrals.tsv"))
                    v = integrals(Path(shared + "_integrals.tsv"))
                    for key in u:
                        difference = abs(u[key] - v[key]) / max(abs(u[key]), 1.e-30)
                        assert difference <= tolerance, (label, depth, count, key, difference)
                        worst = max(worst, difference)
            print(label, "maximum matrix or ratio difference", worst)


if __name__ == "__main__":
    main()
