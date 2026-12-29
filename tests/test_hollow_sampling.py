#!/usr/bin/env python3
"""Check hollow Haar weights, mirror partners, controls and saved orientation prefixes."""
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
    parser.add_argument("--lattice", action="store_true")
    args = parser.parse_args()
    tolerance = 3e-6 if args.backend == "cuda" else 3e-10
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        grid = root / "angles.txt"
        grid.write_text("0\n5\n16\n22\n60\n100\n140\n178\n180\n")
        base = [str(args.binary.resolve()), "--method", "po", "--backend", args.backend,
                "--particle", "10", "1", ".7", "48.81407483429036", "--k-eq", "20",
                "--symmetry", "2", "6", "--ri", "1.3116", "0", "--wavelength-um", ".532",
                "--theta-grid-file", str(grid), "--phi-points", "16", "--threads", "2",
                "--max-reflections", "4", "--cutoff-profile", "off", "--close",
                "--haar-alpha", "--sobol-offset", "512", "--orientation-chunk", "13",
                "--haar-focus", ".68,.53,.04,.05,.79,.64,.18,.23,4"]
        if args.lattice:
            base[-1] = "rank1-v1," + base[-1]
        if args.backend == "cuda":
            base.append("--orientation-pipeline")

        def run(name, n, *options, mirror=True):
            output = root / name
            cmd = base + ["--sobol-seed", str(n), "9013", "--output", str(output), *options]
            cmd.append("--mirror-gamma" if mirror else "--haar-mirror-audit")
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if res.returncode:
                raise RuntimeError(res.stdout[-2000:])
            return str(output / name)

        def compare(first, second, controls=False, matrix_tol=tolerance):
            a, b = [np.loadtxt(p + ".dat", skiprows=1) for p in (first, second)]
            err = matrix_error(a, b)
            assert err < matrix_tol, (first, second, err)
            x, y = [integrals(Path(p + "_integrals.tsv")) for p in (first, second)]
            for key in x:
                assert np.isclose(x[key], y[key], rtol=tolerance, atol=1e-12), (key, x, y)
            if controls:
                x, y = [np.loadtxt(p + "_analytic_facets.tsv", skiprows=1) for p in (first, second)]
                np.testing.assert_array_equal(x[:, 0], y[:, 0])
                # The two means, two sampled controls and their weights
                # are separate from the FP32 Mueller reduction.
                idx = [2, 3, 4, 5, 10, 11]
                np.testing.assert_allclose(x[:, idx], y[:, idx], rtol=2e-10, atol=1e-12)
                for rows in (x, y):
                    raw = rows[:, 1]
                    sampled = (rows[:, 4:6] * rows[:, 10:12]).sum(1)
                    mean = (rows[:, 2:4] * rows[:, 10:12]).sum(1)
                    np.testing.assert_allclose(rows[:, 6], raw - sampled, rtol=2e-13, atol=2e-12)
                    np.testing.assert_allclose(rows[:, 7], raw + mean - sampled, rtol=2e-13, atol=2e-12)
                # The residual can cross zero, so measure all three
                # differences in units of raw M11, just as in FullAuto.
                rel = abs(x[:, [1, 6, 7]] - y[:, [1, 6, 7]]) / y[:, 1:2]
                assert np.max(rel) < tolerance, (first, second, np.max(rel))

        # Mirroring reruns clipping and the phase calculation. Even the
        # uniform FP64 rule differs by a few 1e-9 in this geometry. Saved
        # prefixes below must still match independent runs more tightly.
        compare(run("paired", 32, mirror=False), run("reconstructed", 32),
                matrix_tol=max(5e-9, tolerance))
        for use_controls in (False, True):
            flags = (["--analytic-facet-average", "--analytic-shadow-control", "circular",
                      "--analytic-mean-cache", str(root / "means.cache")] if use_controls else [])
            shared = run(f"shared{int(use_controls)}", 64, "--orientation-prefix-output", "8,16,32", *flags)
            for n in (8, 16, 32, 64):
                direct = run(f"direct{int(use_controls)}_{n}", n, *flags)
                compare(shared + (f"_prefix{n}" if n < 64 else ""), direct, use_controls)
        print(f"PASS {args.backend} weighted hollow mirror and 8 prefix/control comparisons")


if __name__ == "__main__":
    main()
