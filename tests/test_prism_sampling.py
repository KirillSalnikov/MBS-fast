#!/usr/bin/env python3
"""Compare solid-column packets with standalone evaluations at fixed Sobol indices."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from test_orientation_prefix import integrals, matrix_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--tolerance", type=float)
    parser.add_argument("--azimuth", action="store_true", help="Also sample detector azimuth")
    parser.add_argument("--pair-bins", type=int, default=0, help="Enable coherent pair control")
    args = parser.parse_args()
    if args.pair_bins:
        args.azimuth = True
    tol = args.tolerance or (3.e-10 if args.backend == "cpu" else 3.e-6)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        # kD=355.74. 177.3 is in the overlap, 179.99 is fully focused.
        angles = [0., 37., 150., 165., 176., 177.3, 179.9, 179.99, 180.]
        base = [str(args.binary.resolve()), "--method", "po", "--backend", args.backend,
                "--particle", "1", "55.2", "30.12", "--ri", "1.3116", ".00042",
                "--wavelength-um", ".532", "--symmetry", "2", "6", "--threads", "2",
                "--max-reflections", "8", "--cutoff-profile", "off", "--close",
                "--haar-alpha", "--orientation-chunk", "13"]
        if args.azimuth:
            base.append("--prism-azimuth")
        if args.pair_bins:
            base += ["--pair-control", str(args.pair_bins)]
        if args.backend == "cuda":
            base.append("--orientation-pipeline")

        def run(name, theta=angles, count=64, offset=512, phi=16, focus=True, mirror=True, extra=()):
            grid = root / (name+".grid")
            grid.write_text("".join(f"{a}\n" for a in theta))
            folder = root / name
            cmd = base + ["--theta-grid-file", str(grid), "--phi-points", str(phi),
                          "--sobol-seed", str(count), "9013", "--sobol-offset", str(offset),
                          "--output", str(folder), *extra]
            cmd.append("--mirror-gamma" if mirror else "--haar-mirror-audit")
            if focus:
                cmd.append("--prism-backscatter")
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if res.returncode:
                raise RuntimeError(res.stdout[-2000:])
            if args.pair_bins:
                assert "Prism pair control: FEM" in res.stdout
            if focus:
                assert "Prism Haar incidence v1" in res.stdout
            return str(folder / name)

        errors = []

        def matrix(stem):
            data = np.loadtxt(stem + ".dat", skiprows=1)
            assert np.isfinite(data).all() and (data[:, 2] > 0).all(), (stem,data[:, 2])
            return data

        def check(a, b, limit=tol):
            err = matrix_error(a, b)
            assert err < limit, (err, limit)
            errors.append(err)

        def rows(ref, part, indices):
            a, b = matrix(ref)[indices], matrix(part)
            # dOmega depends on neighbouring theta, the matrix must not.
            b[:, 1] = a[:, 1]
            check(a, b)

        def scalars(ref, part):
            a, b = [integrals(Path(p+"_integrals.tsv")) for p in (ref, part)]
            for key in a:
                assert np.isclose(a[key], b[key], rtol=tol, atol=1e-12), (key, a, b)

        mixed = run("mixed", extra=["--orientation-prefix-output", "8,16,32"])
        plain = run("ordinary", focus=False)
        check(matrix(mixed)[:5], matrix(plain)[:5])
        scalars(plain, mixed)
        assert np.max(abs(matrix(mixed)[-1, 2:] - matrix(plain)[-1, 2:])) > 1.e-6 * matrix(plain)[-1, 2]
        for j, idx in enumerate(([0, 1, 2], [6, 7, 8], [5, 6], [4, 5], [2, 8], [0, 5, 7, 8])):
            rows(mixed, run("sub"+str(j), [angles[i] for i in idx]), idx)
        for n in (8, 16, 32):
            part = run(f"part{n}", count=n)
            check(matrix(mixed+f"_prefix{n}"), matrix(part))
            scalars(mixed+f"_prefix{n}", part)
        halves = matrix(mixed+"_prefix32")
        halves[:, 2:] += matrix(run("tail", count=32, offset=544))[:, 2:]
        halves[:, 2:] *= .5
        check(matrix(mixed), halves)
        # Reflection can alter polygon clipping at grazing incidence. Gate
        # the focused packet against the discrepancy on the same plain net.
        paired_plain = matrix(run("plain_m", mirror=False, focus=False))
        baseline = matrix_error(matrix(plain), paired_plain)
        assert baseline < max(tol, 1.e-6), baseline
        check(matrix(mixed), matrix(run("mirror", mirror=False)), max(tol, 1.05*baseline, 5.e-9))
        paired = run("paired", extra=["--paired-depth", "6", "--orientation-prefix-output", "32"])
        check(matrix(mixed), matrix(paired))
        base[base.index("--max-reflections")+1] = "6"
        lower = run("lower", extra=["--orientation-prefix-output", "32"])
        for suffix in ("", "_prefix32"):
            check(matrix(lower+suffix), matrix(paired+suffix+"_depth6"))
            scalars(lower+suffix, paired+suffix+"_depth6")
        base[base.index("--max-reflections")+1] = "8"
        phi = run("wide", extra=["--phi-subrules", "4,8"])
        for p in (4, 8):
            check(matrix(str(Path(phi).parent/f"phi_{p}"/"wide")), matrix(run("phi"+str(p), phi=p)))
        controls = ["--analytic-facet-average", "--analytic-shadow-control", "circular",
                    "--analytic-mean-cache", str(root/"analytic")]
        # Adding TWO controls at unit coefficient can give signed estimates
        # on very short prefixes. Include the same tiny-prefix checks for
        # the pair control above; test the joint estimators at longer N.
        counts = (128, 256, 512) if args.pair_bins else (8, 16, 32)
        shared = run("control", count=2*counts[-1],
                     extra=controls+["--orientation-prefix-output", ",".join(map(str, counts))])
        for n in counts:
            ref = run("control"+str(n), count=n, extra=controls)
            part = shared+f"_prefix{n}"
            check(matrix(part), matrix(ref))
            x, y = [np.loadtxt(p+"_analytic_facets.tsv", skiprows=1) for p in (part, ref)]
            assert np.max(abs(x[:, 1:8]-y[:, 1:8])/y[:, 1:2]) < tol
        print(f"PASS {args.backend} prism, {len(errors)} matrix comparisons, max error {max(errors):.3g}")


if __name__ == "__main__":
    main()
