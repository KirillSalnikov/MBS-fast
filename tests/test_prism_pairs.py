#!/usr/bin/env python3
"""Independent FEM reference for the *difference*, not the MBS solution."""
import argparse
import re
from pathlib import Path
import subprocess
import tempfile

import numpy as np


# Values from the original eik::PairControl, FEM 6356149, whole caps,
# --fast --pair-control 64 --pair-depth 6 --low-depth 6, tau=1e-7.
# A reference driver called MirrorControl::restore/remove on the MBS
# Sobol nodes with the two incidence densities and the v2 azimuth map.
# At 177.3 the reference includes the deterministic shoulder factor.
CELLS = [0, 1, 4, 5, 10, 11, 14, 15]
MODEL = {
    37: [14.94705669845, -1.994999112243, -1.994999112243, 15.42638429097,
         13.9297264652, -2.03377408006, 2.03377408006, 13.45039887268],
    150: [6.832400189749, 1.423025254499, .5177149291097, 1.891177466558,
          3.024482676244, -1.452792437957, -.08098302710978, 6.973968288388],
    165: [3.452668900637, .7646056227724, .6984879034204, -3.338499469211,
          -2.128442804535, -.33595659198, -.004274170852212, 3.730687272941],
    176: [12.5125793322, 2.369800022878, 3.169999035997, 4.454242831542,
          -8.27622050598, 1.756377961461, -.431747891539, -.4330595249531],
    177.3: [8.721556824891, 5.216752510607, 6.367774985932, 8.986398547491,
            -3.473176456116, -.2734898119217, .1740068025119, -3.738086977084],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--tolerance", type=float, default=3.e-8)
    args = parser.parse_args()
    angles = [0, *sorted(MODEL), 179.9, 179.99, 180]
    expected = np.zeros((len(angles), 16))
    for angle, row in MODEL.items():
        expected[angles.index(angle), CELLS] = row
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        grid = root / "angles"
        grid.write_text("".join(f"{angle}\n" for angle in angles))
        base = [str(args.binary.resolve()), "--backend", args.backend, "--method", "po",
                "--particle", "1", "55.2", "30.12", "--ri", "1.3116", ".00042",
                "--wavelength-um", ".532", "--trace-cutoff-jones", "1e-7",
                "--max-reflections", "8", "--threads", "4", "--symmetry", "2", "6",
                "--mirror-gamma", "--haar-alpha", "--sobol-seed", "64", "129064",
                "--theta-grid-file", str(grid), "--phi-points", "16", "--close",
                "--prism-backscatter"]
        if args.backend == "cuda":
            base.append("--orientation-pipeline")

        def run(name, flags, valid):
            folder = root / name
            p = subprocess.run([*base, *flags, "--output", str(folder)],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
            if not valid:
                assert p.returncode and "--pair-control" in p.stdout, p.stdout[-500:]
                return
            assert p.returncode == 0, p.stdout[-1200:]
            suffix = ""
            if "--orientation-prefix-output" in flags:
                suffix = "_prefix64"
                if args.backend == "cuda" and "--pair-control" in flags:
                    assert re.search(r"gpu_rows=[1-9]", p.stdout), p.stdout[-2400:]
            data = np.loadtxt(folder / (name + suffix + ".dat"), skiprows=1)
            assert np.isfinite(data).all() and (data[:, 2] > 0).all()
            assert np.allclose(data[:, 0], angles, rtol=0., atol=1e-11)
            return data[:, 2:]

        run("noaz", ["--pair-control", "64"], False)
        base.append("--prism-azimuth")
        for size in (0, 7, 513):
            run("range" + str(size), ["--pair-control", str(size)], False)
        raw = run("none", [], True)
        result = run("pair", ["--pair-control", "64"], True)
        diff = np.abs(result-raw-expected)/raw[:, :1]
        worst = np.unravel_index(diff.argmax(), diff.shape)
        error = float(diff[worst])
        assert error <= args.tolerance, (angles[worst[0]], worst[1], error, diff.max(1))
        # A larger population exercises the CUDA tile kernel. Compare the
        # exact prefix of 64 against the same independent CPU fixture.
        base[base.index("--sobol-seed")+1] = "2048"
        both = ["--orientation-prefix-output", "64"]
        unadjusted = run("raw-prefix", both, True)
        corrected = run("pair-prefix", [*both, "--pair-control", "64"], True)
        tiled = np.max(np.abs(corrected-unadjusted-expected)/raw[:, :1])
        assert tiled <= args.tolerance, tiled
        print(f"PASS {args.backend} prism pairs vs FEM, worst |delta|/M11 {error:.3g}, tile {tiled:.3g}")


if __name__ == "__main__":
    main()
