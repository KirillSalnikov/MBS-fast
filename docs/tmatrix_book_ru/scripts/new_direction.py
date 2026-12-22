"""One fixed incidence reconstructed from the CPU lab matrix, plus a direct PO check."""

import argparse
import sys
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repository", type=Path)
    parser.add_argument(
        "work", type=Path, help="directory from the unmodified ka=10 lab"
    )
    args = parser.parse_args()
    sys.path.insert(0, str(args.repository.resolve() / "experiments" / "po_tmatrix"))
    from fields import detectors, sample
    from project import excite, load, synthesis
    from validate import m11

    ms, blocks = load(args.work / "T.npz")
    inc = np.deg2rad([[60.0, 15.0]])
    out = np.deg2rad([[60.0, 15.0], [90.0, 75.0], [120.0, 195.0]])
    coeff = excite(ms, blocks, inc, wavelength=0.532)
    j = synthesis(ms, coeff, out)
    grid = detectors(*out.T)
    direct = sample(10, 8, inc, grid, wavelength=0.532)
    print("T matrix", m11(j))
    print("Direct PO", m11(direct))
    print("Jones at the second detector", j[0, 1])


if __name__ == "__main__":
    main()
