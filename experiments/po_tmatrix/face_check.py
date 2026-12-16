"""Compare a compressed SO(3) mean with independent, uncompressed output rings."""

import argparse
import json
from pathlib import Path

import numpy as np


def measure(sample, reference):
    if sample.shape != (181, 9) or sample.shape != reference.shape:
        raise ValueError("Expected 181 angles and eight Mueller elements")
    if not np.all(np.isfinite(sample)) or not np.all(np.isfinite(reference)):
        raise ValueError("Non-finite data")
    if not np.array_equal(sample[:, 0], reference[:, 0]) or not np.array_equal(
        sample[:, 0], np.arange(181)
    ):
        raise ValueError("Expected common 0 to 180 degree grids")
    if np.min(reference[:, 1]) <= 0:
        raise ValueError("Expected positive reference intensity")
    w = np.sin(np.deg2rad(sample[:, 0]))
    w[[0, -1]] = 0
    diff = np.abs(sample[:, 1:] - reference[:, 1:])
    err = 100 * diff / reference[:, 1:2]
    i, j = np.unravel_index(err.argmax(), err.shape)
    return {
        "max8_pct": float(err[i, j]),
        "theta_deg": int(i),
        "element": ("M11", "M12", "M21", "M22", "M33", "M34", "M43", "M44")[j],
        "back_M11_pct": float(err[-1, 0]),
        "integral_M11_pct": float(100 * (w @ diff[:, 0]) / (w @ reference[:, 1])),
    }


def compare(folder, cache):
    info = json.loads((folder / "matrix.json").read_text())
    source = json.loads((cache / "rings.json").read_text())
    if "face_ranks" in source or source.get("layout") != 1:
        raise ValueError("The reference must be made from spherical output rings")
    for key in [
        "ka",
        "depth",
        "height_diameter_um",
        "index",
        "wavelength_um",
        "lout",
        "nout",
        "nt",
        "nphi",
        "storage",
    ]:
        if source[key] != info[key]:
            raise ValueError(f"Different settings for {key}")

    def read(f):
        return np.loadtxt(f, delimiter=",", skiprows=1)

    result = measure(read(folder / "mueller.csv"), read(cache / "direct.csv"))
    return {
        "ka": info["ka"],
        "lin": info["lin"],
        "lout": info["lout"],
        "coefficient_and_basis_bytes": info["T_bytes"] + info.get("basis_bytes", 0),
        **result,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("cache", type=Path)
    opts = p.parse_args()
    print(json.dumps(compare(opts.folder, opts.cache), indent=2))
