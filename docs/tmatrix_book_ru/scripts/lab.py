"""Reproduce the CPU experiment. Run in docs/tmatrix_book_ru, see README.md."""

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repository", type=Path)
    parser.add_argument("work", type=Path, help="new work directory for the T matrix")
    parser.add_argument("--reuse", action="store_true", help="reuse run.py output")
    parser.add_argument("--data", type=Path, default=Path("data"))
    args = parser.parse_args()
    po = args.repository.resolve() / "experiments" / "po_tmatrix"
    sys.path.insert(0, str(po))
    from project import basis, groups, load, modes
    from run import differences
    from scipy.special import roots_legendre
    from so3 import angular_mean
    from validate import compare, probes

    work = args.work.resolve()
    data = args.data
    if not args.reuse:
        subprocess.run(
            [
                sys.executable,
                "run.py",
                str(work),
                "--ka",
                "10",
                "--lin",
                "160",
                "--lout",
                "20",
                "--nt",
                "256",
                "--nphi",
                "516",
                "--nout",
                "26",
                "--depth",
                "8",
                "--holdouts",
                "32",
                "--qmc-power",
                "12",
            ],
            cwd=po,
            check=True,
        )
    data.mkdir(parents=True, exist_ok=True)
    info = json.loads((work / "run.json").read_text())
    assert [
        info[k]
        for k in (
            "ka",
            "depth",
            "lin",
            "lout",
            "nt",
            "nphi",
            "nout",
            "group",
            "index",
            "wavelength_um",
        )
    ] == [10, 8, 160, 20, 256, 516, 26, "D6h", 1.3116, 0.532]
    for name in ("mueller.csv", "direct.csv", "run.json"):
        shutil.copyfile(work / name, data / name)
    ms, blocks = load(work / "T.npz")
    q = np.load(work / "replicas.npy")
    assert q.shape == (8, 181, 8)
    np.savetxt(
        data / "sem.csv",
        q.std(axis=0, ddof=1) / np.sqrt(len(q)),
        delimiter=",",
        header="M11,M12,M21,M22,M33,M34,M43,M44",
        comments="",
    )
    probe = probes(10, 8, count=32)
    full = np.loadtxt(data / "mueller.csv", skiprows=1, delimiter=",")[:, 1:]
    curves = {}
    with (data / "orders.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "Lin",
                "Lout",
                "Jones_L2_pct",
                "M11_max_pct",
                "angle_deg",
                "back_pct",
                "M11_integral_pct",
                "all_max_pct",
                "delta_to_160_20_pct",
            ]
        )
        for li, lo in [
            (li, lo)
            for lo in (20, 8, 12, 16, 18)
            for li in (20, 28, 40, 56, 80, 112, 160)
        ]:
            # First degrees are contiguous WITHIN each symmetry sector.
            cropped = {}
            for s, h, ids in groups(ms):
                if s < 4:
                    nr = np.count_nonzero(ms[0, ids] <= lo)
                    nc = np.count_nonzero(ms[0, ids] <= li)
                    cropped[s, h] = blocks[s, h][:nr, :nc]
            t = angular_mean(modes(li), cropped)
            curves[f"{li}-{lo}"] = t.tolist()
            if (li, lo) == (160, 20):
                np.testing.assert_allclose(t, full, atol=2e-12, rtol=2e-11)
            diff = differences(t, q)
            field = compare(modes(li), cropped, probe)["jones_L2_pct"]
            ref = q.mean(axis=0)
            peak = np.max(100 * abs(t - ref) / ref[:, :1])
            delta = np.max(100 * abs(t - full) / full[:, :1])
            writer.writerow(
                [
                    li,
                    lo,
                    field,
                    diff["m11_max_pct"],
                    diff["peak_angle"],
                    diff["m11_back_pct"],
                    diff["m11_solid_angle_l1_pct"],
                    peak,
                    delta,
                ]
            )
    with (data / "curves.json").open("w") as f:
        json.dump(curves, f, separators=(",", ":"), allow_nan=False)
    # Discrete orthonormality (both components, full sphere).
    for nphi in (16, 8):
        mu, w = roots_legendre(8)
        theta = np.arccos(mu)[:, None]
        phi = 2 * np.pi * np.arange(nphi)[None, :] / nphi
        b = basis(theta, phi, modes(6))
        weights = np.repeat(w, nphi) * 2 * np.pi / nphi
        gram = np.einsum("pai,p,paj->ij", b.conj(), weights, b, optimize=True)
        err = np.abs(gram - np.eye(len(gram))).max()
        print("nphi", nphi, "Gram max abs", err)
        if nphi == 16:
            assert err < 1e-12
        else:
            assert err > 0.1
    print("OK", data)


if __name__ == "__main__":
    main()
