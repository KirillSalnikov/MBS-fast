"""Build and validate the rectangular physical-optics T-matrix."""

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np

from fields import DEFAULT_ASPECT, PAIRED_LAWS, geometry
from optics import DEFAULT_SHAPE
from project import project, save
from so3 import angular_mean
from validate import compare, direct_average, probes

NAMES = ["M11", "M12", "M21", "M22", "M33", "M34", "M43", "M44"]
ALL_NAMES = [f"M{i}{j}" for i in range(1, 5) for j in range(1, 5)]


def csv(path, x):
    np.savetxt(
        path,
        np.column_stack([np.arange(181), x]),
        delimiter=",",
        header="theta_deg," + ",".join(NAMES if x.shape[1] == 8 else ALL_NAMES),
        comments="",
    )


def differences(t, q):
    mu = q.mean(axis=0)
    sem = q.std(axis=0, ddof=1) / np.sqrt(len(q))
    ref = mu[:, 0]
    diff = 100 * np.abs(t[:, 0] / ref - 1)
    w = np.sin(np.deg2rad(np.arange(181)))
    w[[0, -1]] = 0
    return {
        "m11_solid_angle_l1_pct": float(100 * (abs(t[:, 0] - ref) @ w) / (ref @ w)),
        "m11_max_pct": float(diff.max()),
        "peak_angle": int(diff.argmax()),
        "m11_back_pct": float(diff[-1]),
        "m11_forward_pct": float(diff[0]),
        "reference_sem_at_peak_pct": float(100 * sem[diff.argmax(), 0] / ref[diff.argmax()]),
        "reference_sem_back_pct": float(100 * sem[-1, 0] / ref[-1]),
        "max_abs_normalized": {
            name: float(np.max(abs(t[:, k] / t[:, 0] - mu[:, k] / ref)))
            for k, name in enumerate(NAMES if t.shape[1] == 8 else ALL_NAMES)
            if k
        },
    }


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--ka", type=float, default=10)
    p.add_argument("--depth", type=int, default=8)
    p.add_argument("--lin", type=int, default=56)
    p.add_argument("--lout", type=int, default=20)
    p.add_argument("--nt", type=int, default=112)
    p.add_argument("--nphi", type=int, default=228)
    p.add_argument(
        "--nout",
        type=int,
        default=26,
        help="polar nodes for outgoing projection, azimuth count is twice this",
    )
    p.add_argument(
        "--qmc-power",
        type=int,
        help="validate with eight independent Sobol replicas of 2^power samples",
    )
    p.add_argument("--holdouts", type=int, default=32)
    a = p.parse_args()
    if not (a.ka > 0 and a.depth >= 0 and a.holdouts >= 0 and a.lin >= a.lout >= 3):
        p.error("Check ka, reflection depth and truncation orders")
    if a.nt % 2 or a.nphi % 12 or a.nt <= a.lin or a.nphi <= 2 * a.lin or a.nout <= a.lout:
        p.error("nt must be even and > Lin, nphi divisible by 12 and > 2 Lin, nout > Lout")
    if a.qmc_power is not None and not 0 <= a.qmc_power <= 30:
        p.error("Sobol power must be in [0,30]")
    calculate(a)


def calculate(
    a,
    *,
    index=1.3116,
    wavelength=0.532,
    aspect=DEFAULT_ASPECT,
    shape=DEFAULT_SHAPE,
    mean_only=False,
    build_only=False,
):
    d = a.folder
    d.mkdir(exist_ok=False, parents=True)
    stats = {
        "ka": a.ka,
        "depth": a.depth,
        "lin": a.lin,
        "lout": a.lout,
        "nt": a.nt,
        "nphi": a.nphi,
        "nout": a.nout,
        "height_diameter_um": geometry(a.ka, wavelength, aspect) if shape.kind == 1 else None,
        "shape": shape.info(),
        "group": shape.symmetry.name,
        "aspect": shape.aspect if shape.kind != 1 else aspect,
        "backend": "cpu",
        "diffraction": getattr(a, "diffraction", "surface"),
        "threads": os.environ.get("OMP_NUM_THREADS"),
        "build_only": build_only,
        "mean_only": mean_only,
        "wavelength_um": wavelength,
        "index": index,
        "incidences": shape.symmetry.incidences(a.nt, a.nphi),
        "detectors": 2 * a.nout**2,
    }
    tic = time.perf_counter()
    ms, b, t = project(
        a.ka,
        a.depth,
        a.lin,
        a.nt,
        a.nphi,
        a.nout,
        Lout=a.lout,
        wavelength=wavelength,
        index=index,
        aspect=aspect,
        shape=shape,
        diffraction=stats["diffraction"],
        outgoing_eps=getattr(a, "outgoing_eps", None),
    )
    if stats["diffraction"] in PAIRED_LAWS:
        stats["pair_order"] = a.lout
    if "detectors" in t:
        stats.update(detectors=t["detectors"], outgoing_eps=t["outgoing_epsilon"])
    stats.update(build_seconds=t, T_bytes=sum(v.nbytes for v in b.values()))
    if not mean_only:
        compact = getattr(a, "compact_mirror", False)
        save(d / "T.npz", ms, b, compact_mirror=compact)
        if compact:
            stats.update(compact_mirror=True, T_file_bytes=(d / "T.npz").stat().st_size)
    print("projection", t, flush=True)
    start = time.perf_counter()
    if build_only:
        stats["total_seconds"] = start - tic
        (d / "run.json").write_text(json.dumps(stats, indent=2) + "\n")
        return
    m = angular_mean(ms, b, wavelength=wavelength)
    stats["mean_seconds"] = time.perf_counter() - start
    stats["total_seconds"] = time.perf_counter() - tic
    if not shape.valid_mean(index, m):
        raise ArithmeticError("Invalid averaged intensity")
    csv(d / "mueller.csv", m)
    (d / "run.json").write_text(json.dumps(stats, indent=2) + "\n")
    if a.holdouts:
        stats["held_out"] = dict(
            incidences=a.holdouts,
            random_detectors=256,
            **compare(
                ms,
                b,
                probes(
                    a.ka,
                    a.depth,
                    count=a.holdouts,
                    index=index,
                    wavelength=wavelength,
                    aspect=aspect,
                    shape=shape,
                    diffraction=stats["diffraction"], pair_order=stats.get("pair_order"),
                ),
                wavelength=wavelength,
            ),
        )
    if a.qmc_power is not None:
        start = time.perf_counter()
        q = direct_average(
            a.ka,
            a.depth,
            a.qmc_power,
            index=index,
            wavelength=wavelength,
            aspect=aspect,
            shape=shape,
            diffraction=stats["diffraction"], pair_order=stats.get("pair_order"),
        )
        stats["reference_seconds"] = time.perf_counter() - start
        stats["reference_count"] = 8 * (2**a.qmc_power)
        csv(d / "direct.csv", q.mean(axis=0))
        np.save(d / "replicas.npy", q)
        stats["average_errors"] = differences(m, q)
    (d / "run.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    run()
