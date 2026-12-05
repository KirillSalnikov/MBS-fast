#!/usr/bin/env python3
"""Compute the paired 180° PO estimates for a randomly oriented SciIce column."""
import argparse
import csv
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.stats import qmc, t

HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "pole_series.csv"
ELEMENTS = ("M11", "M22", "M44", "LDR")


def mueller(jones):
    a, b, c, d = jones.T
    i = np.sum(abs(jones)**2, axis=1) / 2
    q = (abs(a)**2 + abs(d)**2 - abs(b)**2 - abs(c)**2) / 2
    x = (a * d.conj()).real
    y = (b * c.conj()).real
    return np.column_stack((i, (q-x-y)/2, x-y))


def orientation(binary, scales, anchor, size_count, angles, depth):
    u, v = angles
    beta = np.degrees(np.arccos(u))
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        fields = work / "fields"
        output = work / "native"
        # Each process owns one pose and two private output files.
        env = {k: v for k, v in os.environ.items() if not k.startswith("MBS_")}
        env.update(MBS_RECIPROCAL_POLE_FIELDS=str(fields), MBS_RECIPROCAL_POLE_SCALES=str(scales),
                   MBS_FORCE_TRACK_IDS="1", OMPI_MCA_ess_singleton_isolated="1", OMP_NUM_THREADS="1")
        cmd = [str(binary), "--method", "po", "--backend", "cpu", "--particle", "1", "1", ".7",
               "--k-eq", str(anchor), "--ri", "1.3116", "0", "--wavelength-um", ".532",
               "--max-reflections", str(depth), "--fixed-orientation", str(beta), str(60*v),
               "--scattering-grid", "179.99", "180", "1", "1", "--cutoff-profile", "off",
               "--threads", "1", "--allow-experimental-environment", "--output", str(output), "--close"]
        p = subprocess.run(cmd, env=env, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if p.returncode:
            raise RuntimeError(f"pose beta={beta}, gamma={60*v}: {p.stdout[-2500:]}")
        if not fields.is_file():
            raise RuntimeError("CPU executable did not emit reciprocal fields. Build this experimental branch.")
        data = np.loadtxt(fields, ndmin=2)
        if data.shape != (size_count,16) or not np.isfinite(data).all():
            raise ValueError(f"invalid pole fields at beta={beta}, gamma={60*v}")
        raw, missing = np.split(data.view(np.complex128), 2, axis=1)
        z = raw + missing
        reciprocal = z[:, [0,2,1,3]] * np.array([1,-1,-1,1])
        paired = np.stack((mueller(raw), mueller((z+reciprocal)/2)), axis=1)
        native = np.loadtxt(output / "native.dat", skiprows=1, ndmin=2)[-1]
        if native[0] != 180:
            raise ValueError("native output is not at the backscatter pole")
        return paired, native[3]


def with_ldr(m):
    i, q = m[...,0], m[...,1]
    return np.concatenate((m, ((i-q)/(i+q))[...,None]), axis=-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=HERE.parents[1] / "cpu/bin/mbs_po_mpi")
    parser.add_argument("--ka", nargs="+", type=float, help="size parameters of the equal-volume sphere (default: all 200 published nodes)")
    parser.add_argument("--poses-per-seed", type=int, default=512, help="power of two")
    parser.add_argument("--seeds", type=int, default=8, help="independent scrambled Sobol replicas")
    parser.add_argument("--workers", type=int, default=4, help="concurrent single-threaded CPU processes")
    parser.add_argument("--depth", type=int, default=20, help="maximum internal reflections")
    parser.add_argument("--output", type=Path, required=True, help="CSV file for both estimates and orientation uncertainty")
    args = parser.parse_args()
    n = args.poses_per_seed
    if n < 1 or n & (n-1) or args.seeds < 2 or args.workers < 1 or args.depth < 1:
        parser.error("use a power-of-two pose count, at least two seeds, and positive workers/depth")
    if args.ka is None:
        with REFERENCE.open() as f:
            ka = np.array([float(row["ka"]) for row in csv.DictReader(f)])
    else:
        ka = np.array(args.ka)
    if not (np.isfinite(ka) & (ka > 0)).all():
        parser.error("size parameters must be finite and positive")
    if args.output.resolve() == REFERENCE:
        parser.error("choose an output other than the published reference")
    # Geometry scale used by the original series. Any node is valid by similarity.
    anchor = np.argmin(abs(ka - 40.1636253891409))
    estimates = []
    binary = args.binary.resolve()
    with tempfile.TemporaryDirectory() as work, ThreadPoolExecutor(args.workers) as pool:
        scales = Path(work) / "scales"
        np.savetxt(scales, ka/ka[anchor], fmt="%.17g")
        def compute(angles):
            pair, native = orientation(binary, scales, ka[anchor], len(ka), angles, args.depth)
            np.testing.assert_allclose(pair[anchor,0,0], native, rtol=3e-6, atol=2e-10)
            return pair
        for seed in range(args.seeds):
            angles = qmc.Sobol(2, scramble=True, seed=50621+seed).random_base2(n.bit_length()-1)
            estimates.append(np.mean(list(pool.map(compute, angles)), axis=0))
    estimates = np.asarray(estimates)
    means = with_ldr(estimates.mean(axis=0))
    leave_one_out = with_ldr((estimates.sum(axis=0) - estimates) / (args.seeds-1))
    halfwidth = t.ppf(.975, args.seeds-1) * np.sqrt(args.seeds-1) * leave_one_out.std(axis=0)
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile("w", dir=args.output.parent, delete=False, newline="") as f:
        writer = csv.writer(f)
        columns = [f"{method}_{name}{suffix}" for method in ("before","after")
                   for name in ELEMENTS for suffix in ("","_95_halfwidth")]
        writer.writerow(["ka","poses","max_internal_reflections",*columns])
        for i,k in enumerate(ka):
            fields = np.stack((means[i],halfwidth[i]), axis=-1).ravel()
            writer.writerow([k, n*args.seeds, args.depth, *fields])
    os.replace(f.name, args.output)


if __name__ == "__main__":
    main()
