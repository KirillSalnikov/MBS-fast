"""Validation against direct, coherent CPU physical optics on withheld directions."""

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from fields import DEFAULT_ASPECT, detectors, sample
from optics import Shape
from project import basis, excite, expand, synthesis

ANGLES = np.arange(181.0)


def m11(j):
    return 0.5 * np.sum(abs(j) ** 2, axis=(-2, -1))


def probes(ka, depth, count=32, ndet=256, seed=521, **optics):
    g = np.random.default_rng(seed)

    def rand(n):
        return np.stack((np.arccos(g.uniform(-1, 1, n)), g.uniform(-np.pi, np.pi, n)), axis=1)

    inc = rand(count)
    out = rand(ndet)
    anti = np.column_stack([np.pi - inc[:, 0], inc[:, 1] + np.pi])
    poles = np.stack([inc, anti], axis=1)
    direct = sample(ka, depth, inc, detectors(*out.T), **optics)
    end = sample(ka, depth, inc, detectors(*poles.reshape(-1, 2).T).reshape(count, 2, 6), **optics)
    return inc, out, poles, direct, end


def compare(ms, b, data, wavelength=0.532):
    inc, out, poles, direct, end = data
    c = excite(ms, b, inc, wavelength=wavelength)
    j = synthesis(ms, c, out)
    bb = basis(*poles.reshape(-1, 2).T, ms[:, : len(c)]).reshape(len(inc), 2, 2, -1)
    pole = np.einsum("ipam,mib->ipab", bb, c)

    def rel(a, v):
        return float(100 * np.linalg.norm(a - v) / np.linalg.norm(v))

    if not np.any(direct) and not np.any(end):
        return {"zero_reference": True, "max_abs_jones": float(max(abs(j).max(), abs(pole).max()))}
    base = m11(end)
    error = np.abs(m11(pole) - base)
    return {
        "jones_L2_pct": rel(j, direct),
        "m11_L1_pct": float(100 * np.abs(m11(j) - m11(direct)).sum() / m11(direct).sum()),
        "forward_m11_L1_pct": float(100 * error[:, 0].sum() / base[:, 0].sum()),
        "back_m11_L1_pct": float(100 * error[:, 1].sum() / base[:, 1].sum()),
        "back_m11_avg_pct": float(100 * (m11(pole)[:, 1].mean() / base[:, 1].mean() - 1)),
    }


def average(ms, b, binary, angles=ANGLES, wavelength=0.532):
    """Call the standalone SO(3) contraction, for six reciprocal elements only."""
    L = int(ms[0, -1])
    az = ms[1, ::2] % 6
    loc = np.zeros(len(az), int)
    for s in range(6):
        loc[az == s] = np.arange(np.count_nonzero(az == s))
    with tempfile.TemporaryDirectory() as name:
        d = Path(name)
        pack = np.zeros((2 * (loc.max() + 1), ms.shape[1]), complex, order="F")
        for ids, block in expand(ms, b):
            rows = ids[: block.shape[0]]
            pack[np.ix_(2 * loc[rows // 2] + 1 - ms[2, rows], ids ^ 1)] = block
        pack.T.tofile(d / "T")
        np.deg2rad(angles).tofile(d / "angles")
        subprocess.run(
            [binary, str(L), str(len(angles)), d / "T", d / "angles", d / "result", "6", "compact"],
            check=True,
            env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
        )
        v = np.fromfile(d / "result").reshape((4, 4, len(angles)), order="F").transpose(2, 0, 1)
        return v * (0.5 * (wavelength / (2 * np.pi)) ** 2)


def plane_detectors(inc, alpha, angles):
    g = detectors(*inc.T)
    d, ep = g[:, :3], g[:, 3:]
    et = np.cross(ep, d)
    u, v = np.cos(alpha), np.sin(alpha)
    a = u[:, None] * et + v[:, None] * ep
    f = u[:, None] * ep - v[:, None] * et
    t = np.deg2rad(angles)[None, :, None]
    s = np.cos(t) * d[:, None, :] + np.sin(t) * a[:, None, :]
    rot = np.stack((u, -v, v, u), axis=1).reshape(-1, 1, 2, 2)
    return np.concatenate([s, np.broadcast_to(f[:, None, :], s.shape)], axis=-1), rot


def elements(j, mirror=True):
    """Eight mirror-allowed entries, or all sixteen in MBS's Stokes convention."""
    if not mirror:
        from so3 import mueller

        v = j.reshape(-1, 4)
        return mueller(v[:, :, None] * v[:, None, :].conj(), False).reshape(*j.shape[:-2], 16)
    a, b, c, d = j.reshape(*j.shape[:-2], 4).transpose(2, 0, 1)
    A, B, C, D = (abs(x) ** 2 for x in (a, b, c, d))
    x, y = a * d.conj(), b * c.conj()
    return np.stack(
        (
            0.5 * (A + B + C + D),
            0.5 * (A - B + C - D),
            0.5 * (A + B - C - D),
            0.5 * (A - B - C + D),
            (x + y).real,
            (x - y).imag,
            -(x + y).imag,
            (x - y).real,
        ),
        axis=-1,
    )


def direct_average(ka, depth, power=10, reps=8, angles=ANGLES, skip=0, **optics):
    from scipy.stats import qmc

    means = []
    sym = optics.get("shape", Shape()).symmetry
    for rep in range(reps):
        x, y, z = qmc.Sobol(3, scramble=True, seed=707 + rep).random_base2(power)[skip:].T
        mu = -x if sym.horizontal else 2 * x - 1
        inc = np.stack((np.arccos(mu), 2 * np.pi * y / sym.azimuths), axis=1)
        data = []
        for start in range(0, len(x), 128):
            I = inc[start : start + 128]
            grid, rot = plane_detectors(I, z[start : start + 128] * 2 * np.pi, angles)
            data.append(elements(sample(ka, depth, I, grid, **optics) @ rot, sym.vertical))
        means.append(np.concatenate(data).mean(axis=0))
    return np.stack(means)


def check_saved():
    """Reload a matrix and compare held-out fields with direct CPU tracing."""
    import argparse
    import json

    from project import load

    p = argparse.ArgumentParser(description=check_saved.__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--count", type=int, default=64)
    p.add_argument("--seed", type=int, default=521)
    args = p.parse_args()
    if args.count < 1:
        p.error("--count must be positive")
    meta = json.loads((args.folder / "run.json").read_text())
    ms, blocks = load(args.folder / "T.npz")
    wavelength = meta["wavelength_um"]
    data = probes(
        meta["ka"],
        meta["depth"],
        args.count,
        256,
        args.seed,
        index=meta["index"],
        wavelength=wavelength,
        aspect=meta.get("aspect") or DEFAULT_ASPECT,
        shape=Shape(**meta.get("shape", {})),
    )
    stats = {
        "ka": meta["ka"],
        "incidences": args.count,
        "random_detectors": 256,
        "seed": args.seed,
        **compare(ms, blocks, data, wavelength=wavelength),
    }
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    check_saved()
