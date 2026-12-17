"""Paired, randomized Sobol corrections to a coherent PO orientation mean."""

import json
import subprocess
import sys
import time

import numpy as np
from scipy.stats import qmc, t

from fields import _command
from run import csv
from so3 import ANGLES
from validate import elements, plane_detectors


def planes(ka, depth, inc, grid, *, lower=None, beam_importance=0.0, **optics):
    """Trace one plane per incidence, optionally sharing the two depth sums.

    stdin: two uint64 sizes, [n,2] incidents and [n,points,6] FP64 detectors.
    stdout: [levels,n,points,2,2] complex128, deepest level first.
    """
    cmd = _command(ka, depth, beam_importance=beam_importance, **optics)
    if lower is not None and (not 0 <= lower < depth or optics["shape"].kind != 1):
        raise ValueError("paired depth requires a convex column and 0 <= lower < depth")
    cmd.extend(["--planes", str(-1 if lower is None else lower)])
    n, points, dim = grid.shape
    if (
        dim != 6
        or inc.shape != (n, 2)
        or not 1 <= n <= 4096
        or not 1 <= points <= 181 * 64
        or n * points > 1 << 20
    ):
        raise ValueError("invalid plane batch")
    buf = np.array([n, points], np.uint64).tobytes() + np.asarray(inc, np.float64).tobytes()
    proc = subprocess.run(
        cmd, input=buf + np.asarray(grid, np.float64).tobytes(), stdout=subprocess.PIPE, check=True
    )
    data = np.frombuffer(proc.stdout, np.complex128)
    if not np.isfinite(data).all():
        raise FloatingPointError("nonfinite PO field")
    return data.reshape(1 + int(lower is not None), n, points, 2, 2)


def directions(n, streams, sym):
    # Uniform on the rotation group, reduced only by the actual point group.
    pts = np.stack([stream.random(n) for stream in streams], axis=1)
    x, y, z = pts.transpose(2, 0, 1)
    mu = -x if sym.horizontal else 2 * x - 1
    return np.stack((np.arccos(mu), 2 * np.pi * y / sym.azimuths, 2 * np.pi * z), axis=-1)


def roll_mean(field, rot, width, sym):
    # The average is over Mueller matrices, not Jones amplitudes.
    j = field.reshape(-1, width, 2, 2) @ rot
    v = elements(j, sym.vertical)
    return v.reshape(len(field), -1, width, v.shape[-1]).mean(axis=1)


def collect(a, optics, counts, seed, control=None, *, control_only=False):
    """Each larger Sobol prefix visits only the angles still needing work."""
    sym = optics["shape"].symmetry
    streams = [qmc.Sobol(3, scramble=True, seed=seed + i) for i in range(a.replicas)]
    totals = np.zeros((2, a.replicas, len(ANGLES), 8 if sym.vertical else 16))
    prev = 0
    for stop in np.unique(counts[counts > 0]):
        ids = np.flatnonzero(counts >= stop)
        if not control_only:
            print(
                f"hybrid seed={seed}  incidence prefix {prev}..{stop}  "
                f"angles={len(ids)}  scrambles={a.replicas}  rolls={a.rolls}",
                flush=True,
                file=sys.stderr,
            )
        # Sobol prefixes can grow to millions. Keep a bounded number of
        # incidence triples and detector rows in memory at once.
        batch = min(512 if control is None else control.batch, 131072 // (len(ids) * a.rolls))
        for first in range(prev, stop, 256):
            points = directions(min(256, stop - first), streams, sym).reshape(-1, 3)
            for start in range(0, len(points), batch):
                part = points[start : start + batch]
                inc = part[:, :2]
                # Randomly shifted equally spaced rolls share a single ray tree.
                roll = (part[:, 2, None] + 2 * np.pi * np.arange(a.rolls)) / a.rolls
                grid, rot = plane_detectors(
                    np.repeat(inc, a.rolls, axis=0), roll.ravel(), ANGLES[ids]
                )
                grid = grid.reshape(len(inc), -1, 6)
                replica = np.arange(start, start + len(part)) % a.replicas
                index = (replica[:, None], ids)
                if not control_only:
                    levels = planes(
                        a.ka,
                        a.depth,
                        inc,
                        grid,
                        lower=a.depth_pair,
                        beam_importance=a.beam_importance,
                        **optics,
                    )
                    for k, field in enumerate(levels):
                        np.add.at(totals[k], index, roll_mean(field, rot, len(ids), sym))
                if control is not None:
                    field = control.field(inc, grid)
                    np.add.at(totals[1], index, roll_mean(field, rot, len(ids), sym))
        prev = stop
    return totals / np.maximum(counts, 1)[None, None, :, None]


def half_width(values, quantile=0.975):
    """Pointwise two-sided Student half-width across independent scrambles."""
    n = len(values)
    return t.ppf(quantile, n - 1) * values.std(axis=0, ddof=1) / np.sqrt(n)


def fieller(values, quantile=0.975):
    """FullAuto.cpp Estimate: distance to the farther endpoint for Mij/M11.

    Shift the Fieller quadratic to the observed ratio. A denominator
    compatible with zero is unresolved, even if the raw error looks small.
    """
    n = len(values)
    m = values.mean(axis=0)
    q = t.ppf(quantile, n - 1) ** 2 / (n * (n - 1))
    center = values - m
    h = center[:, :, :1]
    ratio = np.divide(m, m[:, :1], out=np.zeros_like(m), where=m[:, :1] > 0)
    z = center - ratio * h
    aa = m[:, :1] ** 2 - q * (h * h).sum(0)
    cross = q * (z * h).sum(0)
    radius = np.sqrt(np.maximum(0, cross**2 + aa * q * (z * z).sum(0)))
    result = np.full_like(m, np.inf)
    np.divide(abs(cross) + radius, aa, out=result, where=(aa > 0) & (m[:, :1] > 0))
    result[:, 0] = 0.0
    return result


def score(delta, scale):
    widths = half_width(delta).max(axis=1)
    return np.divide(widths, scale, out=np.full_like(widths, np.inf), where=scale > 0)


def allocate(errors, pilot_n, cap, eps):
    # 1/sqrt(N) is a planning model only. Acceptance uses fresh scrambles.
    # Reserve a factor two in half-width for uncertainty of the pilot.
    ratio = np.minimum(2 * errors / eps, np.sqrt(cap / pilot_n))
    want = np.clip(pilot_n * ratio**2, min(cap, pilot_n), cap)
    return np.minimum(cap, 1 << np.ceil(np.log2(want)).astype(int))


def assessment(high, low, analytic, matched):
    # At most two production looks per theta. Split the nominal 5% error
    # probability equally between them. The second sample is always fresh.
    delta = high - low
    correction = delta.mean(axis=0)
    estimate = high.mean(axis=0) if analytic is None else analytic + correction
    if not np.isfinite(estimate).all():
        raise ArithmeticError("nonfinite prediction")
    scale = np.ones(len(ANGLES)) if matched else estimate[:, 0]
    widths = half_width(delta, 0.9875)
    final = np.divide(widths.max(axis=1), scale, out=np.full_like(scale, np.inf), where=scale > 0)
    ratios = None
    if analytic is not None and not matched:
        ratios = fieller(analytic + delta, 0.9875)
        final = np.maximum(final, ratios.max(axis=1))
    return final, scale, correction, estimate, widths, ratios


def calculate(a, optics):
    tic = time.perf_counter()
    d = a.folder
    d.mkdir(exist_ok=False, parents=True)
    plan = np.full(len(ANGLES), a.pilot_per_seed)
    seed = a.hybrid_seed
    target, shallow = collect(a, optics, plan, seed)
    pilot_time = time.perf_counter() - tic
    matched = optics["index"] == 1 and not optics["shape"].kappa
    scale = np.ones(len(ANGLES)) if matched else target.mean(axis=0)[:, 0]
    control = None
    tests = []
    analytic = None
    if a.depth_pair is None:
        from hybrid_control import build, candidates

        # The pilot PO data are common to all tested orders. The final
        # correction uses a disjoint set of randomized Sobol sequences.
        for recipe in candidates(a, optics):
            start = time.perf_counter()
            control = build(a, recipe, optics)
            _, shallow = collect(a, optics, plan, seed, control, control_only=True)
            err = score(target - shallow, scale)
            tests.append(
                dict(
                    **control.summary,
                    seconds=time.perf_counter() - start,
                    pilot_worst=float(err.max()) if np.isfinite(err).all() else None,
                )
            )
            if 2 * err.max() <= a.hybrid * np.sqrt(a.max_per_seed / a.pilot_per_seed):
                break
            if not recipe["last"]:
                del control
        analytic = control.mean(a, d)
        if not optics["shape"].valid_mean(optics["index"], analytic):
            raise ArithmeticError("invalid control mean")
    budget = score(target - shallow, scale)
    if analytic is not None and not matched:
        budget = np.maximum(budget, fieller(analytic + (target - shallow)).max(axis=1))
    counts = allocate(budget, a.pilot_per_seed, a.max_per_seed, a.hybrid)
    if analytic is None:
        # A rare bright ray can make the pilot M11 a poor normalizer. Such
        # angles can share every trace of the most expensive angle.
        counts[half_width(target)[:, 0] > 0.2 * scale] = counts.max()
    start = time.perf_counter()
    high, low = collect(a, optics, counts, seed + a.replicas, control)
    first = assessment(high, low, analytic, matched)[0]
    retry = (first > a.hybrid) & (counts < a.max_per_seed)
    extra = np.zeros_like(counts)
    initial = counts.copy()
    if retry.any():
        # Retrace only failed angles. Allocate before drawing the fresh
        # scrambles, and do not pool a failed sample into its replacement.
        growth = np.clip((2 * first[retry] / a.hybrid) ** 2, 2, a.max_per_seed)
        extra[retry] = np.minimum(
            a.max_per_seed, counts[retry] * (1 << np.ceil(np.log2(growth)).astype(int))
        )
        print(
            f"hybrid refining {retry.sum()} angles with fresh scrambles",
            file=sys.stderr,
            flush=True,
        )
        new = collect(a, optics, extra, seed + 2 * a.replicas, control)
        high[:, retry], low[:, retry] = new[0][:, retry], new[1][:, retry]
        counts[retry] = extra[retry]
    production = time.perf_counter() - start
    final, scale, correction, estimate, widths, ratios = assessment(high, low, analytic, matched)
    if ratios is not None:
        csv(d / "ratio_width95.csv", ratios)
    passed = final <= a.hybrid
    worst = int(final.argmax())
    csv(d / "delta.csv", correction)
    csv(d / "half_width95.csv", widths)
    if analytic is not None:
        csv(d / ("mueller.csv" if passed.all() else "mueller_partial.csv"), estimate)
    np.savez(
        d / "replicas.npz",
        high=high,
        low=low,
        counts=counts,
        pilot_high=target,
        pilot_low=shallow,
        initial_counts=initial,
        initial_error=first,
        extra=extra,
    )
    np.savetxt(
        d / "allocation.csv",
        np.column_stack((ANGLES, counts, scale, final, passed)),
        delimiter=",",
        fmt=["%d", "%d", "%.12g", "%.12g", "%d"],
        header="theta_deg,incidences_per_seed,M11_scale,worst_pointwise95,pass",
        comments="",
    )
    report = {
        **vars(a),
        "shape": optics["shape"].info(),
        "group": optics["shape"].symmetry.name,
        "mode": "control_variate" if control else "direct_depth_difference",
        "scope": (
            "pointwise Student and Fieller at fixed depth and cutoff"
            if control
            else "pointwise Student width for depth difference / observed deep M11"
        ),
        "status": "passed" if passed.all() else "unresolved",
        "failed_angles": int((~passed).sum()),
        "worst_theta_deg": worst,
        "worst_pointwise95": float(final.max()) if np.isfinite(final).all() else None,
        "trials": tests,
        "pilot_seconds": pilot_time,
        "production_seconds": production,
        "refined_angles": int(retry.sum()),
        "per_look_confidence": 0.975,
        "production_traces": int((initial.max() + extra.max()) * a.replicas),
        "production_orientations": int((initial.max() + extra.max()) * a.replicas * a.rolls),
        "production_angle_samples": int((initial.sum() + extra.sum()) * a.replicas * a.rolls),
        "total_seconds": time.perf_counter() - tic,
    }
    text = json.dumps(report, indent=2, default=str, allow_nan=False)
    (d / "run.json").write_text(text + "\n")
    print(text, flush=True)
    if not passed.all():
        raise SystemExit(3)
