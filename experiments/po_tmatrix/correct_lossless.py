"""Experimental lossless projection of coherent D6h PO matrices.

Input and output are different directories. Only the PO calculation is read.
The square mode enforces reciprocity and unitarity, the rectangular mode
retains all columns and enforces row orthonormality of [I 0] + 2T.
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq

from optics import D6H, layout, stream_symmetry
from project import groups, load, modes, save
from run import NAMES, csv
from so3 import angular_mean


def multiplicity(key):
    return 2 if key[0] in (1, 2) else 1


def power(blocks):
    return sum(multiplicity(k) * squared(v) for k, v in blocks.items())


def squared(a):
    # Accumulate in double even for complex64 input. Avoid a full complex128 copy.
    return float(np.sum(a.real**2, dtype=float) + np.sum(a.imag**2, dtype=float))


def extinction(blocks):
    return -sum(
        multiplicity(k) * float(np.trace(v, dtype=complex).real) for k, v in blocks.items()
    )


def partner(a, sign):
    # In a D6h sector the vertical mirror turns m -> -m, leaving just
    # the electric/magnetic signs in the Lorentz reciprocity relation.
    return sign[:, None] * a.T * sign[None, :]


def polar_rows(s):
    gram = s @ s.conj().T
    values, u = np.linalg.eigh(gram)
    if values[0] <= 1e-8 * values[-1]:
        left, singular, right = np.linalg.svd(s, full_matrices=False)
        if singular[-1] <= 1e-13 * max(1.0, singular[0]):
            raise ValueError("singular S has no unique polar factor")
        return left @ right
    return ((u * (1 / np.sqrt(values))) @ u.conj().T) @ s


def project_sector(t, sign, rows):
    n = len(t)
    core = t[:, :n].astype(complex)
    s = np.empty(t.shape if rows else (n, n), complex)
    s[:, :n] = core + partner(core, sign)
    s[np.diag_indices(n)] += 1
    if rows:
        s[:, n:] = 2 * t[:, n:]
    q = polar_rows(s)
    if rows:
        # Only the eigenvalues of the leading square are needed for tr(T').
        poles = (np.linalg.eigvals(q[:, :n]) - 1) / 2
    else:
        # The real parts of unit-circle eigenvalues suffice in the square case.
        cosines = np.linalg.eigvalsh((q + q.conj().T) / 2)
        poles = np.clip((1 - cosines) / 2, 0, 1)
    q[np.diag_indices(n)] -= 1
    return q * 0.5, poles


def balance(spectra, desired, rows):
    """Match the chosen PO scalar by a single real Cayley scale, shared by all sectors."""
    x = np.concatenate([np.tile(v, multiplicity(k)) for k, v in spectra.items()])

    def residual(a):
        if rows:
            return -np.sum(a * x / (1 + (1 - a) * x)).real - desired
        return np.sum(a * a * x / (1 - x + a * a * x)) - desired

    if abs(residual(1.0)) < 1e-12 * max(1.0, desired):
        return 1.0
    if not 0 < desired < len(x) or residual(1e-5) * residual(1e5) > 0:
        raise ValueError("target not attainable at this order, check input and increase Lout")
    return brentq(residual, 1e-5, 1e5, xtol=1e-13)


def transform(t, scale):
    # For S = [A B], A'=(A+dI)/(I+dA), B'=sqrt(1-d²)(I+dA)^(-1)B.
    # d=(1-scale)/(1+scale). This preserves AA* + BB* = I.
    n = len(t)
    lhs = np.eye(n) + (1 - scale) * t[:, :n]
    rhs = t.copy()
    rhs[:, :n] *= scale
    rhs[:, n:] *= np.sqrt(scale)
    return solve(lhs, rhs, check_finite=False)


def diagnostics(ms, blocks):
    row_error = reciprocity = core_power = 0.0
    for s, h, ids in groups(ms):
        if s >= 4:
            continue
        v = blocks[s, h]
        n = len(v)
        core = v[:, :n]
        sign = 1 - 2 * ms[2, ids[:n]]
        w = multiplicity((s, h))
        row_error += w * squared(core + core.conj().T + 2 * (v @ v.conj().T))
        reciprocity += w * squared(core - partner(core, sign))
        core_power += w * squared(core)
    p = power(blocks)
    return dict(
        power=p,
        extinction=extinction(blocks),
        reciprocal_core_error=math.sqrt(reciprocity / max(core_power, 1e-300)),
        row_error=math.sqrt(row_error / max(p, 1e-300)),
    )


def correct(ms, blocks, *, method="square", target="extinction", full_power=None, progress=None):
    if method not in ("square", "rows") or target not in ("extinction", "power"):
        raise ValueError("invalid projection mode or target")
    if layout(blocks) != D6H or not np.array_equal(ms, modes(int(ms[0, -1]))):
        raise ValueError("canonical D6h modes required")
    n = sum(multiplicity(k) * len(v) for k, v in blocks.items())
    if not 0 < n <= ms.shape[1]:
        raise ValueError("invalid outgoing order")
    om = modes(int(ms[0, n - 1]))
    if om.shape[1] != n or om[0, -1] < 3:
        raise ValueError("need a complete outgoing order of at least 3")
    rows = method == "rows"
    pin = power(blocks) if full_power is None else float(full_power)
    ext = extinction(blocks)
    if not np.isfinite([pin, ext]).all() or pin < 0:
        raise ValueError("invalid input power or extinction")
    projected, spectra = {}, {}
    for s, h, ids in groups(ms):
        if s >= 4:
            continue
        count = np.count_nonzero(ids < n)
        a = blocks[s, h]
        if a.shape != (count, len(ids)) or not np.isfinite(a).all():
            raise ValueError("inconsistent D6h block or non-finite coefficient")
        sign = 1 - 2 * ms[2, ids[:count]]
        projected[s, h], spectra[s, h] = project_sector(a, sign, rows)
        if progress is not None:
            progress(f"polar decomposition {len(projected)}/8")
    desired = ext if target == "extinction" else pin
    scale = balance(spectra, desired, rows)
    if scale != 1.0:
        for key in projected:
            projected[key] = transform(projected[key], scale)
    out = ms if rows else om
    stats = diagnostics(out, projected)
    if (
        not np.isfinite(list(stats.values())).all()
        or stats["row_error"] > 1e-7
        or (not rows and stats["reciprocal_core_error"] > 1e-7)
        or abs(stats["extinction"] - desired) > 1e-7 * max(1.0, desired)
        or abs(stats["power"] - desired) > 1e-7 * max(1.0, desired)
    ):
        raise ArithmeticError("projection did not satisfy the requested constraints")
    stats.update(method=method, target=target, scale=scale, input_power=pin, input_extinction=ext)
    return out, projected, stats


def packet_blocks(folder, rows):
    """Recover local m-pairs in canonical order, including negative bands.

    Keep only the square core for the square method. All tiles contribute to
    input power, including incident orders absent from the returned matrix.
    """
    from bands import matrix_info, mode_ids, packets

    c, om, im, files = matrix_info(folder)
    if c["format"] != packets.FORMAT or "face_ranks" in c or stream_symmetry(c) != D6H:
        raise ValueError("expected D6h Fourier packets in the multipole basis")
    ms = im if rows else om
    lookup = mode_ids(ms)
    index = np.empty(ms.shape[1], dtype=int)
    blocks = {}
    for s, h, ids in groups(ms):
        if s >= 4:
            continue
        index[ids] = np.arange(len(ids))
        nr = np.count_nonzero(ids < om.shape[1])
        blocks[s, h] = np.zeros((nr, len(ids)), np.complex64)
    total = 0.0
    for key, (_, pieces) in files.items():
        s, h = key
        for q, piece in enumerate(pieces):
            begin, _, tiles = piece
            if not tiles:
                continue
            data = packets.read_band(folder, key, c, q, piece, restore=True)
            total += (2 if q else 1) * squared(data)
            for tile in tiles:
                offset = tile.offset - begin
                v = data[offset : offset + tile.n * tile.k].reshape(tile.n, tile.k)
                for direction in ((1, -1) if q else (1,)):
                    m, j = direction * tile.m, direction * tile.source
                    if m % 6 != s or (j, h) not in lookup:
                        continue
                    rid, cid = lookup[m, h][: tile.n], lookup[j, h]
                    core = v[:, : len(cid)]
                    if direction < 0:
                        core = core * (1 - 2 * ms[2, rid, None]) * (1 - 2 * ms[2, cid])
                    blocks[key][np.ix_(index[rid], index[cid])] = core
    return ms, blocks, total


def validate(meta):
    if "lossless_projection" in meta or meta.get("method", "po") != "po":
        raise ValueError("expected an uncorrected coherent PO calculation")
    if meta.get("group", "D6h") != "D6h" or stream_symmetry(meta) != D6H:
        raise ValueError("only D6h is supported")
    for shape in (meta.get("shape"), meta.get("optical_shape"), meta):
        if shape and float(shape.get("kappa", 0)) != 0:
            raise ValueError("unitarity requires zero absorption")
    n, kappa = meta.get("ri") or (meta["index"], 0)
    if kappa != 0 or not math.isfinite(n) or n <= 0:
        raise ValueError("a positive real refractive index is required")
    if meta.get("index", n) != n:
        raise ValueError("conflicting refractive indices")
    if not math.isfinite(meta["wavelength_um"]) or meta["wavelength_um"] <= 0:
        raise ValueError("invalid wavelength")
    if not all(type(meta[k]) is int for k in ("lin", "lout")):
        raise ValueError("integer orders required")
    if not 3 <= meta["lout"] <= meta["lin"]:
        raise ValueError("expected 3 <= Lout <= Lin")


def estimate_gib(meta, packets, rows):
    # Rough peak of dense blocks, sector factorizations and SO(3) slabs.
    # Eight stored sectors out of twelve, one complex128 number per entry.
    ni = 2 * meta["lin"] * (meta["lin"] + 2)
    no = 2 * meta["lout"] * (meta["lout"] + 2)
    raw = no * (no if packets and not rows else ni) / 18
    projected = no * (ni if rows else no) / 18
    return (16 * raw + 48 * projected) / (1 << 30) + 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="directory with T.npz or complete Fourier packets")
    parser.add_argument("output", type=Path, help="new directory for the experimental result")
    parser.add_argument("--method", choices=("square", "rows"), default="square")
    parser.add_argument("--target", choices=("extinction", "power"), default="extinction")
    parser.add_argument("--mean-only", action="store_true", help="omit the corrected T.npz")
    parser.add_argument(
        "--local-mean", action="store_true",
        help="also export two experimental 0.1-degree Mueller curves (rows, extinction)",
    )
    parser.add_argument("--memory-gib", type=float, default=16, help="preflight estimate limit")
    a = parser.parse_args()
    if a.local_mean and (a.method != "rows" or a.target != "extinction"):
        parser.error("--local-mean requires --method rows --target extinction")
    if a.output.exists():
        parser.error("output already exists, choose a new directory")
    start = time.perf_counter()

    def progress(label):
        print(f"{label} after {time.perf_counter()-start:.1f} s", file=sys.stderr, flush=True)

    packed = not (a.source / "T.npz").exists()
    try:
        meta = json.loads((a.source / ("matrix.json" if packed else "run.json")).read_text())
        validate(meta)
        if a.local_mean and (not math.isfinite(meta["ka"]) or meta["ka"] <= 0):
            raise ValueError("--local-mean requires a positive volume-equivalent ka")
        estimate = estimate_gib(meta, packed, a.method == "rows")
        if not math.isfinite(a.memory_gib) or estimate > a.memory_gib:
            parser.error(f"dense CPU postprocessing needs roughly {estimate:.1f} GiB")
        if packed:
            ms, blocks, full_power = packet_blocks(a.source, a.method == "rows")
        else:
            ms, blocks = load(a.source / "T.npz")
            full_power = None
        if ms[0, -1] != meta["lin"] and not (packed and a.method == "square"):
            raise ValueError("Lin mismatch")
        nout = sum(multiplicity(k) * len(v) for k, v in blocks.items())
        if nout != 2 * meta["lout"] * (meta["lout"] + 2):
            raise ValueError("Lout mismatch")
        if a.local_mean:
            from local_mean import fine_mean, local_curves

            progress("starting original SO(3) mean")
            raw_mean = fine_mean(ms, blocks, meta["wavelength_um"], meta["lout"])
        ms, blocks, stats = correct(
            ms, blocks, method=a.method, target=a.target, full_power=full_power, progress=progress
        )
    except (OSError, KeyError, ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
        parser.error(str(err))
    stats.update(source_lin=meta["lin"], projection_with_load_s=time.perf_counter() - start)
    progress("starting SO(3) mean")
    before = time.perf_counter()
    if a.local_mean:
        fine = fine_mean(ms, blocks, meta["wavelength_um"], meta["lout"])
        local, extra, local_stats = local_curves(meta["ka"], raw_mean, fine)
        mean = fine[::10]
    else:
        mean = angular_mean(ms, blocks, wavelength=meta["wavelength_um"], coefficient_bytes=512 << 20)
    if not np.isfinite(mean).all():
        raise FloatingPointError("nonfinite angular mean")
    stats["mean_s"] = time.perf_counter() - before
    result = {
        k: meta[k] for k in (
            "ka", "depth", "height_diameter_um", "shape", "index", "wavelength_um", "aspect",
            "lout", "ri", "max_m", "nt", "nphi", "nout",
        ) if k in meta
    }
    result.update(lin=int(ms[0, -1]), group="D6h", lossless_projection=stats, mean_only=a.mean_only)
    a.output.mkdir(parents=True, exist_ok=False)
    if not a.mean_only:
        save(a.output / "T.npz", ms, blocks)
    csv(a.output / "mueller.csv", mean)
    if a.local_mean:
        result["local_mean"] = dict(local_stats, step_deg=0.1, mueller_only=True)
        for label, curve in (("local", local), ("deficit", extra)):
            np.savetxt(
                a.output / f"mueller_{label}.csv",
                np.column_stack([np.linspace(0, 180, len(curve)), curve]),
                delimiter=",", header="theta_deg," + ",".join(NAMES), comments="",
            )
    (a.output / "run.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
