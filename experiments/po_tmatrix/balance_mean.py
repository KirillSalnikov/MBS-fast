"""Experimental scalar energy balance of a lossless D6h PO orientation mean.

The coherent part of the mean field is isotropic. Its interference with
the zero-mean part vanishes under the Haar average. This permits an exact
update of an existing mean for T' = alpha*T + isotropic(delta), including
a rectangular operator. No per-incidence conservation law is implied.
"""

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.fft import dct

from correct_lossless import multiplicity, validate
from project import groups, modes
from run import NAMES
from so3 import mueller


def invariants(archive, lin, lout):
    """Read one symmetry sector at a time, keeping only traces and total power."""
    from mirror_storage import decoded

    archive = decoded(archive)
    ms = modes(lin)
    keys = [(s, h, ids) for s, h, ids in groups(ms) if s < 4]
    names = {f"s{s}p{h}" for s, h, _ in keys} | {"modes"}
    if set(archive) != names or not np.array_equal(archive["modes"], ms):
        raise ValueError("incomplete or noncanonical D6h expansion")
    power = 0.0
    trace = np.zeros((lout, 2), dtype=complex)
    for s, h, ids in keys:
        sector = archive[f"s{s}p{h}"]
        nrow = np.count_nonzero(ms[0, ids] <= lout)
        if sector.shape != (nrow, len(ids)) or sector.dtype.kind != "c":
            raise ValueError("unexpected T-matrix shape or data type")
        weight = multiplicity((s, h))
        ell, _, pol = ms[:, ids[:nrow]]
        np.add.at(trace, (ell - 1, pol), weight * np.diag(sector))
        # Never construct a second dense sector. Reduce in double precision.
        step = max(1, (8 << 20) // (16 * len(ids)))
        if s in (0, 3):
            rev = np.searchsorted(ids, ids - 4 * ms[1, ids])
            sign = 1 - 2 * ms[2, ids]
        for start in range(0, nrow, step):
            slab = sector[start : start + step]
            if s in (0, 3):
                # The two self-mirror sectors must agree with their reflected
                # copies. The stored half-sphere quadrature assumes this.
                sub = slice(start, start + len(slab))
                mirror = sector[np.ix_(rev[sub], rev)] * sign[sub, None] * sign
                if not np.allclose(mirror, slab, atol=1e-8, rtol=1e-5):
                    raise ValueError("the stored operator violates its D6h symmetry")
                del mirror
            for part in (slab.real, slab.imag):
                power += weight * np.sum(np.square(part, dtype=float))
        del slab, part, sector
    if not (math.isfinite(power) and power > 0):
        raise ValueError("invalid or zero scattering power")
    return trace / weights(lout), float(power)


def band_invariants(source, meta, angular_power=None):
    """Stream native D6h q >= 0 sectors. Only q=0 contains trace entries."""
    if (
        meta.get("format") != "po-q-positive-v1"
        or meta.get("layout") != 1
        or "face_ranks" in meta
    ):
        raise ValueError("expected native, uncompressed positive-q sectors")
    from bands import filename, matrix_info

    config, _, _, files = matrix_info(source)
    if meta != config or meta["T_bytes"] != sum(8 * n for n, _ in files.values()):
        raise ValueError("inconsistent native T-matrix metadata")
    trace = np.zeros((meta["lout"], 2), complex)
    count = np.zeros(trace.shape, int)
    total = 0.0
    for key, (n, pieces) in files.items():
        _, h = key
        offset, end, tiles = pieces[0]
        if offset != 0:
            raise ValueError("invalid q=0 offset")
        with filename(source, key).open("rb") as f:
            for tile in tiles:
                block = np.fromfile(f, np.complex64, count=tile.n * tile.k)
                diagonal = block.reshape(tile.n, tile.k).diagonal()
                ell = np.arange(max(1, abs(tile.m)), meta["lout"] + 1)
                ids = ell - 1, (h - ell - tile.m) % 2
                trace[ids] += diagonal
                count[ids] += 1
                v = block.view(np.float32)
                total += np.einsum("i,i->", v, v, dtype=float)
            if f.tell() != end * 8:
                raise ValueError("invalid q=0 length")
            # The vertical reflection supplies the omitted negative q.
            if angular_power is not None:
                continue
            left = 2 * (n - end)
            while left:
                length = min(left, 4 << 20)
                v = np.fromfile(f, np.float32, count=length)
                if len(v) != length:
                    raise ValueError("incomplete positive-q data")
                total += 2 * np.einsum("i,i->", v, v, dtype=float)
                left -= length
    if angular_power is not None:
        if not (math.isfinite(total) and total <= angular_power * (1 + 1e-5)):
            raise ValueError("the q=0 bands exceed the supplied angular power")
        total = angular_power
    if not np.all(count == weights(meta["lout"])) or not (
        math.isfinite(total) and total > 0
    ):
        raise ValueError("incomplete diagonal or invalid scattering power")
    return trace / count, float(total)


def weights(lout):
    return 2 * np.arange(1, lout + 1)[:, None] + 1


def mean_amplitude(diagonal, theta, wavelength):
    """Two diagonal Jones amplitudes in the scattering-plane basis, theta in degrees."""
    x = np.cos(np.deg2rad(theta))
    prev = np.ones_like(x)
    prev2 = np.zeros_like(x)
    deriv = np.zeros_like(x)
    deriv2 = np.zeros_like(x)
    f = np.zeros((len(x), 2), complex)
    for ell, (tm, tn) in enumerate(diagonal, start=1):
        p = ((2 * ell - 1) * x * prev - (ell - 1) * prev2) / ell
        dp = deriv2 + (2 * ell - 1) * prev
        pi = dp / (ell * (ell + 1))
        tau = p - x * pi
        f[:, 0] += (2 * ell + 1) * (pi * tm + tau * tn)
        f[:, 1] += (2 * ell + 1) * (tau * tm + pi * tn)
        prev, prev2 = p, prev
        deriv, deriv2 = dp, deriv
    return f * (-0.5j * wavelength / np.pi)


def coherent(diagonal, theta, wavelength):
    f = np.zeros((len(theta), 4), complex)
    f[:, ::3] = mean_amplitude(diagonal, theta, wavelength)
    return mueller(f[:, :, None] * f[:, None, :].conj())


def coefficients(diagonal, power, preserve):
    """Scale the component orthogonal to the fixed projection of T."""
    w = weights(len(diagonal))
    n = 2 * int(w.sum())
    trace = np.sum(w * diagonal)
    target = float(-trace.real)
    if not (
        target > 0 and math.isfinite(target) and power > 0 and math.isfinite(power)
    ):
        raise ValueError("positive finite extinction and scattering are required")
    if preserve == "trace":
        fixed = np.full_like(diagonal, trace / n, dtype=complex)
    elif preserve == "amplitude":
        fixed = diagonal
    else:
        raise ValueError("unknown constraint")
    isotropic = float(np.sum(w * abs(diagonal) ** 2))
    if not math.isfinite(isotropic) or isotropic > power * (1 + 1e-10):
        raise ValueError("the isotropic part exceeds the available power")
    locked = float(np.sum(w * abs(fixed) ** 2))
    free = power - locked
    if abs(target - power) <= 1e-13 * power:
        alpha = 1.0
    elif free <= 1e-13 * power or target < locked:
        raise ValueError("the chosen constraint cannot meet this power target")
    else:
        alpha = math.sqrt((target - locked) / free)
    delta = (1 - alpha) * fixed
    new = alpha * diagonal + delta
    check = alpha**2 * (power - isotropic) + np.sum(w * abs(new) ** 2)
    if not (
        abs(check - target) <= 1e-10 * target
        and abs(np.sum(w * new) - trace) <= 1e-10 * abs(trace)
    ):
        raise ArithmeticError("ill-conditioned power adjustment")
    report = {
        "preserve": preserve,
        "alpha": alpha,
        "scattering_before": power,
        "scattering_after": float(check),
        "extinction": target,
        "trace": [float(trace.real), float(trace.imag)],
        "relative_operator_change": abs(alpha - 1) * math.sqrt(max(free / power, 0)),
    }
    return alpha, delta, report


def check_covariance(mean, reference, tolerance=1e-5):
    """The two independent Jones covariance blocks must be positive semidefinite."""
    a, b, c, d, e, f, g, h = mean.T
    for u, v, r, s in ((a + d, b + c, e + h, f - g), (a - d, b - c, e - h, f + g)):
        if np.any(u - np.sqrt(v * v + r * r + s * s) < -2 * tolerance * reference):
            raise ValueError("inconsistent angular mean or excessive roundoff")


def update(theta, mean, diagonal, power, wavelength, preserve="trace"):
    if not (
        theta.ndim == 1
        and len(theta) > 0
        and mean.shape == (len(theta), 8)
        and np.isrealobj(mean)
        and np.isfinite(mean).all()
        and np.isfinite(theta).all()
        and np.min(mean[:, 0]) > 0
        and math.isfinite(wavelength)
        and wavelength > 0
    ):
        raise ValueError("invalid mean or wavelength")
    alpha, delta, report = coefficients(diagonal, power, preserve)
    rem = mean - coherent(diagonal, theta, wavelength)
    check_covariance(rem, mean[:, 0])
    result = alpha**2 * rem + coherent(alpha * diagonal + delta, theta, wavelength)
    if not (np.isfinite(result).all() and np.min(result[:, 0]) > 0):
        raise ValueError("nonpositive or invalid adjusted intensity")
    check_covariance(result, result[:, 0])
    return result, delta, report


def apply(source, dest, preserve, *, power_from_angles=False):
    if dest.exists():
        raise FileExistsError(dest)
    dense = (source / "T.npz").is_file()
    streamed = (source / "matrix.json").is_file()
    if dense == streamed:
        raise ValueError(
            "expected either T.npz and run.json or native matrix.json sectors"
        )
    meta = json.loads((source / ("run.json" if dense else "matrix.json")).read_text())
    validate(meta)
    if (
        meta.get("group", "D6h" if streamed else None) != "D6h"
        or meta.get("coherent", True) is not True
        or meta.get("incoherent", False)
        or meta.get("scalar_balance") is not None
    ):
        raise ValueError("expected an original coherent D6h PO run")
    header = "theta_deg," + ",".join(NAMES)
    with (source / "mueller.csv").open() as f:
        if f.readline().strip() != header:
            raise ValueError("expected the original unnormalized eight-element PO mean")
        table = np.loadtxt(f, delimiter=",", ndmin=2)
    if table.shape[1] != 9:
        raise ValueError("expected an angle and eight Mueller elements")
    theta, mean = table[:, 0], table[:, 1:]
    if not (
        len(theta) >= 2
        and theta[0] == 0
        and theta[-1] == 180
        and np.all(np.diff(theta) > 0)
    ):
        raise ValueError("angles must increase from zero through 180 degrees")
    start = time.perf_counter()
    angular = None
    if len(theta) > 2 * meta["lout"] and np.allclose(
        theta, np.linspace(0, 180, len(theta)), rtol=0, atol=1e-12
    ):
        # Clenshaw-Curtis is exact at this band limit, including both poles.
        c = dct(mean[:, 0], type=1) / (len(theta) - 1)
        c[[0, -1]] *= 0.5
        moment = c[::2] @ (2.0 / (1.0 - np.arange(0, len(c), 2, dtype=float) ** 2))
        angular = float(moment * (2 * np.pi / meta["wavelength_um"]) ** 2)
    if power_from_angles and (angular is None or dense):
        raise ValueError(
            "expected native positive-q data and >= 2*Lout+1 uniform angles"
        )
    if dense:
        with np.load(source / "T.npz", allow_pickle=False) as archive:
            diagonal, power = invariants(archive, meta["lin"], meta["lout"])
    else:
        diagonal, power = band_invariants(
            source, meta, angular if power_from_angles else None
        )
    closure = None
    if angular is not None and not power_from_angles:
        closure = angular / power - 1
        if not math.isfinite(closure) or abs(closure) > 1e-5:
            raise ValueError("the angular power is inconsistent with the operator")
    ready = time.perf_counter()
    adjusted, delta, info = update(
        theta, mean, diagonal, power, meta["wavelength_um"], preserve=preserve
    )
    info.update(
        lin=meta["lin"],
        lout=meta["lout"],
        wavelength_um=meta["wavelength_um"],
        source=str(source.resolve()),
        angular_power_relative_error=closure,
        power_source="mueller.csv" if power_from_angles else "operator",
        read_and_reduce_seconds=ready - start,
        update_seconds=time.perf_counter() - ready,
    )
    dest.mkdir(parents=True, exist_ok=False)
    np.savetxt(
        dest / "mueller.csv",
        np.column_stack([theta, adjusted]),
        delimiter=",",
        header=header,
        comments="",
    )
    np.savez(
        dest / "isotropic.npz",
        alpha=info["alpha"],
        delta=delta,
        original_diagonal=diagonal,
    )
    (dest / "balance.json").write_text(
        json.dumps(info, indent=2, allow_nan=False) + "\n"
    )
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source",
        type=Path,
        help="PO run or native positive-q directory with mueller.csv",
    )
    parser.add_argument(
        "dest", type=Path, help="new directory for the adjusted mean and coefficients"
    )
    parser.add_argument(
        "--preserve",
        choices=("trace", "amplitude"),
        default="trace",
        help="preserve the complex trace or the entire mean complex amplitude",
    )
    parser.add_argument(
        "--power-from-angles",
        action="store_true",
        help="read just q=0 with an existing full-order mean on >= 2*Lout+1 uniform angles",
    )
    args = parser.parse_args()
    try:
        result = apply(
            args.source,
            args.dest,
            args.preserve,
            power_from_angles=args.power_from_angles,
        )
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError) as err:
        parser.error(str(err))
    print(json.dumps(result, indent=2))
