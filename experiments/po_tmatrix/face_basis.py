"""Geometry-only angular bases for a D6h prism. No use of scattering data."""

import hashlib
from dataclasses import dataclass

import numpy as np
from fields import geometry
from polar import meridian
from scipy.fft import next_fast_len
from scipy.interpolate import make_interp_spline
from scipy.linalg import eigh
from scipy.special import roots_legendre


@dataclass(frozen=True)
class Prism:
    """Circumradius and half height in units of 1/k."""

    radius: float
    half: float

    @classmethod
    def column(cls, ka):
        height, diam = geometry(ka)
        return cls(np.pi * diam / 0.532, np.pi * height / 0.532)


def surface_spectrum(rho, prism, angles=None):
    """Fourier transform of tangential projector, averaged about z.

    rho is transverse spatial frequency in units of k. Return one cap area
    transform and the three side transforms per unit height in the frame
    with x along the transverse frequency. Axial factors are applied later.
    """
    a = np.sqrt(0.75) * prism.radius
    b = 0.5 * prism.radius
    n = angles or next_fast_len(max(48, int(2.6 * prism.radius + 32)))
    phi = np.arange(n) * (2 * np.pi / n)
    c = np.cos(phi)
    s = np.sin(phi)
    values = []
    for f in np.array_split(np.atleast_1d(rho), 1 + np.size(rho) // 1024):
        q = f[:, None]
        edge = 12 * b * np.sinc(b * q * s / np.pi)
        # 2D divergence theorem for a hexagonal cap, finite limit at q=0.
        cap = a * (edge * (c * c) * np.sinc(a * q * c / np.pi)).mean(1)
        side = edge * np.cos(a * q * c)
        values.append(
            np.stack(
                [cap, (side * (s * s)).mean(1), (side * (c * c)).mean(1), side.mean(1)], axis=1
            )
        )
    return np.concatenate(values)


def helical_blocks(prism, mu, mlimit, oversample=1.0):
    # In the circular basis the electric plus magnetic kernel has just two
    # scalar entries. Both parities have the same polar Gram (z mirror).
    R, H = prism.radius, prism.half
    nodes = np.linspace(0, 2.00001, int(oversample * max(128, 48 * R)) + 1)
    spline = make_interp_spline(nodes, surface_spectrum(nodes, prism), k=7)
    nphi = next_fast_len(int(oversample * max(2 * mlimit + 6, mlimit + R + 12 * R ** (1 / 3) + 16)))
    phi = np.arange(nphi) * (2 * np.pi / nphi)
    co, si = np.cos(phi), np.sin(phi)
    t = mu[None, :, None]
    v = np.sqrt(1 - t * t)
    buf = np.empty((mlimit + 1, len(mu), len(mu)))
    for a in range(0, len(mu), 8):
        sl = slice(a, a + 8)
        s = mu[sl, None, None]
        u = np.sqrt(1 - s * s)
        dz = H * (s - t)
        r2 = (u - v) ** 2 + 2 * u * v * (1 - co)
        cap, xx, yy, zz = np.moveaxis(spline(np.sqrt(r2)), -1, 0)
        height = 2 * H * np.sinc(dz / np.pi)
        base = 2 * cap * np.cos(dz) + height * yy
        anis = height * np.divide(xx - yy, r2, out=np.zeros_like(xx), where=r2 > 1.0e-14)
        # B=E_s^T P E_t where E contains theta and phi unit vectors.
        # B + J^T B J = [[D,F],[-F,D]] for the ninety-degree rotation J.
        D = (
            base * (1 + s * t) * co
            + height * zz * u * v
            + anis * (s * t * (u - v * co) * (u * co - v) + u * v * si**2)
        )
        F = -base * (s + t) * si + anis * si * (-s * u * (u - v * co) + t * v * (u * co - v))
        harmonics = np.fft.ifft(D + 1j * F, axis=2)
        buf[:, sl] = harmonics[:, :, : mlimit + 1].real.transpose(2, 0, 1)
    return buf


def grams(prism, L, oversample=1.0):
    """One real symmetric Gram per |m| in phase-stripped regular waves."""
    N = int(
        np.ceil(oversample * max(L + 2, np.hypot(prism.half, prism.radius) + 6 * L ** (1 / 3) + 6))
    )
    mu, w = roots_legendre(N)
    mlim = min(L, int(np.ceil(prism.radius + 9 * prism.radius ** (1 / 3) + 10)))
    K = helical_blocks(prism, mu, mlim, oversample)
    polar = meridian(np.arccos(mu), L)
    for m in range(mlim + 1):
        l = np.arange(max(1, m), L + 1)
        ids = 2 * (l * l - 1 + l + m)
        # Positive helicity, with the factor (-i)^l removed.
        B = ((polar[:, 0, ids] - 1j * polar[:, 1, ids]) * (1j) ** (l % 4)).real
        B *= w[:, None] * (2 * np.pi)
        g = B.T @ K[m] @ B
        g = (g + g.T) * 0.5
        if not m:
            g[::2, 1::2] = g[1::2, ::2] = 0
        yield m, g


def spectrum(prism, L, oversample=1.0):
    vals = {}
    for m, g in grams(prism, L, oversample):
        if m == 0:
            # Even exact eigenvalue degeneracies must preserve the vertical mirror.
            w = np.empty(L)
            U = np.zeros_like(g)
            for i in [0, 1]:
                w[i::2], U[i::2, i::2] = eigh(g[i::2, i::2], driver="evd", check_finite=False)
            order = np.argsort(w)
            w, U = w[order], U[:, order]
        else:
            w, U = eigh(g, driver="evd", check_finite=False)
        vals[m] = (np.maximum(0, w[::-1]), U[:, ::-1].astype(np.float32))
    return vals


def trim(data, tol):
    allw = np.sort(np.concatenate([w if m == 0 else np.repeat(w, 2) for m, (w, _) in data.items()]))
    i = np.searchsorted(np.cumsum(allw), tol * allw.sum(), side="right")
    threshold = allw[min(i, len(allw) - 1)]
    return {m: u[:, : np.count_nonzero(w >= threshold)] for m, (w, u) in data.items()}


def basis_vectors(data, L):
    """Include polar phase. Only one real basis per nonnegative |m| is needed."""
    result = {}
    for m, u in data.items():
        ll = np.arange(max(m, 1), L + 1)
        result[m] = ((1j) ** (ll % 4))[:, None] * u
    return result


def face_ranks(data, L):
    return [int(data[m].shape[1]) if m in data else 0 for m in range(L + 1)]


def face_indices(ms, ranks):
    """Use the first r slots as indices for eigenfunctions (not degrees)."""
    l, m, _p = ms
    return (l - np.maximum(1, abs(m))) < np.asarray(ranks)[abs(m)]


def mirror_signs(ms, data):
    if data is None:
        return 1 - 2 * ms[2]
    l, m, p = ms
    sign = np.ones_like(l)
    # For |m|>0 the negative-m basis already incorporates the polarization sign.
    # For m=0 use the vertical-reflection eigenvalue of each polar column.
    if 0 in data:
        parity = (np.argmax(abs(data[0]), axis=0) + 1) % 2
        for h in (0, 1):
            ids = np.flatnonzero((m == 0) & ((l + p) % 2 == h))[: len(parity)]
            sign[ids] = 1 - 2 * ((h + parity) % 2)
    return sign


def matrices(ms, data):
    """(m,h) -> (full row indices, expansion from the reduced coefficients)."""
    ll, _az, pol = ms
    result = {}
    for m, U in basis_vectors(data, int(ll[-1])).items():
        if not U.shape[1]:
            continue
        for h in (0, 1):
            l = np.arange(max(1, m), int(ll[-1]) + 1)
            ids = 2 * (l * l - 1 + l + m) + ((h - l - m) % 2)
            result[m, h] = (ids, U)
            if m:
                result[-m, h] = (ids - 4 * m, (1 - 2 * pol[ids, None]) * U)
    return result


def load_basis(d, conf):
    if "face_ranks" not in conf:
        return None
    f = d / "face.npz"
    if hashlib.sha256(f.read_bytes()).hexdigest() != conf["face_sha256"]:
        raise ValueError("invalid face basis file")
    with np.load(f) as raw:
        data = {int(m): raw[m] for m in raw.files}
    if face_ranks(data, conf["lout"]) != conf["face_ranks"]:
        raise ValueError("inconsistent angular ranks")
    return data


def prepare(d, config, tol):
    import json

    if not 0 < tol < 1:
        raise ValueError("face tolerance must be in (0,1)")
    meta = d / "rings.json"
    if meta.exists():
        info = json.loads(meta.read_text())
        if (
            info.get("face_tol") != tol
            or info["ka"] != config["ka"]
            or info["lout"] != config["lout"]
        ):
            raise ValueError("incompatible face settings")
        return load_basis(d, info)
    if any(d.glob("ring-*.bin")) or (d / "matrix.json").exists():
        raise ValueError("use an empty ring directory")
    prism = Prism.column(config["ka"])
    eig = spectrum(prism, config["lout"])
    data = {m: v for m, v in trim(eig, tol).items() if v.shape[1]}
    if not all(m in data for m in range(4)):
        raise ValueError("too few azimuthal modes")
    temp = d / "face.part.npz"
    np.savez(temp, **{str(m): u for m, u in data.items()})
    temp.replace(d / "face.npz")
    return data


def face_grid(ka, nout, ranks):
    """Guard the largest retained |m| against aliasing of aperture phases."""
    r = Prism.column(ka).radius
    last = max(i for i, v in enumerate(ranks) if v)
    width = next_fast_len(max(2 * last + 1, int(np.ceil(last + r + 7 * r ** (1 / 3) + 8))))
    return min(2 * nout, width)
