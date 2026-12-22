"""Finite-band orientation average for a PO T-matrix without assuming reciprocity."""

import numpy as np
from optics import layout
from polar import meridian
from project import expand, incident
from scipy.linalg import eigh_tridiagonal

ANGLES = np.arange(181.0)


def wigner_d(l, t):
    """d^l_mk(t) in ascending m order, using the eigensystem of J_y."""
    m = np.arange(-l, l + 1)
    w, v = eigh_tridiagonal(np.zeros(len(m)), 0.5 * np.sqrt((l - m[:-1]) * (l + m[:-1] + 1)))
    u = ((-1j) ** m[:, None]) * v
    return ((u * np.exp(-1j * t[:, None, None] * w)) @ u.conj().T).real


def coefficients(ms, blocks, wavelength, *, polar_slice=slice(None)):
    """Outgoing modes referred to each incidence frame, weighted for the SO(3) mean."""
    entries = list(expand(ms, blocks))
    nr = sum(len(b) for _, b in entries)
    l, _m, _s = ms[:, :nr]
    Lin, Lout = int(ms[0, -1]), int(l[-1])
    # At amplitude level the maximum Wigner degree is Lin+Lout. After
    # azimuth and roll integration intensity is a polynomial in cos(beta).
    limit = Lin + Lout
    sym = layout(blocks)
    nt, naz = sym.mean_grid(limit)
    nphi = naz // sym.azimuths
    inc, w = incident(nt, naz, sym)
    inc = inc.reshape(-1, nphi, 2)[polar_slice].reshape(-1, 2)
    w = w.reshape(-1, nphi)[polar_slice].reshape(-1)
    t = inc[::nphi, 0]
    phi = inc[:nphi, 1]
    # Keep one contiguous block per outgoing mode. Wigner rotations and
    # the final polarization contractions both use groups of these rows.
    raw = np.empty((nr, len(t), nphi, 2), complex)
    polar = meridian(t, Lin, dtype=np.complex128)
    np.conjugate(polar, out=polar)
    # First contract the degrees at fixed incident m, then synthesize all
    # azimuths. Avoid expanding the input harmonics once for every azimuth.
    for ids, b in entries:
        rows = ids[: len(b)]
        if not len(rows):
            continue
        orders = np.unique(ms[1, ids])
        phase = np.exp(-1j * orders[:, None] * phi)
        cols = [np.flatnonzero(ms[1, ids] == m) for m in orders]
        slab = max(1, (64 << 20) // (32 * len(rows) * len(orders)))
        for start in range(0, len(t), slab):
            stop = min(start + slab, len(t))
            n = stop - start
            f = np.empty((len(cols), len(rows), n * 2), complex)
            for i, col in enumerate(cols):
                u = polar[start:stop, :, ids[col]].reshape(n * 2, len(col))
                np.matmul(b[:, col], u.T, out=f[i])
            z = f.reshape(len(cols), -1).T @ phase
            raw[rows, start:stop] = z.reshape(len(rows), n, 2, nphi).transpose(0, 1, 3, 2)
            del f, z
    del polar, entries
    raw *= (-2j * wavelength * np.sqrt(w[::nphi] * sym.multiplicity / (4 * np.pi)))[
        None, :, None, None
    ]
    raw *= np.exp(1j * ms[1, :nr, None] * phi)[:, None, :, None]
    # The same polar rotation acts on every azimuth at a given t.
    for ell in range(1, Lout + 1):
        ids = slice(2 * (ell**2 - 1), 2 * ell * (ell + 2))
        a = raw[ids].reshape(2 * ell + 1, 2, len(t), nphi, 2)
        rhs = a.transpose(2, 0, 1, 3, 4).reshape(len(t), 2 * ell + 1, -1)
        z = wigner_d(ell, t).transpose(0, 2, 1) @ rhs
        a[:] = z.reshape(len(t), 2 * ell + 1, 2, nphi, 2).transpose(1, 2, 0, 3, 4)
    return raw.reshape(nr, len(inc), 2).transpose(1, 0, 2)


def angular_mean(ms, blocks, angles=ANGLES, wavelength=0.532, *, coefficient_bytes=2 << 30):
    """Sum polarization covariances in polar slabs to bound the full-sphere workspace."""
    sym = layout(blocks)
    nr = sum(len(b) * (2 if s in (1, 2) else 1) for (s, _), b in blocks.items())
    nt, naz = sym.mean_grid(int(ms[0, -1]) + int(ms[0, nr - 1]))
    rows = nt // 2 if sym.horizontal else nt
    width = naz // sym.azimuths
    slab = max(1, coefficient_bytes // (32 * nr * width))
    mean = None
    for start in range(0, rows, slab):
        c = coefficients(ms, blocks, wavelength, polar_slice=slice(start, start + slab))
        result = _contract(ms, c, angles, sym.vertical)
        del c
        if mean is None:
            mean = result
        else:
            mean += result
    return mean


def _contract(ms, c, angles, mirror):
    om = ms[:, : c.shape[1]]
    az = om[1]
    L = int(om[0, -1])
    B = meridian(np.deg2rad(angles), L, dtype=np.complex128)
    # Each projector is rank one: P_s = v_s v_s^H / 2, v_s=(1,-is).
    # Contract the two incident polarizations before taking the Gram matrix.
    cov = np.zeros((len(angles), 2, 2, 2, 2), complex)
    for k in range(-L - 1, L + 2):
        terms, spans = [], []
        pos = 0
        for shift in (-1, 1):
            ids = np.flatnonzero(az == k - shift)
            if not len(ids):
                continue
            pair = c[:, ids, :]
            terms.append(pair[:, :, 0] - 1j * shift * pair[:, :, 1])
            v = np.array([1.0, -1j * shift]) * 0.5
            spans.append((slice(pos, pos + len(ids)), B[:, :, ids], v))
            pos += len(ids)
        if not terms:
            continue
        a = np.concatenate(terms, axis=1)
        power = a.T @ a.conj()
        for row, left, v in spans:
            for col, right, u in spans:
                g = left.reshape(-1, left.shape[-1]) @ power[row, col]
                prod = g.reshape(len(angles), 2, -1) @ right.conj().transpose(0, 2, 1)
                cov += prod[:, :, None, :, None] * (v.conj()[:, None, None] * u)
    return mueller(cov.reshape(len(angles), 4, 4), mirror)


def mueller(G, mirror=True):
    """Contract <vec(J) vec(J)^H> using the signs of src/math/Mueller.cpp."""

    A, B, C, D = G.diagonal(axis1=1, axis2=2).real.T
    x, y = G[:, 0, 3], G[:, 1, 2]
    if not mirror:
        a, b, c, d = G[:, 0, 1], G[:, 3, 2], G[:, 0, 2], G[:, 3, 1]
        return np.stack(
            (
                0.5 * (A + B + C + D),
                0.5 * (A - B + C - D),
                -(a + b).real,
                (b - a).imag,
                0.5 * (A + B - C - D),
                0.5 * (A - B - C + D),
                (b - a).real,
                -(a + b).imag,
                -(c + d).real,
                (d - c).real,
                (x + y).real,
                (x - y).imag,
                (c - d).imag,
                (d + c).imag,
                -(x + y).imag,
                (x - y).real,
            ),
            axis=1,
        )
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
        axis=1,
    )
