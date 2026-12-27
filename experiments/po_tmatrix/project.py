"""Double vector-harmonic transform of the coherent PO kernel."""

import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.fft import fft
from scipy.special import roots_legendre, sph_harm_y_all

from fields import (
    DEFAULT_ASPECT,
    MAX_JONES_PAIRS,
    PAIRED_LAWS,
    detectors,
    mapped_fields,
    sample,
)
from optics import D6H, DEFAULT_SHAPE, layout
from polar import meridian

SLAB_BYTES = 128 << 20


def _fields(ka, depth, inc, grid, wavelength, batch, **optics):
    """Keep at most one extra Jones batch while projecting the current one."""
    stream = mapped_fields(ka, depth, inc, grid, wavelength, batch, **optics)
    if stream is not None:
        yield from stream
        return
    if len(inc) <= batch or batch == 1:
        for i in range(0, len(inc), batch):
            yield i, sample(ka, depth, inc[i : i + batch], grid, wavelength=wavelength, **optics)
        return
    with ThreadPoolExecutor(max_workers=1) as pool:

        def submit(i):
            return pool.submit(
                sample, ka, depth, inc[i : i + batch], grid, wavelength=wavelength, **optics
            )

        pending = submit(0)
        for i in range(0, len(inc), batch):
            j = pending.result()
            pending = submit(i + batch) if i + batch < len(inc) else None
            yield i, j
            del j


def modes(L):
    # Keep the canonical (l,m,p) order without millions of Python tuples.
    table = np.empty((3, 2 * L * (L + 2)), dtype=int)
    table[2, ::2], table[2, 1::2] = 0, 1
    for ell in range(1, L + 1):
        start, stop = 2 * (ell**2 - 1), 2 * ell * (ell + 2)
        table[0, start:stop] = ell
        table[1, start:stop:2] = table[1, start + 1 : stop : 2] = np.arange(-ell, ell + 1)
    return table


def basis(t, p, modes):
    """Unit-normalized far-field angular functions. Shape (points,2,modes)."""
    l, m, _s = modes
    t, p = np.broadcast_arrays(t, p)
    t = t.reshape(-1, 1)
    # Evaluate each scalar harmonic once for both electromagnetic modes.
    b = np.empty((len(t), 2, len(m)), complex)
    L = int(l[-1])
    for start in range(0, len(t), 16):
        sl = slice(start, start + 16)
        y, dy = sph_harm_y_all(L, L, t[sl, 0], p.ravel()[sl], diff_n=1)
        sine = np.sin(t[sl])
        pole = abs(sine) < 1.0e-12
        z = -1j * dy[l[::2], m[::2], :, 0].T
        ratio = y[l[::2], m[::2]].T / np.where(pole, 1.0, sine)
        # Only |m|=1 has a finite nonzero m Y_lm / sin(theta) at a pole.
        x = -m[::2] * np.where(pole, (abs(m[::2]) == 1) * np.cos(t[sl]) * 1j * z, ratio)
        b[sl, 0, ::2] = x
        b[sl, 1, ::2] = z
        b[sl, 0, 1::2] = -1j * z
        b[sl, 1, 1::2] = 1j * x
    b *= (-1j) ** l / np.sqrt(l * (l + 1))
    return b


def incident(nt, np_, symmetry=D6H):
    """Open fundamental sector, or the whole sphere if no mirror is known."""
    if nt % 2 or np_ % symmetry.azimuths:
        raise ValueError("Use an even polar count and azimuth grid compatible with symmetry")
    mu, w = roots_legendre(nt)
    stop = nt // 2 if symmetry.horizontal else nt
    t = np.arccos(mu[:stop])
    p = (np.arange(np_ // symmetry.azimuths) + 0.5) * (2 * np.pi / np_)
    return (
        np.column_stack([np.repeat(t, len(p)), np.tile(p, len(t))]),
        np.repeat(w[:stop] * 2 * np.pi / np_, len(p)),
    )


def groups(ms, symmetry=D6H):
    l, m, p = ms
    if not symmetry.vertical:
        yield 0, 0, np.arange(ms.shape[1])
        return
    if not symmetry.horizontal:
        for s in range(6):
            yield s, 0, np.flatnonzero(m % 6 == s)
        return
    for s in range(6):
        for parity in range(2):
            yield s, parity, np.where((m % 6 == s) & ((l + m + p) % 2 == parity))[0]


def _pair_out(out, corrections, polar, weights, modes_out, phi, order):
    """Add the outgoing coefficients of the vector reproducing kernel.

    In common transverse axes the meridional basis at the antipode is
    (-1)**(ell+pol) times the incident basis. The incoming table already
    includes its Gauss weight. Remove it here, before the usual input pass.
    """
    ell, m, pol = modes_out
    sign = (1 - 2 * ((ell + pol) % 2)) * (4 * np.pi / (order * (order + 2)))
    az = np.exp(-1j * np.arange(-order, order + 1)[:, None] * phi)
    count = len(phi)
    rows = out.shape[0]
    # Keep conjugates, phases and the two-column product in small tiles.
    tile = max(1, (4 << 20) // (32 * count))
    for j, patch in enumerate(corrections.reshape(-1, count, 2, 2)):
        cols = slice(j * count * 2, (j + 1) * count * 2)
        for start in range(0, rows, tile):
            s = slice(start, min(start + tile, rows))
            a = polar[j, :, s].conj().T
            a *= (sign[s] / weights[j])[:, None]
            field = np.einsum("lr,prc->lpc", a, patch)
            field *= az[m[s] + order, :, None]
            out[s, cols] += field.reshape(len(a), -1)


def project(
    ka,
    depth,
    L,
    nin,
    nphi,
    nout,
    wavelength=0.532,
    Lout=None,
    *,
    index=1.3116,
    aspect=DEFAULT_ASPECT,
    shape=DEFAULT_SHAPE,
    diffraction="surface",
    outgoing_eps=None,
):
    tic = time.perf_counter()
    Lout = L if Lout is None else Lout
    if not (1 <= Lout <= L and nin > L and nphi > 2 * L and nout > Lout):
        raise ValueError("Insufficient angular grid or invalid truncation")
    ms = modes(L)
    out_ms = modes(Lout)
    nrows = out_ms.shape[1]
    _l, m, p = ms
    sym = shape.symmetry
    inc, wi = incident(nin, nphi, sym)
    rings, info = None, {}
    paired = diffraction in PAIRED_LAWS
    if outgoing_eps is None:
        npo = 2 * nout
        mu, wo = roots_legendre(nout)
        to = np.arccos(mu)
        grid = detectors(to[:, None], np.arange(npo) * 2 * np.pi / npo)
        weights = wo * (2 * np.pi / npo)
    else:
        import outgrid

        if diffraction not in ("surface", "surface-strict", "surface-paired", "volume"):
            raise ValueError("the outgoing bandwidth bound does not cover the Fresnel filter")

        to, weights, grid, rings, info = outgrid.outgoing(
            ka, nout, Lout, shape, aspect, diffraction == "volume", outgoing_eps
        )
        nout = len(to)
    b = meridian(to, Lout, dtype=np.complex128)
    b *= weights[:, None, None]
    left = [
        (az, ids, b[:, :, ids].reshape(2 * nout, -1).conj().T.copy())
        for az in range(-Lout, Lout + 1)
        for ids in [np.where(out_ms[1] == az)[0]]
    ]
    del b
    # Factor the input transform by m. All degrees of a given m have
    # identical azimuthal phase, so contract the azimuth only once.
    npin = nphi // sym.azimuths
    theta = inc[::npin, 0]
    phi = inc[:npin, 1]
    polar = meridian(theta, L, dtype=np.complex128)
    polar *= wi[::npin, None, None]
    blocks, plans = {}, {}
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        rows = ids[ids < nrows]
        rev = rows - 4 * m[rows]
        orders = np.unique(m[ids])
        az = np.exp(1j * phi[:, None] * orders)
        # Reversing m changes the two polar components by (-1)^m
        # times (-1,+1). The incident polarization sign cancels its
        # counterpart in the vertical reflection of the T-matrix.
        signs = ((-1) ** s * (1 - 2 * p[rows]))[:, None, None] * np.array([-1.0, 1.0])
        cols = [np.flatnonzero(m[ids] == order) for order in orders]
        blocks[s, h] = np.empty((len(rows), len(ids)), complex)
        plans[s, h] = (rows, rev, az, signs, [(loc, ids[loc]) for loc in cols])
    times = {
        "setup": time.perf_counter() - tic,
        "trace_and_po": 0.0,
        "project_out": 0.0,
        "project_in": 0.0,
    }
    if paired:
        # The worker returns the pole increment in the reserved final slot.
        # Apply its angular transform analytically even on a thinned grid.
        grid = np.concatenate((grid, grid[:1]), axis=0)
        times["pair_projection"] = 0.0
    # Keep a bounded slab of outgoing multipoles. The much larger detector
    # data and FFT workspace are released after each field batch.
    slab = max(1, SLAB_BYTES // (32 * nrows * npin))
    # Two alternating buffers share the 64 MiB Jones budget.
    batch = min(512, max(1, MAX_JONES_PAIRS // (2 * len(grid))))
    for start in range(0, len(theta), slab):
        stop = min(start + slab, len(theta))
        size = stop - start
        out = np.empty((nrows, size * npin * 2), complex)
        chunk = inc[start * npin : stop * npin]
        if paired:
            corrections = np.empty((len(chunk), 2, 2), complex)
        now = time.perf_counter()
        for offset, j in _fields(
            ka, depth, chunk, grid, wavelength, batch, index=index, aspect=aspect, shape=shape,
            diffraction=diffraction, pair_order=Lout if paired else None, split_pair=paired,
        ):
            n = len(j)
            # Only count the part of tracing not overlapped by projection.
            times["trace_and_po"] += time.perf_counter() - now
            now = time.perf_counter()
            if paired:
                corrections[offset : offset + n] = j[:, -1]
                j = j[:, :-1]
            if rings is None:
                z = fft(j.reshape(n, nout, npo, 2, 2), axis=2)
                for az, ids, op in left:
                    a = z[:, :, az].transpose(1, 2, 0, 3).reshape(nout * 2, n * 2)
                    out[ids, 2 * offset : 2 * (offset + n)] = op @ a
                del z
            else:
                outgrid.contract(j, rings, left, out, offset)
            del j
            times["project_out"] += time.perf_counter() - now
            now = time.perf_counter()
        now = time.perf_counter()
        if paired:
            _pair_out(out, corrections, polar[start:stop], wi[::npin][start:stop], out_ms, phi, Lout)
            times["pair_projection"] += time.perf_counter() - now
            now = time.perf_counter()
        waves = out.reshape(nrows, size, npin, 2).transpose(0, 1, 3, 2)
        for key, (rows, rev, az, signs, cols) in plans.items():
            if not len(rows):
                continue

            f = waves[rows].reshape(-1, npin) @ az
            if sym.vertical:
                mirror = waves[rev].reshape(-1, npin) @ az.conj()
                mirror.reshape(len(rows), size, 2, -1)[:] *= signs[..., None]
                f += mirror
                del mirror
            f = np.ascontiguousarray(f.T).reshape(len(cols), len(rows), size * 2)
            for i, (loc, ids) in enumerate(cols):
                right = polar[start:stop, :, ids].reshape(size * 2, len(ids))
                part = f[i] @ right
                if start:
                    blocks[key][:, loc] += part
                else:
                    blocks[key][:, loc] = part
            del f
        del waves, out
        times["project_in"] += time.perf_counter() - now
    # F = -4 pi i / k * Phi_out T Phi_in^H for exp(+ik r) / r.
    for block in blocks.values():
        block *= 1j * (sym.multiplicity // (2 if sym.vertical else 1)) / (2 * wavelength)
    times.update(info)
    times["total"] = time.perf_counter() - tic
    return ms, blocks, times


def expand(ms, blocks):
    sym = layout(blocks)
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        nr = blocks[s, h].shape[0]
        yield ids, blocks[s, h]
        if s in (1, 2):
            rev = ids - 4 * ms[1, ids]
            sign = 1 - 2 * ms[2, ids]
            yield rev, blocks[s, h] * sign[:nr, None] * sign


def save(path, ms, blocks, *, compact_mirror=False):
    if compact_mirror:
        import zipfile
        from pathlib import Path
        from tempfile import NamedTemporaryFile

        from mirror_storage import write

        path = Path(path)
        with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
            part = Path(tmp.name)
        try:
            with zipfile.ZipFile(part, "w", allowZip64=True) as archive:
                write(archive, ms, blocks)
            part.replace(path)
        finally:
            part.unlink(missing_ok=True)
        return
    np.savez(path, modes=ms, **{f"s{s}p{h}": b for (s, h), b in blocks.items()})


def crop(ms, blocks, L):
    keep = {}
    for s, h, idx in groups(ms, layout(blocks)):
        if s < 4:
            n = int((ms[0, idx] <= L).sum())
            keep[s, h] = blocks[s, h][:n, :n]
    return modes(L), keep


def load(file):
    from mirror_storage import decoded

    with np.load(file, allow_pickle=False) as archive:
        data = decoded(archive)
        blocks = {
            (s, h): data[f"s{s}p{h}"] for s in range(4) for h in range(2) if f"s{s}p{h}" in data
        }
        sym = layout(blocks)
        expected = {(s, h) for s, h, _ in groups(data["modes"], sym) if s < 4}
        if set(blocks) != expected:
            raise ValueError("incomplete T-matrix")
        for s, h, ids in groups(data["modes"], sym):
            if s < 4 and blocks[s, h].shape[1] != len(ids):
                raise ValueError("T-matrix columns do not match the stored sectors")
        return data["modes"], blocks


def excite(ms, blocks, inc, wavelength=0.532):
    a = basis(*inc.T, ms).conj().reshape(-1, ms.shape[1]).T
    nrow = sum(b.shape[0] * (2 if s in (1, 2) else 1) for (s, h), b in blocks.items())
    c = np.empty((nrow, a.shape[1]), complex)
    for ids, b in expand(ms, blocks):
        c[ids[: b.shape[0]]] = b @ a[ids]
    return c.reshape(-1, len(inc), 2) * (-2j * wavelength)


def synthesis(ms, c, out):
    b = basis(*out.T, ms[:, : len(c)])
    return (
        (b.reshape(-1, b.shape[2]) @ c.reshape(len(c), -1))
        .reshape(len(out), 2, -1, 2)
        .transpose(2, 0, 1, 3)
    )
