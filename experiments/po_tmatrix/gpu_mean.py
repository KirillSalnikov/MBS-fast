"""Finite-band SO(3) mean of the rectangular CUDA matrix in bounded batches."""

import numpy as np
import torch
from gpu_project import (
    gpu,
    gpu_meridian,
    idx,
    order_layout,
    polar_data,
    sector_data,
    stamp,
)
from project import groups, incident
from scipy.linalg import eigh_tridiagonal


def angular_mean_cuda(ms, blocks, chunk_size=1536, *, wavelength=0.532):
    start = stamp()
    counts = sum(len(v) * (2 if s in (1, 2) else 1) for (s, h), v in blocks.items())
    om = ms[:, :counts]
    lin, lout = int(ms[0, -1]), int(om[0, -1])
    limit = lin + lout
    inc, w = incident(2 * (limit // 2 + 1), 12 * (limit // 6 + 1))
    polar, phase, ti, pi = polar_data(ms, inc)
    weight = gpu(-2j * wavelength * np.sqrt(24 * w / (4 * np.pi)))
    inputs = []
    width = limit // 6 + 1
    separate = (
        chunk_size >= width
        and 2 * sum(v.numel() * v.element_size() for v in blocks.values())
        < torch.cuda.mem_get_info()[0] // 2
    )
    if separate:
        chunk_size -= chunk_size % width
        for s, h, ids in groups(ms):
            if s >= 4:
                continue
            block = blocks[s, h]
            if not len(block):
                continue
            by_m, az, spans, perm = order_layout(ms, ids, phase)
            v = block.index_select(1, idx(perm))
            inputs.append(
                (by_m, idx(ids[: len(block)]), v, az.conj().resolve_conj(), spans, None, None)
            )
            # The reflected sector uses the same block in the same column
            # order, with m reversed. Apply its signs to vectors, not a copy of T.
            if s in (1, 2):
                mirror = ids - 4 * ms[1, ids]
                sign = 1 - 2 * ms[2, ids]
                inputs.append(
                    (
                        idx(mirror[perm]),
                        idx(mirror[: len(block)]),
                        v,
                        az,
                        spans,
                        gpu(sign[perm]),
                        gpu(sign[: len(block)]),
                    )
                )
    else:
        for key, ids, rev, nr, sign in sector_data(ms, counts):
            b = blocks[key]
            inputs.append((ids, ids[:nr], b))
            if key[0] in (1, 2):
                inputs.append((rev, rev[:nr], b * sign[:nr, None] * sign))
    # Apply d(θ)^T as two basis changes and a diagonal phase. This avoids
    # constructing the full cubic array of rotations for every incidence.
    rotations = []
    # Each polar angle occurs at every azimuth. Evaluate the exponential once.
    theta = np.unique(inc[:, 0])
    for l in range(1, lout + 1):
        m = np.arange(-l, l + 1)
        vals, u = eigh_tridiagonal(np.zeros(len(m)), 0.5 * np.sqrt((l - m[:-1]) * (l + m[:-1] + 1)))
        u = gpu(((-1j) ** m[:, None]) * u)
        angles = gpu(np.exp(1j * vals[:, None] * theta))
        rotations.append((l, u, angles))
    az = om[1]
    # The two roll projectors have rank one. Store only the scalar
    # amplitude J0 - i*s*J1 per mode; the other column is i*s times it.
    terms = []
    for k in range(-lout - 1, lout + 2):
        ids = np.flatnonzero(abs(az - k) == 1)
        alpha = gpu(-1j * (k - az[ids]))
        gram = torch.zeros((len(ids), len(ids)), device="cuda", dtype=torch.complex64)
        terms.append((idx(ids), alpha, gram))
    setup = stamp() - start
    excite_s = rotate_s = power_s = 0.0
    for off in range(0, len(inc), chunk_size):
        t = stamp()
        sl = slice(off, min(len(inc), off + chunk_size))
        n = len(inc[sl])
        raw = torch.empty((counts, n, 2), device="cuda", dtype=torch.complex64)
        if separate:
            nt = n // width
            polar_part = polar.index_select(0, ti[off : sl.stop : width]).reshape(nt * 2, -1)
            for cols, rows, b, az, spans, col_sign, row_sign in inputs:
                a = polar_part.index_select(1, cols).conj().resolve_conj()
                if col_sign is not None:
                    a.mul_(col_sign)
                products = raw.new_empty((len(spans), len(rows), nt * 2))
                for i, (lo, hi) in enumerate(spans):
                    torch.mm(b[:, lo:hi], a[:, lo:hi].T, out=products[i])
                synth = products.flatten(1).T @ az.T
                if row_sign is not None:
                    synth.view(len(rows), -1).mul_(row_sign[:, None])
                raw[rows] = (
                    synth.view(len(rows), nt, 2, width).transpose(2, 3).reshape(len(rows), n, 2)
                )
                del a, products, synth
        else:
            for cols, rows, b in inputs:
                # One rectangular sector of the incoming plane wave expansion.
                a = polar[:, :, cols][ti[sl]]
                a *= phase[:, cols][pi[sl], None, :]
                raw[rows] = (b @ a.reshape(-1, len(cols)).mH).view(len(rows), n, 2)
                del a
        raw *= weight[sl][None, :, None]
        raw *= phase[pi[sl], :counts].T[:, :, None]
        t1 = stamp()
        for ell, u, angles in rotations:
            js = slice(2 * (ell * ell - 1), 2 * ell * (ell + 2))
            tmp = u.mH @ raw[js].view(2 * ell + 1, -1)
            tmp.view(2 * ell + 1, 2, n, 2).mul_(angles.index_select(1, ti[sl])[:, None, :, None])
            raw[js] = (u @ tmp).view(-1, n, 2)
        t2 = stamp()
        for ids, alpha, gram in terms:
            vals = raw.index_select(0, ids)
            mat = vals[:, :, 0].addcmul(vals[:, :, 1], alpha[:, None])
            gram.addmm_(mat, mat.mH)
            del vals, mat
        del raw
        excite_s += t1 - t
        rotate_s += t2 - t1
        power_s += stamp() - t2
    t = stamp()
    b = gpu_meridian(np.deg2rad(np.arange(181)), lout)
    cov = torch.zeros((181, 2, 2, 2, 2), device="cuda", dtype=torch.complex64)
    for ids, alpha, gram in terms:
        a = b.index_select(2, ids) * 0.5
        basis = (a, a * alpha.conj())
        for p, left in enumerate(basis):
            projected = (left.view(-1, len(ids)) @ gram).view_as(left)
            for q, right in enumerate(basis):
                cov[:, :, p, :, q] += projected @ right.mH
    G = cov.cpu().numpy().reshape(181, 4, 4).astype(complex)
    A, B, C, D = G.diagonal(axis1=1, axis2=2).real.T
    x, y = G[:, 0, 3], G[:, 1, 2]
    result = np.stack(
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
    return result, {
        "separate_inputs": separate,
        "setup_s": setup,
        "excite_s": excite_s,
        "rotate_s": rotate_s,
        "power_s": power_s,
        "angles_s": stamp() - t,
        "total": stamp() - start,
    }
