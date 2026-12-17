"""Finite-band SO(3) mean using the azimuthal difference bands of a PO matrix."""

import argparse
import json
import os
from functools import lru_cache
from pathlib import Path

import numpy as np
import torch
from scipy.linalg import eigh_tridiagonal
from scipy.special import roots_legendre

import packet_basis as packets
import path_basis as paths
from bands import filename, input_packets, matrix_info, mode_ids
from compact_mean import FoldedInputs, FoldedRotations, mean_kernels
from face_basis import load_basis, matrices
from gpu_project import gpu, idx, stamp
from optics import Shape, stream_symmetry
from polar import meridian
from run import csv
from so3 import mueller as covariance_mueller


def device_indices(groups):
    """Upload all index lists in one transfer, preserving the per-mode views."""
    indices = idx(np.concatenate(list(groups.values())))
    return dict(zip(groups, indices.split([len(v) for v in groups.values()])))


def input_blocks(t, order, groups, width):
    """One packed polar basis. Reuse its columns for every incident band."""
    host = meridian(t, order).transpose(2, 1, 0)
    stride = 2 * len(t)
    buf = np.empty(host.size, np.complex64)
    pos = 0
    for ids in groups.values():
        end = pos + stride * len(ids)
        buf[pos:end].reshape(len(t), 2, -1)[:] = host[ids].transpose(2, 1, 0)
        pos = end
    del host
    data = gpu(buf)
    parts = data.split([stride * len(ids) for ids in groups.values()])
    return {key: input_packets(v.view(stride, -1), width).mH for key, v in zip(groups, parts)}


def rotation_eigensystem(degree):
    m = np.arange(-degree, degree + 1)
    w, u = eigh_tridiagonal(
        np.zeros(len(m)), 0.5 * np.sqrt((degree - m[:-1]) * (degree + m[:-1] + 1))
    )
    return m, w, u


def rotations(lout, t):
    # Bound staging memory, including at the largest degrees. Hundreds of
    # tiny blocking host transfers would serialize on a shared device.
    result = []
    pending = []
    size = 0
    for l in range(1, lout + 1):
        m, w, u = rotation_eigensystem(l)
        r = ((-1j) ** m[:, None] * u).astype(np.complex64)
        phase = np.exp(1j * w[:, None] * t).astype(np.complex64)
        pending.append((l, r, phase))
        size += r.nbytes + phase.nbytes
        if size >= 16 * 2**20 or l == lout:
            data = gpu(np.concatenate([v.ravel() for _, a, b in pending for v in (a, b)]))
            pos = 0
            for degree, a, b in pending:
                middle = pos + a.size
                end = middle + b.size
                sl = slice(2 * (degree**2 - 1), 2 * degree * (degree + 2))
                result.append((sl, data[pos:middle].view(a.shape), data[middle:end].view(b.shape)))
                pos = end
            pending.clear()
            size = 0
    return result


class TableBudget:
    """Keep up to a fixed number of bytes of immutable tables on the device."""

    def __init__(self, mib):
        if mib < 0:
            raise ValueError("negative resident table budget")
        self.remaining = mib << 20
        self.host = self.device = 0

    def keep(self, array):
        data = torch.from_numpy(array)
        if array.nbytes <= self.remaining:
            self.remaining -= array.nbytes
            self.device += array.nbytes
            return data.cuda()
        self.host += array.nbytes
        return data


class RotationBlocks:
    """Real eigenvectors shared by every q and every block of Gauss nodes.

    Only the diagonal factor (-i)^m is complex. Materialize one degree of
    the unitary change of basis at a time, with no dense complex CPU copy.
    """

    def __init__(self, lout, budget, chunk=16 << 20):
        self.blocks = []
        self.axis = gpu(((-1j) ** (np.arange(-lout, lout + 1) % 4))[:, None])
        self.lout = lout
        pending, specs, size = [], [], 0
        for degree in range(1, lout + 1):
            _, w, u = rotation_eigensystem(degree)
            real = np.ascontiguousarray(u, dtype=np.float32).ravel()
            specs.append((degree, w, size, size + real.size))
            pending.append(real)
            size += real.size
            if size * real.itemsize >= chunk or degree == lout:
                self.blocks.append((budget.keep(np.concatenate(pending)), specs))
                pending, specs, size = [], [], 0

    def nodes(self, t):
        # Eigenvalues have been computed in double precision. Keep the
        # node-dependent phases separate from the much larger eigenvectors.
        w = np.concatenate([w for _, specs in self.blocks for _, w, _, _ in specs])
        phase = np.empty((len(w), len(t)), np.complex64)
        for i in range(0, len(w), 8192):
            phase[i : i + 8192] = np.exp(1j * w[i : i + 8192, None] * t)
        self.phase = gpu(phase)
        return self

    def __iter__(self):
        for table, specs in self.blocks:
            chunk = table.cuda()
            for degree, w, start, stop in specs:
                lo, hi = degree**2 - 1, degree * (degree + 2)
                signs = self.axis[self.lout - degree : self.lout + degree + 1]
                u = chunk[start:stop].view(len(w), len(w)) * signs
                yield slice(2 * lo, 2 * hi), u, self.phase[lo:hi]
                del u
            del chunk


def rotate(raw, operators):
    if isinstance(operators, FoldedRotations):
        return operators.apply(raw)
    for sl, u, phase in operators:
        tmp = u.mH @ raw[sl].view(len(u), -1)
        tmp.view(len(u), 2, -1, 2).mul_(phase[:, None, :, None])
        raw[sl] = (u @ tmp).view_as(raw[sl])
        del u, tmp


class RollMean:
    """The two roll projectors v_s v_s^H have rank one. Store only one scalar per row."""

    def __init__(self, om):
        self.om = om
        L = int(om[0, -1])
        self.terms = []
        by_m = device_indices({m: np.flatnonzero(om[1] == m) for m in range(-L, L + 1)})
        vectors = {s: gpu(np.array([1.0, -1j * s]) / np.sqrt(2)) for s in (-1, 1)}
        for k in range(-L - 1, L + 2):
            pairs = []
            n = 0
            for s in (-1, 1):
                ids = by_m.get(k - s)
                if ids is not None:
                    v = vectors[s]
                    pairs.append((ids, v, slice(n, n + len(ids))))
                    n += len(ids)
            self.terms.append((pairs, torch.zeros((n, n), device="cuda", dtype=torch.complex64)))

    def add(self, raw):
        for pairs, gram in self.terms:
            mat = torch.cat([raw.index_select(0, rows) @ v for rows, v, _ in pairs])
            gram.addmm_(mat, mat.mH)

    def finish(self, mirror=True):
        basis = gpu(meridian(np.deg2rad(np.arange(181)), int(self.om[0, -1])))
        cov = torch.zeros((181, 2, 2, 2, 2), device="cuda", dtype=torch.complex64)
        for pairs, gram in self.terms:
            for rows, v, sl in pairs:
                left = basis[:, :, rows]
                for cols, u, st in pairs:
                    right = basis[:, :, cols]
                    temp = (left.reshape(-1, len(rows)) @ gram[sl, st]).view(181, 2, -1)
                    a = (temp @ right.mH)[:, :, None, :, None]
                    cov += a * v.conj()[None, None, :, None, None] * u
        return mueller(cov, mirror)


def mueller(cov, mirror=True):
    g = cov.cpu().numpy().reshape(181, 4, 4).astype(complex)
    return covariance_mueller(g, mirror)


class AngleRollMean:
    """Contract the polar functions before the Gram matrix at fixed roll k.

    Each block covers consecutive k with one m of halo on either side.
    k=m+s, s=+/-1. Only a 4x4 covariance per requested angle survives.
    """

    def __init__(self, om, group=32, *, budget=None, kernels=None):
        self.kernels = kernels
        L = int(om[0, -1])
        theta = np.deg2rad(np.arange(181))
        if budget is None:
            basis = meridian(theta, L).transpose(2, 0, 1)
        else:
            basis = meridian(theta, L, positive_limit=L)
        self.groups = []
        ids = mode_ids(om)
        by_m = {m: np.sort(np.concatenate((ids[m, 0], ids[m, 1]))) for m in range(-L, L + 1)}
        for left in range(-L - 1, L + 2, group):
            right = min(left + group, L + 2)
            ms = range(left - 1, right + 1)
            width = max(len(by_m.get(m, ())) for m in ms)
            take = np.zeros((len(ms), width), dtype=np.int64)
            phase = None
            if budget is None:
                functions = np.zeros((len(ms), 362, width), np.complex64)
            else:
                functions = np.zeros((len(ms), 181, 2, width // 2), np.float32)
                phase = np.zeros((len(ms), 1, 2, width // 2), np.complex64)
            for i, m in enumerate(ms):
                if m in by_m:
                    rows = by_m[m]
                    take[i, : len(rows)] = rows
                    if budget is None:
                        functions[i, :, : len(rows)] = basis[rows].reshape(len(rows), 362).T
                        continue
                    # Strip the known powers of i from polarization 0.
                    # Negative m changes only the two row signs. The other
                    # polarization is the pair (-i*b, i*a) for either sign.
                    degree = np.arange(max(1, abs(m)), L + 1)
                    ph = np.array([[1], [-1j]]) * ((-1j) ** (degree % 4))
                    values = basis[degree, abs(m)].transpose(2, 1, 0)
                    functions[i, ..., : len(degree)] = (values * ph.conj()).real
                    if m < 0:
                        ph *= (-1) ** abs(m) * np.array([[-1], [1]])
                    phase[i, 0, :, : len(degree)] = ph
            table = gpu(functions) if budget is None else budget.keep(functions)
            self.groups.append((idx(take.ravel()), table, None if phase is None else gpu(phase)))
        self.minus = gpu([[0.5, -0.5j], [0.5j, 0.5]])
        self.plus = gpu([[0.5, 0.5j], [-0.5j, 0.5]])
        self.cov = torch.zeros((181, 4, 4), device="cuda", dtype=torch.complex128)

    def add(self, raw):
        n = raw.shape[1]
        for rows, table, phase in self.groups:
            if phase is None:
                basis = table
            else:
                g, _, _, half = table.shape
                basis = phase.new_empty((g, 181, 2, 2 * half))
                torch.mul(table.cuda(), phase, out=basis[..., ::2])
                torch.mul(basis[:, :, 1, ::2], -1j, out=basis[:, :, 0, 1::2])
                torch.mul(basis[:, :, 0, ::2], 1j, out=basis[:, :, 1, 1::2])
                basis = basis.view(g, 362, -1)
            g, _, width = basis.shape
            coeff = raw.index_select(0, rows).view(g, width, 2 * n)
            z = torch.bmm(basis, coeff).view(g, 181, 2, n, 2)
            # Rows shifted by two correspond to k+1 and k-1 respectively.
            if self.kernels is not None:
                v = self.kernels.project(z)
            else:
                y = z[2:] @ self.minus + z[:-2] @ self.plus
                v = y.permute(1, 2, 4, 0, 3).reshape(181, 4, -1)
                del y
            self.cov.add_(v @ v.mH)
            del basis, coeff, z, v

    def finish(self, mirror=True):
        return mueller(self.cov, mirror)


class StreamBasis:
    """Build the expensive node-independent data just once per invocation."""

    def __init__(self, resident_mib=0, *, compact=False, fused=True):
        self.kernels = (
            mean_kernels() if compact and fused and "PO_PYTHON_MEAN" not in os.environ else None
        )
        self.compact = compact
        self.budget = TableBudget(resident_mib)
        self.rotation = self.roll = None
        self.output_ids = None

    def prepare(self, om, t):
        degree = int(om[0, -1])
        if self.rotation is None:
            self.rotation = (
                FoldedRotations(degree, self.budget, kernels=self.kernels)
                if self.compact
                else RotationBlocks(degree, self.budget)
            )
            self.roll = AngleRollMean(om, budget=self.budget, kernels=self.kernels)
        elif self.rotation.lout != degree:
            raise ValueError("stream basis belongs to a different output order")
        self.roll.cov.zero_()
        return self.rotation.nodes(t), self.roll


SLAB_ELEMENTS = (32 << 20) // np.dtype(np.complex64).itemsize


def expand_levels(codes, extra, step, device="cuda"):
    """Match packet_basis.decode: exact integer conversion, then one FP32 multiply."""
    x = torch.from_numpy(codes).to(device)
    if len(extra):
        overflow = torch.from_numpy(extra).to(device)
        mask = x == -128
        # Every escape uses the next signed int32. Clamp regular positions
        # before the first escape to a valid index (their result is discarded).
        loc = mask.cumsum(0, dtype=torch.int32).sub_(1).clamp_min_(0)
        x = torch.where(mask, overflow.index_select(0, loc), x)
    return x.float().mul_(float(step)).view(torch.complex64)


def device_tiles(data, begin, tiles, chunk):
    """Copy complete (m_out, m_in) tiles, keeping only one slab in VRAM."""
    if isinstance(data, packets.PacketLevels):
        slabs = (
            (i, j, expand_levels(codes, extra, data.step)) for i, j, codes, extra in data.slabs
        )
    else:
        slabs = (
            (i, j, gpu(data[first - begin : end - begin]))
            for i, j, first, end in packets.tile_ranges(tiles, chunk)
        )
    for i, j, block in slabs:
        first = tiles[i].offset
        for tile in tiles[i:j]:
            offset = tile.offset - first
            yield tile, block[offset : offset + tile.n * tile.k].view(tile.n, tile.k)
        del block


def unpack_output(raw, rows, width):
    """Only inverse-transform outgoing amplitudes, once per q, before the rotation."""
    for ids in rows:
        a = raw.index_select(0, ids)
        blocks = a.view(-1, width, 2, *a.shape[1:])
        blocks.copy_(torch.fft.ifft(blocks, dim=1, norm="ortho"))
        raw.index_copy_(0, ids, a)


@lru_cache(maxsize=1)
def polar_nodes(limit):
    return roots_legendre(2 * (limit // 2 + 1))


def angular_mean_bands(
    d,
    lin=None,
    *,
    direct_packets=True,
    angle_roll=False,
    node_range=None,
    stream=None,
    matrix=None,
    cache=None,
    band_range=None,
    initial_cov=None,
    table=None,
):
    start = stamp()
    c, om, im, files = matrix if matrix is not None else matrix_info(d)
    sym = stream_symmetry(c)
    if lin is None:
        lin = c["lin"]
    lo = c["lout"]
    face = load_basis(d, c)
    U = {key: gpu(u) for key, (_, u) in matrices(om, face).items()} if face is not None else None
    if not lo <= lin <= c["lin"]:
        raise ValueError("input cutoff out of range")
    limit = lin + lo
    mu, w = polar_nodes(limit)
    n = sym.rings(len(mu))
    a, b = (0, n) if node_range is None else node_range
    if not 0 <= a < b <= n:
        raise ValueError("invalid quadrature bounds")
    n = b - a
    t = np.arccos(mu[a:b])
    weight = gpu(-2j * c["wavelength_um"] * np.sqrt(w[a:b] if sym.horizontal else w[a:b] / 2))
    if stream is None:
        out = device_indices(mode_ids(om))
    else:
        if stream.output_ids is None:
            stream.output_ids = device_indices(mode_ids(om))
        out = stream.output_ids
    packed = c["format"] == paths.FORMAT
    # A shorter requested order may split the final input packet. In this
    # case restore the original basis before selecting the leading columns.
    direct = direct_packets and c["format"] == packets.FORMAT and lin == c["lin"]
    output_width = c.get("packet_output_width", 1)
    packet_rows = []
    if direct and output_width > 1:
        stride = 2 * output_width
        rows = torch.cat(
            [
                ids[: len(ids) // stride * stride]
                for (m, h), ids in out.items()
                if abs(m) <= c.get("max_m", lo)
            ]
        )
        packet_rows = rows.split(8192) if len(rows) else []
    width = c["packet_width"] if direct else 1
    if table is not None:
        incoming = FoldedInputs.from_table(table, lin, stream.kernels)
    elif stream is not None and stream.compact:
        incoming = FoldedInputs(t, lin, width, stream.kernels)
    else:
        inp = mode_ids(im[:, : 2 * lin * (lin + 2)])
        incoming = input_blocks(t, lin, inp, width)
    if packed:
        ic = mode_ids(im)
        reduced = {}
        for key in files:
            h = key[1]
            for m, vectors in paths.read_modes(d, key, c, im, ic):
                if abs(m) > lin:
                    continue
                ncols = len(incoming[m, h])
                reduced[m, h] = gpu(vectors[:ncols]).mH @ incoming[m, h]
        incoming = reduced
        del reduced
    if stream is None:
        operators = rotations(lo, t)
        roll = AngleRollMean(om) if angle_roll else RollMean(om)
    else:
        operators, roll = stream.prepare(om, t)
    if initial_cov is not None:
        roll.cov.copy_(initial_cov)
    setup = stamp() - start
    excite = rotation = power = 0.0
    # After the azimuthal rotation of the output the amplitude carries
    # exp(i*(m_out-m_in)*phi). Orthogonality cancels cross-band products.
    # The reflected negative band gives the same eight mirror-even entries.
    # The polar quadrature still needs all degrees up to Lout. In azimuth
    # every band above this bound is exactly zero in the stored operator.
    qmax = len(sym.bands(lin + (max(face) if face is not None else c.get("max_m", lo)))) - 1
    first = 0
    if band_range is not None:
        first, stop = band_range
        if not 0 <= first < stop <= qmax + 1:
            raise ValueError("invalid band window")
        qmax = stop - 1
    for q, decoded in packets.prefetch(
        d, c, files, qmax, restore=not direct, bounded=stream is not None, cache=cache, first=first
    ):
        a = stamp()
        raw = torch.zeros((om.shape[1], n, 2), device="cuda", dtype=torch.complex64)
        for key, (_, pieces) in files.items():
            begin, end, tiles = pieces[q]
            if end == begin:
                continue
            if decoded is not None:
                data = decoded(key)
            elif packed:
                data = paths.read_band(d, key, c, begin, end)
            else:
                data = np.fromfile(
                    filename(d, key), np.complex64, count=end - begin, offset=8 * begin
                )
            chunk = len(data) if stream is None else SLAB_ELEMENTS
            for tile, z in device_tiles(data, begin, tiles, chunk):
                if abs(tile.source) > lin:
                    del z
                    continue
                cols = incoming[tile.source, key[1] ^ tile.cross]
                rows = out[tile.m, key[1]]
                response = z[:, : len(cols)] @ cols
                if U is not None:
                    response = U[tile.m, key[1]] @ response
                # Sum amplitudes from both input parities BEFORE forming the
                # covariance. They are coherent parts of a single q band.
                if tile.cross:
                    raw[rows] += response.view(len(rows), n, 2)
                else:
                    raw[rows] = response.view(len(rows), n, 2)
                del z, response, cols
            del data
        if packet_rows:
            unpack_output(raw, packet_rows, output_width)
        raw *= weight[None, :, None] * (np.sqrt(2.0) if q and sym.vertical else 1.0)
        b = stamp()
        rotate(raw, operators)
        e = stamp()
        roll.add(raw)
        del raw
        end = stamp()
        excite += b - a
        rotation += e - b
        power += end - e
        if q % 10 == 0 or q == qmax:
            print(
                f"q={q}/{qmax} elapsed {end - start:.2f}s excite {excite:.2f}s rotate {rotation:.2f}s power {power:.2f}s",
                flush=True,
            )
    del operators
    if stream is not None:
        del stream.rotation.phase
    del incoming
    a = stamp()
    ans = roll.finish(sym.vertical)
    if not np.isfinite(ans).all() or (
        node_range is None and not Shape(**c.get("shape", {})).valid_mean(c["index"], ans)
    ):
        raise FloatingPointError("bad average")
    return ans, {
        "lin": lin,
        "lout": lo,
        "setup": setup,
        "excite": excite,
        "rotate": rotation,
        "power": power,
        "angles": stamp() - a,
        "total": stamp() - start,
        "peak": torch.cuda.max_memory_allocated(),
        "stream_host_tables": stream.budget.host if stream is not None else 0,
        "stream_gpu_tables": stream.budget.device if stream is not None else 0,
    }


def choose_block(lin, lout, nq, gpu_free, host_free, resident_mib=0):
    """Reduce matrix scans without filling the device or the polar host tables.

    Per node: complex64 input and output with two polarizations, rotation
    phase, roll panels and workspace. Host construction uses two polar arrays.
    """
    incoming, outgoing = lin * (lin + 2), lout * (lout + 2)
    device_bytes = 48 * (incoming + outgoing) + (1 << 20)
    device_cap = (gpu_free - (resident_mib << 20)) // (2 * device_bytes)
    host_cap = host_free // (4 * 64 * incoming) if host_free else 64
    return max(1, min(nq, device_cap, host_cap))


def choose_compact_block(lin, lout, nq, gpu_free, host_free):
    """Plan after actual table allocation. Balance scans to avoid small tail blocks."""
    # One triangular input, full two-polarization response, short rotation
    # phases and roll scratch. Keep room for cuBLAS and allocator rounding.
    per_node = 8 * lin * (lin + 3) + 32 * lout * (lout + 2) + (8 << 20)
    device_cap = (gpu_free - (1536 << 20)) // per_node
    # The temporary host meridian is gone before packet prefetch starts.
    host_cap = host_free // (3 * 16 * (lin + 1) ** 2) if host_free else 64
    cap = max(1, min(nq, device_cap, host_cap))
    scans = (nq + cap - 1) // cap
    return (nq + scans - 1) // scans


def blocked_mean(
    d,
    lin=None,
    block=128,
    stop_after=None,
    *,
    resident_mib=None,
    cache_mib=None,
    compact=False,
    band_window_mib=None,
):
    """Checkpoint contributions from disjoint Gauss nodes at the original order."""
    import hashlib

    if block is not None and block <= 0:
        raise ValueError("node block must be positive")
    matrix = matrix_info(d)
    c = matrix[0]
    if c["format"] != packets.FORMAT:
        raise ValueError("resumable mean requires checksummed packets")
    if lin is None:
        lin = c["lin"]
    sym = stream_symmetry(c)
    nq = sym.rings(2 * ((lin + c["lout"]) // 2 + 1))
    tag = hashlib.sha256((d / "matrix.json").read_bytes()).hexdigest()[:20]
    folder = d / f"mean-{lin}-{tag}"
    folder.mkdir(exist_ok=True)
    stream = (
        StreamBasis(resident_mib or 0, compact=compact)
        if compact or resident_mib is not None
        else None
    )
    if block is None:
        # Preserve the block boundaries of interrupted runs, including the
        # original 64-node default. Explicit --node-block always wins.
        saved = [int(f.stem[8:]) for f in folder.glob("nodes-0-*.npz") if f.stem[8:].isdigit()]
        if saved:
            block = max(saved)
        elif compact:
            stream.prepare(matrix[1], np.empty(0))
            torch.cuda.empty_cache()
            block = choose_compact_block(
                lin, c["lout"], nq, torch.cuda.mem_get_info()[0], packets.available_ram()
            )
        else:
            torch.cuda.empty_cache()
            block = choose_block(
                lin,
                c["lout"],
                nq,
                torch.cuda.mem_get_info()[0],
                packets.available_ram(),
                resident_mib or 0,
            )
    print(f"Mean: {nq} polar nodes, block {block}, {(nq + block - 1) // block} blocks", flush=True)
    total = np.zeros((181, 8 if sym.vertical else 16), float)
    stats = []
    count = 0
    nodes = [(lo, min(lo + block, nq)) for lo in range(0, nq, block)]
    pending = sum(not (folder / f"nodes-{lo}-{hi}.npz").is_file() for lo, hi in nodes)
    sweep_stats = None
    if band_window_mib is not None:
        if not compact or lin != c["lin"] or "face_ranks" in c or band_window_mib <= 0:
            raise ValueError(
                "band windows require a positive budget and compact full-order packets"
            )
        if "PO_CUDA_HOST_DECODE" in os.environ:
            raise ValueError("band windows require integer packet levels")
        missing = [(a, b) for a, b in nodes if not (folder / f"nodes-{a}-{b}.npz").is_file()]
        if stop_after is not None:
            missing = missing[:stop_after]
        if len(missing) > 1:
            from band_sweep import sweep

            sweep_stats = sweep(
                d,
                folder,
                matrix,
                stream,
                missing,
                band_window_mib,
                angular_mean_bands,
                polar_nodes(lin + c["lout"])[0],
                SLAB_ELEMENTS,
            )
            if sweep_stats is not None and len(missing) < pending:
                return None, None
    cache = None
    if stream is not None and sweep_stats is None:
        reuse = pending > 1 and stop_after != 1
        gpu_levels = compact and lin == c["lin"] and "PO_CUDA_HOST_DECODE" not in os.environ
        cache = packets.BandCache(
            cache_mib if reuse else 0,
            c["T_bytes"],
            level_chunk=SLAB_ELEMENTS if gpu_levels else None,
        )
    for lo, hi in nodes:
        f = folder / f"nodes-{lo}-{hi}.npz"
        if not f.is_file():
            if stop_after is not None and count >= stop_after:
                return None, None
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            ans, info = angular_mean_bands(
                d,
                lin,
                angle_roll=True,
                node_range=(lo, hi),
                stream=stream,
                matrix=matrix,
                cache=cache,
            )
            tmp = f.with_suffix(".part")
            with tmp.open("wb") as saved:
                np.savez(saved, avg=ans, info=json.dumps(info))
            tmp.replace(f)
            count += 1
        with np.load(f) as data:
            total += data["avg"]
            stats.append(json.loads(str(data["info"])))
        print(f"averaged {hi}/{nq} incoming polar nodes", flush=True)
    if not Shape(**c.get("shape", {})).valid_mean(c["index"], total):
        raise FloatingPointError("bad average")
    return total, {
        "cache_this_run": sweep_stats
        if sweep_stats is not None
        else (cache.stats() if cache is not None else None),
        "node_block": block,
        "compact_mean": compact,
        "blocks": stats,
        "total": sum(item["total"] for item in stats),
        "peak": max(item["peak"] for item in stats),
        "lin": lin,
        "lout": c["lout"],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--lin", type=int)
    p.add_argument(
        "--angle-roll",
        action="store_true",
        help="project to 181 angles before accumulating covariance",
    )
    p.add_argument(
        "--node-block", type=int, help="resume in blocks of polar nodes, implies --angle-roll"
    )
    p.add_argument("--stop-after", type=int, help="stop after this many additional node blocks")
    p.add_argument(
        "--resident-mib",
        type=int,
        help="stream rotation/angle tables, retaining this many MiB on GPU (0 for full streaming)",
    )
    p.add_argument(
        "--compact-mean",
        action="store_true",
        help="fold input and rotation bases for packets and size node blocks automatically",
    )
    p.add_argument(
        "--band-window-mib",
        type=int,
        help="host budget for single-pass full-order compact averaging",
    )
    args = p.parse_args()
    if args.band_window_mib is not None and (not args.compact_mean or args.band_window_mib < 1):
        p.error("--band-window-mib requires --compact-mean and a positive value")
    blocked = args.node_block is not None or args.compact_mean
    if args.stop_after is not None and (not blocked or args.stop_after < 1):
        p.error("--stop-after requires --node-block or --compact-mean and a positive count")
    if args.resident_mib is not None and args.resident_mib < 0:
        p.error("--resident-mib must be nonnegative")
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    if blocked:
        ans, stats = blocked_mean(
            args.folder,
            args.lin,
            args.node_block,
            args.stop_after,
            resident_mib=args.resident_mib,
            compact=args.compact_mean,
            band_window_mib=args.band_window_mib,
        )
        if ans is None:
            print("partial average saved")
            raise SystemExit(0)
    else:
        stream = None if args.resident_mib is None else StreamBasis(args.resident_mib)
        ans, stats = angular_mean_bands(
            args.folder, args.lin, angle_roll=args.angle_roll, stream=stream
        )
    prefix = "mean" if args.lin is None else f"mean-{args.lin}"
    csv(args.folder / ("mueller.csv" if args.lin is None else f"mueller-{args.lin}.csv"), ans)
    (args.folder / (prefix + ".json")).write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats), flush=True)
