"""Batched MBS CUDA Jones dyadics and symmetry-aware vector-harmonic transforms."""

import ctypes as ct
import struct
import subprocess
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from fields import DEFAULT_ASPECT, detectors, geometry
from optics import D6H, DEFAULT_SHAPE, layout
from polar import meridian
from project import groups, incident, modes
from scipy.special import roots_legendre

PROJECTION_BYTES = 768 << 20


class Handle(ct.Structure):
    _fields_ = [("data", ct.c_char * 64)]


class CudaSource:
    """One CUDA allocation owned by the optical worker. Acknowledge only after copying."""

    @staticmethod
    def launch(
        ka,
        depth,
        points,
        batch,
        *,
        ipc=True,
        paired=False,
        strict=False,
        ray_model=None,
        po_power=None,
        packet_profile=None,
        beam_importance=0.0,
        index=1.3116,
        wavelength=0.532,
        aspect=DEFAULT_ASPECT,
        shape=DEFAULT_SHAPE,
    ):
        """Start the CUDA context before PyTorch is imported by the CLI."""
        args = (
            *geometry(ka, wavelength, aspect),
            index,
            wavelength,
            depth,
            batch,
            points,
            int(ipc),
        )
        cmd = [Path(__file__).with_name("po_cuda"), *map(str, args)]
        if not 0 <= beam_importance < 1:
            raise ValueError("relative beam importance must be in [0,1)")
        if ray_model is not None:
            if ray_model not in ("hybrid", "go-packet") or paired or strict:
                raise ValueError("invalid CUDA aperture approximation")
            if shape.kind not in (1, 10) or shape.kappa or not np.isfinite(index) or index < 1:
                raise ValueError("ray packets require a real index >= 1 and a hexagonal column")
            if ray_model == "hybrid":
                if packet_profile not in ("gaussian", "sinc") or po_power is None:
                    raise ValueError("hybrid packets need a profile and PO power budget")
                cmd.insert(1, "--moment-" + packet_profile)
            else:
                cmd.insert(1, "--go-packet")
        if packet_profile is not None and ray_model != "hybrid":
            raise ValueError("aperture profiles require hybrid mode")
        if po_power is not None:
            if ray_model is None or not 0 <= po_power <= 1:
                raise ValueError("PO power requires ray packets and a fraction in [0,1]")
            cmd[1:1] = ["--po-power", str(po_power)]
        if strict:
            if paired or shape.kind not in (1, 10):
                raise ValueError("use strict surface with type 1 or 10")
            cmd.insert(1, "--surface-strict")
        if paired:
            if not ipc or beam_importance or shape.trace_jones or shape.kind not in (1, 10) or shape.kappa or index < 1 or not 1 <= depth <= 30:
                raise ValueError("CUDA surface pairs require IPC, real n>=1, type 1 or 10, depth 1..30 and no cutoff")
            cmd.insert(1, "--surface-paired")
        shape.extend(cmd, ka, beam_importance)
        return subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    def __init__(
        self, ka, depth, grid, batch, ipc=True, *, beam_importance=0.0, worker=None, **optics
    ):
        import torch

        self.ptr = ct.c_void_p()
        self.ipc = ipc
        self.paired = optics.get("paired", False)
        self.increment = None
        self.n = len(grid)
        self.batch = batch
        self.p = None
        if ipc:
            torch.cuda.init()
            self.rt = ct.CDLL("libcudart.so.12")
            self.rt.cudaGetErrorString.restype = ct.c_char_p
            self.rt.cudaIpcOpenMemHandle.argtypes = [ct.POINTER(ct.c_void_p), Handle, ct.c_uint]
            self.rt.cudaIpcCloseMemHandle.argtypes = [ct.c_void_p]
            self.rt.cudaMemcpy.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_size_t, ct.c_int]
        self.p = (
            worker
            if worker is not None
            else self.launch(
                ka, depth, len(grid), batch, ipc=ipc, beam_importance=beam_importance, **optics
            )
        )
        try:
            self.p.stdin.write(memoryview(np.ascontiguousarray(grid, np.float32)).cast("B"))
            self.p.stdin.flush()
            if ipc:
                handle = Handle.from_buffer_copy(self.read(64))
                self.check(self.rt.cudaIpcOpenMemHandle(ct.byref(self.ptr), handle, 1))
        except BaseException:
            self.close()
            raise

    def check(self, code):
        if code:
            raise RuntimeError(self.rt.cudaGetErrorString(code).decode())

    def read(self, n):
        data = self.p.stdout.read(n)
        if len(data) != n:
            raise RuntimeError(f"CUDA worker short read {len(data)}/{n}, status {self.p.poll()}")
        return data

    def __enter__(self):
        return self

    def close(self):
        if self.ptr.value:
            self.check(self.rt.cudaIpcCloseMemHandle(self.ptr))
            self.ptr = ct.c_void_p()
        if self.p is not None:
            self.p.stdin.close()
            # A cancelled IPC series can have one outstanding four-byte
            # notification. Let the worker see EOF at the acknowledgement.
            if not self.ipc:
                self.p.stdout.close()
            status = self.p.wait()
            self.p.stdout.close()
            self.p = None
            if status:
                raise RuntimeError(f"CUDA worker status {status}")

    def __exit__(self, *args):
        self.close()

    def _submit(self, inc, more=False):
        n = len(inc)
        if not (0 < n <= self.batch):
            raise ValueError("input batch size")
        self.p.stdin.write(
            struct.pack("i", -n if more else n)
            + np.ascontiguousarray(inc, np.float64).reshape(n, 2).tobytes()
        )
        self.p.stdin.flush()

    def _receive(self, n, *, acknowledge=False):
        shape = (n, self.n, 2, 2)
        # rotate_jones_precomputed_gpu leaves out the 1/2 of the CPU Jones dyadic.
        # FullAuto normally applies 1/4 to intensities in mueller_batch_kernel.
        # Here we export amplitudes, so account for 1/2 before the transform.
        if not self.ipc:
            return np.frombuffer(self.read(n * self.n * 32), np.complex64).reshape(shape) * 0.5
        if struct.unpack("i", self.read(4))[0] != n:
            raise RuntimeError("invalid CUDA batch length")
        import torch

        if self.paired:
            # The increment is in physical Jones units, with the detector
            # axes already brought to the incident laboratory basis.
            extra = np.frombuffer(self.read(n * 64), np.complex128).reshape(n, 2, 2)
            self.increment = gpu(extra.astype(np.complex64))
        j = torch.empty(shape, device="cuda", dtype=torch.complex64)
        self.check(self.rt.cudaMemcpy(j.data_ptr(), self.ptr, j.numel() * 8, 3))
        # Device-to-device cudaMemcpy can be asynchronous with respect to the host.
        self.check(self.rt.cudaDeviceSynchronize())
        if acknowledge:
            self.p.stdin.write(b"\x01")
            self.p.stdin.flush()
        return j.mul_(0.5)

    def sample(self, inc):
        self._submit(inc)
        return self._receive(len(inc))

    def samples(self, batches):
        """Stream a finite sequence. Consume in order or close this source.

        The worker can trace the following batch on CPU during diffraction,
        but cannot reuse device memory until _receive has copied the field.
        No second Jones buffer is needed in the worker.
        """
        if not self.ipc:
            for batch in batches:
                yield self.sample(batch)
            return
        batches = list(batches)
        if not batches:
            return
        for batch in batches:
            if not 0 < len(batch) <= self.batch or np.shape(batch) != (len(batch), 2):
                raise ValueError("expected batches of (theta, phi) pairs")
        count = len(batches)
        self._submit(batches[0], count > 1)
        if count > 1:
            self._submit(batches[1], count > 2)
        for i, batch in enumerate(batches):
            field = self._receive(len(batch), acknowledge=i + 1 < count)
            # Queue the next trace before Python projects this field.
            if i + 2 < count:
                self._submit(batches[i + 2], i + 3 < count)
            yield field
            del field


def idx(a):
    import torch

    return torch.as_tensor(np.ascontiguousarray(a), device="cuda", dtype=torch.int64)


def gpu(a):
    import torch

    return torch.as_tensor(np.ascontiguousarray(a), device="cuda", dtype=torch.complex64)


def stamp():
    import torch

    torch.cuda.synchronize()
    return time.perf_counter()


@lru_cache(maxsize=1)
def _polar_kernel():
    library = Path(__file__).with_name("po_polar.so")
    if not library.is_file():
        return None
    fn = ct.CDLL(str(library)).po_meridian
    fn.argtypes = [ct.c_void_p, ct.c_int, ct.c_int, ct.c_void_p, ct.c_void_p]
    fn.restype = ct.c_int
    return fn


def gpu_meridian(theta, limit):
    """Fill the table on the active PyTorch stream, with a CPU fallback."""
    import torch

    theta = np.asarray(theta, dtype=np.float64)
    if theta.ndim != 1 or limit < 1:
        raise ValueError("expected a vector of polar angles and a positive degree")
    fn = _polar_kernel()
    if fn is None or not (0 < len(theta) <= 65535):
        return gpu(meridian(theta, limit))
    trig = torch.as_tensor(np.column_stack((np.cos(theta), np.sin(theta))), device="cuda")
    table = torch.empty(
        (len(theta), 2, 2 * limit * (limit + 2)), device="cuda", dtype=torch.complex64
    )
    err = fn(
        trig.data_ptr(),
        len(theta),
        limit,
        table.data_ptr(),
        torch.cuda.current_stream().cuda_stream,
    )
    if err:
        raise RuntimeError(f"CUDA meridian launch error {err}")
    return table


def polar_data(ms, inc):
    t, ti = np.unique(inc[:, 0], return_inverse=True)
    ph, pi = np.unique(inc[:, 1], return_inverse=True)
    limit = int(ms[0, -1])
    polar = gpu_meridian(t, limit)
    phases = gpu(np.exp(1j * ph[:, None] * np.arange(-limit, limit + 1)))
    phase = phases.index_select(1, idx(ms[1] + limit))
    return polar, phase, idx(ti), idx(pi)


def sector_data(ms, nrows, sym=D6H):
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        rows = ids[ids < nrows]
        rev = ids - 4 * ms[1, ids]
        sign = gpu(1 - 2 * ms[2, ids])
        yield (s, h), idx(ids), idx(rev), len(rows), sign


def _ring_indices(rings, orders):
    """Gather each signed azimuth m modulo the local rather than global width."""
    widths = np.repeat([n for n, _ in rings], [r for _, r in rings])[:, None]
    starts = widths.cumsum(axis=0) - widths
    return (starts + np.asarray(orders)[None, :] % widths).ravel()


def _ring_fft(j, rings):
    """Unnormalised forward FFT per polar node, batched by equal azimuthal width."""
    import torch

    first = 0
    spectra = []
    for m, count in rings:
        last = first + count * m
        slab = j[:, first:last].reshape(len(j), count, m, 2, 2)
        spectra.append(torch.fft.fft(slab, dim=2).flatten(1, 2))
        first = last
    return torch.cat(spectra, dim=1)


def folded_output(to, scale, lout, npo, limit, packet_width, *, rows=None, orders=None,
                  adaptive_rings=None):
    """One polar matrix for both signs of m and both polarizations.

    For m>=0 write the weighted conjugate row as [a,b]. Its partner
    is [i*b,-i*a]. At -m the pair becomes (-1)^m [-a,b], [i*b,i*a].
    Apply these signs and permutations to the Jones columns before GEMM.
    The identities commute with a common Fourier transform in degree.
    """
    import torch
    from packet_basis import project_degrees

    nout = len(to)
    table = meridian(to, lout, positive_limit=limit, positive_orders=orders)
    loc = np.full(2 * lout * (lout + 2), -1, dtype=int)
    blocks = []
    offset = 0
    # Narrow groups avoid multiplying long padded tails at high |m|.
    for start in range(0, limit + 1, 96):
        stop = min(start + 96, limit + 1)
        height = lout + 1 - max(start, 1)
        ms = (
            np.arange(start, stop)
            if orders is None
            else orders[(orders >= start) & (orders < stop)]
        )
        if not len(ms):
            continue
        left = torch.empty((len(ms), height, 2 * nout), dtype=torch.complex64, device="cuda")
        for k, m in enumerate(ms):
            ls = np.arange(max(m, 1), lout + 1)
            column = m if orders is None else np.searchsorted(orders, m)
            block = table[ls, column].transpose(0, 2, 1).reshape(len(ls), 2 * nout).conj()
            block *= scale
            if packet_width != 1:
                project_degrees(block, packet_width)
            left[k, : len(ls)].copy_(torch.from_numpy(block))
            left[k, len(ls) :].zero_()
            ids = 2 * (ls**2 - 1 + ls + m)
            pos = offset + 4 * (k * height + np.arange(len(ls)))
            loc[ids], loc[ids + 1] = pos, pos + 1
            if m:
                neg = ids - 4 * m
                loc[neg], loc[neg + 1] = pos + 2, pos + 3
        offset += left.shape[0] * height * 4
        phase = gpu(((-1.0) ** ms)[:, None] * np.array([1.0, 1j]))
        az = np.r_[ms, -ms]
        flat = az % npo if adaptive_rings is None else _ring_indices(adaptive_rings, az)
        blocks.append((left, idx(flat), phase))
    loc = select_output(loc, rows)

    def transform(j):
        n = len(j)
        if adaptive_rings is None:
            z = torch.fft.fft(j.reshape(n, nout, npo, 2, 2), dim=2)
        else:
            z = _ring_fft(j, adaptive_rings)
        out = z.new_empty((offset, 2 * n))
        pos = 0
        for left, az, phase in blocks:
            k, height = left.shape[:2]
            if adaptive_rings is None:
                selected = z.index_select(2, az)
            else:
                selected = z.index_select(1, az).view(n, nout, 2 * k, 2, 2)
            fields = selected.permute(2, 1, 3, 0, 4).reshape(2, k, nout, 2, n * 2)
            del selected
            u, v = fields[0].unbind(2)
            um, vm = fields[1].unbind(2)
            rhs = torch.stack((u, -v, -um, vm, v, u, vm, um), dim=2).view(k, 2 * nout, 8 * n)
            dest = out[pos : pos + k * height * 4].view(k, height, 8 * n)
            torch.bmm(left, rhs, out=dest)
            rows = dest.view(k, height, 4, n * 2)
            rows[:, :, 1].mul_(1j)
            rows[:, :, 2:].mul_(phase[:, None, :, None])
            pos += k * height * 4
            del fields, u, v, um, vm, rhs
        return out.index_select(0, loc)

    return transform


def select_output(loc, rows):
    if rows is None:
        return idx(loc[loc >= 0])
    if np.any(loc[rows] < 0):
        raise ValueError("requested rows outside output spectrum")
    return idx(loc[rows])


def output_transform(
    lout, nout, face=None, azimuths=None, *, packet_width=1, max_m=None, rows=None, adaptive=None
):
    """Return the detector grid and the outgoing Jones-to-multipole transform."""
    import torch

    om = modes(lout)
    nr = om.shape[1]
    npo = 2 * nout if azimuths is None else azimuths
    adaptive_rings = None
    if adaptive is None:
        mu, wo = roots_legendre(nout)
        to = np.arccos(mu)
        weights = wo * (2 * np.pi / npo)
        grid = detectors(to[:, None], np.arange(npo) * 2 * np.pi / npo)
    else:
        if face is not None or azimuths is not None:
            raise ValueError("use the direct transform with an adaptive outgoing grid")
        to, weights, grid, adaptive_rings, _ = adaptive
        nout = len(to)
    if face is None:
        from packet_basis import WIDTHS, project_rows

        limit = lout if max_m is None else max_m
        if not 0 <= limit <= lout or npo < 2 * limit + 1 or packet_width not in WIDTHS:
            raise ValueError("invalid output spectrum or packet width")
        scale = np.repeat(weights, 2)
        # On small grids the extra column permutations cost more than the
        # padded basis. Keep the single GEMM for those calls.
        orders = None if rows is None else np.unique(abs(om[1, rows]))
        if lout >= 96:
            return grid, folded_output(
                to, scale, lout, npo, limit, packet_width, rows=rows, orders=orders,
                adaptive_rings=adaptive_rings,
            )
        az = np.arange(-limit, limit + 1) if rows is None else np.unique(om[1, rows])
        size = 2 * lout
        polar = meridian(to, lout)
        left = np.zeros((len(az), size, 2 * nout), dtype=np.complex64)
        loc = np.full(nr, -1, int)
        for k, m in enumerate(az):
            ls = np.arange(max(abs(m), 1), lout + 1)
            ids = (2 * (ls[:, None] ** 2 - 1 + ls[:, None] + m) + np.arange(2)).ravel()
            block = polar.transpose(2, 0, 1)[ids].reshape(len(ids), 2 * nout).conj()
            block *= scale
            if packet_width != 1:
                project_rows(block, packet_width)
            left[k, : len(ids)] = block
            loc[ids] = k * size + np.arange(len(ids))
        del polar
        left = gpu(left)
        loc = select_output(loc, rows)
    else:
        if max_m is not None or packet_width != 1 or rows is not None:
            raise ValueError("face projection and direct output packets are incompatible")
        from face_basis import matrices

        b = meridian(to, lout) * wo[:, None, None] * (2 * np.pi / npo)
        az = np.asarray(sorted(set(face) | {-m for m in face}))
        if npo < 2 * max(az) + 1:
            raise ValueError("undersampled output azimuths")
        size = 2 * max(v.shape[1] for v in face.values())
        left = np.zeros((len(az), size, 2 * nout), np.complex64)
        loc = np.full(nr, -1, dtype=int)
        # Project onto the reduced polar functions directly, before any T block exists.
        basis = matrices(om, face)
        for j, m in enumerate(az):
            for h in (0, 1):
                ids, u = basis[m, h]
                count = u.shape[1]
                sl = slice(h * count, (h + 1) * count)
                left[j, sl] = (b[:, :, ids].reshape(2 * nout, -1) @ u).conj().T
                loc[ids[:count]] = j * size + h * count + np.arange(count)
        loc = select_output(loc, None)
        left = gpu(left)
    az_count = len(az)
    az = idx(az % npo if adaptive_rings is None else _ring_indices(adaptive_rings, az))

    def transform(j):
        n = len(j)
        if adaptive_rings is None:
            z = torch.fft.fft(j.reshape(n, nout, npo, 2, 2), dim=2)
            selected = z.index_select(2, az)
        else:
            z = _ring_fft(j, adaptive_rings)
            selected = z.index_select(1, az).view(n, nout, az_count, 2, 2)
        rings = selected.permute(2, 1, 3, 0, 4).reshape(az_count, 2 * nout, n * 2)
        return torch.bmm(left, rings).reshape(-1, n * 2).index_select(0, loc)

    return grid, transform


def order_layout(ms, ids, phase):
    """Sort a sector into contiguous groups of equal m, retaining all degrees."""
    orders = ms[1, ids]
    perm = np.argsort(orders, kind="stable")
    _, first = np.unique(orders[perm], return_index=True)
    by_m = ids[perm]
    az = phase.index_select(1, idx(by_m[first]))
    spans = list(zip(first.tolist(), first[1:].tolist() + [len(ids)]))
    return idx(by_m), az, spans, perm


def _sector_projection(buf, polar, weights, nphi, plans, blocks):
    import torch

    # No quadrature approximation. First contract phi, then all degrees
    # sharing a given azimuthal order in a single GEMM.
    nt = len(weights)
    waves = buf[:, : 2 * nt * nphi].view(len(buf), nt, nphi, 2).transpose(2, 3)
    weighted = (polar * weights[:, None, None]).reshape(nt * 2, -1)

    def reduce_phi(r, phase):
        slab = waves.index_select(0, r).reshape(-1, nphi)
        return (slab @ phase).view(len(r), nt, 2, -1)

    for key, rows, rev, sign, cols, az, spans, inverse in plans:
        f = reduce_phi(rows, az)
        if rev is not None:
            f.addcmul_(reduce_phi(rev, az.conj()), sign)
        f = f.permute(3, 0, 1, 2).contiguous().view(len(spans), len(rows), nt * 2)
        basis = weighted.index_select(1, cols)
        dest = blocks[key]
        u = torch.empty_like(dest)
        for t, (a, b) in enumerate(spans):
            torch.mm(f[t], basis[:, a:b], out=u[:, a:b])
        dest.add_(u.index_select(1, inverse))
        del f, basis, u


def _separate_inputs(ms, nr, phase, blocks, nphi, steps):
    """Bound the extra storage and keep the original path for a partial ring."""
    import torch

    max_block = max(t.numel() * t.element_size() for t in blocks.values())
    free = torch.cuda.mem_get_info()[0]
    budget = min(PROJECTION_BYTES, free // 6)
    # Include the weighted polar basis when the input band greatly exceeds the output.
    slab = min(steps // nphi, budget // (16 * nr * nphi), free // (6 * 16 * ms.shape[1]))
    if steps % nphi or nphi < 3 or not slab or 3 * max_block + 3 * budget > free:
        return None
    plans = []
    sym = layout(blocks)
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        rows = ids[ids < nr]
        if not len(rows):
            continue
        cols, az, spans, perm = order_layout(ms, ids, phase)
        # Vertical reflection swaps m and -m. The incident polarization
        # sign cancels, leaving (-1)^m times the two component signs.
        signs = ((-1) ** s * (1 - 2 * ms[2, rows]))[:, None] * np.array([-1.0, 1.0])
        plans.append(
            (
                (s, h),
                idx(rows),
                idx(rows - 4 * ms[1, rows]) if sym.vertical else None,
                gpu(signs)[:, None, :, None],
                cols,
                az,
                spans,
                idx(np.argsort(perm)),
            )
        )
    buf = torch.empty((nr, 2 * slab * nphi), device="cuda", dtype=torch.complex64)
    return slab, buf, plans


def _pair_projector(om, polar, phase, limit):
    """Meridional basis at the antipode, with the two polarization parities."""
    import torch

    nr = om.shape[1]
    ell, _, pol = om
    sign = (1 - 2 * ((ell + pol) % 2)) * (4 * np.pi / (limit * (limit + 2)))
    # gpu_project factors out the incident quadrature weight, so no weight
    # should be divided out here. Store just the output degrees.
    vectors = (polar[:, :, :nr].conj() * gpu(sign)).transpose(1, 2).contiguous()
    factors = phase[:, :nr].conj().resolve_conj().contiguous()

    def add(out, delta, ti, pi):
        # Limit extra workspace to a few MiB per temporary even if the
        # user requests a large batch on the optical worker.
        tile = max(1, (16 << 20) // (nr * 16))
        for lo in range(0, len(ti), tile):
            s = slice(lo, min(len(ti), lo + tile))
            patch = torch.bmm(vectors.index_select(0, ti[s]), delta[s])
            patch.mul_(factors.index_select(0, pi[s])[:, :, None])
            out[:, 2 * s.start : 2 * s.stop].add_(patch.transpose(0, 1).reshape(nr, -1))

    return add


def gpu_project(
    ka,
    depth,
    lin,
    nt,
    nphi,
    nout,
    lout,
    batch=64,
    limit=None,
    *,
    worker=None,
    wavelength=0.532,
    index=1.3116,
    aspect=DEFAULT_ASPECT,
    shape=DEFAULT_SHAPE,
    adaptive=None,
    paired=False,
    strict=False,
):
    import torch

    if not (3 <= lout <= lin and nt > lin and nphi > 2 * lin and nout > lout):
        raise ValueError("undersampled grid")
    tic = time.perf_counter()
    torch.cuda.reset_peak_memory_stats()
    ms = modes(lin)
    om = modes(lout)
    nr = om.shape[1]
    sym = shape.symmetry
    inc, wi = incident(nt, nphi, sym)
    grid, transform = output_transform(lout, nout, adaptive=adaptive)
    polar, phase, ti, pi = polar_data(ms, inc)
    add_pair = _pair_projector(om, polar, phase, lout) if paired else None
    sets = list(sector_data(ms, nr, sym))
    blocks = {
        key: torch.zeros((n, len(ids)), dtype=torch.complex64, device="cuda")
        for key, ids, _, n, _ in sets
    }
    weights = gpu(wi * (1j * (sym.multiplicity // (2 if sym.vertical else 1)) / (2 * wavelength)))
    stats = {"trace_po_s": 0.0, "out_s": 0.0, "in_s": 0.0, "pairs": 0}
    steps = len(inc) if limit is None else min(limit, len(inc))
    width = nphi // sym.azimuths
    with CudaSource(
        ka,
        depth,
        grid,
        batch,
        worker=worker,
        paired=paired,
        strict=strict,
        wavelength=wavelength,
        index=index,
        aspect=aspect,
        shape=shape,
    ) as src:
        plan = _separate_inputs(ms, nr, phase, blocks, width, steps)
        stats["separate_inputs"] = plan is not None
        if plan is not None:
            slab, buf, plans = plan
            first = 0
        stats["setup_s"] = stamp() - tic
        stats["free_at_start"] = torch.cuda.mem_get_info()[0]
        fields = src.samples(inc[a : min(a + batch, steps)] for a in range(0, steps, batch))
        for start in range(0, steps, batch):
            sl = slice(start, min(steps, start + batch))
            n = sl.stop - start
            t = stamp()
            j = next(fields)
            t1 = stamp()
            out = transform(j)
            if paired:
                add_pair(out, src.increment, ti[sl], pi[sl])
            t2 = stamp()
            if plan is None:
                right = polar[ti[sl]] * phase[pi[sl], None, :]
                right *= weights[sl, None, None]
                right = right.reshape(n * 2, -1).T.contiguous()
                for key, ids, rev, count, sign in sets:
                    dest = blocks[key]
                    dest.addmm_(out[ids[:count]], right[ids].T)
                    if sym.vertical:
                        dest.addmm_(
                            out[rev[:count]] * sign[:count, None], (right[rev] * sign[:, None]).T
                        )
                del right
            else:
                pos = start
                while pos < sl.stop:
                    end = min(first + slab * width, steps)
                    next_pos = min(sl.stop, end)
                    buf[:, 2 * (pos - first) : 2 * (next_pos - first)] = out[
                        :, 2 * (pos - start) : 2 * (next_pos - start)
                    ]
                    pos = next_pos
                    if pos == end:
                        _sector_projection(
                            buf,
                            polar.index_select(0, ti[first:end:width]),
                            weights[first:end:width],
                            width,
                            plans,
                            blocks,
                        )
                        first = end
            stats["trace_po_s"] += t1 - t
            stats["out_s"] += t2 - t1
            stats["in_s"] += stamp() - t2
            stats["pairs"] += n * len(grid)
            if start == 0 or (start // batch + 1) % 16 == 0 or start + n == steps:
                print(
                    f"{start + n}/{steps} incidences in {time.perf_counter() - tic:.3f}s",
                    flush=True,
                )
            del j, out
        fields.close()
        stats["free_last"] = torch.cuda.mem_get_info()[0]
        stats["torch_peak_bytes"] = torch.cuda.max_memory_allocated()
    if any(not torch.isfinite(b).all().item() for b in blocks.values()):
        raise FloatingPointError("Non-finite PO matrix")
    stats["total"] = stamp() - tic
    return ms, blocks, stats
