"""Lossless symmetries of the incident basis and of the rotation generator."""

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np
import torch
from scipy.linalg import eigh_tridiagonal

from bands import input_packets
from gpu_project import gpu
from polar import meridian


class MeanKernels:
    """Optional fused kernels on the current PyTorch stream, complex64 only."""

    def __init__(self, path):
        lib = ct.CDLL(str(path))
        ptr, integer = ct.c_void_p, ct.c_int
        self.columns = lib.po_input_columns
        self.columns.argtypes = [ptr, ptr, integer, integer, integer, integer, integer, ptr]
        self.reflect = lib.po_reflection
        self.reflect.argtypes = [ptr, ptr, ptr, integer, integer, integer, ptr]
        self.roll = lib.po_roll_pairs
        self.roll.argtypes = [ptr, ptr, integer, integer, ptr]

        self.polar = getattr(lib, "po_folded_table", None)
        if self.polar is not None:
            self.polar.argtypes = [ptr, ptr, ptr, ptr, integer, integer, ptr, ptr]

    def fill(self, t, order, data):
        u, v = np.cos(t), np.sin(t)
        inv = np.divide(1.0, v, out=np.zeros_like(v), where=abs(v) >= 1.0e-12)
        trig = torch.as_tensor(np.stack([u, v, inv]), device="cuda")
        diag, coeff, scale = recurrence(order, data.device)
        self.check(
            self.polar(
                trig.data_ptr(),
                diag.data_ptr(),
                coeff.data_ptr(),
                scale.data_ptr(),
                len(t),
                order,
                data.data_ptr(),
                torch.cuda.current_stream().cuda_stream,
            )
        )

    @staticmethod
    def check(err):
        if err:
            raise RuntimeError(f"CUDA mean kernel launch failed ({err})")

    def project(self, z):
        g, angles, pol, n, cols = z.shape
        if not (
            z.is_cuda
            and z.is_contiguous()
            and z.dtype == torch.complex64
            and z.data_ptr() % 16 == 0
            and (angles, pol, cols) == (181, 2, 2)
            and g > 2
            and z.numel() < 2**31
        ):
            raise ValueError("invalid roll layout")
        v = z.new_empty((181, 4, (g - 2) * n))
        self.check(
            self.roll(z.data_ptr(), v.data_ptr(), n, g - 2, torch.cuda.current_stream().cuda_stream)
        )
        return v


@lru_cache(maxsize=1)
def mean_kernels():
    try:
        return MeanKernels(Path(__file__).with_name("po_polar.so"))
    except (OSError, AttributeError):
        return None  # Older build or Python-only checkout.


@lru_cache(maxsize=1)
def recurrence(order, device):
    """Node-independent FP64 recurrence. O(L²) coefficients instead of O(N L²)."""
    diag = np.empty(order + 1)
    diag[0] = 1 / np.sqrt(4 * np.pi)
    scale = np.zeros(order + 1, np.complex128)
    for l in range(1, order + 1):
        diag[l] = -np.sqrt((2.0 * l + 1) / (2 * l))
        scale[l] = (-1j) ** l / np.sqrt(l * (l + 1))
    coeff = np.zeros((order * (order + 3) // 2, 2))
    off = 0
    for m in range(order + 1):
        l = np.arange(m + 1, order + 1, dtype=np.float64)
        offset = off + int(m > 0)
        block = coeff[offset : offset + len(l)]
        block[:, 0] = np.sqrt((4 * l * l - 1) / (l * l - m * m))
        block[:, 1] = np.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
        off = offset + len(l)
    return tuple(torch.as_tensor(v, device=device) for v in (diag, coeff, scale))


class FoldedInputs:
    """Store only nonnegative m and polarization 0, even for asymmetric shapes.

    The degree FFT mixes only degrees of the same parity. Within a transformed
    row, the polarization and both signs therefore remain well defined.
    """

    def __init__(self, t, order, width, kernels=None, *, storage=None):
        t = np.asarray(t, dtype=np.float64)
        if t.ndim != 1 or t.size == 0 or order < 1:
            raise ValueError("expected one or more polar angles and positive order")
        self.kernels = kernels
        size = order * (order + 3) // 2
        if storage is None:
            storage = torch.empty((size, len(t), 2), dtype=torch.complex64, device="cuda")
        self.bind(storage, order)
        if self.data.shape[1] != len(t):
            raise ValueError("table width must match the number of polar angles")
        if kernels is not None and kernels.polar is not None and order < 65535:
            kernels.fill(t, order, self.data)
            # Make the same contiguous, degree-last packet FFT as the CPU
            # table path. Only one m needs an extra device allocation.
            for slab in self.blocks:
                x = slab.view(len(slab), -1).T.contiguous()
                slab.view(len(slab), -1).copy_(input_packets(x, width).mH)
        else:
            basis = meridian(t, order, positive_limit=order)
            for m, slab in enumerate(self.blocks):
                values = basis[max(1, m) :, m]
                x = gpu(values.transpose(2, 1, 0).reshape(2 * len(t), -1))
                slab.view(len(slab), -1).copy_(input_packets(x, width).mH)

    def bind(self, data, order):
        if not (
            data.is_cuda
            and data.is_contiguous()
            and data.dtype == torch.complex64
            and data.data_ptr() % 16 == 0
            and data.ndim == 3
            and data.shape[0] == order * (order + 3) // 2
            and data.shape[2] == 2
        ):
            raise ValueError("invalid folded table")
        self.data = data
        self.blocks = data.split([order + 1 - max(1, m) for m in range(order + 1)])

    @classmethod
    def from_table(cls, data, order, kernels):
        """View a reloaded table in the same triangular layout as the builder."""
        obj = cls.__new__(cls)
        obj.kernels = kernels
        obj.bind(data, order)
        return obj

    def __getitem__(self, key):
        m, h = key
        v = self.blocks[abs(m)]
        # For the conjugated meridian the other polarization is (i B,-i A).
        # For negative m, apply (-1)^|m| and negate A first.
        sign = -1 if m < 0 and m % 2 else 1
        a = -sign if m < 0 else sign
        p = (h - max(1, abs(m)) - m) % 2
        y = torch.empty_like(v)
        if self.kernels is not None and v.numel() < 2**31:
            self.kernels.check(
                self.kernels.columns(
                    v.data_ptr(),
                    y.data_ptr(),
                    v.shape[1],
                    v.numel() // 2,
                    p,
                    a,
                    sign,
                    torch.cuda.current_stream().cuda_stream,
                )
            )
            return y.view(len(v), -1)
        torch.mul(v[p::2, :, 0], a, out=y[p::2, :, 0])
        torch.mul(v[p::2, :, 1], sign, out=y[p::2, :, 1])
        torch.mul(v[1 - p :: 2, :, 1], 1j * sign, out=y[1 - p :: 2, :, 0])
        torch.mul(v[1 - p :: 2, :, 0], -1j * a, out=y[1 - p :: 2, :, 1])
        return y.view(len(v), -1)


def reflection_basis(l, odd):
    """J_x commutes with m -> -m. The central row occurs only for even parity."""
    m = np.arange(int(odd), l)
    edge = 0.5 * np.sqrt((l - m) * (l + m + 1))
    if not odd:
        edge[0] *= np.sqrt(2.0)
    # Sorted eigenvalues are -l + odd, -l + odd + 2, ..., l - odd.
    _, u = eigh_tridiagonal(np.zeros(len(edge) + 1), edge)
    return np.ascontiguousarray(u, dtype=np.float32)


def evolve(u, v, phase, out=None):
    """Apply U diag(phase) U^T to complex columns with two real GEMMs."""
    x = u.T @ torch.view_as_real(v).view(len(u), -1)
    torch.view_as_complex(x.view(len(u), 2, -1, 2, 2)).mul_(phase[:, None, :, None])
    if out is not None:
        torch.mm(u, x, out=torch.view_as_real(out).view_as(x))
        return
    return torch.view_as_complex((u @ x).view(len(u), -1, 2))


class FoldedRotations:
    """Separate even and odd reflection in the real tridiagonal generator.

    Reflection concerns the spherical basis only. No particle symmetry is
    required. One integer spectrum table is shared by every degree.
    """

    def __init__(self, lout, budget, chunk=16 << 20, kernels=None):
        self.kernels = kernels
        self.lout = lout
        self.orders = np.arange(-lout, lout + 1)
        axis = (-1j) ** (self.orders % 4)
        axis[self.orders != 0] /= np.sqrt(2.0)
        self.axis = gpu(axis[:, None])
        self.blocks = []
        data, offsets, size = [], [], 0
        for degree in range(1, lout + 1):
            even, odd = (reflection_basis(degree, parity) for parity in (False, True))
            data.extend([even.ravel(), odd.ravel()])
            offsets.append((degree, size, size + even.size, size + even.size + odd.size))
            size += even.size + odd.size
            if size * even.itemsize >= chunk or degree == lout:
                self.blocks.append((budget.keep(np.concatenate(data)), offsets))
                data, offsets, size = [], [], 0

    def nodes(self, t):
        self.phase = gpu(np.exp(1j * self.orders[:, None] * t))
        return self

    def apply(self, raw):
        fast = self.kernels
        if fast is not None:
            if not (
                raw.is_cuda
                and raw.is_contiguous()
                and raw.dtype == torch.complex64
                and raw.shape == (2 * self.lout * (self.lout + 2), self.phase.shape[1], 2)
                and (2 * self.lout + 1) * 4 * raw.shape[1] < 2**31 - 256
            ):
                raise ValueError("invalid rotation layout")
            stream = torch.cuda.current_stream().cuda_stream
        for table, offsets in self.blocks:
            chunk = table.cuda()
            for l, start, middle, stop in offsets:
                even = chunk[start:middle].view(l + 1, l + 1)
                odd = chunk[middle:stop].view(l, l)
                sl = slice(self.lout - l, self.lout + l + 1)
                axis, phase = self.axis[sl], self.phase[sl]
                r = raw[2 * (l * l - 1) : 2 * l * (l + 2)].view(2 * l + 1, -1)
                if fast is not None:
                    # Store odd rows first and preserve the original even offset.
                    z = torch.empty_like(r)
                    fast.check(
                        fast.reflect(
                            r.data_ptr(), axis.data_ptr(), z.data_ptr(), l, r.shape[1], 0, stream
                        )
                    )
                    evolve(odd, z[:l], phase[1::2], out=z[:l])
                    evolve(even, z[l:], phase[::2], out=z[l:])
                    fast.check(
                        fast.reflect(
                            z.data_ptr(), axis.data_ptr(), r.data_ptr(), l, r.shape[1], 1, stream
                        )
                    )
                    del z
                    continue
                z = r * axis.conj()
                neg, pos = z[:l].flip(0), z[l + 1 :]
                b = evolve(odd, pos - neg, phase[1::2])
                pos.add_(neg)
                a = evolve(even, z[l:], phase[::2])
                r[:l].copy_((a[1:] - b).flip(0))
                a[1:].add_(b)
                r[l:].copy_(a)
                r.mul_(axis)
                del even, odd
            del chunk
