"""Finite-band analytical control for a direct, paired PO estimate."""

import ctypes as ct
import json
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

from optics import layout
from polar import meridian
from project import expand, groups, load, modes, project, save
from run import csv
from so3 import angular_mean


def candidates(a, optics):
    if a.control_from:
        yield {"last": True}
        return

    # The first trial reduces both spectral orders and the integration grid.
    # An undersized control increases variance, but its own SO(3) mean cancels.
    def scaled(n, step=1):
        return step * ((7 * n + 10 * step - 1) // (10 * step))

    lin, lout = max(3, scaled(a.lin)), max(3, scaled(a.lout))
    if (lin, lout) != (a.lin, a.lout):
        sym = optics["shape"].symmetry
        yield {
            "lin": lin,
            "lout": lout,
            "nt": max(scaled(a.nt, 2), 2 * (lin // 2 + 1)),
            "nphi": max(scaled(a.nphi, sym.azimuths), (2 * lin // sym.azimuths + 1) * sym.azimuths),
            "nout": max(scaled(a.nout), lout + 1),
            "last": False,
        }
    yield {"lin": a.lin, "lout": a.lout, "nt": a.nt, "nphi": a.nphi, "nout": a.nout, "last": True}


@lru_cache(maxsize=1)
def kernel():
    library = Path(__file__).with_name("po_synthesis.so")
    if not library.is_file():
        raise RuntimeError("rebuild the CPU helpers with make tmatrix-cpu")
    fn = ct.CDLL(str(library)).po_planes
    fn.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 3
    fn.restype = ct.c_int
    return fn


def synthesize(c, grid, lout):
    """Contract harmonics at the requested detector directions only."""
    c = np.ascontiguousarray(c, dtype=np.complex128)
    grid = np.ascontiguousarray(grid, dtype=np.float64)
    n, points, dim = grid.shape
    if dim != 6 or c.shape != (n, 2 * lout * (lout + 2), 2) or n * points >= 2**31:
        raise ValueError("invalid expansion or detector dimensions")
    result = np.empty((n, points, 2, 2), dtype=np.complex128)
    if kernel()(n, points, lout, grid.ctypes.data, c.ctypes.data, result.ctypes.data):
        raise RuntimeError("plane synthesis failed")
    if not np.isfinite(result).all():
        raise FloatingPointError("invalid synthesized field")
    return result


class Control:
    def __init__(self, ms, blocks, optics, summary):
        self.ms, self.blocks, self.optics = ms, blocks, optics
        sym = optics["shape"].symmetry
        if layout(blocks) != sym or not np.array_equal(ms, modes(int(ms[0, -1]))):
            raise ValueError("incompatible symmetry or mode ordering")
        self.lin = int(ms[0, -1])
        self.rows = sum(len(b) * (2 if s in (1, 2) else 1) for (s, _), b in blocks.items())
        if not 0 < self.rows <= ms.shape[1]:
            raise ValueError("invalid outgoing order")
        self.lout = int(ms[0, self.rows - 1])
        for s, h, ids in groups(ms, sym):
            if s < 4 and blocks[s, h].shape != (np.count_nonzero(ids < self.rows), len(ids)):
                raise ValueError("incomplete rectangular control")
        if self.rows != 2 * self.lout * (self.lout + 2):
            raise ValueError("incomplete outgoing degree")
        self.summary = dict(
            **summary, lin=self.lin, lout=self.lout, T_bytes=sum(b.nbytes for b in blocks.values())
        )
        self.batch = max(1, min(256, (128 << 20) // (64 * ms.shape[1])))

    def field(self, inc, grid):
        # Nonuniform incidence. The meridional recurrence avoids separate
        # calls to the spherical-harmonic functions at every (l,m) and sample.
        n = len(inc)
        polar = meridian(inc[:, 0], self.lin, dtype=np.complex128)
        phase = np.exp(1j * inc[:, 1, None] * np.arange(-self.lin, self.lin + 1))
        polar *= phase[:, None, self.ms[1] + self.lin]
        a = polar.reshape(n * 2, -1).T.conj()
        del polar
        c = np.empty((self.rows, n * 2), complex)
        for ids, b in expand(self.ms, self.blocks):
            c[ids[: len(b)]] = b @ a[ids]
        c *= -2j * self.optics["wavelength"]
        return synthesize(c.reshape(self.rows, n, 2).transpose(1, 0, 2), grid, self.lout)

    def mean(self, a, dest):
        start = time.perf_counter()
        wavelength = self.optics["wavelength"]
        if a.backend == "cuda":
            import torch

            from gpu_mean import angular_mean_cuda

            torch.backends.cuda.matmul.allow_tf32 = False
            b = {
                k: torch.as_tensor(x, device="cuda", dtype=torch.complex64)
                for k, x in self.blocks.items()
            }
            value, _ = angular_mean_cuda(self.ms, b, a.chunk or 1536, wavelength=wavelength)
        else:
            value = angular_mean(self.ms, self.blocks, wavelength=wavelength)
        d = dest / "control"
        d.mkdir()
        csv(d / "mueller.csv", value)
        if not a.mean_only and not a.control_from:
            save(d / "T.npz", self.ms, self.blocks)
        meta = {
            **self.summary,
            "mean_and_save_seconds": time.perf_counter() - start,
            "shape": self.optics["shape"].info(),
            "wavelength_um": wavelength,
            "ka": a.ka,
            "index": self.optics["index"],
        }
        (d / "run.json").write_text(json.dumps(meta, indent=2) + "\n")
        return value


def build(a, recipe, optics):
    kernel()
    if a.control_from:
        path = a.control_from
        info = json.loads((path / "run.json").read_text())
        if (
            info["ka"] != a.ka
            or info["index"] != optics["index"]
            or info["wavelength_um"] != optics["wavelength"]
            or info.get("shape", optics["shape"].info()) != optics["shape"].info()
        ):
            raise ValueError("control does not match the requested optics")
        ms, blocks = load(path / "T.npz")
        if a.backend == "cuda":
            # Use exactly the same rounded coefficients in the sampled term.
            blocks = {k: b.astype(np.complex64, copy=False) for k, b in blocks.items()}
        return Control(ms, blocks, optics, {"source": str(path.resolve()), "depth": info["depth"]})
    args = (
        a.ka,
        a.control_depth,
        recipe["lin"],
        recipe["nt"],
        recipe["nphi"],
        recipe["nout"],
    )
    if a.backend == "cuda":
        import torch

        from gpu_project import gpu_project

        torch.backends.cuda.matmul.allow_tf32 = False
        ms, raw, _ = gpu_project(*args, recipe["lout"], a.batch, **optics)
        blocks = {k: b.cpu().numpy() for k, b in raw.items()}
    else:
        ms, blocks, _ = project(*args, Lout=recipe["lout"], **optics)
    return Control(
        ms,
        blocks,
        optics,
        {
            "depth": a.control_depth,
            "nt": recipe["nt"],
            "nphi": recipe["nphi"],
            "nout": recipe["nout"],
        },
    )
