"""Coherent Jones amplitudes on detector grids in the particle frame."""

import mmap
import os
import subprocess
from pathlib import Path

import numpy as np
from optics import DEFAULT_ASPECT, DEFAULT_SHAPE

# 64 MiB for output buffers of four complex128 Jones amplitudes per detector.
MAX_JONES_PAIRS = 1 << 20
MIN_MAPPED_PAIRS = 1 << 14


def geometry(ka, wavelength=0.532, aspect=DEFAULT_ASPECT):
    flat = ka * wavelength / (2 * np.pi) * (8 * np.pi / (3 * np.sqrt(3) * aspect)) ** (1 / 3)
    return flat * aspect, 2 * flat / np.sqrt(3)


def detectors(t, p):
    t, p = np.broadcast_arrays(t, p)
    return np.stack(
        (
            np.sin(t) * np.cos(p),
            np.sin(t) * np.sin(p),
            np.cos(t),
            -np.sin(p),
            np.cos(p),
            np.zeros_like(p),
        ),
        axis=-1,
    ).reshape(-1, 6)


WORKERS = {
    "surface": "po_jones", "surface-strict": "po_jones", "surface-paired": "po_jones",
    "volume": "po_volume", "fresnel-tir": "po_fresnel",
    "fresnel-edge": "po_fresnel", "fresnel-paired": "po_fresnel",
}


PAIRED_LAWS = ("surface-paired", "fresnel-paired")


def _command(
    ka, depth, index, wavelength, beam_importance, aspect=DEFAULT_ASPECT, shape=DEFAULT_SHAPE,
    diffraction="surface",
    pair_order=None,
    split_pair=False,
):
    if shape.trace_jones and diffraction not in ("surface", "surface-strict"):
        raise ValueError("early trace cutoffs need unpaired surface PO")
    if diffraction not in WORKERS:
        raise ValueError("Unknown diffraction formula")
    if diffraction == "surface-strict" and shape.kind not in (1, 10):
        raise ValueError("surface-strict requires type 1 or 10")
    if diffraction in ("volume", "fresnel-tir", "fresnel-edge", *PAIRED_LAWS) and (
        not (np.isfinite(index) and index >= 1) or shape.kappa or depth < 1 or beam_importance or shape.kind not in (1, 10)
    ):
        raise ValueError("This diffraction law requires kind 1 or 10, real n >= 1, depth >= 1 and no cutoff")
    cmd = [
        Path(__file__).with_name(WORKERS[diffraction]),
        *map(str, (*geometry(ka, wavelength, aspect), index, wavelength, depth)),
    ]
    if not 0 <= beam_importance < 1:
        raise ValueError("relative beam importance must be in [0,1)")
    if diffraction == "surface-strict" or (diffraction == "surface-paired" and shape.kind == 10):
        # Dropping slivers in a concave trace also breaks mirror-related
        # paths. The convex prism needs no change to the original cutoff.
        cmd.insert(1, "--keep-fragments")
    if diffraction == "fresnel-edge":
        cmd.insert(1, "--edge-power")
    if diffraction in PAIRED_LAWS:
        if depth > 30:
            raise ValueError("Backward pairing requires type 1 or 10, depth 1..30")
        if pair_order is None:
            # Direct surveys use the circumscribed sphere. A T projection passes Lout.
            from outgrid import radii
            pair_order = int(np.ceil(radii(ka, shape, aspect, True)[0]))
        if isinstance(pair_order, bool) or not isinstance(pair_order, (int, np.integer)) or not 1 <= pair_order <= 65536:
            raise ValueError("pair_order must be a positive integer in 1..65536")
        flag = "--split-pair-order" if split_pair else "--pair-order"
        cmd[1:1] = [flag, str(int(pair_order))]
    elif pair_order is not None or split_pair:
        raise ValueError("pair_order and split_pair require a paired diffraction law")
    shape.extend(cmd, ka, beam_importance)
    return cmd


def _mapped(cmd, inc, grid, batch):
    """Reuse a worker and alternate two buffers. Views expire after the next yield."""
    count, points = len(inc), len(grid)
    if (
        not hasattr(os, "memfd_create")
        or not count
        or not points
        or "PO_REPORT_BEAMS" in os.environ
        or "PO_CPU_PIPE" in os.environ
    ):
        return None
    batch = min(batch, count)
    slots = 1 if batch == count else 2
    offset = 32 + 16 * count + 48 * points
    size = offset + 64 * slots * batch * points
    try:
        fd = os.memfd_create("po-grid")
    except OSError:
        return None
    try:
        os.ftruncate(fd, size)
        buf = mmap.mmap(fd, size)
    except OSError:
        os.close(fd)
        return None

    def produce():
        try:
            np.ndarray(4, np.uint64, buf)[:] = count, points, batch, slots
            np.ndarray((count, 2), np.float64, buf, 32)[:] = inc
            np.ndarray(grid.shape, np.float64, buf, 32 + 16 * count)[:] = grid
            out = np.ndarray((slots, batch, points, 2, 2), np.complex128, buf, offset)
            out.flags.writeable = False
            pipe = subprocess.PIPE
            with subprocess.Popen(
                [*cmd, "--mmap", str(fd)], stdin=pipe, stdout=pipe, pass_fds=(fd,), bufsize=0
            ) as p:
                # Authorize the first two slots now. Each later slot becomes
                # writable only when the caller has finished its old projection.
                tokens = (b"\x00", b"\x01")
                p.stdin.write(b"".join(tokens[:slots]))
                for i, start in enumerate(range(0, count, batch)):
                    token = tokens[i % slots]
                    if p.stdout.read(1) != token:
                        raise RuntimeError(
                            "Jones worker stopped before finishing a batch. Rebuild po_jones."
                        )
                    v = out[i % slots, : min(count - start, batch)]
                    if not np.isfinite(v).all():
                        raise ValueError("Non-finite PO amplitudes")
                    yield start, v
                    if start + batch * slots < count:
                        p.stdin.write(token)
                if p.wait():
                    raise RuntimeError(f"Jones worker failed ({p.returncode})")
        finally:
            os.close(fd)

    return produce()


def mapped_fields(
    ka,
    depth,
    inc,
    grid,
    wavelength,
    batch,
    *,
    index=1.3116,
    aspect=DEFAULT_ASPECT,
    shape=DEFAULT_SHAPE,
    diffraction="surface",
    pair_order=None,
    split_pair=False,
):
    if len(inc) * len(grid) < MIN_MAPPED_PAIRS or batch == 1:
        return None
    return _mapped(_command(ka, depth, index, wavelength, 0, aspect, shape, diffraction, pair_order, split_pair), inc, grid, batch)


def sample(
    ka,
    depth,
    inc,
    grid,
    index=1.3116,
    wavelength=0.532,
    *,
    beam_importance=0.0,
    aspect=DEFAULT_ASPECT,
    shape=DEFAULT_SHAPE,
    diffraction="surface",
    pair_order=None,
    split_pair=False,
):
    """Constant (n,6) grid or individual (ninc,n,6) grids. All angles in radians."""
    cmd = _command(ka, depth, index, wavelength, beam_importance, aspect, shape, diffraction, pair_order, split_pair)
    grid = np.ascontiguousarray(grid, dtype=np.float64)
    if (
        grid.ndim not in (2, 3)
        or grid.shape[-1] != 6
        or not grid.shape[-2]
        or (grid.ndim == 3 and grid.shape[0] != len(inc))
    ):
        raise ValueError("Detector grid must have six direction and polarization components")
    if grid.ndim == 2 and len(inc) * len(grid) >= MIN_MAPPED_PAIRS:
        stream = _mapped(cmd, inc, grid, len(inc))
        if stream is not None:
            [(_, amplitudes)] = stream
            return amplitudes
    payload = bytearray()
    for i, (theta, phi) in enumerate(inc):
        g = grid[i] if grid.ndim == 3 else (grid if not i else grid[:0])
        payload.extend(np.array([theta, phi, len(g)], dtype=np.float64).tobytes())
        if len(g):
            payload.extend(memoryview(g).cast("B"))
    shared = grid.ndim == 2 and 1 < len(inc) <= 4096 and len(inc) * len(grid) <= MAX_JONES_PAIRS
    env = dict(os.environ, PO_CPU_INPUTS=str(len(inc) if shared else 1))
    size = 64 * len(inc) * grid.shape[-2]
    # Large Jones batches would otherwise traverse a pipe and be joined into
    # a second Python bytes object. A memfd lives in memory and closes with
    # the last array view. Keep the portable pipe for small requests.
    fd = None
    if size >= 1 << 20 and hasattr(os, "memfd_create"):
        try:
            fd = os.memfd_create("po-jones")
        except OSError:
            pass
    try:
        p = subprocess.run(
            cmd,
            input=payload,
            stdout=subprocess.PIPE if fd is None else fd,
            stderr=subprocess.PIPE,
            check=False,
            env=env,
        )
        if p.returncode:
            raise RuntimeError((p.returncode, p.stderr.decode()[-1500:]))
        if (len(p.stdout) if fd is None else os.fstat(fd).st_size) != size:
            raise ValueError("unexpected Jones buffer length")
        buffer = p.stdout if fd is None else mmap.mmap(fd, size, access=mmap.ACCESS_READ)
    finally:
        if fd is not None:
            os.close(fd)
    a = np.frombuffer(buffer, dtype=np.complex128).reshape(len(inc), grid.shape[-2], 2, 2)
    if not np.isfinite(a).all():
        raise ValueError("Non-finite PO amplitudes")
    return a


def lab_grid(beta, gamma, t, p):
    """Reproduce the fixed-orientation MBS detector axes including the poles."""
    grid = detectors(np.pi - t, p)
    grid[t < 1e-12, 3:] = [0, 1, 0]
    grid[t > np.pi - 1e-12, 3:] = [0, -1, 0]
    c, s = np.cos(beta), np.sin(beta)
    a, b = np.cos(gamma), np.sin(gamma)
    R = np.array([[c * a, -c * b, s], [b, a, 0], [-s * a, s * b, c]])
    return (grid.reshape(-1, 3) @ R).reshape(-1, 6)
