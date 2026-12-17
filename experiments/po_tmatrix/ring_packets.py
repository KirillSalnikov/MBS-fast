"""Random-access cosine packets for temporary PO quadrature rings.

DCT-II is real and orthonormal. Apply it to both the field and the
azimuthal projection weights. Reflection then commutes with the transform.
One atomic file per ring and output sector, with independently readable
row chunks and a checksum for each compressed stream.
"""

import hashlib
import json
import mmap
import os
import shutil
import struct
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np
from optics import stream_symmetry
from packet_basis import advise_scan, decode, encode, sector
from scipy.fft import dct

STORAGE = "dct-zstd-v1"
FOOTER = struct.Struct("<Q16s")


def path(cache, ring, key):
    return cache / f"ring-{ring:04d}-{sector(key)}.dct"


def digest(data):
    return hashlib.blake2b(data, digest_size=16).digest()


def project(v):
    return dct(v, type=2, axis=0, norm="ortho")


def write(cache, ring, key, z, c, *, workers=None):
    width, step, chunk = c["nphi"] // stream_symmetry(c).azimuths, c["ring_step"], c["ring_chunk"]
    if z.shape[1] != width * 2:
        raise ValueError("invalid ring shape")
    dest = path(cache, ring, key)
    tmp = dest.with_suffix(".part")
    if shutil.disk_usage(cache).free < c["reserve_bytes"] + 10 * z.size:
        raise OSError("reserve reached, finished ring sectors are reusable")

    def pack(a):
        y = dct(z[a : a + chunk].reshape(-1, width, 2), type=2, axis=1, norm="ortho")
        packed, raw = encode(y.ravel(), step)
        return packed, raw, digest(packed).hex()

    records = []
    reuse = nullcontext(workers) if workers is not None else ThreadPoolExecutor(max_workers=6)
    with tmp.open("wb") as stream, reuse as pool:
        for packed, raw, check in pool.map(pack, range(0, len(z), chunk)):
            records.append([stream.tell(), len(packed), raw, check])
            stream.write(packed)
        data = json.dumps([len(z), width, chunk, step, records], separators=(",", ":")).encode()
        stream.write(data)
        stream.write(FOOTER.pack(len(data), digest(data)))
    tmp.replace(dest)
    return dest.stat().st_size


class Reader:
    def __init__(self, cache, ring, key, rows, c):
        f = path(cache, ring, key)
        self.chunk = c["ring_chunk"]
        self.width = c["nphi"] // stream_symmetry(c).azimuths
        self.step = c["ring_step"]
        self.rows = rows
        size = f.stat().st_size
        with f.open("rb") as stream:
            stream.seek(-FOOTER.size, 2)
            n, check = FOOTER.unpack(stream.read(FOOTER.size))
            if not 0 < n <= size - FOOTER.size:
                raise ValueError("invalid ring directory")
            stream.seek(-FOOTER.size - n, 2)
            index = stream.read(n)
        if digest(index) != check:
            raise ValueError("ring directory checksum mismatch")
        nr, w, ch, step, self.records = json.loads(index)
        if (nr, w, ch, step) != (rows, self.width, self.chunk, self.step):
            raise ValueError("different ring metadata")
        stop = 0
        for off, stored, raw, _ in self.records:
            if off != stop or min(stored, raw) <= 0:
                raise ValueError("invalid ring index")
            stop += stored
        if (
            stop + n + FOOTER.size != size
            or len(self.records) != (rows + self.chunk - 1) // self.chunk
        ):
            raise ValueError("truncated ring")
        self.raw = np.memmap(f, mode="r", dtype=np.uint8, shape=(stop,))
        self.forward = c.get("paired_rows", False)
        self.released = 0
        if self.forward:
            advise_scan(self.raw)

    def read(self, a, b, out):
        if not 0 <= a < b <= self.rows:
            raise ValueError("bad panel")
        for i in range(a // self.chunk, (b - 1) // self.chunk + 1):
            pos, n, raw, check = self.records[i]
            p = self.raw[pos : pos + n]
            if digest(p).hex() != check:
                raise ValueError("ring payload checksum mismatch")
            start = i * self.chunk
            end = min(start + self.chunk, self.rows)
            lo, hi = max(a, start), min(b, end)
            dst = out[lo - a : hi - a]
            if (lo, hi) == (start, end) and dst.flags.c_contiguous and dst.dtype == np.complex64:
                decode(p, raw, dst.size, self.step, out=dst)
            else:
                count = (end - start) * self.width * 2
                z = decode(p, raw, count, self.step).reshape(-1, self.width, 2)
                dst[:] = z[lo - start : hi - start]
        # A panel can straddle the last DCT chunk. Only discard full pages
        # that will never be read again during this paired projection.
        if self.forward:
            end = (pos + n if b == end else pos) // mmap.PAGESIZE * mmap.PAGESIZE
            if end - self.released >= 4 << 20:
                try:
                    self.raw._mmap.madvise(mmap.MADV_DONTNEED, self.released, end - self.released)
                    # Dropping mappings alone still charges the ring file
                    # cache to the process group. These pages are consumed.
                    if hasattr(os, "posix_fadvise"):
                        with open(self.raw.filename, "rb") as stream:
                            os.posix_fadvise(
                                stream.fileno(), self.released, end - self.released,
                                os.POSIX_FADV_DONTNEED,
                            )
                except (AttributeError, OSError, ValueError):
                    self.forward = False
                self.released = end


class PanelReader:
    def __init__(self, cache, key, rows, c):
        sym = stream_symmetry(c)
        self.items = [Reader(cache, j, key, rows, c) for j in range(sym.rings(c["nt"]))]
        self.width = c["nphi"] // sym.azimuths

    def load(self, a, b, *, workers=None, out=None):
        shape = (len(self.items), b - a, self.width, 2)
        if out is None:
            out = np.empty(shape, np.complex64)
        elif out.shape != shape or out.dtype != np.complex64 or not out.flags.c_contiguous:
            raise ValueError("invalid ring panel destination")
        # A future per ring would submit over a million tasks per large
        # sector. Keep enough groups for load balancing across inclinations.
        group = 8 if len(self.items) >= 128 else 1

        def fill(first):
            for i in range(first, min(first + group, len(self.items))):
                self.items[i].read(a, b, out[i])

        reuse = nullcontext(workers) if workers is not None else ThreadPoolExecutor(max_workers=8)
        with reuse as pool:
            list(pool.map(fill, range(0, len(self.items), group)))
        return out
