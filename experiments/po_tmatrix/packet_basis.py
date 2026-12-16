"""Orthonormal short Fourier packets in incident degree at fixed (m, parity).

Alternate degrees belong to different polarizations. The two interleaved
sequences are transformed separately. Each q band is independently readable.
"""

import ctypes as ct
import hashlib
import json
import os
import shutil
import tempfile
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

import numpy as np
from scipy.fft import fft, ifft

FORMAT = "po-packets-v1"
WIDTHS = (1, 4, 8, 16, 32, 64)


@lru_cache(maxsize=1)
def _codec():
    lib = ct.CDLL("libzstd.so.1")
    pair = [ct.c_void_p, ct.c_size_t]
    for name, args in [
        ("ZSTD_compressBound", [ct.c_size_t]),
        ("ZSTD_compress", pair + pair + [ct.c_int]),
        ("ZSTD_decompress", pair + pair),
        ("ZSTD_isError", [ct.c_size_t]),
    ]:
        fn = getattr(lib, name)
        fn.argtypes = args
        fn.restype = ct.c_uint if name == "ZSTD_isError" else ct.c_size_t
    return lib


def _compress(raw):
    lib = _codec()
    dest = np.empty(lib.ZSTD_compressBound(raw.nbytes), np.uint8)
    size = lib.ZSTD_compress(dest.ctypes.data, dest.nbytes, raw.ctypes.data, raw.nbytes, 1)
    if lib.ZSTD_isError(size):
        raise ValueError("packet compression failed")
    return dest[:size].copy()


def _decompress(data, length):
    lib = _codec()
    raw = np.empty(length, np.uint8)
    size = lib.ZSTD_decompress(raw.ctypes.data, raw.nbytes, data.ctypes.data, data.nbytes)
    if lib.ZSTD_isError(size) or size != length:
        raise ValueError("bad packet length")
    return raw


def _axis(v, width, fun):
    if width == 1:
        return
    n = v.shape[1] // (2 * width)
    if n:
        part = v[:, : n * 2 * width].reshape(v.shape[0], n, width, 2)
        part[:] = fun(part, axis=2, norm="ortho")


def inverse_vectors(x, lookup, width):
    """Apply the inverse DFT to vectors grouped by (m, parity), including tails."""
    if width == 1:
        return
    for ids in lookup.values():
        v = x[ids].reshape(len(ids), -1)
        _axis(v.T, width, ifft)
        x[ids] = v.reshape((len(ids), *x.shape[1:]))


def project_rows(v, width):
    """Rows for a single m, ordered by l then polarization, without padding.

    In one horizontal parity sector l alternates polarization. Each step
    in the DFT skips two degrees, so the two polarizations commute with
    BOTH parity selection and the diagonal vertical reflection signs.
    """
    for pol in (0, 1):
        project_degrees(v[pol::2], width)


def project_degrees(v, width):
    """One polarization, both parities, including an untransformed tail."""
    _axis(v.T, width, fft)


def transform(x, tiles, start, width, inverse=False, output_width=1):
    """Use complete packets only. The tail stays in the original basis."""
    if width == output_width == 1:
        return
    for t in tiles:
        off = t.offset - start
        v = x[off : off + t.n * t.k].reshape(t.n, t.k)
        if inverse:
            _axis(v.T, output_width, ifft)
            _axis(v, width, ifft)
        else:
            _axis(v, width, fft)
            _axis(v.T, output_width, fft)


def encode(x, step):
    # A signed byte for common values, escape with a separate int32 stream.
    y = np.rint(x.view(np.float32) / np.float32(step))
    if not np.isfinite(y).all() or np.max(abs(y), initial=0) >= 2**31:
        raise ValueError("packet step out of range")
    return encode_levels(y)


def encode_levels(y):
    # A direct build already has integral levels. Avoid abs(INT_MIN).
    mask = (y > 127) | (y < -127)
    extra = y[mask].astype("<i4")
    y[mask] = -128
    raw = np.concatenate((y.astype(np.int8).view(np.uint8), extra.view(np.uint8)))
    return _compress(raw), len(raw)


def decode(data, length, count, step, *, out=None):
    if not 2 * count <= length <= 10 * count or (length - 2 * count) % 4:
        raise ValueError("invalid packet size")
    raw = _decompress(data, length)
    code = raw[: 2 * count].view(np.int8)
    if out is None:
        y = code.astype(np.float32)
    else:
        if out.size != count or out.dtype != np.complex64 or not out.flags.c_contiguous:
            raise ValueError("invalid packet destination")
        y = out.reshape(-1).view(np.float32)
        y[:] = code
    if length > 2 * count:
        extra = raw[2 * count :].view("<i4")
        mask = code == -128
        if np.count_nonzero(mask) != len(extra):
            raise ValueError("invalid overflow stream")
        y[mask] = extra
    y *= np.float32(step)
    return y.view(np.complex64)


def sector(key):
    return f"s{key[0]}p{key[1]}"


def initialize(d, original, width, step, output_width=1):
    if output_width not in WIDTHS or (output_width != 1 and "face_ranks" in original):
        raise ValueError("output packets require spherical rows and a valid packet width")
    if width not in WIDTHS or not np.isfinite(step) or not 0 < step < 1:
        raise ValueError("invalid packet width or quantization step")
    cfg = dict(
        original, format=FORMAT, packet_width=width, packet_step=step, T_bytes=0, packet_sectors={}
    )
    if output_width != 1:
        cfg["packet_output_width"] = output_width
    meta = d / "matrix.json"
    if meta.exists():
        saved = json.loads(meta.read_text())
        if dict(saved, packet_sectors={}, T_bytes=0) != cfg:
            raise ValueError("different packet settings or incompatible output folder")
        return saved
    meta.write_text(json.dumps(cfg, indent=2) + "\n")
    return cfg


def ram_prefix(count, pieces, budget_gib):
    """Split only between q bands. Every pack/scatter slice stays contiguous."""
    if budget_gib is None or 2 * count <= budget_gib * (1 << 30):
        return count
    limit = budget_gib * (1 << 29)
    return max((b for _, b, _ in pieces if b <= limit), default=0)


class ByteSector:
    """Assemble the existing packet byte stream without an INT16/32 sector.

    Panel slices arrive out of q order. Only the starting offset of each
    nonempty escape run is needed; the codes already encode its positions.
    """

    def __init__(self, count, *, scratch=None, reserve=0, prefix=0):
        self.split = count if scratch is None else prefix
        self.scratch_bytes = 2 * (count - self.split)
        if self.scratch_bytes:
            # Keep the mapping alive, but no named scratch file after an
            # interruption. Allocate first so ENOSPC cannot become SIGBUS.
            if shutil.disk_usage(scratch).free < reserve + self.scratch_bytes:
                raise OSError("insufficient space for sector scratch and reserve")
            with tempfile.TemporaryFile(dir=scratch) as stream:
                os.posix_fallocate(stream.fileno(), 0, self.scratch_bytes)
                self.tail = np.memmap(
                    stream, dtype=np.int8, mode="r+", shape=(count - self.split, 2)
                )
        self.codes = np.empty((self.split, 2), dtype=np.int8)
        self.extra = {}
        self.nbytes = self.codes.nbytes + self.scratch_bytes

    def region(self, a, b):
        if b <= self.split:
            return self.codes[a:b]
        if a < self.split:
            raise ValueError("sector scratch boundary splits a packet")
        return self.tail[a - self.split : b - self.split]

    def put(self, q, loc, v):
        dst = self.region(loc, loc + v.size // 2).reshape(v.shape)
        dst[:] = v
        if v.dtype == np.int8:
            return
        mask = (v < -127) | (v > 127)
        if mask.any():
            values = v[mask].astype("<i4", copy=False)
            self.extra.setdefault(q, []).append((loc, values))
            self.nbytes += values.nbytes
            dst[mask] = -128

    def pack(self, q, a, b):
        raw = self.region(a, b).reshape(-1).view(np.uint8)
        if q in self.extra:
            chunks = sorted(self.extra[q], key=lambda part: part[0])
            raw = np.concatenate([raw, *(v.view(np.uint8) for _, v in chunks)])
        return _compress(raw), len(raw)


def write_sector(d, key, c, source, pieces, *, levels=False, workers=8, reserve=0):
    width, step = c["packet_width"], c["packet_step"]
    name = sector(key)

    def job(q):
        a, b, tiles = pieces[q]
        if a == b:
            return None
        if isinstance(source, ByteSector):
            packed, n = source.pack(q, a, b)
        else:
            x = np.array(source[a:b], copy=True)
            if levels:
                packed, n = encode_levels(x.ravel())
            else:
                transform(x, tiles, a, width, output_width=c.get("packet_output_width", 1))
                packed, n = encode(x, step)
        return packed, n, hashlib.blake2b(packed, digest_size=12).hexdigest()

    tmp = d / (name + ".part")
    meta = []
    with tmp.open("wb") as stream, ThreadPoolExecutor(max_workers=workers) as pool:
        for i in range(0, len(pieces), workers):
            for result in pool.map(job, range(i, min(i + workers, len(pieces)))):
                if result is None:
                    meta.append(None)
                    continue
                packed, n, checksum = result
                if reserve and shutil.disk_usage(d).free < reserve + len(packed):
                    raise OSError("insufficient space for packet and reserve")
                meta.append([stream.tell(), len(packed), n, checksum])
                packed.tofile(stream)
        stream.flush()
        os.fsync(stream.fileno())
    tmp.replace(d / (name + ".pkt"))
    c["packet_sectors"][name] = meta
    c["T_bytes"] = sum(b[1] for lst in c["packet_sectors"].values() for b in lst if b)
    temp = d / "matrix.json.part"
    with temp.open("w") as stream:
        stream.write(json.dumps(c, indent=2) + "\n")
        stream.flush()
        os.fsync(stream.fileno())
    temp.replace(d / "matrix.json")


def validate(d, key, c, pieces):
    name = sector(key)
    records = c["packet_sectors"].get(name, [])
    if len(records) != len(pieces):
        raise ValueError("unfinished packet sector " + name)
    offset = 0
    for rec, (a, b, _) in zip(records, pieces):
        if a == b and rec is None:
            continue
        if (
            rec is None
            or rec[0] != offset
            or rec[1] <= 0
            or not 2 * (b - a) <= rec[2] <= 10 * (b - a)
        ):
            raise ValueError("bad packet index")
        offset += rec[1]
    file = d / (name + ".pkt")
    if not file.is_file() or file.stat().st_size != offset:
        raise ValueError("missing or truncated packet sector " + name)
    return offset


def verify_sector(d, key, c, pieces):
    """Verify all bytes and persist the renames before retiring the source."""
    size = validate(d, key, c, pieces)
    name = sector(key)
    with (d / (name + ".pkt")).open("rb") as stream:
        for rec in c["packet_sectors"][name]:
            if rec is None:
                continue
            pos, n, _, check = rec
            digest = hashlib.blake2b(digest_size=12)
            if stream.tell() != pos:
                raise ValueError("packet offset mismatch")
            while n:
                chunk = stream.read(min(n, 8 << 20))
                if not chunk:
                    raise ValueError("short packet read")
                digest.update(chunk)
                n -= len(chunk)
            if digest.hexdigest() != check:
                raise ValueError("packet checksum mismatch, retaining rings")
        os.fsync(stream.fileno())
    with (d / "matrix.json").open("rb") as stream:
        os.fsync(stream.fileno())
    fd = os.open(d, os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)
    return size


def read_band(d, key, c, q, piece, *, restore=True):
    name = sector(key)
    a, b, tiles = piece
    pos, n, raw, check = c["packet_sectors"][name][q]
    data = np.fromfile(d / (name + ".pkt"), np.uint8, count=n, offset=pos)
    if len(data) != n or hashlib.blake2b(data, digest_size=12).hexdigest() != check:
        raise ValueError("packet checksum mismatch")
    x = decode(data, raw, b - a, c["packet_step"])
    if restore:
        transform(
            x,
            tiles,
            a,
            c["packet_width"],
            inverse=True,
            output_width=c.get("packet_output_width", 1),
        )
    return x


def prefetch(d, config, files, qmax, *, restore=True, bounded=False):
    """Overlap decoding of the next band with GPU rotations of the current band."""
    if config["format"] != FORMAT:
        for q in range(qmax + 1):
            yield q, None
        return
    if bounded:
        # Submit the next sector only after the previous host buffer has
        # been consumed. The caller visits nonempty pieces in file order.
        tasks = iter(
            (q, key, pieces[q])
            for q in range(qmax + 1)
            for key, (_, pieces) in files.items()
            if pieces[q][2]
        )
        pending = deque()
        with ThreadPoolExecutor(max_workers=2) as pool:

            def take(key):
                while len(pending) < 2:
                    task = next(tasks, None)
                    if task is None:
                        break
                    band, k, piece = task
                    future = pool.submit(read_band, d, k, config, band, piece, restore=restore)
                    pending.append((band, k, future))
                band, k, future = pending.popleft()
                if (band, k) != (q, key):
                    raise ValueError("sector read out of order")
                return future.result()

            for q in range(qmax + 1):
                yield q, take
        return
    with ThreadPoolExecutor(max_workers=8) as pool:

        def issue(q):
            return {
                key: pool.submit(read_band, d, key, config, q, pieces[q], restore=restore)
                for key, (_, pieces) in files.items()
                if pieces[q][2]
            }

        pending = issue(0)
        for q in range(qmax + 1):
            current = pending
            if q < qmax:
                pending = issue(q + 1)
            yield q, lambda key, current=current: current.pop(key).result()
