"""Orthonormal short Fourier packets in incident degree at fixed (m, parity).

Alternate degrees belong to different polarizations. The two interleaved
sequences are transformed separately. Each q band is independently readable.
"""

import ctypes as ct
import hashlib
import json
import mmap
import os
import shutil
import tempfile
import weakref
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from functools import lru_cache
from threading import Lock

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


def _compress(raw, *, trim=True):
    lib = _codec()
    dest = np.empty(lib.ZSTD_compressBound(raw.nbytes), np.uint8)
    size = lib.ZSTD_compress(dest.ctypes.data, dest.nbytes, raw.ctypes.data, raw.nbytes, 1)
    if lib.ZSTD_isError(size):
        raise ValueError("packet compression failed")
    return dest[:size].copy() if trim else dest[:size]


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


def tile_ranges(tiles, chunk):
    """Contiguous whole (out m, in m) tiles, limited in complex coefficients."""
    i = 0
    while i < len(tiles):
        first = tiles[i].offset
        j = i + 1
        while j < len(tiles) and tiles[j].offset + tiles[j].n * tiles[j].k - first <= chunk:
            j += 1
        last = tiles[j - 1]
        yield i, j, first, last.offset + last.n * last.k
        i = j


class PacketLevels:
    """Preserve the exact int8 and int32 levels until their slab reaches CUDA.

    Split the escape stream at tile boundaries in a reader thread. That way
    the device never needs to synchronize to tell us how much to transfer.
    """

    def __init__(self, data, length, piece, step, chunk):
        a, b, tiles = piece
        size = 2 * (b - a)
        if not size <= length <= 5 * size or (length - size) % 4:
            raise ValueError("invalid packet size")
        raw = _decompress(data, length)
        codes, extra = raw[:size].view(np.int8), raw[size:].view("<i4")
        self.nbytes = length
        self.step = np.float32(step)
        self.slabs = []
        used = 0
        for i, j, first, end in tile_ranges(tiles, chunk):
            slab = codes[2 * (first - a) : 2 * (end - a)]
            stop = used + np.count_nonzero(slab == -128)
            self.slabs.append((i, j, slab, extra[used:stop]))
            used = stop
        if used != len(extra):
            raise ValueError("invalid overflow stream")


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

    # Keep one-pass scratch traffic out of the working set on large runs.
    flush_bytes = 2 << 30

    def __init__(self, count, *, scratch=None, reserve=0, prefix=0):
        self.split = count if scratch is None else prefix
        self.scratch_bytes = 2 * (count - self.split)
        self.pending_bytes = 0
        self.scratch_fd = None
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
                if self.scratch_bytes > self.flush_bytes and hasattr(os, "posix_fadvise"):
                    self.scratch_fd = os.dup(stream.fileno())
                    weakref.finalize(self, os.close, self.scratch_fd)
                    try:
                        self.tail._mmap.madvise(mmap.MADV_RANDOM)
                    except (AttributeError, OSError, ValueError):
                        pass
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
        if v.dtype != np.int8:
            mask = (v < -127) | (v > 127)
            if mask.any():
                values = v[mask].astype("<i4", copy=False)
                self.extra.setdefault(q, []).append((loc, values))
                self.nbytes += values.nbytes
                dst[mask] = -128
        if self.scratch_fd is not None and loc >= self.split:
            self.pending_bytes += dst.nbytes
            if self.pending_bytes >= self.flush_bytes:
                self.finish_batch()

    def finish_batch(self):
        if self.pending_bytes:
            # The mapping is shared. Flush dirty bytes before dropping the
            # PTEs and file cache. A later write may revisit the same page.
            self.tail.flush()
            self.release(0, self.scratch_bytes)
            self.pending_bytes = 0

    def release(self, start, end):
        if self.scratch_fd is None:
            return
        try:
            self.tail._mmap.madvise(mmap.MADV_DONTNEED, start, end - start)
            os.posix_fadvise(self.scratch_fd, start, end - start, os.POSIX_FADV_DONTNEED)
        except (AttributeError, OSError, ValueError):
            pass

    def pack(self, q, a, b):
        raw = self.region(a, b).reshape(-1).view(np.uint8)
        if q in self.extra:
            chunks = sorted(self.extra[q], key=lambda part: part[0])
            raw = np.concatenate([raw, *(v.view(np.uint8) for _, v in chunks)])
        # The writer consumes a bounded set of these buffers once. Keep
        # the view to avoid copying hundreds of MiB per compressed band.
        result = _compress(raw, trim=False), len(raw)
        if self.scratch_fd is not None and a >= self.split:
            # Adjacent bands may still be read by another thread.
            page = mmap.PAGESIZE
            start = (2 * (a - self.split) + page - 1) // page * page
            end = 2 * (b - self.split) // page * page
            if end > start:
                self.release(start, end)
        return result

    def pack_workers(self, pieces):
        """Bound live raw and compressed bands by half of available RAM."""
        if not pieces:
            return 1
        # A worker may hold a slice of the mapping, a contiguous copy with
        # the extra int32 levels and a Zstd buffer. Include one buffer for
        # the writer while the workers continue on subsequent bands.
        largest = max(
            2 * (b - a) + sum(v.nbytes for _, v in self.extra.get(q, ()))
            for q, (a, b, _) in enumerate(pieces)
        )
        if largest == 0:
            return 1
        bound = _codec().ZSTD_compressBound(largest)
        room = available_ram() // 2
        limit = (room - bound) // (2 * largest + bound) if room else 1
        return max(1, min(7, len(pieces), os.cpu_count() or 1, limit))


def write_sector(d, key, c, source, pieces, *, levels=False, workers=8, reserve=0):
    width, step = c["packet_width"], c["packet_step"]
    name = sector(key)
    if workers is None:
        workers = source.pack_workers(pieces) if isinstance(source, ByteSector) else 3
    if isinstance(source, ByteSector) and source.scratch_bytes:
        # Scatter is complete. From here on the temporary mapping is only
        # visited once, in increasing band order, by the compression workers.
        source.finish_batch()
        advise_scan(source.tail)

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
        # Keep a rolling window. A completed band can be written while
        # later bands are still being packed. Preserve byte order on disk.
        pending = deque(pool.submit(job, j) for j in range(min(workers, len(pieces))))
        for q in range(len(pieces)):
            result = pending.popleft().result()
            if q + workers < len(pieces):
                pending.append(pool.submit(job, q + workers))
            if result is None:
                meta.append(None)
                continue
            packed, n, checksum = result
            if reserve and shutil.disk_usage(d).free < reserve + len(packed):
                raise OSError("insufficient space for packet and reserve")
            meta.append([stream.tell(), len(packed), n, checksum])
            packed.tofile(stream)
            del packed, result
            if isinstance(source, ByteSector) and source.scratch_fd is not None:
                stream.flush()
                os.fdatasync(stream.fileno())
                advise_file(stream, meta[-1][0], meta[-1][1], os.POSIX_FADV_DONTNEED)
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


def verify_packets(stream, records, workers):
    """Read each packet back independently. One bounded read buffer per worker."""
    fd = stream.fileno()

    def check_packet(rec):
        pos, n, _, check = rec
        digest = hashlib.blake2b(digest_size=12)
        buf = memoryview(bytearray(min(n, 8 << 20)))
        while n:
            count = os.preadv(fd, [buf[:n]], pos)
            if not count:
                raise ValueError("short packet read")
            digest.update(buf[:count])
            pos += count
            n -= count
        if digest.hexdigest() != check:
            raise ValueError("packet checksum mismatch, retaining rings")
        if rec[1] >= 16 << 20 and hasattr(os, "POSIX_FADV_DONTNEED"):
            advise_file(stream, rec[0], rec[1], os.POSIX_FADV_DONTNEED)

    active = (r for r in records if r is not None)
    if workers == 1:
        for record in active:
            check_packet(record)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            # Await every result before retiring any ring files.
            for _ in pool.map(check_packet, active):
                pass


def verify_sector(d, key, c, pieces):
    """Verify all bytes and persist the renames before retiring the source."""
    # validate checks every offset and the total size before positional I/O.
    size = validate(d, key, c, pieces)
    name = sector(key)
    records = c["packet_sectors"][name]
    workers = min(6, len(records), os.cpu_count() or 1) if size >= 128 << 20 else 1
    with (d / (name + ".pkt")).open("rb") as stream:
        verify_packets(stream, records, workers)
        os.fsync(stream.fileno())
    with (d / "matrix.json").open("rb") as stream:
        os.fsync(stream.fileno())
    fd = os.open(d, os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)
    return size


def advise_scan(mapping):
    """Best-effort only. The kernel may ignore hints on some filesystems."""
    try:
        mapping._mmap.madvise(mmap.MADV_SEQUENTIAL)
    except (AttributeError, OSError, ValueError):
        pass


def available_ram():
    try:
        with open("/proc/meminfo") as info:
            for line in info:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError):
        pass
    return 0


def advise_file(stream, offset, length, advice):
    try:
        os.posix_fadvise(stream.fileno(), offset, length, advice)
    except (AttributeError, OSError):
        pass


class BandCache:
    """One immutable operator per average. Repeated sweeps defeat a normal LRU.

    Keep the first decoded bands that fit, then bypass the cache for the tail.
    No payload is admitted until it has passed the normal checksum and decode.
    """

    def __init__(self, budget_mib, total_bytes, *, level_chunk=None, window=False):
        self.window = window
        self.level_chunk = level_chunk
        available = available_ram()
        if budget_mib is not None and budget_mib < 0:
            raise ValueError("negative band cache budget")
        self.limit = min(4096 << 20, available // 8) if budget_mib is None else budget_mib << 20
        self.drop = bool(available and total_bytes > available // 2)
        self.lock = Lock()
        self.saved = {}
        self.used = self.hits = self.read_bytes = self.skipped_bytes = 0

    def stats(self):
        return dict(
            limit_bytes=self.limit,
            decoded_bytes=self.used,
            packet_levels=self.level_chunk is not None,
            hits=self.hits,
            packet_bytes_read=self.read_bytes,
            packet_bytes_avoided=self.skipped_bytes,
            release_consumed_pages=self.drop,
        )

    def reader(self, stack, d, files):
        streams = {}
        for key in files:
            f = stack.enter_context((d / (sector(key) + ".pkt")).open("rb", buffering=0))
            advise_file(f, 0, 0, os.POSIX_FADV_SEQUENTIAL)
            streams[key] = f

        def read(d, key, config, q, piece, *, restore):
            token = key, q, restore
            pos, size, _, _ = config["packet_sectors"][sector(key)][q]
            with self.lock:
                if token in self.saved:
                    self.hits += 1
                    self.skipped_bytes += size
                    return self.saved[token]
            f = streams[key]
            x = read_band(
                d, key, config, q, piece, restore=restore, stream=f, level_chunk=self.level_chunk
            )
            with self.lock:
                self.read_bytes += size
                if self.used + x.nbytes <= self.limit:
                    self.used += x.nbytes
                    self.saved[token] = x
            if self.drop:
                # Only this job's completed byte range. No system-wide cache flush.
                advise_file(f, pos, size, os.POSIX_FADV_DONTNEED)
            return x

        return read


def read_band(d, key, c, q, piece, *, restore=True, stream=None, level_chunk=None):
    name = sector(key)
    a, b, tiles = piece
    pos, n, raw, check = c["packet_sectors"][name][q]
    if stream is None:
        data = np.fromfile(d / (name + ".pkt"), np.uint8, count=n, offset=pos)
    else:
        # Different prefetch workers may share the same file descriptor.
        data = np.empty(n, np.uint8)
        offset = 0
        while offset < n:
            size = os.preadv(stream.fileno(), [data[offset:]], pos + offset)
            if not size:
                raise ValueError("short packet read")
            offset += size
    if len(data) != n or hashlib.blake2b(data, digest_size=12).hexdigest() != check:
        raise ValueError("packet checksum mismatch")
    if level_chunk and not restore:
        return PacketLevels(data, raw, piece, c["packet_step"], level_chunk)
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


def prefetch(d, config, files, qmax, *, restore=True, bounded=False, cache=None, first=0):
    """Overlap decoding of the next band with GPU rotations of the current band."""
    if config["format"] != FORMAT:
        for q in range(first, qmax + 1):
            yield q, None
        return
    if bounded:
        # Process pieces in file order, with a bounded lookahead across
        # band boundaries. Do not retain a whole decoded complex band.
        tasks = iter(
            (q, key, pieces[q])
            for q in range(first, qmax + 1)
            for key, (_, pieces) in files.items()
            if pieces[q][2]
        )
        pending = deque()
        depth = 2
        if cache is not None and cache.level_chunk and not restore:
            # At most a third of currently available host memory after
            # reserving the cache. Include both compressed and raw bytes.
            # A complete window already budgets the raw bytes of each band.
            largest = max(
                (
                    r[1] + (0 if cache.window else r[2])
                    for key in files
                    for r in config["packet_sectors"][sector(key)][first : qmax + 1]
                    if r
                ),
                default=0,
            )
            if largest:
                room = max(0, available_ram() - (cache.limit - cache.used)) // 3
                depth = max(1, min(8, room // largest)) if room else 1
        with ExitStack() as stack, ThreadPoolExecutor(max_workers=depth) as pool:
            reader = read_band if cache is None else cache.reader(stack, d, files)

            def take(key):
                while len(pending) < depth:
                    task = next(tasks, None)
                    if task is None:
                        break
                    band, k, piece = task
                    future = pool.submit(reader, d, k, config, band, piece, restore=restore)
                    pending.append((band, k, future))
                band, k, future = pending.popleft()
                if (band, k) != (q, key):
                    raise ValueError("sector read out of order")
                return future.result()

            for q in range(first, qmax + 1):
                yield q, take
        return
    with ThreadPoolExecutor(max_workers=8) as pool:

        def issue(q):
            return {
                key: pool.submit(read_band, d, key, config, q, pieces[q], restore=restore)
                for key, (_, pieces) in files.items()
                if pieces[q][2]
            }

        pending = issue(first)
        for q in range(first, qmax + 1):
            current = pending
            if q < qmax:
                pending = issue(q + 1)
            yield q, lambda key, current=current: current.pop(key).result()
