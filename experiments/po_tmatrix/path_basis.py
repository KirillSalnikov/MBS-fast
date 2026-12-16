"""Incident modes of the coherent beam response, one symmetry sector at a time.

The optical phase is already included by HandlerPO and the Jones worker.
The Gram is formed after summing beams, preserving their interference.
"""

import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.linalg import eigh

FORMAT = "po-path-v1"
BLOCK = 16


def sector_name(key):
    return f"s{key[0]}p{key[1]}"


def check_options(tol, bits):
    if not 0 <= tol < 1 or bits not in (8, 16, 32):
        raise ValueError("use 0 <= path tolerance < 1 and 8, 16 or 32 bits")


def offsets(n, bits):
    if bits == 8:
        if n % BLOCK:
            raise ValueError("invalid quantization offset")
        return (n // BLOCK) * (2 * BLOCK + 4)
    return n * (bits // 4)


def encode(x, bits):
    f = np.ascontiguousarray(x, dtype=np.complex64).reshape(-1).view(np.float32)
    if not np.isfinite(f).all():
        raise FloatingPointError("invalid optical response")
    if bits == 32:
        return f.view(np.uint8)
    if bits == 16:
        h = f.astype(np.float16)
        if not np.isfinite(h).all():
            raise FloatingPointError("overflow in FP16 basis or response")
        return h.view(np.uint8)
    # One shared FP32 scale for 16 complex numbers. Never truncate the last group.
    width = 2 * BLOCK
    if len(f) % width:
        f = np.pad(f, (0, -len(f) % width))
    f = f.reshape(-1, width)
    raw = np.empty((len(f), width + 4), np.uint8)
    scale = np.max(np.abs(f), axis=1, keepdims=True) / 127
    scale[scale == 0] = 1
    raw[:, :4].view(np.float32)[:] = scale
    raw[:, 4:].view(np.int8)[:] = np.rint(f / scale).clip(-127, 127).astype(np.int8)
    return raw.ravel()


def decode(raw, bits):
    if bits == 32:
        return raw.view(np.complex64)
    if bits == 16:
        return raw.view(np.float16).astype(np.float32).view(np.complex64)
    rows = raw.reshape(-1, 2 * BLOCK + 4)
    f = rows[:, 4:].view(np.int8) * rows[:, :4].view(np.float32)
    return f.reshape(-1).view(np.complex64)


def layout_for(pieces, ranks, bits):
    """Offsets count decoded complex numbers, including end-of-tile padding."""
    pos = 0
    packed = []
    for _, _, tiles in pieces:
        start = pos
        small = []
        for t in tiles:
            k = ranks[abs(t.source)]
            if not 0 <= k <= t.k:
                raise ValueError("path rank out of range")
            if k:
                small.append(replace(t, k=k, offset=pos))
                pos += t.n * k
                if bits == 8:
                    pos += (-pos) % BLOCK
        packed.append((start, pos, small))
    return pos, packed


def right_modes(mat, m):
    """Split m=0 into reflection eigenspaces, even in a degenerate spectrum."""
    n = mat.shape[1]
    if not m:
        U = np.zeros((n, n), np.complex64)
        w = np.empty(n)
        for i in [0, 1]:
            if i >= n:
                continue
            w[i::2], U[i::2, i::2] = right_modes(mat[:, i::2], 1)
        order = np.argsort(w)[::-1]
        return w[order], U[:, order]
    gram = mat.conj().T @ mat
    w, u = eigh(gram.astype(np.complex128), driver="evd", check_finite=False)
    return np.maximum(w[::-1], 0), u[:, ::-1].astype(np.complex64)


def select_ranks(eig, tol):
    # The +/-m multiplicities are already included in the weighted tall matrix.
    if not tol:
        return {m: len(w) for m, (w, _) in eig.items()}
    w = np.sort(np.concatenate([w for w, _ in eig.values()]))
    if not w.size or not w[-1]:
        return {m: 0 for m in eig}
    acc = np.cumsum(w)
    threshold = w[np.searchsorted(acc, tol * acc[-1], side="right")]
    return {m: int(np.count_nonzero(v >= threshold)) for m, (v, _) in eig.items()}


def column_sign(im, ic, m, h):
    return (1 - 2 * im[2, ic[m, h]]).astype(np.float32)


def write_sector(d, key, source, pieces, im, ic, tol, bits):
    """Project a sector in memory. The file contains the core then the incident modes."""
    h = key[1]
    grouped = {}
    for q, (_, _, tiles) in enumerate(pieces):
        for t in tiles:
            grouped.setdefault(abs(t.source), []).append((q, t))

    def tile(t):
        return source[t.offset : t.offset + t.k * t.n].reshape(t.n, t.k)

    def spectrum(m):
        tiles = grouped[m]
        k = tiles[0][1].k
        mat = np.empty((sum(t.n for _, t in tiles), k), np.complex64)
        sign = column_sign(im, ic, m, h)
        a = 0
        for q, t in tiles:
            view = mat[a : a + t.n]
            view[:] = tile(t)
            if t.source < 0:
                view *= sign
            if q:
                view *= np.float32(np.sqrt(2))
            a += t.n
        return m, right_modes(mat, m)

    with ThreadPoolExecutor(max_workers=8) as pool:
        eig = dict(pool.map(spectrum, grouped))
        ranks = select_ranks(eig, tol)
        size, new = layout_for(pieces, ranks, bits)
        by_pair = {(t.m, t.source): t for _, _, tiles in new for t in tiles}
        data = np.empty(offsets(size, bits), np.uint8)

        def project(m):
            if not ranks[m]:
                return
            v = eig[m][1][:, : ranks[m]]
            neg = v * column_sign(im, ic, m, h)[:, None]
            for _, t in grouped[m]:
                dst = by_pair[t.m, t.source]
                raw = encode(tile(t) @ (neg if t.source < 0 else v), bits)
                a = offsets(dst.offset, bits)
                data[a : a + len(raw)] = raw

        list(pool.map(project, grouped))
    f = d / (sector_name(key) + ".path")
    tmp = f.with_suffix(".part")
    with tmp.open("wb") as stream:
        data.tofile(stream)
        for m, r in sorted(ranks.items()):
            if r:
                encode(eig[m][1][:, :r], max(16, bits)).tofile(stream)
    tmp.replace(f)
    power = sum(float(w.sum()) for w, _ in eig.values())
    tail = sum(float(w[ranks[m] :].sum()) for m, (w, _) in eig.items())
    return {
        "ranks": {str(m): r for m, r in ranks.items()},
        "bytes": f.stat().st_size,
        "core_bytes": len(data),
        "power": power,
        "discarded": tail,
    }


def packed_info(d, key, config, pieces):
    name = sector_name(key)
    if name not in config["path_sectors"]:
        raise ValueError(f"unfinished path sector {name}")
    info = config["path_sectors"][name]
    bits = config["path_bits"]
    ranks = {int(m): v for m, v in info["ranks"].items()}
    dims = {abs(t.source): t.k for _, _, tiles in pieces for t in tiles}
    if set(ranks) != set(dims):
        raise ValueError("inconsistent path frequencies")
    n, result = layout_for(pieces, ranks, bits)
    size = offsets(n, bits)
    side = offsets(sum(dims[m] * r for m, r in ranks.items()), max(bits, 16))
    path = d / (name + ".path")
    if (
        size != info["core_bytes"]
        or size + side != info["bytes"]
        or not path.is_file()
        or path.stat().st_size != size + side
    ):
        raise ValueError(f"invalid or truncated sector {name}")
    return n, result


def read_modes(d, key, config, im, ic):
    name = sector_name(key)
    info = config["path_sectors"][name]
    bits = max(16, config["path_bits"])
    h = key[1]
    raw = np.fromfile(d / (name + ".path"), np.uint8, offset=info["core_bytes"])
    values = decode(raw, bits)
    p = 0
    for m, r in sorted((int(m), r) for m, r in info["ranks"].items()):
        if not r:
            continue
        n = len(ic[m, h])
        v = values[p : p + n * r].reshape(n, r)
        p += n * r
        yield m, v
        if m:
            yield -m, v * column_sign(im, ic, m, h)[:, None]


def read_band(d, key, config, begin, end):
    bits = config["path_bits"]
    a, b = offsets(begin, bits), offsets(end, bits)
    raw = np.fromfile(d / (sector_name(key) + ".path"), np.uint8, count=b - a, offset=a)
    return decode(raw, bits)


def initialize(d, original, tol, bits):
    check_options(tol, bits)
    header = d / "matrix.json"
    cfg = dict(original, format=FORMAT, path_tol=tol, path_bits=bits, T_bytes=0, path_sectors={})
    if header.exists():
        saved = json.loads(header.read_text())
        if dict(saved, path_sectors={}, T_bytes=0) != cfg:
            raise ValueError("different path settings or incompatible output folder")
        return saved
    # Reserve the folder even if interrupted before the first sector.
    header.write_text(json.dumps(cfg, indent=2) + "\n")
    return cfg


def checkpoint(d, c, key, info):
    c["path_sectors"][sector_name(key)] = info
    c["T_bytes"] = sum(s["bytes"] for s in c["path_sectors"].values())
    tmp = d / "matrix.json.part"
    tmp.write_text(json.dumps(c, indent=2) + "\n")
    tmp.replace(d / "matrix.json")
