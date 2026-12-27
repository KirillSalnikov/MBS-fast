"""Lossless vertical mirror storage for the dense D6h and C6v PO matrices.

The sign of a reflected entry is (-1)**(p_out + p_in).  Matrix projection
does not always reproduce this identity bit for bit.  Keep the XOR against
that prediction, including the sign of either zero.  No reciprocity or
lossless-material assumption is needed.
"""

import zipfile
from collections.abc import Mapping

import numpy as np

from optics import C6V, D6H, layout

INDEX = "mirror_rows_v1"
PANEL_BYTES = 16 << 20


def _entry(archive, name, array, *, compress=False):
    key = zipfile.ZipInfo(name + ".npy")
    if compress:
        key.compress_type = zipfile.ZIP_DEFLATED
    with archive.open(key, "w", force_zip64=True) as entry:
        np.lib.format.write_array(entry, array, allow_pickle=False)


def _slices(ell, rows, width):
    """Keep entire degrees in each panel so that +/-m are always together."""
    start = 0
    while start < rows:
        stop = min(rows, start + width)
        if stop < rows:
            stop = int(np.searchsorted(ell, ell[stop - 1], side="right"))
        yield start, stop
        start = stop


def _plan(ms, ids, rows):
    m, pol = ms[1:, ids]
    rev = np.searchsorted(ids, ids - 4 * m)
    if np.any(rev >= len(ids)) or np.any(m[rev] != -m) or np.any(rev[:rows] >= rows):
        raise ValueError("unpaired mirror modes")
    return m, pol, rev


def _predict(slab, plan, start, stop):
    m, pol, rev = plan
    neg = np.flatnonzero(m[start:stop] < 0)
    # Construct the prediction with a sign-bit flip. Complex multiplication
    # could alter -0, NaN payloads, or subnormals.
    target = start + neg
    other = rev[target] - start
    if np.any(other < 0) or np.any(other >= len(slab)):
        raise ValueError("split mirror pair")
    predicted = np.ascontiguousarray(slab[np.ix_(other, rev)])
    raw = _words(predicted)
    sign = np.array(1 << (raw.dtype.itemsize * 8 - 1), dtype=raw.dtype)
    np.bitwise_xor(raw, sign, out=raw, where=(pol[target, None] != pol)[..., None])
    return neg, predicted


def _words(a):
    integer = np.uint32 if a.dtype.itemsize == 8 else np.uint64
    return a.view(integer).reshape(*a.shape, 2)


def write(archive, ms, blocks, *, host=np.ascontiguousarray, panel_bytes=PANEL_BYTES):
    """Write from CPU arrays or a CUDA worker's bounded host-copy callback."""
    from project import groups

    sym = layout(blocks)
    if not sym.vertical:
        raise ValueError("compact mirror storage requires D6h or C6v")
    _entry(archive, "modes", ms)
    index = []
    for s, h, ids in groups(ms, sym):
        if s >= 4:
            continue
        block = blocks[s, h]
        rows, cols = block.shape
        ell = ms[0, ids]
        if not (0 < rows <= len(ids) == cols) or (
            rows < cols and ell[rows - 1] == ell[rows]
        ):
            raise ValueError("expected a complete output degree and all input modes")
        plan = _plan(ms, ids, rows) if s in (0, 3) else None
        width = max(1, panel_bytes // (cols * 16))
        for start, stop in _slices(ell, rows, width):
            slab = host(block[start:stop])
            if slab.dtype not in (np.complex64, np.complex128):
                raise ValueError("expected native complex64 or complex128")
            name = f"s{s}p{h}_{start}"
            delta = False
            if plan is not None:
                keep = plan[0][start:stop] >= 0
                _entry(archive, name, slab[keep])
                neg, predicted = _predict(slab, plan, start, stop)
                residual = _words(predicted)
                residual ^= _words(slab[neg])
                delta = bool(residual.any())
                if delta:
                    _entry(archive, name + "_xor", residual, compress=True)
                del residual, predicted
            else:
                _entry(archive, name, slab)
            index.append((s, h, start, stop, int(delta)))
    _entry(archive, INDEX, np.asarray(index, dtype=np.int64))


class MirrorArchive(Mapping):
    """Expose the legacy keys lazily, restoring at most one requested sector."""

    def __init__(self, source):
        from project import groups, modes

        self.source = source
        ms = self.ms = source["modes"]
        if (
            ms.ndim != 2
            or ms.shape[0] != 3
            or not ms.shape[1]
            or ms.dtype.kind != "i"
            or int(ms[0, -1]) < 3
            or 2 * int(ms[0, -1]) * (int(ms[0, -1]) + 2) != ms.shape[1]
            or not np.array_equal(ms, modes(int(ms[0, -1])))
        ):
            raise ValueError("invalid mode order for mirror archive")
        table = source[INDEX]
        if table.ndim != 2 or table.shape[1] != 5 or table.dtype.kind != "i":
            raise ValueError("invalid mirror panel index")
        sym = D6H if np.any(table[:, 1] == 1) else C6V
        self.ids = {f"s{s}p{h}": i for s, h, i in groups(ms, sym) if s < 4}
        self.parts = {name: [] for name in self.ids}
        expected = {"modes", INDEX}
        for s, h, start, stop, delta in table.tolist():
            key = f"s{s}p{h}"
            if (
                key not in self.ids
                or delta not in (0, 1)
                or (delta and s not in (0, 3))
            ):
                raise ValueError("invalid mirror sector")
            pieces = self.parts[key]
            ids = self.ids[key]
            if (
                start != (pieces[-1][1] if pieces else 0)
                or not start < stop <= len(ids)
                or (stop < len(ids) and ms[0, ids[stop - 1]] == ms[0, ids[stop]])
            ):
                raise ValueError("inconsistent mirror panel boundaries")
            name = f"{key}_{start}"
            expected.add(name)
            if delta:
                expected.add(name + "_xor")
            pieces.append((start, stop, delta))
        if (
            not all(self.parts.values())
            or set(source) != expected
            or len(source) != len(expected)
        ):
            raise ValueError("incomplete mirror archive")
        # A single external truncation determines every sector's row count.
        lout = ms[0, self.ids["s0p0"][self.parts["s0p0"][-1][1] - 1]]
        self.lout = int(lout)
        if any(
            np.sum(ms[0, ids] <= lout) != self.parts[name][-1][1]
            for name, ids in self.ids.items()
        ):
            raise ValueError("inconsistent output orders")

    def __contains__(self, key):
        return key == "modes" or key in self.ids

    def __iter__(self):
        yield "modes"
        yield from self.ids

    def __len__(self):
        return 1 + len(self.ids)

    def __getitem__(self, key):
        if key == "modes":
            return self.ms
        block = None
        for start, slab in self.panels(key):
            if block is None:
                block = np.empty(
                    (self.parts[key][-1][1], slab.shape[1]), dtype=slab.dtype
                )
            block[start : start + len(slab)] = slab
        return block

    def panels(self, key):
        """Yield restored rows in native order with bounded temporary storage."""
        ids = self.ids[key]
        parts = self.parts[key]
        rows = parts[-1][1]
        plan = _plan(self.ms, ids, rows) if key[1] in "03" else None
        dtype = None
        for start, stop, delta in parts:
            name = f"{key}_{start}"
            values = self.source[name]
            if values.dtype not in (np.complex64, np.complex128):
                raise ValueError("unexpected mirror data type")
            if dtype is None:
                dtype = values.dtype
            if dtype != values.dtype:
                raise ValueError("inconsistent panel dtype")
            if plan is None:
                if values.shape != (stop - start, len(ids)):
                    raise ValueError("inconsistent panel dimensions")
                yield start, values
                continue
            keep = plan[0][start:stop] >= 0
            if values.shape != (np.count_nonzero(keep), len(ids)):
                raise ValueError("inconsistent mirror panel")
            slab = np.empty((stop - start, len(ids)), dtype=dtype)
            slab[keep] = values
            neg, predicted = _predict(slab, plan, start, stop)
            if delta:
                words = _words(predicted)
                mask = self.source[name + "_xor"]
                if mask.dtype != words.dtype or mask.shape != words.shape:
                    raise ValueError("inconsistent mirror residual")
                words ^= mask
            slab[neg] = predicted
            yield start, slab


def decoded(archive):
    return MirrorArchive(archive) if INDEX in archive else archive


def apply_matrix(path, coefficients):
    """Apply a compact T.npz in panels to one vector or several right-hand sides."""
    with np.load(path, allow_pickle=False) as source:
        if INDEX not in source:
            raise ValueError("apply_matrix requires a --compact-mirror archive")
        data = MirrorArchive(source)
        x = np.asarray(coefficients)
        if (
            x.ndim not in (1, 2)
            or x.shape[0] != data.ms.shape[1]
            or x.dtype.kind not in "biufc"
        ):
            raise ValueError(
                f"expected {data.ms.shape[1]} incoming coefficients per column"
            )
        nout = 2 * data.lout * (data.lout + 2)
        out = np.empty(
            (nout, *x.shape[1:]), dtype=np.result_type(np.complex128, x.dtype)
        )
        for key, ids in data.ids.items():
            direct = x[ids]
            paired = key[1] in "12"
            if paired:
                rev = ids - 4 * data.ms[1, ids]
                sign = 1 - 2 * data.ms[2, ids]
                if x.ndim == 2:
                    sign = sign[:, None]
                other = sign * x[rev]
            for start, slab in data.panels(key):
                sl = slice(start, start + len(slab))
                out[ids[sl]] = slab @ direct
                if paired:
                    out[rev[sl]] = sign[sl] * (slab @ other)
        return out
