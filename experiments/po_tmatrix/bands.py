"""Out-of-core PO matrix grouped by azimuth difference and outgoing parity."""

import argparse
import json
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import packet_basis as packets
import path_basis as paths
import ring_packets as compressed_rings
import torch
from face_basis import load_basis, matrices, mirror_signs
from gpu_project import gpu, idx, stamp
from optics import D6H, stream_symmetry
from polar import meridian, sector_meridian
from project import modes
from rings import ring_ranks, ringfile, sectors
from scipy.special import roots_legendre


def mode_ids(ms):
    """For a given (m, parity), rows have increasing l with exactly one polarization per l."""
    L = int(ms[0, -1])
    out = {}
    for m in range(-L, L + 1):
        l = np.arange(max(1, abs(m)), L + 1)
        for h in range(2):
            out[m, h] = 2 * (l * l - 1 + m + l) + ((h - l - m) % 2)
    return out


@dataclass(slots=True)
class Tile:
    m: int
    source: int
    flip: bool
    offset: int
    n: int
    k: int
    cross: bool = False  # input parity differs from output parity


def layout(om, im, ranks=None, sym=D6H):
    """Eight output partitions. Only D6h enforces matching input parity."""
    li, lo = int(im[0, -1]), int(om[0, -1])
    files = {}
    for s in range(4):
        for h in range(2):
            offset = 0
            pieces = []
            for shift in sym.bands(li + lo):
                begin = offset
                tiles = []
                for m in range(max(-lo, shift - li), min(lo, shift + li) + 1):
                    r = m % 6
                    if min(r, 6 - r) != s:
                        continue
                    source = m - shift
                    n = lo - max(1, abs(m)) + 1 if ranks is None else ranks[abs(m)]
                    if not n:
                        continue
                    k = li - max(1, abs(source)) + 1
                    flip = sym.vertical and r > 3
                    tiles.append(Tile(m, source, flip, offset, n, k))
                    offset += n * k
                    if not sym.horizontal:
                        tiles.append(Tile(m, source, flip, offset, n, k, True))
                        offset += n * k
                pieces.append((begin, offset, tiles))
            files[s, h] = (offset, pieces)
    return files


def filename(d, key):
    s, h = key
    return d / f"s{s}p{h}.c64"


def load_rings(d, c):
    dtype = np.float16 if c["storage"] == "fp16" else np.float32
    nt = c["nt"] // 2
    rings = []
    for i in range(nt):
        f = ringfile(d, i)
        if f.stat().st_size != c["ring_bytes"]:
            raise ValueError(f"Bad ring {f}")
        rings.append(np.memmap(f, mode="r", dtype=dtype).reshape(-1, c["nphi"] // 12, 2, 2))
    return rings


def read_panel(rings, offset, a, b, reverse):
    """Rows are contiguous in the ring cache. Read a small enclosing slice for the mirror."""
    lo, hi = int(reverse.min()), int(reverse.max()) + 1

    def read(i, j):
        if isinstance(rings, compressed_rings.PanelReader):
            return torch.as_tensor(rings.load(i, j), device="cuda")
        ar = np.stack([r[offset + i : offset + j] for r in rings])
        return torch.view_as_complex(torch.as_tensor(ar, device="cuda").float())

    x = read(a, b)
    if lo >= a and hi <= b:
        rev = x.index_select(1, idx(reverse - a))
    else:
        rev = read(lo, hi).index_select(1, idx(reverse - lo))
    return x, rev


def paired_panels(rings, n, pairs, panel):
    """Fetch the next pair of panels on CPU while the GPU projects this pair.

    Ranges in the final unpaired block are the self-mirrored m=0 modes.
    Only one contiguous transfer per panel; slicing the two views is free.
    """
    spans = [
        (a, min(a + panel, end))
        for start, end in ((0, pairs), (pairs, n))
        for a in range(start, end, panel)
    ]

    # Reuse one contiguous buffer. A blocking H2D copy finishes before the
    # next load is submitted. The GPU projects its own copy independently.
    def bounds(a, b):
        return (2 * a, 2 * b) if a < pairs else (a + pairs, b + pairs)

    height = max(hi - lo for lo, hi in (bounds(*span) for span in spans))
    size = len(rings.items) * height * rings.width * 2
    host = None
    if 1 << 20 <= size * 8 <= min(1 << 30, packets.available_ram() // 16):
        try:
            host = torch.empty(size, dtype=torch.complex64, pin_memory=True).numpy()
        except RuntimeError:
            # Page-locked memory can be unavailable even with enough RAM.
            pass
    if host is None:
        host = np.empty(size, np.complex64)

    def load(span):
        a, b = bounds(*span)
        shape = (len(rings.items), b - a, rings.width, 2)
        out = host[: len(rings.items) * (b - a) * rings.width * 2].reshape(shape)
        return rings.load(a, b, workers=workers, out=out)

    with ThreadPoolExecutor(max_workers=8) as workers, ThreadPoolExecutor(max_workers=1) as pool:
        pending = pool.submit(load, spans[0])
        for i, (a, b) in enumerate(spans):
            block = torch.as_tensor(pending.result(), device="cuda")
            pending = pool.submit(load, spans[i + 1]) if i + 1 < len(spans) else None
            if a < pairs:
                yield a, b, block[:, ::2], block[:, 1::2]
            else:
                yield a, b, block, block
            del block


def project_panel(x, rev, sign, az, theta, cols):
    # For -m the meridional functions acquire (-1)^m diag(-1,1) and the
    # polarization sign of the incident multipole. The latter cancels the
    # column sign in the mirror of T. All m in a given sector have equal parity.
    beta, n, p, _ = x.shape

    def fourier(v, ph):
        return v.permute(1, 0, 3, 2).reshape(n * beta * 2, p) @ ph

    f = fourier(x, az)
    if rev is not None:
        f.addcmul_(fourier(rev, az.conj()), sign.reshape(-1, 1))
    # Polar transform separately for each input m. Complexity scales with
    # the number of polar nodes rather than all incident directions.
    fm = f.view(n, beta * 2, -1).permute(2, 0, 1).contiguous()
    del f
    if isinstance(cols[0], slice):
        # Write direct panels into their final column slices. No cat-sized copy.
        result = fm.new_empty((n, cols[-1].stop))
        for i, sl in enumerate(cols):
            torch.mm(fm[i], theta[:, sl], out=result[:, sl])
        return result
    return torch.cat([fm[i] @ theta[:, ids] for i, ids in enumerate(cols)], dim=1)


def input_packets(v, width):
    """Transform an incident (m, parity) block in place, before applying it to panels."""
    stop = v.shape[1] // (2 * width) * (2 * width)
    if stop and width > 1:
        part = v[:, :stop].view(len(v), -1, width, 2)
        part.copy_(torch.fft.fft(part, dim=2, norm="ortho"))
    return v


def panel_levels(v, step, target):
    """Never clip or overflow when a mirrored panel changes sign."""
    y = torch.view_as_real(v).div(step).round_()
    high = y.abs().amax().item()
    if not np.isfinite(high) or high >= 2**31:
        raise ValueError("nonfinite panel or packet step out of range")
    if isinstance(target, packets.ByteSector):
        dtype = torch.int8 if high < 128 else torch.int16 if high < 32768 else torch.int32
        return y.to(dtype=dtype).cpu().numpy(), target
    if high >= 32768 and target.dtype == np.int16:
        target = target.astype(np.int32)
    dtype = torch.int16 if target.dtype == np.int16 and high < 32768 else torch.int32
    return y.to(dtype=dtype).cpu().numpy(), target


@dataclass
class PanelScatter:
    """Map one ordered host panel to disjoint q bands, restoring mirrored signs."""

    row_m: np.ndarray
    ordinal: np.ndarray
    row_sign: np.ndarray
    maps: dict
    column_signs: dict

    def __call__(self, destination, vals, ordered):
        written = 0
        mz, startrow, nrows = np.unique(self.row_m[ordered], return_index=True, return_counts=True)
        for m, p, n in zip(mz, startrow, nrows):
            r = int(self.ordinal[ordered[p]])
            rows = vals[p : p + n]
            signs = self.row_sign[ordered[p : p + n]].astype(vals.real.dtype)
            for tile, sl, q, flip in self.maps[m]:
                v = rows[:, sl]
                if flip:
                    signcol = self.column_signs[-tile.source, tile.cross].astype(
                        vals.real.dtype, copy=False
                    )
                    factor = signs[:, None] * signcol
                    v = v * (factor[:, :, None] if vals.ndim == 3 else factor)
                loc = tile.offset + r * tile.k
                if isinstance(destination, packets.ByteSector):
                    destination.put(q, loc, v)
                else:
                    destination[loc : loc + n * tile.k].reshape(v.shape)[:] = v
                written += n * tile.k
        return written


def build(
    cache,
    d,
    lin,
    panel=1536,
    stop_after=None,
    path_tol=None,
    path_bits=8,
    packet_step=None,
    packet_width=16,
    packet_output_width=1,
    direct_packets=False,
    *,
    only_sectors=None,
    sector_ram_gib=None,
    reserve=0,
    sector_layout=None,
):
    if path_tol is not None and packet_step is not None:
        raise ValueError("choose a single input basis")
    compressed = path_tol is not None or packet_step is not None
    build_started = time.perf_counter()
    c = json.loads((cache / "rings.json").read_text())
    sym = stream_symmetry(c)
    nt, nphi, lo = c["nt"], c["nphi"], c["lout"]
    if not (lo <= lin < nt and nphi > 2 * lin and panel > 0):
        raise ValueError("Invalid input band or panel")
    d.mkdir(exist_ok=True, parents=True)
    im, om = modes(lin), modes(lo)
    ic = mode_ids(im)
    if direct_packets:
        if (
            packet_step is None
            or c.get("layout") != (2 if sym == D6H else 3)
            or packet_output_width != c.get("ring_packet_width")
            or "max_m" not in c
        ):
            raise ValueError(
                "direct packets need --packet-step and matching width on layout 2 rings"
            )
    elif c.get("layout") != 1:
        raise ValueError("packet ring cache requires --direct-packets")
    ranks = ring_ranks(c)
    face = load_basis(cache, c)
    row_sign = mirror_signs(om, face)
    files = sector_layout if sector_layout is not None else layout(om, im, ranks, sym)
    if only_sectors is not None or sector_ram_gib is not None:
        if not direct_packets or c["storage"] != compressed_rings.STORAGE:
            raise ValueError("sector streaming requires direct cosine packets")
        if sector_ram_gib is not None and not 0 <= sector_ram_gib < np.inf:
            raise ValueError("invalid sector RAM budget")
        if only_sectors is not None:
            only_sectors = set(only_sectors)
            if not only_sectors or not only_sectors.issubset(files):
                raise ValueError("unknown or empty sector selection")
    size = 8 * sum(count for count, _ in files.values())
    meta = dict(c, lin=lin, format="po-q-positive-v1", T_bytes=size)
    if face is not None:
        meta.update(format="po-face-v1", basis_bytes=(cache / "face.npz").stat().st_size)
    header = d / "matrix.json"
    if packet_step is not None:
        meta = packets.initialize(d, meta, packet_width, packet_step, packet_output_width)
        todo = []
        for key, (_, pieces) in files.items():
            if packets.sector(key) in meta["packet_sectors"]:
                packets.validate(d, key, meta, pieces)
            elif only_sectors is None or key in only_sectors:
                todo.append(key)
        print(f"Fourier packets, {len(todo)} sectors remaining", flush=True)
    elif path_tol is not None:
        meta = paths.initialize(d, meta, path_tol, path_bits)
        todo = []
        for key, (_, pieces) in files.items():
            if paths.sector_name(key) in meta["path_sectors"]:
                paths.packed_info(d, key, meta, pieces)
            else:
                todo.append(key)
        print(f"Path compression, {len(todo)} sectors remaining", flush=True)
    else:
        if header.exists() and json.loads(header.read_text()) != meta:
            raise ValueError("Matrix settings differ")
        header.write_text(json.dumps(meta, indent=2) + "\n")
        todo = [
            key
            for key, (n, _) in files.items()
            if not filename(d, key).is_file() or filename(d, key).stat().st_size != 8 * n
        ]
        print(f"Matrix {size / 2**30:.3f} GiB, {len(todo)} sectors remaining", flush=True)
        if shutil.disk_usage(d).free < sum(files[key][0] * 8 for key in todo):
            raise OSError("insufficient disk for T")
    if face is not None and (cache / "face.npz").resolve() != (d / "face.npz").resolve():
        shutil.copyfile(cache / "face.npz", d / "face.npz")
    if not todo:
        return
    cosine = c["storage"] == compressed_rings.STORAGE
    paired = c.get("paired_rows", False)
    if paired and not (direct_packets and cosine):
        raise ValueError("paired rows require direct cosine packets")
    if not cosine:
        rings = load_rings(cache, c)
    mu, w = roots_legendre(nt)
    beta = sym.rings(nt)
    copies = sym.rotations * (2 if sym.horizontal else 1)
    weight = gpu(w[:beta] * (2 * np.pi / nphi) * (copies * 1j / (2 * c["wavelength_um"])))[
        :, None, None
    ]
    if direct_packets:
        # meridian stores a contiguous (mode, polarization, beta) array.
        # Gather only active columns here, avoiding the full polar table on GPU.
        angles = np.arccos(mu[:beta])
        partial = (
            sym != D6H or only_sectors is not None or min(len(todo), stop_after or len(todo)) <= 2
        )
        if not partial:
            host = meridian(angles, lin).transpose(2, 1, 0)
    else:
        polar = gpu(meridian(np.arccos(mu[:beta]), lin))
        polar *= weight
        theta = polar.view(beta * 2, -1)
    phi = (np.arange(nphi // sym.azimuths) + 0.5) * (2 * np.pi / nphi)
    completed = 0
    for key, ids, both, mirror, offset in sectors(
        om, ranks, grouped=direct_packets, paired=paired, vertical=sym.vertical
    ):
        if key not in todo:
            continue
        s, h = key
        t0 = stamp()
        count, pieces = files[key]
        path = filename(d, key)
        temp = path.with_suffix(".part")
        scratch_bytes = 0
        if cosine:
            prefix = packets.ram_prefix(count, pieces, sector_ram_gib)
            target = packets.ByteSector(count, scratch=d, reserve=reserve, prefix=prefix)
            scratch_bytes = target.scratch_bytes
        elif direct_packets:
            target = np.empty((count, 2), dtype=np.int16)
        elif compressed:
            target = np.empty(count, dtype=np.complex64)
        else:
            target = np.memmap(temp, dtype=np.complex64, mode="w+", shape=(count,))
        ms = [m for m in range(-lin, lin + 1) if not sym.vertical or m % 6 == s]
        phases = np.exp(1j * phi[:, None] * ms)
        if cosine:
            rings = compressed_rings.PanelReader(cache, key, len(both), c)
            # D is real orthogonal, so (X D^T)(D A) = X A for both mirrors.
            phases = compressed_rings.project(phases)
        az = gpu(phases)
        pos = 0
        column = {}
        cols = []
        for m in ms:
            begin = pos
            for cross in range(1 if sym.horizontal else 2):
                k = len(ic[m, h ^ cross])
                column[m, cross] = slice(pos, pos + k)
                pos += k
            cols.append(slice(begin, pos))
        if direct_packets:
            if sym.horizontal:
                selected = (
                    sector_meridian(angles, lin, s, h)
                    if partial
                    else host[np.concatenate([ic[m, h] for m in ms])]
                )
                basis = gpu(selected).permute(2, 1, 0).contiguous()
                del selected
            else:
                # Generate one parity and residue at a time. Both parities
                # share the same azimuthal contraction, but separate FFTs.
                basis = weight.new_empty((beta, 2, pos))
                for r in [s] if sym.vertical else range(6):
                    for cross in (0, 1):
                        selected = gpu(sector_meridian(angles, lin, r, h ^ cross))
                        start = 0
                        for m in ms:
                            if m % 6 == r:
                                sl = column[m, cross]
                                end = start + sl.stop - sl.start
                                basis[:, :, sl].copy_(selected[start:end].permute(2, 1, 0))
                                start = end
                        del selected
            basis.mul_(weight)
            basis = basis.view(beta * 2, -1)
            for sl in column.values():
                input_packets(basis[:, sl], packet_width)
        else:
            cols = [idx(ic[m, h]) for m in ms]
            basis = theta
        maps = {}
        # Projection only computes classes 0..3. For classes 4,5 restore
        # both indices with m -> -m and the two polarization signs.
        for q, (_, _, tiles) in enumerate(pieces):
            for tile in tiles:
                flip = tile.flip or (paired and sym.vertical and s in (0, 3) and tile.m < 0)
                row = -tile.m if flip else tile.m
                col = -tile.source if flip else tile.source
                maps.setdefault(row, []).append((tile, column[col, tile.cross], q, flip))
        moved = computed = 0
        readtime = compute = write = 0.0
        row_m = om[1, ids]
        # Map global row to its ordinal inside the (m,h) tile.
        ordinal = om[0, ids] - np.maximum(1, abs(row_m))
        if paired:
            panels = paired_panels(rings, len(ids), len(both) - len(ids), panel)
        else:
            panels = (
                (a, b, *read_panel(rings, offset, a, b, mirror[a:b]))
                for a in range(0, len(ids), panel)
                for b in [min(a + panel, len(ids))]
            )
        column_signs = (
            {(m, cross): (1 - 2 * im[2, ic[m, h ^ cross]]).astype(np.int8) for m, cross in column}
            if sym.vertical
            else {}
        )

        scatter = PanelScatter(row_m, ordinal, row_sign[ids], maps, column_signs)
        pending = None
        with ThreadPoolExecutor(max_workers=1) as writer:
            t = stamp()
            for a, b, x, rev in panels:
                sign = gpu(
                    row_sign[ids[a:b], None, None]
                    * ((-1) ** s)
                    * np.array([-1.0, 1.0])[None, None, :]
                )
                sign = sign.expand(-1, beta, -1).contiguous()
                u = stamp()
                # Paired nonzero rows generate both signs. For m=0 and the legacy
                # self-conjugate sectors only columns with m_in <= m_out are needed.
                valid = len(ms)
                if (
                    sym.vertical
                    and direct_packets
                    and s in (0, 3)
                    and (not paired or row_m[a] == 0)
                ):
                    valid = int(np.searchsorted(ms, row_m[b - 1], side="right"))
                v = project_panel(
                    x, rev if sym.vertical else None, sign, az[:, :valid], basis, cols[:valid]
                )
                computed += v.numel()
                del x, rev
                if direct_packets:
                    ordered = np.arange(a, b)
                    vals, target = panel_levels(v, packet_step, target)
                else:
                    if not torch.isfinite(v).all().item():
                        raise FloatingPointError("Invalid matrix panel")
                    order = np.argsort(row_m[a:b], kind="stable")
                    vals = v.index_select(0, idx(order)).cpu().numpy()
                    ordered = order + a
                del v
                t1 = stamp()
                if paired:
                    if pending is not None:
                        moved += pending.result()
                    pending = writer.submit(scatter, target, vals, ordered)
                else:
                    moved += scatter(target, vals, ordered)
                del vals
                readtime += u - t
                compute += t1 - u
                t = stamp()
                write += t - t1
            if pending is not None:
                moved += pending.result()
                write += stamp() - t
        if moved != count:
            raise ValueError(f"wrong sector size {moved} vs {count}")
        if cosine:
            del rings
        buffer_bytes = target.nbytes
        del basis
        if packet_step is not None:
            packets.write_sector(
                d,
                key,
                meta,
                target,
                pieces,
                levels=direct_packets,
                workers=None if cosine else 8,
                reserve=reserve,
            )
            del target
        elif path_tol is None:
            target.flush()
            del target
            temp.replace(path)
        else:
            stored = paths.write_sector(d, key, target, pieces, im, ic, path_tol, path_bits)
            del target
            paths.checkpoint(d, meta, key, stored)
        completed += 1
        info = {
            "sector": key,
            "seconds": stamp() - t0,
            "read": readtime,
            "compute": compute,
            "write": write,
            "projected": computed,
            "stored": int(moved),
            "buffer_bytes": buffer_bytes,
            "scratch_bytes": scratch_bytes,
            "peak": torch.cuda.max_memory_allocated(),
        }
        print(json.dumps(info), flush=True)
        with (d / "projection.jsonl").open("a") as f:
            f.write(json.dumps(info) + "\n")
        if stop_after and completed >= stop_after:
            break
    print("Elapsed", stamp() - build_started, flush=True)


def matrix_info(d):
    c = json.loads((d / "matrix.json").read_text())
    if c["format"] not in (paths.FORMAT, packets.FORMAT) and c["format"] != (
        "po-face-v1" if "face_ranks" in c else "po-q-positive-v1"
    ):
        raise ValueError("unsupported matrix layout")
    im, om = modes(c["lin"]), modes(c["lout"])
    files = layout(om, im, ring_ranks(c), stream_symmetry(c))
    if c["format"] == packets.FORMAT:
        nbytes = sum(packets.validate(d, key, c, pieces) for key, (_, pieces) in files.items())
        if c["T_bytes"] != nbytes:
            raise ValueError("inconsistent packet byte count")
        return c, om, im, files
    if c["format"] == paths.FORMAT:
        paths.check_options(c["path_tol"], c["path_bits"])
        files = {key: paths.packed_info(d, key, c, pieces) for key, (_, pieces) in files.items()}
        if c["T_bytes"] != sum(s["bytes"] for s in c["path_sectors"].values()):
            raise ValueError("inconsistent path byte count")
        return c, om, im, files
    for key, (n, _) in files.items():
        p = filename(d, key)
        if not p.exists() or p.stat().st_size != 8 * n:
            raise ValueError(f"missing or truncated {p}")
    return c, om, im, files


def apply_matrix(d, coefficients, *, direct_packets=True):
    """Apply the saved matrix to one or more columns of incoming multipoles on CPU."""
    conf, om, im, files = matrix_info(d)
    sym = stream_symmetry(conf)
    face = load_basis(d, conf)
    U = matrices(om, face) if face is not None else None
    x = np.asarray(coefficients)
    if x.ndim not in (1, 2) or x.shape[0] != im.shape[1]:
        raise ValueError(f"expected {im.shape[1]} incoming coefficients per column")
    out = mode_ids(om)
    src = mode_ids(im)
    ans = np.zeros((om.shape[1], *x.shape[1:]), dtype=np.result_type(np.complex64, x.dtype))
    packed = conf["format"] == paths.FORMAT
    fourier = conf["format"] == packets.FORMAT
    direct = fourier and direct_packets
    if direct:
        # A = F_out^H C F_in^*. Reflection signs commute with the packets.
        # Transform the incident and scattered vectors, never the dense blocks.
        x = np.array(x, dtype=ans.dtype, copy=True)
        packets.inverse_vectors(x, src, conf["packet_width"])
    for key, (n, pieces) in files.items():
        h = key[1]
        if packed:
            primary = {}
            reflected = {}
            for m, vec in paths.read_modes(d, key, conf, im, src):
                sg = paths.column_sign(im, src, m, h)
                if x.ndim == 2:
                    sg = sg[:, None]
                primary[m] = vec.conj().T @ x[src[m, h]]
                reflected[m] = vec.conj().T @ (sg * x[src[-m, h]])
        elif not fourier:
            data = np.memmap(filename(d, key), mode="r", dtype=np.complex64, shape=(n,))
        for q, (begin, end, tiles) in enumerate(pieces):
            if not tiles:
                continue
            if packed:
                data = paths.read_band(d, key, conf, begin, end)
            elif fourier:
                data = packets.read_band(d, key, conf, q, pieces[q], restore=not direct)
            for tile in tiles:
                rows = out[tile.m, h]
                ih = h ^ tile.cross
                cols = src[tile.source, ih]
                off = tile.offset - (begin if packed or fourier else 0)
                v = data[off : off + tile.n * tile.k].reshape(tile.n, tile.k)
                response = v @ (primary[tile.source] if packed else x[cols])
                if U is not None:
                    response = U[tile.m, h][1] @ response
                ans[rows] += response
                if q and sym.vertical:
                    # Restore the negative band by vertical reflection.
                    rs = (1 - 2 * om[2, rows]).astype(np.float32)
                    cs = (1 - 2 * im[2, cols]).astype(np.float32)
                    if x.ndim == 2:
                        rs, cs = rs[:, None], cs[:, None]
                    response = v @ (
                        reflected[tile.source] if packed else cs * x[src[-tile.source, ih]]
                    )
                    if U is not None:
                        response = U[tile.m, h][1] @ response
                    ans[out[-tile.m, h]] += rs * response
    if direct:
        packets.inverse_vectors(ans, out, conf.get("packet_output_width", 1))
    return ans


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--lin", required=True, type=int)
    p.add_argument("--panel", default=1536, type=int)
    p.add_argument(
        "--sector-ram-gib", type=float, help="map larger byte buffers on disk (DCT only)"
    )
    p.add_argument("--stop-after", type=int)
    p.add_argument(
        "--path-tol", type=float, help="discarded fraction of squared coherent response per sector"
    )
    p.add_argument(
        "--path-bits",
        type=int,
        choices=[8, 16, 32],
        help="storage bits per real component of the core (default 8 with --path-tol)",
    )
    p.add_argument("--packet-step", type=float, help="absolute spacing of Fourier packet levels")
    p.add_argument(
        "--packet-width", type=int, help="input packet size per polarization (default 16)"
    )
    p.add_argument(
        "--packet-output-width", type=int, help="output packet size per polarization (default 1)"
    )
    p.add_argument(
        "--direct-packets",
        action="store_true",
        help="project into Fourier packets from matching layout 2 rings",
    )
    a = p.parse_args()
    if a.direct_packets and a.packet_step is None:
        p.error("--direct-packets requires --packet-step")
    if a.packet_step is None and (a.packet_width is not None or a.packet_output_width is not None):
        p.error("packet widths require --packet-step")
    if a.path_tol is not None and a.packet_step is not None:
        p.error("choose either --path-tol or --packet-step")
    if a.path_bits is not None and a.path_tol is None:
        p.error("--path-bits requires --path-tol")
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.set_num_threads(1)
    build(
        a.cache,
        a.folder,
        a.lin,
        a.panel,
        a.stop_after,
        a.path_tol,
        a.path_bits or 8,
        a.packet_step,
        16 if a.packet_width is None else a.packet_width,
        1 if a.packet_output_width is None else a.packet_output_width,
        a.direct_packets,
        sector_ram_gib=a.sector_ram_gib,
    )
