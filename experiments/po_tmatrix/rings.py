"""Resumable, sector-ordered outgoing wave coefficients for large PO T-matrices."""

import argparse
import hashlib
import json
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import ring_packets as compressed
import torch
from face_basis import face_grid, face_indices, face_ranks, prepare
from fields import geometry
from gpu_project import CudaSource, idx, output_transform, stamp
from optics import D6H, DEFAULT_ASPECT, Shape, stream_symmetry
from packet_basis import WIDTHS
from project import groups, incident, modes


def ring_ranks(c):
    if "max_m" not in c:
        return c.get("face_ranks")
    lo = c["lout"]
    if "face_ranks" in c or not 3 <= c["max_m"] <= lo:
        raise ValueError("invalid output cutoff")
    return [lo - max(1, m) + 1 if m <= c["max_m"] else 0 for m in range(lo + 1)]


def sectors(ms, ranks=None, *, grouped=False, paired=False, vertical=True):
    """Output row indices, including the reflected rows only once per sector."""
    if paired and not grouped:
        raise ValueError("paired rows require m ordering")
    offset = 0
    active = face_indices(ms, ranks) if ranks is not None else None
    for s, h, ids in groups(ms):
        if s > 3:
            continue
        if active is not None:
            ids = ids[active[ids]]
        if not vertical:
            # Keep eight output partitions for scheduling, without imposing
            # any selection rule on the input. Store both signs explicitly.
            if s in (1, 2):
                ids = np.r_[ids, ids - 4 * ms[1, ids]]
            ids = ids[np.argsort(ms[1, ids], kind="stable")]
            yield (s, h), ids, ids, None, offset
            offset += len(ids)
            continue
        if grouped:
            ids = ids[np.argsort(ms[1, ids], kind="stable")]
        if paired:
            # Store a row and its mirror next to one another. In self-conjugate
            # residues both belong to this sector, so keep only m>0 as primary.
            # m=0 is its own mirror and needs a single trailing copy.
            if s in (0, 3):
                zero = ids[ms[1, ids] == 0]
                ids = ids[ms[1, ids] > 0]
            else:
                zero = ids[:0]
            both = np.concatenate((np.stack((ids, ids - 4 * ms[1, ids]), axis=1).ravel(), zero))
            yield (s, h), np.concatenate((ids, zero)), both, None, offset
            offset += len(both)
            continue
        rev = ids - 4 * ms[1, ids]
        both = np.r_[ids, rev] if s in (1, 2) else ids
        if s in (1, 2):
            reflected = np.arange(len(ids), len(both))
        elif grouped:
            # Ascending m groups, ascending degree within each group.
            lookup = np.empty(ms.shape[1], dtype=int)
            lookup[ids] = np.arange(len(ids))
            reflected = lookup[rev]
        else:
            reflected = np.searchsorted(ids, rev)
        yield (s, h), ids, both, reflected, offset
        offset += len(both)


def ringfile(d, i):
    return d / f"ring-{i:04d}.bin"


def write_cosine(d, j, z, ranges, conf, workers):
    used = sum(
        compressed.write(d, j, key, z[off : off + count], conf, workers=workers)
        for key, (off, count) in ranges.items()
        if not compressed.path(d, j, key).is_file()
    )
    print(
        f"ring {j + 1}/{stream_symmetry(conf).rings(conf['nt'])} compressed {used} bytes",
        flush=True,
    )


def acquire(
    d,
    ka,
    depth,
    lout,
    nout,
    nt,
    nphi,
    batch,
    storage="fp16",
    stop_after=None,
    face_tol=None,
    full_azimuth=False,
    packet_output_width=None,
    max_m=None,
    ring_step=None,
    ring_chunk=512,
    reserve_gib=0.0,
    start_ring=0,
    beam_importance=0.0,
    only_sectors=None,
    optical_shape=None,
    index=1.3116,
    wavelength=0.532,
    ray_model=None,
    po_power=None,
    packet_profile=None,
):
    shape = Shape(**(optical_shape or {}))
    sym = shape.symmetry
    if sym != D6H and ring_step is None:
        raise ValueError("general shapes require compressed rings")
    if optical_shape and face_tol is not None:
        raise ValueError("the geometric face basis requires the original SciIce column")
    aspect = shape.aspect or DEFAULT_ASPECT
    direct = packet_output_width is not None
    if direct and (face_tol is not None or packet_output_width not in WIDTHS):
        raise ValueError("direct packets require spherical rows and a valid width")
    if max_m is not None and not direct:
        raise ValueError("--max-m requires --packet-output-width")
    if ring_step is not None and (
        not direct or not 0 < ring_step < 1 or ring_chunk <= 0 or reserve_gib < 0
    ):
        raise ValueError("compressed rings require direct packets, a positive step and chunk")
    if not 0 <= start_ring < sym.rings(nt):
        raise ValueError("invalid starting ring")
    if only_sectors is not None and ring_step is None:
        raise ValueError("sector passes require independently compressed rings")
    t0 = time.perf_counter()
    d.mkdir(parents=True, exist_ok=True)
    ms = modes(lout)
    face = prepare(d, {"ka": ka, "lout": lout}, face_tol) if face_tol is not None else None
    ranks = face_ranks(face, lout) if face is not None else None
    if direct:
        max_m = lout if max_m is None else max_m
        ranks = ring_ranks({"lout": lout, "max_m": max_m})
    meta = d / "rings.json"
    # Existing caches retain their original permutation even on partial restart.
    paired = ring_step is not None and (
        not meta.is_file() or json.loads(meta.read_text()).get("paired_rows", False)
    )
    parts = {
        k: b
        for k, _, b, _, _ in sectors(
            ms, ranks, grouped=direct, paired=paired, vertical=sym.vertical
        )
    }
    if only_sectors is not None:
        keys = set(only_sectors)
        if not keys or not keys.issubset(parts):
            raise ValueError("unknown or empty ring sector selection")
        parts = {k: b for k, b in parts.items() if k in keys}
    order = np.concatenate(list(parts.values()))
    if only_sectors is None and ranks is not None:
        order = np.searchsorted(np.flatnonzero(face_indices(ms, ranks)), order)
    if only_sectors is None and not np.array_equal(np.sort(order), np.arange(len(order))):
        raise ValueError("sector order is not a permutation")
    inc, _ = incident(nt, nphi, sym)
    width = nphi // sym.azimuths
    rings = sym.rings(nt)
    dtype = {"fp16": torch.float16, "fp32": torch.float32}[storage]
    size = len(order) * width * 4 * dtype.itemsize
    conf = {
        "ka": ka,
        "depth": depth,
        "height_diameter_um": geometry(ka, wavelength, aspect) if shape.kind == 1 else None,
        "index": index,
        "wavelength_um": wavelength,
        "lout": lout,
        "nout": nout,
        "nt": nt,
        "nphi": nphi,
        "ring_bytes": size,
        "storage": storage,
        "layout": 1,
    }
    if ray_model is not None:
        conf["ray_model"] = ray_model
    if po_power is not None:
        conf["po_power"] = po_power
    if packet_profile is not None:
        conf["packet_profile"] = packet_profile
    if optical_shape:
        conf["shape"] = shape.info()
    if direct:
        na = (
            2 * nout
            if full_azimuth or optical_shape or max_m == lout
            else face_grid(ka, nout, ranks)
        )
        conf.update(
            layout=2, ring_packet_width=packet_output_width, max_m=max_m, output_azimuths=na
        )
        print(f"direct projection: {len(order)} modes, {na} output azimuths", flush=True)
    if face is not None:
        na = 2 * nout if full_azimuth else face_grid(ka, nout, ranks)
        conf.update(
            face_tol=face_tol,
            face_ranks=ranks,
            face_azimuths=na,
            face_sha256=hashlib.sha256((d / "face.npz").read_bytes()).hexdigest(),
        )
        print(
            f"face basis: {len(order)} modes, {na} output azimuths in {time.perf_counter() - t0:.3f}s",
            flush=True,
        )
    if ring_step is not None:
        conf.update(
            storage=compressed.STORAGE,
            ring_step=ring_step,
            ring_chunk=ring_chunk,
            reserve_bytes=int(reserve_gib * 2**30),
        )
        conf.pop("ring_bytes")
        if sym != D6H:
            conf.update(layout=3, symmetry=sym.name)
        if paired:
            conf["paired_rows"] = True
        ranges = {}
        off = 0
        for key, both in parts.items():
            ranges[key] = (off, len(both))
            off += len(both)
    if not 0 <= beam_importance < 1:
        raise ValueError("relative beam importance must be in [0,1)")
    if beam_importance:
        conf["beam_importance"] = beam_importance
    if meta.exists():
        if json.loads(meta.read_text()) != json.loads(json.dumps(conf)):
            raise ValueError("incompatible ring cache")
    else:
        if any(d.glob("ring-*.bin")) or any(d.glob("ring-*.dct")):
            raise ValueError("ring cache missing metadata")
        meta.write_text(json.dumps(conf, indent=2) + "\n")
    if ring_step is not None:
        todo = [
            j
            for j in range(start_ring, rings)
            if any(not compressed.path(d, j, key).is_file() for key in ranges)
        ]
    else:
        todo = [
            j
            for j in range(start_ring, rings)
            if not ringfile(d, j).exists() or ringfile(d, j).stat().st_size != size
        ]
    if stop_after is not None:
        todo = todo[:stop_after]
    print(
        f"{len(todo)} rings to compute, {size * len(todo) / 2**30:.2f} GiB before compression",
        flush=True,
    )
    if not todo:
        return
    if ring_step is None and shutil.disk_usage(d).free < size * (len(todo) + 1):
        raise OSError("insufficient free disk for rings")
    rows = order if only_sectors is not None else None
    order = idx(order) if rows is None else order
    grid, transform = output_transform(
        lout,
        nout,
        face,
        conf.get("output_azimuths", conf.get("face_azimuths")),
        packet_width=conf.get("ring_packet_width", 1),
        max_m=max_m,
        rows=rows,
    )
    trace = project = save = 0.0
    pending = None
    host_ring = None
    with (
        CudaSource(
            ka,
            depth,
            grid,
            batch,
            beam_importance=beam_importance,
            ray_model=ray_model,
            po_power=po_power,
            packet_profile=packet_profile,
            shape=shape,
            aspect=aspect,
            index=index,
            wavelength=wavelength,
        ) as src,
        ThreadPoolExecutor(max_workers=6) as workers,
        ThreadPoolExecutor(max_workers=1) as writer,
    ):
        started = stamp()
        fields = src.samples(
            inc[j * width + start : j * width + min(width, start + batch)]
            for j in todo
            for start in range(0, width, batch)
        )
        for step, j in enumerate(todo, 1):
            if ring_step is not None:
                # Assemble successive batches into their final slices. Retaining
                # all GPU batches for a cat would double the full-ring buffer.
                values = torch.empty((len(order), width * 2), dtype=torch.complex64, device="cuda")
            else:
                values = []
            for start in range(0, width, batch):
                a = stamp()
                field = next(fields)
                b = stamp()
                part = transform(field)
                if rows is None:
                    part = part.index_select(0, order)
                if ring_step is None:
                    values.append(part)
                else:
                    values[:, 2 * start : 2 * start + part.shape[1]].copy_(part)
                del part
                del field
                trace += b - a
                project += stamp() - b
            a = stamp()
            if ring_step is not None:
                # One host ring in flight. Join before transferring the next
                # one and propagate any writer failure before checkpointing.
                if pending is not None:
                    pending.result()
                # Reuse the same pageable buffer after the previous writer
                # has finished. The blocking copy precedes submission.
                if host_ring is None:
                    host_ring = torch.empty_like(values, device="cpu")
                host_ring.copy_(values)
                pending = writer.submit(
                    write_cosine, d, j, host_ring.numpy(), ranges, conf, workers
                )
                del values
                if step == len(todo):
                    pending.result()
            else:
                packed = torch.view_as_real(torch.cat(values, dim=1)).to(dtype)
                if not torch.isfinite(packed).all().item():
                    raise FloatingPointError(f"overflow on ring {j}")
                temp = ringfile(d, j).with_suffix(".part")
                packed.cpu().numpy().tofile(temp)
                if temp.stat().st_size != size:
                    raise OSError("truncated output")
                temp.replace(ringfile(d, j))
                del packed, values
            save += stamp() - a
            elapsed = time.perf_counter() - started
            if step == 1 or step % 5 == 0 or step == len(todo):
                print(
                    f"ring {j + 1}/{rings} elapsed {elapsed:.1f}s remaining {(len(todo) - step) * elapsed / step:.1f}s trace {trace:.1f}s project {project:.1f}s write {save:.1f}s",
                    flush=True,
                )
        fields.close()
    info = {
        "completed": len(todo),
        "trace": trace,
        "project": project,
        "write": save,
        "total": stamp() - t0,
        "peak": torch.cuda.max_memory_allocated(),
    }
    print(json.dumps(info), flush=True)
    with (d / "acquire.jsonl").open("a") as f:
        f.write(json.dumps(info) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--ka", type=float, required=True)
    p.add_argument("--depth", type=int, default=8)
    for name in ("lout", "nout", "nt", "nphi"):
        p.add_argument("--" + name, type=int, required=True)
    p.add_argument("--batch", type=int, default=32)
    p.add_argument("--storage", choices=("fp16", "fp32"), default="fp16")
    p.add_argument("--stop-after", type=int)
    p.add_argument(
        "--face-tol", type=float, help="discarded fraction of radiating trace, not a Mueller error"
    )
    p.add_argument(
        "--full-azimuth", action="store_true", help="use the original 2*nout output azimuth samples"
    )
    p.add_argument(
        "--packet-output-width",
        type=int,
        choices=WIDTHS,
        help="build the outgoing packet basis directly, for bands.py --direct-packets",
    )
    p.add_argument("--max-m", type=int, help="retain output |m| up to this limit (default lout)")
    p.add_argument(
        "--ring-step", type=float, help="store DCT-II of incident azimuths at this absolute spacing"
    )
    p.add_argument(
        "--ring-chunk", type=int, default=512, help="number of outgoing rows per compressed chunk"
    )
    p.add_argument(
        "--reserve-gib", type=float, default=0, help="free disk reserve while building DCT rings"
    )
    p.add_argument("--start-ring", type=int, default=0, help="zero-based starting ring for a pilot")
    p.add_argument(
        "--beam-importance",
        type=float,
        default=0.0,
        help="relative aperture area times squared Jones norm cutoff per incidence (default disabled)",
    )
    args = p.parse_args()
    if not (
        0 < args.ka
        and args.depth >= 0
        and 3 <= args.lout < args.nout
        and args.nt > args.lout
        and args.nphi > 2 * args.lout
        and 0 < args.batch <= 4096
        and (args.stop_after is None or args.stop_after > 0)
    ):
        p.error("invalid optics or grid parameters")
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    data = vars(args)
    acquire(data.pop("folder"), **data)
