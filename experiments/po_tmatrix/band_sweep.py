"""Contract all quadrature blocks while a checksummed band window is resident."""

import hashlib
import json
import time

import numpy as np
import torch

import packet_basis as packets
from compact_mean import FoldedInputs
from optics import stream_symmetry


def windows(c, files, budget):
    """Partition consecutive complete bands by their uncompressed integer bytes."""
    sym = stream_symmetry(c)
    count = len(sym.bands(c["lin"] + c.get("max_m", c["lout"])))
    start = used = 0
    for q in range(count):
        size = sum(
            c["packet_sectors"][packets.sector(key)][q][2]
            for key, (_, pieces) in files.items()
            if pieces[q][2]
        )
        if size > budget:
            raise ValueError(f"band {q} requires at least {(size + (1 << 20) - 1) >> 20} MiB")
        if used + size > budget:
            yield start, q, used
            start, used = q, 0
        used += size
    yield start, count, used


def atomic_save(path, **values):
    temp = path.with_suffix(".part")
    with temp.open("wb") as saved:
        np.savez(saved, **values)
    temp.replace(path)


def sweep(d, folder, matrix, stream, nodes, window_mib, contract, mu, slab):
    """Visit each packet once, preserving the original q order for each covariance.

    The folder is keyed by the matrix header digest. Store one FP64 covariance per
    node block, so a restart never adds the same band twice. Only publish normal
    nodes-*.npz files after the last complete window.
    """
    c, om, _, files = matrix
    budget = window_mib << 20
    spans = list(windows(c, files, budget))
    end = spans[-1][1]
    order = c["lin"]
    tag = hashlib.sha256(json.dumps(nodes).encode()).hexdigest()[:20]
    path = folder / f"sweep-{tag}.npz"
    cov = np.zeros((len(nodes), 181, 4, 4), dtype=np.complex128)
    stats = [None] * len(nodes)
    first = 0
    if path.exists():
        with np.load(path) as saved:
            first = int(saved["next_band"])
            prev = saved["cov"]
            stats = json.loads(str(saved["info"]))
            if (
                not 0 <= first <= end
                or prev.shape != cov.shape
                or len(stats) != len(nodes)
                or not np.isfinite(prev).all()
            ):
                raise ValueError("invalid band checkpoint")
            cov[:] = prev
    spans = [(max(a, first), b, size) for a, b, size in spans if b > first]
    summary = {
        "single_pass": True,
        "limit_bytes": budget,
        "windows": len(spans),
        "first_band": first,
        "decoded_bytes": 0,
        "packet_bytes_read": 0,
        "packet_bytes_avoided": 0,
        "hits": 0,
        "packet_levels": True,
    }
    sym = stream_symmetry(c)
    start = time.perf_counter()
    if spans:
        stream.prepare(om, np.empty(0))
        nt = sum(b - a for a, b in nodes)
        max_n = max(b - a for a, b in nodes)
        # GPU recurrence rebuilds a table in the same allocation. On an
        # older build, keep the folded inputs on the host between windows.
        regenerate = (
            stream.kernels is not None and stream.kernels.polar is not None and order < 65535
        )
        size = order * (order + 3) // 2
        inputs = 0 if regenerate else 16 * size * nt
        staging = 0 if regenerate else 16 * (order + 1) ** 2 * max_n
        peak = inputs + max(staging, max(v for _, _, v in spans))
        avail = packets.available_ram()
        if avail and peak + max(256 << 20, avail // 8) > avail:
            print(
                "Insufficient RAM for all input tables and a band window. "
                "Continuing by node blocks.",
                flush=True,
            )
            return None
        summary["host_input_bytes"] = inputs
        tables = []
        torch.cuda.reset_peak_memory_stats()
        if not regenerate:
            for a, b in nodes:
                table = FoldedInputs(np.arccos(mu[a:b]), order, c["packet_width"])
                tables.append(table.data.cpu())
                del table
        torch.cuda.empty_cache()
        storage = torch.empty(size * max_n * 2, device="cuda", dtype=torch.complex64)
        current = None
        print(
            f"One matrix scan, {len(spans)} windows, {inputs / 2**30:.2f} GiB host inputs",
            flush=True,
        )
    header = time.perf_counter() - start
    for pass_no, (lo, hi, _) in enumerate(spans):
        cache = packets.BandCache(window_mib, c["T_bytes"], level_chunk=slab, window=True)
        # Reverse at window boundaries, so the last GPU input remains useful.
        sequence = range(len(nodes))
        if pass_no % 2:
            sequence = reversed(sequence)
        for i in sequence:
            begin = time.perf_counter()
            a, b = nodes[i]
            table = storage[: size * (b - a) * 2].view(size, b - a, 2)
            if i != current:
                if regenerate:
                    FoldedInputs(
                        np.arccos(mu[a:b]), order, c["packet_width"], stream.kernels, storage=table
                    )
                else:
                    table.copy_(tables[i])
                current = i
            _, info = contract(
                d,
                order,
                angle_roll=True,
                node_range=nodes[i],
                stream=stream,
                matrix=matrix,
                cache=cache,
                band_range=(lo, hi),
                initial_cov=torch.from_numpy(cov[i]),
                table=table,
            )
            cov[i] = stream.roll.cov.cpu().numpy()
            duration = time.perf_counter() - begin
            if stats[i] is None:
                stats[i] = info.copy()
                stats[i]["total"] = duration + header / len(nodes)
            else:
                for field in ("setup", "excite", "rotate", "power", "angles"):
                    stats[i][field] += info[field]
                stats[i]["total"] += duration
                stats[i]["peak"] = max(stats[i]["peak"], info["peak"])
        if not np.isfinite(cov).all():
            raise FloatingPointError("nonfinite band covariance")
        if cache.skipped_bytes != cache.read_bytes * (len(nodes) - 1):
            raise RuntimeError("band window was not reused in full")
        atomic_save(path, next_band=hi, cov=cov, info=json.dumps(stats))
        summary["decoded_bytes"] = max(summary["decoded_bytes"], cache.used)
        summary["hits"] += cache.hits
        summary["packet_bytes_read"] += cache.read_bytes
        summary["packet_bytes_avoided"] += cache.skipped_bytes
        del cache
        print(
            f"Saved bands through {hi}/{end} for {len(nodes)} blocks, "
            f"elapsed {time.perf_counter() - start:.2f}s",
            flush=True,
        )
    if not spans:
        # A previous invocation stopped between the last window and publication.
        stream.prepare(om, np.empty(0))
    for i, (a, b) in enumerate(nodes):
        stream.roll.cov.copy_(torch.from_numpy(cov[i]))
        avg = stream.roll.finish(sym.vertical)
        if not np.isfinite(avg).all():
            raise FloatingPointError("nonfinite block average")
        atomic_save(folder / f"nodes-{a}-{b}.npz", avg=avg, info=json.dumps(stats[i]))
    path.unlink(missing_ok=True)
    return summary
