"""Resumable sector passes for coherent MBS-fast. Dry run unless --run."""

import argparse
import fcntl
import hashlib
import json
import math
import shutil
import time
from pathlib import Path

import numpy as np
import packet_basis as packets
import ring_packets
import torch
from band_mean import blocked_mean
from bands import build, layout, matrix_info
from optics import D6H, Shape, add_options, shape_from_args, stream_symmetry
from project import modes
from rings import acquire, ring_ranks
from run import csv

GIB = 1 << 30
SCENARIOS = [(0.25, 0.09), (0.36, 0.12), (0.5, 0.15)]
# One of each mirror pair is stored. The first four sectors have ~twice
# as many rows as the remaining four. Process the largest sectors first.
KEYS = [(s, h) for s in (1, 2, 0, 3) for h in range(2)]
PASSES = {
    1: (8,),
    2: (3, 5),
    3: (2, 2, 4),
    4: (2, 1, 2, 3),
    5: (2, 1, 1, 2, 2),
    6: (1, 1, 1, 1, 2, 2),
    7: (1, 1, 1, 1, 2, 1, 1),
    8: (1,) * 8,
}


def groups(passes):
    i = 0
    for n in PASSES[passes]:
        yield KEYS[i : i + n]
        i += n


def dimensions(opts, lin):
    """Same q offsets as layout(), without constructing the per-mode tables."""
    m = np.arange(-opts["max_m"], opts["max_m"] + 1, dtype=np.int64)
    residue = np.minimum(m % 6, (-m) % 6)
    ranks = opts["lout"] + 1 - np.maximum(1, abs(m))
    sym = stream_symmetry(opts)
    shifts = np.asarray(sym.bands(lin + opts["lout"]))[:, None]
    sizes = np.maximum(0, lin + 1 - np.maximum(1, abs(m - shifts)))
    if not sym.horizontal:
        sizes *= 2
    rows, files = {}, {}
    for s in range(4):
        active = ranks * (residue == s)
        ends = np.cumsum(sizes @ active).tolist()
        pieces = list(zip([0, *ends[:-1]], ends, [None] * len(ends)))
        for h in range(2):
            rows[s, h] = int(active.sum())
            files[s, h] = (ends[-1], pieces)
    return files, rows


def estimate(opts, lin, passes, sector_ram_gib, cache_fraction, matrix_fraction):
    """Estimate free disk required from an empty run. Fractions are hypotheses."""
    files, rows = dimensions(opts, lin)
    directions = stream_symmetry(opts).incidences(opts["nt"], opts["nphi"])
    cache = {k: 8 * n * directions * cache_fraction for k, n in rows.items()}
    packet = {k: 8 * v[0] * matrix_fraction for k, v in files.items()}
    peak = peak_rings = saved = 0
    for group in groups(passes):
        remaining = sum(cache[k] for k in group)
        peak_rings = max(peak_rings, remaining)
        for k in group:
            count, pieces = files[k]
            scratch = 2 * (count - packets.ram_prefix(count, pieces, sector_ram_gib))
            saved += packet[k]
            peak = max(peak, remaining + saved + scratch)
            remaining -= cache[k]
    return {
        "ring_gib": round(peak_rings / GIB, 2),
        "matrix_gib": round(saved / GIB, 2),
        "peak_with_reserve_gib": round(peak / GIB + opts["reserve_gib"], 2),
        "max_sector_gib": round(max(2 * v[0] for v in files.values()) / GIB, 2),
    }


def ring_paths(cache, key, nr):
    return [ring_packets.path(cache, j, key) for j in range(nr)]


def choose_passes(opts, lin, ram, free_gib):
    """Prefer fewer retraces when even the largest modelled footprint fits."""
    for passes in PASSES:
        plan = estimate(opts, lin, passes, ram, *SCENARIOS[-1])
        if plan["peak_with_reserve_gib"] <= free_gib:
            return passes
    return max(PASSES)


def retire(root, key, meta, pieces, nr):
    """Only retire files in this job's private cache after durable verification."""
    packets.verify_sector(root, key, meta, pieces)
    for f in ring_paths(root / "rings", key, nr):
        f.unlink(missing_ok=True)


def run_locked(
    root,
    opts,
    params,
    *,
    passes,
    sector_ram_gib,
    stop_after=None,
    ring_limit=None,
    build_only=False,
    block=None,
    resident_mib=0,
    cache_mib=None,
    mean_limit=None,
):
    cache = root / "rings"
    marker = root / "stream.json"
    cfg = {"version": 1, "optics": opts, "projection": params, "passes": passes}
    if filename := opts.get("optical_shape", {}).get("filename"):
        cfg["geometry_sha256"] = hashlib.sha256(Path(filename).read_bytes()).hexdigest()
    if marker.is_file():
        if json.loads(marker.read_text()) != cfg:
            raise ValueError("incompatible sector stream settings")
    else:
        if any(f.name not in (".stream.lock", ".stream.part") for f in root.iterdir()):
            raise ValueError("use a new folder for the private sector stream")
        tmp = root / ".stream.part"
        tmp.write_text(json.dumps(cfg, indent=2) + "\n")
        tmp.replace(marker)
    if cache.is_symlink():
        raise ValueError("private ring cache must not be a symlink")
    sym = stream_symmetry(opts)
    files = layout(modes(opts["lout"]), modes(params["lin"]), ring_ranks(opts), sym)
    header = root / "matrix.json"
    nr = sym.rings(opts["nt"])
    reserve = int(opts["reserve_gib"] * GIB)
    done = set()
    if header.is_file():
        meta = json.loads(header.read_text())
        conf = json.loads((cache / "rings.json").read_text())
        expected = dict(conf, lin=params["lin"])
        # initialize compares all immutable metadata, including the quantizers.
        packets.initialize(
            root,
            expected,
            params["packet_width"],
            params["packet_step"],
            params["packet_output_width"],
        )
        for key, (_, pieces) in files.items():
            if packets.sector(key) in meta["packet_sectors"]:
                packets.validate(root, key, meta, pieces)
                if any(f.exists() for f in ring_paths(cache, key, nr)):
                    retire(root, key, meta, pieces, nr)
                done.add(key)
    start = time.perf_counter()
    for index, group in enumerate(groups(passes), 1):
        active = [key for key in group if key not in done]
        if not active:
            continue
        print(f"pass {index}/{passes}, sectors {active}", flush=True)
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()
        acquire(cache, **opts, only_sectors=active, stop_after=ring_limit)
        sources = [f for k in active for f in ring_paths(cache, k, nr)]
        if not all(f.is_file() for f in sources):
            return False
        held = sum(f.stat().st_size for f in sources)
        acq_peak = torch.cuda.max_memory_allocated()
        for key in active:
            name = packets.sector(key)
            # A stopped packet write has no checkpoint and will be regenerated.
            (root / (name + ".part")).unlink(missing_ok=True)
            count, pieces = files[key]
            scratch = 2 * (count - packets.ram_prefix(count, pieces, sector_ram_gib))
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            build(
                cache,
                root,
                **params,
                only_sectors=[key],
                sector_ram_gib=sector_ram_gib,
                reserve=reserve,
                sector_layout=files,
            )
            meta = json.loads(header.read_text())
            record = {
                "sector": name,
                "rings_bytes": held,
                "scratch_bytes": scratch,
                "matrix_bytes": meta["T_bytes"],
                "acquire_peak": acq_peak,
                "project_peak": torch.cuda.max_memory_allocated(),
                "disk_bytes": held + scratch + meta["T_bytes"],
                "elapsed": time.perf_counter() - start,
            }
            held -= sum(f.stat().st_size for f in ring_paths(cache, key, nr))
            retire(root, key, meta, pieces, nr)
            with (root / "stream.jsonl").open("a") as out:
                print(json.dumps(record), file=out)
            print(json.dumps(record), flush=True)
            done.add(key)
            if stop_after is not None:
                stop_after -= 1
                if stop_after == 0:
                    return False
    del files
    if build_only:
        matrix_info(root)
        return True
    ans, stats = blocked_mean(
        root, block=block, stop_after=mean_limit, resident_mib=resident_mib, cache_mib=cache_mib
    )
    if ans is None:
        return False
    print("Band cache", json.dumps(stats["cache_this_run"]), flush=True)
    tmp = root / "mueller.tmp"
    csv(tmp, ans)
    tmp.replace(root / "mueller.csv")
    tmp = root / "mean.tmp"
    tmp.write_text(json.dumps(stats, indent=2) + "\n")
    tmp.replace(root / "mean.json")
    return True


def run(root, opts, params, **kwargs):
    root.mkdir(exist_ok=True, parents=True)
    with (root / ".stream.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return run_locked(root, opts, params, **kwargs)


def parser(*, integrated=False):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    add_options(p)
    if integrated:
        p.prog = "mbs_po --tmatrix --stream"
        p.epilog = "CUDA only. Set --threads N for OpenMP tracing (OMP_NUM_THREADS or 8)."
        p.add_argument("--output", dest="folder", required=True, type=Path)
        p.add_argument("--backend", choices=["cuda"], default="cuda")
    else:
        p.add_argument("folder", type=Path)
    p.add_argument(
        "--symmetry",
        choices=("auto", "none"),
        default="auto",
        help="exploit proven D6h/C6v symmetry or keep the entire sphere",
    )
    p.add_argument(
        "--ka", "--k-eq", required=True, type=float, help="equivalent-volume size parameter"
    )
    action = p.add_mutually_exclusive_group()
    if integrated:
        action.add_argument("--dry-run", action="store_true", help="estimate disk only (default)")
    action.add_argument(
        "--run", action="store_true", help="build and average, default only estimates disk"
    )
    p.add_argument(
        "--passes",
        type=int,
        choices=PASSES,
        help="number of field passes (default: choose from free disk or resume saved count)",
    )
    p.add_argument(
        "--sector-ram-gib",
        type=float,
        default=24,
        help="keep whole bands up to this limit in RAM and map the rest on SSD",
    )
    p.add_argument("--reserve-gib", type=float, default=33)
    p.add_argument(
        "--cache-mib",
        type=int,
        help="decoded band cache in host RAM during repeated means (default: 1/8 available, up to 4096 MiB, 0 disables)",
    )
    p.add_argument(
        "--resident-mib",
        type=int,
        default=0,
        help="GPU budget for cached rotation and angle tables",
    )
    p.add_argument(
        "--node-block",
        type=int,
        help="mean nodes per matrix scan (default: reuse checkpoint or estimate from free RAM/VRAM)",
    )
    p.add_argument("--build-only", action="store_true")
    p.add_argument("--stop-after", type=int, help="pause after this many additional sectors")
    p.add_argument("--ring-limit", type=int, help="limit new incident rings in each pass")
    p.add_argument("--mean-limit", type=int, help="limit new quadrature blocks")
    p.add_argument("--batch", type=int, default=6)
    p.add_argument("--panel", type=int, default=256)
    p.add_argument("--depth", "--max-reflections", type=int, default=34)
    p.add_argument("--beam-importance", type=float, default=1e-8)
    p.add_argument("--ring-step", type=float, default=8e-4)
    p.add_argument("--packet-step", type=float, default=1.8e-5)
    p.add_argument("--width", type=int, default=32, choices=packets.WIDTHS)
    for opt in ("nt", "nphi", "nout", "lin", "lout", "max-m"):
        p.add_argument("--" + opt, type=int, help="override linear extrapolation from ka=400")
    return p


def settings(a):
    if not math.isfinite(a.ka) or a.ka <= 0:
        raise ValueError("expected finite ka > 0")

    def scale(value, multiple=1):
        return multiple * math.ceil(a.ka * value / (400 * multiple))

    def grid(name, default):
        return getattr(a, name) if getattr(a, name) is not None else default

    shape = shape_from_args(a)
    # Rounding the extrapolated orders can leave zero quadrature slack at
    # small sizes. Pad defaults only. Reject incompatible explicit counts.
    lout = grid("lout", max(3, scale(610)))
    lin = grid("lin", max(lout, scale(816)))
    nt = grid("nt", max(6 * (lin // 6 + 1), scale(840, 6)))
    opts = {
        "ka": a.ka,
        "depth": a.depth,
        "beam_importance": a.beam_importance,
        "lout": lout,
        "nout": grid("nout", max(8 * (lout // 8 + 1), scale(624, 8))),
        "nt": nt,
        "nphi": grid("nphi", 2 * nt),
        "batch": a.batch,
        "max_m": grid("max_m", min(lout, max(3, scale(380))) if shape.symmetry == D6H else lout),
        "packet_output_width": a.width,
        "ring_step": a.ring_step,
        "ring_chunk": (2 if shape.symmetry.vertical else 1) * a.panel,
        "reserve_gib": a.reserve_gib,
    }
    # Preserve the exact checkpoint recipe for the original SciIce runs.
    if shape != Shape() or a.ri[0] != 1.3116 or a.wavelength_um != 0.532:
        opts.update(optical_shape=shape.info(), index=a.ri[0], wavelength=a.wavelength_um)
    if not (
        3 <= opts["max_m"] <= opts["lout"] <= lin < nt
        and opts["nout"] > opts["lout"]
        and nt % 2 == 0
        and opts["nphi"] > 2 * lin
        and opts["nphi"] % shape.symmetry.azimuths == 0
    ):
        raise ValueError("incompatible harmonic orders or angular grids")
    if not (
        0 <= a.beam_importance < 1
        and 0 < a.ring_step < 1
        and 0 < a.packet_step < 1
        and 0 <= a.sector_ram_gib < math.inf
        and 0 <= a.reserve_gib < math.inf
        and min(a.depth, a.resident_mib) >= 0
        and (a.cache_mib is None or a.cache_mib >= 0)
        and a.batch <= 4096
        and all(
            n is None or n > 0
            for n in (a.batch, a.panel, a.node_block, a.stop_after, a.ring_limit, a.mean_limit)
        )
    ):
        raise ValueError("invalid optical settings, memory budget or block size")
    return opts, {
        "lin": lin,
        "panel": a.panel,
        "packet_step": a.packet_step,
        "packet_width": a.width,
        "packet_output_width": a.width,
        "direct_packets": True,
    }


def main(argv=None):
    p = parser(integrated=argv is not None)
    a = p.parse_args(argv)
    try:
        opts, params = settings(a)
    except ValueError as exc:
        p.error(str(exc))
    dest = a.folder.resolve()
    while not dest.exists():
        dest = dest.parent
    free = shutil.disk_usage(dest).free / GIB
    marker = a.folder / "stream.json"
    if a.passes is None:
        if marker.is_file():
            a.passes = json.loads(marker.read_text())["passes"]
        else:
            a.passes = choose_passes(opts, params["lin"], a.sector_ram_gib, free)
    print(
        json.dumps(
            {
                "optics": opts,
                "symmetry": stream_symmetry(opts).name,
                "projection": params,
                "passes": a.passes,
                "free_gib": round(free, 2),
            },
            indent=2,
        )
    )
    for f, g in SCENARIOS:
        plan = estimate(opts, params["lin"], a.passes, a.sector_ram_gib, f, g)
        print(json.dumps(dict(cache_fraction=f, matrix_fraction=g, **plan)))
    if not marker.exists() and plan["peak_with_reserve_gib"] > free:
        print("Warning: the high disk estimate exceeds free space. Writes enforce the reserve.")
    if not a.run:
        print("Disk scenarios only. No scattering or convergence test performed.")
        return
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    complete = run(
        a.folder,
        opts,
        params,
        passes=a.passes,
        sector_ram_gib=a.sector_ram_gib,
        stop_after=a.stop_after,
        ring_limit=a.ring_limit,
        build_only=a.build_only,
        block=a.node_block,
        resident_mib=a.resident_mib,
        cache_mib=a.cache_mib,
        mean_limit=a.mean_limit,
    )
    print("complete" if complete else "checkpoint saved")


if __name__ == "__main__":
    main()
