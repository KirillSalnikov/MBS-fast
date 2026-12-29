"""Coherent physical optics on a faceted particle, with a finite-band SO(3) mean."""

import argparse
import json
import math
import os
import sys
from pathlib import Path

from optics import DEFAULT_ASPECT, add_options, shape_from_args
from ray_model import add_ray_options, resolve

GRID = ("lin", "lout", "nt", "nphi", "nout")
# Independent reference runs. These are starting grids, not a convergence test.
PRESETS = {
    10: (160, 20, 256, 516, 26),
    20: (120, 38, 216, 432, 43),
    40: (232, 72, 300, 600, 76),
    80: (296, 132, 360, 720, 140),
}
# Both hemispheres of a single-ended bullet. Checked at ka=20 against
# 248/60 and 384x768 / 68 for kappa 0, 0.025 and 10 (H/D=1.3).
BULLET_20 = (180, 50, 280, 564, 58)


def positive(s):
    v = int(s)
    if v < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return v


def threads(p):
    p.add_argument(
        "--threads",
        type=positive,
        help="OpenMP threads for ray tracing (default: OMP_NUM_THREADS or 8)",
    )


def configure(n):
    if n is not None:
        os.environ["OMP_NUM_THREADS"] = str(n)
    os.environ.setdefault("OMP_NUM_THREADS", "8")
    os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")


def parser(default_backend):
    p = argparse.ArgumentParser(
        prog="mbs_po --tmatrix",
        description=__doc__,
        allow_abbrev=False,
        epilog="Grid presets through ka=80 use the next reference size (10, 20, 40, 80). "
        "Type 2 has a separate grid at reference size 20. Check convergence separately. "
        "For resumable SSD sectors see --tmatrix --stream --help.",
    )
    p.add_argument("--ka", "--k-eq", type=float, required=True, help="k times equal-volume radius")
    p.add_argument("--output", dest="folder", required=True, type=Path, help="new directory")
    p.add_argument(
        "--diffraction", choices=("surface", "surface-strict", "surface-paired", "volume", "fresnel-tir", "fresnel-edge", "fresnel-paired"), default="surface",
        help="CPU and CUDA support surface, surface-strict (keep small fragments), and "
             "surface-paired (reciprocal paths, type 1 or 10, real n>=1, depth 1..30). "
             "Volume and Fresnel laws require CPU. See docs/surface_paired_ru",
    )
    p.add_argument(
        "--outgoing-eps", type=float,
        help="optional CPU or CUDA azimuth/polar thinning for type 1/10, absolute phase tail in [1e-14,0.01]",
    )
    p.add_argument(
        "--backend", choices=("cpu", "cuda"), default=default_backend, help="default: %(default)s"
    )
    p.add_argument("--method", choices=("po",), default="po")
    threads(p)
    add_options(p, allow_trace_cutoff=True)
    add_ray_options(p)
    p.add_argument(
        "--symmetry",
        choices=("auto", "none"),
        default="auto",
        help="use proven mirrors and rotations or trace a complete sphere",
    )
    p.add_argument(
        "--depth", "--max-reflections", type=int, default=8, help="reflection depth (default: 8)"
    )
    for name, description in zip(
        GRID,
        (
            "incident order",
            "outgoing order",
            "incident polar nodes",
            "incident azimuth nodes",
            "outgoing polar nodes, azimuth count is twice this",
        ),
    ):
        p.add_argument("--" + name, type=positive, help=description)
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="print grid and raw block bytes without allocation or writes",
    )
    output = p.add_mutually_exclusive_group()
    output.add_argument(
        "--mean-only",
        action="store_true",
        help="build and average in memory, omit T.npz",
    )
    p.add_argument(
        "--compact-mirror",
        action="store_true",
        help="store D6h/C6v mirror rows once and keep exact roundoff corrections in T.npz",
    )
    output.add_argument(
        "--build-only", action="store_true", help="write T.npz without averaging"
    )
    output.add_argument(
        "--pilot",
        type=positive,
        help="CUDA timing on first N incidences, no matrix or mean",
    )
    p.add_argument("--batch", type=positive, help="CUDA incidence batch (default: 64)")
    p.add_argument("--chunk", type=positive, help="CUDA mean batch (default: 1536)")
    h = p.add_argument_group("paired orientation corrections (requires make tmatrix-cpu)")
    h.add_argument(
        "--hybrid",
        type=float,
        metavar="EPS",
        help="target pointwise 95%% half-width / M11 at fixed depth, e.g. .01",
    )
    mode = h.add_mutually_exclusive_group()
    mode.add_argument(
        "--control-depth", type=int, help="build the control at this depth (default: min(8, depth))"
    )
    mode.add_argument("--control-from", type=Path, help="reuse a directory containing T.npz")
    mode.add_argument(
        "--depth-pair", type=int, help="only estimate deep minus shallow PO at this lower depth"
    )
    h.add_argument(
        "--beam-importance", type=float, default=0.0, help="relative cutoff for direct PO"
    )
    h.add_argument(
        "--pilot-per-seed", type=positive, default=32, help="pilot orientations per scramble"
    )
    h.add_argument(
        "--max-per-seed", type=positive, default=512, help="independent production cap per scramble"
    )
    h.add_argument("--replicas", type=positive, default=8, help="scrambles per stage")
    h.add_argument(
        "--rolls",
        type=positive,
        default=1,
        help="uniformly shifted scattering planes per traced incidence (1 to 64)",
    )
    h.add_argument("--hybrid-seed", type=int, default=71031, help="first pilot scramble seed")
    p.add_argument(
        "--stream",
        action="store_true",
        help="separate CUDA/SSD workflow for all supported shapes, see --stream --help",
    )
    return p


def check(p, a):
    try:
        shape = shape_from_args(a)
        recipe = resolve(a, shape)
    except ValueError as exc:
        p.error(str(exc))
    # Persist the actual field, not the user's choice of units or "auto".
    a.ray_model = recipe.get("ray_model", "po")
    a.po_power = recipe.get("po_power")
    a.packet_profile = recipe.get("packet_profile")
    del a.po_percentage
    if a.compact_mirror and (
        a.hybrid is not None or a.pilot is not None or a.mean_only or not shape.symmetry.vertical
    ):
        p.error("--compact-mirror requires a direct T.npz output and D6h or C6v symmetry")
    if not math.isfinite(a.ka) or a.ka <= 0 or a.depth < 0:
        p.error("ka must be finite and positive, depth must be nonnegative")
    optics = {
        "index": a.ri[0],
        "wavelength": a.wavelength_um,
        "aspect": shape.aspect or DEFAULT_ASPECT,
        "shape": shape,
    }
    if a.diffraction != "surface" or a.outgoing_eps is not None:
        if a.hybrid is not None:
            p.error("experimental diffraction and --outgoing-eps require direct T mode")
        if a.backend == "cuda" and a.diffraction not in ("surface", "surface-strict", "surface-paired"):
            p.error("volume and Fresnel laws require direct CPU T mode")
        if shape.kind not in (1, 10):
            p.error("experimental diffraction and --outgoing-eps cover particle types 1 and 10 only")
    if a.diffraction in ("surface-paired", "volume", "fresnel-tir", "fresnel-edge", "fresnel-paired") and (shape.kappa or a.ri[0] < 1 or a.depth < 1):
        p.error("this diffraction law needs real n >= 1 and depth >= 1")
    if a.diffraction in ("surface-paired", "fresnel-paired") and a.depth > 30:
        p.error("path pairing needs depth 1..30")
    if a.outgoing_eps is not None:
        if not 1e-14 <= a.outgoing_eps <= .01 or a.diffraction in ("fresnel-tir", "fresnel-edge", "fresnel-paired"):
            p.error("require 1e-14 <= --outgoing-eps <= 0.01 and a surface or volume law")
    if a.hybrid is not None:
        if not 0 < a.hybrid < 1 or not 0 <= a.beam_importance < 1:
            p.error("require 0 < hybrid < 1 and 0 <= beam-importance < 1")
        if (
            a.pilot
            or a.build_only
            or a.replicas < 2
            or not 0 <= a.hybrid_seed <= 2**32 - 3 * a.replicas
        ):
            p.error("hybrid requires >=2 replicas, valid seeds and no --pilot or --build-only")
        if a.rolls > 64:
            p.error("--rolls accepts 1 to 64 planes per incidence")
        if any(v & (v - 1) or v > 2**30 for v in (a.pilot_per_seed, a.max_per_seed)):
            p.error("hybrid sampling counts must be powers of two up to 2^30")
        if a.depth > 30 and (shape.kind != 1 or shape.kappa):
            p.error("hybrid depth >30 requires a nonabsorbing convex column")
        if a.depth_pair is not None:
            if shape.kind != 1 or not 0 <= a.depth_pair < a.depth or a.backend != "cpu":
                p.error("--depth-pair requires a CPU column and 0 <= lower depth < depth")
            if a.mean_only or a.batch or a.chunk or any(getattr(a, k) for k in GRID):
                p.error("depth difference has no T-matrix grid, mean or CUDA options")
            return optics
        if a.control_from is not None:
            if not all((a.control_from / f).is_file() for f in ("T.npz", "run.json")) or any(
                getattr(a, k) for k in GRID
            ):
                p.error("--control-from needs T.npz and run.json and replaces all grid options")
            if a.batch or (a.chunk and a.backend == "cpu"):
                p.error("only --chunk on CUDA applies to a saved matrix")
            return optics
        if a.control_depth is None:
            a.control_depth = min(8, a.depth)
        if not 0 <= a.control_depth <= a.depth:
            p.error("control depth must be between zero and target depth")
    ref = next((v for k, v in PRESETS.items() if a.ka <= k), None)
    if shape.kind == 2 and 10 < a.ka <= 20:
        ref = BULLET_20
    if ref is None and any(getattr(a, name) is None for name in GRID):
        p.error("above ka=80 specify --lin --lout --nt --nphi --nout or see --stream --help")
    if ref:
        for name, value in zip(GRID, ref):
            if getattr(a, name) is None:
                setattr(a, name, value)
    if not (
        3 <= a.lout <= a.lin < a.nt
        and a.nt % 2 == 0
        and a.nphi % shape.symmetry.azimuths == 0
        and a.nphi > 2 * a.lin
        and a.nout > a.lout
    ):
        p.error(
            "require 3 <= lout <= lin < nt, even nt, nphi > 2 lin (divisible by 12 for hexagonal sectors), nout > lout"
        )
    if a.backend == "cpu" and any(v is not None for v in (a.batch, a.chunk, a.pilot)):
        p.error("--batch, --chunk and --pilot require --backend cuda")
    if a.backend == "cuda":
        a.batch = a.batch or 64
        a.chunk = a.chunk or 1536
        if a.batch > 4096 or a.batch * 2 * a.nout**2 > (2**31 - 1) // 8:
            p.error("CUDA batch exceeds the worker limit, reduce --batch")
    return optics


def block_bytes(a, sym, *, mirror=False):
    # For each (ell,m) there is one polarization per horizontal parity.
    # m mod 6 = 4,5 are mirrors of 2,1 when the vertical mirror applies.
    def count(order, s):
        return sum(1 + (ell - s) // 6 + (ell + s) // 6 for ell in range(1, order + 1))

    entries = 2 * sum(count(a.lin, s) * count(a.lout, s) for s in range(4))
    if mirror and sym.vertical:
        # Keep m>=0 in the two self-mirror residues. The m=0 row
        # occurs once for every degree in each parity of residue 0.
        entries -= 2 * sum(
            ((count(a.lout, s) - (a.lout if s == 0 else 0)) // 2) * count(a.lin, s)
            for s in (0, 3)
        )
    if not sym.vertical:
        entries = 4 * a.lin * (a.lin + 2) * a.lout * (a.lout + 2)
    elif not sym.horizontal:
        entries *= 2
    return entries * (8 if a.backend == "cuda" else 16)


def main(default_backend, argv):
    if "--stream" in argv:
        # Set OpenMP controls before importing NumPy or PyTorch.
        pre = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        threads(pre)
        pre.add_argument("--stream", action="store_true")
        opts, rest = pre.parse_known_args(argv)
        configure(opts.threads)
        import stream_matrix

        return stream_matrix.main(rest)
    p = parser(default_backend)
    a = p.parse_args(argv)
    if a.hybrid is None and any(
        x.split("=")[0]
        in {
            "--control-from",
            "--depth-pair",
            "--control-depth",
            "--beam-importance",
            "--pilot-per-seed",
            "--max-per-seed",
            "--replicas",
            "--hybrid-seed",
            "--rolls",
        }
        for x in argv
    ):
        p.error("paired correction options require --hybrid EPS")
    optics = check(p, a)
    sym = optics["shape"].symmetry
    configure(a.threads)
    if a.dry_run:
        if a.depth_pair is not None or a.control_from is not None:
            print(json.dumps({**vars(a), "group": sym.name}, indent=2, default=str))
            return
        detector_count = 2 * a.nout**2
        if a.outgoing_eps is not None:
            from outgrid import plan

            _, _, rings = plan(
                a.ka,
                a.nout,
                a.lout,
                optics["shape"],
                optics["aspect"],
                a.diffraction == "volume",
                a.outgoing_eps,
            )
            detector_count = sum(m * n for m, n in rings)
        print(
            json.dumps(
                {
                    **vars(a),
                    "threads": os.environ["OMP_NUM_THREADS"],
                    "incidences": sym.incidences(a.nt, a.nphi),
                    "group": sym.name,
                    "shape": optics["shape"].info(),
                    "detectors": detector_count,
                    "T_bytes": block_bytes(a, sym),
                    **(
                        {"T_mirror_payload_bytes": block_bytes(a, sym, mirror=True)}
                        if a.compact_mirror
                        else {}
                    ),
                },
                indent=2,
                default=str,
            )
        )
        return
    if a.ray_model != "po":
        print(
            f"CUDA field = {a.ray_model}, profile = {a.packet_profile or 'ray'}, "
            f"PO power = {a.po_power}, depth = {a.depth}",
            flush=True,
        )
    if a.folder.exists():
        p.error(f"output already exists: {a.folder}. Choose a new directory")
    if a.hybrid is not None:
        if not os.access(Path(__file__).with_name("po_jones"), os.X_OK):
            p.error("hybrid corrections require make tmatrix-cpu")
        if a.depth_pair is None and not Path(__file__).with_name("po_synthesis.so").is_file():
            p.error("rebuild the hybrid helpers with make tmatrix-cpu")
        if (
            a.backend == "cuda"
            and not a.control_from
            and not os.access(Path(__file__).with_name("po_cuda"), os.X_OK)
        ):
            p.error("missing po_cuda. Build from the project root with make tmatrix-gpu")
        from hybrid import calculate

        return calculate(a, optics)
    worker = "po_cuda" if a.backend == "cuda" else "po_jones"
    if a.backend == "cpu" and a.diffraction != "surface":
        from fields import WORKERS

        worker = WORKERS[a.diffraction]
    if not os.access(Path(__file__).with_name(worker), os.X_OK):
        target = "gpu" if a.backend == "cuda" else "cpu"
        p.error(f"missing {worker}. Build from the project root with make tmatrix-{target}")
    if a.backend == "cpu":
        from run import calculate

        a.holdouts = 0
        a.qmc_power = None
        calculate(a, **optics, mean_only=a.mean_only, build_only=a.build_only)
    else:
        from run_cuda import calculate

        calculate(a, **optics, build_only=a.build_only)


if __name__ == "__main__":
    args = sys.argv[1:]
    backend = args.pop(0) if args and args[0] in ("cpu", "cuda") else "cpu"
    try:
        main(backend, args)
    except ImportError as exc:
        sys.exit(f"Missing T-matrix dependency: {exc}. See experiments/po_tmatrix/README.md")
