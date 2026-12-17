"""Coherent physical optics on a faceted particle, with a finite-band SO(3) mean."""

import argparse
import json
import math
import os
import sys
from pathlib import Path

from optics import DEFAULT_ASPECT, add_options, shape_from_args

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
        "--backend", choices=("cpu", "cuda"), default=default_backend, help="default: %(default)s"
    )
    p.add_argument("--method", choices=("po",), default="po")
    threads(p)
    add_options(p)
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
        "--mean-only", action="store_true", help="build and average in memory, omit T.npz"
    )
    output.add_argument("--build-only", action="store_true", help="write T.npz without averaging")
    output.add_argument(
        "--pilot", type=positive, help="CUDA timing on first N incidences, no matrix or mean"
    )
    p.add_argument("--batch", type=positive, help="CUDA incidence batch (default: 64)")
    p.add_argument("--chunk", type=positive, help="CUDA mean batch (default: 1536)")
    p.add_argument(
        "--stream",
        action="store_true",
        help="separate CUDA/SSD workflow for all supported shapes, see --stream --help",
    )
    return p


def check(p, a):
    try:
        shape = shape_from_args(a)
    except ValueError as exc:
        p.error(str(exc))
    if not math.isfinite(a.ka) or a.ka <= 0 or a.depth < 0:
        p.error("ka must be finite and positive, depth must be nonnegative")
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
    return {
        "index": a.ri[0],
        "wavelength": a.wavelength_um,
        "aspect": shape.aspect or DEFAULT_ASPECT,
        "shape": shape,
    }


def block_bytes(a, sym):
    # For each (ell,m) there is one polarization per horizontal parity.
    # m mod 6 = 4,5 are mirrors of 2,1 when the vertical mirror applies.
    def count(order, s):
        return sum(1 + (ell - s) // 6 + (ell + s) // 6 for ell in range(1, order + 1))

    entries = 2 * sum(count(a.lin, s) * count(a.lout, s) for s in range(4))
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
    optics = check(p, a)
    sym = optics["shape"].symmetry
    configure(a.threads)
    if a.dry_run:
        print(
            json.dumps(
                {
                    **vars(a),
                    "threads": os.environ["OMP_NUM_THREADS"],
                    "incidences": sym.incidences(a.nt, a.nphi),
                    "group": sym.name,
                    "shape": optics["shape"].info(),
                    "detectors": 2 * a.nout**2,
                    "T_bytes": block_bytes(a, sym),
                },
                indent=2,
                default=str,
            )
        )
        return
    if a.folder.exists():
        p.error(f"output already exists: {a.folder}. Choose a new directory")
    worker = "po_cuda" if a.backend == "cuda" else "po_jones"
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
