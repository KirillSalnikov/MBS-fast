"""Optical inputs and exact symmetry of the PO expansion. No CUDA imports."""

import math
from dataclasses import asdict, dataclass
from pathlib import Path

DEFAULT_ASPECT = 1.6495721976846451  # height divided by distance between opposite faces


@dataclass(frozen=True)
class Symmetry:
    name: str
    rotations: int
    vertical: bool
    horizontal: bool

    @property
    def azimuths(self):
        return self.rotations * (2 if self.vertical else 1)

    @property
    def multiplicity(self):
        return self.azimuths * (2 if self.horizontal else 1)

    def incidences(self, nt, nphi):
        return nt * nphi // self.multiplicity

    def rings(self, nt):
        return nt // 2 if self.horizontal else nt

    def bands(self, limit):
        """Stored m_out - m_in. Only a vertical mirror can supply negative bands."""
        if self.vertical:
            return range(0, limit + 1, self.rotations)
        return [0, *(sign * m for m in range(1, limit + 1) for sign in (1, -1))]

    def mean_grid(self, limit):
        # The product of two rotated amplitudes has degree <= 2*limit.
        naz = self.azimuths * (limit // self.rotations + 1) if self.vertical else 2 * limit + 1
        return 2 * (limit // 2 + 1), naz


D6H = Symmetry("D6h", 6, True, True)
C6V = Symmetry("C6v", 6, True, False)
FULL = Symmetry("C1", 1, False, False)


def layout(blocks):
    # Old .npz files already encode D6h as four residues times two parities.
    if len(blocks) == 8:
        return D6H
    if len(blocks) == 4:
        return C6V
    if len(blocks) == 1 and (0, 0) in blocks:
        return FULL
    raise ValueError("unrecognized T-matrix sector layout")


@dataclass(frozen=True)
class Shape:
    particle: tuple = (1, 1, 0.7)
    filename: str = ""
    joined: bool = False
    kappa: float = 0.0
    samples: int = 1
    full: bool = False
    trace_jones: float = 0.0

    @property
    def kind(self):
        return 0 if self.filename else self.particle[0]

    @property
    def symmetry(self):
        if self.full:
            return FULL
        if self.kind in (1, 4, 10):
            return D6H
        if self.kind == 2:
            return C6V
        return FULL

    @property
    def aspect(self):
        return self.particle[1] / self.particle[2] * 2 / math.sqrt(3) if self.kind == 1 else None

    def info(self):
        info = {**asdict(self), "particle": list(self.particle)}
        if not self.trace_jones:
            del info["trace_jones"]  # Keep old uncut headers and resume keys.
        return info

    def valid_mean(self, index, entries):
        import numpy as np

        if index == 1 and self.kappa == 0:
            return not np.any(entries)
        return np.isfinite(entries).all() and entries[:, 0].min() > 0

    def extend(self, cmd, ka, importance):
        if self.trace_jones:
            if not 0.0 < self.trace_jones < 1.0:
                raise ValueError("relative trace Jones threshold must be in (0,1)")
            cmd[1:1] = ["--trace-cutoff-jones", str(self.trace_jones)]
        legacy = (
            not self.filename and tuple(self.particle) == DEFAULT_SHAPE.particle and not self.kappa
        )
        if importance or not legacy:
            cmd.append(str(importance))
        if legacy:
            return
        cmd.extend(["--optics", str(self.kappa), str(self.samples), "--k-eq", str(ka)])
        if self.filename:
            cmd.extend(["--particle-file", self.filename])
        else:
            cmd.extend(["--particle", *map(str, self.particle)])
        if self.joined:
            cmd.append("--rosette-joined")


DEFAULT_SHAPE = Shape()


def stream_symmetry(conf):
    """Read the stream recipe or a saved ring/matrix header, including legacy prisms."""
    return Shape(**(conf.get("optical_shape") or conf.get("shape") or {})).symmetry


def add_options(p, *, allow_trace_cutoff=False):
    if allow_trace_cutoff:
        p.add_argument(
            "--trace-cutoff-jones", dest="trace_jones", type=float, default=0.0, metavar="EPS",
            help="Experimental early path cutoff by relative squared Jones norm in surface PO. "
                 "Zero disables it. Check convergence separately. Included in stream keys.",
        )
    group = p.add_mutually_exclusive_group()
    group.add_argument(
        "--particle",
        type=float,
        nargs="+",
        metavar="VALUE",
        help="native TYPE dimensions: 1 H D (default 1 1 0.7), 2 H D, 3 H D [cap], 4 R, 10 H D angle, 12 H D 2, 999 scale",
    )
    group.add_argument(
        "--particle-file", "--pf", type=str, help="closed MBS particle file (full sphere)"
    )
    p.add_argument("--rosette-joined", action="store_true", help="join the caps of type 3")
    p.add_argument(
        "--ri",
        "--refractive-index",
        type=float,
        nargs=2,
        metavar=("N", "KAPPA"),
        default=(1.3116, 0),
        help="relative index n + i kappa, n > 0, kappa >= 0",
    )
    p.add_argument(
        "--abs-points",
        default="1",
        help="absorption samples per aperture: 1 (centroid), positive integer or all",
    )
    p.add_argument(
        "--wavelength-um",
        type=float,
        default=0.532,
        help="wavelength in medium in micrometres (default 0.532)",
    )


def shape_from_args(a):
    n, k = a.ri
    if not (
        math.isfinite(n)
        and n > 0
        and math.isfinite(k)
        and k >= 0
        and math.isfinite(a.wavelength_um)
        and a.wavelength_um > 0
    ):
        raise ValueError("require finite n > 0, kappa >= 0 and positive wavelength")
    pts = -1 if a.abs_points == "all" else int(a.abs_points)
    if a.abs_points != "all" and not 1 <= pts < 2**31:
        raise ValueError("--abs-points must be positive or all")
    f = ""
    if a.particle_file:
        path = Path(a.particle_file).resolve()
        if not path.is_file():
            raise ValueError(f"particle file not found: {path}")
        f = str(path)
        v = ()
    else:
        v = tuple(a.particle or (1, 1, 0.7))
        arity = {1: (3,), 2: (3,), 3: (3, 4), 4: (2, 4), 10: (4,), 12: (4,), 999: (2,)}
        if v[0] not in arity or len(v) not in arity[v[0]]:
            raise ValueError("unsupported particle or wrong dimensions (see --tmatrix --help)")
        v = (int(v[0]), *v[1:])
        if v[0] == 4:
            v = (4, v[-1])
        if not all(math.isfinite(x) and x > 0 for x in v[1:]):
            raise ValueError("particle dimensions must be finite and positive")
        if v[0] == 10 and v[3] >= math.degrees(math.atan(v[1] / v[2])):
            raise ValueError("cavities intersect, require angle < atan(H/D) in degrees")
        if v[0] == 12:
            if v[3] != 2:
                raise ValueError("type 12 requires exactly two components")
            v = (*v[:3], 2)
    if a.rosette_joined and (not v or v[0] != 3):
        raise ValueError("--rosette-joined requires type 3")
    trace = getattr(a, "trace_jones", 0.0)
    if not 0.0 <= trace < 1.0:
        raise ValueError("--trace-cutoff-jones must be in [0,1)")
    if trace and (getattr(a, "diffraction", "surface") not in ("surface", "surface-strict")
                  or getattr(a, "hybrid", None) is not None):
        raise ValueError("--trace-cutoff-jones needs direct surface PO or a surface stream")
    return Shape(v, f, a.rosette_joined, k, pts, getattr(a, "symmetry", "auto") == "none", trace)
