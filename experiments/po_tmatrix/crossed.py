"""Experimental crossed contribution to an averaged coherent Mueller matrix.

The iid diffuse-residual hypothesis is additional physics, not a consequence
of reciprocity. Inputs use MBS Stokes signs and absolute, unnormalised entries
[11,12,21,22,33,34,43,44]. This does NOT calculate a new complex T matrix.
"""

import numpy as np


def min_eigenvalue(m):
    """Minimum eigenvalue of <vec(J) vec(J)^H> for a mirror-symmetric ensemble."""
    a, b, c, d, e, f, g, h = np.moveaxis(m, -1, 0)
    # The {11,22} and {12,21} Jones covariance blocks are independent.
    co = a + d - np.hypot(b + c, np.hypot(e + h, f - g))
    cross = a - d - np.hypot(c - b, np.hypot(e - h, f + g))
    return 0.5 * np.minimum(co, cross)


def paired_positions(faces, power=16, seed=71193, *, volume=False):
    """Sobol pairs on a polygonal boundary or inside a star-shaped solid.

    Each polygon is convex and planar. In volume mode r=0 must be in the
    kernel. Points may be in any length units, identical to the wavelength.
    """
    from scipy.stats import qmc

    triangles = []
    for p in faces:
        p = np.asarray(p, float)
        if p.ndim != 2 or p.shape[1] != 3 or len(p) < 3 or not np.isfinite(p).all():
            raise ValueError("invalid polygon")
        triangles.extend((p[0], p[j], p[j + 1]) for j in range(1, len(p) - 1))
    if not triangles or not 8 <= power <= 21:
        raise ValueError("empty surface or invalid Sobol sample power")
    a, b, c = np.transpose(np.asarray(triangles), (1, 0, 2))
    n = np.cross(b - a, c - a)
    weight = abs(np.einsum("ij,ij->i", a, n)) if volume else np.linalg.norm(n, axis=1)
    if not np.isfinite(weight.sum()) or weight.sum() <= 0:
        raise ValueError("zero total area or volume")
    cdf = np.cumsum(weight)
    cdf /= cdf[-1]
    dim = 4 if volume else 3
    points = qmc.Sobol(2 * dim, scramble=True, seed=seed).random_base2(power)

    def point(v):
        i = np.searchsorted(cdf, v[:, 0], side="right")
        u = np.sqrt(v[:, 1:2])
        w = v[:, 2:3]
        p = (1 - u) * a[i] + u * ((1 - w) * b[i] + w * c[i])
        return p * np.cbrt(v[:, 3:4]) if volume else p

    return np.linalg.norm(point(points[:, :dim]) - point(points[:, dim:]), axis=1)


def profile(theta, wavelength, distances, *, bins=32768):
    """Orientation-averaged |form factor|^2 via the isotropic Debye kernel.

    For fixed separation r, <cos(q.r)> = sinc(qr). Linear mass deposition
    on a distance grid bounds interpolation error by (q * dr)^2/24, since
    sinc(x) = integral_0^1 cos(tx) dt. Clipping only removes quadrature noise.
    """
    if wavelength <= 0 or not np.isfinite(wavelength):
        raise ValueError("positive wavelength required")
    r = np.asarray(distances, float)
    if r.ndim != 1 or not len(r) or not np.isfinite(r).all() or r.min() < 0:
        raise ValueError("invalid distances")
    q = 4 * np.pi / wavelength * np.sin(0.5 * np.deg2rad(180 - np.asarray(theta, float)))
    if not r.max():
        return np.ones_like(q)
    grid = np.linspace(0, r.max(), bins + 1)
    x = r / r.max() * bins
    j = np.minimum(x.astype(int), bins - 1)
    w = np.bincount(j, 1 - (x - j), minlength=bins + 1) + np.bincount(
        j + 1, x - j, minlength=bins + 1
    )
    use = w > 0
    w, grid = w[use] / w.sum(), grid[use] / np.pi
    result = np.empty_like(q)
    for k in range(0, len(q), 32):
        sl = slice(k, k + 32)
        result[sl] = np.sinc(q[sl, None] * grid) @ w
    return np.clip(result, 0, 1)


def angular_weights(theta):
    """Piecewise-constant solid-angle bins, including the two half bins."""
    e = np.deg2rad(np.r_[0.0, 0.5 * (theta[1:] + theta[:-1]), 180.0])
    return np.cos(e[:-1]) - np.cos(e[1:])


def apply(theta, m, kernel, *, weights=None, preserve=True):
    """Add the isotropic crossed covariance without using a reference solution.

    The default preserves the supplied integrated scattering power. This
    cannot enforce the optical theorem on incident fields not available here.
    """
    theta, m, k = (np.asarray(z, dtype=float) for z in (theta, m, kernel))
    if (
        theta.ndim != 1
        or len(theta) < 2
        or theta[0] != 0
        or theta[-1] != 180
        or not np.isfinite(theta).all()
        or not (np.diff(theta) > 0).all()
        or m.shape != (len(theta), 8)
        or not np.isfinite(m).all()
        or (m[:, 0] <= 0).any()
    ):
        raise ValueError("expected absolute mirror-averaged data with theta from 0 to 180 deg")
    if (
        k.shape != theta.shape
        or not np.isfinite(k).all()
        or np.any((k < 0) | (k > 1))
        or abs(k[-1] - 1) > 1.0e-10
    ):
        raise ValueError("the profile must lie in [0,1] and end at one")
    w = angular_weights(theta) if weights is None else np.asarray(weights, float)
    if w.shape != theta.shape or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
        raise ValueError("invalid integration weights")
    eig = min_eigenvalue(m)
    if (eig / m[:, 0]).min() < -1e-6:
        raise ValueError("input Jones covariance is not positive semidefinite")
    # J is in parallel axes at the pole. <|J12-J21|²>/4 is the power in
    # the prohibited channel. Its covariance eigenvalue is twice that power.
    s2 = 0.5 * (m[-1, 0] - 2 * m[-1, 3] - m[-1, 7])
    gain = k * np.minimum(max(0.0, s2), np.maximum(eig, 0.0))
    out = m.copy()
    out[:, [0, 3, 4, 7]] += gain[:, None] * [1.0, 1.0, -1.0, 1.0]
    # The scattering plane at theta=0 is arbitrary. Average over this basis.
    out[0, 3:5] = m[0, 3:5]
    excess = float(w @ gain / (w @ m[:, 0]))
    scale = 1 / (1 + excess) if preserve else 1.0
    out *= scale
    if (min_eigenvalue(out) / out[:, 0]).min() < -1.01e-6:
        raise ArithmeticError("Jones covariance lost positivity")
    return out, dict(
        unresolved_variance=float(s2),
        pole_increment=float(gain[-1]),
        gross_excess=excess,
        scale=scale,
        integrated_change=float(w @ out[:, 0] / (w @ m[:, 0]) - 1.0),
    )


def native_faces(ka, shape, index, wavelength):
    """Use exactly the vertices seen by the native tracer."""
    import subprocess
    from fields import _command

    if shape.kind not in (1, 2, 4, 10) or shape.kappa:
        raise ValueError("the crossed experiment supports transparent types 1, 2, 4, 10")
    cmd = _command(ka, 1, index, wavelength, 0.0, shape=shape)
    cmd.insert(1, "--facets")
    lines = subprocess.check_output(cmd, text=True).splitlines()
    number, volume = map(float, lines[0].split())
    expected = 4 * np.pi / 3 * (ka * wavelength / (2 * np.pi)) ** 3
    if number != len(lines) - 1 or not np.isclose(volume, expected, rtol=1e-8, atol=0.0):
        raise ValueError("inconsistent native geometry or volume")
    result = []
    for line in lines[1:]:
        data = np.fromstring(line, sep=" ")
        if len(data) != 1 + 3 * int(data[0]):
            raise ValueError("invalid native facet")
        result.append(data[1:].reshape(-1, 3))
    return result


CODES = ("M11", "M12", "M21", "M22", "M33", "M34", "M43", "M44")


def read_mean(path, ka, shape, index, wavelength):
    """Read absolute coherent MBS data. Keep all eight independent entries."""
    import json

    with path.open() as stream:
        header = stream.readline().strip()
    delim = "," if "," in header else None
    cols = header.split(delim)
    if cols[0] not in ("ScAngle", "theta_deg") or not set(CODES).issubset(cols):
        raise ValueError("expected MBS mueller_fullauto.dat or eight-entry mueller.csv")
    raw = np.loadtxt(path, skiprows=1, delimiter=delim, ndmin=2)
    if raw.shape[1] != len(cols) or not np.isfinite(raw).all():
        raise ValueError("invalid table of Mueller elements")
    for name in ("M13", "M14", "M23", "M24", "M31", "M32", "M41", "M42"):
        if name in cols and np.any(
            abs(raw[:, cols.index(name)]) > 1e-6 * raw[:, cols.index("M11")]
        ):
            raise ValueError("mirror-odd entries are nonzero")
    if delim is None:
        info = path.with_name("fullauto_parameters.json")
        if not info.exists() or json.loads(info.read_text()).get("coherent") is not True:
            raise ValueError("need fullauto_parameters.json confirming a coherent calculation")
    else:
        info = path.with_name("run.json")
        if not info.is_file():
            raise ValueError("missing run.json for T-matrix calculation")
        conf = json.loads(info.read_text())
        if conf.get("diffraction", "surface") not in ("surface", "surface-strict"):
            raise ValueError("apply to the uncorrected surface result only")
        args = conf.get("shape", {})
        if (
            tuple(args.get("particle", ())) != tuple(shape.particle)
            or args.get("kappa", 0)
            or not np.allclose(
                [conf["ka"], conf["wavelength_um"], conf["index"]],
                [ka, wavelength, index],
                rtol=1e-11,
                atol=0,
            )
        ):
            raise ValueError("optics or particle does not match run.json")
    weights = raw[:, cols.index("2pi*dcos")] if "2pi*dcos" in cols else None
    return raw[:, 0], raw[:, [cols.index(s) for s in CODES]], weights


def main():
    import argparse
    import json
    from pathlib import Path
    from optics import add_options, shape_from_args

    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    add_options(p)
    p.add_argument("--ka", type=float, required=True, help="volume-equivalent size k*a")
    p.add_argument("--input", type=Path, required=True, help="raw fullauto DAT or T mean CSV")
    p.add_argument("--output", type=Path, required=True, help="new output directory")
    p.add_argument("--power", type=int, default=18, help="Sobol boundary point pairs as 2^power")
    a = p.parse_args()
    if not np.isfinite(a.ka) or a.ka <= 0 or a.output.exists():
        p.error("positive size and a new output directory required")
    try:
        shape = shape_from_args(a)
        if shape.kind not in (1, 2, 4, 10) or shape.kappa:
            raise ValueError("supply the same transparent particle as in the source calculation")
        th, m, w = read_mean(a.input, a.ka, shape, a.ri[0], a.wavelength_um)
        faces = native_faces(a.ka, shape, a.ri[0], a.wavelength_um)
        distances = paired_positions(faces, power=a.power)
        k = profile(th, a.wavelength_um, distances)
        out, log = apply(th, m, k, weights=w)
    except (OSError, ValueError, KeyError) as err:
        p.error(str(err))
    log.update(
        ka=a.ka,
        model="iid-crossed-surface",
        particle=shape.info(),
        assumed_index=a.ri[0],
        wavelength_um=a.wavelength_um,
        angular_bins=len(th),
        boundary_pairs=len(distances),
        source=str(a.input),
        back_before=float(m[-1, 0]),
        back_after=float(out[-1, 0]),
        note="Hypothesis for mirror-averaged intensities, not a complex T-matrix.",
    )
    a.output.mkdir(parents=True, exist_ok=False)
    np.savetxt(
        a.output / "mueller_crossed.csv",
        np.column_stack((th, out)),
        delimiter=",",
        comments="",
        header="theta_deg," + ",".join(CODES),
    )
    np.savetxt(
        a.output / "profile.csv",
        np.column_stack((th, k, out[:, 0] - m[:, 0])),
        delimiter=",",
        comments="",
        header="theta_deg,profile,change_M11",
    )
    (a.output / "crossed.json").write_text(json.dumps(log, indent=2, allow_nan=False) + "\n")
    print(json.dumps(log, indent=2))


if __name__ == "__main__":
    main()
