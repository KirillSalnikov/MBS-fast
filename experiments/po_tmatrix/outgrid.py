"""Aperture bound for optional thinning of the outgoing grid of a hexagonal column."""

from math import ceil, pi, sqrt, tan, radians
import numpy as np
from scipy.special import roots_legendre
from scipy.fft import fft, next_fast_len
from fields import detectors


def _cutoff(z, eps):
    """First omitted degree of exp(i z cos(t)) for absolute scalar tail eps."""
    # For q >= 0 and h > 0, the sum of absolute Fourier coefficients
    # with |j| >= q is <= 2 exp(z sinh(h) - q h) / (1 - exp(-h)).
    # Minimizing over a finite grid gives a conservative upper bound.
    h = np.geomspace(0.04, 8, 160)
    c = np.log(2 / (eps * -np.expm1(-h)))
    return np.ceil(((np.asarray(z)[..., None] * np.sinh(h) + c) / h).min(axis=-1)).astype(int)


def radii(ka, shape, aspect, volume):
    # k times the support radii of the material sources. For the default
    # projected shadow, the projection (r + mirror(r))/2 can extend further
    # transversely than the particle, though never beyond its bounding sphere.
    if shape.kind == 1:
        mu = 0.0
        ratio = shape.aspect if tuple(shape.particle) != (1, 1, 0.7) else aspect
    elif shape.kind == 10:
        _, height, diameter, angle = shape.particle
        ratio = 2 * height / (sqrt(3) * diameter)
        mu = diameter * tan(radians(angle)) / height
        if not 0 <= mu <= 1:
            raise ValueError("ambiguous cavity support")
    else:
        raise ValueError("the geometry bound covers only hexagonal columns")
    width = ka * (8 * pi / (3 * sqrt(3) * ratio * (1 - mu / 3))) ** (1 / 3)
    r = width / sqrt(3)
    ball = np.hypot(r, width * ratio * 0.5)
    return ball, r if volume else (r + ball) * 0.5


def plan(ka, nout, L, shape, aspect, volume, eps):
    if not (1e-14 <= eps <= 0.01):
        raise ValueError("require 1e-14 <= outgoing epsilon <= 0.01")
    kball, kr = radii(ka, shape, aspect, volume)
    # A Cartesian vector spherical harmonic is a polynomial of degree at
    # most L+1 restricted to the sphere. The Chebyshev cutoff contributes
    # q-1 further degrees. GL integrates up through degree 2*N - 1.
    n = min(nout, int((L + int(_cutoff(kball, eps)) + 2) // 2))
    mu, wt = roots_legendre(n)
    theta = np.arccos(mu)
    # A transverse observation basis shifts the Fourier index by at most 1.
    # Require the nearest alias of every |m| <= L to lie past q-1+1.
    required = L + 1 + _cutoff(kr * np.sin(theta), eps)
    widths = np.array([min(2 * nout, 8 * next_fast_len(ceil(int(w) / 8))) for w in required])
    perm = np.argsort(widths, kind="stable")
    sizes, counts = np.unique(widths, return_counts=True)
    rings = [(int(m), int(c)) for m, c in zip(sizes, counts)]
    theta = theta[perm]
    weights = wt[perm] * (2 * pi / widths[perm])
    return theta, weights, rings


def outgoing(ka, nout, L, shape, aspect, volume, eps):
    theta, weights, rings = plan(ka, nout, L, shape, aspect, volume, eps)
    grids = []
    start = 0
    for m, c in rings:
        grids.append(detectors(theta[start : start + c, None], np.arange(m) * (2 * pi / m)))
        start += c
    grid = np.concatenate(grids)
    info = dict(
        outgoing_epsilon=float(eps),
        outgoing_rings=rings,
        outgoing_polar=len(theta),
        detectors=len(grid),
        detector_fraction=len(grid) / (2 * nout**2),
    )
    return theta, weights, grid, rings, info


def contract(j, rings, left, out, offset):
    n = len(j)
    count = sum(c for m, c in rings)
    zs = []
    first = start = 0
    for m, c in rings:
        f = fft(j[:, start : start + m * c].reshape(n, c, m, 2, 2), axis=2)
        zs.append((first, first + c, m, f))
        start += m * c
        first += c
    buf = np.empty((count, 2, n, 2), complex)
    for az, ids, op in left:
        for i, k, m, z in zs:
            buf[i:k] = z[:, :, az % m].transpose(1, 2, 0, 3)
        out[ids, 2 * offset : 2 * (offset + n)] = op @ buf.reshape(2 * count, 2 * n)
