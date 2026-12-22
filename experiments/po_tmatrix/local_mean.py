"""Experimental angular postprocessing for the D6h lossless PO mean.

Only Mueller curves are combined. No claim is made about a T-matrix for the
result, or about energy conservation for individual incident modes.
"""
import numpy as np
from scipy.fft import dct
from scipy.special import spherical_jn


def fine_mean(ms, blocks, wavelength, lout):
    """Sample the polynomial in cos(theta) and evaluate it on a 0.1 degree grid.

    The D6h orientation mean uses d^j_{0,0}, d^j_{0,2}, d^j_{2,+/-2}.
    All are polynomials of degree <= 2*Lout. A DCT-I includes both poles.
    """
    from so3 import angular_mean

    intervals = 180 * max(1, (2 * lout + 179) // 180)
    if intervals > 1800:
        raise ValueError("the 0.1 degree grid cannot resolve this Lout")
    angles = np.linspace(0, 180, intervals + 1)
    mean = angular_mean(ms, blocks, angles, wavelength, coefficient_bytes=512 << 20)
    if intervals == 1800:
        return mean
    coeff = dct(mean, type=1, axis=0) / (2 * intervals)
    coeff[-1] *= 0.5  # old endpoint becomes an interior cosine after padding
    return dct(coeff, type=1, axis=0, n=1801)


def _validate(ka, raw, projected):
    if not np.isfinite(ka) or ka <= 0:
        raise ValueError("positive volume-equivalent ka required")
    a, b = np.asarray(raw, dtype=float), np.asarray(projected, dtype=float)
    if a.ndim != 2 or a.shape[1] != 8 or a.shape != b.shape or len(a) < 3:
        raise ValueError("expected two equal arrays of eight Mueller elements")
    for x in (a, b):
        if not np.isfinite(x).all() or np.any(x[:, 0] <= 0):
            raise ValueError("local mean requires finite inputs and strictly positive M11")
    return a, b


def _form(ka, t):
    q = 2 * ka * np.cos(t / 2)
    q[-1] = 0
    form = np.ones_like(t)
    use = q > 1.e-7
    form[use] = np.minimum(1, (3 * spherical_jn(1, q[use]) / q[use]) ** 2)
    return form


def local_curves(ka, raw, projected):
    """Return local and positive-deficit profiles on a uniform grid [0, pi]."""
    a, b = _validate(ka, raw, projected)
    t = np.linspace(0, np.pi, len(a))
    w = np.sin(t)
    w[[0, -1]] = 0
    form = _form(ka, t)
    local = a * (1 - form[:, None]) + b * form[:, None]
    # Allocate only a positive shortfall. Scaling the raw Mueller matrix at
    # every angle preserves the polarization ratios of the added component.
    weight = (1 - form) * np.cos(t / 2) ** 2 * abs(b[:, 0] - a[:, 0])
    target = float(w @ b[:, 0])
    deficit = max(0., target - float(w @ local[:, 0]))
    mass = float(w @ weight)
    if deficit > 0 and mass <= 0:
        raise ArithmeticError("cannot distribute a positive power shortfall")
    amplitude = deficit / mass if deficit else 0.
    extra = a * (amplitude * weight / a[:, 0])[:, None]
    combined = local + extra
    if not np.isfinite(combined).all():
        raise ArithmeticError("nonfinite local mean")
    stats = dict(
        added_fraction_of_target=deficit / target,
        residual_fraction_of_target=float(w @ combined[:, 0]) / target - 1,
        amplitude=amplitude,
    )
    return local, combined, stats


def vector_curve(ka, combined, projected):
    """Recombine mean polarization ratios without changing the local intensity.

    Columns follow run.NAMES. For a reciprocal mirror-symmetric ensemble,
    M12=M21 and M34=-M43. The two 2x2 Jones covariance blocks must be
    positive semidefinite. This is a constraint on the angular mean only.
    """
    a, b = _validate(ka, combined, projected)
    t = np.linspace(0, np.pi, len(a))
    back = _form(ka, t)
    # Fill the residual in the circular term near pi, with the upper
    # bounds given by the two covariance blocks of the projected mean.
    i = b[:, 0]
    fb = (b[:, 1] + b[:, 2]) * .5
    mb = (b[:, 5] - b[:, 6]) * .5
    p = i - b[:, 3] + b[:, 4] - b[:, 7]
    cap = np.sqrt(np.maximum(0., (i + b[:, 3])**2 - 4 * (fb**2 + mb**2)))
    inc = np.maximum(0., np.minimum(np.minimum(p, back * p[-1]), cap - b[:, 4] - b[:, 7]))
    v = np.clip((b[:, 7] + inc) / i, -1., 1.)
    j = np.clip(b[:, 3] / i, -1., 1.)
    j[-1] = max(0., j[-1])
    v[-1] = 1 - 2 * j[-1]
    v[0] = max(v[0], 2 * j[0] - 1)

    f = (a[:, 1] + a[:, 2]) * .5 / a[:, 0]
    m = (a[:, 5] - a[:, 6]) * .5 / a[:, 0]
    f[[0, -1]] = m[[0, -1]] = 0
    u = a[:, 4] / a[:, 0]
    u += (j[0] - u[0]) * back[::-1] + (-j[-1] - u[-1]) * back
    u[0], u[-1] = j[0], -j[-1]

    # (u+v)^2 + 4*(f^2+m^2) <= (1+j)^2 and |u-v| <= 1-j.
    # Only reduce (f,m) when no choice of u satisfies both inequalities.
    amp = 2 * np.hypot(f, m)
    limit = np.sqrt(np.maximum(0., (1+j)**2 - np.maximum(2*abs(v) - (1-j), 0.)**2))
    scale = np.minimum(1., limit / np.maximum(amp, 1.e-30))
    f *= scale
    m *= scale
    room = np.sqrt(np.maximum(0., (1+j)**2 - (amp * scale)**2))
    lo = np.maximum(-v - room, v - (1-j))
    hi = np.minimum(-v + room, v + (1-j))
    if np.any(lo > hi + 1.e-7):
        raise ArithmeticError("incompatible polarization constraints")
    u = np.clip(u, lo, hi)
    result = np.column_stack((np.ones_like(i), f, f, j, u, m, -m, v)) * a[:, :1]
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite vector mean")
    return result
