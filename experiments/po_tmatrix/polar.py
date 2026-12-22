"""Vector harmonics at zero azimuth. FP64 recurrence, selectable storage precision."""

import numpy as np


def sector_meridian(t, L, sector, parity):
    """Only the incident columns of one D6h sector, ordered by m then degree.

    The Legendre recurrence does not couple different |m|. Propagate its
    diagonal separately so that the five unused residues never need tables.
    """
    t = np.asarray(t, dtype=float)
    u, v = np.cos(t), np.sin(t)
    pole = abs(v) < 1e-12
    inv = np.divide(1.0, v, out=np.zeros_like(v), where=~pole)
    orders = np.arange(-L, L + 1)
    orders = orders[orders % 6 == sector]
    sizes = L + 1 - np.maximum(1, abs(orders))
    result = np.empty((sizes.sum(), 2, len(t)), np.complex64)
    # Keep the working arrays in order of increasing |m|. Both signs can
    # enter the recurrence at a given degree, including a single m=0.
    order = np.argsort(abs(orders))
    offsets = (sizes.cumsum() - L - 1)[order]
    m = orders[order]
    r = abs(m)
    negsign = np.where(m < 0, (-1.0) ** r, 1)
    diag = np.full(len(t), 1 / np.sqrt(4 * np.pi))
    ddiag = np.zeros_like(diag)
    prev, dprev, prev2, dprev2, y, d = np.zeros((6, len(m), len(t)))
    last = np.searchsorted(r, 1)
    prev[:last] = diag
    for ell in range(1, L + 1):
        k = np.searchsorted(r, ell, side="right")
        # m = ell-1 has a zero second coefficient. New columns start at zero.
        l = r[:last, None]
        a = np.sqrt((4.0 * ell**2 - 1) / (ell**2 - l**2))
        y[:last] = u * prev[:last]
        d[:last] = u * dprev[:last] - v * prev[:last]
        if ell > 1:
            b = np.sqrt(((ell - 1) ** 2 - l**2) / (4.0 * (ell - 1) ** 2 - 1))
            y[:last] -= b * prev2[:last]
            d[:last] -= b * dprev2[:last]
        y[:last] *= a
        d[:last] *= a
        c = -np.sqrt((2.0 * ell + 1) / (2 * ell))
        diag, ddiag = c * v * diag, c * (u * diag + v * ddiag)
        y[last:k], d[last:k] = diag, ddiag
        x = -r[:k, None] * y[:k] * inv
        if pole.any():
            one = np.ix_(r[:k] == 1, pole)
            x[one] = -u[pole] * d[:k][one]
        z = (-1j) ** ell / np.sqrt(ell * (ell + 1))
        pol = (parity - ell - m[:k]) % 2
        for p in (0, 1):
            ids = np.flatnonzero(pol == p)
            dest = offsets[ids] + ell
            sign = negsign[ids, None]
            flip = np.where(m[ids, None] < 0, -sign, sign)
            if p == 0:
                result[dest, 0] = z * flip * x[ids]
                result[dest, 1] = (-1j * z) * sign * d[ids]
            else:
                result[dest, 0] = -z * sign * d[ids]
                result[dest, 1] = (1j * z) * flip * x[ids]
        last = k
        prev2, prev, y = prev, y, prev2
        dprev2, dprev, d = dprev, d, dprev2
    return result


def meridian(t, L, *, positive_limit=None, positive_orders=None, dtype=np.complex64):
    """Full table, or just (l,m>=0,pol=0) for the folded output transform."""
    t = np.asarray(t, dtype=float)
    u, v = np.cos(t), np.sin(t)
    pole = abs(v) < 1e-12
    inv = np.divide(1.0, v, out=np.zeros_like(v), where=~pole)
    prev = np.full((1, len(t)), 1 / np.sqrt(4 * np.pi))
    dprev = np.zeros_like(prev)
    prev2, dprev2 = np.zeros_like(prev), np.zeros_like(prev)
    if positive_orders is not None:
        orders = np.asarray(positive_orders)
        if (
            positive_limit is None
            or orders.ndim != 1
            or orders.size == 0
            or orders[0] < 0
            or orders[-1] > positive_limit
            or np.any(np.diff(orders) <= 0)
        ):
            raise ValueError("invalid subset of nonnegative azimuthal orders")
        result = np.empty((L + 1, len(orders), 2, len(t)), dtype)
    elif positive_limit is None:
        result = np.empty((2 * L * (L + 2), 2, len(t)), dtype)
    else:
        result = np.empty((L + 1, positive_limit + 1, 2, len(t)), dtype)
    for ell in range(1, L + 1):
        m = np.arange(ell)[:, None]
        a = np.sqrt((4.0 * ell**2 - 1) / (ell**2 - m**2))
        y = np.empty((ell + 1, len(t)))
        d = np.empty_like(y)
        y[:-1] = u * prev
        d[:-1] = u * dprev - v * prev
        if ell > 1:
            b = np.sqrt(((ell - 1) ** 2 - m[:-1] ** 2) / (4.0 * (ell - 1) ** 2 - 1))
            y[:-2] -= b * prev2
            d[:-2] -= b * dprev2
        y[:-1] *= a
        d[:-1] *= a
        c = -np.sqrt((2.0 * ell + 1) / (2 * ell))
        y[-1] = c * v * prev[-1]
        d[-1] = c * (u * prev[-1] + v * dprev[-1])
        prev2, dprev2 = prev, dprev
        prev, dprev = y, d
        x = -np.arange(ell + 1)[:, None] * y * inv
        if pole.any():
            x[1, pole] = -u[pole] * d[1, pole]
        z = (-1j) ** ell / np.sqrt(ell * (ell + 1))
        if positive_limit is not None:
            if positive_orders is None:
                stop = min(ell, positive_limit) + 1
                selection = slice(stop)
            else:
                stop = np.searchsorted(orders, ell, side="right")
                selection = orders[:stop]
            result[ell, :stop, 0] = z * x[selection]
            result[ell, :stop, 1] = (-1j * z) * d[selection]
            continue
        block = result[2 * (ell**2 - 1) : 2 * ell * (ell + 2)].reshape(2 * ell + 1, 2, 2, len(t))
        pos = block[ell:]
        pos[:, 0, 0] = z * x
        pos[:, 0, 1] = (-1j * z) * d
        pos[:, 1, 0] = -z * d
        pos[:, 1, 1] = (1j * z) * x
        neg = block[:ell]
        neg[:] = pos[:0:-1]
        neg[ell % 2 :: 2, 0, 0] *= -1
        neg[ell % 2 :: 2, 1, 1] *= -1
        neg[1 - ell % 2 :: 2, 0, 1] *= -1
        neg[1 - ell % 2 :: 2, 1, 0] *= -1
    return result.transpose(2, 1, 0) if positive_limit is None else result
