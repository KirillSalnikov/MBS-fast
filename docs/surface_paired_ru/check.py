#!/usr/bin/env python3
"""Compare orientation-averaged MBS-fast CSVs on identical angles.

Optional six-element references use M21=M12 and M43=-M34. Use only a
reference with the same geometry, wavelength, cross-section units and axes.
"""

import argparse
from pathlib import Path
import numpy as np

KEYS = ("M11", "M12", "M21", "M22", "M33", "M34", "M43", "M44")


def read(path, *, symmetric=False):
    a = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8-sig"))
    names = set(a.dtype.names or ())
    key = next((k for k in ("theta_deg", "angle", "theta") if k in names), None)
    if not key:
        raise ValueError(f"{path} requires theta_deg, angle or theta in degrees")
    t = np.asarray(a[key], float)
    if not np.isfinite(t).all() or len(t) < 3 or (np.diff(t) <= 0).any():
        raise ValueError(f"{path} requires a strictly increasing angular grid")
    if abs(t[0]) > 1e-8 or abs(t[-1] - 180) > 1e-8:
        raise ValueError(f"{path} must cover 0 to 180 degrees")
    missing = set(KEYS) - names
    if missing and not (symmetric and missing == {"M21", "M43"}):
        raise ValueError(f"{path} has missing entries {sorted(missing)}")
    values = {k: a[k] for k in KEYS if k in names}
    if missing:
        values.update(M21=a["M12"], M43=-a["M34"])
    m = np.stack([values[k] for k in KEYS], axis=1)
    if not np.isfinite(m).all() or np.min(m[:, 0]) <= 0:
        raise ValueError(f"{path} requires finite entries and strictly positive M11")
    return t, m


def select(ref_t, ref, t):
    ix = np.searchsorted(ref_t, t - 1e-8)
    if (ix >= len(ref_t)).any() or np.max(abs(ref_t[ix] - t)) > 1.0e-8:
        raise ValueError("the reference grid must contain every comparison angle")
    return ref[ix]


def weights(t):
    x = np.deg2rad(t)
    h = np.diff(x) / 2
    w = (np.r_[0, h] + np.r_[h, 0]) * np.sin(x)
    w[(np.abs(t) < 1.0e-8) | (np.abs(t - 180) < 1.0e-8)] = 0
    return w


def diagnostics(t, m, ref):
    a, b = m[-1, [0, 3]]
    if a + b <= 0:
        raise ValueError("LDR is undefined at this backscattering intensity")
    s = dict(M11_0=m[0, 0], M11_180=a, LDR=(a - b) / (a + b))
    if ref is None:
        return s
    mask = t >= 175 - 1.0e-8
    if mask.sum() < 3 or abs(t[mask][0] - 175) > 1.0e-8:
        raise ValueError("cone integration needs 175 deg and at least one interior point")
    d = m - ref
    w = weights(t)
    wc = weights(t[mask])
    norm = np.linalg.norm
    s["back_pct"] = 100 * d[-1, 0] / ref[-1, 0]
    s["cone_pct"] = 100 * (wc @ abs(d[mask, 0])) / (wc @ ref[mask, 0])
    s["I11_pct"] = 100 * (w @ abs(d[:, 0])) / (w @ ref[:, 0])
    s["E8_pct"] = 100 * (w @ norm(d, axis=1)) / (w @ norm(ref, axis=1))
    for k, err in zip(KEYS, 100 * (w @ abs(d)) / (w @ ref[:, 0])):
        s[k + "_integral_pct"] = err
    return s


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("paired", type=Path)
    parser.add_argument("--reference", type=Path)
    a = parser.parse_args()
    try:
        t, base = read(a.baseline)
        other_t, paired = read(a.paired)
        if len(t) != len(other_t) or np.max(abs(t - other_t)) > 1.0e-8:
            raise ValueError("both MBS files must use the same angular grid")
        ref = select(*read(a.reference, symmetric=True), t) if a.reference else None
        before = diagnostics(t, base, ref)
        after = diagnostics(t, paired, ref)
        target = diagnostics(t, ref, None) if ref is not None else {}
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print("metric,baseline,paired,reference")
    for key in before:
        goal = format(target[key], ".10g") if key in target else ""
        print(f"{key},{before[key]:.10g},{after[key]:.10g},{goal}")


if __name__ == "__main__":
    main()
