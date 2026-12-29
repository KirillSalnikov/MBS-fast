"""Resolve a saved PO T matrix in momentum transfer q and rotation about q.

Only the rotation about q is integrated here. Uniformly averaging its result
over q directions would give the isotropic orientation mean at fixed theta.
For a full isotropic average use the ordinary SO(3) averaging code instead.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from optics import layout
from polar import meridian
from project import groups, load, modes
from so3 import mueller


def frame(q, p=None):
    """Right-handed axes (p, q x p, q). Only the direction of q is used."""
    q = np.array(q, float)
    if q.shape != (3,) or not np.isfinite(q).all() or not np.any(q):
        raise ValueError("q must be a nonzero finite vector")
    q /= abs(q).max()
    q /= np.linalg.norm(q)
    if p is None:
        p = np.eye(3)[np.argmin(abs(q))]
    p = np.array(p, float)
    if p.shape != (3,) or not np.isfinite(p).all() or not np.any(p):
        raise ValueError("p must have three finite coordinates")
    p /= abs(p).max()
    p -= (p @ q) * q
    if np.linalg.norm(p) < 1e-12:
        raise ValueError("p must have a nonzero projection perpendicular to q")
    p /= np.linalg.norm(p)
    return np.array([p, np.cross(q, p), q])


def rays(axes, theta, spin, side):
    """Rows are two co-rotating polarization vectors and the propagation direction."""
    p, e, q = axes
    t = np.radians(theta / 2)
    a, b = (0., float(side)) if theta == 180 else (np.cos(t), side * np.sin(t))
    spin = np.asarray(spin).reshape(-1, 1)
    r = np.cos(spin) * p + np.sin(spin) * e
    return np.stack((b*r - a*q, np.cross(q, r), a*r + b*q), axis=1)


def angular_basis(ms, triads):
    """Project the spherical basis onto the transverse axes of each pair."""
    x, y, z = triads[:, 2].T
    phi = np.arctan2(y, x)
    t = np.arctan2(np.hypot(x, y), z)
    c, s = np.cos(phi), np.sin(phi)
    local = np.stack((np.c_[z*c, z*s, -np.sin(t)], np.c_[-s, c, 0*z]), axis=1)
    mer = meridian(t, int(ms[0, -1]), dtype=np.complex128)
    # Rotate first. The same phase multiplies both components.
    tmp = (triads[:, :2] @ local.transpose(0, 2, 1)) @ mer
    ell = int(ms[0, -1])
    phase = np.exp(1j * np.arange(-ell, ell + 1)[:, None] * phi)
    out = np.ascontiguousarray(tmp.transpose(2, 0, 1))
    out *= phase[ms[1] + ell, :, None]
    return out.reshape(len(out), -1)


def bandwidth(ms, theta, side, tail):
    """Choose roll order from the sum of omitted wave norms, in q coordinates."""
    L = int(ms[0, -1])
    t = np.pi/2 - side*np.radians(theta/2)
    mer = meridian(np.array([t]), L, dtype=np.complex128)[0]
    norms = np.sqrt(np.bincount(ms[1] + L, (abs(mer)**2).sum(axis=0)))
    total = np.linalg.norm(norms)
    if tail == 0:
        return L, total, 0.
    paired = norms[L+1:] + norms[:L][::-1]
    rest = np.r_[np.cumsum(paired[::-1])[::-1], 0.]
    m = int(np.flatnonzero(rest <= tail*total)[0])
    # On a uniform grid the error includes both omitted and aliased coefficients.
    return m, total, 2*rest[m]


def stokes(jones, mean=False):
    """Use MBS-fast's Stokes convention, keeping all 16 elements."""
    flat = jones.reshape(-1, 4)
    if mean:
        cov = (flat.T @ flat.conj())[None, :, :]
    else:
        cov = flat[:, :, None] * flat.conj()[:, None, :]
    return mueller(cov, mirror=False).reshape(-1, 4, 4)


def synthesize(coeff, spin):
    """Reconstruct any array of roll angles in radians."""
    m = len(coeff)//2
    phases = np.exp(1j*np.outer(spin, np.arange(-m, m+1)))
    return (phases @ coeff.reshape(-1, 4)).reshape(-1, 2, 2)


def backscatter_spectrum(j):
    """Fixed rays at 180 degrees. Only the transverse frames rotate.

    With opposite propagation directions both basis changes act as
    R(-psi) on J. This leaves only frequency 0 and the two orders +/-2.
    """
    ident = np.eye(2)
    half = .5 * np.array([[0, -1j], [1j, 0]])
    pos, neg = .5*ident + half, .5*ident - half
    coeff = np.zeros((5, 2, 2), complex)
    coeff[0] = neg @ j @ neg
    coeff[2] = neg @ j @ pos + pos @ j @ neg
    coeff[4] = pos @ j @ pos
    return coeff


def mean_error_pct(coeff, error):
    """Truncation upper bound for every mean Mueller entry relative to mean M11.

    Exact arithmetic, fixed input T. Uses Parseval and the triangle inequality.
    This does not estimate errors in the original matrix or roundoff.
    """
    s = np.linalg.norm(coeff)
    if error == 0:
        return 0.
    if s <= error:
        return np.inf
    return 100 * error * (2*s + error) / (s - error)**2


class Transfer:
    """Use stored sectors directly. Do not materialize reflected T blocks."""

    def __init__(self, ms, blocks, wavelength):
        if not np.isfinite(wavelength) or wavelength <= 0:
            raise ValueError("positive wavelength required")
        self.sym = layout(blocks)
        self.wavelength = wavelength
        if ms.ndim != 2 or not ms.shape[1] or not np.array_equal(ms, modes(int(ms[0, -1]))):
            raise ValueError("expected canonical spherical modes")
        self.inputs = ms
        self.sectors = []
        norm2 = 0.
        nrow = 0
        for s, h, ids in groups(ms, self.sym):
            if s >= 4:
                continue
            block = blocks[s, h]
            if block.ndim != 2 or block.shape[1] != len(ids) or block.shape[0] > len(ids):
                raise ValueError("invalid T block dimensions")
            partners = [(ids, None)]
            if s in (1, 2):
                partners.append((ids - 4*ms[1, ids], 1 - 2*ms[2, ids]))
            nrow += len(partners)*len(block)
            # Work in panels to avoid a whole extra copy of a large matrix.
            for j in range(0, len(block), 128):
                slab = np.asarray(block[j:j+128], dtype=np.complex128)
                norm2 += len(partners)*np.vdot(slab, slab).real
            self.sectors.append((block, partners))
        self.outputs = ms[:, :nrow]
        if not nrow or nrow != 2 * self.outputs[0, -1] * (self.outputs[0, -1]+2):
            raise ValueError("incomplete outgoing degree")
        for b, partners in self.sectors:
            if len(b) != (partners[0][0] < nrow).sum():
                raise ValueError("inconsistent angular orders across sectors")
        if not np.isfinite(norm2):
            raise ValueError("nonfinite T matrix")
        self.scale = 2*wavelength*np.sqrt(norm2)

    def product(self, axes, theta, incoming, outgoing, *, paired=False):
        """Jones evaluations on a Cartesian product or on corresponding pairs."""
        if paired and len(incoming) != len(outgoing):
            raise ValueError("unequal paired direction counts")
        wi = angular_basis(self.inputs, rays(axes, theta, incoming, -1))
        np.conjugate(wi, out=wi)
        wo = angular_basis(self.outputs, rays(axes, theta, outgoing, 1))
        shape = (len(incoming), 2, 2) if paired else (2*len(outgoing), 2*len(incoming))
        response = np.zeros(shape, complex)
        for block, partners in self.sectors:
            if not len(block):
                continue
            for ids, sign in partners:
                inc = wi[ids]
                out = wo[ids[:len(block)]]
                if sign is not None:
                    inc *= sign[:, None]
                    out *= sign[:len(block), None]
                y = block @ inc
                if paired:
                    response += np.einsum("arp,arq->rpq", out.reshape(len(y), -1, 2),
                                          y.reshape(len(y), -1, 2))
                else:
                    response += out.T @ y
        return (-2j*self.wavelength) * response

    def spectrum(self, axes, theta, tail=0.):
        """Bilinear extension to independent input/output rolls, then a 2D FFT."""
        if not 0 <= theta <= 180 or not 0 <= tail < 1:
            raise ValueError("theta must be in [0,180] degrees and tail in [0,1)")
        if theta == 180:
            x = np.zeros(1)
            j = self.product(axes, theta, x, x, paired=True)[0]
            return backscatter_spectrum(j), 1, 1, 0.
        mi, bi, ei = bandwidth(self.inputs, theta, -1, tail)
        mo, bo, eo = bandwidth(self.outputs, theta, 1, tail)
        ni, no = 2*mi+1, 2*mo+1
        left = np.arange(no) * (2*np.pi/no)
        right = np.arange(ni) * (2*np.pi/ni)
        kernel = self.product(axes, theta, right, left)
        grid = np.fft.fft2(kernel.reshape(no, 2, ni, 2), axes=(0, 2)) / (ni*no)
        # Restrict to equal rotations. Add the signed frequency indices
        # of the two axes (conjugation of the incident basis is already done).
        indices = np.rint(np.fft.fftfreq(ni)*ni).astype(int)
        coeff = np.zeros((ni+no-1, 2, 2), complex)
        for j, k in enumerate(np.rint(np.fft.fftfreq(no)*no).astype(int)):
            coeff[indices+k+mi+mo] += grid[j].transpose(1, 0, 2)
        err = self.scale*(eo*bi + (bo+eo)*ei)
        return coeff, ni, no, err


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True, help="ordinary PO T.npz")
    parser.add_argument("--q-axis", type=float, nargs=3, required=True, help="body-frame q direction")
    parser.add_argument("--p-axis", type=float, nargs=3, help="reference for zero roll, projected onto q perp")
    parser.add_argument("--theta", type=float, nargs="+", required=True, help="scattering angles in degrees")
    parser.add_argument("--roll-count", type=int, default=256)
    parser.add_argument("--wavelength-um", type=float, help="default from adjacent matrix.json")
    parser.add_argument("--wave-tail", type=float, default=0., help="relative basis truncation, zero is exact")
    parser.add_argument("--mean-error-pct", type=float, help="fall back to full order if truncation bound exceeds this")
    parser.add_argument("--output", type=Path, required=True, help="new .npz archive")
    args = parser.parse_args()
    if args.roll_count < 1 or args.output.suffix != ".npz" or args.output.exists():
        parser.error("use a positive roll count and a new .npz output")
    if args.mean_error_pct is not None and not 0 < args.mean_error_pct < np.inf:
        parser.error("mean-error-pct must be a positive finite number")
    wavelength = args.wavelength_um
    metadata = args.matrix.with_name("matrix.json")
    if wavelength is None and metadata.exists():
        wavelength = json.loads(metadata.read_text()).get("wavelength_um")
    if wavelength is None:
        parser.error("specify --wavelength-um for an archive without wavelength metadata")
    axes = frame(args.q_axis, args.p_axis)
    solve = Transfer(*load(args.matrix), wavelength)
    spin = 2*np.pi*np.arange(args.roll_count)/args.roll_count
    fields = dict(theta_deg=np.array(args.theta), spin_deg=np.degrees(spin), axes=axes, wavelength_um=wavelength)
    for i, t in enumerate(args.theta):
        c, ni, no, eta = solve.spectrum(axes, t, args.wave_tail)
        if args.mean_error_pct is not None and mean_error_pct(c, eta) > args.mean_error_pct:
            c, ni, no, eta = solve.spectrum(axes, t)
        fields[f"coeff_{i}"] = c
        fields[f"mean_{i}"] = stokes(c, mean=True)[0]
        fields[f"mueller_{i}"] = stokes(synthesize(c, spin))
        fields[f"bound_pct_{i}"] = mean_error_pct(c, eta)
        print(f"theta={t:g} inputs={ni} outputs={no} roll_mean_bound_pct={mean_error_pct(c, eta):.5g}")
    with args.output.open("xb") as stream:
        np.savez_compressed(stream, **fields)


if __name__ == "__main__":
    main()
