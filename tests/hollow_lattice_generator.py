#!/usr/bin/env python3
"""Reproduce the fixed 3D rule in HollowHaar.h. No scattering data needed."""
import numpy as np


def extend(candidates, first_power, last_power, q_limit, r_limit, width):
    """Keep nested odd generators with few low-frequency aliases."""
    q, r = np.meshgrid(np.arange(-q_limit, q_limit + 1), np.arange(r_limit + 1))
    mask = (q != 0) | (r != 0)
    q, r = q[mask], r[mask]
    weights = ((1 + (q / 2.)**2) * (1 + (r / .7)**2))**-1.5
    score = np.zeros(len(candidates))
    for power in range(first_power, last_power + 1):
        n = 1 << power
        a, b = candidates.T
        # For h=(p,q,r) the congruence p+a*q+b*r=0 (mod n)
        # determines the aliased p with the smallest magnitude.
        p = (a[:, None]*q + b[:, None]*r + n//2) % n - n//2
        energy = (1 + (p / 6.)**2)**-1.5 @ weights
        score = .85*score + np.log(energy / energy.min())
        keep = np.argsort(score)[:width]
        best = candidates[keep[0]]
        if power == last_power:
            return best
        candidates = np.concatenate([candidates[keep] + [i*n, j*n]
                                     for i in (0, 1) for j in (0, 1)])
        score = np.tile(score[keep], 4)


if __name__ == "__main__":
    small = np.mgrid[1:32:2, 1:32:2].reshape(2, -1).T
    seed = extend(small, 5, 16, 48, 10, 200)
    a, b = extend(seed[None, :], 16, 30, 128, 17, 40)
    print(f"g = (1, {a}, {b})")
