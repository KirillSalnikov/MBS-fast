"""Direct CPU test of forward and backward M11 versus tracing depth on the same incidences."""

import argparse
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from fields import detectors, sample
from project import incident
from validate import m11


def poles(ka, depth, nt, nphi, workers, beam_importance=0.0):
    inc, w = incident(nt, nphi)
    w *= 24 / (4 * np.pi)
    np.testing.assert_allclose(w.sum(), 1.0, rtol=1.0e-12)

    def part(z):
        t, p = z.T
        grid = detectors(np.stack([t, np.pi - t], 1), np.stack([p, p + np.pi], 1)).reshape(
            len(z), 2, 6
        )
        return m11(sample(ka, depth, z, grid, beam_importance=beam_importance))

    with ThreadPoolExecutor(max_workers=workers) as threads:
        split = np.array_split(inc, min(len(inc), 6 * workers))
        y = np.concatenate(list(threads.map(part, split)))
    return w @ y


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ka", type=float, required=True)
    p.add_argument("--depth", type=int, required=True, nargs="+")
    p.add_argument("--nt", type=int, required=True)
    p.add_argument("--nphi", type=int, required=True)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--beam-importance", type=float, default=0.0)
    a = p.parse_args()
    if not (a.ka > 0 and min(a.depth) >= 0 and a.nt > 0 and a.nphi > 0 and a.workers > 0):
        p.error("invalid optics, grid or worker count")
    os.environ["OMP_NUM_THREADS"] = "1"
    print("ka,depth,nt,nphi,incidences,forward_M11,back_M11,seconds")
    for depth in a.depth:
        start = time.perf_counter()
        forward, back = poles(a.ka, depth, a.nt, a.nphi, a.workers, a.beam_importance)
        print(
            f"{a.ka},{depth},{a.nt},{a.nphi},{a.nt * a.nphi // 24},{forward:.12g},{back:.12g},{time.perf_counter() - start:.3f}",
            flush=True,
        )
