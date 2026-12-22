"""Average the cached incident quadrature directly to check the input truncation of T."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from band_mean import RollMean, rotations
from bands import load_rings
from gpu_project import gpu, idx, stamp
from project import modes
from rings import sectors
from run import csv
from scipy.special import roots_legendre


def direct_rings(d, panel=4):
    if panel < 1:
        raise ValueError("nonpositive panel")
    start = stamp()
    c = json.loads((d / "rings.json").read_text())
    if "face_ranks" in c or c.get("layout") != 1:
        raise ValueError(
            "An independent reference requires standard output rings without --face-tol or --packet-output-width"
        )
    lout = c["lout"]
    om = modes(lout)
    inv = idx(np.argsort(np.concatenate([v for _, _, v, _, _ in sectors(om)])))
    rings = load_rings(d, c)
    mu, w = roots_legendre(c["nt"])
    w = gpu(np.sqrt(w[: len(rings)] / (c["nphi"] // 12)))
    width = c["nphi"] // 12
    phi = (np.arange(width) + 0.5) * (2 * np.pi / c["nphi"])
    twist = gpu(np.exp(1j * om[1, :, None] * phi))
    operators = rotations(lout, np.arccos(mu[: len(rings)]))
    roll = RollMean(om)
    setup = stamp() - start
    for i in range(0, len(rings), panel):
        sl = slice(i, i + panel)
        n = len(rings[sl])
        r = torch.as_tensor(np.stack(rings[sl]), device="cuda")
        x = torch.view_as_complex(r.float()).index_select(1, inv)
        del r
        x *= w[sl, None, None, None]
        x *= twist[None, :, :, None]
        raw = x.transpose(0, 1).contiguous().view(-1, n * width, 2)
        del x
        for rows, u, phase in operators:
            tmp = u.mH @ raw[rows].view(len(u), -1)
            tmp.view(len(u), 2, n, width, 2).mul_(phase[:, None, sl, None, None])
            raw[rows] = (u @ tmp).view_as(raw[rows])
        roll.add(raw)
        del raw
        if not i or (i + n) % 32 == 0 or i + n == len(rings):
            print(f"direct {i + n}/{len(rings)} elapsed {stamp() - start:.2f}s", flush=True)
    ans = roll.finish()
    if not np.isfinite(ans).all() or np.min(ans[:, 0]) <= 0:
        raise FloatingPointError("bad average")
    return ans, {
        "setup": setup,
        "total": stamp() - start,
        "peak": torch.cuda.max_memory_allocated(),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--panel", type=int, default=4)
    a = p.parse_args()
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    data, times = direct_rings(a.cache, a.panel)
    csv(a.cache / "direct.csv", data)
    (a.cache / "direct.json").write_text(json.dumps(times, indent=2) + "\n")
    print(times)
