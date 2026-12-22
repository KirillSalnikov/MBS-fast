"""Compare coherent MBS diffraction laws on identical rotations, without a T matrix.

CPU only. Each completed Sobol scramble is reusable. The Student half-width
covers sampling of the orientation mean only, at a single angle and element.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time

import numpy as np
from scipy.stats import qmc

from fields import WORKERS
from hybrid import half_width, planes, roll_mean
from optics import DEFAULT_ASPECT, add_options, shape_from_args
from validate import plane_detectors

CODES = ("M11", "M12", "M21", "M22", "M33", "M34", "M43", "M44")


def grid(name):
    if name == "poles":
        return np.array([0., 90., 180.])
    if name == "integer":
        return np.arange(181.)
    if name != "fine":
        raise ValueError("invalid grid")
    # Refine the two endpoints. The 1-degree middle grid includes exactly 90.
    k = np.r_[0:151, 150:501:5, 500:8751:50, 8750:9001:5]
    return np.unique(k) * .02


def pole_mean(m):
    """Average over an arbitrary choice of scattering plane at each pole."""
    for i, sign in ((0, 1), (-1, -1)):
        a = m[i]
        b = .5 * (a[3] + sign * a[4])
        m[i] = [a[0], 0., 0., b, sign * b, 0., 0., a[7]]
    return m


def scramble(a, shape, law, theta, seed):
    sym = shape.symmetry
    assert sym.name == "D6h"
    stream = qmc.Sobol(3, scramble=True, seed=seed)
    batch = min(128, 1 << a.power)
    result = np.zeros((len(theta), 8))
    # Power-of-two batches preserve each scrambled Sobol prefix without
    # storing the full orientation sequence or Jones fields on disk.
    for _ in range((1 << a.power) // batch):
        u, v, w = stream.random(batch).T
        inc = np.column_stack((np.arccos(-u), v * 2 * np.pi / sym.azimuths))
        det, rot = plane_detectors(inc, w * 2 * np.pi, theta)
        field = planes(a.ka, a.depth, inc, det, wavelength=a.wavelength_um,
                       index=a.ri[0], aspect=DEFAULT_ASPECT, shape=shape,
                       diffraction=law)[0]
        result += roll_mean(field, rot, len(theta), sym).sum(axis=0)
    return pole_mean(result / (1 << a.power))


def put(path, writer):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        writer(f)
        f.flush()
        os.fsync(f.fileno())
    Path(f.name).replace(path)


def save_table(path, theta, m):
    put(path, lambda f: np.savetxt(f, np.column_stack((theta, m)), delimiter=",",
                                    header="theta_deg," + ",".join(CODES), comments=""))


def collect(a, shape):
    folder, theta = a.output, grid(a.grid)
    config = dict(ka=a.ka, index=a.ri[0], wavelength_um=a.wavelength_um, depth=a.depth,
                  particle=shape.info(), grid=a.grid, power=a.power, replicas=a.replicas,
                  laws=a.laws, seed=a.seed, theta_deg=list(theta), workers={},
                  numpy=np.__version__, sampling="Sobol3-D6h-roll-v1")
    import scipy
    config["scipy"] = scipy.__version__
    src = Path(__file__).parent
    files = set(WORKERS[law] for law in a.laws)
    files.update(("fields.py", "hybrid.py", "validate.py", "optics.py", Path(__file__).name))
    for file in sorted(files):
        config["workers"][file] = hashlib.sha256((src / file).read_bytes()).hexdigest()
    text = json.dumps(config, allow_nan=False, sort_keys=True, indent=2) + "\n"
    manifest = folder / "sampling.json"
    if a.resume:
        if manifest.is_symlink() or manifest.read_text() != text:
            raise ValueError("sampling configuration or binaries have changed")
    else:
        folder.mkdir(exist_ok=False, parents=True)
        put(manifest, lambda f: f.write(text.encode()))
    signature = hashlib.sha256(text.encode()).hexdigest()
    samples = {law: [] for law in a.laws}
    durations = {law: [] for law in a.laws}
    for r in range(a.replicas):
        for law in (a.laws if r % 2 == 0 else a.laws[::-1]):
            path = folder / f"{law}_{r:03}.npz"
            seed = a.seed + r
            if path.exists() and a.resume:
                with np.load(path, allow_pickle=False) as z:
                    if (str(z["signature"]) != signature or str(z["law"]) != law
                            or int(z["seed"]) != seed):
                        raise ValueError(f"mismatched scramble in {path.name}")
                    m, seconds = z["m"], float(z["seconds"])
            else:
                start = time.perf_counter()
                m = scramble(a, shape, law, theta, seed)
                seconds = time.perf_counter() - start
                put(path, lambda f: np.savez(f, signature=signature, seed=seed, law=law,
                                              seconds=seconds, m=m))
            if m.shape != (len(theta), 8) or not np.isfinite(m).all() or (m[:, 0] <= 0).any():
                raise ValueError(f"invalid sample in {path.name}")
            samples[law].append(m)
            durations[law].append(seconds)
            print(f"{r + 1}/{a.replicas} {law}  {seconds:.3f}s  M11(180)={m[-1, 0]:.8g}",
                  flush=True)
    stats = dict(orientations_per_law=a.replicas << a.power, base=a.laws[0], summary={},
                 scope="pointwise sampling uncertainty only, all quantities in absolute units")
    for law in a.laws:
        v = np.stack(samples[law])
        m = v.mean(axis=0)
        save_table(folder / f"{law}.csv", theta, m)
        save_table(folder / f"{law}.half95.csv", theta, half_width(v))
        if law != a.laws[0]:
            diff = v - samples[a.laws[0]]
            save_table(folder / f"{law}.delta.csv", theta, diff.mean(axis=0))
            save_table(folder / f"{law}.delta.half95.csv", theta, half_width(diff))
        p, q = m[-1, 0], m[-1, 3]
        stats["summary"][law] = dict(seconds=sum(durations[law]), M11_back=p,
            back_reciprocity_defect=(p - 2*q - m[-1, 7]) / p,
            LDR_back=(p - q)/(p + q) if p + q > 0 else None)
    msg = json.dumps(stats, allow_nan=False, indent=2) + "\n"
    put(folder / "summary.json", lambda f: f.write(msg.encode()))
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    add_options(parser)
    parser.add_argument("--ka", type=float, required=True)
    parser.add_argument("--depth", type=int, default=8)
    parser.add_argument("--grid", choices=("integer", "fine", "poles"), default="fine")
    parser.add_argument("--laws", nargs="+", choices=tuple(WORKERS),
                        default=["surface", "volume"], help="first law is the paired baseline")
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--seed", type=int, default=13591)
    parser.add_argument("--power", type=int, default=10, help="2^power rotations per scramble")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--resume", action="store_true", help="reuse exact matching scrambles")
    a = parser.parse_args()
    if not (np.isfinite(a.ka) and a.ka > 0 and 1 <= a.depth <= 30):
        parser.error("require positive size and depth in 1..30")
    if len(set(a.laws)) != len(a.laws):
        parser.error("each law must be listed only once")
    if not (0 <= a.power <= 30 and 2 <= a.replicas <= 256 and 1 <= a.threads <= 1024
            and 0 <= a.seed <= 2**32 - a.replicas):
        parser.error("require power in 0..30, 2..256 replicas, valid seed and thread count")
    try:
        shape = shape_from_args(a)
        if shape.kind not in (1, 10) or shape.kappa or a.ri[0] <= 1:
            raise ValueError("require a transparent type 1 or 10 column with n > 1")
        os.environ["OMP_NUM_THREADS"] = str(a.threads)
        stats = collect(a, shape)
    except (OSError, ValueError, KeyError) as err:
        parser.error(str(err))
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
