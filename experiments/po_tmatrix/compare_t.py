"""Measure the change in a complex D6h T-matrix on the same optical grid."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path

import numpy as np

from optics import D6H, DEFAULT_SHAPE, stream_symmetry


def squares(left, right):
    """Accumulate in double precision even for complex64 input."""
    if left.shape != right.shape or left.dtype.kind != "c" or right.dtype.kind != "c":
        raise ValueError("incompatible complex blocks")
    left, right = left.reshape(-1), right.reshape(-1)
    reference = change = 0.0
    for start in range(0, left.size, 1 << 17):
        sl = slice(start, start + (1 << 17))
        a = left[sl].astype(np.complex128, copy=False).view(np.float64)
        b = right[sl].astype(np.complex128, copy=False).view(np.float64)
        d = b - a
        reference += np.einsum("i,i->", a, a)
        change += np.einsum("i,i->", d, d)
    return np.array([reference, change])


def dense(paths):
    from mirror_storage import decoded
    from project import groups

    with np.load(paths[0] / "T.npz", allow_pickle=False) as left, np.load(
        paths[1] / "T.npz", allow_pickle=False
    ) as right:
        a, b = decoded(left), decoded(right)
        ms = a["modes"]
        if not np.array_equal(ms, b["modes"]):
            raise ValueError("different T-matrix modes")
        for s, h, _ in groups(ms):
            if s > 3:
                continue
            key = f"s{s}p{h}"
            # Residues 4 and 5 are the vertical mirrors of 2 and 1.
            yield (2 if s in (1, 2) else 1) * squares(a[key], b[key])


def streamed(paths, workers):
    import packet_basis as packets
    from bands import matrix_info

    a, _, _, files = matrix_info(paths[0])
    b, _, _, _ = matrix_info(paths[1])
    if any(c["format"] != packets.FORMAT or "face_ranks" in c for c in (a, b)):
        raise ValueError("use complete spherical Fourier-packet matrices")
    # Both packet transforms are unitary. Equal widths allow direct comparison
    # without synthesizing dense blocks or applying millions of small FFTs.
    restore = any(a.get(k) != b.get(k) for k in ("packet_width", "packet_output_width"))

    def measure(job):
        key, q, piece = job
        blocks = (
            packets.read_band(p, key, c, q, piece, restore=restore) for p, c in zip(paths, (a, b))
        )
        # The stored band m_out - m_in = 0 already contains both signs.
        return (2 if q else 1) * squares(*blocks)

    jobs = (
        (key, q, piece)
        for key, (_, pieces) in files.items()
        for q, piece in enumerate(pieces)
        if piece[2]
    )
    with ThreadPoolExecutor(max_workers=workers) as pool:
        yield from pool.map(measure, jobs)


def relative_error(reference, trial, workers=4):
    paths = (Path(reference), Path(trial))
    def read_header(p):
        header = p / "matrix.json"
        if header.is_file() or not (p / "T.npz").is_file():
            return json.loads(header.read_text())
        # CPU direct projection writes run.json alongside its dense T.npz.
        metadata = json.loads((p / "run.json").read_text())
        if metadata.get("backend") != "cpu" or metadata.get("mean_only"):
            raise ValueError(f"missing matrix header in {p}")
        return metadata

    left, right = (read_header(p) for p in paths)
    if any(stream_symmetry(c) != D6H for c in (left, right)):
        raise ValueError("requires two D6h matrices")
    # Thresholds are part of the stream identity but can be varied in an
    # accuracy comparison. Keep every geometric and material check.
    def particle(config):
        settings = (config.get("optical_shape") or config.get("shape") or DEFAULT_SHAPE.info()).copy()
        settings.pop("trace_jones", None)
        return settings

    if particle(left) != particle(right):
        raise ValueError("different particles")
    for option in (
        "ka",
        "index",
        "wavelength_um",
        "wavelength",
        "depth",
        "lin",
        "lout",
        "nt",
        "nphi",
        "nout",
        "max_m",
        "output_azimuths",
        "beam_importance",
        "diffraction",
        "outgoing_eps",
        "format",
    ):
        if left.get(option) != right.get(option):
            raise ValueError(f"different optical settings or storage types ({option})")
    totals = streamed(paths, workers) if "format" in left else dense(paths)
    power, difference = sum(totals, np.zeros(2))
    if not (0 < power < math.inf and 0 <= difference < math.inf):
        raise ValueError("zero reference or nonfinite T-matrix")
    return math.sqrt(difference / power)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path, help="directory with the full PO result")
    p.add_argument("trial", type=Path, help="directory with the trial result")
    p.add_argument("--workers", type=int, default=4, help="parallel SSD band decoders (default 4)")
    args = p.parse_args()
    if args.workers < 1:
        p.error("expected a positive worker count")
    try:
        value = relative_error(args.reference, args.trial, args.workers)
    except (OSError, KeyError, ValueError) as exc:
        p.error(str(exc))
    print(f"Relative Frobenius error of the complex T-matrix = {100 * value:.6f}%")
