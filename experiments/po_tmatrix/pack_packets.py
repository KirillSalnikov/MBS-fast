"""Write incident Fourier packets from a spherical or face-basis PO matrix."""

import argparse
import shutil
import time
from pathlib import Path

import numpy as np
import packet_basis as packets
from bands import filename, matrix_info
from face_basis import load_basis


def pack(source, d, width, step, output_width=1):
    c, _om, _im, files = matrix_info(source)
    if c["format"] not in ("po-face-v1", "po-q-positive-v1") or source.resolve() == d.resolve():
        raise ValueError("use an unpacked operator and a separate output directory")
    d.mkdir(exist_ok=True, parents=True)
    conf = packets.initialize(d, c, width, step, output_width)
    if load_basis(source, c) is not None:
        shutil.copyfile(source / "face.npz", d / "face.npz")
    t = time.perf_counter()
    for key, (n, pieces) in files.items():
        name = packets.sector(key)
        if name in conf["packet_sectors"]:
            packets.validate(d, key, conf, pieces)
            continue
        buf = np.memmap(filename(source, key), mode="r", dtype=np.complex64, shape=(n,))
        packets.write_sector(d, key, conf, buf, pieces)
        del buf
        print(
            name,
            round(time.perf_counter() - t, 3),
            "s",
            conf["T_bytes"],
            "bytes so far",
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--width", type=int, default=16)
    p.add_argument("--step", type=float, required=True)
    p.add_argument("--output-width", type=int, default=1)
    args = p.parse_args()
    pack(args.source, args.folder, args.width, args.step, args.output_width)
