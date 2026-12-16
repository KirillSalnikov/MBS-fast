"""Pack an existing PO operator by incident optical response. One sector at a time."""

import argparse
import shutil
import time
from pathlib import Path

import numpy as np
from bands import filename, matrix_info, mode_ids
from face_basis import load_basis
from path_basis import (
    FORMAT,
    checkpoint,
    initialize,
    packed_info,
    sector_name,
    write_sector,
)


def pack(source, d, tol, bits):
    c, _om, im, files = matrix_info(source)
    if c["format"] == FORMAT or source.resolve() == d.resolve():
        raise ValueError("use an unpacked operator and a separate output directory")
    d.mkdir(exist_ok=True, parents=True)
    conf = initialize(d, c, tol, bits)
    if load_basis(source, c) is not None:
        shutil.copyfile(source / "face.npz", d / "face.npz")
    ic = mode_ids(im)
    for key, (n, pieces) in files.items():
        name = sector_name(key)
        if name in conf["path_sectors"]:
            packed_info(d, key, conf, pieces)
            continue
        t = time.perf_counter()
        buf = np.memmap(filename(source, key), mode="r", dtype=np.complex64, shape=(n,))
        info = write_sector(d, key, buf, pieces, im, ic, tol, bits)
        del buf
        checkpoint(d, conf, key, info)
        print(name, round(time.perf_counter() - t, 3), "s", info["bytes"], "bytes", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--path-tol", required=True, type=float)
    p.add_argument("--path-bits", choices=[8, 16, 32], default=8, type=int)
    args = p.parse_args()
    pack(args.source, args.folder, args.path_tol, args.path_bits)
