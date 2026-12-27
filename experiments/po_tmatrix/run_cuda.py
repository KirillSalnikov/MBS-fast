"""Experimental GPU coherent PO T-matrix with a finite-band orientation mean."""

import argparse
import json
import os
import time
import zipfile
from pathlib import Path

import numpy as np

from fields import DEFAULT_ASPECT, geometry
from gpu_project import CudaSource, _polar_kernel, gpu_project, stamp
from optics import DEFAULT_SHAPE
from run import csv

COPY_BYTES = 32 << 20


def write_matrix(folder, ms, blocks, metadata):
    """Write immutable, fully computed CUDA blocks using bounded host memory."""
    import torch

    start = time.perf_counter()
    temp = folder / "T.npz.part"
    try:
        # The producer has completed before submission. A separate stream lets
        # subsequent read-only reductions run while this copy is in progress.
        largest = max(block.numel() for block in blocks.values())
        dtype = np.dtype(np.complex64)
        capacity = max(1, min(largest, COPY_BYTES // dtype.itemsize))
        device = next(iter(blocks.values())).device
        stream = torch.cuda.Stream(device=device)
        with torch.cuda.stream(stream), zipfile.ZipFile(temp, "w", allowZip64=True) as archive:
            try:
                buffer = torch.empty(
                    capacity, dtype=torch.complex64, device="cpu", pin_memory=True
                )
            except RuntimeError:
                buffer = torch.empty(capacity, dtype=torch.complex64, device="cpu")
            if metadata.get("compact_mirror"):
                from mirror_storage import write

                def host(part):
                    if part.dtype != torch.complex64 or part.device != device:
                        raise ValueError(
                            "matrix sectors must be complex64 on one device"
                        )
                    if part.numel() > capacity:
                        # One whole degree can exceed the normal copy budget.
                        return part.cpu().contiguous().numpy()
                    view = buffer[: part.numel()].view(part.shape)
                    view.copy_(part, non_blocking=True)
                    stream.synchronize()
                    return view.numpy()

                write(archive, ms, blocks, host=host)
            else:
                with archive.open("modes.npy", "w", force_zip64=True) as entry:
                    np.lib.format.write_array(entry, ms, allow_pickle=False)
                target = memoryview(buffer.numpy()).cast("B")
                for (s, h), block in blocks.items():
                    if block.dtype != torch.complex64 or block.device != device:
                        raise ValueError(
                            "matrix sectors must be complex64 on one device"
                        )
                    flat = block.view(-1)
                    with archive.open(f"s{s}p{h}.npy", "w", force_zip64=True) as entry:
                        info = {
                            "descr": dtype.str,
                            "fortran_order": False,
                            "shape": tuple(block.shape),
                        }
                        np.lib.format.write_array_header_1_0(entry, info)
                        for i in range(0, flat.numel(), capacity):
                            piece = flat[i : i + capacity]
                            size = piece.numel()
                            buffer[:size].copy_(piece, non_blocking=True)
                            stream.synchronize()
                            entry.write(target[: size * dtype.itemsize])
        temp.replace(folder / "T.npz")
    finally:
        temp.unlink(missing_ok=True)
    elapsed = time.perf_counter() - start
    if metadata.get("compact_mirror"):
        metadata["T_file_bytes"] = (folder / "T.npz").stat().st_size
    (folder / "matrix.json").write_text(
        json.dumps({**metadata, "save_seconds": elapsed}, indent=2) + "\n"
    )
    return elapsed


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--ka", type=float, required=True)
    p.add_argument("--depth", type=int, default=8)
    p.add_argument("--lin", type=int, required=True)
    p.add_argument("--lout", type=int, required=True)
    p.add_argument("--nt", type=int, required=True)
    p.add_argument("--nphi", type=int, required=True)
    p.add_argument("--nout", type=int, required=True)
    p.add_argument("--batch", type=int, default=64)
    p.add_argument("--chunk", type=int, default=1536)
    output = p.add_mutually_exclusive_group()
    output.add_argument(
        "--mean-only",
        action="store_true",
        help="compute the full mean without writing matrix files",
    )
    output.add_argument(
        "--pilot", type=int, help="time only the first N incidences, no matrix saved"
    )
    a = p.parse_args()
    if not (
        a.ka > 0
        and a.depth >= 0
        and 1 <= a.batch <= 4096
        and a.chunk > 0
        and (a.pilot is None or a.pilot > 0)
        and a.nt % 2 == 0
        and a.nphi % 12 == 0
        and 3 <= a.lout <= a.lin < a.nt
        and 2 * a.lin < a.nphi
        and a.nout > a.lout
    ):
        p.error("Check truncation, depth, grid or batch size")
    calculate(a)


def calculate(
    a,
    *,
    index=1.3116,
    wavelength=0.532,
    aspect=DEFAULT_ASPECT,
    shape=DEFAULT_SHAPE,
    build_only=False,
):
    d = a.folder
    d.mkdir(exist_ok=False, parents=True)
    startup = time.perf_counter()
    law = getattr(a, "diffraction", "surface")
    paired = law == "surface-paired"
    strict = law == "surface-strict"
    adaptive = None
    if getattr(a, "outgoing_eps", None) is not None:
        from outgrid import outgoing

        adaptive = outgoing(a.ka, a.nout, a.lout, shape, aspect, False, a.outgoing_eps)
    points = 2 * a.nout**2 if adaptive is None else len(adaptive[2])
    ray_model = getattr(a, "ray_model", "po")
    with CudaSource.launch(
        a.ka,
        a.depth,
        points,
        a.batch,
        paired=paired,
        strict=strict,
        ray_model=None if ray_model == "po" else ray_model,
        po_power=getattr(a, "po_power", None),
        packet_profile=getattr(a, "packet_profile", None),
        index=index,
        wavelength=wavelength,
        aspect=aspect,
        shape=shape,
    ) as worker:
        import torch

        torch.set_num_threads(1)
        torch.backends.cuda.matmul.allow_tf32 = False
        start = time.perf_counter()
        meta = {k: v for k, v in vars(a).items() if k != "folder"}
        meta.update(
            height_diameter_um=geometry(a.ka, wavelength, aspect) if shape.kind == 1 else None,
            aspect=aspect if shape.kind == 1 else None,
            shape=shape.info(),
            group=shape.symmetry.name,
            backend="cuda",
            threads=os.environ.get("OMP_NUM_THREADS"),
            build_only=build_only,
            wavelength_um=wavelength,
            index=index,
            device=torch.cuda.get_device_name(),
            polar_backend="cuda" if _polar_kernel() is not None else "numpy",
            incidences=shape.symmetry.incidences(a.nt, a.nphi),
            detectors=points,
        )
        if paired:
            meta["pair_order"] = a.lout
        if adaptive is not None:
            meta.update(adaptive[-1])
        ms, b, t = gpu_project(
            a.ka,
            a.depth,
            a.lin,
            a.nt,
            a.nphi,
            a.nout,
            a.lout,
            a.batch,
            a.pilot,
            worker=worker,
            adaptive=adaptive,
            paired=paired,
            strict=strict,
            wavelength=wavelength,
            index=index,
            aspect=aspect,
            shape=shape,
        )
    meta.update(build_seconds=t, T_bytes=sum(v.numel() * v.element_size() for v in b.values()))
    print("projection", t, flush=True)
    if build_only:
        meta["save_seconds"] = write_matrix(d, ms, b, meta.copy())
    elif a.pilot is None:
        from concurrent.futures import ThreadPoolExecutor

        from gpu_mean import angular_mean_cuda

        torch.cuda.empty_cache()
        with ThreadPoolExecutor(max_workers=1) as writer:
            if not a.mean_only:
                pending = writer.submit(write_matrix, d, ms, b, meta.copy())
            out, mt = angular_mean_cuda(ms, b, a.chunk, wavelength=wavelength)
            if not a.mean_only:
                t = time.perf_counter()
                meta["save_seconds"] = pending.result()
                meta["save_wait_seconds"] = time.perf_counter() - t
        if not shape.valid_mean(index, out):
            raise FloatingPointError("invalid orientation mean")
        meta["mean_seconds"] = mt
        csv(d / "mueller.csv", out)
        print("average", mt, flush=True)
    if meta.get("compact_mirror") and "save_seconds" in meta:
        meta["T_file_bytes"] = (d / "T.npz").stat().st_size
    meta["torch_peak_allocated_bytes"] = torch.cuda.max_memory_allocated()
    meta["torch_peak_reserved_bytes"] = torch.cuda.max_memory_reserved()
    meta["total_seconds"] = stamp() - start
    meta["seconds_including_worker_and_torch"] = time.perf_counter() - startup
    (d / "run.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("total", meta["total_seconds"], flush=True)


if __name__ == "__main__":
    run()
