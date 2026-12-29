#!/usr/bin/env python3
"""Verify that a persistent GPU worker reuses beams only for identical poses."""
import argparse
from pathlib import Path
import re
import socket
import struct
import subprocess
import tempfile

import numpy as np

from test_orientation_prefix import integrals, matrix_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("gpu/bin/mbs_po_gpu_float_ds_contour"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        grid1, grid2 = (root / f"grid{i}" for i in (1, 2))
        grid1.write_text("0\n2\n21\n22\n60\n110\n177\n180\n")
        grid2.write_text("0\n4\n23\n24\n66\n91\n123\n144\n178\n180\n")
        client, server = socket.socketpair()
        client.settimeout(120)
        proc = subprocess.Popen([str(args.binary.resolve()), "--fullauto-worker-server", str(server.fileno())],
                                pass_fds=(server.fileno(),))
        server.close()

        def run(name, grid=grid2, cache=96, seed=13, phi=32, cut="off", ka=40, offset=512):
            output, log = root / name, root / (name + ".log")
            words = [str(log), "64", "thread", "--method", "po", "--backend", "cuda",
                     "--particle", "10", "1", ".7", "48.81407483429036", "--k-eq", str(ka),
                     "--symmetry", "2", "6", "--ri", "1.3116", "0", "--wavelength-um", ".532",
                     "--theta-grid-file", str(grid), "--phi-points", str(phi), "--threads", "4",
                     "--max-reflections", "4", "--cutoff-profile", cut, "--close",
                     "--sobol-seed", "64", str(seed), "--sobol-offset", str(offset),
                     "--haar-alpha", "--mirror-gamma", "--haar-focus", ".68,.53,.04,.05,.79,.64,.18,.23,4",
                     "--orientation-chunk", "16", "--orientation-pipeline", "--profile-phases",
                     "--trace-cache-mib", str(cache), "--output", str(output)]
            frames = [word.encode() for word in words]
            client.sendall(struct.pack("I", len(frames)) +
                           b"".join(struct.pack("I", len(frame)) + frame for frame in frames))
            code, = struct.unpack("i", client.recv(4, socket.MSG_WAITALL))
            text = log.read_text()
            assert code == 0, text[-2000:]
            found = re.search(r"GPU beam reuse: hits=(\d+) saved=(\d+) bytes=(\d+)", text)
            if cache and phi > 16:
                assert found, text[-1800:]
                hits, saved, size = map(int, found.groups())
                assert 0 < size <= cache * 2**20
                assert (hits, saved) == ((64, 0) if name.startswith("hit") else (0, 64)), (name, found[0])
            else:
                assert found is None
            return (np.loadtxt(output / (name + ".dat"), skiprows=1),
                    integrals(output / (name + "_integrals.tsv")))

        def check(actual, reference):
            err = matrix_error(actual[0], reference[0])
            assert err < 2e-6, err
            for key, value in actual[1].items():
                assert np.isclose(value, reference[1][key], rtol=2e-10, atol=1e-12)
            return err

        try:
            run("first", grid1)
            first = run("hit1")
            run("other_seed", seed=17)
            run("other_cutoff", cut="balanced")
            run("other_size", ka=30)
            run("other_offset", offset=576)
            second = run("hit2", phi=64)
            err = check(first, run("fresh", cache=0))
            err = max(err, check(second, run("fresh2", cache=0, phi=64)))
            run("after_disable")
            run("short_rule", phi=16)
            run("after_short_rule")
        finally:
            client.close()
            proc.wait(timeout=45)
        assert proc.returncode == 0
        print(f"PASS resident CUDA beams, two angular grids, changed phi, four negative tests, max {err:.3g}")


if __name__ == "__main__":
    main()
