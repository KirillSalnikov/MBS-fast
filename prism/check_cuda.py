#!/usr/bin/env python3
"""Check ordinary FP64 arithmetic separately from reductions in mixed CUDA kernels."""

import argparse
import collections
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess as sp


def scan(executable, cuobjdump):
    rx = re.compile(rb"^\s*/\*[a-fA-F0-9]+\*/\s+(?:@!?P\w*\s+)?([A-Z]\w*(?:\.[\w.]+)?)\s")
    names = (
        "PrepareSources",
        "Pack",
        "Mixed",
        "BuildBeams",
        "Detectors",
        "ReduceMueller",
        "InteriorOrder",
        "ApertureAverage",
        "Screen",
        "Radiation",
        "BuildDistribution",
        "IndexBeamGuide",
    )
    result = {}
    counts = None
    with sp.Popen([cuobjdump, "-sass", str(executable)], stdout=sp.PIPE) as p:
        for line in p.stdout:
            if b"Function :" in line:
                symbol = line.split(b"Function :", 1)[-1].strip()
                counts = None
                if not any(n.encode() in symbol for n in names):
                    continue
                full = sp.check_output(["c++filt", "--", symbol]).decode().strip()
                ns = "wide" if "eikWide::" in full else "normal"
                typ = full.split("each<")[-1].split(">(int,")[0]
                key = (
                    ns
                    + "/"
                    + typ.replace("eikWide::", "").replace("eik::", "").replace(" ", "").strip()
                )
                counts = result.setdefault(key, collections.Counter())
            elif counts is not None:
                m = rx.match(line)
                if m:
                    counts[m[1].decode()] += 1
        if p.wait():
            raise RuntimeError("cuobjdump failed")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path, help="path to the CUDA mbs_prism_fem executable")
    parser.add_argument(
        "--cuobjdump", default=shutil.which("cuobjdump") or "/usr/local/cuda/bin/cuobjdump"
    )
    args = parser.parse_args()
    digest = hashlib.sha256(args.solver.read_bytes()).hexdigest()
    stats = scan(args.solver.resolve(), args.cuobjdump)
    rows = {}
    for name, counts in sorted(stats.items()):
        rows[name] = dict(
            total=sum(counts.values()),
            fp64_arithmetic=sum(
                n for i, n in counts.items() if i.startswith(("DADD", "DMUL", "DFMA"))
            ),
            fp64_atom=sum(
                n for i, n in counts.items() if "F64" in i and i.startswith(("ATOM", "RED"))
            ),
        )
    for group in ("normal", "wide"):
        key = group + "/Mixed<true,false>"
        if key not in rows or not rows[key]["total"]:
            raise SystemExit(
                "Missing CUDA kernel "
                + key
                + " (check executable architecture and installed CUDA tools)"
            )
    bad = [k for k in rows if k.endswith("/Mixed<true,false>") and rows[k]["fp64_arithmetic"] != 0]
    print(json.dumps(dict(sha256=digest, kernels=rows, unexpected_off_axis=bad), indent=2))
    if bad:
        raise SystemExit("Review FP64 instructions in " + ",".join(bad))


if __name__ == "__main__":
    main()
