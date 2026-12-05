#!/usr/bin/env python3
"""Replay four archived poses at seven sizes; exercise the actual experimental CLI."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "benchmarks/reciprocal_pole"
with (EXP/"smoke_reference.csv").open() as f:
    reference = list(csv.DictReader(f))

with tempfile.TemporaryDirectory() as work:
    output = Path(work)/"replay.csv"
    # Includes the reference geometry, the smallest and the largest particles.
    cmd = [sys.executable, str(EXP/"run.py"), "--ka", *[row["ka"] for row in reference],
           "--poses-per-seed","2","--seeds","2","--workers","2","--output",str(output)]
    subprocess.run(cmd, check=True)
    with output.open() as f:
        observed = list(csv.DictReader(f))
    assert len(observed) == len(reference)
    for expected, got in zip(reference, observed):
        assert float(expected["ka"]) == float(got["ka"])
        for method in ("before", "after"):
            keys = [method+"_"+e for e in ("M11","M22","M44")]
            measured = np.array([float(got[k]) for k in keys])
            archived = np.array([float(expected[k]) for k in keys])
            np.testing.assert_allclose(measured, archived, rtol=0, atol=3e-7*archived[0])
            if method == "after":
                i, q, v = measured
                np.testing.assert_allclose(i-2*q, v, atol=5e-14*i)
print("PASS: before/after Mueller elements on seven sizes and reciprocal identity at 180 degrees")
