"""Verify the grazing-ray regression and the conservative facet-order path."""
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


binary = Path(sys.argv[1] if len(sys.argv)>1 else "bin/mbs_po").resolve()


def trace(root, name, seed, count, depth, extra=(), imag=0):
    dest = root/name
    command = [str(binary), "--backend", "cpu", "--method", "po",
               "--particle", "10", "1", ".7", "48.81407483429036",
               "--k-eq", "40", "--ri", "1.3116", str(imag),
               "--wavelength-um", ".532", "--max-reflections", str(depth),
               "--threads", "1", "--sobol-seed", str(count), str(seed),
               "--haar-alpha", "--cutoff-profile", "off",
               "--scattering-grid", "0", "180", "1", "180",
               "--output", str(dest), "--close", *extra]
    stream = subprocess.run(command, cwd=root, env=dict(os.environ, OMP_NUM_THREADS="1"),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if stream.returncode:
        raise RuntimeError(stream.stdout)
    file = dest/(name+".dat")
    rows = [[float(v) for v in s.split()] for s in file.read_text().splitlines()[1:] if s.strip()]
    assert len(rows)==181 and all(len(r)==18 and r[2]>0 and all(map(math.isfinite,r)) for r in rows)
    beams = re.search(r"Candidate output beams:\s*(\d+)",stream.stdout)
    assert beams and int(beams[1])>0
    return rows, int(beams[1]), stream.stdout


def peak(a,b):
    return max(abs(u-v)/r[2] for r,q in zip(a,b) for u,v in zip(r[2:],q[2:]))


with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary)
    sym = ["--symmetry", "2", "6"]
    # This point sends a reflected beam almost parallel to a cavity face.
    # Extrapolating the aperture past an endpoint used to create another
    # outgoing beam when the equivalent end of the prism was illuminated.
    options = sym+["--sobol-offset", "94"]
    ref, _, _ = trace(root, "reference", 8123, 1, 4, options)
    for axis in ("beta", "gamma"):
        result, _, _ = trace(root, axis, 8123, 1, 4, options+["--haar-rotation-audit",axis])
        error = peak(ref,result)
        assert error < 1e-6, (axis,error)
        print("grazing orientation",axis,"max |delta Mij|/M11",error)
        opts = sym+["--sobol-offset","91"]
        base, _, _ = trace(root,axis+"_base",8123,8,4,opts)
        pair, _, _ = trace(root,axis+"_pair",8123,8,4,opts+["--haar-rotation-audit",axis])
        partner, _, _ = trace(root,axis+"_partner",8123,8,4,
                              opts+["--haar-rotation-audit",axis+"-partner"])
        merged = [[.5*(a+b) for a,b in zip(u,v)] for u,v in zip(base,partner)]
        assert peak(pair,merged)<1e-11, (axis,peak(pair,merged))
    for index,(imag,mode) in enumerate([(0, []), (.002, []), (0, ["--incoherent"])]):
        baseline,n0,_ = trace(root, f"full{index}", 8147, 8, 8,
                              sym+mode+["--no-trace-prefilter"],imag)
        result,n1,log = trace(root, f"fast{index}", 8147, 8, 8,
                              mode+["--verified-rotation-symmetry","--trace-prefilter"],imag)
        assert "Verified body rotation factors: 2 6" in log
        assert n0 == n1 and peak(baseline,result) < 1e-11, (n0,n1,peak(baseline,result))
        print("reference vs filtered",index,n1,"beams, max |delta Mij|/M11",peak(baseline,result))
