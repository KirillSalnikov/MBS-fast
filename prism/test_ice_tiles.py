"""GPU regression with a convex multi-panel file whose pair pilot can use angular tiling."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile


def matrices(path):
    metadata = json.loads((path / "fullauto_status.json").read_text())
    assert metadata["status"] == "converged" and metadata["accuracy_resolved"]
    assert not metadata["checkpoint"] and not any(p.name != 'prism.lock' for p in (path / 'work').iterdir())
    assert metadata["interpolated_theta"] == 0
    assert metadata["requested_theta"] == metadata["direct_theta"]
    with (path / "mueller_fullauto.dat").open() as dat:
        next(dat)
        rows = [list(map(float, s.split())) for s in dat]
    assert len(rows) == metadata["direct_theta"]
    assert rows[0][0] == 0 and rows[-1][0] == 180
    assert all(len(a)==18 and a[2]>0 and all(map(math.isfinite, a)) for a in rows)
    return rows


def compare(auto, fixed):
    left, right = matrices(auto), matrices(fixed)
    assert len(left)==len(right)
    maximum = 0.
    for a, b in zip(left, right):
        assert a[:2] == b[:2]
        for x, y in zip(a[2:], b[2:]):
            maximum=max(maximum, abs(x-y)/b[2], abs(x/a[2] - y/b[2]))
    assert maximum < 1.e-5, maximum
    print(len(left), "angles, max deviation relative to M11 or in ratios", maximum)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("mesh", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)
        opt=[str(args.binary.resolve()), "--particle-file", str(args.mesh.resolve())]
        opt+=("--prism-fem --method po --backend cuda --resize-dmax-um 12.59 "
              "--symmetry 1 1 --fullauto-mirror off --wavelength-um 0.4 --ri 1.3194 0 "
              "--fullauto .01 --fullauto-theta-range 0 180 --phi-points 32 "
              "--fullauto-depth-max 192 --trace-cutoff-jones 1e-7 --prism-depth-tail "
              "--threads 3 --fullauto-checkpoint-seconds 0 --prism-precision mixed").split()
        for name, more in [("auto", []), ("fixed", ["--prism-tile","64"])]:
            subprocess.run(opt+more+["--output", str(root/name)], check=True)
        # Sparse charts can fit a full sweep. Still compare with the
        # deliberately narrow grid, including the partially filled last tile.
        for name in ("auto","fixed"):
            r=json.loads((root/name/"fullauto_status.json").read_text())
            assert r["theta_tile_limit"] >= (65 if name=="auto" else 1)
            if name=="fixed":
                assert r["theta_tile_limit"]==64 and r["requested_theta"]>64
        compare(root/"auto", root/"fixed")


if __name__=="__main__":
    main()
