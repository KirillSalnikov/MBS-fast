"""Replay a rear-first run with the identical grid in ascending order."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from test_ice import commands


def unique(pairs):
    values = dict(pairs)
    assert len(values) == len(pairs), "duplicate field"
    return values


def compare(rear, front, backend):
    # CUDA combines partial amplitudes and Mueller elements with atomic
    # additions. Their order can differ even for repeated identical runs.
    # Always require identical angles, weights, depths and sample counts.
    for name, fixed in (("mueller_fullauto.dat", 2), ("theta_evaluated.csv", 1),
                        ("prism_counts.csv", 9), ("all_mueller_confidence.csv", 1),
                        ("normalized_mueller_confidence.csv", 1), ("angular_integrals.tsv", 3)):
        a = (rear / name).read_bytes()
        b = (front / name).read_bytes()
        if backend == "cpu" or name == "theta_evaluated.csv":
            assert a == b, name
            continue
        x, y = a.splitlines(), b.splitlines()
        assert x[0] == y[0] and len(x) == len(y) > 1, name
        peak = 0.
        for u, v in zip(x[1:], y[1:]):
            r = list(map(float, u.replace(b",", b" ").split()))
            s = list(map(float, v.replace(b",", b" ").split()))
            assert r[:fixed] == s[:fixed] and len(r) == len(s) > fixed, name
            assert all(map(math.isfinite, r+s)), name
            if name == "mueller_fullauto.dat":
                assert r[2] > 0 and s[2] > 0 and len(r) == 18
                for p, q in zip(r[2:], s[2:]):
                    peak = max(peak, abs(p-q)/r[2], abs(p/r[2]-q/s[2]))
            else:
                for p, q in zip(r[fixed:], s[fixed:]):
                    peak = max(peak, abs(p-q)/max(1., abs(p)))
        print(name, "max scaled difference", peak, flush=True)
        assert peak < 1.e-6, (name, peak)


def run(command, path, forward):
    result = subprocess.run(command + ["--output", str(path)], capture_output=True, timeout=900)
    assert result.returncode == 0, (result.stderr[-300:], result.stdout[-300:])
    for name in ("execution_progress.json", "fullauto_status.json"):
        state = json.loads((path / name).read_text(), object_pairs_hook=unique)
        assert state["status"] == "converged" and not state["checkpoint"]
        n = state["requested_theta"]
        assert n == state["evaluated_theta"] == state["accepted_theta"] == state["direct_theta"]
        assert n > 64 and not state["interpolated_theta"]
        pivot = state["theta_start_offset"]
        assert (pivot == 0) == forward
    log = (path / "fullauto_history.jsonl").read_text().splitlines()
    rounds = [json.loads(line, object_pairs_hook=unique) for line in log]
    blocks = [r["data"]["theta_index_range"] for r in rounds
              if r["event"] == "round_decision" and r["data"]["round_pass"]]
    indexes = [i for start, end in blocks for i in range(start, end + 1)]
    assert indexes == list(range(pivot, n)) + list(range(pivot)), blocks
    lines = (path / "mueller_fullauto.dat").read_text().splitlines()[1:]
    grid = [float(line.split()[0]) for line in lines]
    assert len(grid) == n and grid[0] == 160 and grid[-1] == 180
    assert all(x < y for x, y in zip(grid, grid[1:]))
    area = sum(float(line.split()[1]) for line in lines)
    assert abs(area - 2*math.pi*(1 + math.cos(math.radians(160)))) < 1.e-12
    print(path.name, n, blocks, flush=True)
    return grid


def check_prism_views(exe, root):
    """Keep the original proposal outside a guided prism interval, even in a mixed tile."""
    for label, h, d, lo, hi in (("plate", 12.33, 56.23, 6, 174),
                               ("column", 79.43, 55.6, 44, 124)):
        angles = [0., lo-.01, lo, 90., hi, hi+.01, 175., 179., 180.]
        grid = root / (label+".txt")
        grid.write_text("".join(str(t)+"\n" for t in angles))
        flags = [str(Path(exe).resolve()), "--prism-fem", "--prism-depth-tail", "--method", "po",
                 "--backend", "cuda", "--particle", "1", str(h), str(d), "--symmetry", "2", "6",
                 "--wavelength-um", ".532", "--ri", "1.3116", "1.4898e-9", "--fullauto", ".10",
                 "--trace-cutoff-jones", "1e-7", "--fullauto-checkpoint-seconds", "0",
                 "--fullauto-depth-max", "192", "--theta-grid-file", str(grid), "--threads", "3"]
        for guide in (False, True):
            folder = root / (label + ("-beams" if guide else "-prism"))
            args = flags + ([] if guide else ["--prism-classic-azimuth"])
            cmd = subprocess.run(args + ["--output", str(folder)], stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, timeout=240)
            assert cmd.returncode == 0, cmd.stdout[-1024:]
            state = json.loads((folder/"fullauto_status.json").read_text(), object_pairs_hook=unique)
            assert state["accuracy_resolved"] and state["direct_theta"] == len(angles)
            assert state["beam_azimuth"] is guide
            assert state["beam_azimuth_range"] == ([lo, hi] if guide else None)
            assert state["basal_pole_focus"] and not state["checkpoint"]
            assert "prism extended" in state["sampling"]
            assert ("beam azimuth" in state["sampling"]) == guide
            print(label, "beam azimuth", guide, "depth", state["target_depth"])


def check_mesh_views(exe, root):
    """An isolated rear band may have a different law from the adjacent view."""
    for label, args, lo, hi, side in [
            ("droxtal", "--particle 4 32.35 71.81 55 --symmetry 2 6".split(), 20, 175, 175),
            ("bullet", "--particle 2 110 46 --symmetry 1 6".split(), 21, 179, 173),
            ("file", ["--particle-file", str(root/"input.dat"), "--resize-dmax-um", "110",
                      "--symmetry", "1", "1", "--fullauto-mirror", "off"], 6, 172, None)]:
        grid = root / (label + ".txt")
        angles = sorted({0, lo-.01, lo, 90, 172.99, 173, hi, hi+.01, 180})
        grid.write_text("".join(str(t)+"\n" for t in angles))
        dest = root / (label + "-views")
        flags = [str(Path(exe).resolve()), "--prism-fem", "--prism-depth-tail", "--method", "po",
                 "--backend", "cuda", "--wavelength-um", ".532", "--ri", "1.3116", "1.4898e-9",
                 "--fullauto", ".10", "--phi-points", "32", "--trace-cutoff-jones", "1e-7",
                 "--fullauto-checkpoint-seconds", "0", "--fullauto-depth-max", "192",
                 "--theta-grid-file", str(grid), "--threads", "3", "--output", str(dest)]
        trial = subprocess.run(flags + args, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=300)
        assert trial.returncode == 0, trial.stdout[-1024:]
        state = json.loads((dest/"fullauto_status.json").read_text(), object_pairs_hook=unique)
        assert state["accuracy_resolved"] and state["direct_theta"] == len(angles)
        assert not state["checkpoint"] and not state["interpolated_theta"]
        assert state["beam_azimuth_range"] == [lo, hi]
        assert state["side_incidence_from_deg"] == side
        assert state["beam_azimuth_depth"] == (4 if label == "file" else 6)
        print(label, "beam and incidence", lo, hi, side, flush=True)


def main(exe, backend):
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        cmd = dict(commands(exe, backend, root))["bullet"]
        cmd[cmd.index("--fullauto-theta-range")+1] = "160"
        cmd[cmd.index("--fullauto")+1] = ".16"
        cmd += ["--prism-tile", "32"]
        rear, front = root / "rear", root / "front"
        angles = run(cmd + ["--prism-angle-auto"], rear, False)
        order = (rear / "prism_angular_control.csv").read_text().splitlines()[1:]
        assert [float(row.split(",")[0]) for row in order] == angles
        state = json.loads((rear / "fullauto_status.json").read_text())
        assert state["angular_auto_requested"] and state["angular_auto_scout_incidents"] > 0
        assert state["angular_auto_direct_rows"] + state["angular_auto_planned_rows"] == len(angles)
        grid = root / "angles.txt"
        grid.write_text("".join(format(t, ".17g") + "\n" for t in angles))
        assert angles == run(cmd + ["--theta-grid-file", str(grid)], front, True)
        compare(rear, front, backend)
        if backend == "cuda":
            check_prism_views(exe, root)
            check_mesh_views(exe, root)


if __name__ == "__main__":
    main(*sys.argv[1:])
