#!/usr/bin/env python3
"""Validate ordered PO preparation with one owner and with a shared CPU team."""
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def compute(binary, folder, split, ri, profile, part_order=1, whole=1,
            team=0, threads=4, count=1, chunk=1, depth=18, extra=()):
    folder.mkdir()
    grid = folder / 'theta.csv'
    grid.write_text('150.077\n150.488\n')
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_THREAD_LIMIT=str(threads),
               OMP_DYNAMIC='FALSE', OMP_WAIT_POLICY='PASSIVE',
               MBS_HOST_MEM_BUDGET_MB='4096', MBS_TRACE_TREE_RESERVE='8192',
               MBS_ROSETTE_TEAM_LANES=str(team),
               MBS_CPU_TRACE_FINE_SCHEDULE='1', MBS_ROSETTE_ROOT_SPLIT='1',
               MBS_ROSETTE_PART_ORDER=str(part_order),
               MBS_ROSETTE_WHOLE_APERTURE=str(whole),
               MBS_ROSETTE_PREPARE_LANES=str(split))
    command = [str(binary), '--method', 'po', '--backend', 'cpu', '--particle', '3',
               '152.49555958917017', '54.83577863906333', '--rosette-joined',
               '--ri', '1.3116', ri, '--wavelength-um', '0.532', '--symmetry', '2', '2',
               '--po-shadow-model', 'projected', '--po-trace-backend', 'cpu',
               '--cutoff-profile', profile, '--sobol-seed', str(count), '71', '--threads', str(threads),
               '--orientation-chunk', str(chunk), '--po-prepare-threads', str(threads),
               '--close', '--haar-alpha', '--theta-grid-file', str(grid), '--phi-points',
               '1', '--mirror-gamma', '--profile-phases', '--max-reflections', str(depth),
               '--output', str(folder / 'out'), '--no-text-reports', *extra]
    result = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=100, check=True)
    log = result.stdout
    assert ('shared_root_team=1' in log) == bool(team), log
    if team and count == 1:
        assert 'shared_root_team=1 root_lanes=8' in log, log
    if team and threads == 12 and chunk == 4 and profile == 'off':
        assert 'shared_root_team=1 root_lanes=12' in log, log
    groups = int(re.search(r'root_trace_groups=(\d+)', log)[1])
    helpers = float(re.search(r'ray_helper_cpu_s=([\d.eE+-]+)', log)[1])
    totals = re.findall(r'(?:Candidate|Kept|Rejected) output beams: (\d+)', log)
    assert len(totals) == 3 and int(totals[1]) > 0, log
    if count == 1 and profile == 'off':
        assert groups > 1 and int(totals[0]) > 32768, log
        if 'thread_cpu_available=1' in log:
            assert (helpers > 0) == bool(split), log
    elif count == 1:
        assert helpers == 0, log
    data = (folder / 'out' / 'out.dat').read_bytes()
    assert len(data.splitlines()) == 3
    return totals, data, (folder / 'out' / 'out_integrals.tsv').read_bytes()


def compare_batches(reference, test):
    assert reference[0] == test[0]
    a, b = [v[1].decode().splitlines() for v in (reference, test)]
    assert a[0] == b[0]
    for raw, other in zip(a[1:], b[1:]):
        x, y = [list(map(float, s.split())) for s in (raw, other)]
        assert len(x) == len(y) == 18 and x[:2] == y[:2] and x[2] > 0
        assert all(abs(u-v) <= 1e-12*x[2] for u, v in zip(x[2:], y[2:]))
    a, b = [v[2].decode().split() for v in (reference, test)]
    assert len(a) == len(b)
    for x, y in zip(a, b):
        if x != y:
            assert math.isclose(float(x), float(y), rel_tol=1e-12, abs_tol=1e-15)


def main():
    binary = Path(sys.argv[1] if len(sys.argv) > 1 else 'bin/mbs_po').resolve()
    for profile, ri in [('off', '1.4898e-9'), ('off', '0'), ('off', '0.00042407'),
                        ('fast-trace', '1.4898e-9')]:
        with tempfile.TemporaryDirectory() as work:
            reference = compute(binary, Path(work) / 'general', 0, ri, profile, part_order=0, whole=0)
            ordered = compute(binary, Path(work) / 'one', 0, ri, profile, whole=0)
            assert ordered == reference, (profile, ri, 'arm order', reference[0], ordered[0])
            full = compute(binary, Path(work) / 'whole', 0, ri, profile)
            assert full == ordered, (profile, ri, 'full aperture', ordered[0], full[0])
            test = compute(binary, Path(work) / 'four', 1, ri, profile)
            assert test == reference, (profile, ri, reference, test)
            shared = compute(binary, Path(work) / 'eight', 1, ri, profile, team=1, threads=8)
            assert shared == reference, (profile, ri, reference, shared)
            print('PASS', profile, ri, 'beams', test[0], 'matrix and integrals identical')
    for chunk, depth, cut in [(2, 16, 'off'), (5, 14, 'off'), (7, 16, 'fast-trace'), (9, 14, 'balanced')]:
        with tempfile.TemporaryDirectory() as work:
            pair = [compute(binary, Path(work) / str(mode), 1, '1.4898e-9', cut,
                            team=mode, threads=8, count=16, chunk=chunk, depth=depth) for mode in (0, 1)]
            compare_batches(*pair)
            print('PASS shared team', chunk, depth, cut, 'matrix and integrals within 1e-12')
    for extra in [(), ('--ot-ping-distance', '1.75')]:
        with tempfile.TemporaryDirectory() as work:
            pair = [compute(binary, Path(work) / str(mode), mode, '1.4898e-9', 'off',
                            team=1, threads=12, count=8, chunk=4, depth=16, extra=extra)
                    for mode in (0, 1)]
            compare_batches(*pair)
            print('PASS 12 lanes, forward optical theorem', extra or 'default')


if __name__ == '__main__':
    main()
