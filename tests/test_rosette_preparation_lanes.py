#!/usr/bin/env python3
"""Exercise multi-span preparation with a deterministic one-orientation PO job."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def compute(binary, folder, split, ri, profile, part_order=1, whole=1):
    folder.mkdir()
    grid = folder / 'theta.csv'
    grid.write_text('150.077\n150.488\n')
    env = dict(os.environ, OMP_NUM_THREADS='4', OMP_THREAD_LIMIT='4',
               OMP_DYNAMIC='FALSE', OMP_WAIT_POLICY='PASSIVE',
               MBS_HOST_MEM_BUDGET_MB='2048', MBS_TRACE_TREE_RESERVE='8192',
               MBS_CPU_TRACE_FINE_SCHEDULE='1', MBS_ROSETTE_ROOT_SPLIT='1',
               MBS_ROSETTE_PART_ORDER=str(part_order),
               MBS_ROSETTE_WHOLE_APERTURE=str(whole),
               MBS_ROSETTE_PREPARE_LANES=str(split))
    command = [str(binary), '--method', 'po', '--backend', 'cpu', '--particle', '3',
               '152.49555958917017', '54.83577863906333', '--rosette-joined',
               '--ri', '1.3116', ri, '--wavelength-um', '0.532', '--symmetry', '2', '2',
               '--po-shadow-model', 'projected', '--po-trace-backend', 'cpu',
               '--cutoff-profile', profile, '--sobol-seed', '1', '71', '--threads', '4',
               '--close', '--haar-alpha', '--theta-grid-file', str(grid), '--phi-points',
               '1', '--mirror-gamma', '--profile-phases', '--max-reflections', '18',
               '--output', str(folder / 'out'), '--no-text-reports']
    result = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=100, check=True)
    log = result.stdout
    groups = int(re.search(r'root_trace_groups=(\d+)', log)[1])
    helpers = float(re.search(r'ray_helper_cpu_s=([\d.eE+-]+)', log)[1])
    totals = re.findall(r'(?:Candidate|Kept|Rejected) output beams: (\d+)', log)
    assert len(totals) == 3 and int(totals[1]) > 0, log
    if profile == 'off':
        assert groups > 1 and int(totals[0]) > 32768, log
        if 'thread_cpu_available=1' in log:
            assert (helpers > 0) == bool(split), log
    else:
        assert helpers == 0, log
    data = (folder / 'out' / 'out.dat').read_bytes()
    assert len(data.splitlines()) == 3
    return totals, data, (folder / 'out' / 'out_integrals.tsv').read_bytes()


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
            print('PASS', profile, ri, 'beams', test[0], 'matrix and integrals identical')


if __name__ == '__main__':
    main()
