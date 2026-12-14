"""Reproduce the four sparse angles of the 63.1 um rosette on one CUDA GPU.

The short test uses the first 8 Sobol samples. Pass --full to replay all 64
orientations. The test only changes scheduling and the facet prefilter, never
the correction leg's off cutoff, optical data, orientation offsets, or angles.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


THETA = [156.9609079445145, 157.21059268600251, 157.34678436317782, 157.48297604035309]


def replay(binary, root, name, extra, env, n, expect_cuda_trace, expect_helpers):
    output = root / name
    cmd = [
        binary, '--method', 'po', '--backend', 'cuda', '--particle', '3',
        '18.760035621074366', '14.647016974135378', '--rosette-joined',
        '--ri', '1.3194', '0', '--wavelength-um', '0.400', '--symmetry', '2', '2',
        '--po-shadow-model', 'projected', '--po-trace-backend', 'cpu',
        '--cutoff-profile', 'off', '--sobol-seed', str(n), '71', '--threads', '16',
        '--close', '--haar-alpha', '--theta-grid-file', str(root / 'theta.csv'),
        '--phi-points', '32', '--profile-phases', '--orientation-pipeline',
        '--po-prepare-threads', '5', '--max-reflections', '14', '--output', str(output),
        '--no-text-reports',
    ] + extra
    run = subprocess.run(cmd, cwd=str(root), env=env, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, universal_newlines=True)
    if run.returncode:
        raise RuntimeError(run.stdout[-3000:])
    if ('GPU trace profile: disabled' not in run.stdout) != expect_cuda_trace:
        raise AssertionError('wrong implicit/explicit prefilter in ' + name)
    groups = sum(map(int, re.findall(r'root_trace_groups=(\d+)', run.stdout)))
    if (groups > 0) != expect_helpers:
        raise AssertionError('unexpected root split in %s (%d)' % (name, groups))
    with (output / (name + '_phase_timings.tsv')).open() as stream:
        timing = {r['phase']: float(r['seconds']) for r in csv.DictReader(stream, delimiter='\t')}
    if timing['gpu_diffraction_including_packing'] <= 0:
        raise AssertionError('no GPU diffraction in ' + name)
    print('%s processing=%.3fs wait=%.3fs groups=%d' %
          (name, timing['processing'], timing['pipeline_wait_for_prepared'], groups), flush=True)
    with (output / (name + '.dat')).open() as stream:
        next(stream)
        rows = [list(map(float, s.split())) for s in stream if s.strip()]
    if len(rows) != len(THETA):
        raise AssertionError('incomplete angular range')
    for angle, r in zip(THETA, rows):
        if (len(r) != 18 or not all(map(math.isfinite, r))
                or r[2] <= 0 or abs(r[0]-angle) > 1e-10):
            raise AssertionError('invalid result at theta=%g' % angle)
    return rows


def check(binary, n):
    env = {k: v for k, v in os.environ.items() if not k.startswith('MBS_')}
    env.update(OMP_DYNAMIC='FALSE', OMP_WAIT_POLICY='PASSIVE', OMP_THREAD_LIMIT='5',
               OMP_NUM_THREADS='5', MBS_TRACE_TREE_RESERVE='8192', MBS_GPU_BLOCK='64',
               MBS_HOST_MEM_BUDGET_MB='4096', MBS_CPU_TRACE_FINE_SCHEDULE='1',
               MBS_GPU_RECYCLE_PREPARED='1', MBS_DEEP_TRACE_INITIAL_CHUNK='4')
    fixed = ['--orientation-chunk', '1']
    with tempfile.TemporaryDirectory(prefix='mbs-sparse-') as name:
        root = Path(name)
        (root / 'theta.csv').write_text(''.join('%.17g\n' % a for a in THETA))
        expected = replay(binary, root, 'explicit_cpu', fixed + ['--no-gpu-trace-prefilter'],
                          dict(env, MBS_ROSETTE_ROOT_SPLIT='0'), n, False, False)
        for label, options, gpu, split in [('cpu_fixed', fixed, False, True),
                                            ('cpu_auto', [], False, True),
                                            ('explicit_gpu', fixed + ['--gpu-trace-prefilter'], True, False)]:
            actual = replay(binary, root, label, options, env, n, gpu, split)
            for x, y in zip(expected, actual):
                if x[:2] != y[:2]:
                    raise AssertionError('angle or weight changed')
                for i, (a, b) in enumerate(zip(x[2:], y[2:])):
                    if abs(a - b) / x[2] > 1e-5 or abs(a / x[2] - b / y[2]) > 1e-5:
                        raise AssertionError('%s theta=%g M%d%d' % (label, x[0], i//4+1, i%4+1))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary')
    parser.add_argument('--full', action='store_true')
    args = parser.parse_args()
    check(str(Path(args.binary).resolve()), 64 if args.full else 8)
