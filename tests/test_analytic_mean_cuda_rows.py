"""Check CUDA analytic means on dense, sliced and previously cached theta grids.

Run with --reference <previous-build> to add A/B/A timings. All command
outputs live in a temporary directory, independent of production caches.
"""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time


def values(path):
    with path.open() as f:
        header = next(f).split()
        rows = [tuple(map(float, s.split())) for s in f if s.strip()]
    assert rows and all(math.isfinite(x) for r in rows for x in r)
    return header, rows


def compare(original, actual):
    assert len(original) == len(actual)
    worst = 0.
    for a, b in zip(original, actual):
        assert len(a) == len(b) == 18 and a[0] == b[0] and min(a[2], b[2]) > 0
        for x, y in zip(a[2:], b[2:]):
            worst = max(worst, abs(x-y)/a[2], abs(x/a[2]-y/b[2]))
    return worst


def run(root, args, height, diameter, lo, hi, count):
    angles = [lo+(hi-lo)*i/(count-1) for i in range(count)]
    grid = root/'grid.txt'
    grid.write_text(''.join('%.17g\n' % x for x in angles))
    subset = sorted(set((0, 1, count//2, count-2, count-1)))
    selected = root/'subset.txt'
    selected.write_text(''.join('%.17g\n' % angles[i] for i in subset))

    def solve(label, binary, rows=grid, cache_name=None, share=None):
        output = root/label
        cache = root/((cache_name or label)+'.cache')
        cmd = [str(binary), '--method', 'po', '--backend', 'cuda', '--particle', '1',
               str(height), str(diameter), '--ri', '1.3116', '0', '--wavelength-um', '.532',
               '--max-reflections', '6', '--threads', str(args.threads), '--close',
               '--symmetry', '2', '6', '--sobol-seed', '64', '301', '--haar-alpha',
               '--mirror-gamma', '--phi-points', '8', '--theta-grid-file', str(rows),
               '--analytic-facet-average', '--analytic-shadow-control', 'circular',
               '--analytic-mean-threads', str(args.threads), '--analytic-mean-cache', str(cache),
               '--analytic-mean-reference-grid', str(grid), '--output', str(output)]
        env = dict(os.environ, MBS_ANALYTIC_LAZY_REFERENCE='1', MBS_ANALYTIC_MEAN_BACKEND='cuda',
                   MBS_ANALYTIC_BINNED_EDGES='0')
        env.pop('MBS_ANALYTIC_SHARED_RADIAL', None)
        if share is not None:
            env['MBS_ANALYTIC_SHARED_RADIAL'] = share
        start = time.monotonic()
        result = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True, timeout=600)
        elapsed = time.monotonic()-start
        assert result.returncode == 0, result.stdout[-2048:]
        assert 'Analytic mean CUDA fallback' not in result.stdout, result.stdout[-2048:]
        paired = 'Analytic mean paired edge rules: rows='
        if label == 'dense' and height >= 1000:
            assert paired in result.stdout, result.stdout[-2048:]
            reused = int(result.stdout.split(paired)[1].split()[0])
            assert 0 < reused <= count, reused
        if label in ('unshared', 'warm', 'sliced'):
            assert paired not in result.stdout
        if label == 'warm':
            assert 'missing=0' in result.stdout
        else:
            assert 'CUDA FP64 bounded tiles' in result.stdout, result.stdout[-2048:]
        mean = values(cache)
        mat = values(output/(label+'.dat'))[1]
        assert len(mat) == (len(subset) if rows == selected else count)
        return mean, mat, elapsed

    ref1 = solve('before', args.reference) if args.reference else None
    dense, matrix, elapsed = solve('dense', args.binary)
    ref2 = solve('after', args.reference) if args.reference else None
    alternative, mat2, _ = solve('unshared', args.binary, share='0')
    sliced, _, _ = solve('sliced', args.binary, rows=selected)
    warm, mat3, _ = solve('warm', args.binary, cache_name='dense')
    assert dense == warm == alternative
    assert len(dense[1]) == count
    assert [dense[1][k] for k in subset] == sliced[1]
    error = max(compare(matrix, m) for m in (mat2, mat3))
    record = dict(height=height, rows=count, candidate_seconds=elapsed)
    if ref1:
        assert ref1[0] == dense == ref2[0]
        error = max(error, compare(ref1[1], matrix), compare(ref2[1], matrix))
        record.update(reference_seconds=[ref1[2], ref2[2]])
    assert error <= 1.e-6, error
    record.update(mean_bitwise_equal=True, max_matrix_or_normalized_error=error)
    print(json.dumps(record), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--threads', type=int, default=4)
    args = parser.parse_args()
    args.binary = args.binary.resolve()
    if args.reference:
        args.reference = args.reference.resolve()
    for case in [(112.2, 73.72, 0, 180, 39), (1000., 220.1, 150, 180, 55)]:
        with tempfile.TemporaryDirectory(prefix='mbs-mean-cuda-') as name:
            run(Path(name), args, *case)
