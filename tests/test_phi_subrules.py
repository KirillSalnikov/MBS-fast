#!/usr/bin/env python3
"""Validate --phi-subrules outputs against separate requests at each rule.

One seeded Haar Sobol request at --phi-points P with --phi-subrules writes
OUTPUT/phi_N/ for every smaller rule N. Each must match a separate request at
N with the same seed: all 16 Mueller elements and Mij/M11, every integral
column, and the analytic facet summary (setup timing excluded). The request's
own output at P must match a request at P without the option.

On the CPU the default tolerance is 1e-12 of M11. GPU kernels lay out work by
orientations x directions, so a GPU run only records its differences unless
--tolerance is given. Times of the shared and separate requests are recorded.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import time


def load_table(path):
    """Numeric rows of a whitespace table with one header line (plain Python: no numpy in WSL)."""
    with open(path) as stream:
        next(stream)
        return [[float(v) for v in line.split()] for line in stream if line.strip()]


def matrix_error(actual, reference):
    assert len(actual) == len(reference), (len(actual), len(reference))
    worst = 0.0
    for a, b in zip(actual, reference):
        assert a[:2] == b[:2], ('theta or 2pi*dcos columns differ', a[:2], b[:2])
        scale = max(abs(b[2]), 1e-30)
        for x, y in zip(a[2:], b[2:]):
            worst = max(worst, abs(x - y) / scale, abs(x / a[2] - y / b[2]))
    return worst


def integral_error(actual_path, reference_path):
    with actual_path.open() as a, reference_path.open() as b:
        rows_a = list(csv.DictReader(a, delimiter='\t'))
        rows_b = list(csv.DictReader(b, delimiter='\t'))
    assert len(rows_a) == len(rows_b) and rows_a and rows_a[0].keys() == rows_b[0].keys()
    worst, column = 0.0, ''
    for row_a, row_b in zip(rows_a, rows_b):
        for key in row_b:
            x, y = row_a[key], row_b[key]
            if x == y:
                continue
            try:
                u, v = float(x), float(y)
            except ValueError:
                raise AssertionError((key, x, y))
            error = abs(u - v) / max(abs(v), 1e-30)
            if error > worst:
                worst, column = error, key
    return worst, column


def facet_error(actual_path, reference_path):
    x, y = load_table(actual_path), load_table(reference_path)
    assert len(x) == len(y) and all(len(a) == len(b) for a, b in zip(x, y))
    worst = 0.0
    for a, b in zip(x, y):
        scale = max(abs(b[1]), 1e-30)
        for column, (u, v) in enumerate(zip(a, b)):
            if column != 9:  # 9 = setup_seconds, a timing, not a numerical result
                worst = max(worst, abs(u - v) / scale)
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--backend', default='cpu')
    parser.add_argument('--tolerance', type=float)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--count', type=int, default=512)
    parser.add_argument('--depth', type=int, default=8)
    parser.add_argument('--phi', type=int, default=64)
    parser.add_argument('--seed', type=int, default=11)
    parser.add_argument('--case', default='all')
    parser.add_argument('--extra', default='', help='extra worker options, space separated (for example "--po-trace-backend resident")')
    args = parser.parse_args()
    tolerance = args.tolerance if args.tolerance is not None else (1e-12 if args.backend == 'cpu' else None)
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    binary = str(args.binary.resolve())
    grid = output / 'angles.csv'
    grid.write_text(''.join(f'{t}\n' for t in range(0, 181, 5)))
    # Every rule P/2^k down to the smallest integer one (48 -> 3, 6, 12, 24).
    rules = []
    n = args.phi
    while n % 2 == 0:
        n //= 2
        rules.insert(0, n)
    base = [binary, '--method', 'po', '--backend', args.backend,
            '--particle', '1', '2', '1', '--wavelength-um', '.532',
            '--threads', str(args.threads), '--haar-alpha',
            '--max-reflections', str(args.depth), '--theta-grid-file', str(grid),
            '--profile-phases', '--close', '--sobol-seed', str(args.count), str(args.seed)] + args.extra.split()
    def controls(case):
        return ['--analytic-facet-average', '--analytic-shadow-control', 'circular',
                '--analytic-mean-cache', str(output / f'{case}_means.cache')]
    cases = [('coherent', ['--ri', '1.3116', '0']),
             ('controls_absorbing', ['--ri', '1.3116', '.001'] + controls('controls_absorbing')),
             ('mirror_controls', ['--ri', '1.3116', '0', '--mirror-gamma'] + controls('mirror_controls')),
             ('incoherent', ['--ri', '1.3116', '0', '--incoherent'])]
    records = []
    for name, extra in cases:
        if args.case != 'all' and args.case != name:
            continue
        seconds = {}

        def run(label, phi, flags):
            directory = output / f'{name}_{label}'
            command = base + extra + ['--phi-points', str(phi)] + flags + ['--output', str(directory)]
            (output / f'{directory.name}.args').write_text('\n'.join(command) + '\n')
            started = time.monotonic()
            with (output / f'{directory.name}.log').open('w') as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=900)
            seconds[label] = time.monotonic() - started
            return directory

        shared = run('shared', args.phi, ['--phi-subrules', ','.join(map(str, rules))])
        separate = {rule: run(f'phi{rule}', rule, []) for rule in rules + [args.phi]}
        comparisons = []
        for rule in rules + [args.phi]:
            reference = separate[rule] / separate[rule].name
            actual = (shared / shared.name) if rule == args.phi else (shared / f'phi_{rule}' / shared.name)
            result = dict(rule=rule,
                          all16_and_ratios=matrix_error(load_table(str(actual) + '.dat'),
                                                        load_table(str(reference) + '.dat')))
            result['integrals'], result['integral_column'] = integral_error(
                Path(str(actual) + '_integrals.tsv'), Path(str(reference) + '_integrals.tsv'))
            if '--analytic-facet-average' in extra:
                result['facet_summary'] = facet_error(Path(str(actual) + '_analytic_facets.tsv'),
                                                      Path(str(reference) + '_analytic_facets.tsv'))
            comparisons.append(result)
            if tolerance is not None:
                worst = max(result['all16_and_ratios'], result['integrals'], result.get('facet_summary', 0.0))
                assert worst <= tolerance, (name, result, tolerance)
        separate_rules = sum(seconds[f'phi{rule}'] for rule in rules + [args.phi])
        records.append(dict(case=name, seconds=seconds,
                            separate_all_rules_over_shared=separate_rules / seconds['shared'],
                            comparisons=comparisons))
        (output / 'comparison.json').write_text(json.dumps(dict(
            backend=args.backend, binary=binary, count=args.count, depth=args.depth, phi=args.phi,
            seed=args.seed, threads=args.threads, tolerance=tolerance, results=records), indent=2) + '\n')
    print(json.dumps(records, indent=2))
    print('PHI_SUBRULES_OK' if tolerance is not None else 'PHI_SUBRULES_RECORDED')


if __name__ == '__main__':
    main()
