"""Exercise cached Sobol halves on a physical prism through the fullauto CLI."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile


def first_round(binary, root, tolerance):
    args = [
        str(binary), '--method', 'po', '--backend', 'cpu',
        '--particle', '1', '.2', '.1', '--ri', '1.3116', '0', '--wavelength-um', '1',
        '--max-reflections', '4', '--threads', '2', '--fullauto', tolerance,
        '--scattering-grid', '0', '180', '4', '16', '--phi-points', '4',
        '--fullauto-pilot', '32', '--fullauto-initial', '128', '--fullauto-min-correction', '32',
        '--fullauto-orientation-block', '32', '--fullauto-theta-start', '5',
        '--fullauto-max-rounds', '1', '--max-orientations', '1024',
        '--fullauto-analytic-controls', 'off', '--fullauto-resources', 'off',
        '--fullauto-cutoffs', 'off', '--fullauto-mirror', 'off',
        '--fullauto-rotation-symmetry', 'off', '--fullauto-final-checks', 'off',
        '--fullauto-storage', 'memory', '--output', str(root),
    ]
    result = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    assert result.returncode in (0, 3), result.stdout.decode(errors='replace')[-2000:]
    with (root / 'level_prefix_stability.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    early = []
    missing = set()
    for row in rows:
        n = int(row['count_per_seed'])
        key = (float(row['theta_deg']), int(row['depth']))
        if row['comparison_source'] == 'half_unavailable_below_floor':
            assert int(row['reference_count_per_seed']) == 0 and row['passed'] == '0'
            missing.add(key[0])
        if row['comparison_source'] != 'cached_half_below_floor':
            continue
        assert 2 * int(row['reference_count_per_seed']) == n < int(row['minimum_stable_count'])
        passed = float(row['paired_change95']) <= float(row['budget'])
        assert passed == (row['passed'] == '1')
        assert int(row['required_count']) == (n if passed else 2 * n)
        early.append(passed)
    with (root / 'joint_prefix_stability.csv').open() as stream:
        for row in csv.DictReader(stream):
            if float(row['theta_deg']) in missing:
                assert row['all_half_prefixes_available'] == '0' and row['passed'] == '0'
    assert missing and early
    return early


if __name__ == '__main__':
    binary = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        assert any(first_round(binary, root / 'loose', '.04'))
        assert not all(first_round(binary, root / 'tight', '.001'))
