"""Run one native PO round. Check both early fallback paths and all Mueller entries."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


binary = (Path(sys.argv[1]) if len(sys.argv) > 1 else
          Path(__file__).resolve().parents[1] / 'cpu/bin/mbs_po_mpi').resolve()


def run(work, name, size, epsilon, mode):
    output = work / name
    args = [str(binary), '--method', 'po', '--backend', 'cpu', '--particle', '3',
            str(size * 28.147747952807222 / 89.13), str(size * 18.91304612023898 / 89.13),
            '--rosette-joined', '--symmetry', '2', '2', '--ri', '1.304', '0.000000183',
            '--wavelength-um', '.850', '--max-reflections', '4', '--cutoff-profile', 'off',
            '--fullauto', str(epsilon), '--fullauto-analytic-controls', mode,
            '--fullauto-rotation-symmetry', 'off', '--fullauto-mirror', 'off',
            '--fullauto-resources', 'off', '--fullauto-cutoffs', 'off',
            '--fullauto-final-checks', 'off', '--fullauto-pilot', '16',
            '--fullauto-initial', '16', '--fullauto-min-correction', '16',
            '--fullauto-max-rounds', '1', '--fullauto-theta-start', '5',
            '--scattering-grid', '0', '180', '2', '16', '--phi-points', '2',
            '--fullauto-theta-audit-count', '16', '--fullauto-workers', 'persistent',
            '--threads', '2', '--output', str(output), '--close']
    proc = subprocess.run(args, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env=dict(os.environ, OMP_NUM_THREADS='2', OMP_THREAD_LIMIT='2'), timeout=180)
    assert proc.returncode == 3, proc.stdout.decode(errors='replace')[-2000:]
    markers = [json.loads(line) for line in (output/'fullauto_history.jsonl').read_text().splitlines()]
    pilots = [e['data'] for e in markers if e['event'] == 'analytic_mean_pilot']
    assert all(e['additional_jobs'] == 0 and not e['production_accuracy_accepted'] for e in pilots)
    cal = json.loads((output/'calibration.json').read_text())
    if cal.get('single_phi_without_controls'):
        assert cal['selected_phi'] == 2 and cal['phi_candidates'] == []
        assert cal['score'] is None and cal['pilot_count'] == cal['validation_scrambles_per_phi'] == 0
        assert any(e['event'] == 'single_phi_without_controls' for e in markers)
    else:
        assert cal['phi_candidates'] and cal['validation_scrambles_per_phi'] == 8
    status = json.loads((output/'fullauto_status.json').read_text())
    assert cal['single_phi_without_controls'] == (not status['analytic_controls'])
    matrix = json.loads((output/'intermediate_current.json').read_text())['matrix']
    return pilots, status, np.loadtxt(matrix, skiprows=1)


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    for size, stage in [(89.13, 'phi_validation'), (1., 'dense_theta')]:
        pilots, status, matrix = run(work, f'auto_{size}', size, .001, 'auto')
        assert [p['stage'] for p in pilots if not p['keep_candidate']] == [stage]
        assert not status['analytic_controls']
        off, _, plain = run(work, f'plain_{size}', size, .001, 'off')
        assert not off and matrix.shape == plain.shape == (17, 18)
        np.testing.assert_array_equal(matrix[:, :2], plain[:, :2])
        np.testing.assert_allclose((matrix[:, 2:] - plain[:, 2:]) / plain[:, 2:3], 0, atol=1e-12)

    pilots, status, auto = run(work, 'retained', 1., .04, 'auto')
    assert all(p['keep_candidate'] for p in pilots) and len(pilots) == 2 and status['analytic_controls']
    forced, _, explicit = run(work, 'forced', 1., .04, 'on')
    assert not forced
    np.testing.assert_allclose((auto[:, 2:] - explicit[:, 2:]) / explicit[:, 2:3], 0, atol=1e-12)
print('PASS early rejection, dense-grid rejection, retained/explicit controls and all 16 elements')
