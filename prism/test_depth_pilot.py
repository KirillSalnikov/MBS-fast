"""Reproduce the 31.62 µm bullet case or check its completed output in place."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile


def validate(root, full):
    history = [json.loads(row) for row in (root/'fullauto_history.jsonl').read_text().splitlines()]
    steps = [r['data'] for r in history if r['event']=='depth_trial']
    assert steps[0]['depth']==26 and steps[0]['decision']=='shift_exceeds_budget'
    assert not steps[0]['extend_theta_deg'] and steps[0]['change']>.0025
    a,b=steps[1:3]
    assert a['depth']==b['depth']==40 and a['reference']==b['reference']==192
    assert a['change']<=.0025<a['paired_depth95'] and a['extend_theta_deg']==[60.]
    assert a['samples_per_seed']==128 and b['samples_per_seed']==256
    assert b['angle_samples_per_seed']==a['angle_samples_per_seed']+128
    assert b['passed'] and b['paired_depth95']<=.0025
    assert any(r['event']=='round_decision' for r in history)
    p=json.loads((root/'fullauto_status.json').read_text())
    assert not p['checkpoint'] and not any(f.name!='prism.lock' for f in (root/'work').iterdir())
    if not full:
        assert p['status']=='unresolved' and not (root/'mueller_fullauto.dat').exists()
    else:
        assert p['status']=='converged' and p['accuracy_resolved'] and p['epsilon']==.01
        assert p['direct_theta']==p['requested_theta']==6976 and not p['interpolated_theta']
        assert p['habit']=='bullet' and p['target_depth']==40 and p['depth_reference']==192
        assert p['H_um']==31.62 and p['D_um']==20.35 and p['wavelength_um']==.355
        with (root/'prism_counts.csv').open() as f:
            data=list(csv.DictReader(f))
        assert len(data)==6976
        for i,row in enumerate(data):
            assert math.isclose(float(row['theta_deg']),180.*i/6975,abs_tol=1.e-11)
            assert int(row['depth'])==40 and int(row['check_depth'])==192 and int(row['seeds'])==8
            assert 0<=float(row['paired_depth95'])<=.0025 and 0<=float(row['combined95'])<=.01
            assert int(row['depth_check_per_seed'])>=128
    print('Verified paired pilot at 60 degrees and', 'all 6976 angles' if full else 'publication guard')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--binary',type=Path)
    source.add_argument('--result',type=Path)
    parser.add_argument('--full',action='store_true',help='compute all 6976 angles on a CUDA device')
    args=parser.parse_args()
    if args.result:
        validate(args.result,True)
        return
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)/'output'
        cmd=[str(args.binary.resolve())]+(
            '--prism-fem --prism-depth-tail --backend cuda --method po --particle 2 31.62 20.35 '
            '--symmetry 1 6 --ri 1.3243 0 --wavelength-um 0.355 --phi-points 32 --fullauto .01 '
            '--fullauto-depth-max 192 --trace-cutoff-jones 1e-7 --fullauto-checkpoint-seconds 0 '
            '--fullauto-theta-range 0 180 --threads 3').split()+['--output',str(root)]
        if not args.full:
            grid=Path(work)/'probe.txt'
            grid.write_text('0\n60\n180\n')
            cmd+=['--theta-grid-file',str(grid),'--fullauto-max-rounds','1']
        run=subprocess.run(cmd)
        assert run.returncode==(0 if args.full else 3),run.returncode
        validate(root,args.full)


if __name__=='__main__':
    main()
