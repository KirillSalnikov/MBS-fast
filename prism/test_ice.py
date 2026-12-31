"""Finite tests for the five-shape extended-order path, including negative cases."""
import csv
import json
import math
from pathlib import Path
import subprocess as sp
import sys
import tempfile


def commands(exe, backend, root):
    common = [str(Path(exe).resolve()), "--prism-fem", "--prism-depth-tail", "--method", "po",
              "--backend", backend, "--fullauto", ".08", "--fullauto-depth-max", "192",
              "--trace-cutoff-jones", "1e-7", "--fullauto-checkpoint-seconds", "0",
              "--fullauto-theta-range", "180", "180", "--phi-points", "4", "--pair-control", "8",
              "--wavelength-um", "1.55", "--ri", "1.2906", "0.00042407", "--threads", "3"]
    # A small off-axis convex tetrahedron with a known diameter sqrt(13).
    mesh=root / 'input.dat'
    verts=[(0,0,0),(1,0,0),(0,2,0),(0,0,3)]
    def face(ids):
        return '\n'.join(' '.join(map(str,verts[i])) for i in ids)+'\n'
    mesh.write_text('0\n0\n1 1\n\n'+'\n'.join(face(f) for f in [(0,2,1),(0,1,3),(0,3,2),(1,2,3)]))
    yield 'plate',common+'--particle 1 5.68060205757194 10 --symmetry 2 6'.split()
    yield 'column',common+'--particle 1 10 7 --symmetry 2 6'.split()
    yield 'bullet',common+'--particle 2 10 9.85 --symmetry 1 6'.split()
    yield 'droxtal',common+'--particle 4 32.35 71.81 5 --symmetry 2 6'.split()
    yield 'arb',common+['--particle-file',str(mesh),'--resize-dmax-um','10','--symmetry','1','1','--fullauto-mirror','off']


def check_mesh_azimuth(exe, root):
    grid=root/'detectors.txt'
    grid.write_text('0\n12\n50\n90\n160\n175\n179\n180\n')
    common=[str(Path(exe).resolve()), '--prism-fem', '--prism-depth-tail', '--method', 'po',
            '--backend', 'cuda', '--fullauto', '.05', '--fullauto-depth-max', '192',
            '--trace-cutoff-jones', '1e-7', '--fullauto-checkpoint-seconds', '0',
            '--theta-grid-file', str(grid), '--phi-points', '32', '--pair-control', '8',
            '--particle', '4', '32.35', '71.81', '31.55', '--symmetry', '2', '6',
            '--wavelength-um', '.532', '--ri', '1.3116', '1.4898e-9', '--threads', '3']
    for guide in (False,True):
        destination=root/('guided' if guide else 'uniform')
        cmd=common+([] if guide else ['--prism-uniform-azimuth'])+['--output',str(destination)]
        run=sp.run(cmd,capture_output=True,timeout=300)
        assert run.returncode==0,(run.stdout[-600:],run.stderr[-300:])
        p=json.loads((destination/'fullauto_status.json').read_text())
        assert p['accuracy_resolved'] and p['direct_theta']==8 and not p['checkpoint']
        assert p['beam_azimuth'] is guide and p['beam_azimuth_range']==([65,175] if guide else None)
        log=[json.loads(line) for line in (destination/'fullauto_history.jsonl').read_text().splitlines()]
        for event in ('depth_trial','round_decision'):
            flags=[r['data']['beam_azimuth'] for r in log if r['event']==event]
            assert flags and all(flag is guide for flag in flags)
        print('weighted azimuth',guide,'depth',p['target_depth'],'combined',p['combined_error95'],flush=True)


def main(exe, backend):
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)
        for tag,command in commands(exe,backend,root):
            destination = root / tag
            for extra in (['--checkpoint'],['--fullauto-depth-start','28']):
                run=sp.run(command + extra + ['--output', str(destination)], capture_output=True, timeout=30)
                assert run.returncode==2 and not destination.exists(), run.stderr
            cmd=command+['--output',str(destination)]
            run=sp.run(cmd,capture_output=True,timeout=600)
            assert run.returncode==0,(tag,run.stdout[-600:],run.stderr[-300:])
            p=json.loads((destination/'fullauto_status.json').read_text())
            assert p['habit']==tag and p['status']=='converged' and p['direct_theta']==1
            assert p['depth_reference']>=192 and p['depth_reference']>p['target_depth']
            assert p['depth_policy']=='extended_pair' and not p['checkpoint']
            assert p['basal_pole_focus'] == (tag in ('plate','column'))
            assert not p['plate_cone_focus']
            assert not p['beam_azimuth'] and p['beam_azimuth_range'] is None
            assert p['estimated_depth95']<=p['depth_budget'] and p['combined_error95']<=p['epsilon']
            assert all(a.name=='prism.lock' for a in (destination/'work').iterdir())
            history=[json.loads(line) for line in (destination/'fullauto_history.jsonl').read_text().splitlines()]
            records=[r['data'] for r in history if r['event'] in ('round_decision','depth_trial')]
            assert records and any(r['event']=='round_decision' for r in history)
            for record in records:
                assert len(record['incident_batches'])==len(record['batch_reductions'])==4
                assert min(record['incident_batches'])>0 and min(record['batch_reductions'])>=0
                capacity=record['facet_vertex_capacity']
                assert capacity in (16,48)
                assert (record['facet_widened_at_order']>=0)==(capacity==48)
            trials=[r['data'] for r in history if r['event']=='depth_trial']
            assert trials and trials[0]['samples_per_seed']==128
            for k,t in enumerate(trials):
                assert t['depth_budget']==p['depth_budget']
                assert t['samples_per_seed'] in (128,256,512,1024,2048)
                assert t['angle_samples_per_seed']==t['samples_per_seed']
                if t['decision']=='extend_uncertain_angles':
                    assert t['extend_theta_deg']==[180] and t['change']<=p['depth_budget']<t['paired_depth95']
                    nxt=trials[k+1]
                    assert nxt['depth']==t['depth'] and nxt['samples_per_seed']==2*t['samples_per_seed']
                else:
                    assert t['extend_theta_deg']==[]
                    assert t['passed']==(t['paired_depth95']<=p['depth_budget'])
            assert any(r['event']=='round_decision' and r['data']['round_pass'] for r in history)
            line=(destination/'mueller_fullauto.dat').read_text().splitlines()[-1]
            row=list(map(float,line.split()))
            assert len(row)==18 and row[0]==180 and row[2]>0 and all(map(math.isfinite,row))
            with (destination/'prism_counts.csv').open()as f:
                counts=next(csv.DictReader(f))
            assert int(counts['check_depth'])==p['depth_reference'] and int(counts['depth'])==p['target_depth']
            print(tag,p['target_depth'],p['depth_reference'],row[2],flush=True)
        if backend=='cuda':
            check_mesh_azimuth(exe,root)


if __name__=="__main__":
    main(*sys.argv[1:])
