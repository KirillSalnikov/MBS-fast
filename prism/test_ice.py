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
            assert p['estimated_depth95']<=p['depth_budget'] and p['combined_error95']<=p['epsilon']
            assert all(a.name=='prism.lock' for a in (destination/'work').iterdir())
            line=(destination/'mueller_fullauto.dat').read_text().splitlines()[-1]
            row=list(map(float,line.split()))
            assert len(row)==18 and row[0]==180 and row[2]>0 and all(map(math.isfinite,row))
            with (destination/'prism_counts.csv').open()as f:
                counts=next(csv.DictReader(f))
            assert int(counts['check_depth'])==p['depth_reference'] and int(counts['depth'])==p['target_depth']
            print(tag,p['target_depth'],p['depth_reference'],row[2],flush=True)


if __name__=="__main__":
    main(*sys.argv[1:])
