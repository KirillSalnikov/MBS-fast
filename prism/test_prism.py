"""Finite controller checks. No access to the site, queue, or user data."""
import csv
import json
import math
from pathlib import Path
import subprocess as sp
import sys
import tempfile
import time


def unique_fields(pairs):
    fields = dict(pairs)
    assert len(fields) == len(pairs), "duplicate field"
    return fields


def stop_during_cuda_round(exe, root):
    dest=root/'cancel'
    cmd=[exe,'--prism-fem','--prism-depth-tail','--method','po','--backend','cuda',
         '--particle','2','100','42.04','--symmetry','1','6','--wavelength-um','.4',
         '--ri','1.3194','0','--fullauto','.01','--fullauto-depth-max','192',
         '--fullauto-theta-range','0','180','--phi-points','32','--trace-cutoff-jones','1e-7',
         '--fullauto-checkpoint-seconds','0','--output',str(dest)]
    status=dest/'fullauto_status.json'
    with sp.Popen(cmd,stdout=sp.PIPE,stderr=sp.STDOUT) as p:
        try:
            limit=time.monotonic()+120
            while p.poll() is None and time.monotonic()<limit:
                if status.exists():
                    state=json.loads(status.read_text())
                    if state['status']=='evaluating' and state['round']>=1:
                        break
                time.sleep(.02)
            else:
                raise AssertionError('no active production round')
            start=time.monotonic()
            p.terminate()
            log,_=p.communicate(timeout=60)
            assert p.returncode==130,(p.returncode,log[-600:])
        finally:
            if p.poll() is None:
                p.kill()
                p.wait()
    final=json.loads(status.read_text())
    assert final['status']=='stopped' and not final['checkpoint'] and not final['accuracy_resolved']
    assert final['round']<=state['round']+1 and 'in_flight' not in final
    assert not (dest/'mueller_fullauto.dat').exists()
    assert {f.name for f in (dest/'work').iterdir()}=={'prism.lock'}
    print('CUDA stop after %.3f s, rounds %d -> %d' %
          (time.monotonic()-start,state['round'],final['round']))


def run_tests(exe, backend, progress=None):
    exe=str(Path(exe).resolve())
    args=[exe,'--prism-fem','--method','po','--backend',backend,
          '--particle','1','8.6','6.11','--ri','1.3194','0','--symmetry','2','6',
          '--fullauto','.16','--wavelength-um','.4','--fullauto-theta-range','0','0',
          '--phi-points','4','--prism-seed','8731','--pair-control','16',
          '--threads','3','--fullauto-depth-max','14','--checkpoint','--close']
    def cmd(directory,extra=(),rc=0,base=None):
        p=sp.run((args if base is None else base)+list(extra)+['--output',str(directory)],
                 stdout=sp.PIPE,stderr=sp.STDOUT,timeout=300,universal_newlines=True)
        assert p.returncode==rc,(p.returncode,rc,p.stdout[-1200:])
        return p.stdout
    def read(directory):
        a=json.loads((directory/'fullauto_status.json').read_text())
        assert a['status']=='converged' and a['combined_error95']<=a['epsilon']
        assert a['estimated_depth95']<=a['depth_budget']
        assert a['interpolated_theta']==0 and a['accepted_theta']==a['requested_theta']
        assert a['requested_theta']==a['evaluated_theta']
        x=(directory/'mueller_fullauto.dat').read_bytes()
        assert (directory/'mueller_evaluated.dat').read_bytes()==x
        assert len(x.splitlines())==a['requested_theta']+1
        for line in x.splitlines()[1:]:
            r=list(map(float,line.split()))
            assert len(r)==18 and r[2]>0 and all(math.isfinite(z) for z in r)
        with open(str(directory/'prism_counts.csv')) as f:
            s=list(csv.DictReader(f))
            assert len(s)==a['requested_theta'] and all(int(v['seeds'])==8 for v in s)
            assert all(float(v['combined95'])<=a['epsilon'] for v in s)
        assert all(json.loads(z).get('event') for z in (directory/'fullauto_history.jsonl').read_text().splitlines())
        return x
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        if progress:
            path=root/'cursor'
            raw=cmd(path,base=[progress]+[a for a in args[1:] if a!='--checkpoint'])
            m,early,busy,stopped=map(json.loads,raw.splitlines())
            assert m==early and 'in_flight' not in early
            assert busy.pop('in_flight')==dict(level=3,active_theta=1,joint=True,replicas=8,
                                             first_incidence=1024,next_incidence=1200,end_incidence=2048)
            for k in ('elapsed_seconds','unix_seconds'):
                assert busy.pop(k)>=m.pop(k)
            assert m==busy and busy['accepted_theta']==0 and not busy['accuracy_resolved']
            assert 'in_flight' not in stopped and stopped['status']=='stopped'
            assert not (path/'mueller_fullauto.dat').exists()
            assert not (path/'work'/'prism_fem_checkpoint').exists()
        for k,arg in [('--particle','10'),('--ri','bad'),('--method','go'),('--symmetry','1')]:
            invalid=args.copy()
            invalid[invalid.index(k)+(2 if k=='--ri' else 1)]='0.02' if k=='--ri' else arg
            cmd(root/'input',rc=2,base=invalid)
        cmd(root/'input',['--incoherent'],2)
        cmd(root/'input',['--prism-angle-rear'],2)
        cmd(root/'input',['--prism-angle-auto'],2)
        cmd(root/'input',['--prism-auto-orientations'],2)
        fresh=[s for s in args if s!='--checkpoint']
        cmd(root/'input',['--prism-angle-auto','--prism-angle-control'],2,base=fresh)
        cmd(root/'single-auto',['--prism-angle-auto'],base=fresh)
        read(root/'single-auto')
        one=json.loads((root/'single-auto'/'fullauto_status.json').read_text())
        assert one['angular_auto_requested'] and one['angular_auto_direct_rows']==1
        assert not one['angular_auto_scout_incidents'] and not one['angular_control_rows']
        cmd(root/'single-survey',['--prism-auto-orientations','--prism-facet-power'],base=fresh)
        other=json.loads((root/'single-survey'/'fullauto_status.json').read_text(),
                         object_pairs_hook=unique_fields)
        assert other['facet_power_requested'] and not one['facet_power_requested']
        assert other['angular_auto_requested'] and other['orientation_auto_requested']
        assert not other['common_azimuth_rows'] and not other['angular_auto_scout_incidents']
        plan=(root/'single-survey'/'prism_orientation_plan.csv').read_text().splitlines()
        assert len(plan)==2 and plan[1].endswith(',native,,0')
        notes=[json.loads(line) for line in (root/'single-survey'/'fullauto_history.jsonl').read_text().splitlines()]
        assert any(p['event']=='orientation_survey' and p['data']['regions']==[] for p in notes)
        cmd(root/'input',['--prism-angle-groups'],2)
        cmd(root/'input',['--prism-angle-levels','1','--prism-angle-groups'],2)
        cmd(root/'input',['--prism-field-blocks','--checkpoint'],2)
        for n in ('0','1','257','7.5'):
            cmd(root/'input',['--prism-azimuth-span',n],2)
        cmd(root/'input',['--prism-azimuth-span','128','--checkpoint'],2)
        cmd(root/'input',['--prism-azimuth-span','128','--prism-angle-auto'],2)
        cmd(root/'input',['--prism-angle-levels','2','--prism-angle-groups'],2)
        cmd(root/'input',['--prism-angle-levels','2','--prism-angle-rear'],2)
        for value in ('2049','8192','8193'):
            cmd(root/'input',['--prism-tile',value],2)
        for value in ('0','-1','1.5','4097'):
            cmd(root/'input',['--batch',value],2)
        cmd(root/'input',['--prism-independent-depth','--prism-join-depth'],2)
        cmd(root/'input',['--prism-independent-depth','--prism-short-pilot'],2)
        assert not (root/'input').exists()
        out=root/'ok'
        cmd(out)
        original=read(out)
        cmd(out,rc=2)
        assert original==read(out)
        limited=root/'limited'
        cmd(limited,['--batch','128'])
        read(limited)
        status=json.loads((limited/'fullauto_status.json').read_text())
        assert status['batch_limit']==128
        if backend=='cuda':
            assert 0<max(status['incident_batches'])<=128
        # Identical samples for screened and unscreened pilot levels cancel.
        # The two switches are independent and are part of the checkpoint.
        for mode,extra in [('join',['--prism-join-depth']),('short',['--prism-short-pilot']),
                           ('both',['--prism-join-depth','--prism-short-pilot'])]:
            pairdir=root/mode
            cmd(pairdir,extra)
            paired=read(pairdir)
            md=json.loads((pairdir/'fullauto_status.json').read_text())
            assert md['joint_depth_requested']==('--prism-join-depth' in extra)
            assert md['unscreened_pilot_only']==('--prism-short-pilot' in extra)
            p0,p1=[list(map(float,x.splitlines()[1].split()))for x in (original,paired)]
            assert p0[:2]==p1[:2]
            assert max(abs(x-y)for x,y in zip(p0,p1))/p0[2] < (5e-5 if backend=='cuda' else 5e-10)
            (pairdir/'mueller_fullauto.dat').unlink()
            cmd(pairdir,rc=2)
            cmd(pairdir,extra)
            assert read(pairdir)==paired
        # Only complete tiles are eligible. The copy is independent of its parent.
        source_idx=out/'work'/'prism_fem_checkpoint'
        old_index=source_idx.read_bytes()
        cmd(root/'child',['--prism-import-tiles',str(out)])
        assert read(root/'child')==original and source_idx.read_bytes()==old_index
        md=json.loads((root/'child'/'fullauto_status.json').read_text())
        assert md['imported_theta']==1 and md['imported_depth']==md['target_depth']
        (root/'child'/'mueller_fullauto.dat').unlink()
        cmd(root/'child')
        assert read(root/'child')==original
        changed=args.copy()
        changed[changed.index('--wavelength-um')+1]='.41'
        cmd(root/'wrong-parent',['--prism-import-tiles',str(out)],2,changed)
        assert not (root/'wrong-parent'/'mueller_fullauto.dat').exists()
        theta=root/'theta.txt'
        custom=args.copy()
        idx=custom.index('--fullauto-theta-range')
        del custom[idx:idx+3]
        custom+=['--theta-grid-file',str(theta)]
        for bad in ('', '# no samples', '0 1', '0\n0','0\n-1','nan','0\n180.1','0.1\n0.05','1\n2,0'):
            theta.write_text(bad)
            cmd(root/'input',rc=2,base=custom)
        theta.write_text('# degrees\n0\n 0.1 # detail\n\n0.4\n')
        cmd(root/'input',['--fullauto-theta-range','0','0.5'],rc=2,base=custom)
        cmd(root/'grid',base=custom)
        table=read(root/'grid')
        rows=[list(map(float,row.split())) for row in table.splitlines()[1:]]
        assert [x[0] for x in rows]==[0,.1,.4]
        assert abs(sum(x[1] for x in rows)-2*math.pi*(1-math.cos(math.radians(.4))))<1e-12
        # The file path and endpoints alone cannot identify a checkpoint.
        (root/'grid'/'mueller_fullauto.dat').unlink()
        theta.write_text('0\n0.2\n0.4\n')
        cmd(root/'grid',rc=2,base=custom)
        theta.write_text('0\n0.10\n0.4 # same angles\n')
        cmd(root/'grid',base=custom)
        assert read(root/'grid')==table
        loss=args.copy()
        loss[loss.index('--ri')+2]='.00042407'
        cmd(root/'loss',base=loss)
        lossy=read(root/'loss')
        assert lossy!=original
        meta=json.loads((root/'loss'/'fullauto_status.json').read_text())
        assert meta['ri']==[1.3194,.00042407] and meta['absorption_scheme']=='complex_fresnel_affine_path_centroid'
        (root/'loss'/'mueller_fullauto.dat').unlink()
        cmd(root/'loss',rc=2)
        cmd(root/'loss',base=loss)
        assert read(root/'loss')==lossy
        # Recreate an interrupted initial depth pilot. No unapproved depth
        # and no partially accepted rows are available on restart.
        (root/'loss'/'mueller_fullauto.dat').unlink()
        cp=root/'loss'/'work'/'prism_fem_checkpoint'
        head=' '.join(cp.read_text().split()[:2])+' 0 0 0 1 0 0 0 0 0'
        value=14695981039346656037
        for b in head.encode():
            value=((value^b)*1099511628211)&((1<<64)-1)
        cp.write_text(head+' '+('%016x'%value)+'\n')
        cmd(root/'loss',base=loss)
        replay=json.loads((root/'loss'/'fullauto_status.json').read_text())
        assert replay['resumed'] and replay['target_depth']>=6
        assert replay['depth_reference']==replay['target_depth']+2
        assert replay['pole_six_step_count']==0 and replay['depth_policy']=='local_pair'
        assert replay['requested_theta']==1 and replay['status']=='converged'
        # Reconstruct a process loss between the last durable tile and publication.
        (out/'mueller_fullauto.dat').unlink()
        changed=args.copy()
        changed[changed.index('--prism-seed')+1]='2174'
        cmd(out,rc=2,base=changed)
        cmd(out)
        assert read(out)==original and json.loads((out/'fullauto_status.json').read_text())['resumed']
        (out/'mueller_fullauto.dat').unlink()
        part=next((out/'work').glob('tile-*.bin'))
        part.write_bytes(part.read_bytes()[:-1])
        cmd(root/'corrupt-parent',['--prism-import-tiles',str(out)],2)
        assert not (root/'corrupt-parent'/'mueller_fullauto.dat').exists()
        cmd(out,rc=2)
        assert not (out/'mueller_fullauto.dat').exists()
        if backend=='cuda':
            cone=args.copy();cone[cone.index('--fullauto-theta-range')+2]='.4'
            cmd(root/'small',['--prism-tile','11'],base=cone)
            read(root/'small')
            stop_during_cuda_round(exe,root)
    print('prism fullauto checks passed on',backend)
if __name__=='__main__':run_tests(*sys.argv[1:])
