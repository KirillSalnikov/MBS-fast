"""Combine fresh, compatible review requests; one native PID per scheduler slot."""
import hashlib
import json
import os
from pathlib import Path
import tempfile
import runpy
import shutil


def stripped(j):
    args=list(j['arguments'])
    if any(args.count(k)!=1 for k in ('--theta-grid-file','--fullauto-theta-start','--fullauto','--method')) or args[args.index('--method')+1]!='po':
        return None
    if any(x in args for x in ('--fullauto-refine-window','--fullauto-theta-audit-count','--fullauto-layout','--output')):
        return None
    for key in ('--theta-grid-file','--fullauto-theta-start'):
        i=args.index(key);del args[i:i+2]
    return args


def plan(j,pending,state,cmd,out,script,excluded=()):
    if not j.get('review_parent_sha256') or not j.get('review_parent') or j.get('lan_refinement'):
        return None
    common=stripped(j)
    if common is None:return None
    rows=[]
    api=runpy.run_path(str(script))
    for other in [j]+list(pending):
        key=other['id'];record=state['jobs'][key]
        if (key in excluded or other.get('review_parent_sha256')!=j['review_parent_sha256']
            or other.get('review_parent')!=j['review_parent'] or other.get('lan_parent')!=j.get('lan_parent')
            or other.get('lan_refinement') or record.get('state')!='queued' or record.get('previous_attempt')
            or record.get('next_output') or stripped(other)!=common):continue
        output=out.parent/key
        if key!=output.name or os.path.lexists(str(output)) or record.get('group_leader') or record.get('restore_attempt'):continue
        args=other['arguments'];path=Path(args[args.index('--theta-grid-file')+1])
        try:angles=api['read_grid'](path)
        except (OSError,ValueError):continue
        if int(args[args.index('--fullauto-theta-start')+1])!=len(angles) or other.get('review_angles')!=[angles[0],angles[-1]]:continue
        if any(angles[0]<r['angles'][-1] and angles[-1]>r['angles'][0] for r in rows):continue
        rows.append(dict(id=key,output=str(output),angles=angles))
    if len(rows)<2 or j['id'] not in {r['id'] for r in rows}:return None
    rows.sort(key=lambda r:r['angles'][0])
    mark=hashlib.sha256(json.dumps([cmd[0],common,rows,j['review_parent_sha256']],sort_keys=True).encode()).hexdigest()
    folder=out.parent/('window_batch_'+mark[:20])
    return dict(members=rows,leader=j['id'],identity=mark,work=str(folder/'work'),script=str(script),parent=j['review_parent'],eps=float(common[common.index('--fullauto')+1]))


def prepare(batch,cmd):
    work=Path(batch['work']);folder=work.parent
    folder.mkdir(exist_ok=True)
    if work.exists():raise ValueError('existing grouped controller output')
    f=folder/'requested_theta.txt'
    angles=sorted({x for row in batch['members'] for x in row['angles']})
    content=''.join('%.17g\n'%x for x in angles)
    if f.exists() and f.read_text()!=content:raise ValueError('existing grouped grid differs')
    f.write_text(content)
    (folder/'request.json').write_text(json.dumps(batch,indent=2))
    cmd[cmd.index('--theta-grid-file')+1]=str(f)
    cmd[cmd.index('--fullauto-theta-start')+1]=str(len(angles))
    cmd[cmd.index('--output')+1]=str(work)
    return work


def batch_for(record):
    return record.get('checkpoint_window_batch') or record.get('window_batch')


def validate_restore(record):
    """Match the native command and exact union grid to the original group."""
    batch = record.get('checkpoint_window_batch')
    if not batch:
        return
    work = Path(batch['work'])
    grid = work.parent/'requested_theta.txt'
    cmd = record['command']
    angles = sorted({x for row in batch['members'] for x in row['angles']})
    if (str(work) != record['output'] or '--checkpoint' not in cmd
            or cmd[cmd.index('--output')+1] != str(work)
            or cmd[cmd.index('--theta-grid-file')+1] != str(grid)
            or cmd[cmd.index('--fullauto-theta-start')+1] != str(len(angles))
            or json.loads((work.parent/'request.json').read_text()) != batch
            or grid.read_text() != ''.join('%.17g\n' % x for x in angles)):
        raise ValueError('Group checkpoint does not match the saved angular windows')


def started(batch,pending,state,leader):
    # The leader owns the native command and checkpoint. Followers have neither.
    if '--checkpoint' in leader['command']:
        leader['checkpoint_window_batch'] = batch
    else:
        leader['window_batch'] = batch
    keys={r['id'] for r in batch['members']} - {batch['leader']}
    pending[:]=[j for j in pending if j['id'] not in keys]
    for key in keys:
        for field in ('finished','elapsed_seconds','returncode'):
            state['jobs'][key].pop(field,None)
        state['jobs'][key].update(state='grouped',group_leader=batch['leader'],shared_output=batch['work'],
                                  started=leader['started'],log=leader['log'],gpu=leader['gpu'],
                                  binary_commit=leader['binary_commit'],binary_sha256=leader['binary_sha256'])


def finish(batch,state,leader):
    members=batch['members'];work=Path(batch['work']);converged=leader['state']=='converged'
    if converged:
        group=work.parent/'windows'
        runpy.run_path(batch['script'])['publish'](work,group,[r['angles'] for r in members])
        summary=json.loads((group/'summary.json').read_text())
        for member,detail in zip(members,summary):
            dest=Path(member['output']);source=group/detail['window']
            assert detail['max_combined95']<=batch['eps'] and len(member['angles'])==detail['rows']
            proof=dict(group=batch['identity'],id=member['id'],group_work=str(work),
                       matrix_sha256=hashlib.sha256((source/'mueller.dat').read_bytes()).hexdigest(),window=detail)
            if dest.exists():
                if json.loads((dest/'window_receipt.json').read_text())!=proof or hashlib.sha256((dest/'mueller_fullauto.dat').read_bytes()).hexdigest()!=proof['matrix_sha256']:
                    raise ValueError('existing window output differs: '+str(dest))
                continue
            with tempfile.TemporaryDirectory(dir=str(dest.parent)) as t:
                export=Path(t)/'output';export.mkdir()
                shutil.copyfile(str(source/'mueller.dat'),str(export/'mueller_fullauto.dat'))
                os.link(str(export/'mueller_fullauto.dat'),str(export/'mueller_evaluated.dat'))
                shutil.copyfile(str(source/'accuracy.csv'),str(export/'mueller_fullauto_annotated.csv'))
                (export/'theta_support.csv').write_text(''.join('%.17g\n'%x for x in member['angles']))
                (export/'window_receipt.json').write_text(json.dumps(proof,indent=2))
                (export/'window_integrals.tsv').write_text('theta_min\ttheta_max\tangular_scattering_integral\n{theta_min}\t{theta_max}\t{angular_scattering_integral}\n'.format(**detail))
                status=dict(status='converged',combined_error95=detail['max_combined95'],evaluated_theta=detail['rows'],all_theta_direct=True,target_epsilon=batch['eps'],shared_controller=str(work),round=leader.get('fullauto',{}).get('round'))
                (export/'fullauto_status.json').write_text(json.dumps(status,indent=2));export.rename(dest)
    for member in members:
        record=state['jobs'][member['id']]
        record.update(state=leader['state'],finished=leader['finished'],returncode=leader['returncode'],
                      elapsed_seconds=leader['elapsed_seconds'],shared_output=str(work),group_leader=batch['leader'])
        if converged:
            record['output']=member['output']
            record['fullauto']=json.loads((Path(member['output'])/'fullauto_status.json').read_text())
        else:
            record['output']=str(work)


def complete(state,leader):
    batch=batch_for(leader)
    successful=leader['state'] in ('converged','publication_pending')
    saved=dict(leader,state='converged' if successful else leader['state'])
    try:
        finish(batch,state,saved)
        leader.pop('publish_retry_at',None)
        leader.pop('publish_error',None)
    except (OSError,ValueError,KeyError,AssertionError) as error:
        for member in batch['members']:
            state['jobs'][member['id']].update(state='publication_pending',shared_output=batch['work'])
        leader.update(publish_retry_at=__import__('time').time()+60,publish_error=repr(error))


def outstanding(state):
    return [s for s in state['jobs'].values() if batch_for(s) and s.get('state')=='publication_pending']
