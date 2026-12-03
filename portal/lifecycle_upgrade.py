"""Integrate stop/restore with the existing per-host admission and adoption loops."""
from pathlib import Path

def upgraded_lifecycle(source):
    helpers=Path(__file__).with_name('lifecycle.py').read_text()
    if "state['lan_lifecycle_version']=2" in source:
        return source
    if "state['lan_lifecycle_version']=1" in source:
        start=source.index('"""One-job lifecycle primitives')
        end=source.index('try:\n manifest_stamp=None',start)
        source=source[:start]+helpers+'\n'+source[end:]
        source=source.replace("state['lan_lifecycle_version']=1","state['lan_lifecycle_version']=2")
        compile(source,'run_queue_v2.py','exec')
        return source
    def patch(old, new):
        nonlocal source
        if source.count(old)!=1:
            raise ValueError('Unknown scheduler site: '+old)
        source=source.replace(old,new)
    patch('try:\n manifest_stamp=None',helpers+"\ntry:\n manifest_stamp=None\n state['lan_lifecycle_version']=2\n state['checkpoint']=True")
    patch(' while pending or active or (not stopping and angular_windows.outstanding(state)):',' while manifest_stamp is None or pending or active or (not stopping and angular_windows.outstanding(state)):')
    patch('    consume_edits(fresh,pending,state)','    consume_edits(fresh,pending,state)\n    consume_lifecycle(fresh,pending,state,active,lambda:atomic(root/\'status.json\',state))')
    patch("else 'stopped' if stopping else", "else 'stopped' if stopping or s.get('operator_stop') else")
    if 'if rc!=0 and not stopping and' in source:
        patch('if rc!=0 and not stopping and', "if rc!=0 and not stopping and not s.get('operator_stop') and")
    patch("    if j.get('lan_parent') and", """    restoring=record.get('restore_attempt',False)
    if restoring and record['slot']!=key:
     pending.append(j);continue
    if not restoring and j.get('lan_parent') and""")
    patch("assert not out.exists(),'Refusing to overwrite '","assert restoring or not out.exists(),'Refusing to overwrite '")
    if '    if resuming:\n     checkpoint=out/' in source:
        patch('    if resuming:\n     checkpoint=out/', '    if resuming and not restoring:\n     checkpoint=out/')
    patch('    window_batch=None\n',"""    if not restoring and not locals().get('resuming',False):
     cmd=checkpoint_args(cmd)
    window_batch=None
""")
    patch("j.get('review_parent') and not j.get('lan_refinement'):", "j.get('review_parent') and '--checkpoint' not in cmd and not restoring and not j.get('lan_refinement'):")
    patch('    started=time.time();log_path=', """    if restoring:
     try:
      cmd,env=restore_command(record,env)
      if slot['gpu']!=record['gpu'] or not set(record['cpus']).issubset(os.sched_getaffinity(0)) or any(set(record['cpus']).intersection(state['jobs'][v[1]['id']].get('cpus',[])) for v in active.values()):
       pending.append(j);continue
      slot=dict(slot,cpus=record['cpus'],threads=record['threads'])
     except (OSError,ValueError,KeyError) as exc:
      record.update(state='stopped',reason=str(exc),restore_attempt=False);continue
     launch_commit=record['binary_commit'];launch_sha=record['binary_sha256']
    started=time.time();log_path=""")
    patch("log=log_path.open('w')","log=log_path.open('a' if restoring else 'w')")
    if "binary_commit=config['commit'],binary_sha256=config['binary_sha256']" in source:
        patch("binary_commit=config['commit'],binary_sha256=config['binary_sha256']", "binary_commit=launch_commit if restoring else config['commit'],binary_sha256=launch_sha if restoring else config['binary_sha256']")
    patch("cwd=str(root),stdout=log", "cwd=record.get('resume_cwd',str(root)) if restoring else str(root),stdout=log")
    patch("    out=Path(s['output']);f=out/", """    if rc is None and j.get('lan_refinement',{}).get('mode')=='fresh' and not direct(s):
     try:
      proc=Path('/proc')/str(p.pid)
      actual=[os.fsdecode(arg) for arg in (proc/'cmdline').read_bytes().split(bytes([0])) if arg]
      if actual and actual[0]==config['binary'] and os.readlink(str(proc/'exe'))==actual[0] and direct(dict(s,command=actual)):
       s['command']=actual
     except OSError:pass
    out=Path(s['output']);f=out/""")
    patch('    if window_batch:angular_windows.started',"""    record.update(operator_stop=False,restore_attempt=False)
    if restoring:
     record.pop('finished',None);record.pop('reason',None)
    if window_batch:angular_windows.started""")
    compile(source,'run_queue_v2.py','exec')
    return source
