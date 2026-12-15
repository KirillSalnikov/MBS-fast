#!/usr/bin/env python3
"""Finite per-host priority queue; three independent jobs per physical GPU."""
from pathlib import Path
import json,os,subprocess,time,signal,fcntl,hashlib,shlex,sys
root=Path(__file__).resolve().parent
config=json.loads((root/'config.json').read_text());manifest=json.loads((root/'jobs.json').read_text())
lock=(root/'queue.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
assert hashlib.sha256(Path(config['binary']).read_bytes()).hexdigest()==config['binary_sha256']
assert hashlib.sha256((root/'arb1_planar_mbs.dat').read_bytes()).hexdigest()==manifest['geometry_sha256']
def atomic(p,d):
 t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,indent=2));os.replace(str(t),str(p))
old=json.loads((root/'status.json').read_text()) if (root/'status.json').exists() else {}
boot_id=Path('/proc/sys/kernel/random/boot_id').read_text().strip()
def proc_identity(pid):
 try:
  fields=Path('/proc/'+str(pid)+'/stat').read_text().split(') ',1)[1].split()
  return fields[19],fields[0]
 except (OSError,IndexError):return None
class AdoptedProcess:
 def __init__(self,record):
  self.pid=int(record['pid']);self.start=record['process_start'];self.output=Path(record['output']);self.returncode=None
  if record.get('boot_id')!=boot_id:raise RuntimeError('Cannot adopt across host reboot')
  actual=proc_identity(self.pid)
  if actual and actual[0]!=self.start:raise RuntimeError('PID was reused: '+str(self.pid))
 def poll(self):
  actual=proc_identity(self.pid)
  if actual and actual[0]==self.start and actual[1]!='Z':return None
  if self.returncode is None:
   try:done=json.loads((self.output/'fullauto_status.json').read_text()).get('status')=='converged'
   except (OSError,ValueError):done=False
   self.returncode=0 if done else 1
  return self.returncode
 def terminate(self):
  if self.poll() is None:os.kill(self.pid,signal.SIGTERM)
 def kill(self):
  if self.poll() is None:os.kill(self.pid,signal.SIGKILL)
 def wait(self,timeout=None):
  deadline=time.monotonic()+timeout if timeout is not None else float("inf")
  while self.poll() is None:
   if time.monotonic()>deadline:raise subprocess.TimeoutExpired('adopted process',timeout)
   time.sleep(.1)
  return self.returncode
adoption=json.loads((root/'adoption.json').read_text()) if (root/'adoption.json').exists() else {}
if any(x.get('state')=='running' for x in old.get('jobs',{}).values()) and '--adopt' not in sys.argv:
 raise RuntimeError('Running processes require --adopt and verified process identities')

def measured_rosette_slot(config, slot, job, records):
    import os
    import json
    from pathlib import Path
    policy = config.get('measured_rosette_smt', {})
    if policy.get('job') != job['id'] or '--rosette-joined' not in job['arguments']:
        return slot
    try:
        mem = next(int(line.split()[1]) // 1024 for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith('MemAvailable:'))
        floor = sum(int(config['environment'][k]) for k in ('MBS_HOST_MEM_BUDGET_MB', 'MBS_HOST_MEM_RESERVE_MB'))
        if mem < floor:
            return slot
        blocked = {n for j in records if j.get('state') == 'running' for n in j['cpus']}
        for directory in policy['comparison_directories']:
            folder = Path(directory)
            status = json.loads((folder/'state.json').read_text())
            pid = int(status['pid'])
            try:
                proc = Path('/proc', str(pid))
                argv = (proc/'cmdline').read_bytes().split(bytes([0]))
                if len(argv) > 1 and argv[1] == os.fsencode(str(folder/'driver.py')):
                    blocked.update(os.sched_getaffinity(pid))
            except (ProcessLookupError, FileNotFoundError):
                pass
        return measured_rosette_mask(slot, policy, blocked, os.sched_getaffinity(0))
    except (OSError, KeyError, IndexError, ValueError, StopIteration):
        return slot


def measured_rosette_mask(slot, policy, blocked, allowed):
    base = set(slot['cpus'])
    extra = set(policy['siblings'][str(slot['lane'])]) & set(allowed) - blocked
    if not base.isdisjoint(blocked) or not base <= set(allowed):
        return slot
    for threads in sorted(policy['threads'], reverse=True):
        if threads > len(base) and len(extra) >= threads-len(base):
            return dict(slot, cpus=sorted(base | set(sorted(extra)[:threads-len(base)])), threads=threads)
    return slot

state={'host':config['host'],'started':time.time(),'commit':config['commit'],'binary':config['binary'],'checkpoint':False,'tolerance':.04,'jobs':old.get('jobs',{}),'slots':config['slots']}
from queue_startup_health import can_launch,startup_failure
state['cuda_context_wait']=dict(old.get('cuda_context_wait',{}))
for j in manifest['jobs']:state['jobs'].setdefault(j['id'],{'state':'queued','index':j['index']})
for name in config.get('retry_failed_once',[]):
 record=state['jobs'].get(name,{})
 if record.get('state')=='failed' and not record.get('retry_attempt'):
  previous=dict(record);record.update(state='queued',retry_attempt=1,previous_attempt=previous)
  record['next_output']=str(root/'results'/(name+'_retry1'))
  record['next_log']=str(root/'logs'/(name+'_retry1.log'))
pending=[j for j in manifest['jobs'] if state['jobs'][j['id']]['state']=='queued'];active={};stopping=False
jobs_by_id={j['id']:j for j in manifest['jobs']}
for name,record in state['jobs'].items():
 if record.get('state')!='running':continue
 pinned=adoption.get('jobs',{}).get(name,{})
 if not record.get('process_start'):
  if pinned.get('pid')!=record['pid']:raise RuntimeError('Missing pinned identity for '+name)
  record.update(process_start=pinned['process_start'],boot_id=pinned['boot_id'])
 handle=AdoptedProcess(record);slot=record['slot'];assert slot not in active
 log=Path(record.get('log',str(root/'logs'/(name+'.log')))).open('a')
 active[slot]=(handle,jobs_by_id[name],log,record['started'])
 record['adopted']=True
state.update(adopted_jobs=len(active),supervisor_pid=os.getpid(),supervisor_schema=2)
atomic(root/'status.json',state)
commands=[]
def stop(sig,frame):
 global stopping
 stopping=True
signal.signal(signal.SIGTERM,stop);signal.signal(signal.SIGINT,stop)
try:
 while pending or active:
  if stopping:
   for p,_,_,_ in active.values():
    if p.poll() is None:p.terminate()
   pending=[]
  for slot in config['slots']:
   key=str(slot['gpu'])+'_'+str(slot['lane'])
   if key in active:
    p,j,log,started=active[key];rc=p.poll();s=state['jobs'][j['id']]
    out=Path(s['output']);f=out/'fullauto_status.json'
    if f.exists():
     try:
      d=json.loads(f.read_text());s['fullauto']={k:d.get(k) for k in ['status','round','combined_error95','counts_per_seed','phi','target_depth','evaluated_theta','controller_pid']};s['accuracy_updated_unix']=f.stat().st_mtime
     except (OSError,ValueError):pass
    if rc is not None:
     log.close();
     if rc!=0 and not stopping and not (out/'execution_progress.json').exists():
      startup_failure(state,s)
     s.update(state='converged' if rc==0 and s.get('fullauto',{}).get('status')=='converged' else 'stopped' if stopping else 'incomplete' if rc==0 else 'failed',returncode=rc,finished=time.time(),elapsed_seconds=time.time()-started);del active[key]
   if key not in active and pending and not stopping:
    if not can_launch(state,slot['gpu']):continue
    from shutil import disk_usage
    from tempfile import gettempdir
    paths=[str(root),config['environment'].get('TMPDIR') or gettempdir()]
    available_disk=min(disk_usage(path).free for path in paths)//1048576
    if available_disk < config['min_free_disk_mib']:
     state['admission_wait']={'reason':'free_disk_admission','free_mib':available_disk};continue
    j=pending.pop(0);record=state['jobs'][j['id']];out=Path(record.get('next_output',str(root/'results'/j['id'])));assert not out.exists(),'Refusing to overwrite '+str(out)
    slot=measured_rosette_slot(config,slot,j,state['jobs'].values())
    args=[str(root/'arb1_planar_mbs.dat') if x=='@geometry' else x for x in j['arguments']]+['--fullauto-gpus','0','--fullauto-dispatch-threads',str(slot['threads']),'--output',str(out)]
    cmd=[config['binary']]+args;env=os.environ.copy();env.update(config['environment']);env.update(CUDA_VISIBLE_DEVICES=str(slot['gpu']),OMP_NUM_THREADS=str(slot['threads']),OMP_THREAD_LIMIT=str(slot['threads']),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    started=time.time();log_path=Path(record.get('next_log',str(root/'logs'/(j['id']+'.log'))));log=log_path.open('w');p=subprocess.Popen(['taskset','-c',','.join(map(str,slot['cpus']))]+cmd,env=env,cwd=str(root),stdout=log,stderr=subprocess.STDOUT)
    active[key]=(p,j,log,started);state['jobs'][j['id']].update(state='running',pid=p.pid,slot=key,gpu=slot['gpu'],cpus=slot['cpus'],threads=slot['threads'],started=started,output=str(out),command=cmd,process_start=(proc_identity(p.pid) or ('exited','Z'))[0],boot_id=boot_id,log=str(log_path),binary_commit=config['commit'],binary_sha256=config['binary_sha256'],adopted=False)
    with (root/'commands.sh').open('a') as f:f.write('CUDA_VISIBLE_DEVICES='+str(slot['gpu'])+' taskset -c '+','.join(map(str,slot['cpus']))+' '+' '.join(shlex.quote(x) for x in cmd)+'\n')
  state.update(supervisor_pid=os.getpid(),updated=time.time(),state='stopping' if stopping else 'running' if active or pending else 'finished',pending=len(pending),active=len(active));atomic(root/'status.json',state)
  if active or pending:time.sleep(5)
except BaseException as error:
 state['supervisor_error']=repr(error)
 raise
finally:
 if active and not stopping:
  # A dispatcher crash must not kill checkpoint-free calculations.
  state.update(updated=time.time(),state='supervisor_failed',active=len(active))
  atomic(root/'status.json',state)
 else:
   for p,j,log,started in active.values():
    if p.poll() is None:p.terminate()
    try:p.wait(timeout=30)
    except subprocess.TimeoutExpired:p.kill();p.wait()
    log.close();state['jobs'][j['id']].update(state='stopped',returncode=p.returncode,finished=time.time())
   state.update(updated=time.time(),state='stopped' if stopping else 'finished',active=0);atomic(root/'status.json',state)
