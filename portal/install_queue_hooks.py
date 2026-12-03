"""Install portal queue controls on a compatible native scheduler. Dry run by default."""
import argparse
import hashlib
import inspect
import json

import lan_dispatch as dispatch
from queue_control import with_queue_edits
from runner_upgrade import upgraded, with_refinement
from lifecycle_upgrade import upgraded_lifecycle
from settings import CONFIG, SERVERS


def install_remote(root, unit, expected, source, helper, apply):
    import fcntl, hashlib, json, os, signal, stat, subprocess, sys, tempfile, time
    from pathlib import Path

    def replace(path, data, mode):
        with tempfile.NamedTemporaryFile(dir=str(path.parent), delete=False) as f:
            f.write(data); f.flush(); os.fchmod(f.fileno(),mode); os.fsync(f.fileno())
        os.replace(f.name,str(path))

    def identity(pid):
        try:
            fields=(Path('/proc')/str(pid)/'stat').read_text().rsplit(')',1)[1].split()
            return fields[19], fields[0]
        except FileNotFoundError:
            return '', ''

    def ctl(*args):
        return subprocess.check_output(['systemctl','--user']+list(args),env=env,
                                      stderr=subprocess.STDOUT,universal_newlines=True,timeout=10).strip()

    def wait(test):
        deadline=time.monotonic()+12
        while not test():
            if time.monotonic()>deadline:
                raise RuntimeError('Timed out while handing off the queue supervisor')
            time.sleep(.05)

    def readstate():
        return json.loads((root/'status.json').read_text())

    def main_pid():
        return int(ctl('show',unit,'--property=MainPID','--value'))

    runner=root/'run_queue_v2.py';worker=root/'lan_refine_v1.py'
    original=runner.read_bytes(); mode=stat.S_IMODE(runner.stat().st_mode)
    if hashlib.sha256(original).hexdigest()!=expected:raise ValueError('Runner changed; repeat preflight')
    compile(source,str(runner),'exec');compile(helper,str(worker),'exec')
    env=dict(os.environ,XDG_RUNTIME_DIR='/run/user/'+str(os.getuid()))
    env['DBUS_SESSION_BUS_ADDRESS']='unix:path='+env['XDG_RUNTIME_DIR']+'/bus'
    supported=lambda s: bool(s.get('lan_edit_version')==1 and s.get('lan_refine_version')==1)
    same=original==source.encode() and worker.exists() and worker.read_text()==helper
    pid=main_pid()
    if same and (pid==0 or supported(readstate())):return {'state':'current'}
    if not apply:return {'state':'ready','supervisor':pid}
    fd=os.open(str(root),os.O_RDONLY|os.O_DIRECTORY)
    fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
    watchdog=None
    paused=killed=False
    folder=Path(tempfile.mkdtemp(prefix='portal-hooks-',dir=str(root)))
    try:
        if original!=runner.read_bytes() or pid!=main_pid():raise ValueError('Scheduler changed during preflight')
        if pid:
            if (ctl('show',unit,'-p','KillMode','--value')!='process'
                or ctl('show',unit,'-p','Restart','--value')!='no'
                or str(runner)+' --adopt' not in ctl('show',unit,'-p','ExecStart','--value')):
                raise ValueError('Active scheduler cannot safely adopt its processes')
            ticks,phase=identity(pid)
            if not ticks or phase in ('T','t','Z'):raise ValueError('Supervisor not ready')
            # A remote SSH disconnect must never leave the supervisor suspended.
            guard="""import os,sys,signal,time,subprocess
from pathlib import Path
time.sleep(40)
try:
 s=(Path('/proc')/sys.argv[1]/'stat').read_text().rsplit(')',1)[1].split()
 if s[19]==sys.argv[2]:os.kill(int(sys.argv[1]),signal.SIGCONT)
except FileNotFoundError:subprocess.run(['systemctl','--user','start',sys.argv[3]])
"""
            watchdog=subprocess.Popen([sys.executable,'-c',guard,str(pid),ticks,unit],env=env,
                                      stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,start_new_session=True)
            os.kill(pid,signal.SIGSTOP);paused=True
            wait(lambda: identity(pid)[1]=='T')
        state=readstate()
        active={k:r for k,r in state['jobs'].items() if r.get('state')=='running'}
        if not pid and active:raise ValueError('Missing active scheduler; recover it first')
        pins={};boot=Path('/proc/sys/kernel/random/boot_id').read_text().strip()
        for k,r in active.items():
            ticks,phase=identity(r['pid'])
            if not ticks or ticks!=r.get('process_start') or r.get('boot_id')!=boot or phase in ('Z','T','t'):
                raise ValueError('Active job is changing; retry later')
            pins[k]=dict(pid=r['pid'],process_start=ticks,boot_id=boot)
        if pid:
            if state.get('supervisor_pid')!=pid:raise ValueError('Unexpected supervisor identity')
            children=(Path('/proc')/str(pid)/'task'/str(pid)/'children').read_text().split()
            if set(map(int,children))-{r['pid'] for r in active.values()}:raise ValueError('An unrecorded child is starting or stopping')
        (folder/'runner.before.py').write_bytes(original)
        if worker.exists():(folder/'worker.before.py').write_bytes(worker.read_bytes())
        replace(worker,helper.encode(),0o600);replace(runner,source.encode(),mode)
        if pid:
            replace(root/'adoption.json',json.dumps({'jobs':pins,'old_supervisor':pid,'created':time.time()}).encode(),0o600)
            os.kill(pid,signal.SIGKILL);killed=True;paused=False
            wait(lambda: main_pid()!=pid)
            ctl('reset-failed',unit);ctl('start',unit)
            wait(lambda: supported(readstate()) and readstate().get('supervisor_pid')==main_pid() and main_pid()>1)
            final=readstate()
            for key,record in pins.items():
                now=final['jobs'][key]
                if now['state']=='running' and (now['pid']!=record['pid'] or identity(now['pid'])[0]!=record['process_start']):
                    raise RuntimeError('Adoption failed for '+key)
        return {'state':'installed','adopted':len(pins),'backup':str(folder)}
    except BaseException:
        if (folder/'runner.before.py').exists():
            replace(runner,original,mode)
            saved=folder/'worker.before.py'
            if saved.exists():replace(worker,saved.read_bytes(),0o600)
        if killed and not main_pid():
            ctl('reset-failed',unit);ctl('start',unit)
        raise
    finally:
        if paused:os.kill(pid,signal.SIGCONT)
        if watchdog is not None:watchdog.terminate()
        os.close(fd)


def install(host, apply):
    root=dispatch.fleet_root_expression(host)
    old=dispatch.run_remote(host,"from pathlib import Path\nprint(("+root+"/'run_queue_v2.py').read_text(),end='')",35)
    source=upgraded_lifecycle(with_refinement(with_queue_edits(upgraded(old))))
    args=[SERVERS[host].get('queue_service', CONFIG['queue_service']),hashlib.sha256(old.encode()).hexdigest(),
          source,dispatch.REFINE_SOURCE,apply]
    code='from pathlib import Path\nimport json\n'+inspect.getsource(install_remote)
    code+='\nprint(json.dumps(install_remote('+root+',*'+repr(args)+')))'
    return json.loads(dispatch.run_remote(host,code,90))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hosts',nargs='+',choices=dispatch.HOSTS)
    parser.add_argument('--apply',action='store_true')
    options=parser.parse_args()
    for host in options.hosts:
        print(host,install(host,options.apply),flush=True)
