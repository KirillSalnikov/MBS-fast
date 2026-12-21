# This read-only probe is also run on Python 3.6 hosts.
import csv
import hashlib
import re
import sys
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

r = CAMPAIGN_ROOT


def read(path):
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def cpu():
    fields = list(map(int, Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
    return sum(fields), fields[3] + fields[4]


def live_acceptance(name, rec):
    command = rec.get('command') or []
    running = rec.get('state') == 'running' and rec.get('pid')
    watched = running and config.get('rosette6_watch', {}).get(name) == [
        rec['pid'], rec.get('process_start')]
    # A migrated job may retain its original CLI tolerance for replay.
    # Only advertise the alternate acceptance rule if this exact controller
    # and job are explicitly opted in by the remote supervisor.
    key = rec.get('migration_key')
    imported = (key and name in config.get('rosette6_jobs', {}) and
                (running or (rec.get('state') == 'queued' and rec.get('restore_attempt'))) and
                "j['id']==" + repr(name) + " and s.get('migration_key')==" + repr(key) in runner)
    if '--rosette-joined' not in command or not (watched or imported):
        return {}
    # Use the same evaluator as the live queue. Published snapshot folders are immutable.
    match = re.search(r'import (rosette_accept_([a-f0-9]{10})) as rosette_matrix_accept', runner)
    if not match:
        return {}
    try:
        if hashlib.sha256((r/(match.group(1)+'.py')).read_bytes()).hexdigest()[:10] != match.group(2):
            return {}
        sys.path.insert(0, str(r))
        try:
            policy = __import__(match.group(1))
        finally:
            sys.path.pop(0)
        original = policy.launch_target(command)
        target = policy.TARGET
        if original == target:
            return {}
        result = dict(launch_target_percent=100*original, target_percent=100*target)
        if not running:
            return result
        out = Path(rec['output'])
        pub = read(out/'intermediate_current.json')
        if not pub.get('snapshot_folder') or 'combined_output95' not in pub:
            return dict(result, acceptance=dict(state='awaiting'))
        key = [rec['process_start'], pub['snapshot_folder'], pub['round'], match.group(1)]
        previous = cached_acceptance.get(name, {})
        if previous.get('cache_key') == key:
            return dict(result, acceptance=previous)
        folder, grid, direct_bound, output_bound = policy.budget(out, pub, original)
        gate = policy.angular_gate(out, folder, pub, grid, original)
        return dict(result, acceptance=dict(cache_key=key, round=pub['round'],
                    bound=max(direct_bound, output_bound), violations=gate.get('violations'),
                    angular_pass=gate['passed'], angular_reason=gate.get('reason'),
                    interpolation=gate.get('interpolation95'), state='evaluated'))
    except Exception:
        # A concurrent publication or an older evaluator should not hide host telemetry.
        return dict(result, acceptance=dict(state='unavailable')) if 'result' in locals() else {}


before = cpu()
started = time.monotonic()
mem = dict((l.split(':')[0], int(l.split()[1]) / 1024) for l in
           Path('/proc/meminfo').read_text().splitlines() if l.startswith(
               ('MemTotal:', 'MemAvailable:', 'SwapTotal:', 'SwapFree:')))
config = json.loads((r/'config.json').read_text())
if config['host'] != EXPECTED_HOST or Path(config['campaign_root']) != r:
    raise ValueError('campaign identity mismatch')
s = json.loads((r/'status.json').read_text())
runner = (r/'run_queue_v2.py').read_text()
manifest = {j['id']: j for j in read(r / 'jobs.json').get('jobs', [])}
queue_order = [k for k in manifest if s.get('jobs',{}).get(k,{}).get('state')=='queued']
positions = {key:i for i,key in enumerate(queue_order,1)}
jobs = []
for name, rec in s.get('jobs', {}).items():
    meta = manifest.get(name, {})
    a = rec.get('fullauto') or {}
    native_status = {}
    # Some scheduler versions retain accuracy but omit the depth decision.
    if rec.get('output') and (rec.get('state') in ('running','stopped') or
            (name.startswith('lan_') and rec.get('state') in ('converged','incomplete'))):
        path = Path(rec['output']) / 'fullauto_status.json'
        if not path.is_file():
            path = path.parent / 'work' / path.name
        native_status, _ = _live_json(path)
        if native_status:
            a = dict(a)
            for key in ('target_depth','depth_selection_fallback','automatic_depth','final_checks'):
                if key in native_status:
                    a[key] = native_status[key]
    row = dict(id=name,queue_position=positions.get(name), reason=rec.get('reason'),output=rec.get('output'), state=rec.get('state'), gpu=rec.get('gpu'), threads=rec.get('threads'),
               shape=meta.get('shape'), particle_name=meta.get('particle_name'),size=meta.get('size_um'), wave=meta.get('wavelength_um'),
               started=rec.get('started'), finished=rec.get('finished'), revision=rec.get('binary_commit'),
               depth_selection_fallback=a.get('depth_selection_fallback'), automatic_depth=a.get('automatic_depth'),
               final_checks=a.get('final_checks'),
               error=a.get('combined_error95'), n=a.get('target_depth'), phi=a.get('phi'),
               round=a.get('round'), rows=a.get('evaluated_theta'), counts=a.get('counts_per_seed'),
               phase=a.get('status'), error_time=rec.get('accuracy_updated_unix'))
    if rec.get('state') == 'running' and rec.get('output') and native_status:
        row['live'] = fullauto_live(path.parent, native_status, cached_angles.get(name))
        # Prefer the same controller file used for the diagnosis to the scheduler's
        # cached summary, which can still describe a previous round.
        for dst, src in [('error','combined_error95'),('phase','status'),('round','round'),
                         ('counts','counts_per_seed'),('phi','phi'),('rows','evaluated_theta')]:
            if src in native_status:
                row[dst] = native_status[src]
    if s.get('lan_lifecycle_version'):
        if rec.get('state') in ('running','stopped'):
            saved = checkpoint(rec)
            row.update(run_identity=attempt(rec), checkpoint_time=saved['time'] if saved else None,
                       can_stop=rec['state']=='running' and direct(rec),
                       can_resume=rec['state']=='stopped' and bool(saved) and direct(rec) and rec.get('resume_env') is not None)
            req=meta.get('lan_lifecycle',{})
            row['lifecycle_pending']=req.get('action') if req.get('token')!=rec.get('lifecycle_ack') or (rec.get('operator_stop') and rec['state']=='running') else None
            row['lifecycle_error']=rec.get('lifecycle_error')
        if rec.get('state')=='queued' and meta.get('lan_refinement',{}).get('mode') in (None,'fresh'):
            recovery=config.get('durable_resume',{})
            if rec.get('restore_attempt') or name==recovery.get('job'):
                row.update(planned_revision=rec.get('binary_commit') or recovery.get('commit'),planned_binary=(rec.get('command') or recovery.get('command') or [None])[0])
            else:
                row.update(planned_revision=config['commit'],planned_binary=config['binary'])
    if rec.get('state') == 'queued':
        row['output'] = rec.get('next_output') or str(Path(meta.get('lan_parent') or r/'results') / name)
    if rec.get('state') in ('running','stopped') and rec.get('output'):
        # The scheduler can launch a refinement wrapper. Read the actual solver
        # vector, excluding environment variables and all other controller data.
        root = Path(rec['output'])
        if (root/'work'/'controller_command.json').is_file():
            root = root/'work'
        launch = read(root/'controller_resume_command.json') or read(root/'controller_command.json')
        if isinstance(launch,dict) and launch.get('executable') and isinstance(launch.get('argv'),list) and all(isinstance(v,str) for v in launch['argv']):
            args = launch['argv']
            row['launch_argv'] = [launch['executable']]+args if args and args[0].startswith('-') else args
    if rec.get('command') and rec.get('state') != 'queued':
        if rec.get('started') and not row.get('launch_argv'):
            row['launch_argv'] = rec['command']
        row['binary_path'] = rec['command'][0]
    leader = s['jobs'].get(rec.get('group_leader'),{})
    if (rec.get('shared_output') and leader.get('shared_output')==rec['shared_output']
            and leader.get('started')==rec.get('started') and leader.get('command')):
        row.setdefault('launch_argv',leader['command'])
        row['group_leader'] = rec['group_leader']
    previous = rec.get('previous_attempt') or {}
    if isinstance(previous,dict) and previous.get('output') and previous.get('command'):
        row['previous_launch'] = {k:previous.get(k) for k in ('output','command','started')}
    row['transfer_from'] = meta.get('transfer_from')
    row['transfer_to'] = rec.get('transferred_to') or meta.get('transfer_to')
    if meta.get('resume_mode') in ('fresh', 'checkpoint', 'verified_jobs'):
        row['transfer_mode'] = meta['resume_mode']
        if row['transfer_mode'] == 'checkpoint' and 'adaptive=0' in (rec.get('migration_verification') or ''):
            row['transfer_mode'] = 'verified_jobs'
    if meta.get('review_angles'):
        row['angles'] = meta['review_angles']
    if name in s.get('extra_gpu_wave_wait', {}) and rec.get('state')=='queued':
        row['reason'] = s['extra_gpu_wave_wait'][name].get('reason')
    args=meta.get('arguments',[])
    row['mode'] = 'incoherent' if '--incoherent' in args else 'coherent'
    try:
        row['target_percent']=meta.get('lan_refinement',{}).get('percent',100*float(args[args.index('--fullauto')+1]))
        offset=args.index('--fullauto-theta-range')+1
        row['angles']=[float(args[offset]),float(args[offset+1])]
    except (ValueError,IndexError,TypeError):
        pass
    if rec.get('state') == 'running' and rec.get('started') is not None:
        row['elapsed_seconds'] = max(0, time.time() - rec['started'])
    elif rec.get('elapsed_seconds') is not None:
        row['elapsed_seconds'] = rec['elapsed_seconds']
    elif rec.get('finished') is not None and rec.get('started') is not None:
        row['elapsed_seconds'] = max(0, rec['finished'] - rec['started'])
    row.update(live_acceptance(name, rec))
    resume = checkpoint_phase(rec, meta.get('lan_lifecycle') or {})
    if resume:
        row['checkpoint_phase'] = resume
        if resume == 'queued':
            saved = checkpoint(rec)
            row['checkpoint_time'] = saved['time'] if saved else None
        if resume == 'loading':
            # The old process's progress files may survive a reboot.
            row.update(phase='checkpoint_restore', live={'phase':'checkpoint_restore'},
                       error=None, round=None, counts=None)
    jobs.append(row)
disks = []
for p in [Path('/'), r, Path('/mnt/mbs-data')]:
    if p.exists() and (p != Path('/mnt/mbs-data') or os.path.ismount(str(p))):
        d = shutil.disk_usage(str(p))
        v = os.statvfs(str(p))
        disks.append(dict(path=str(p), total=d.total, free=d.free,
                          percent=round(100*d.used/max(1,d.used+d.free),1),
                          inodes_free=v.f_favail, inodes_total=v.f_files))
btrfs = []
for allocation in Path('/sys/fs/btrfs').glob('*/allocation'):
    try:
        m = allocation/'metadata'
        btrfs.append(dict(devices=', '.join(p.name for p in (allocation.parent/'devices').iterdir()),
                          meta_used=int((m/'bytes_used').read_text()),meta_total=int((m/'total_bytes').read_text())))
    except (OSError,ValueError):
        pass
gpus = []
gpu_error = None
gpu_engine = None
try:
    host_tool = windows_gpu_tool()
    if not host_tool and blocked_device_query():
        gpu_error = 'Драйвер GPU не отвечает. Повторный опрос отложен.'
        raise OSError(gpu_error)
    tool = host_tool or (shutil.which('nvidia-smi') or '/usr/lib/wsl/lib/nvidia-smi', {})
    try:
        rows = read_gpu_csv(tool, 'index,name,utilization.gpu,memory.used,memory.total,'
                                  'temperature.gpu,power.draw,power.limit')
    except BlockingIOError:
        gpu_error = 'Windows ещё выполняет предыдущий опрос GPU.'
        gpu_engine = windows_engine_reading(host_tool)
        raise
    except subprocess.TimeoutExpired:
        gpu_error = 'Опрос GPU через Windows занимает больше 6 с.' if host_tool else 'Драйвер GPU не ответил за 6 с.'
        raise
    def num(x):
        try:return int(float(x.strip()))
        except (ValueError, OverflowError):return None
    for fields in csv.reader(rows.splitlines(),skipinitialspace=True):
        i,name,u,used,total,temp = fields[:6]
        power,limit = (fields[6:] + ['', ''])[:2]
        gpus.append(dict(index=num(i),name=name,util=num(u),used=num(used),total=num(total),
                         temp=num(temp),watts=num(power),limit_watts=num(limit)))
except (OSError,subprocess.SubprocessError,ValueError):
    gpu_error = gpu_error or 'Показания GPU недоступны.'
time.sleep(max(0, 0.5 - (time.monotonic()-started)))
end=cpu()
print(json.dumps(dict(cpu=round(100*(1-(end[1]-before[1])/max(1,end[0]-before[0])),1),
                      threads=os.cpu_count(), mem=mem, disks=disks,btrfs=btrfs,gpus=gpus,jobs=jobs,gpu_error=gpu_error,
                      gpu_engine=gpu_engine,
                      queue_updated=s.get('updated'),paused=(r/'operator.pause').exists(),
                      runner_sha256=hashlib.sha256(runner.encode()).hexdigest(),
                      binary=config.get('binary'), revision=config.get('commit'))))
