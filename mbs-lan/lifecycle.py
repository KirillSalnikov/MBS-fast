"""One-job lifecycle primitives shared with native supervisors (Python 3.6)."""
import hashlib
import os
from pathlib import Path


def attempt(record):
    return '/'.join(str(record.get(k) or '') for k in ('boot_id', 'pid', 'process_start'))


def checkpoint(record):
    directory = record.get('output')
    if not directory or not Path(directory).is_absolute():
        return None
    for folder in (Path(directory)/'work', Path(directory)):
        try:
            file = folder/'fullauto_checkpoint.bin'
            stat = file.stat()
            if file.is_file() and stat.st_size:
                return dict(path=str(file), time=stat.st_mtime)
        except OSError:
            pass
        # Legacy fullauto commits its recovery index separately from the result matrix.
        if (folder/'memory_storage_v1.txt').exists():
            continue
        required=('configuration.txt','adaptive_checkpoint.tsv','requested_theta.csv','execution_tuning.tsv')
        try:
            if all((folder/name).is_file() and (folder/name).stat().st_size for name in required):
                file=folder/'adaptive_checkpoint.tsv'
                return dict(path=str(file),time=file.stat().st_mtime)
        except OSError:
            pass
    return None


def direct(record):
    cmd = record.get('command') or []
    output = next((flag for flag in ('--output','-o') if flag in cmd), None)
    if not output or '--fullauto' not in cmd or record.get('window_batch'):
        return False
    pos=cmd.index(output)+1
    return pos<len(cmd) and cmd[pos]==record.get('output')


def checkpoint_args(cmd):
    cmd = list(cmd)
    if '--fullauto' not in cmd:
        return cmd
    if '--checkpoint' not in cmd:
        cmd.append('--checkpoint')
    for key in ('--fullauto-checkpoint-seconds', '--fullauto_checkpoint_seconds'):
        if key in cmd and cmd[cmd.index(key)+1] == '0':
            cmd[cmd.index(key)+1] = '300'
    return cmd


def physics_env(name):
    return name.startswith(('MBS_', 'OMP_', 'CUDA_')) or name in ('LD_LIBRARY_PATH', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS')


def consume_lifecycle(fresh, pending, state, active, persist):
    for job in fresh:
        req = job.get('lan_lifecycle')
        rec = state['jobs'].get(job['id'])
        if not req or not rec or req['token'] == rec.get('lifecycle_ack'):
            continue
        rec.pop('lifecycle_error',None)
        if req['attempt'] != attempt(rec) or not direct(rec):
            rec['lifecycle_error'] = 'Попытка запуска изменилась.'
        elif req['action'] == 'stop' and rec['state'] == 'running':
            entry = active.get(rec['slot'])
            if entry and entry[1]['id'] == job['id'] and entry[0].poll() is None:
                try:
                    data = (Path('/proc')/str(entry[0].pid)/'environ').read_bytes()
                    env = dict(os.fsdecode(item).split('=', 1) for item in data.split(b'\0') if b'=' in item)
                    rec['resume_cwd'] = os.readlink('/proc/%d/cwd'%entry[0].pid)
                    rec['resume_env'] = {k:v for k,v in env.items() if physics_env(k)}
                    rec['operator_stop'] = True
                    persist()
                    entry[0].terminate()
                except OSError as exc:
                    rec['lifecycle_error'] = str(exc)
        elif req['action'] == 'resume' and rec['state'] == 'stopped' and checkpoint(rec) and rec.get('resume_env') is not None:
            rec.update(state='queued', restore_attempt=True, next_output=rec['output'], next_log=rec['log'])
            pending.append(job)
        else:
            rec['lifecycle_error'] = 'Состояние задачи или доступность чекпоинта изменились.'
        rec['lifecycle_ack'] = req['token']


def restore_command(record, env):
    cmd = record['command']
    if not direct(record) or not checkpoint(record):
        raise ValueError('Исходный чекпоинт недоступен.')
    if hashlib.sha256(Path(cmd[0]).read_bytes()).hexdigest() != record['binary_sha256']:
        raise ValueError('Изменился исходный бинарник.')
    env = {k:v for k,v in env.items() if not physics_env(k)}
    env.update(record['resume_env'])
    return list(cmd), env
