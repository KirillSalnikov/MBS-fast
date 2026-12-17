"""Run on a configured campaign host. The portal supplies validated records over SSH stdin."""
import base64
import csv
import errno
import fcntl
import hashlib
import json
import math
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

UNIT = 'mbs-queue.service'
EXPECTED_BINARY = None
if 'upgraded' not in globals():
    from queue_control import with_queue_edits
    from runner_upgrade import upgraded, with_refinement
    REFINE_SOURCE=Path(__file__).with_name("refine_worker.py").read_text()

MAX_MATRIX = 16 * 1024 * 1024


def systemctl(*args):
    runtime = '/run/user/' + str(os.getuid())
    env = dict(os.environ, XDG_RUNTIME_DIR=runtime, DBUS_SESSION_BUS_ADDRESS='unix:path=' + runtime + '/bus')
    return subprocess.check_output(['systemctl', '--user'] + list(args), env=env, timeout=10,
                                   stderr=subprocess.PIPE, universal_newlines=True).strip()


def unit_state(ctl):
    fields = ['LoadState', 'ActiveState', 'MainPID', 'Restart', 'ExecStart']
    output = ctl('show', UNIT, *['--property=' + field for field in fields])
    return dict(line.split('=', 1) for line in output.splitlines() if '=' in line)


def read(path):
    with path.open() as fp:
        return json.load(fp)


def save_manifest(path, doc):
    with tempfile.NamedTemporaryFile(mode='w', dir=str(path.parent), delete=False) as fp:
        name = fp.name
        try:
            os.fchmod(fp.fileno(), path.stat().st_mode & 0o777)
            json.dump(doc, fp, indent=2, allow_nan=False)
            fp.write('\n')
            fp.flush()
            os.fsync(fp.fileno())
            os.replace(name, str(path))
            fd = os.open(str(path.parent), os.O_DIRECTORY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
        finally:
            if os.path.exists(name):
                os.unlink(name)


def take_lock(fd):
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return True
    except OSError as err:
        if err.errno not in (errno.EACCES, errno.EAGAIN):
            raise
        return False


def details(root, key, state, message='', **extra):
    return dict(state=state, retry=state in ('waiting', 'unavailable', 'missing'),
                detail=message, remote_id=key, job_id=key[4:],
                output=str(root / 'results' / key), log=str(root / 'logs' / (key + '.log')), **extra)


def snapshot(root, requests):
    manifest = read(root / 'jobs.json')
    rows = {j['id']: j for j in manifest['jobs']}
    if len(rows) != len(manifest['jobs']):
        raise ValueError('duplicate native job IDs')
    status = read(root / 'status.json')
    answers = {}
    for key, want in requests.items():
        row, current = rows.get(key), status['jobs'].get(key)
        if (row and (not row.get('lan_request_sha256') or
                     (want and any(row.get(k) != v for k, v in want.items())))) or (current and not row):
            answers[key] = details(root, key, 'conflict', 'Идентификатор уже занят другой записью.')
        elif current:
            native = current['state']
            allowed = ('queued', 'running', 'converged', 'failed', 'incomplete', 'stopped', 'cancelled')
            answers[key] = details(root, key, native if native in allowed else 'stopped',
                                   queue_state=native,
                                   progress=current.get('fullauto', {}), gpu=current.get('gpu'))
        elif row:
            answers[key] = details(root, key, 'waiting', 'Задание записано в манифест и ожидает чтения диспетчером.')
        else:
            answers[key] = details(root, key, 'missing')
        parent = (row or want or {}).get('lan_parent')
        if parent:
            answers[key]['output'] = str(Path(parent) / key)
        if current and current.get('output') and answers[key]['state'] != 'conflict':
            answers[key]['output'] = current['output']
    return manifest, rows, status, answers


def ready(root, unit, status, rows):
    if (root / 'operator.pause').exists():
        return 'Очередь приостановлена оператором.'
    expected = 'argv[]=/usr/bin/python3 ' + str(root / 'run_queue_v2.py') + ' --adopt ;'
    if unit.get('LoadState') != 'loaded' or expected not in unit.get('ExecStart', '') or unit.get('Restart') != 'no':
        return 'Настройки штатной службы изменились. Требуется проверка оператора.'
    if unit.get('ActiveState') != 'inactive' or unit.get('MainPID') != '0':
        return 'Штатный диспетчер занят или ожидает восстановления.'
    if status.get('state') != 'finished' or status.get('active') != 0:
        return 'Ожидается штатное завершение предыдущей очереди.'
    if any(v['state'] in ('queued', 'running') for v in status['jobs'].values()):
        return 'В очереди есть незавершённые задания.'
    for key in read(root / 'config.json').get('retry_failed_once', []):
        rec = status['jobs'].get(key, {})
        if rec.get('state') == 'failed' and not rec.get('retry_attempt'):
            return 'Штатная служба планирует повтор другой задачи.'
    if any(k not in status['jobs'] and not v.get('lan_request_sha256') for k, v in rows.items()):
        return 'В манифесте есть новые задания другой очереди.'
    return ''


def waiting(answers, pending, reason):
    for key in pending:
        answers[key].update(state='waiting', retry=True, detail=reason)
    return answers


def placement_key(row):
    if row.get('lan_priority') == 'front':
        return (0, -row['lan_batch'], row['lan_sequence'])
    if row.get('lan_sequence') is not None:
        return (2, row['lan_sequence'], 0)
    return (1, 0, 0)


def prepare_destination(root, key, row, answers):
    parent = Path(row.get('lan_parent', str(root / 'results')))
    try:
        if not parent.is_absolute() or '..' in parent.parts or os.path.realpath(str(parent)) != str(parent):
            raise ValueError('Укажите прямой абсолютный путь без символических ссылок.')
        parent.mkdir(parents=True, exist_ok=True)
        if not os.access(str(parent), os.W_OK | os.X_OK):
            raise ValueError('Нет прав записи в папку результатов.')
        if os.path.lexists(str(parent / key)) or os.path.lexists(answers[key]['log']):
            raise ValueError('Каталог результата или журнал уже существует.')
    except (ValueError, OSError) as error:
        answers[key].update(state='conflict', retry=False, detail=str(error))
        return False
    return True


def shape_blob(root, digest):
    if not re.fullmatch('[a-f0-9]{64}',digest):
        raise ValueError('invalid particle ID')
    folder = root/'lan_particles'/digest
    if os.path.realpath(str(folder))!=str(folder):
        raise ValueError('invalid particle directory')
    return folder/'source.particle'


def store_shape(root, op, requests):
    if len(requests)!=1:
        raise ValueError('one particle per request')
    digest, encoded = next(iter(requests.items()))
    dest = shape_blob(root,digest)
    if dest.is_symlink():
        raise ValueError('invalid particle cache path')
    if op=='particle_present':
        return dest.is_file() and hashlib.sha256(bounded(dest,8*1024*1024)).hexdigest()==digest
    data=base64.b64decode(encoded,validate=True)
    if len(data)>8*1024*1024 or hashlib.sha256(data).hexdigest()!=digest:
        raise ValueError('invalid particle content')
    dest.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=str(dest.parent),delete=False) as tmp:
        tmp.write(data)
        tmp.flush()
        os.fsync(tmp.fileno())
    os.replace(tmp.name,str(dest))
    return True


def link_job_shape(root,key,row):
    blob=shape_blob(root,row['lan_particle'])
    target=blob.parent/(key+'.particle')
    if row['arguments'][row['arguments'].index('--particle-file')+1]!=str(target) or blob.is_symlink():
        raise ValueError('invalid particle path')
    try:
        os.link(str(blob),str(target))
    except FileExistsError:
        if target.is_symlink() or (not target.samefile(blob) and hashlib.sha256(bounded(target,8*1024*1024)).hexdigest()!=row['lan_particle']):
            raise ValueError('particle file collision')


def update_manifest(root, requests, pending, manifest, rows, answers):
    next_index = 1 + max((j['index'] for j in manifest['jobs']), default=0)
    new = []
    for key in pending:
        if key not in rows and prepare_destination(root, key, requests[key], answers):
            if requests[key].get('lan_particle'):
                try:
                    link_job_shape(root,key,requests[key])
                except (ValueError,OSError) as exc:
                    answers[key].update(state='conflict',retry=False,detail='Файл частицы: '+str(exc))
                    continue
            new.append(dict(requests[key], index=next_index + len(new)))
    if new:
        # Keep operator edits to the existing order. Parts of a retried front batch
        # stay in sequence even when its first delivery only succeeded in part.
        for row in sorted(new, key=placement_key):
            if row.get('lan_priority') != 'front':
                manifest['jobs'].append(row)
                continue
            position = next((i for i, other in enumerate(manifest['jobs'])
                             if other.get('lan_edit') or placement_key(other) > placement_key(row)),
                            len(manifest['jobs']))
            manifest['jobs'].insert(position, row)
        save_manifest(root / 'jobs.json', manifest)


def install_refinement_worker(root):
    # The scheduler starts this separate helper per job. Refresh it before
    # making a new refinement visible, also when the scheduler is already live.
    path = root / 'lan_refine_v1.py'
    if path.is_file() and not path.is_symlink() and path.read_text()==REFINE_SOURCE:
        return
    with tempfile.NamedTemporaryFile(mode='w',dir=str(root),delete=False) as helper:
        helper.write(REFINE_SOURCE)
        helper.flush()
        os.fsync(helper.fileno())
    os.replace(helper.name,str(path))


def append(root, requests, ctl):
    # Serialize portal writers through acknowledgement without creating a lockfile on busy hosts.
    fd = os.open(str(root), os.O_RDONLY | os.O_DIRECTORY)
    try:
        _, rows, status, answers = snapshot(root, requests)
        pending = [k for k, r in answers.items() if r['state'] in ('missing', 'waiting')]
        if not pending:
            return answers
        if not take_lock(fd):
            return waiting(answers, pending, 'Другой запрос обновляет очередь.')
        manifest, rows, status, answers = snapshot(root, requests)
        unit = unit_state(ctl)
        live = (unit.get('ActiveState') == 'active' and unit.get('MainPID') == str(status.get('supervisor_pid'))
                and status.get('lan_queue_version') == 1 and status.get('state') == 'running')
        if live and not (root / 'operator.pause').exists():
            deferred=[k for k in pending if requests[k].get('lan_refinement') and status.get('lan_refine_version')!=1]
            waiting(answers,deferred,'Досчёт ожидает штатного завершения текущей очереди для подключения обработчика.')
            pending=[k for k in pending if k not in deferred]
            if any(requests[k].get('lan_refinement') for k in pending):
                install_refinement_worker(root)
            update_manifest(root, requests, pending, manifest, rows, answers)
            outstanding = [k for k in pending if answers[k]['state'] in ('missing','waiting')]
            return waiting(answers, outstanding, 'Диспетчер примет задачу при ближайшем опросе.')
        reason = ready(root, unit, status, rows)
        if reason:
            return waiting(answers, pending, reason)
        # The native controller holds queue.lock for its entire lifetime.
        with (root / 'queue.lock').open('rb') as lock:
            if not take_lock(lock.fileno()):
                return waiting(answers, pending, 'Штатная очередь занята.')
            manifest, rows, status, answers = snapshot(root, requests)
            pending = [k for k, r in answers.items() if r['state'] in ('missing', 'waiting')]
            if not pending:
                return answers
            reason = ready(root, unit_state(ctl), status, rows)
            if reason:
                return waiting(answers, pending, reason)
            if any(requests[k].get('lan_parent') for k in pending):
                runner = root / 'run_queue_v2.py'
                source = runner.read_text()
                refinement=any(requests[k].get('lan_refinement') for k in pending)
                if refinement or "state['lan_edit_version']=1" not in source:
                    try:
                        updated = with_queue_edits(upgraded(source))
                        if refinement:
                            updated = with_refinement(updated)
                            install_refinement_worker(root)
                    except ValueError:
                        return waiting(answers, pending, 'Версия диспетчера требует обновления.')
                    with tempfile.NamedTemporaryFile(mode='w',dir=str(root),delete=False) as tmp:
                        tmp.write(updated)
                        os.fchmod(tmp.fileno(),runner.stat().st_mode & 0o777)
                        tmp.flush()
                        os.fsync(tmp.fileno())
                    os.replace(tmp.name,str(runner))
            update_manifest(root, requests, pending, manifest, rows, answers)
        pending = [k for k in pending if answers[k]['state'] != 'conflict']
        if not pending:
            return answers
        # Starting an already active systemd unit is idempotent. Never call restart.
        if not (root / 'operator.pause').exists():
            ctl('start', '--no-block', UNIT)
        for _ in range(8):
            _, _, _, refreshed = snapshot(root, {k: requests[k] for k in pending})
            answers.update(refreshed)
            if all(r['state'] != 'waiting' for r in refreshed.values()):
                break
            time.sleep(.15)
        return answers
    finally:
        os.close(fd)


def bounded(path, limit):
    with path.open('rb') as fp:
        data = fp.read(limit + 1)
    if len(data) > limit:
        raise ValueError('matrix too large')
    return data


def grid_info(data):
    lines = iter(data.splitlines())
    header = next(lines, b'').split()
    expected = [b'ScAngle', b'2pi*dcos'] + [('M%d%d' % (i, j)).encode() for i in range(1, 5) for j in range(1, 5)]
    if header != expected:
        raise ValueError('invalid Mueller header')
    first, last, count = None, None, 0
    for line in lines:
        if not line.strip():
            continue
        values = list(map(float, line.split()))
        if len(values) != 18 or not all(math.isfinite(v) for v in values):
            raise ValueError('invalid Mueller row')
        theta = values[0]
        if last is not None and theta <= last:
            raise ValueError('unordered angles')
        if first is None:
            first = theta
        last = theta
        count += 1
    if not count:
        raise ValueError('empty matrix')
    return dict(rows=count, theta_min=first, theta_max=last)


def annotated_pole_source(path):
    """Read the published value_source of the 180° row, even on large grids."""
    if not path.is_file() or path.resolve() != path:
        return None
    try:
        with path.open('rb') as stream:
            header = stream.readline(8192).decode().strip().split(',')
            if 'theta_deg' not in header or 'value_source' not in header:
                return None
            stream.seek(max(0, os.fstat(stream.fileno()).st_size - 8192))
            last = stream.read().rstrip().splitlines()[-1].decode().split(',')
        if float(last[header.index('theta_deg')]) == 180:
            source = last[header.index('value_source')]
            if source in ('direct', 'interpolated', 'direct_bin'):
                return source
    except (IndexError, ValueError, OSError):
        pass
    return None


def matrix(root, key, lan_only):
    rows = [j for j in read(root / 'jobs.json')['jobs'] if j['id'] == key]
    jobs = read(root / 'status.json')['jobs']
    record = jobs.get(key, {})
    if len(rows) != 1 or (lan_only and not rows[0].get('lan_request_sha256')):
        return None
    state = record.get('state')
    if state not in ('converged', 'running', 'incomplete', 'failed', 'stopped') or not record.get('output'):
        return None
    output = Path(record['output'])
    if (output.parent != Path(rows[0].get('lan_parent', str(root / 'results')) if rows[0].get('lan_request_sha256') else root / 'results') or not (output.name == key or output.name.startswith(key + '_'))
            or output.resolve() != output or not output.is_dir()
            or any(j != key and z.get('output') == str(output) for j, z in jobs.items())):
        return None
    final = output / 'mueller_fullauto.dat'
    accepted = None
    if state == 'converged' and record.get('acceptance_kind') == 'user_threshold_override':
        receipt = output / 'user_acceptance.json'
        if str(receipt) != record.get('operator_acceptance_file') or not receipt.is_file() or receipt.resolve() != receipt:
            return None
        accepted = json.loads(bounded(receipt, 256 * 1024).decode())
        folder = output / 'operator_accepted_6pct'
        path = folder / 'mueller_fullauto.dat'
        error = accepted.get('observed_error')
        threshold = accepted.get('requested_threshold')
        if not (path.is_file() and str(path) == record.get('matrix') == accepted.get('matrix')
                and accepted.get('job') == key and accepted.get('acceptance_kind') == record['acceptance_kind']
                and accepted.get('round') == record.get('accepted_round')
                and accepted.get('status') == 'converged'
                and isinstance(error, (float,int)) and error == record.get('accepted_error95')
                and threshold == record.get('accepted_threshold') == .06 and 0 <= error <= threshold):
            return None
        meta = dict(accepted, combined_error95=error)
        kind = 'final'
    elif state == 'converged' and final.is_file():
        metadata = output / 'fullauto_status.json'
        if not metadata.is_file() or metadata.resolve() != metadata:
            return None
        meta = json.loads(bounded(metadata, 1024 * 1024).decode())
        if meta.get('status') != 'converged':
            return None
        path, kind = final, 'final'
        error = meta.get('combined_error95')
    else:
        published = output / 'intermediate_current.json'
        if not published.is_file() or published.resolve() != published:
            return None
        meta = json.loads(bounded(published, 256 * 1024).decode())
        path = Path(meta['matrix'])
        if not path.is_absolute():
            path = output / path
        if (path.name != 'mueller_evaluated.dat' or path.parent.parent not in (output / 'round_snapshots', output / 'public_snapshots')
                or (meta.get('snapshot_folder') and Path(meta['snapshot_folder']) != path.parent)):
            return None
        kind = 'intermediate'
        error = meta.get('combined_output95')
    if path.resolve() != path or not path.is_file():
        return None
    data = bounded(path, MAX_MATRIX)
    grid = grid_info(data)
    digest = hashlib.sha256(data).hexdigest()
    if accepted and (accepted.get('matrix_sha256') != digest or accepted.get('full_rows') != grid['rows']
                     or accepted.get('theta_range') != [grid['theta_min'],grid['theta_max']]):
        raise ValueError('Accepted matrix does not match its receipt.')
    fields = ['round', 'combined_error95', 'combined_output95', 'target_depth', 'evaluated_theta', 'phi',
              'counts_per_seed', 'pass_streak', 'required_stable_passes', 'numerical_round_passed', 'converged',
              'phase', 'candidate', 'paired_depth_residual95','acceptance_kind','requested_threshold','original_epsilon']
    progress = {k: meta[k] for k in fields if k in meta}
    error = float(error) if error is not None and math.isfinite(float(error)) else None
    integral_path = path.parent / 'mueller_fullauto_integrals.tsv'
    integral = {}
    if accepted and (accepted.get('integrals') != str(integral_path) or integral_path.resolve() != integral_path or
                     hashlib.sha256(bounded(integral_path,65536)).hexdigest() != accepted.get('integrals_sha256')):
        raise ValueError('Accepted integrals do not match their receipt.')
    if integral_path.is_file() and integral_path.resolve() == integral_path:
        try:
            table = list(csv.DictReader(bounded(integral_path, 65536).decode().splitlines(), delimiter='\t'))
            if len(table) == 1:
                for name, value in table[0].items():
                    try:
                        n = float(value)
                        if math.isfinite(n):
                            integral[name] = n
                    except (TypeError, ValueError):
                        if name in ('method','status','label'):
                            integral[name] = value
        except (OSError, UnicodeError, ValueError, csv.Error):
            pass
    return dict(kind=kind, pole_value_source=('direct' if kind=='intermediate' else annotated_pole_source(path.parent/'mueller_fullauto_annotated.csv')), filename=path.name, sha256=digest, round=meta.get('round'),
                error=error, error_percent=None if error is None else error * 100, output=str(output),
                source=str(path), integrals=integral, integral_source=str(integral_path) if integral else None, progress=progress, grid=grid, data=base64.b64encode(data).decode('ascii'))


def edit_pending(root, key, action, token):
    if action not in ('front','back','cancel') or not re.fullmatch('[a-f0-9]{32}', token):
        raise ValueError('Некорректное изменение очереди.')
    fd = os.open(str(root), os.O_RDONLY | os.O_DIRECTORY)
    try:
        if not take_lock(fd):
            return {'state':'retry', 'detail':'Сервер обновляет очередь.'}
        manifest = read(root/'jobs.json')
        status = read(root/'status.json')
        rows = manifest['jobs']
        row = next((job for job in rows if job['id']==key),None)
        record = status['jobs'].get(key,{})
        if row is None and not record:
            return {'state':'absent'}
        if record.get('lan_edit_ack') == token:
            return {'state':record.get('lan_edit_outcome')}
        if record.get('state') == 'cancelled' and action=='cancel':
            return {'state':'cancelled'}
        if row is None or row.get('transfer_to') or record.get('state') not in (None,'queued'):
            return {'state':'already_started_or_finished','detail':record.get('state','')}
        if row.get('lan_edit',{}).get('token') == token:
            return {'state':'retry','detail':'Изменение записано. Ожидается подтверждение диспетчера.'}
        if status.get('lan_edit_version') != 1:
            return {'state':'retry','detail':'Ожидается подключение управления очередью на сервере.'}
        row['lan_edit'] = {'action':action,'token':token}
        if action != 'cancel':
            rows.remove(row)
            rows.insert(0 if action=='front' else len(rows),row)
        save_manifest(root/'jobs.json',manifest)
        return {'state':'retry','detail':'Изменение записано. Ожидается подтверждение диспетчера.'}
    finally:
        os.close(fd)


def handle(root, host, op, requests, ctl=systemctl):
    config = read(root / 'config.json')
    if config['host'] != host or Path(config['campaign_root']) != root:
        raise ValueError('campaign identity mismatch')
    if op=='edit':
        if len(requests)!=1:raise ValueError('one job per change')
        key,edit=next(iter(requests.items()))
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}',key):raise ValueError('invalid job ID')
        return edit_pending(root,key,edit['action'],edit['token'])
    if op in ('check','append') and EXPECTED_BINARY and config.get('binary')!=EXPECTED_BINARY:
        raise ValueError('Путь бинарника в config.json кампании отличается от expected_binary портала.')
    if op in ('particle_present','particle_store'):
        return store_shape(root,op,requests)
    if op in ('matrix', 'native_matrix'):
        if len(requests) != 1:
            raise ValueError('one matrix per request')
        key = next(iter(requests))
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}', key) or (op == 'matrix' and not key.startswith('lan_')):
            raise ValueError('invalid matrix ID')
        return matrix(root, key, lan_only=op == 'matrix')
    if not 1 <= len(requests) <= 256 or any(not re.fullmatch(r'lan_[a-zA-Z0-9][a-zA-Z0-9_-]{0,79}', k) for k in requests):
        raise ValueError('invalid job IDs')
    if op in ('check','append'):
        for row in requests.values():
            launch=row.get('lan_refinement',{})
            if launch.get('depth_controller') and config['binary']!=launch['parent_binary']:
                raise ValueError('Версия решателя изменилась. Обновите сборку для выбора допуска глубины.')
    if op == 'append':
        return append(root, requests, ctl)
    _, _, _, answers = snapshot(root, requests)
    if op == 'check':
        for key, result in answers.items():
            if result['state'] in ('missing', 'waiting'):
                result.update(state='dry_run', retry=False, detail='Параметры проверены без записи в очередь.')
    return answers
