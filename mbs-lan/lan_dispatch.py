"""Submit LAN jobs to the configured native campaign, preserving scheduler admission."""
import base64
import hashlib
import json
import re
from pathlib import Path

import particles
from queue_layout import default_parent
from parameters import SHAPE_BY_NAME, build_arguments

HERE = Path(__file__).resolve().parent
from settings import CONFIG, SERVERS, campaign
from ssh_transport import remote as _remote, root as _root

HOSTS = tuple(SERVERS)
REFINE_SOURCE=(HERE/'refine_worker.py').read_text()
CONTROL_SOURCE = (HERE / 'queue_control.py').read_text()
CONTROL_PRELUDE = CONTROL_SOURCE + '\nQUEUE_CONSUMER=' + repr(CONTROL_SOURCE.split('\ndef with_queue_edits(')[0]) + '\n'
REMOTE_SOURCE = CONTROL_PRELUDE + (HERE / 'runner_upgrade.py').read_text() + '\n' + (HERE / 'dispatch_remote.py').read_text() + '\nREFINE_SOURCE=' + repr(REFINE_SOURCE)


def run_remote(host, code, timeout=25):
    if host not in HOSTS:
        raise ValueError('Неизвестный сервер.')
    return _remote(host, code, timeout)


def fleet_root_expression(host):
    if host not in HOSTS:
        raise ValueError('Неизвестный сервер.')
    return _root(host)


def _remote_request(host, operation, requests):
    args = ', '.join((fleet_root_expression(host), repr(host), repr(operation), repr(requests)))
    setup = '\nUNIT = '+repr(SERVERS[host].get('queue_service', CONFIG['queue_service']))
    setup += '\nEXPECTED_BINARY = '+repr(SERVERS[host].get('expected_binary'))
    return json.loads(run_remote(host, REMOTE_SOURCE + setup + '\nprint(json.dumps(handle(' + args + ')))\n'))


def _key(job_id):
    if not isinstance(job_id, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,79}', job_id):
        raise ValueError('Недопустимый идентификатор задания.')
    return 'lan_' + job_id


def _record(host, key, params, placement=None):
    if '_refinement' in params:
        spec=params['_refinement']
        row=dict(id=key,host=host,shape=params['shape'],size_um=params['size_um'],wavelength_um=params['wavelength_um'],
                 ri=[params['ri_real'],params['ri_imag']],arguments=spec['args'],lan_refinement={k:v for k,v in spec.items() if k!='args'})
        if placement:
            row.update(lan_parent=placement['parent'],lan_priority=placement['priority'],lan_sequence=placement['sequence'],lan_batch=placement['batch'])
        row['lan_request_sha256']=hashlib.sha256(json.dumps(row,sort_keys=True).encode()).hexdigest()
        return row
    name = params.get('shape','droxtal')
    geom = '@geometry'
    if name == 'uploaded':
        geom = str(Path(campaign(host)) / particles.native_path(params.get('particle_id'),key))
    args = params.get('_argv') or build_arguments(params, backend='cuda', geometry_file=geom, host=host)
    size = next(f for f in SHAPE_BY_NAME[name]['fields'] if f['key'] == 'size_um')
    size_value = params.get('size_um')
    i = args.index('--ri')
    row = dict(id=key, host=host, shape=name, size_um=float(size['default'] if size_value in (None, '') else size_value),
               wavelength_um=args[args.index('--wavelength-um') + 1], ri=args[i + 1:i + 3], arguments=args)
    # Existing queue daemons can start a different verified build in an admitted
    # slot through the same per-job launcher used for fresh refinements.
    node=SERVERS.get(host,{})
    if '--fullauto-depth-percent' in args and node.get('depth_cuda_binary'):
        row['lan_refinement']=dict(mode='fresh',depth_controller=True,
            binary=node['depth_cuda_binary'],parent_binary=node['depth_cuda_parent'],
            sha256=node['depth_cuda_sha256'])
    if name == 'uploaded':
        row.update(lan_particle=params['particle_id'],particle_name=params.get('particle_name',''))
    # Replays with equivalent optical requests share one native ID and destination.
    if placement:
        from queue_layout import parent_path
        row.update(lan_parent=parent_path(placement['parent']),lan_priority=placement['priority'],
                   lan_sequence=placement['sequence'],lan_batch=placement['batch'])
    row['lan_request_sha256'] = hashlib.sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()
    return row


def _error(host, job_id, state, detail):
    return dict(host=host, job_id=job_id, remote_id='lan_' + str(job_id), output=None,
                log=None, state=state, retry=state == 'unavailable', detail=detail)


def dispatch_batch(host, jobs, *, launch=False, placements=None):
    """Validate a mapping of id -> params and append under one native lock on a drained host."""
    if host not in HOSTS or not isinstance(jobs, dict) or not 1 <= len(jobs) <= 256:
        raise ValueError('Нужны известный сервер и от одного до 256 заданий.')
    requests, answers = {}, {}
    for job_id, params in jobs.items():
        try:
            key = _key(job_id)
            requests[key] = _record(host, key, params, (placements or {}).get(job_id))
        except (ValueError, TypeError, KeyError, OverflowError) as err:
            answers[job_id] = _error(host, job_id, 'invalid', str(err))
    if launch:
        for digest in {r['lan_particle'] for r in requests.values() if r.get('lan_particle')}:
            try:
                if not _remote_request(host,'particle_present',{digest:None}):
                    data=particles.existing(digest).read_bytes()
                    if not _remote_request(host,'particle_store',{digest:base64.b64encode(data).decode('ascii')}):
                        raise ValueError('Контрольная сумма геометрии на сервере не совпадает.')
            except Exception:
                for key,row in list(requests.items()):
                    if row.get('lan_particle')==digest:
                        answers[key[4:]]=_error(host,key[4:],'unavailable','Ожидается доставка файла частицы на сервер.')
                        del requests[key]
    if requests:
        try:
            results = _remote_request(host, 'append' if launch is True else 'check', requests)
            for key in requests:
                answers[key[4:]] = dict(results[key], host=host)
        except Exception:
            # A timeout may follow a committed append. Replay only on this same host.
            for key in requests:
                answers[key[4:]] = _error(host, key[4:], 'unavailable', 'Нет подтверждения от сервера. Повторяем с тем же ID.')
    return answers


def dispatch(host, job_id, params, *, launch=False):
    return dispatch_batch(host, {job_id: params}, launch=launch)[job_id]


def status(host, job_id):
    key = _key(job_id)
    if host not in HOSTS:
        raise ValueError('Неизвестный сервер.')
    try:
        return dict(_remote_request(host, 'status', {key: None})[key], host=host)
    except Exception:
        return _error(host, job_id, 'unavailable', 'Нет подтверждения от сервера.')


def fetch_matrix(host, job_id):
    """Return immutable published matrix bytes, or None while no matrix is available."""
    return _fetch_matrix(host, _key(job_id), 'matrix')


def fetch_native_matrix(host, native_id):
    if not isinstance(native_id, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}', native_id):
        raise ValueError('Недопустимый идентификатор задания.')
    return _fetch_matrix(host, native_id, 'native_matrix')


def _fetch_matrix(host, key, operation):
    reply = _remote_request(host, operation, {key: None})
    if reply is not None:
        data = base64.b64decode(reply['data'], validate=True)
        if hashlib.sha256(data).hexdigest() != reply['sha256']:
            raise ValueError('Контрольная сумма матрицы не совпадает.')
        reply['data'] = data
    return reply


def edit_pending(host, key, action, token):
    return _remote_request(host, 'edit', {key:{'action':action,'token':token}})
