"""Bounded on-demand reads of one native campaign job and its published integral table."""
from collections import OrderedDict
from concurrent.futures import Future
from functools import lru_cache
import json
from pathlib import Path
import re
import threading
import time

import matrix_locations
from lan_dispatch import HOSTS, fleet_root_expression, run_remote

_SOURCE = Path(__file__).with_name('job_detail_remote.py').read_text()
_LOCK = threading.Lock()
_CACHE = OrderedDict()
_PENDING = {}


def get_detail(host, job_id, publication_path=None, *, stored_output=None):
    if host not in HOSTS or not isinstance(job_id, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}', job_id):
        raise ValueError('Неизвестный сервер или недопустимый идентификатор задания.')
    if publication_path is not None and (not isinstance(publication_path, str) or len(publication_path) > 1024
                                         or not Path(publication_path).is_absolute() or '..' in Path(publication_path).parts):
        raise ValueError('Некорректный путь публикации.')
    archived = matrix_locations.copied_attempt(host, job_id, output=stored_output, publication=publication_path)
    if stored_output is not None and not archived:
        raise KeyError(job_id)
    key = (host, job_id, publication_path, archived)
    with _LOCK:
        cached = _CACHE.get(key)
        if cached and cached[0] > time.monotonic():
            _CACHE.move_to_end(key)
            return cached[1]
        leader = key not in _PENDING
        pending = _PENDING.setdefault(key, Future())
    if not leader:
        return pending.result(timeout=22)
    try:
        args = ', '.join((fleet_root_expression(host), repr(host), repr(job_id), repr(publication_path), repr(archived)))
        code = _SOURCE + '\nprint(json.dumps(detail(' + args + '), ensure_ascii=False, allow_nan=False))'
        raw = run_remote(host, code, timeout=18)
        if len(raw.encode('utf-8')) > 1536 * 1024:
            raise ValueError('Превышен объём описания расчёта.')
        value = json.loads(raw)
        if value is None:
            raise KeyError(job_id)
        with _LOCK:
            _CACHE[key] = (time.monotonic() + 15, value)
            _CACHE.move_to_end(key)
            while len(_CACHE) > 80:
                _CACHE.popitem(last=False)
        pending.set_result(value)
        return value
    except BaseException as exc:
        pending.set_exception(exc)
        raise
    finally:
        with _LOCK:
            _PENDING.pop(key, None)


def live_angles(row):
    """The queue supplies the output path and timestamp. Clients only select a job."""
    live = row.get('live') or {}
    path = Path(row.get('output') or '')
    if (row['host'] not in HOSTS or not path.is_absolute() or '..' in path.parts
            or not live.get('published') or type(live.get('matrix_round')) is not int):
        raise KeyError('no published matrix')
    return _snapshot_angles(row['host'], str(path), bool(row.get('direct')),
                            live['published'], live['matrix_round'])


@lru_cache(maxsize=8)
def _snapshot_angles(host, path, direct, stamp, number):
    source = '\n'.join(Path(__file__).with_name(k).read_text()
                       for k in ('fullauto_progress.py','live_angles_remote.py'))
    args = repr((direct, stamp, number))
    code = source + '\nprint(json.dumps(live_points(Path(%r), *%s), allow_nan=False, separators=(",",":")))' % (path, args)
    raw = run_remote(host, code, timeout=18)
    if len(raw) > 8 * 1024 * 1024:
        raise ValueError('Snapshot too large')
    if raw.strip() == 'null':
        raise KeyError('no angle table')
    if raw.strip() == '{"changed":true}':
        raise FileNotFoundError('newer round')
    return raw
