"""Published copies on a new server, without changing the historical archive."""
import hashlib
import json
from functools import lru_cache
from pathlib import Path

from settings import SERVERS, state_dir


@lru_cache(maxsize=2)
def _read(path, inode, modified):
    data = json.loads(path.read_bytes())
    return data['entries'] if data.get('version') == 1 else {}


def locations():
    path = state_dir() / 'matrix-locations.json'
    try:
        st = path.stat()
        return _read(path, st.st_ino, st.st_mtime_ns)
    except (OSError, KeyError, ValueError):
        return {}


def run_copies(state):
    """Keep immutable execution history keyed by the original attempt."""
    path = state / 'run-locations.json'
    try:
        st = path.stat()
        data = _read(path, st.st_ino, st.st_mtime_ns)
        return data if isinstance(data, dict) else {}
    except (OSError, KeyError, ValueError):
        return {}


def copied_attempt(host, job_id, *, output=None, publication=None):
    """Resolve a saved attempt by its exact directory, even after a retry on another host."""
    if not output and not publication:
        return None
    found = set()
    for row in run_copies(state_dir()).values():
        if not isinstance(row, dict) or row.get('host') != host or row.get('id') != job_id:
            continue
        path, old = row.get('output'), row.get('previous')
        if any(not isinstance(p, str) or not Path(p).is_absolute() or '..' in Path(p).parts
               for p in (path, old)):
            continue
        if output and path != output:
            continue
        if publication and Path(path) not in Path(publication).parents:
            continue
        if Path(path).name != Path(old).name:
            continue
        found.add((path, old, bool(row.get('matrix'))))
    return next(iter(found)) if len(found) == 1 else None


def stored_run(row, entry):
    if not isinstance(entry, dict) or entry.get('from') != row.get('host'):
        return row
    if entry.get('id') != row.get('id') or entry.get('previous') != row.get('output'):
        return row
    result = dict(row, storage_only=True, can_stop=False, can_resume=False, retry=0)
    if entry.get('history_only'):
        result.update(host='Архив', output=None)
    else:
        target = Path(entry.get('output') or '')
        if entry.get('host') not in SERVERS or not target.is_absolute() or '..' in target.parts:
            return row
        result.update(host=entry['host'], output=str(target))
    if entry.get('transferred') and result.get('state') in ('waiting','unavailable','pending','queued'):
        result['state'] = 'transferred'
    return result


@lru_cache(maxsize=128)
def _digest(path, inode, size, modified):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relocated(info, records, *, file=None, detail=None):
    """Apply a verified copy only to the same host, path and version of the matrix."""
    data = info if detail is None else detail
    r = records.get(info.get('id'))
    if not r or r.get('from') != info.get('host') or r.get('previous') != info.get('origin'):
        return data
    host = r.get('host')
    new = Path(r.get('origin') or '')
    if host not in SERVERS or not new.is_absolute() or '..' in new.parts:
        return data
    sha = info.get('sha256')
    if not sha and file:
        try:
            st = file.stat()
            sha = _digest(file, st.st_ino, st.st_size, st.st_mtime_ns)
        except OSError:
            return data
    if not sha or r.get('sha256') != sha:
        return data
    # A verified exported matrix alone does not establish a resumable controller.
    result = dict(data, host=host, origin=str(new), storage_only=not r.get('resumable'))
    if result.get('origin_directory'):
        result['origin_directory'] = str(new.parent)
    if r.get('segments') is not None:
        result['segment_sources'] = r['segments']
    if result.get('source_matrix') == info.get('origin'):
        result['source_matrix'] = str(new)
    if result.get('source') == 'Публикация сервера ' + str(info.get('host')):
        result['source'] = 'Архив на сервере ' + host
    return result
