"""Resolve a published attempt's log on a campaign host. Runs on Python 3.6+."""
import base64
import json
import os
import re
from pathlib import Path


def attempt_log(root, job, origin):
    matrix = Path(origin)
    if not matrix.is_absolute() or '..' in matrix.parts:
        return
    out = matrix.parent
    if out.parent.name in ('round_snapshots', 'public_snapshots'):
        out = out.parent.parent
    elif out.name == 'operator_accepted_6pct' and matrix.name == 'mueller_fullauto.dat':
        # A manually accepted snapshot belongs to its parent run.
        out = out.parent
    def plain(p):
        return p.is_file() and p.resolve() == p

    # The scheduler records both paths for each attempt, including retries and custom output parents.
    rec = json.loads((root/'status.json').read_text())['jobs'].get(job, {})
    while isinstance(rec, dict) and rec:
        if rec.get('output') == str(out):
            log = Path(rec.get('log') or str(root/'logs'/(out.name+'.log')))
            if log.parent == root/'logs' and (log.name == job+'.log' or log.name.startswith(job+'_')) and log.suffix=='.log' and plain(log):
                return log
            history = out/'fullauto_history.jsonl'
            if plain(history):
                return history
        rec = rec.get('previous_attempt')

    # Older campaign runners wrote <output directory name>.console.log alongside results/.
    if out.parent.name != 'results' or not re.fullmatch(r'[a-zA-Z0-9_.-]+',out.name):
        return
    campaign = out.parent.parent
    if not any(base in campaign.parents for base in (root.parent, Path.home()/'campaigns')):
        return
    for log in (campaign/(out.name+'.console.log'), campaign/'logs'/(out.name+'.log'), out/'fullauto_history.jsonl'):
        if plain(log):
            return log


def log_piece(root, job, origin, expected, offset):
    log = attempt_log(root, job, origin)
    if not log:
        return None
    with log.open('rb') as f:
        stat = os.fstat(f.fileno())
        stamp = [stat.st_dev, stat.st_ino, stat.st_size]
        if expected is None:
            size = stat.st_size
        else:
            if stamp[:2] != expected[:2] or stat.st_size < expected[2]:
                raise ValueError('log rotated during download')
            size = expected[2]
        if not 0 <= offset <= size:
            raise ValueError('invalid log offset')
        f.seek(offset)
        chunk = f.read(min(size-offset, 1024*1024))
        return dict(name=log.name, stamp=stamp if expected is None else expected,
                    chunk=base64.b64encode(chunk).decode('ascii'))
