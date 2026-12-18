"""Read one immutable FullAuto snapshot on demand. Runs on Python 3.6 nodes."""
import csv
import json
import os
import re
from pathlib import Path

if __name__ != '__main__':
    from fullauto_progress import _accuracy_path, _live_json


def sample_count(folder):
    # Use only the replicas attached to this publication, never the active round.
    path = folder / 'integral_replicas.tsv'
    if path.is_symlink() or not path.is_file() or path.stat().st_size > 256 * 1024:
        return None
    with path.open(encoding='utf-8') as f:
        ids = [row.get('seed') for row in csv.DictReader(f, delimiter='\t')]
    if ids and all(s and s.isdigit() for s in ids) and len(ids) == len(set(ids)):
        return len(ids)


def live_points(output, direct, published, number):
    if direct:
        output = output / 'result'
    elif not (output / 'fullauto_status.json').is_file():
        output = output / 'work'
    marker, stamp = _live_json(output / 'intermediate_current.json')
    if stamp != published or marker.get('round') != number:
        return {'changed': True}
    path = _accuracy_path(output, marker)
    points = read_points(path)
    if not points:
        return None
    data = dict(points=points, seeds=sample_count(path.parent), published=stamp, round=number)
    if number > 0 and data['seeds'] and path.parent.parent == output / 'public_snapshots':
        try:
            compare_previous(output, path.parent, data)
        except (OSError, ValueError, TypeError, KeyError, RuntimeError, csv.Error):
            # The controller may reclaim the older snapshot during a read.
            pass
    return data


def read_points(path):
    if (path is None or path.resolve() != path or not path.is_file()
            or path.stat().st_size > 24 * 1024 * 1024):
        return None
    points = []
    with path.open(encoding='utf-8', newline='') as f:
        rows = csv.DictReader(f)
        fields = rows.fieldnames or []
        ratios = [k for k in fields if re.fullmatch('estimated95_M[1-4][1-4]_over_M11', k)]
        levels = [k for k in fields if re.fullmatch(r'N_level\d+(_per_seed)?|N_per_seed', k)]
        if len(levels) > 16 or 'estimated95_M11_scaled_M11' not in fields:
            return None
        for row in rows:
            theta = float(row['theta_deg'])
            width = float(row['estimated95_M11_scaled_M11'])
            if not 0 <= theta <= 180 or len(points) >= 32000 or not 0 <= width < 1e99:
                return None
            point = dict(theta=theta, error=width,
                         kind={'1':'support', '0':'guard'}.get(row.get('is_support'), 'computed'))
            if width >= 1:
                flagged = [k[12:15] for k in ratios if float(row[k]) >= 1e99]
                if flagged:
                    point['unresolved'] = flagged
            if levels:
                counts = [int(row[k]) for k in levels]
                if not all(0 <= n < 2**40 for n in counts):
                    return None
                point['per_seed'] = counts
            if row.get('phi_points'):
                point['phi'] = int(row['phi_points'])
            points.append(point)
    if not points:
        return None
    points.sort(key=lambda p: p['theta'])
    return points


def _source_id(folder):
    receipt = folder / '.mbs-public-v1'
    if receipt.is_symlink() or not receipt.is_file() or receipt.stat().st_size > 65536:
        return None
    rows = receipt.read_text().splitlines()
    if not rows or rows[0] != 'mbs_public_matrix_v1':
        return None
    ids = [r.split('\t')[1] for r in rows if re.fullmatch(r'stage_sources\.tsv\t[0-9a-f]{1,16}', r)]
    return ids[0] if len(ids) == 1 else None


def _previous_source(output, current, number):
    journal = output / 'fullauto_history.jsonl'
    if not current or journal.is_symlink() or not journal.is_file():
        return None
    # Match adjacent round receipts under the same controller. Folder timestamps
    # alone cannot distinguish a restart or an unpublished candidate.
    with journal.open('rb') as f:
        offset = max(0, os.fstat(f.fileno()).st_size - 8 * 1024**2)
        f.seek(offset)
        lines = f.read(8 * 1024**2).splitlines()
    records = []
    for line in lines[1 if offset else 0:]:
        if len(line) > 4096 or b'round_diagnostics' not in line:
            continue
        event = json.loads(line)
        if event.get('event') == 'round_diagnostics':
            data = event['data']
            records.append((event.get('controller_pid'), data['round'], data['sources_fnv1a64']))
    if len(records) < 2:
        return None
    pid, rn, src = records[-1]
    prev_pid, prev_rn, prev_src = records[-2]
    if (pid and pid == prev_pid and rn == number and prev_rn == number - 1
            and src == current and prev_src != current
            and sum(r[2] == prev_src for r in records) == 1):
        return prev_src


def compare_previous(output, folder, data):
    expected = _previous_source(output, _source_id(folder), data['round'])
    if not expected:
        return
    matches = []
    for index, other in enumerate(folder.parent.iterdir()):
        if index >= 32:
            return
        if (other != folder and not other.is_symlink() and other.is_dir()
                and re.fullmatch(r'[A-Za-z0-9_-]{1,100}', other.name) and _source_id(other) == expected):
            matches.append(other)
    if len(matches) != 1 or sample_count(matches[0]) != data['seeds']:
        return
    before = read_points(matches[0] / 'parameters_accuracy.csv')
    if not before:
        return
    prior = {p['theta']: p for p in before}
    points = data['points']
    if len(prior) != len(before) or len({p['theta'] for p in points}) != len(points):
        return
    pairs = [(p, prior[p['theta']]) for p in points if p['theta'] in prior]
    if not pairs or any(not p.get('per_seed') or not old.get('per_seed') for p, old in pairs):
        return
    for p, old in pairs:
        p['previous'] = [old['error'], max(old['per_seed']) * data['seeds'],
                         sum(old['per_seed']) * data['seeds'], bool(old.get('unresolved'))]
    data['comparison'] = dict(round=data['round'] - 1, common=len(pairs), total=len(before))
