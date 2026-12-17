"""Completed calculations by true finish time. Archive collection dates are not finish times."""
import math
import time
from collections import defaultdict
import matrices

PERIODS = {'day': 1, 'week': 7, 'month': 30, 'all': None}


def _band(row):
    """Native jobs use a pair. The archive has numeric bounds and a display string."""
    bounds = row.get('angles')
    if not isinstance(bounds, (tuple, list)) or len(bounds) != 2:
        bounds = (row.get('theta_min'), row.get('theta_max'))
    try:
        lo, hi = map(float, bounds)
        if math.isfinite(lo) and math.isfinite(hi) and 0 <= lo <= hi <= 180:
            return lo, hi
    except (TypeError, ValueError):
        pass
    return None, None


def _group(row):
    shape = row.get('shape')
    return shape, row.get('particle_name') or matrices.LABELS.get(shape, shape), float(row['wave'])


def _sections(rows):
    by_band = defaultdict(list)
    for row in rows:
        by_band[(*_band(row), row.get('mode') or '')].append(float(row['size']))
    return [
        dict(angles=[lo, hi] if lo is not None else None, mode=mode,
             count=len(sizes), sizes=sorted(set(sizes)))
        for (lo, hi, mode), sizes in sorted(by_band.items(), key=lambda p: (p[0][0] is None, p[0]))
    ]


def report(hosts, catalog, period, now=None):
    now = time.time() if now is None else now
    days = PERIODS[period]
    records = {}
    running = {}
    for row in catalog:
        if row.get('method')=='ADDA':
            continue
        if row['state'] in ('final', 'archived'):
            key = row.get('job') or row['id']
            records[key] = (row, row.get('finished') or (records.get(key) or (None,None))[1])
    for host in hosts:
        for row in host.get('jobs', ()):
            if not (row.get('shape') and matrices.publishable(row['shape']) and
                    row.get('size') is not None and row.get('wave') is not None):
                continue
            if row['state'] == 'converged':
                prior = records.get(row['id'])
                merged = dict(prior[0], **row) if prior else row
                records[row['id']] = (merged, row.get('finished') or (prior and prior[1]))
            elif row['state'] == 'running' and host.get('online'):
                running[row['id']] = row
    cells = defaultdict(list)
    undated = count = 0
    for row, finished in records.values():
        if not finished:
            undated += 1
        if days and (not finished or not now-days*86400 < finished <= now):
            continue
        shape = row.get('shape')
        if not shape:continue
        cells[_group(row)].append(row)
        count += 1
    current = defaultdict(list)
    for row in running.values():
        current[_group(row)].append(row)
    result = []
    for key, rows in sorted(cells.items()):
        shape, label, wave = key
        sizes = {float(row['size']) for row in rows}
        active = [r for r in current[key] if float(r['size']) in sizes]
        result.append(dict(shape=shape, label=label, wave=wave, count=len(rows),
                           sizes=sorted(sizes), completed=_sections(rows), running=_sections(active)))
    return dict(period=period, until=now, since=now-days*86400 if days else None,
                tasks=count, undated=undated, cells=result)
