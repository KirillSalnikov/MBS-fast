"""Completed calculations by true finish time. Archive collection dates are not finish times."""
import time
from collections import defaultdict
import matrices

PERIODS = {'day': 1, 'week': 7, 'month': 30, 'all': None}

def report(hosts, catalog, period, now=None):
    now = time.time() if now is None else now
    days = PERIODS[period]
    records = {}
    for row in catalog:
        if row.get('method')=='ADDA':
            continue
        if row['state'] in ('final', 'archived'):
            key = row.get('job') or row['id']
            records[key] = (row, row.get('finished') or (records.get(key) or (None,None))[1])
    for host in hosts:
        for row in host.get('jobs', ()):
            if row['state'] == 'converged' and matrices.publishable(row.get('shape')) and row.get('size') is not None and row.get('wave') is not None:
                prior = records.get(row['id'])
                records[row['id']] = (row, row.get('finished') or (prior and prior[1]))
    cells = defaultdict(list)
    undated = count = 0
    for row, finished in records.values():
        if not finished:
            undated += 1
        if days and (not finished or not now-days*86400 < finished <= now):
            continue
        shape = row.get('shape')
        if not shape:continue
        label = row.get('particle_name') or matrices.LABELS.get(shape, shape)
        group = (shape, label, float(row['wave']))
        cells[group].append(float(row['size']))
        count += 1
    return dict(period=period, until=now, since=now-days*86400 if days else None,
                tasks=count, undated=undated, cells=[
                    dict(shape=shape,label=label,wave=wave,count=len(sizes),sizes=sorted(set(sizes)))
                    for (shape,label,wave),sizes in sorted(cells.items())])
