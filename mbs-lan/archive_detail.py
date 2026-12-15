"""Provenance and native diagnostics for archived physical-optics publications."""
import csv
import hashlib
import json
import math
import re
from datetime import datetime
from functools import lru_cache
from pathlib import Path

from job_detail_remote import DECISION, PARAM, STATE, event, from_table, history, launch_parameters, select

DEPTH = ('candidate start maximum automatic target_depth fallback_maximum pilot_candidate_depth '
         'pilot_passed count_per_seed residual_upper95 budget reference_depth comparison_depth '
         'reference_upper95 selection forecast_worker_seconds').split()
INITIAL = 'epsilon initial_count initial_theta_support min_phi max_phi depth_start depth_maximum'.split()
PUBLISHED = ['candidate', 'phase', 'paired_depth_residual95', 'combined_direct95', 'combined_output95', *DECISION]
SEGMENT = ('theta_min_deg theta_max_deg physical_target_depth phi_points counts_per_seed depth_levels '
           'status error_percent target_percent error_definition').split()


def read(path):
    return json.loads(path.read_bytes()) if path.is_file() else {}


def listed(d, *paths):
    for p in paths:
        if p.is_file() and str(p) not in d['log_paths']:
            d['log_paths'].append(str(p))


def timing(d, record):
    for k in ('started', 'finished', 'elapsed_seconds'):
        v = record.get(k, record.get(k + '_unix'))
        if isinstance(v, (float, int)) and math.isfinite(v):
            d[k] = v


def unit(key):
    if key.endswith('_rel'):
        return 'доля'
    if key.startswith('C') or key in ('angular_scattering_integral', 'projected_area'):
        return 'мкм²'
    if key.startswith('Q') or key == 'g':
        return '1'
    return None


def integrals(d, path):
    if not path.is_file():
        return
    with path.open() as f:
        row = next(csv.DictReader(f, delimiter='\t'), {})
    vals = {k: from_table(v) for k, v in row.items() if v}
    vals = {k: v for k, v in vals.items() if v is not None}
    full = vals.get('full_angular_coverage')
    if full is not None:
        vals['full_angular_coverage'] = bool(full)
    scope = ('Полный диапазон углов.' if full else
             'Угловой интеграл относится только к опубликованному конусу.')
    if not any(isinstance(v, (int, float)) for k,v in vals.items() if unit(k)):
        return
    d.update(integrals=vals, integral_source=str(path), integral_scope=scope,
             integral_units={k: unit(k) for k in vals if unit(k)})
    listed(d, path)


def controls(d, settings):
    if not isinstance(settings, dict):
        return
    d['parameters'].update(select(settings, PARAM))
    event(d['events'], 'Начальные настройки контроллера', select(settings, INITIAL))


def selected(d, settings):
    state = (settings or {}).get('selected_state') or {}
    vals = select(state, STATE)
    d['parameters'].update(vals)
    event(d['events'], 'Выбранное состояние', vals, state.get('round'))


def grid(d, schema, published):
    vals = select(schema, ['full_rows','support_rows','direct_rows','interpolation_policy'])
    vals.update(select(published, ['depth_levels','n_target','phi','n']))
    d['parameters'].update(vals)
    event(d['events'], 'Параметры сетки опубликованной матрицы', vals)


@lru_cache(maxsize=16)
def active_entries(path):
    return read(path).get('active', {})


@lru_cache(maxsize=4)
def finished_jobs(path):
    return {(lane['host'], row['output']): row for host in read(path)
            for lane in host['lanes'] for row in lane.get('completed', [])}


def previous_snapshot(d, info, archive, queue):
    if not queue.get('started') or not queue.get('output'):
        return
    limit = archive.name.rsplit('_', 1)[-1]
    for package in sorted(archive.parent.glob('po_usb_20??????')):
        date = package.name.rsplit('_', 1)[-1]
        if date >= limit:
            continue
        source = package / (info['host'] + '.json')
        row = active_entries(source).get(info['id'], {})
        previous = row.get('entry', {})
        if (previous.get('output'), previous.get('started')) != (queue['output'], queue['started']):
            continue
        marker = row.get('marker') or {}
        if marker.get('matrix') and marker['matrix'] != d['origin']:
            event(d['events'], 'Снимок ' + date[6:] + '.' + date[4:6],
                  select(marker, PUBLISHED), marker.get('round'))
            listed(d, source)


@lru_cache(maxsize=4)
def light_states(folder):
    return {row['sha256']: (row['state'], folder / row['local'] / 'metadata.json')
            for batch in read(folder / 'collection.json') for row in batch['records']
            if row.get('sha256') and row.get('local')}


def assembly(info, matrix):
    kind = {'final':'final','intermediate':'round','pilot':'pilot'}.get(info['state'], 'legacy')
    fields = ('source_path round candidate full_rows direct_rows support_rows guard_rows interpolated_rows '
              'phi_min phi_max source_ref_count unique_source_count pilot_count_min pilot_count_max '
              'matrix_direct_rows matrix_interpolated_rows angle_source_path').split()
    return dict.fromkeys(fields) | dict(kind=kind, matrix_path=str(matrix), matrix_rows=info.get('rows'),
        levels=[], angle_samples=[], coverage='Показаны сведения о сборке, сохранённые в архиве.')


def new_level(index):
    return dict(level=index, depth=None, lower_depth=None, n_min=None, n_max=None,
                seeds=[], plus_refs=None, minus_refs=None)


def saved_levels(a, definitions, ranges, seeds):
    for i, item in enumerate(definitions):
        bounds = ranges.get('N_level' + str(i)) or {}
        level = new_level(i)
        level.update(depth=item.get('n_positive'), lower_depth=item.get('n_negative'),
                     n_min=bounds.get('min'), n_max=bounds.get('max'), seeds=seeds or [])
        a['levels'].append(level)


def schema_rows(a, data):
    for key in ('full_rows', 'direct_rows', 'support_rows'):
        if isinstance(data.get(key), int):
            a[key] = data[key]
    if a['support_rows'] is not None and a['direct_rows'] is not None:
        a['guard_rows'] = a['direct_rows'] - a['support_rows']


def saved_grid(a, saved):
    schema_rows(a, dict(full_rows=saved.get('theta_rows_in_DAT', saved.get('theta_rows_in_DAT_segment')),
                        direct_rows=saved.get('theta_direct_evaluations'), support_rows=saved.get('theta_support_rows')))
    counts = saved.get('point_value_source_counts') or {}
    if counts and 'direct' in counts:
        a.update(interpolated_rows=counts.get('interpolated', 0),
                 matrix_interpolated_rows=counts.get('interpolated', 0), matrix_direct_rows=counts['direct'])
    phis = saved.get('phi_points_values') or []
    if phis:
        a.update(phi_min=min(phis), phi_max=max(phis))
    defs = saved.get('reflection_levels') or []
    if not defs:
        defs = [dict(n_positive=n) for n in saved.get('reflection_depth_levels', [])]
    saved_levels(a, defs, saved.get('orientation_counts_per_seed_by_level') or {},
                 saved.get('independent_seeds'))


def stage_references(a, folder):
    """Count signed stage references in the explicitly selected snapshot."""
    path = folder / 'stage_sources.tsv'
    if not path.is_file() or path.stat().st_size > 16 * 1024 * 1024:
        return
    sources, signed = set(), {}
    with path.open() as fp:
        for line in fp:
            row = line.split(maxsplit=4)
            if len(row) != 5:
                return
            i, sign, _, _ = map(int, row[:4])
            if i < 0 or i >= len(a['levels']) or sign not in (-1, 1):
                return
            sources.add(row[4].strip())
            signed[i, sign] = signed.get((i, sign), 0) + 1
    if signed:
        a.update(source_ref_count=sum(signed.values()), unique_source_count=len(sources),
                 stage_source_path=str(path))
        for level in a['levels']:
            level.update(plus_refs=signed.get((level['level'], 1), 0),
                         minus_refs=signed.get((level['level'], -1), 0))


def sample_rows(a, path, budget=None, full=False):
    """Summarize every angle; transmit at most 32 native rows with the original theta values."""
    if not path.is_file():
        return
    budgets = {}
    if budget and budget.is_file():
        with budget.open() as fp:
            budgets = {float(r['theta_deg']):r for r in csv.DictReader(fp)}
    samples = []
    direct = supported = from_direct = interpolated = 0
    maximum, minimum, phis, pilots = {}, {}, [], []
    with path.open() as fp:
        reader = csv.DictReader(fp)
        fields = reader.fieldnames or []
        budget_fields = next(iter(budgets.values()), fields)
        levels = {int(m[1]):k for k in budget_fields if (m := re.fullmatch(r'N_level(\d+)(?:_per_seed)?', k))}
        for row in reader:
            theta = float(row['theta_deg'])
            b = budgets.get(theta, {}) if budgets else row
            per_seed = {i:int(b[name]) for i,name in levels.items() if b.get(name)}
            for i,n in per_seed.items():
                maximum[i] = max(n, maximum.get(i,n))
                minimum[i] = min(n, minimum.get(i,n))
            phi = int(b['phi_points']) if b.get('phi_points') else None
            if phi is not None:
                phis.append(phi)
            pilot_count = int(b['count_per_seed']) if b.get('count_per_seed') else None
            if pilot_count is not None:
                pilots.append(pilot_count)
            has_direct = row.get('has_direct_calculation')
            value_source = row.get('value_source')
            direct += has_direct == '1'
            from_direct += value_source == 'direct'
            supported += row.get('is_support') == '1' or row.get('point_type') == 'support'
            interpolated += value_source == 'interpolated'
            samples.append(dict(theta=theta, point_type=row.get('point_type'), value_source=value_source,
                has_direct_calculation=(has_direct == '1') if has_direct is not None else None,
                phi_points=phi, counts_per_seed=[per_seed.get(i) for i in sorted(levels)] if per_seed else None,
                pilot_count_per_seed=pilot_count))
    total = len(samples)
    if not total:
        return
    while levels and len(a['levels']) <= max(levels):
        a['levels'].append(new_level(len(a['levels'])))
    for i,n in minimum.items():
        a['levels'][i].update(n_min=n, n_max=maximum[i])
    if phis:
        a.update(phi_min=min(phis), phi_max=max(phis))
    if pilots:
        a.update(pilot_count_min=min(pilots), pilot_count_max=max(pilots))
    if full and 'value_source' in fields:
        a.update(matrix_rows=total, full_rows=total, matrix_direct_rows=from_direct,
                 matrix_interpolated_rows=interpolated, interpolated_rows=interpolated)
        if 'has_direct_calculation' in fields:
            a.update(direct_rows=direct, support_rows=supported, guard_rows=direct-supported)
    count = min(32, total)
    indexes = [round(i*(total-1)/(count-1)) for i in range(count)] if count > 1 else [0]
    a.update(angle_samples=[samples[i] for i in indexes], angle_table_rows=total,
             angle_source_path=str(path), angle_budget_path=str(budget) if budgets else None)


def recent(d, info, folder, archive):
    p = read(folder / 'parameters.json')
    native = archive / 'data' / info['host'] / info['id']
    meta_path = native / 'metadata.json'
    meta = read(meta_path)
    if meta.get('sha256') != info['sha256']:
        meta = {}
    timing(d, meta.get('queue', {}))
    d['elapsed_seconds'] = p.get('elapsed_seconds')
    d['origin'] = p.get('source_matrix')
    settings = p.get('raw_final_parameters') or {}
    d['parameters'].update(launch_parameters(p['job'], {'command':p.get('original_launch_command')}))
    controls(d, settings)
    if meta:
        depth_path = native / 'depth_selection.json'
        event(d['events'], 'Пилотный выбор глубины', select(read(depth_path), DEPTH))
        listed(d, meta_path, depth_path, native / 'controller_command.json')
        previous_snapshot(d, info, archive, meta.get('queue', {}))
    selected(d, settings)
    grid(d, meta.get('matrix_output_schema.json') or {}, p)
    listed(d, folder / 'parameters.json', folder / 'theta_parameters.csv')
    integrals(d, folder / 'integrals.tsv')
    a = d['assembly']
    a.update(round=(settings.get('selected_state') or {}).get('round'), source_path=str(folder / 'parameters.json'))
    for i, depth in enumerate(p['depth_levels']):
        level = new_level(i)
        level.update(depth=depth, lower_depth=p['depth_levels'][i-1] if i else None,
                     seeds=p['independent_seeds'], meaning=p['level_meaning'][i])
        a['levels'].append(level)
    sample_rows(a, folder / 'theta_parameters.csv', full=True)
    a['coverage'] = ('N указан на один независимый набор для каждого уровня. Контрольный угол может иметь '
                     'прямую проверку и интерполированное значение в опубликованной матрице.')


def snapshot(d, info, folder, archive):
    job = read(folder / 'job.json')
    d['parameters'].update(launch_parameters(job, {}))
    pub_path = folder / 'publication.json'
    if not pub_path.is_file():
        pub_path = folder / 'intermediate_current.json'
    pub = read(pub_path)
    d['origin'] = pub.get('matrix')
    record = active_entries(archive / (info['host'] + '.json')).get(job.get('id'), {})
    if record and record.get('marker', {}).get('matrix') == d['origin']:
        timing(d, record['entry'])
        previous_snapshot(d, info, archive, record['entry'])
        listed(d, archive / (info['host'] + '.json'))
    settings = read(folder / 'fullauto_parameters.json')
    controls(d, settings)
    vals = select(pub, PUBLISHED)
    vals.update(select(read(folder / 'parameters.json'), ['n', 'depth_residual_percent']))
    event(d['events'], 'Опубликованный снимок', vals, pub.get('round'))
    d['parameters'].update(vals)
    schema = folder / 'matrix_output_schema.json'
    grid(d, read(schema), read(folder / 'parameters.json'))
    listed(d, folder / 'job.json', folder / 'fullauto_parameters.json', pub_path,
           folder / 'parameters_accuracy.csv', schema)
    integrals(d, folder / 'mueller_fullauto_integrals.tsv')
    a = d['assembly']
    a.update(round=pub.get('round'), candidate=pub.get('candidate'), source_path=str(pub_path))
    schema_rows(a, read(schema))
    budget = folder / 'parameters_accuracy.csv'
    annotated = folder / 'mueller_fullauto_annotated.csv'
    if annotated.is_file():
        sample_rows(a, annotated, budget, full=True)
    else:
        sample_rows(a, budget)
    if a['kind'] == 'pilot':
        a['coverage'] = 'Пилотный расчёт для выбора глубины. Число ориентаций относится к пилоту.'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None


def segment_checkpoint_sources(data):
    sources = []
    for seg in data.get('segments', []):
        params = seg['parameters']
        relative = Path(seg['source_matrix']).parts
        origin = params.get('source_remote')
        if len(relative) >= 4 and relative[0] == 'snapshots' and origin:
            host = relative[1]
        else:
            archived = Path(params.get('source_full_archive') or '').parts
            if len(archived) != 5 or archived[0] != '02_Remote_PO_history' or archived[2] != 'outputs':
                continue
            args = (params.get('launch') or {}).get('arguments') or []
            if '--output' not in args or args.index('--output') + 1 >= len(args):
                continue
            output = Path(args[args.index('--output') + 1])
            if output.name != archived[3]:
                continue
            origin, host = str(output / archived[4]), archived[1]
        path = Path(origin)
        if not path.is_absolute() or '..' in path.parts or 'campaigns' not in path.parts:
            continue
        sources.append(dict(host=host, origin=str(path), theta_min=seg['theta_min_deg'], theta_max=seg['theta_max_deg']))
    return sources


def compact_origin(data, state):
    if data.get('segments'):
        return None
    provenance = data.get('provenance') or {}
    final = state == 'final'
    remote = provenance.get('remote_output' if final else 'remote_snapshot')
    if remote:
        filename = 'mueller_fullauto.dat' if final else 'mueller_fullauto_annotated.csv'
        return str(Path(remote) / filename)
    return data.get('source_matrix')


def compact(d, info, folder, archive):
    data = read(folder / 'parameters.json')
    listed(d, folder / 'parameters.json')
    prov = data.get('provenance', {})
    selected_params = data.get('selected_parameters', {})
    settings = data.get('native_final_parameters') or selected_params or {}
    settings = settings if isinstance(settings, dict) else {}
    controls(d, settings)
    d['parameters'].update(data.get('selected') or {})
    if data.get('command'):
        d['parameters'].update(launch_parameters({}, {'command':data['command']}))
    pub = data.get('published_snapshot') or {}
    if data.get('matrix_kind') != 'final':
        event(d['events'], 'Публикация контроллера', select(pub, PUBLISHED), pub.get('round'))
    selected(d, settings)
    d['origin'] = info.get('origin')
    d['elapsed_seconds'] = data.get('elapsed_seconds_recorded')
    if data.get('id'):
        record, path = light_states(archive).get(info['sha256'], ({}, None))
        timing(d, record)
        if path:
            listed(d, path)
    a = d['assembly']
    a.update(source_path=str(folder / 'parameters.json'), round=data.get('saved_round', pub.get('round')),
             candidate=pub.get('candidate'))
    saved_grid(a, data.get('selected') or {})
    if data.get('id') and path:
        schema_rows(a, read(path.with_name('matrix_output_schema.json')))
        if info['state'] == 'final':
            state = settings.get('selected_state') or {}
            a.update(select(state, ['target_depth','counts_per_seed','seeds','phi']))
        source_kind = Path(d['origin'] or '').name
        if source_kind == 'mueller_fullauto.dat':
            a['matrix_rows'] = a['full_rows']
        elif source_kind == 'mueller_evaluated.dat' and a['kind'] == 'round':
            a.update(matrix_rows=a['direct_rows'], matrix_direct_rows=a['direct_rows'], matrix_interpolated_rows=0)
            a['coverage'] = 'В сохранённом DAT находятся прямые вычисления. Полная сетка указана по схеме публикации.'
        sample_rows(a, path.with_name('parameters_accuracy.csv'))
        if a['matrix_rows'] is None:
            with Path(a['matrix_path']).open('rb') as fp:
                a['matrix_rows'] = sum(1 for line in fp if line.strip()) - 1
    if data.get('segments'):
        segments(d, data['segments'], archive.parent)
        return
    if not prov:
        return
    mode = 'native' if info['state'] == 'final' else 'snapshot'
    name = 'mueller_fullauto.dat' if mode == 'native' else 'mueller_fullauto_annotated.csv'
    timings = archive.parent / 'list2_fullauto4_20261027/monitor_all.json'
    if timings.is_file() and info['state'] == 'final':
        rec = finished_jobs(timings).get((info['host'], prov.get('remote_output')))
        if rec and rec['id'] == prov['source_id'] and rec['status'] == 'converged':
            timing(d, rec)
            listed(d, timings)
    saved = data.get('selected', {})
    event(d['events'], 'Сохранённые параметры матрицы', select(saved, [
        'internal_reflections_n', 'phi_points_values', 'independent_seed_count', 'theta_rows_in_DAT',
        'theta_direct_evaluations', 'theta_support_rows']), data.get('saved_round'))
    for source in ('po_archive_20261102', 'po_compact_20261027_150154', 'po_compact_20261027_140350'):
        root = archive.parent / source / 'snapshots' / info['host'] / prov['source_id']
        candidate = root / mode / name
        if candidate.is_file() and sha(candidate) == prov.get('source_sha256'):
            listed(d, root / 'captured.json', root / 'console_tail.txt')
            integrals(d, candidate.parent / 'mueller_fullauto_integrals.tsv')
            # The archive exporter verified the final DAT against the captured annotated rows.
            sample_rows(a, root / 'snapshot/mueller_fullauto_annotated.csv',
                        root / 'snapshot/parameters_accuracy.csv', full=True)
            break


def segments(d, items, artifacts):
    origin = artifacts / 'columns_archive_20261023/Columns_20261023'
    single = len(items) == 1
    for seg in items:
        p = seg['parameters']
        matrix = artifacts / 'columns_archive_20261102' / seg['source_matrix']
        if not matrix.is_file() and p.get('source_full_archive'):
            matrix = origin / p['source_full_archive']
        if matrix.is_file() and sha(matrix) in {seg.get('source_sha256'), p.get('source_sha256')}:
            listed(d, matrix.parent / 'fullauto_history.jsonl', matrix.parent / 'refinements.tsv',
                   matrix.parent.parent / 'console_tail.txt')
            if single:
                capture = matrix.parent.parent / 'captured.json'
                if capture.is_file():
                    obj = read(capture)
                    timing(d, obj.get('queue_state', {}))
                    listed(d, capture)
                match = re.search(r'Призма_(\d+_H[\d.]+_D[\d.]+)_мкм\.dat$', matrix.name)
                if match:
                    case = matrix.parents[1] / 'cases' / ('prism_' + match[1])
                    audit = read(case / 'production/independent_audit.json')
                    if audit.get('matrix_sha256') == seg.get('source_sha256'):
                        original_rounds(d, case)
                integrals(d, matrix.parent / 'mueller_fullauto_integrals.tsv')
                if (matrix.parent / 'fullauto_history.jsonl').is_file():
                    events, clipped, d['round_series'], d['round_series_coverage'] = history(matrix.parent)
                    d['events'].extend(events)
                    if clipped:
                        d['coverage'] = 'Сохранены начальная и конечная части журнала и таблица уточнений.'
            else:
                listed(d, matrix.parent / 'mueller_fullauto_integrals.tsv')
        if single:
            a = d['assembly']
            a['round'] = p.get('saved_round')
            saved_grid(a, p.get('selected_parameters') or {})
            if p.get('status') == 'converged_old_criterion':
                a['algorithm'] = 'multilevel independent audit'
                a['coverage'] = 'Многоуровневое усреднение с независимой проверкой по историческому критерию.'
            pointer = p.get('selected_snapshot') or {}
            # Resolve only the snapshot recorded for this segment's saved round and source file.
            if (matrix.is_file() and p.get('source_full_archive','').startswith('02_Remote_PO_history/')
                    and sha(matrix) == seg.get('source_sha256') and pointer.get('snapshot_folder')
                    and pointer.get('round') == a['round']):
                snapshot = matrix.parent / 'round_snapshots' / Path(pointer['snapshot_folder']).name
                stage_references(a, snapshot)
                sample_rows(a, snapshot / 'parameters_accuracy.csv')
        vals = select(p, SEGMENT)
        event(d['events'], 'Параметры участка', vals, p.get('saved_round'))
        if single:
            d['parameters'].update(vals)
    if not single:
        d['assembly'].update(kind='segments', coverage='Матрица состоит из отдельных угловых участков.',
            segments=[dict(theta_min=x['theta_min_deg'], theta_max=x['theta_max_deg'], rows=x['matrix_rows'],
                           status=x['status'], round=x['parameters'].get('saved_round')) for x in items])
        d['coverage'] = 'Матрица собрана из участков. Параметры приведены отдельно для каждого диапазона.'


def original_rounds(d, case):
    source = case / 'production_controller.log'
    status = case / 'production/status.json'
    clock = read(status)
    timing(d, {'started':clock.get('started'), 'finished':clock.get('completed')})
    if d['started'] is not None and d['finished'] is not None:
        d['elapsed_seconds'] = d['finished'] - d['started']
    listed(d, source, status, case / 'production/independent_audit.json')
    if source.is_file():
        with source.open() as f:
            for line in f:
                if not line.startswith('{'):
                    continue
                row = json.loads(line)
                if isinstance(row.get('round'), int):
                    event(d['events'], 'Подбор числа ориентаций', select(row, [
                        'counts', 'confidence_pass','pass_streak','max_M11_pointwise95',
                        'max_mueller95_scaled_M11','nested_pass']), row['round'])


def legacy(d, folder):
    output = folder / 'result_out.txt'
    text = output.read_text()
    listed(d, folder / 'command.txt', folder / 'console.log', folder / 'result_log.txt', output)
    command = next((line[9:] for line in text.splitlines() if line.startswith('Command: ')), None)
    if command:
        d['parameters']['command'] = command
    vals = {}
    for field, key in [('Number of secondary reflections','n'),('Total number of body orientations','orientations')]:
        match = re.search(r'^' + field + r':\s*(\d+)', text, re.M)
        if match:
            vals[key] = int(match[1])
    d['parameters'].update(vals)
    event(d['events'], 'Параметры исходного расчёта', vals)
    for k, prefix in [('started','Start'),('finished','End')]:
        match = re.search(r'^' + prefix + r' of calc\.\s*:\s*(.+)$', text, re.M)
        if match:
            native = datetime.strptime(match[1].strip(), '%a %b %d %H:%M:%S %Y')
            d[k] = native.isoformat(' ') + ' (местное время сервера)'
    duration = re.search(r'^Total time\s*:\s*(.*)$', text, re.M)
    if duration:
        factors = {'d': 86400, 'h': 3600, 'm': 60, 's': 1}
        parts = re.findall(r'([\d.]+)\s*([dhms])', duration[1])
        if parts:
            d['elapsed_seconds'] = sum(float(n) * factors[u] for n,u in parts)
    line = re.search(r'^EFFICIENCY_SUMMARY (.+)$', text, re.M)
    if line:
        vals = {k: from_table(v) for k,v in re.findall(r'(\w+)=([^\s]+)', line[1])}
        vals = {k:v for k,v in vals.items() if isinstance(v, (int,float))}
        proj = re.search(r'^A_proj \(incoming energy\) = ([\d.eE+-]+)', text, re.M)
        if proj:
            vals['projected_area'] = float(proj[1])
        d.update(integrals=vals, integral_source=str(output),
                 integral_scope='Полный диапазон. Итоговый блок EFFICIENCY_SUMMARY исходной программы.',
                 integral_units={k: unit(k) for k in vals})


def detail(entry):
    info = entry.info
    f = entry.file
    folder = f.parent
    d = dict(host=info['host'], matrix_path=str(f), group_selector=None, origin=None,
             started=None, finished=None, elapsed_seconds=None, events=[], parameters={},
             integral_source=None, integral_scope=None, integrals={}, integral_units={}, log_paths=[],
             coverage='Показаны этапы, сохранённые для этой архивной публикации.')
    d['origin']=info.get('origin')
    d['origin_directory']=info.get('origin_directory')
    d['segment_sources']=info.get('segment_sources', [])
    d['assembly'] = assembly(info, f)
    if info['shape']=='particle15':
        d['parameters'].update(geometry='Агрегат 15',controller=info.get('solver'),matrix_source=info['origin'])
        d['coverage']='Архив серии агрегата 15 от 20 октября 2026.'
        listed(d, folder/'fullauto_status.json',folder/'controller_command.json')
        integrals(d,folder/'mueller_fullauto_integrals.tsv')
        return d
    if entry.group:
        d['assembly'].update(kind='ensemble', source_path=str(f), coverage=info['normalization'])
        keys = ('ensemble r_eq_um wavelength_um index_real index_imag particles'
                if info['shape']=='sahara' else
                'method wavelength_um refractive_index_real refractive_index_imag L_um')
        d['group_selector'] = ', '.join(f'{key}={value}' for key,value in
                                        zip(keys.split(), entry.group.decode().rstrip(',').split(',')))
        d['parameters'] = {k:info[k] for k in ('shape_label','size_label','wave','normalization','m_real','m_imag')}
        index = folder / ('Точка_назад_180.csv' if info['shape']=='sahara' else 'mueller_mu_weighted_backscatter.csv')
        listed(d, index)
        d['coverage'] = 'Архив содержит усреднённую матрицу. История отдельных расчётов и их времена в выборку не входят.'
        return d
    if (folder / 'result_out.txt').is_file():
        legacy(d, folder)
        d['assembly'].update(kind='legacy', source_path=str(folder / 'result_out.txt'),
                             coverage='Расчёт oldauto. В архиве сохранены итог и число ориентаций.')
        return d
    from matrices import ARTIFACTS
    archive = next((p for p in f.parents if p.parent == ARTIFACTS), None)
    if archive is None:
        return d
    if archive.name.startswith('multispectral_results_'):
        recent(d, info, folder, archive)
    elif archive.name.startswith('po_usb_'):
        snapshot(d, info, folder, archive)
    else:
        compact(d, info, folder, archive)
    return d
