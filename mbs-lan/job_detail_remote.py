"""Read native Fullauto metadata inside the selected manifest job's output directory."""
import csv
from collections import Counter
import io
import itertools
import os
import json
import math
import re
import time
from pathlib import Path

ID_PATTERN = r'[A-Za-z0-9][A-Za-z0-9_.-]{0,159}'
PARAM = ('epsilon interpolation_budget statistical_budget depth_budget pilot_count kernel_pilot_count '
         'dense_theta_pilot_count depth_pilot_count depth_search_order initial_count minimum_correction_count '
         'max_count max_rounds initial_theta_support max_theta_evaluations min_phi max_phi stable_passes '
         'automatic_depth depth_start depth_maximum physical_target_depth coherent cutoff_policy rotation_policy '
         'mirror_policy symmetry_numerical_checks depth_sharing requested_theta_rows initial_source '
         'statistical_budget_role error_budget_policy').split()
STATE = ('status round counts_per_seed seeds phi target_depth requested_theta evaluated_theta '
         'combined_error95 max_pointwise95_scaled_M11 max_guard_residual95_scaled_M11 pass_streak '
         'rotation_beta_factor rotation_gamma_factor mirror_gamma selected_cutoff cutoff_estimator '
         'cutoff_correction_fraction symmetry_numerical_checks angular_sampling_pass').split()
DECISION = ('statistics_pass output_statistics_pass interpolation_pass numerical_round_passed all_level_prefix_pass '
            'angular_sampling_pass pass_streak required_stable_passes combined_output95 output_statistical95 '
            'statistical95 interpolation_residual95 converged selected_growing_rows selected_depth phi_points '
            'count_before_per_seed count_after_per_seed selected_cohorts reason').split()
REFINEMENT = ('round peak_level0_count evaluated_theta support_theta statistical95 output_statistical95 '
              'interpolation_residual95 change pass_streak').split()


def safe_file(path):
    try:
        return path.resolve() == path and path.is_file()
    except (OSError, RuntimeError):
        return False


def limited(path, maximum):
    if not safe_file(path) or path.stat().st_size > maximum:
        return b''
    with path.open('rb') as f:
        raw = f.read(maximum + 1)
    return raw if len(raw) <= maximum else b''


def obj(path, max_bytes=192 * 1024):
    try:
        return json.loads(limited(path, max_bytes).decode('utf-8') or '{}')
    except (OSError, ValueError, UnicodeError):
        return {}


def window(path, head, tail):
    """Return whole lines from bounded first/last windows, excluding incomplete boundary records."""
    if not safe_file(path):
        return [], False
    with path.open('rb') as fp:
        length = fp.seek(0, 2)
        fp.seek(0)
        if length <= head + tail:
            return fp.read(length).splitlines(), False
        first = fp.read(head).split(b'\n')[:-1]
        fp.seek(-tail, 2)
        last = fp.read(tail).split(b'\n')[1:]
    return first + last, True


def scalar(value):
    if isinstance(value, (bool, int)) or (isinstance(value, float) and math.isfinite(value)):
        return value
    if isinstance(value, str):
        return value[:220]
    if isinstance(value, list) and len(value) <= 16:
        if all(isinstance(i, (int, float, bool)) and math.isfinite(i) for i in value):
            return value
    return None


def select(data, keys):
    return {k: scalar(data[k]) for k in keys if k in data and scalar(data[k]) is not None}


def from_table(raw):
    try:
        value = float(raw)
        return (int(value) if value.is_integer() else value) if math.isfinite(value) else None
    except (ValueError, TypeError):
        return raw[:160] if isinstance(raw, str) else None


def event(list_, label, vals, rn=None):
    if vals:
        item = dict(step=label, values=vals)
        if rn is not None:
            item['round'] = rn
        list_.append(item)


def marker_at(data, output, previous):
    """Translate a recorded path only within this attempt. Do not edit the source evidence."""
    if not previous or not isinstance(data, dict) or not isinstance(data.get('matrix'), str):
        return data
    try:
        rel = Path(data['matrix']).relative_to(previous)
    except ValueError:
        return data
    if '..' in rel.parts:
        return data
    return dict(data, matrix=str(output / rel))


def chosen_paths(output, state, pinned, previous=None):
    current = marker_at(obj(output / 'intermediate_current.json'), output, previous)
    final = output / 'mueller_fullauto.dat'
    current_path = str(final) if state == 'converged' and safe_file(final) else current.get('matrix')
    acceptance = marker_at(obj(output / 'user_acceptance.json'), output, previous) if state == 'converged' else {}
    accepted_file = output / 'operator_accepted_6pct' / 'mueller_fullauto.dat'
    if acceptance.get('matrix') == str(accepted_file) and safe_file(accepted_file):
        current_path = str(accepted_file)
    selected = pinned or current_path
    if not selected:
        return None, False
    path = Path(selected)
    folder = path.parent
    is_final = state == 'converged' and (path == final or (path == accepted_file and str(path)==current_path))
    is_snapshot = (path.name == 'mueller_evaluated.dat'
                   and folder.parent in (output / 'public_snapshots', output / 'round_snapshots')
                   and bool(re.fullmatch(r'[A-Za-z0-9_-]{1,100}', folder.name)))
    if not (is_final or is_snapshot) or not safe_file(path):
        return None, False
    return path, str(path) == current_path


def record_for(output_root, job_id, record, pinned):
    # Match a previous retry only when that attempt is explicitly recorded by the controller.
    for _ in range(8):
        if not isinstance(record, dict):
            break
        path = Path(record.get('output') or '')
        if (path.parent == output_root and (path.name == job_id or path.name.startswith(job_id + '_'))
                and path.resolve() == path and path.is_dir()
                and (not pinned or path in Path(pinned).parents)):
            return path, record
        record = record.get('previous_attempt')
    return None, {}


ACTIONS = ('pointwise_sampling_priority', 'interpolation_refinement', 'theta_pilot_refinement',
           'residual_before_prefix_growth', 'level_growth_priority', 'error_growth_priority',
           'cached_prefix_consistency', 'angular_sampling', 'production_validation_decision')


def history(output, pinned=None, marker=None, previous=None):
    by_round, exact = {}, select(marker or {}, ['round', 'candidate', 'phase', 'paired_depth_residual95'] + DECISION)
    rows, clipped = window(output / 'fullauto_history.jsonl', 384 * 1024, 1408 * 1024)
    tokens = (b'fullauto_status.json', b'intermediate_current.json', b'"round_decision"', b'round_work_limit.json')
    tokens += tuple(('"' + name + '"').encode() for name in ACTIONS)
    for line in rows:
        if len(line) > 96 * 1024 or not any(token in line for token in tokens):
            continue
        try:
            row = json.loads(line.decode('utf-8'))
            data = row['data']
            if row['event'] == 'parameter_snapshot':
                file = data.get('file')
                if file not in ('fullauto_status.json', 'intermediate_current.json', 'round_work_limit.json'):
                    continue
                data = marker_at(data['value'], output, previous)
                if pinned and file == 'intermediate_current.json' and data.get('matrix') == str(pinned):
                    exact = select(data, ['round', 'candidate', 'phase', 'paired_depth_residual95'] + DECISION)
            elif row['event'] != 'round_decision' and row['event'] not in ACTIONS:
                continue
            rn = data.get('round', data.get('decision_after_round'))
            if rn is None and row['event'] in ACTIONS:
                stamp = re.fullmatch(r'[a-z_]+_round([0-9]+)_[a-f0-9]+[.]csv', str(data.get('details', '')))
                rn = int(stamp.group(1)) if stamp else None
            if type(rn) is int:
                dest = by_round.setdefault(rn, {})
                dest.update(select(data, STATE[2:] + DECISION))
                if data.get('status') in ('active', 'validating', 'converged'):
                    peaks = data.get('counts_per_seed') or []
                    if isinstance(peaks, list):
                        for idx, value in enumerate(peaks[1:8], start=1):
                            if type(value) is int and value > 0:
                                dest['peak_level%d_count' % idx] = value
                if row['event'] in ACTIONS:
                    names = dest.setdefault('selection_actions', [])
                    if row['event'] not in names:
                        names.append(row['event'])
                    dest.update(select(data, ['added_theta_supports', 'growing_level_rows', 'sampled_guards',
                                              'growth_per_selected_stencil_level', 'promoted_level_rows']))
        except (ValueError, KeyError, TypeError, AttributeError, UnicodeError):
            continue
    lines, truncated = window(output / 'refinements.tsv', 512 * 1024, 1024 * 1024)
    parsed = {}
    incomplete = False
    for line in lines:
        parts = line.split()
        if not parts:
            continue
        if len(parts) != len(REFINEMENT):
            incomplete = True
            continue
        try:
            rn = int(parts[0])
            if rn < 0:
                raise ValueError('invalid round')
            vals = {key: from_table(t) for key, t in zip(REFINEMENT[1:], parts[1:])}
            if any(not isinstance(v, (int, float)) and v is not None for v in vals.values()):
                raise ValueError('invalid data')
            if vals['change'] is not None and abs(vals['change']) >= 1e99:
                vals['change'] = None
            parsed[rn] = vals
            by_round.setdefault(rn, {}).update({k: v for k, v in vals.items() if v is not None})
        except (ValueError, TypeError):
            incomplete = True
    rounds = sorted(by_round)
    series_rounds = sorted(parsed)
    limit = None
    if pinned:
        match = re.fullmatch(r'round([0-9]+)_[a-zA-Z0-9]+', pinned.parent.name)
        limit = exact.get('round', int(match.group(1)) if match else None)
        rounds = [r for r in rounds if type(limit) is int and r < limit]
        series_rounds = [r for r in series_rounds if type(limit) is int and r <= limit]
    capped = len(series_rounds) > 4096
    if capped:
        series_rounds = series_rounds[:2048] + series_rounds[-2048:]
    series = {k: [r if k == 'round' else parsed[r][k] for r in series_rounds] for k in REFINEMENT}
    extra_peaks = sorted({k for values in by_round.values() for k in values
                          if re.fullmatch(r'peak_level[1-7]_count', k)})
    for key in ['target_depth', 'phi', 'added_theta_supports', 'growing_level_rows'] + extra_peaks:
        series[key] = [by_round.get(r, {}).get(key) for r in series_rounds]
    for src, key in [('support_theta', 'support_delta'), ('evaluated_theta', 'evaluated_delta')]:
        series[key] = [parsed[r][src] - parsed[r - 1][src] if r - 1 in parsed
                       and parsed[r][src] is not None and parsed[r - 1][src] is not None else None for r in series_rounds]
    if series_rounds:
        description = 'В refinements.tsv сохранено %d раундов, от %d до %d.' % (len(series_rounds), series_rounds[0], series_rounds[-1])
        if capped or truncated:
            description += ' Из большого файла взяты начальный и конечный участки.'
        if incomplete or any(b - a != 1 for a, b in zip(series_rounds, series_rounds[1:])):
            description += ' В записях есть пропуски.'
        if pinned:
            description += ' По раунд выбранной публикации включительно.'
    else:
        description = ('Раунд выбранного снимка не указан в доступной части журнала.' if pinned and limit is None
                       else 'В refinements.tsv нет записанных раундов для этой выборки.')
    trimmed = len(rounds) > 72
    if trimmed:
        rounds = rounds[:8] + rounds[-64:]
    events, previous, last = [], {}, None
    for rn in rounds:
        vals = by_round[rn]
        if last != rn - 1:
            previous = {}
        delta = {k: v for k, v in vals.items() if previous.get(k) != v}
        event(events, 'Уточнение', delta, rn)
        previous.update(vals)
        last = rn
    if pinned:
        event(events, 'Выбранная публикация', exact, exact.get('round'))
    return events, clipped or truncated or trimmed, series, description


def launch_parameters(row, rec):
    params = select(row, ['shape', 'size_um', 'wavelength_um', 'coherence'])
    args = rec.get('command') or row.get('arguments') or []
    key, tokens = '', []
    # Tokens come from the recorded executable argv, including the slot chosen by the scheduler.
    for token in list(args[:256]) + ['--']:
        if not isinstance(token, str):
            continue
        if token.startswith('--'):
            if key:
                params[key] = ' '.join(tokens)[:250] if tokens else True
            key, tokens = token, []
        else:
            tokens.append(token)
    return params


def csv_table(path, limit):
    data = limited(path, limit)
    return csv.DictReader(io.StringIO(data.decode('utf-8', 'replace'))) if data else ()


def unsigned(value):
    try:
        n = int(value)
        return n if 0 <= n <= 2**53 else None
    except (ValueError, TypeError):
        return None


def receipt(data):
    refs = Counter()
    for line in data.splitlines():
        fields = line.decode('utf-8', 'replace').split(maxsplit=4)
        if len(fields) != 5:
            return Counter()
        lev, sign, n, seed, folder = fields
        lev, n, seed = map(unsigned, (lev, n, seed))
        if lev is None or lev > 32 or sign not in ('1', '-1') or n is None or seed is None:
            return Counter()
        refs[(lev, int(sign), n, seed, folder)] += 1
    return refs


def source_hash(data):
    value = 14695981039346656037
    for byte in data:
        value = ((value ^ byte) * 1099511628211) & 0xffffffffffffffff
    return format(value, 'x')


def source_round_links(output, selected, raw_source, assembly):
    """Look up immutable receipt matches and separately bracket directly logged creations."""
    folders = Counter()
    for key, count in selected.items():
        folders[key[-1]] += count
    diags, origins, completions, starts = {}, {}, {}, {}
    pid, seq, ctx = None, None, None
    lines, _ = window(output / 'fullauto_history.jsonl', 384 * 1024, 1408 * 1024)
    for line in lines:
        try:
            e = json.loads(line.decode('utf-8')) if 0 < len(line) <= 96 * 1024 else {}
        except (UnicodeError, ValueError):
            e = {}
        who, sequence = e.get('controller_pid'), e.get('sequence')
        if pid != who or type(seq) is not int or type(sequence) is not int or seq + 1 != sequence:
            ctx, starts = None, {}
        pid, seq = who, sequence
        v = e.get('data', {})
        if not isinstance(v, dict):
            continue
        name = e.get('event')
        if name == 'parameter_snapshot' and v.get('file') == 'fullauto_status.json':
            state = v.get('value', {})
            ctx = state.get('round') if state.get('status') == 'evaluating' else None
        if name == 'round_diagnostics' and type(v.get('round')) is int:
            digest = v.get('sources_fnv1a64')
            if isinstance(digest, str) and re.fullmatch('[0-9a-f]{1,16}', digest):
                diags.setdefault(digest, {})[v['round']] = v.get('folder')
        folder = v.get('folder')
        if type(ctx) is not int or not isinstance(folder, str) or folder not in folders:
            continue
        if name in ('worker_start', 'cutoff_correction_start'):
            starts[(name, folder)] = ctx
        elif name in ('worker_complete', 'cutoff_correction_complete'):
            completions.setdefault(ctx, set()).add(folder)
            start = 'worker_start' if name == 'worker_complete' else 'cutoff_correction_start'
            if starts.pop((start, folder), None) == ctx:
                origins.setdefault(folder, set()).add(ctx)
    observed = {}
    for folder, rounds in origins.items():
        if len(rounds) != 1:
            continue
        rn = next(iter(rounds))
        if assembly['round'] is None or rn > assembly['round']:
            continue
        row = observed.setdefault(rn, dict(round=rn, source_refs=0, unique_sources=0))
        row['source_refs'] += folders[folder]
        row['unique_sources'] += 1
    assembly['creation_rounds'] = [observed[k] for k in sorted(observed)]
    assembly['completion_rounds'] = [dict(round=rn, unique_sources=len(group), source_refs=sum(folders[f] for f in group))
                                     for rn, group in sorted(completions.items())
                                     if assembly['round'] is not None and rn <= assembly['round']]
    assembly['source_origin_unknown_refs'] = sum(folders.values()) - sum(v['source_refs'] for v in observed.values())
    assembly['source_origin_unknown_unique'] = len(folders) - sum(v['unique_sources'] for v in observed.values())

    selected_hash = source_hash(raw_source)
    candidates = sorted(diags.get(selected_hash, {}))
    # One unsigned timestamp cannot disambiguate repeated identical signed receipts.
    # Expose matches even if more than one round published that receipt.
    assembly['receipt_matching_rounds'] = candidates
    links = {}
    def register(rounds, other):
        shared = selected & other
        for rn in rounds:
            if assembly['round'] is not None and rn > assembly['round']:
                continue
            links[rn] = dict(round=rn, matched_refs=sum(shared.values()),
                             matched_unique_sources=len({r[-1] for r in shared}), receipt_refs=sum(other.values()))

    own_rounds = set(candidates)
    if assembly['round'] is not None:
        own_rounds.add(assembly['round'])
    register(own_rounds, selected)
    if assembly['round'] is None:
        # An undated archived publication can prove an identical stage receipt was
        # used at a named round, but cannot safely order other receipts around it.
        assembly['source_rounds'] = [links[k] for k in sorted(links)]
        return

    # The memory controller prunes immutable public generations. Its manifest lists the
    # exact hash of the signed source receipt even when the virtual round directory is gone.
    paths = []
    public = output / 'public_snapshots'
    if public.is_dir() and public.resolve() == public:
        with os.scandir(str(public)) as entries:
            for item in itertools.islice(entries, 8):
                if re.fullmatch('[a-f0-9]{1,16}', item.name):
                    paths.append(Path(item.path) / 'stage_sources.tsv')
    for rounds in diags.values():
        for rn, directory in rounds.items():
            if isinstance(directory, str):
                path = Path(directory)
                if path.parent == output / 'round_snapshots' and re.fullmatch(r'round[0-9]+_[a-f0-9]+', path.name):
                    paths.append(path / 'stage_sources.tsv')
    remaining = 2 * 1024 * 1024
    inspected = {selected_hash}
    for path in list(dict.fromkeys(paths))[:24]:
        if remaining < 1 or not safe_file(path):
            continue
        data = limited(path, min(remaining, 768 * 1024))
        remaining -= len(data)
        if not data:
            continue
        hash_ = source_hash(data)
        if hash_ in inspected or hash_ not in diags:
            continue
        inspected.add(hash_)
        other = receipt(data)
        if other:
            register(diags[hash_], other)
    assembly['source_rounds'] = [links[k] for k in sorted(links)]


def stage_assembly(output, matrix, marker, previous=None):
    parent = matrix.parent
    accepted = marker_at(obj(parent/'acceptance.json'), output, previous) if parent==output/'operator_accepted_6pct' else {}
    operator_final = accepted.get('matrix') == str(matrix) and accepted.get('status') == 'converged'
    final = matrix == output / 'mueller_fullauto.dat' or operator_final
    pilot = not final and (marker.get('phase') == 'depth_selection' or
                            (safe_file(parent / 'mueller_anchor.dat') and safe_file(parent / 'mueller_reference.dat')))
    kind = 'final' if final else 'pilot' if pilot else 'round'
    status = accepted if operator_final else (obj(output / 'fullauto_status.json') if final else marker)
    rn = status.get('round') if not pilot else None
    legacy = re.fullmatch(r'round([0-9]+)_[0-9a-f]+', parent.name)
    if rn is None and not pilot and legacy and parent.parent == output / 'round_snapshots':
        rn = int(legacy.group(1))
    assembly = dict(kind=kind, matrix_path=str(matrix), round=rn, candidate=marker.get('candidate'), levels=[],
                    source_rounds=[], creation_rounds=[], completion_rounds=[], receipt_matching_rounds=[], source_examples=[])
    for name in ('source_path full_rows direct_rows support_rows guard_rows interpolated_rows phi_min phi_max '
                 'source_ref_count unique_source_count pilot_count_min pilot_count_max matrix_rows matrix_direct_rows '
                 'matrix_interpolated_rows source_origin_unknown_refs source_origin_unknown_unique').split():
        assembly[name] = None
    if pilot:
        counts = [unsigned(row.get('count_per_seed')) for row in csv_table(parent / 'parameters_accuracy.csv', 512 * 1024)]
        if counts and all(n is not None for n in counts):
            assembly.update(pilot_count_min=min(counts), pilot_count_max=max(counts),
                            direct_rows=len(counts), matrix_rows=len(counts), matrix_direct_rows=len(counts), matrix_interpolated_rows=0)
        assembly['coverage'] = 'Парный пилот глубины. Числа ориентаций взяты из таблицы по углам выбранного пилота.'
        return assembly
    schema = obj(parent / 'matrix_output_schema.json')
    for k in ('full_rows', 'direct_rows', 'support_rows'):
        assembly[k] = unsigned(schema.get(k))
    if assembly['direct_rows'] is not None and assembly['support_rows'] is not None:
        assembly['guard_rows'] = assembly['direct_rows'] - assembly['support_rows']
    def tally(name, expected):
        counts = Counter(row.get('value_source') for row in csv_table(parent / name, 3 * 1024 * 1024))
        if counts and None not in counts and (expected is None or sum(counts.values()) == expected):
            return counts
        return {}
    full = tally('mueller_fullauto_annotated.csv', assembly['full_rows'])
    if full:
        assembly['interpolated_rows'] = full.get('interpolated', 0)
    table = full if final else tally('mueller_evaluated_annotated.csv', assembly['direct_rows'])
    assembly['matrix_rows'] = assembly['full_rows' if final else 'direct_rows']
    if table:
        assembly.update(matrix_rows=sum(table.values()),
                        matrix_direct_rows=sum(n for k, n in table.items() if k in ('direct', 'direct_bin')),
                        matrix_interpolated_rows=table.get('interpolated', 0))

    src = parent / ('final_stage_sources.tsv' if final else 'stage_sources.tsv')
    assembly['source_path'] = str(src) if safe_file(src) else None
    data = limited(src, 768 * 1024)
    refs = receipt(data)
    levels = {}
    def level(l):
        return levels.setdefault(l, dict(level=l, depth=None, lower_depth=None, n_min=None, n_max=None,
                                         seeds=set(), plus_refs=0 if refs else None, minus_refs=0 if refs else None))
    def sample(st, n):
        if n is not None:
            st['n_min'] = n if st['n_min'] is None else min(n, st['n_min'])
            st['n_max'] = n if st['n_max'] is None else max(n, st['n_max'])
    for (l, sign, n, seed, directory), nrefs in refs.items():
        st = level(l)
        sample(st, n)
        st['seeds'].add(seed)
        st['plus_refs' if sign == 1 else 'minus_refs'] += nrefs
        if len(assembly['source_examples']) < 8:
            assembly['source_examples'].append(dict(level=l, sign=sign, n=n, seed=seed, source=Path(directory).name))
    phi, depths = set(), {}
    for row in csv_table(parent / 'level_prefix_stability.csv', 2 * 1024 * 1024):
        l, dep = unsigned(row.get('level')), unsigned(row.get('depth'))
        if l is None or l > 32:
            continue
        st = level(l)
        if dep is not None:
            depths.setdefault(l, set()).add(dep)
        # count_per_seed describes the production prefix; reference_count_per_seed is its diagnostic comparator.
        sample(st, unsigned(row.get('count_per_seed')))
        points = unsigned(row.get('phi_points'))
        if points is not None:
            phi.add(points)
    if phi:
        assembly.update(phi_min=min(phi), phi_max=max(phi))
    for l in sorted(levels):
        st = levels[l]
        for field, idx in [('depth', l), ('lower_depth', l - 1)]:
            if len(depths.get(idx, ())) == 1:
                st[field] = next(iter(depths[idx]))
        st['seeds'] = sorted(st['seeds'])
        assembly['levels'].append(st)
    if refs:
        assembly.update(source_ref_count=sum(refs.values()), unique_source_count=len({r[-1] for r in refs}))
        source_round_links(output, refs, data, assembly)
    assembly['coverage'] = ('Знаки и источники взяты из ведомости сборки этой матрицы. Совпадения по раундам '
                            'сопоставляют подписанные записи. Раунд создания указан при парных событиях запуска и '
                            'завершения в одном раунде. Состав внутренних агрегатов может храниться только в памяти.'
                            if refs else 'Ведомость источников недоступна. Показаны параметры из файлов выбранной публикации.')
    return assembly


def detail(root, host, job_id, publication_path, archived=None):
    config = obj(root / 'config.json', 1024 * 1024)
    if config.get('host') != host or config.get('campaign_root') != str(root):
        raise ValueError('campaign identity mismatch')
    if not re.fullmatch(ID_PATTERN, job_id):
        raise ValueError('invalid job ID')
    if publication_path and (not isinstance(publication_path, str) or len(publication_path) > 1024
                             or not Path(publication_path).is_absolute() or '..' in Path(publication_path).parts):
        raise ValueError('invalid publication path')
    previous = None
    if archived:
        # The local run-copy registry binds one output to one historical job.
        # Never borrow logs or status from a newer run with the same ID.
        folder, previous, final = archived
        path = Path(folder)
        if (root.parent not in path.parents or root in path.parents or path.name != Path(previous).name
                or not path.is_absolute() or '..' in path.parts or path.parent.name != 'results'):
            raise ValueError('invalid stored attempt path')
        record = dict(output=folder, state='converged' if final else 'intermediate')
        output, rec = record_for(path.parent, job_id, record, publication_path)
        if output is None:
            return None
        rows = [dict(arguments=obj(output / 'controller_command.json').get('argv', []))]
        jobs = {}
    else:
        rows = [r for r in obj(root / 'jobs.json', 12 * 1024 * 1024).get('jobs', []) if r.get('id') == job_id]
        jobs = obj(root / 'status.json', 20 * 1024 * 1024).get('jobs', {})
        if len(rows) != 1 or job_id not in jobs:
            return None
        record = jobs[job_id]
        parent = Path(rows[0]['lan_parent']) if rows[0].get('lan_request_sha256') and rows[0].get('lan_parent') else root / 'results'
        output, rec = record_for(parent, job_id, record, publication_path)
    events = []
    params = launch_parameters(rows[0], rec or record)
    result = dict(events=events, parameters=params, integrals={}, integral_source=None, integral_scope=None,
                  assembly=None, matrix_path=None, log_paths=[], coverage='Каталог расчёта пока недоступен.',
                  round_series={k: [] for k in REFINEMENT}, round_series_coverage='Нет данных по раундам.')
    # Timings belong to the recorded attempt; a transferred record may have no times.
    for k in ('started', 'finished', 'elapsed_seconds'):
        if k in (rec or record):
            result[k] = scalar((rec or record)[k])
    if rec.get('state') == 'running' and isinstance(result.get('started'), (float, int)):
        result['elapsed_seconds'] = max(0, time.time() - result['started'])
    log_root = output.parent.parent if archived else root
    log = Path((rec or record).get('log') or str(log_root / 'logs' / ((output.name if archived else job_id) + '.log')))
    if (log.parent == log_root / 'logs' and (log.name == job_id + '.log' or log.name.startswith(job_id + '_'))
            and safe_file(log)):
        result['log_paths'].append(str(log))
    event(events, 'Параметры запуска', select(params, ['--method', '--backend', '--fullauto', '--symmetry',
                                                   '--fullauto-theta-range', '--fullauto-trace-backend', '--fullauto-cutoffs']))
    if output is None or any(k != job_id and z.get('output') == str(output) for k, z in jobs.items()):
        return result
    result['origin_directory'] = str(output)
    storage = obj(output / 'fullauto_storage.json')
    if isinstance(storage, dict) and storage.get('delete_checkpoint_on_success') is True:
        result['checkpoint_cleanup'] = 'retired' if storage.get('checkpoint_retired') is True else 'requested'
    journal = output / 'fullauto_history.jsonl'
    if safe_file(journal):
        result['log_paths'].append(str(journal))
    matrix, current = chosen_paths(output, rec.get('state'), publication_path, previous)
    if matrix:
        result['matrix_path'] = str(matrix)
        result['origin'] = str(matrix)
        result['matrix_on_server'] = True
        marker = marker_at(obj(output / 'intermediate_current.json'), output, previous)
        result['assembly'] = stage_assembly(output, matrix, marker if marker.get('matrix') == str(matrix) else {}, previous)
        tsv = matrix.parent / 'mueller_fullauto_integrals.tsv'
        content = limited(tsv, 48 * 1024)
        if content:
            row = next(csv.DictReader(content.decode('utf-8', 'replace').splitlines(), delimiter='\t'), {})
            vals = {k: from_table(v) for k, v in row.items() if isinstance(k, str) and k and v not in ('', None)}
            if any(isinstance(vals.get(key), (int, float)) for key in ('Cext', 'Csca', 'Qext', 'Qsca', 'angular_scattering_integral')):
                result.update(integrals=vals, integral_source=str(tsv),
                              integral_scope='Итог выбранного расчёта' if result['assembly']['kind']=='final' else 'Выбранный снимок')
        integral_log = matrix.parent / 'fullauto_integrals.log'
        if safe_file(integral_log):
            result['log_paths'].append(str(integral_log))
    if publication_path and (not current or (matrix and matrix.parent != output)):
        if matrix:
            marker = marker_at(obj(output / 'intermediate_current.json'), output, previous)
            if marker.get('matrix') != str(matrix):
                marker = {}
            evidence_round = result['assembly']['round']
            if type(evidence_round) is int:
                marker.setdefault('round', evidence_round)
            prior, _, result['round_series'], result['round_series_coverage'] = history(output, pinned=matrix, marker=marker, previous=previous)
            events.extend(prior)
            schema = obj(matrix.parent / 'matrix_output_schema.json')
            selection = select(schema, ['method', 'full_rows', 'direct_rows', 'support_rows', 'interpolation_policy'])
            selection.update(select(obj(matrix.parent / 'angular_sampling.json'), ['angular_sampling_pass',
                                    'angular_sampling_enabled', 'angular_sampling_noise95', 'angular_sampling_tolerance']))
            table = limited(matrix.parent / 'parameters_accuracy.csv', 1024 * 1024)
            if table:
                reader = csv.DictReader(table.decode('utf-8', 'replace').splitlines())
                names = [k for k in reader.fieldnames or [] if re.fullmatch(r'N_level[0-9]{1,2}', k)][:12]
                maxima = {}
                for vals in reader:
                    for key in names:
                        value = from_table(vals.get(key))
                        if isinstance(value, (int, float)):
                            maxima[key] = max(maxima.get(key, value), value)
                selection.update({key + '_max': v for key, v in maxima.items()})
            params.update(selection)
            event(events, 'Параметры сохранённой матрицы', selection)
        result['coverage'] = ('Сохранённый снимок. Интегралы относятся к этой публикации. Параметры запуска относятся ко всему расчёту.'
                              if matrix else 'Выбранная публикация больше не доступна на сервере. Показаны параметры запуска.')
        return result
    baseline = obj(output / 'fullauto_parameters.json')
    params.update(select(baseline, PARAM))
    for k, v in select(baseline, list(baseline)[:145]).items():
        params.setdefault(k, v)
    event(events, 'Начальные настройки', select(baseline, ('epsilon interpolation_budget initial_count initial_theta_support '
          'min_phi max_phi depth_start depth_maximum max_count').split()))
    for name, title, keys in (
        ('initial_calibration', 'Начальная калибровка φ', 'selected_phi phi_candidates pilot_count calibration_depth calibration_theta mirror_gamma block warp'),
        ('dense_theta_pilot', 'Пилот по θ', 'count_per_seed requested_count_per_seed reference_rows support_rows refinements max_paired_residual95_scaled_M11 pilot_budget independent_production_seeds'),
        ('depth_startup', 'Стартовый пилот', 'order phi kernel_pipeline pilot_count theta_rows seconds full_phi_search_deferred'),
    ):
        data = obj(output / (name + '.json'))
        vals = select(data, keys.split()) or select(data, list(data)[:10])
        event(events, title, vals)
    candidates = limited(output / 'depth_candidates.csv', 96 * 1024)
    for candidate in list(csv.DictReader(candidates.decode('utf-8', 'replace').splitlines()))[:32]:
        event(events, 'Проверка глубины', {k: from_table(v) for k, v in candidate.items() if k and v})
    for name, title, keys in (
        ('depth_selection', 'Выбор глубины', 'target_depth count_per_seed reference_depth comparison_depth budget residual_upper95 pilot_passed selection'),
        ('cutoff_calibration', 'Выбор порога отсечения', 'enabled selected physical_target correction_fraction minimum_block supported'),
        ('symmetry_checks_policy', 'Симметрия', 'policy numerical_pilots rotation_beta_factor rotation_gamma_factor mirror_enabled symmetry_error_verified'),
    ):
        data = obj(output / (name + '.json'))
        values = select(data, keys.split())
        more = select(data, list(data)[:24])
        # Prefix generic names such as enabled and policy with their producing file.
        params.update({name + '.' + k: v for k, v in more.items()})
        event(events, title, dict(more, **values))
    changes, clipped, result['round_series'], result['round_series_coverage'] = history(output)
    events.extend(changes)
    latest = obj(output / 'fullauto_status.json')
    params.update(select(latest, list(latest)[:180]))
    params.update(select(latest, STATE))
    event(events, 'Состояние контроллера', select(latest, STATE), latest.get('round'))
    if rec.get('state') == 'running':
        for name, label, fields in (
            ('depth_search_progress', 'Пилот глубины', 'phase status candidate reference_depth comparison_depth count_per_seed active_theta_rows attempt'),
            ('orientation_progress', 'Последний префикс ориентаций', 'phase depth seeds completed_prefix requested_prefix block_size theta_rows'),
            ('execution_progress', 'Выполнение', 'phase round phase_native_blocks_committed phase_angle_orientation_samples_committed native_requests_submitted native_requests_returned')
        ):
            values = select(obj(output / (name + '.json')), fields.split())
            event(events, label, values, values.get('round'))
    result['coverage'] = ('Сохранённые этапы и изменения по раундам. Прочитаны начало и конец журнала. '
                          'Для длинного ряда показаны первые 8 и последние 64 раунда.' if clipped
                          else 'Сохранённые этапы и изменения по раундам из файлов контроллера.')
    return result
