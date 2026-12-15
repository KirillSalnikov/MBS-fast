"""Export complete published grids and their backward rows for a selected series."""
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from tempfile import NamedTemporaryFile

from fastapi import HTTPException
from fastapi.responses import FileResponse
from starlette.background import BackgroundTask

import matrices
import pole


MAX_REQUEST_BYTES = 2 * 1024 * 1024


def allowed_selection(request, catalog):
    if not isinstance(request, dict) or request.get('kind') not in ('all', 'back'):
        raise ValueError('Выберите вид выгрузки.')
    if 'ids' in request:
        ids = request['ids']
        if not isinstance(ids, list) or not ids or not all(isinstance(k, str) and k for k in ids):
            raise ValueError('Выберите хотя бы один расчёт.')
        by_id = {r['id']: r for r in catalog}
        if any(k not in by_id for k in ids):
            raise HTTPException(409, 'Состав каталога изменился. Обновите список расчётов.')
        return sorted((by_id[k] for k in dict.fromkeys(ids)), key=series_order)
    filters = request.get('series')
    if not isinstance(filters, list) or not 1 <= len(filters) <= 3:
        raise ValueError('Выберите форму и длину волны для каждого метода.')
    chosen = {}
    for selection in filters:
        if not isinstance(selection, dict):
            raise ValueError('Некорректная выборка.')
        method, shape = selection.get('method'), selection.get('shape')
        if method not in ('PO','GO','ADDA') or not isinstance(shape, str) or not shape:
            raise ValueError('Для каждого метода нужна форма и длина волны.')
        wave = float(selection['wave'])
        if not math.isfinite(wave) or wave <= 0:
            raise ValueError('Длина волны должна быть положительной.')
        for row in catalog:
            if (row.get('method', 'PO'), row['shape'], row['wave']) != (method, shape, wave):
                continue
            state = selection.get('state')
            actual = 'published' if row['state'] in ('final','archived','converged') else row['state']
            if state == 'partial':
                if actual in ('published','reference'):
                    continue
            elif state and state != actual:
                continue
            if selection.get('mode') and selection['mode'] != row.get('mode'):
                continue
            chosen[row['id']] = row
    return sorted(chosen.values(), key=series_order)


def series_order(row):
    return (row.get('size') is None, row.get('size') or 0, row['shape'], row['wave'], row.get('method','PO'), row['id'])


def filepart(label):
    return re.sub(r'[^a-zA-Z0-9._-]+', '_', str(label)).strip('.')[:120] or 'matrix'


def read_selection_matrix(publications, row):
    ident = row['id']
    if not ident.startswith('server-'):
        entry = matrices._index()[ident]
        values = matrices.read_entry(entry)
        return values, entry, None
    with publications.connect() as db:
        record = db.execute('SELECT meta,dat FROM publications WHERE id=?', (ident,)).fetchone()
    if not record:
        raise HTTPException(409, 'Публикация обновилась. Повторите выгрузку.')
    meta, raw = json.loads(record[0]), record[1]
    if meta.get('sha256') != row.get('sha256') or hashlib.sha256(raw).hexdigest() != row['sha256']:
        raise HTTPException(409, 'Публикация обновилась. Повторите выгрузку.')
    return matrices.read_matrix_bytes(raw), None, meta.get('pole_value_source')


def angle_ranges(body):
    ranges = body.get('intervals', {})
    if not isinstance(ranges, dict):
        raise ValueError('Некорректный диапазон углов.')
    for method, pairs in ranges.items():
        if method not in ('PO', 'GO', 'ADDA') or not isinstance(pairs, list) or not 1 <= len(pairs) <= 2:
            raise ValueError('Укажите один или два диапазона для метода.')
        for pair in pairs:
            if (not isinstance(pair, list) or len(pair) != 2 or
                    not all(type(v) in (float, int) for v in pair) or not 0 <= pair[0] <= pair[1] <= 180):
                raise ValueError('Углы должны быть в диапазоне от 0 до 180°.')
    return ranges


def pole_source(row, entry, elements, index, source_type):
    if row.get('method') == 'ADDA':
        return 'ADDA · сохранённая точка θ=180°, Mij в мкм²/ср'
    if row.get('method') == 'GO':
        return row.get('angular_note') or 'Строка 180° из таблицы GO'
    if entry is not None:
        _, source_type = pole.archive_pole(entry, {k: col[index] for k, col in elements.items()})
    if Path(row.get('origin') or '').name == 'mueller_evaluated.dat':
        source_type = 'direct'
    return source_type or 'stored'


def series_table(publications, body, target):
    chosen = allowed_selection(body, publications.catalog())
    ranges = angle_ranges(body)
    back = body['kind'] == 'back'
    included = []
    with target.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['size_um','theta_deg',*matrices.ELEMENTS,'method','shape','wavelength_um',
                         'mode','state','round','error_percent','id','size_label','sample_180'])
        for row in chosen:
            method = row.get('method', 'PO')
            values, entry, source_type = read_selection_matrix(publications, row)
            columns = [values['elements'].get(k) for k in matrices.ELEMENTS]
            metadata = (method,row['shape'],row['wave'],row.get('mode'),row['state'],row.get('round'),
                        row.get('error_percent'),row['id'],row.get('size_label'))
            emitted = False
            intervals = ranges.get(method)
            for i, theta in enumerate(values['theta']):
                if back and theta != 180:
                    continue
                if intervals and not any(lo <= theta <= hi for lo, hi in intervals):
                    continue
                sample = pole_source(row, entry, values['elements'], i, source_type) if theta == 180 else ''
                writer.writerow([row['size'],theta,*(c[i] if c is not None else '' for c in columns),*metadata,sample])
                emitted = True
            if emitted:
                included.append(row)
    if not included:
        message = 'В выбранных расчётах нет строк для этих углов.'
        if ranges and not back:
            message = 'В этом диапазоне нет узлов матрицы. Для значений на границах выберите «Точки графика · TSV».'
        raise HTTPException(404, message)
    return included


def export_series(publications, state_dir, body):
    with NamedTemporaryFile(dir=state_dir, suffix='.tsv', prefix='matrix-export-', delete=False) as stream:
        tmp = Path(stream.name)
    try:
        rows = series_table(publications, body, tmp)
        first = rows[0]
        pairs = {(r['shape'],r['wave']) for r in rows}
        stem = f"{filepart(first['shape'])}_lambda_{first['wave']:g}" if len(pairs)==1 else 'selected_series'
        suffix = 'backscatter' if body['kind']=='back' else 'matrices'
        return FileResponse(tmp, media_type='text/tab-separated-values; charset=utf-8',
                            filename=f'{stem}_{suffix}.tsv', background=BackgroundTask(tmp.unlink),
                            headers={'X-Matrix-Count':str(len(rows)), 'X-Size-Count':str(len({r['size'] for r in rows if r.get('size') is not None}))})
    except BaseException as error:
        tmp.unlink(missing_ok=True)
        if isinstance(error,(ValueError,KeyError,TypeError)):
            raise HTTPException(422,'Не удалось выгрузить выборку: '+str(error)) from error
        raise
