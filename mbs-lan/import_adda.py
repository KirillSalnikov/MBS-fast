"""Import verified result archives; no remote solver or production queue is changed.

Usage: python import_adda.py BASE.zip [NEW_RESULTS.zip ...]
The immutable index is published atomically after every selected matrix is checked.
"""
import argparse
import collections
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
import adda_catalog


def import_archives(paths, root=None):
    root = Path(root) if root is not None else adda_catalog.ROOT
    root.mkdir(parents=True, exist_ok=True)
    selected = {}
    for path in paths:
        path = Path(path).resolve()
        with ZipFile(path) as z:
            name = 'catalog_latest.csv' if 'catalog_latest.csv' in z.namelist() else next(n for n in z.namelist() if n.endswith('/catalog.csv'))
            for row in csv.DictReader(io.StringIO(z.read(name).decode())):
                key = (row['origin'], row['job_id'])
                if key not in selected or float(row['updated']) >= float(selected[key][0]['updated']):
                    selected[key] = (row, path)
    entries = []
    archives = {p: ZipFile(p) for p in {p for _, p in selected.values()}}
    try:
        for count, (row, path) in enumerate(selected.values(), 1):
            z = archives[path]
            ident = 'adda-'+row['origin']+'-'+row['job_id']
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', ident):
                raise ValueError('Некорректный идентификатор '+ident)
            prefix = row['archive_metadata_path'].rsplit('/', 1)[0]
            cert_member, payload_member = prefix+'/certificate.json', prefix+'/payload.json'
            cert = json.loads(z.read(cert_member))
            wave, xeq = float(row['lambda_um']), float(row['xeq'])
            req = xeq*wave/(2*math.pi)
            factor = (wave/(2*math.pi))**2
            native_member = row.get('archive_matrix_path') or prefix+'/backscatter.json'
            raw = z.read(native_member)
            if row.get('archive_matrix_path'):
                physical_member = prefix+'/mueller_physical.csv'
                data = z.read(physical_member)
                native = np.loadtxt(io.BytesIO(raw), skiprows=1, ndmin=2)
                physical = np.loadtxt(io.BytesIO(data), delimiter=',', skiprows=1, ndmin=2)
                expected_header = ['theta']+[f'M{i}{j}' for i in range(1,5) for j in range(1,5)]
                assert data.splitlines()[0].decode().split(',') == expected_header, ident
                assert native.shape == physical.shape and physical.shape[1] == 17, ident
                assert np.array_equal(native[:,0], physical[:,0]), ident
                assert np.allclose(native[:,1:]*factor, physical[:,1:], rtol=2e-13, atol=1e-300), ident
                elements = expected_header[1:]
                scope = 'Все 16 элементов на исходной угловой сетке; θ=0–180°.' if physical[0,0]==0 and physical[-1,0]==180 else 'Матрица на сохранённых углах; без дополнения отсутствующих углов.'
            else:
                values = json.loads(raw)
                elements = [k for k in ('M11','M22') if values.get(k+'_um2_per_sr') is not None]
                assert elements and 'M11' in elements, ident
                physical = np.array([[180.]+[values[k+'_um2_per_sr'] for k in elements]])
                data = (','.join(['theta']+elements)+'\n'+','.join(format(v,'.17g') for v in physical[0])+'\n').encode()
                scope = 'Только точка θ=180° и сохранённые элементы '+', '.join(elements)+'. Другие углы и элементы отсутствуют.'
            assert np.isfinite(physical).all() and np.all(np.diff(physical[:,0])>0), ident
            assert 0<=physical[0,0]<=physical[-1,0]<=180, ident
            if physical[-1,0]==180:
                assert math.isclose(physical[-1,1], float(row['M11_um2_per_sr']), rel_tol=1e-7, abs_tol=1e-300), ident
            digest = hashlib.sha256(data).hexdigest()
            relative = 'matrices/'+digest+'.csv'
            target = root/relative
            if not target.is_file():
                target.parent.mkdir(exist_ok=True)
                temp = target.with_suffix('.tmp'); temp.write_bytes(data); temp.replace(target)
            assert hashlib.sha256(target.read_bytes()).hexdigest()==digest, ident
            fixed = cert.get('fixed_dpl')==20 or row.get('precision_policy')=='fixed_dpl20_orientation_only_v6'
            note = ('Фиксированные 20 DPL; сходимость по дипольной сетке не проверялась.' if fixed else 'Критерии сходимости сохранены в сертификате; общий допуск не объявляется ошибкой всей матрицы.')
            origin = row['origin']; shape = str(row['shape'])
            error = cert.get('estimated_combined_error')
            stamp = float(row['updated'])
            entries.append(dict(
                id=ident, file=relative, shape=shape, shape_label=adda_catalog.SHAPES.get(shape,shape),
                size=req, size_measure='r_eq', size_label=f'r_eq = {req:.9g} мкм · ka_eq = {xeq:.7g}',
                xeq=xeq, wave=wave, m_real=float(row['nr']), m_imag=float(row['ni']),
                method='ADDA', mode='orientation_average', state='archived',
                theta_min=float(physical[0,0]), theta_max=float(physical[-1,0]),
                angles=f'{physical[0,0]:g}–{physical[-1,0]:g}°', rows=len(physical),
                available_elements=elements, angular_note=scope, accuracy_note=note,
                normalization='Mij = Sij·(λ/2π)², мкм²/ср', sha256=digest,
                date=datetime.fromtimestamp(stamp,timezone.utc).date().isoformat(),
                finished=stamp, source='ADDA/RNF · '+adda_catalog.SERIES.get(origin,origin),
                adda_series=origin, series_label=adda_catalog.SERIES.get(origin,origin),
                precision_policy=row.get('precision_policy'), error_percent=None,
                estimated_combined_change_percent=100*error if error is not None else None,
                N=cert.get('signature',{}).get('N',cert.get('occupied_dipoles')),
                fixed_dpl=cert.get('fixed_dpl'), discretization_error_checked=cert.get('discretization_error_checked'),
                host=cert.get('host'), origin=row.get('source_result'),
                native_archive=str(path), native_member=native_member,
                native_sha256=hashlib.sha256(raw).hexdigest(),
                certificate_member=cert_member, payload_member=payload_member,
            ))
            if count%500==0:
                print(json.dumps(dict(processed=count,total=len(selected))),flush=True)
    finally:
        for z in archives.values():
            z.close()
    latest = {}
    for entry in entries:
        key = (entry['shape'],entry['wave'],entry['xeq'],entry['m_real'],entry['m_imag'])
        rank = (len(entry['available_elements'])==16,entry['rows']>1,entry['finished'])
        if key not in latest or rank>latest[key][0]:
            latest[key] = rank,entry['id']
    latest_ids = {v[1] for v in latest.values()}
    for entry in entries:
        entry['adda_latest'] = entry['id'] in latest_ids
    result = dict(snapshot=datetime.now(timezone.utc).isoformat(),entries=entries,
                  summary=dict(records=len(entries),latest=len(latest_ids),
                               angular=sum(r['rows']>1 for r in entries),
                               backscatter_only=sum(r['rows']==1 for r in entries),
                               shapes=dict(collections.Counter(r['shape'] for r in entries)),
                               waves=sorted({r['wave'] for r in entries})),
                  sources=[str(Path(p).resolve()) for p in paths],
                  verification='Every saved element compared to native Sij*(lambda/(2*pi))**2; backward M11 compared to certificate metadata. Scalar-only results remain partial.')
    pending=root/'index.tmp'
    pending.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False))
    pending.replace(root/'index.json')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives',nargs='+',type=Path)
    args=parser.parse_args()
    print(json.dumps(import_archives(args.archives)['summary'],ensure_ascii=False,indent=2))
