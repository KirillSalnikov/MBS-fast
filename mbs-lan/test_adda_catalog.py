import csv
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest

import adda_catalog
import import_adda
import matrices
import selection_export


def result_archive(path, *, origin='production', scalar=False, updated=100, bad_scale=False):
    wave=.532
    native=np.array([[0.]+list(range(1,17)),[180.]+list(range(2,18))],dtype=float)
    physical=native.copy();physical[:,1:] *= (wave/(2*math.pi))**2
    prefix='current_series/series/'+origin+'/jobs/s000_column_w0p532'
    row=dict(origin=origin,job_id='s000_column_w0p532',updated=updated,shape='column',lambda_um=wave,
             xeq=.1,nr=1.3116,ni=0,precision_policy='legacy',M11_um2_per_sr=physical[-1,1],
             archive_metadata_path=prefix+'/run_metadata.json',archive_matrix_path='' if scalar else prefix+'/mueller',
             archive_geometry_path='')
    catalog=io.StringIO();w=csv.DictWriter(catalog,fieldnames=row);w.writeheader();w.writerow(row)
    with ZipFile(path,'w') as z:
        z.writestr('catalog_latest.csv',catalog.getvalue())
        z.writestr(prefix+'/certificate.json',json.dumps(dict(host='cpu-example',occupied_dipoles=100,wall_seconds=12)))
        z.writestr(prefix+'/payload.json',json.dumps(dict(xeq=.1,lambda_um=wave)))
        if scalar:
            z.writestr(prefix+'/backscatter.json',json.dumps(dict(theta=180,M11_um2_per_sr=physical[-1,1],M22_um2_per_sr=None)))
        else:
            text=io.StringIO();np.savetxt(text,native,header='theta '+' '.join(f's{i}{j}' for i in range(1,5) for j in range(1,5)),comments='')
            z.writestr(prefix+'/mueller',text.getvalue())
            text=io.StringIO()
            if bad_scale:physical[:,1:] *= 2
            np.savetxt(text,physical,delimiter=',',header='theta,'+','.join(matrices.ELEMENTS),comments='')
            z.writestr(prefix+'/mueller_physical.csv',text.getvalue())
    return native,physical


def test_units_roundtrip_native_download_and_partial_export(tmp_path,monkeypatch):
    full=tmp_path/'full.zip';scalar=tmp_path/'scalar.zip';root=tmp_path/'import'
    native,physical=result_archive(full)
    result_archive(scalar,origin='backscatter',scalar=True,updated=200)
    index=import_adda.import_archives([full,scalar],root)
    assert index['summary']['records']==2 and index['summary']['backscatter_only']==1
    fullrow,backrow=index['entries']
    assert fullrow['adda_latest'] and not backrow['adda_latest']
    assert math.isclose(fullrow['size'],.1*.532/(2*math.pi))
    entry=matrices.Entry(fullrow,root/fullrow['file'])
    result=adda_catalog.read(entry)
    assert np.array_equal(result['elements']['M11'],physical[:,1])
    assert len(result['elements'])==16
    raw=adda_catalog.source_bytes(fullrow)
    assert np.array_equal(np.loadtxt(io.BytesIO(raw),skiprows=1),native)
    partial=matrices.Entry(backrow,root/backrow['file'])
    assert adda_catalog.read(partial)==dict(theta=[180.],elements={'M11':[physical[-1,1]]})
    class Publications:
        def catalog(self):return [fullrow,backrow]
    monkeypatch.setattr(matrices,'_index',lambda:{fullrow['id']:entry,backrow['id']:partial})
    out=tmp_path/'selection.tsv'
    selection_export.series_table(Publications(),dict(kind='all',ids=[backrow['id']],intervals={'ADDA':[[180,180]]}),out)
    row=next(csv.DictReader(out.open(),delimiter='\t'))
    assert row['method']=='ADDA' and row['M12']=='' and float(row['M11'])==physical[-1,1]
    assert 'ADDA' in row['sample_180']


def test_bad_units_do_not_replace_published_index(tmp_path):
    source=tmp_path/'bad.zip';root=tmp_path/'state';root.mkdir()
    index=root/'index.json';index.write_text('previous verified index')
    result_archive(source,bad_scale=True)
    with pytest.raises(AssertionError):import_adda.import_archives([source],root)
    assert index.read_text()=='previous verified index'


def test_catalog_hides_only_adda_backscatter_only_results(tmp_path, monkeypatch):
    entries = {}
    def add(ident, method, lo, hi, rows, latest=True):
        info = dict(id=ident, method=method, theta_min=lo, theta_max=hi,
                    rows=rows, adda_latest=latest)
        entries[ident] = matrices.Entry(info, tmp_path/ident)

    add('latest-only', 'ADDA', 180, 180, 1)
    add('older-only', 'ADDA', 180, 180, 1, False)
    add('full', 'ADDA', 0, 180, 721)
    add('older-full', 'ADDA', 0, 180, 721, False)
    add('forward', 'ADDA', 0, 0, 1)
    add('po', 'PO', 180, 180, 1)
    add('go', 'GO', 180, 180, 1)
    monkeypatch.setattr(matrices, '_index', lambda: entries)
    assert {row['id'] for row in matrices.catalog()} == {
        'full', 'older-full', 'forward', 'po', 'go'}
    assert len(matrices._index()) == 7
