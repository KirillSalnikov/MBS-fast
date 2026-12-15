"""Import the original per-size GO files, without expanding missing Mueller elements."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
import hashlib
import io
import json
import logging
import math
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from settings import state_dir, data_path

ROOT = state_dir()/'geometric-optics'
ELEMENTS = ('M11','M12','M21','M22','M33','M34','M43','M44')
POLE = 'GO · среднее по бину 179,75–180°'
NOTE = 'Строки GO усреднены по угловым бинам. Крайние бины 0–0,25° и 179,75–180°.'


def import_archive(archive):
    archive = Path(archive)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    ROOT.mkdir(parents=True,exist_ok=True)
    entries = []
    with TemporaryDirectory(dir=ROOT) as temp, ZipFile(archive) as z:
        folder = Path(temp)
        for member in sorted(z.namelist()):
            m=re.fullmatch(r'Hexagonal Column/([\d.]+)/RC_L([\d.]+)_lm([\d.]+)\.txt',member)
            if not m:
                continue
            wave,size,tag=map(float,m.groups())
            if wave != tag:raise ValueError(member)
            data=z.read(member)
            rows=list(csv.DictReader(io.StringIO(data.decode())))
            if len(rows) != 361 or not all(abs(float(r['theta'])-i/2) < 1e-9 for i,r in enumerate(rows)) or not all(
                    math.isfinite(float(r[k])) for r in rows for k in ELEMENTS):
                raise ValueError(member)
            name=Path(member).name
            (folder/name).write_bytes(data)
            entries.append(dict(file=name,member=member,size=size,wave=wave,sha256=hashlib.sha256(data).hexdigest()))
        if not entries:raise ValueError('Нет матриц GO')
        if not (ROOT/digest).exists():folder.rename(ROOT/digest)
    index=ROOT/'index.json'
    pending=index.with_suffix('.tmp')
    pending.write_text(json.dumps(dict(source=archive.name,digest=digest,entries=entries)))
    pending.replace(index)


@lru_cache(maxsize=256)
def verification_metadata(path, mtime_ns, byte_count):
    data = path.read_bytes()
    rows = csv.DictReader(io.StringIO(data.decode()))
    elements = tuple(key for key in rows.fieldnames if re.fullmatch(r'M[1-4][1-4]', key))
    if 'M11' not in elements or '2pi*dcos' not in rows.fieldnames:
        raise ValueError(path)
    count = 0
    for count, row in enumerate(rows, 1):
        if not math.isclose(float(row['theta']), (count - 1) / 2, rel_tol=0, abs_tol=1e-9) or not all(math.isfinite(float(row[k])) for k in elements):
            raise ValueError(path)
    if count != 361:
        raise ValueError(path)
    return hashlib.sha256(data).hexdigest(), elements, count


def verification_entries(root):
    from matrices import _entry
    files = []
    for path in sorted(root.glob('*/Arb1_Dmax*_lm*.txt')):
        match = re.fullmatch(r'Arb1_Dmax([\d.]+)_lm([\d.]+)\.txt', path.name)
        if match and match[2] == path.parent.name:
            files.append((path, Decimal(match[1]), float(match[2])))
    # The 0.532 table prints Dmax to tenths. Recover a nominal label only when
    # exactly one size from the higher precision table rounds to the given Dmax.
    sizes = {size for _, size, wave in files if wave == 1.55}
    for path, size, wave in files:
        nominal = size
        if wave == 0.532:
            matches = [d for d in sizes if d.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP) == size]
            if len(matches) == 1:
                nominal = matches[0]
        try:
            stat = path.stat()
            digest, elements, count = verification_metadata(path, stat.st_mtime_ns, stat.st_size)
        except (OSError, ValueError, KeyError, csv.Error):
            logging.warning('Invalid GO reference matrix: %s', path)
            continue
        yield _entry(path, 'go-' + path.stem, 'arb', float(size), wave, 0, 180,
                     'reference', None, root.name, method='GO', mode='geometric',
                     member=str(path.relative_to(root)), available_elements=elements,
                     nominal_size=float(nominal), rows=count, sha256=digest, angular_note=NOTE,
                     normalization='Исходные значения GO')


def entries():
    from matrices import ARTIFACTS, _entry
    index_file = ROOT/'ice-index.json'
    if index_file.is_file():
        catalog=json.loads(index_file.read_bytes())
        for r in catalog['entries']:
            folder=ROOT/catalog['digest']
            extra={k:r[k] for k in ('size_label','nominal_size') if k in r}
            yield _entry(folder/r['file'],r['id'],r['shape'],r['size'],r['wave'],0,180,'reference',None,catalog['source'],
                         method='GO',mode='geometric',rows=r['rows'],sha256=r['sha256'],member=r['member'],
                         native_file=str(folder/r['native']),available_elements=r['available_elements'],
                         angular_note=r['angular_note'],normalization='Исходные значения GO',**extra)
    yield from verification_entries(data_path('go_verification'))
    manifest=ROOT/'index.json'
    if not manifest.exists():return
    index=json.loads(manifest.read_bytes())
    # Earlier GO/PO comparisons verified dimensions for specific original files.
    # Use their content hashes because GO filenames contain L but omit D.
    diameters={}
    prior=ARTIFACTS/'columns_po_go_20261027_151754'/'Columns_PO_GO_20261027'
    for file in prior.glob('*/Геометрическая_оптика_0-180град/parameters.json'):
        meta=json.loads(file.read_bytes())
        if meta['source_archive_sha256']==index['digest']:
            diameters[meta['source_csv_sha256']]=meta['particle']['D_um']
    for row in index['entries']:
        yield _entry(ROOT/index['digest']/row['file'],'go-'+row['file'][:-4],'column',
                     row['size'],row['wave'],0,180,'reference',None,index['source'],
                     method='GO',mode='geometric',diameter_um=diameters.get(row['sha256']),rows=361,sha256=row['sha256'],
                     available_elements=ELEMENTS,angular_note=NOTE,member=row['member'],
                     normalization='Исходные значения GO')


if __name__=='__main__':
    import_archive(sys.argv[1])
