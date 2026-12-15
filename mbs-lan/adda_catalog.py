"""Published ADDA/RNF results. Values in the portal are physical Mij, µm²/sr."""
import csv
import io
import json
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

from settings import state_dir

ROOT = state_dir() / 'adda-rnf'
SHAPES = {
    'column': 'Столбики', 'plate': 'Пластины', 'bullet': 'Буллиты',
    'droxtal': 'Дроксталлы', 'bullet_rosette': 'Буллет-розетки',
    '1229': 'Агрегат RNF 1229', '15': 'Агрегат RNF 15',
    '1606': 'Агрегат RNF 1606', '1532': 'Агрегат RNF 1532',
    'yang8': 'Агрегат Yang / Ping · 8 столбиков',
}
SERIES = {
    'production': 'Исходная серия', 'backscatter': 'Уточнение назад',
    'recovery': 'Пересчёт по всем углам', 'new_shapes': 'Новые формы',
    'joined_rosette': 'Соединённая розетка', 'yang8': 'Агрегат Yang / Ping',
    'fully_adaptive': 'Адаптивная серия',
}


def entries():
    from matrices import Entry
    index = ROOT / 'index.json'
    if not index.is_file():
        return
    manifest = json.loads(index.read_bytes())
    for row in manifest['entries']:
        yield Entry(dict(row, database_snapshot=manifest['snapshot']), ROOT / row['file'])


@lru_cache(maxsize=4)
def archive(path):
    # Published archives are immutable. ZipFile serializes shared file access.
    return ZipFile(path)


def source_bytes(info, member=None):
    return archive(info['native_archive']).read(member or info['native_member'])


def read(entry):
    from matrices import _values
    with entry.file.open() as stream:
        return _values(stream.readline().strip().split(','), csv.reader(stream), allow_partial=True)


def detail(entry):
    info = entry.info
    certificate = json.loads(source_bytes(info, info['certificate_member']))
    payload = json.loads(source_bytes(info, info['payload_member']))
    certificate = {k:v for k,v in certificate.items() if k not in ('matrix', 'full_matrix')}
    events = []
    for phase, key in [('Дипольная сетка', 'geometry_history'), ('Ориентации', 'orientation_history')]:
        for values in certificate.get(key, certificate.get('history', []) if key=='orientation_history' else []):
            events.append(dict(step=phase, values=values))
    return dict(
        host=info.get('host'), job=info['id'], matrix_path=str(entry.file),
        origin=info.get('origin'), archive_member=info['native_archive']+' / '+info['native_member'],
        parameters=dict(payload=payload, certificate=certificate, xeq=info['xeq'],
                        r_eq_um=info['size'], normalization=info['normalization']),
        events=events, integrals={}, log_paths=[], elapsed_seconds=certificate.get('wall_seconds'),
        coverage=info['angular_note']+' '+info['accuracy_note'],
    )


def certificate_bytes(info):
    result = dict(
        metadata=info,
        payload=json.loads(source_bytes(info, info['payload_member'])),
        certificate=json.loads(source_bytes(info, info['certificate_member'])),
    )
    return (json.dumps(result, ensure_ascii=False, indent=2)+'\n').encode()
