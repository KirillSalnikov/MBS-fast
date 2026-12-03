"""Read-only catalogue of published, local physical-optics Mueller matrices."""

import csv
import go_catalog
import gzip
import io
import json
import math
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from settings import data_path

ARTIFACTS = data_path("artifacts")
ELEMENTS = tuple(f"M{i}{j}" for i in range(1, 5) for j in range(1, 5))
LABELS = {
    "arb2":"Arbitrary-2", "arb3":"Arbitrary-3", "arb4":"Arbitrary-4", "particle15":"Агрегат 15",
    "column_aggregate":"Агрегаты столбиков", "plate_aggregate":"Агрегаты пластин",
    "uploaded": "Частицы из файла", "bullet": "Буллиты", "droxtal": "Дроксталлы", "arb": "Арбитрари 1",
    "column": "Столбики", "bullet_rosette": "Буллит-розетты", "plate": "Пластины",
    "hollow_column": "Полые столбики", "sahara": "Сахарская пыль",
}
SHAPES = {label: key for key, label in LABELS.items()}
SHAPES['Арбитрари']='arb'
SHAPES.update(Bullets="bullet", Droxtals="droxtal", Arbitrary="arb", Bullet_Rosettes="bullet_rosette")
NATIVE = "Значения Mij в исходной шкале программы"


@dataclass
class Entry:
    info: dict
    file: Path
    group: bytes = b""


def _entry(file, id_, shape, size, wave, lo, hi, state, date, source, *, group=b"", **details):
    measure = {"droxtal": "Dmax", "arb": "Dmax", "bullet_rosette": "Dmax",
               "arb2":"Dmax","arb3":"Dmax","arb4":"Dmax","particle15":"Dmax","plate": "D", "sahara": "r_eq"}.get(shape, "L")
    info = {
        "id": id_, "shape": shape, "shape_label": LABELS[shape], "size": float(size) if size is not None else None,
        "size_label": f"{measure} = {float(size):g} мкм" if size is not None else "Размер не указан", "wave": float(wave),
        "angles": f"{lo:g}–{hi:g}°", "theta_min": lo, "theta_max": hi,
        "state": state, "date": date, "source": source, "method": "PO",
        "normalization": NATIVE, "mode": "coherent", "error_percent": None,
        "rows": None, "host": None, **details,
    }
    return Entry(info, file, group)


def publishable(shape):
    return bool(shape)


@lru_cache(maxsize=1)
def _index():
    entries = {}
    hashes = set()
    for archive in (go_catalog.entries,):
        for entry in archive():
            info = entry.info
            digest = info.get("sha256")
            if not publishable(info["shape"]) or info["id"] in entries or (info["method"]!="GO" and digest in hashes) or not entry.file.is_file():
                continue
            entries[info["id"]] = entry
            if digest:
                hashes.add(digest)
    return entries


def refresh():
    """Rescan the dated publications and return the number of available matrices."""
    return len(catalog(refresh=True))


def catalog(refresh=False):
    """Metadata only. Pass refresh=True to rediscover the latest published archives."""
    if refresh:
        _index.cache_clear()
        _group_data.cache_clear()
    return [dict(item.info) for item in _index().values()]


@lru_cache(maxsize=2)
def _group_data(path):
    # Two compact, curated all-size tables. Keep their published text for random access.
    if path.suffix == ".gz":
        with gzip.open(path) as f:
            return f.read()
    return path.read_bytes()


def _group_rows(entry):
    data = _group_data(entry.file)
    header = data[:data.index(b"\n")].decode().strip().split(",")
    prefix = entry.group
    start = data.find(b"\n" + prefix) + 1
    if not start:
        raise ValueError("Размер отсутствует в таблице углов")
    end = start
    while data.startswith(prefix, end):
        nl = data.find(b"\n", end)
        end = nl + 1 if nl >= 0 else len(data)
    return _values(header, csv.reader(io.StringIO(data[start:end].decode())))


def _values(header, rows):
    angle_idx = next((header.index(k) for k in ("theta_deg", "ScAngle", "theta") if k in header), None)
    if angle_idx is None:
        raise ValueError("Отсутствует столбец угла рассеяния")
    elements = [k for k in ELEMENTS if k in header] if "theta" in header and "2pi*dcos" in header else ELEMENTS
    indices = [angle_idx] + [header.index(k) for k in elements]
    columns = [[] for _ in indices]
    for row in rows:
        if not row:
            continue
        values = [float(row[i]) for i in indices]
        if not all(map(math.isfinite, values)) or (columns[0] and values[0] <= columns[0][-1]):
            raise ValueError("Нечисловые значения или нарушен порядок углов в матрице")
        for column, value in zip(columns, values):
            column.append(value)
    if not columns[0]:
        raise ValueError("Пустая матрица")
    return {"theta": columns[0], "elements": dict(zip(elements, columns[1:]))}


def read_matrix_bytes(data):
    rows = io.StringIO(data.decode("utf-8"))
    return _values(rows.readline().split(), (line.split() for line in rows))


def read_matrix_file(path):
    """Read a trusted local MBS DAT or annotated CSV with all 16 named Mueller elements."""
    with Path(path).open() as f:
        header = f.readline().strip()
        if "," in header:
            return _values(header.split(","), csv.reader(f))
        return _values(header.split(), (line.split() for line in f))


def matrix(id_):
    """Return the catalogue record with its native angle grid and published matrix values."""
    entry = _index()[id_]
    values = _group_rows(entry) if entry.group else read_matrix_file(entry.file)
    return {**entry.info, **values, "rows": len(values["theta"])}


def archive_detail(id_):
    """Return source paths, time records, saved decisions and native integral quantities."""
    entry = _index()[id_]
    if entry.info['method']=='GO':
        return dict(events=[],integrals={},parameters=entry.info,matrix_path=entry.info.get("native_file", str(entry.file)),
                    origin=None, archive_member=entry.info['source']+' / '+entry.info['member'], coverage=entry.info['angular_note'],log_paths=[])
    raise KeyError(id_)

def read_curve(source, element):
    """Read the native angle, selected element and M11 without loading the other columns."""
    import numpy as np
    header = source.readline()
    sep = ',' if b',' in header else None
    fields = header.decode().strip().split(sep)
    angle = next(k for k in ('theta_deg','ScAngle','theta') if k in fields)
    cols = [angle, 'M11'] if element == 'M11' else [angle, 'M11', element]
    data = np.loadtxt(source, delimiter=sep, usecols=[fields.index(k) for k in cols], ndmin=2)
    if not len(data) or not np.isfinite(data).all() or np.any(np.diff(data[:,0])<=0):
        raise ValueError('Некорректная угловая сетка или значения матрицы.')
    result = dict(zip(cols, np.ascontiguousarray(data.T)))
    result['theta'] = result.pop(angle)
    return result

def curve(ident, element):
    entry = _index()[ident]
    if entry.group:
        data = _group_rows(entry)
        return dict(theta=data['theta'], **{k:data['elements'][k] for k in {'M11',element}})
    with entry.file.open('rb') as source:
        return read_curve(source,element)
