"""Read-only catalogue of published, local physical-optics Mueller matrices."""

import csv
import adda_catalog
import go_catalog
import matrix_locations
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


def _latest(pattern):
    return next(iter(sorted(ARTIFACTS.glob(pattern), reverse=True)), None)


def _date(path):
    stamp = re.search(r"_(20\d{6})(?:/|$)", path.as_posix())[1]
    return f"{stamp[:4]}-{stamp[4:6]}-{stamp[6:]}"


def fullauto_launch(args):
    return isinstance(args, list) and any(flag in args for flag in ('--fullauto', '-fullauto'))


def fullauto_archive_parameters(params):
    if 'segments' not in params:
        return (fullauto_launch(params.get('command')) or
                fullauto_launch(params.get('provenance', {}).get('arguments')))
    # Reconstructed tails use blocks from the original FullAuto output directory.
    segments = [s.get('parameters', {}) for s in params['segments']]
    outputs = set()
    for segment in segments:
        args = segment.get('launch', {}).get('arguments', [])
        if fullauto_launch(args) and '--output' in args[:-1]:
            outputs.add(Path(args[args.index('--output') + 1]))
    for segment in segments:
        if fullauto_launch(segment.get('recorded_run_command')) or fullauto_launch(segment.get('launch', {}).get('arguments')):
            continue
        samples = segment.get('verified_sampling_representatives', {}).get('representatives', [])
        if not (segment.get('reconstruction') and samples and all(
                Path(sample.get('folder', '')).parent.name == 'jobs' and
                Path(sample.get('folder', '')).parent.parent in outputs for sample in samples)):
            return False
    return bool(segments)


def _recent():
    from archive_detail import compact_origin, read, segment_checkpoint_sources
    index = _latest("multispectral_results_20??????/Multispectral_PO_by_wavelength_*/catalog.csv")
    if index:
        with index.open() as f:
            for row in csv.DictReader(f):
                folder = index.parent / row["folder"]
                params = json.loads((folder / "parameters.json").read_bytes())
                job = params["job"]
                if not fullauto_launch(job.get("arguments")):
                    continue
                record = index.parent.parent / 'data' / row['server'] / job['id'] / 'metadata.json'
                meta = json.loads(record.read_bytes()) if record.is_file() else {}
                finished = meta.get('queue', {}).get('finished') if meta.get('sha256') == params['matrix_sha256'] else None
                ri = job["ri"]
                geom = job.get("geometry") or []
                diameter = float(geom[-1]) if job["shape"] in ("column","bullet") and len(geom)==4 else None
                yield _entry(folder / "mueller.dat", job["id"], SHAPES[row["shape"]],
                             row["size_um"], row["wavelength_um"], 0, 180, "final",
                             _date(index), "Мультиспектральный архив", host=row["server"],
                             finished=finished, rows=int(row["total_angles"]), error_percent=float(row["error_percent"]),
                             m_real=float(ri[0]), m_imag=float(ri[1]), diameter_um=diameter, origin=params.get("source_matrix"), sha256=params["matrix_sha256"])

    index = _latest("po_usb_20??????/supplement/in_progress_catalog.json")
    if index:
        for row in json.loads(index.read_bytes()):
            if row["stage"] not in ("round", "pilot"):
                continue
            folder = index.parent / row["path"]
            job = json.loads((folder / "job.json").read_bytes())
            if not fullauto_launch(job.get("arguments")):
                continue
            ri = job.get("ri", [None, None])
            marker = read(folder / "publication.json") or read(folder / "intermediate_current.json")
            yield _entry(folder / "mueller.dat", row["id"], SHAPES[row["shape"]], row["size_um"],
                         row["wavelength_um"], row["theta_min"], row["theta_max"],
                         "pilot" if row["stage"] == "pilot" else "intermediate", _date(index),
                         "Снимки расчётов", host=row["server"], rows=row["angles"],
                         status_label=row["snapshot_label"], round=row["round"], origin=marker.get("matrix"),
                         error_percent=row["error_percent"], depth_residual_percent=row.get("depth_residual_percent"),
                         m_real=float(ri[0]) if ri[0] is not None else None,
                         m_imag=float(ri[1]) if ri[1] is not None else None)

        receipt_path = index.parent.parent / "verification.json"
        receipt = json.loads(receipt_path.read_bytes()) if receipt_path.is_file() else {}
        if item := receipt.get("historical_addendum"):
            folder = index.parent / item["folder"]
            snapshot = json.loads((folder / "intermediate_current.json").read_bytes())
            job_id = Path(snapshot["matrix"]).parents[2].name
            # This published addendum is a superseded round retained alongside a newer round.
            parts = re.fullmatch(r"(\w+)_size([.\d]+)_w([.\d]+)_theta([.\d]+)_([.\d]+)_coherent", job_id)
            if parts and (folder / "fullauto_status.json").is_file():
                shape, size, wave, low, high = parts.groups()
                yield _entry(folder / "mueller_fullauto_annotated.csv", f"{job_id}_round{item['round']}",
                             shape, size, wave, float(low), float(high), "intermediate", _date(index),
                             "Сохранённый раунд", host=item["host"], round=item["round"], origin=snapshot["matrix"],
                             error_percent=item["output_error_percent"])

    index = _latest("po_light_20??????/PO_матрицы_и_параметры/Список_матриц.json")
    if index:
        from archive_detail import light_states, finished_jobs
        timing = light_states(index.parent.parent)
        ledger = {}
        native_log = ARTIFACTS/'list2_fullauto4_20261027/monitor_all.json'
        if native_log.is_file():
            ledger.update({(host, rec['id']):rec.get('finished_unix') for (host,_),rec in finished_jobs(native_log).items() if rec.get('status')=='converged'})
        for log in (ARTIFACTS/'server_status_20261102').glob('*.json'):
            source = json.loads(log.read_bytes())
            if not isinstance(source,dict):continue
            for lane in source.get('lanes',[]):
                for rec in lane.get('jobs',[]):
                    if rec.get('queue_status')=='converged' and rec.get('finished_unix'):
                        ledger[(log.stem,rec['id'])]=rec['finished_unix']
        for row in json.loads(index.read_bytes()):
            saved = timing.get(row.get("matrix_sha256"), ({}, None))[0]
            ended = saved.get('finished') or saved.get('finished_unix')
            params = read(index.parent / row['parameters']) if row.get('parameters') else {}
            if not fullauto_archive_parameters(params):
                continue
            if not ended:
                prov=params.get('provenance',{})
                ended=ledger.get((row['host'],prov.get('source_id')))
            state = row.get("matrix_kind") or (
                "final" if row["status"] == "converged" else "intermediate")
            particle = row.get("particle", {})
            host, origin = row["host"], compact_origin(params, state)
            sources = segment_checkpoint_sources(params)
            if len(params.get('segments', [])) == 1 and sources:
                single = sources[0]
                if (single['theta_min'], single['theta_max']) == (row["theta_min_deg"], row["theta_max_deg"]):
                    host, origin = single['host'], single['origin']
            yield _entry(index.parent / row["matrix"], row["id"], SHAPES[row["shape"]],
                         row["size"], row["wavelength_um"], row["theta_min_deg"], row["theta_max_deg"],
                         state, _date(index), "Архив матриц PO", host=host,
                         mode="coherent" if row["coherent"] else "incoherent",
                         m_real=row["m_real"], m_imag=row["m_imag"], diameter_um=particle.get("D_um"),
                         error_percent=row["error_percent"], rows=row.get("theta_rows"),
                         finished=ended, sha256=row.get("matrix_sha256"), origin=origin, segment_sources=sources)


def particle15():
    manifest=ARTIFACTS/'particle15_all_wavelengths_20261020/datasets.json'
    if not manifest.is_file():
        return
    for row in json.loads(manifest.read_bytes()):
        if row.get('method') != 'fullauto':
            continue
        phase=row['result_kind']
        ident=f"particle15_{row['method']}_Dmax{row['dmax_um']:g}_w{row['wavelength_um']:g}"
        recorded=Path(row['matrix'])
        if manifest.parent.name in recorded.parts:
            local=manifest.parent.joinpath(*recorded.parts[recorded.parts.index(manifest.parent.name)+1:])
        else:
            local=manifest.parent/recorded
        yield _entry(local,ident,'particle15',row['dmax_um'],row['wavelength_um'],
                     0,180,'archived' if phase=='final' else 'intermediate','2026-10-20',
                     'Агрегат 15 · архив 20.10.2026',host=row['server'],solver=row['method'],
                     m_real=(row.get('ri') or [None,None])[0],m_imag=(row.get('ri') or [None,None])[1],origin=row.get('remote_matrix'),
                     origin_directory=row.get('source_root'), sha256=row.get('sha256'),finished=row.get('finished_unix'))


def publishable(shape):
    return shape not in ('hollow','hollow_column','sahara','particle15')


@lru_cache(maxsize=1)
def _index():
    entries = {}
    hashes = set()
    for archive in (_recent, go_catalog.entries, adda_catalog.entries):
        for entry in archive():
            info = entry.info
            digest = info.get("sha256")
            if not publishable(info["shape"]) or info["id"] in entries or (info["method"] not in ("GO", "ADDA") and digest in hashes) or not entry.file.is_file():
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
    # Keep the original result addressable by ID, but only offer angular
    # ADDA matrices for plotting, size selection and series exports.
    copies = matrix_locations.locations()
    rows = (matrix_locations.relocated(item.info, copies, file=item.file) for item in _index().values())
    return [dict(row) for row in rows
            if not (row.get("method") == "ADDA" and row.get("rows") == 1
                    and row.get("theta_min") == row.get("theta_max") == 180)]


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


def _values(header, rows, *, allow_partial=False):
    angle_idx = next((header.index(k) for k in ("theta_deg", "ScAngle", "theta") if k in header), None)
    if angle_idx is None:
        raise ValueError("Отсутствует столбец угла рассеяния")
    elements = [k for k in ELEMENTS if k in header] if allow_partial or ("theta" in header and "2pi*dcos" in header) else ELEMENTS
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
    values = read_entry(entry)
    info = matrix_locations.relocated(entry.info, matrix_locations.locations(), file=entry.file)
    return {**info, **values, "rows": len(values["theta"])}


def read_entry(entry):
    if entry.info['method']=='ADDA':
        return adda_catalog.read(entry)
    return _group_rows(entry) if entry.group else read_matrix_file(entry.file)


def archive_detail(id_):
    """Return source paths, time records, saved decisions and native integral quantities."""
    entry = _index()[id_]
    return matrix_locations.relocated(entry.info, matrix_locations.locations(),
                                      file=entry.file, detail=_local_detail(entry))


def _local_detail(entry):
    from archive_detail import detail
    if entry.info['method']=='ADDA':
        return adda_catalog.detail(entry)
    if entry.info['method']=='GO':
        return dict(events=[],integrals={},parameters=entry.info,matrix_path=entry.info.get("native_file", str(entry.file)),
                    origin=None, archive_member=entry.info['source']+' / '+entry.info['member'], coverage=entry.info['angular_note'],log_paths=[])
    return detail(entry)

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
