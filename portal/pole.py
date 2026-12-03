"""Select the stored backward row. Never extrapolate a forward cone to 180°."""
import json
import math
from pathlib import Path
from dispatch_remote import annotated_pole_source
from functools import lru_cache
import matrices
import scice


def endpoint(header, last):
    header=header.decode().strip()
    sep=',' if ',' in header else None
    fields=header.split(sep)
    values=last.decode().strip().split(sep)
    if len(fields)!=len(values):
        raise ValueError('Не совпадает число столбцов')
    row=dict(zip(fields,values))
    angle=next(row[k] for k in ('theta_deg','ScAngle','theta') if k in row)
    if float(angle)!=180:
        return None
    result={k:float(row[k]) for k in matrices.ELEMENTS if k in row}
    if 'M11' not in result or not all(map(math.isfinite,result.values())):
        raise ValueError('Некорректная матрица')
    return result


@lru_cache(maxsize=4096)
def file_endpoint(path,mtime):
    with path.open('rb') as f:
        header=f.readline()
        f.seek(max(0,path.stat().st_size-8192))
        return endpoint(header,f.read().rstrip().splitlines()[-1])


def current_origin(origin):
    from settings import SERVERS
    return bool(origin) and any(Path(node['campaign']) in Path(origin).parents for node in SERVERS.values())


def archive_pole(entry, values):
    folder = entry.file.parent
    if entry.group or entry.info['source'] not in ('Мультиспектральный архив', 'Снимки расчётов', 'Сохранённый раунд'):
        return False, None
    for name, field in [('publication.json', 'matrix'), ('parameters.json', 'source_matrix'), ('intermediate_current.json','matrix')]:
        meta = folder / name
        if meta.is_file():
            try:
                origin = json.loads(meta.read_bytes()).get(field)
            except (OSError, ValueError):
                continue
            if origin:
                break
    else:
        return False, None
    if not current_origin(origin):
        return False, None
    for name in ('theta_parameters.csv', 'mueller_fullauto_annotated.csv'):
        source = annotated_pole_source(folder / name)
        if source:
            return True, source
    evaluated = folder / 'mueller_evaluated.dat'
    if Path(origin).name == evaluated.name and evaluated.is_file():
        try:
            direct = file_endpoint(evaluated, evaluated.stat().st_mtime_ns)
            if direct == values:
                return True, 'direct'
        except (OSError, ValueError, IndexError, KeyError, StopIteration):
            pass
    return True, None


def records(publications,shape,wave):
    rows=[];failed=[]
    for r in publications.catalog():
        if r.get('method')=='GO' or r['shape']!=shape or r['wave']!=wave or r.get('theta_max') != 180:continue
        ident=r['id']
        try:
            if ident.startswith('server-'):
                with publications.connect() as db:
                    blob=db.execute('SELECT substr(dat,1,4096),substr(dat,-8192),meta FROM publications WHERE id=?',(ident,)).fetchone()
                if not blob:continue
                r={**r,**json.loads(blob[2])}
                values=endpoint(blob[0].splitlines()[0],blob[1].rstrip().splitlines()[-1])
            else:
                entry=matrices._index()[ident]
                if entry.group:
                    data=matrices._group_rows(entry)
                    values={k:v[-1] for k,v in data['elements'].items()} if data['theta'][-1]==180 else None
                else:
                    values=file_endpoint(entry.file,entry.file.stat().st_mtime_ns)
        except (OSError,ValueError,IndexError,KeyError,StopIteration):
            failed.append(ident)
            continue
        if values is None:continue
        if ident.startswith('server-'):
            current = current_origin(r.get('origin'))
            source = r.get('pole_value_source')
            if Path(r.get('origin') or '').name=='mueller_evaluated.dat':
                source='direct'
        else:
            current,source=archive_pole(entry,values)
        keys=('id','size','size_label','solver','origin','diameter_um','wave','shape','shape_label','mode','state','round','error_percent','source','sha256','m_real','m_imag')
        method=r.get('method','PO')
        rows.append({**{k:r.get(k) for k in keys},'method':method,'current_series':current,'value_source':source,
                     'matrix_path':r.get('origin') if ident.startswith('server-') else str(entry.file),
                     'series_label':('Мультиспектральная серия' if current else r['source']) + (' · '+r['solver'] if r.get('solver') else ''),
                     'sample':{'direct':'PO · прямой расчёт при 180°','interpolated':'PO · интерполяция при 180°',
                               'direct_bin':'PO · угловой бин у 180°'}.get(source,'PO · строка θ = 180°'),'values':values})
    return {'rows':rows+scice.records(shape,wave),'unreadable':failed}
