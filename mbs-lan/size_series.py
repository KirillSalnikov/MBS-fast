"""Numerical curves for the size plot. Keep size measures and integration scopes explicit."""
import math
from functools import lru_cache

import numpy as np

import matrices
import pole
import scice
import size_axes
import iitm_catalog


METHODS = {'PO':('PO',), 'GO':('GO',), 'PO+GO':('PO','GO'), 'ADDA':('ADDA',), 'ScIce':(), 'IITM':()}
INTEGRALS = ('Cext','Csca','Cabs','Qext','Qsca','Qabs','projected_area','LR','integral_M11','g','g2','albedo','transport')
KEYS = ('id','shape','shape_label','size','size_label','diameter_um','dmax_um','wave','mode','state',
        'source','round','error_percent','m_real','m_imag','sha256','xeq','adda_series','series_label','N','fixed_dpl','precision_policy')


def catalogue(publications):
    pairs = {}
    for row in publications.catalog():
        shape,wave,method = row['shape'],row['wave'],row.get('method','PO')
        if row.get('size') is None or method not in ('PO','GO','ADDA'):
            continue
        if method=='ADDA' and not row.get('adda_latest',True):
            continue
        pairs[shape,wave,method] = dict(shape=shape,shape_label=row.get('shape_label'),wave=wave,method=method)
    if iitm_catalog.available():
        shape,wave=iitm_catalog.SHAPE,iitm_catalog.WAVE
        pairs[shape,wave,'IITM']=dict(shape=shape,wave=wave,method='IITM',shape_label=matrices.LABELS[shape])
    return list(pairs.values()) + [dict(**r,method='ScIce',shape_label=matrices.LABELS.get(r['shape']))
                                  for r in scice.catalogue()]


def numeric(src,fields):
    out = {}
    for key in fields:
        try:
            v = float(src[key])
            if math.isfinite(v):
                out[key] = v
        except (KeyError,ValueError,TypeError):
            continue
    return out


@lru_cache(maxsize=1024)
def archived_integrals(ident, digest, mtime):
    # The detail reader also verifies the source DAT when its TSV lives in another archive.
    return matrices.archive_detail(ident).get('integrals') or {}


def angular_moments(theta, intensity, weights=None):
    """Integral and first cosine moment on the native grid, never across missing cones."""
    if len(theta)<2 or theta[0]!=0 or theta[-1]!=180 or np.any(np.diff(theta)<=0):
        return {}
    mu = np.cos(np.deg2rad(theta))
    if weights is None:
        # Trapezoidal quadrature in cos(theta), including both end points.
        delta = np.diff(-mu)*math.pi
        weights = np.r_[delta,0]+np.r_[0,delta]
    elif len(weights)!=len(theta) or not np.isfinite(weights).all() or np.any(weights<0) or not math.isclose(
            float(weights.sum()),4*math.pi,rel_tol=1e-5):
        return {}
    energy = intensity*weights
    total = float(energy.sum())
    if not math.isfinite(total) or total<=0:
        return {}
    return dict(integral_M11=total,g=float((energy*mu).sum()/total),
                g2=float((energy*(3*mu**2-1)/2).sum()/total))


@lru_cache(maxsize=256)
def go_weights(path,mtime):
    with path.open('rb') as f:
        header = f.readline()
        sep = ',' if b',' in header else None
        index = header.decode().strip().split(sep).index('2pi*dcos')
        return np.loadtxt(f, delimiter=sep, usecols=index, ndmin=1)


def record(publications,r,element):
    method = r.get('method','PO')
    ident = r['id']
    entry = None if ident.startswith('server-') else matrices._index()[ident]
    field = 'M22' if element=='LDR' else element if element in matrices.ELEMENTS else 'M11'
    if r.get('available_elements') and field not in r['available_elements']:
        field='M11'
    curve = publications.curve(ident,field)
    theta,m11 = np.asarray(curve['theta']),np.asarray(curve['M11'])
    if len(theta)==0 or not np.isfinite(theta).all() or np.any(np.diff(theta)<=0):
        raise ValueError('Некорректная угловая сетка')
    stored = r.get('integrals')
    if not stored and method=='PO' and entry and element in (*INTEGRALS[:7],'LR','albedo','transport'):
        stored = archived_integrals(ident,r.get('sha256'),entry.file.stat().st_mtime_ns)
    props = numeric(stored or {},INTEGRALS[:7])
    if element in ('integral_M11','g','g2','transport'):
        weights = None
        if method=='GO' and entry and not entry.group:
            weights = go_weights(entry.file,entry.file.stat().st_mtime_ns)
        props.update(angular_moments(theta,m11,weights))
    if props.get('Cext',0)>0 and 'Csca' in props:
        props['albedo']=props['Csca']/props['Cext']
        if 'g' in props:
            props['transport']=props['Cext']-props['g']*props['Csca']
    if 'Cext' in props and theta[-1]==180 and m11[-1]>0:
        props['LR'] = float(props['Cext']/m11[-1])
    row = {k:r.get(k) for k in KEYS}
    row.update(method=method,curve=None if element in INTEGRALS else curve,integrals=props,current_series=False,
               matrix_path=str(entry.file) if entry else r.get('origin'),value_source=None)
    if method=='PO':
        current = pole.current_origin(r.get('origin'))
        source = r.get('pole_value_source')
        if entry and theta[-1]==180:
            values = pole.file_endpoint(entry.file,entry.file.stat().st_mtime_ns) if not entry.group else {}
            current,source = pole.archive_pole(entry,values)
        elif not entry and (r.get('origin') or '').endswith('/mueller_evaluated.dat'):
            source='direct'
        label = 'Мультиспектральная серия' if current else r['source']
        row.update(current_series=current,value_source=source,series_label=label)
    elif method=='ADDA':
        row['series_label']='Последние угловые матрицы'
    else:
        row['series_label']=r['source']
    if row.get('shape') and row.get('size') and row.get('wave'):
        size_axes.add_sizes(row)
    return row


def series(publications,shape,wave,method,element):
    if method not in METHODS or element not in (*matrices.ELEMENTS,'LDR',*INTEGRALS):
        raise ValueError('Неизвестный метод или параметр.')
    if method=='IITM':
        matched=shape==iitm_catalog.SHAPE and wave==iitm_catalog.WAVE
        rows=iitm_catalog.series(element,INTEGRALS,angular_moments) if matched else []
        return dict(rows=rows,reference=[],unreadable=[])
    rows,failed=[],[]
    for r in publications.catalog():
        if (r['shape']!=shape or r['wave']!=wave or r.get('method','PO') not in METHODS[method]
                or r.get('size') is None or not r.get('adda_latest',True)):
            continue
        try:
            rows.append(record(publications,r,element))
        except (OSError,ValueError,KeyError,IndexError,StopIteration):
            failed.append(r['id'])
    references=scice.records(shape,wave) if method=='ScIce' else []
    return dict(rows=rows,reference=references,unreadable=failed)
