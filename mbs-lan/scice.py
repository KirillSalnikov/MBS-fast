"""Published backscatter values from the local ScIce-2025 Database."""
import csv
import hashlib
import math
import re
from functools import lru_cache
from pathlib import Path

from settings import data_path

ROOT = data_path('scice')
FAMILIES = {'column':('Column','L'), 'plate':('Plate','D'), 'bullet':('Bullet','L'),
            'droxtal':('Droxtal','Dmax'), 'arb':('Arbitrary1','Dmax')}
FAMILIES.update({'arb'+str(i):('Arbitrary'+str(i),'Dmax') for i in (2,3,4)})
AXES = {'bullet':'L шестигранной части', 'column':'Длина столбика L', 'plate':'Диаметр D',
        'droxtal':'Dmax (диаметр описанной сферы в ScIce)', 'arb':'Dmax'}
PATTERN = re.compile(r'_complete_lmd([\d.]+)_n([\d.]+)_k([\d.eE+-]+)\.txt$')


def sources():
    for shape,(name,_) in FAMILIES.items():
        for path in sorted((ROOT/name).glob(name+'_complete_lmd*.txt')):
            m=PATTERN.search(path.name)
            if m:
                yield shape, *map(float,m.groups()), path


def catalogue():
    return [dict(shape=shape,wave=wave) for shape,wave,_,_,_ in sources()]


@lru_cache(maxsize=18)
def _rows(shape,wave,n,k,path,mtime):
    family,axis=FAMILIES[shape]
    result=[]
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open() as stream:
        for line,raw in enumerate(csv.DictReader(stream),2):
            size=float(raw[axis])
            m11,m22=float(raw['M11']),float(raw['M22'])
            if not all(map(math.isfinite,(size,m11,m22))) or size<=0:
                raise ValueError(f'{path.name}, строка {line}')
            props = {}
            for field,key in [('Cext','Cext'),('Qext','Qext'),('S/4','projected_area'),('LR','LR')]:
                if raw.get(field) and math.isfinite(float(raw[field])):
                    props[key] = float(raw[field])
            result.append(dict(xeq=float(raw['xeq']),integrals=props,id=f'{path.stem}:{line}',method='ScIce',shape=shape,mode=None,
                               size=size,dmax_um=float(raw['Dmax']) if raw.get('Dmax') else None,
                               r_eq_um=float(raw['xeq'])*wave/(2*math.pi),size_basis='ScIce · xeq',size_label=f'{axis} = {size:g} мкм',wave=wave,state='reference',
                               source=path.name,source_row=line,sha256=digest,
                               diameter_um=float(raw['D']) if 'D' in raw else None,
                               m_real=n,m_imag=k,sample=f'ScIce-2025 · {family} · 180°',
                               published_ldr=float(raw['DR']),matrix_path=str(path),values={'M11':m11,'M22':m22}))
    return result


def records(shape,wave):
    for sh,w,n,k,path in sources():
        if sh==shape and w==wave:
            return _rows(sh,w,n,k,path,path.stat().st_mtime_ns)
    return []
