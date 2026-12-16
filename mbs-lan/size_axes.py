"""Common size coordinates for the local ice datasets. Never treat a length as a radius."""
import math
from functools import lru_cache

import numpy as np
from scipy.spatial.distance import cdist

from settings import state_dir

GEOMETRY = state_dir()/'adda-geometry'
HEX_AREA = 3*math.sqrt(3)/8  # diameter across opposite vertices
TIP = math.sqrt(3)/(4*math.tan(math.radians(28)))
# V / Dmax^3. The droxtal uses the 32.35, 71.81 degree MBS facets;
# the reference aggregate ratios are for the numbered ScIce geometries.
SHAPE_FACTORS = {'droxtal': .3787192528854488, 'arb': .16829725, 'arb2': .17250718,
                 'arb3': .23634203, 'arb4': .18639508}


@lru_cache(maxsize=32)
def obj_diameter(path, mtime):
    import trimesh
    mesh = trimesh.load(str(path),force='mesh',process=False)
    points = np.unique(mesh.vertices,axis=0)
    if not math.isclose(abs(mesh.volume),4*math.pi/3,rel_tol=1e-5) or len(points)<4:
        return None
    return float(max(cdist(points[i:i+256],points).max() for i in range(0,len(points),256)))


def equivalent(row, radius):
    row['r_eq_um']=radius
    row.setdefault('xeq',None)
    if row['xeq'] is None:
        row['xeq']=2*math.pi*radius/row['wave']


def add_sizes(row):
    shape,size,method=row['shape'],row['size'],row['method']
    row['size_estimated']=False
    if not row.get('size_label'):
        row['size_label']=f'{size:g} мкм'
    if method in ('ADDA','IITM'):
        equivalent(row,row['xeq']*row['wave']/(2*math.pi))
        row['size_basis']='ka_eq из расчёта'
        path=GEOMETRY/(shape+'.obj')
        if path.is_file() and path.parent==GEOMETRY:
            ratio=obj_diameter(path,path.stat().st_mtime_ns)
            if ratio:
                row['dmax_um']=row['r_eq_um']*ratio
        return
    if row.get('xeq') and row.get('dmax_um'):
        equivalent(row,row['xeq']*row['wave']/(2*math.pi))
        row['size_basis']='ka_eq из команды запуска'
        return
    if size<=0:
        return
    if shape in SHAPE_FACTORS:
        row['dmax_um']=size
        volume=SHAPE_FACTORS[shape]*size**3
        row['size_basis']='Дроксталл 32,35° / 71,81°' if shape=='droxtal' else 'V/Dmax³ · ScIce '+shape
    elif shape in ('bullet','column','bullet_rosette'):
        branches=1
        length=size
        diameter=row.get('diameter_um')
        if shape=='bullet_rosette':
            from parameters import _dimensions
            args,_=_dimensions('bullet_rosette_joined',{'size_um':size},None)
            length,diameter=map(float,args[2:4])
            branches=6
            row['size_basis']='Шесть соединённых пуль · D = 2,31 L^0,63'
            row['dmax_um']=size
        elif not diameter:
            row['size_estimated']=True
            if shape=='column':
                diameter=min(.7*size,6.96*math.sqrt(size))
                row['size_basis']='Оценка D = min(0,7 L, 6,96 √L)'
            else:
                diameter=2.31*size**.63
                row['size_basis']='Оценка D = 2,31 L^0,63'
        else:
            row['size_basis']='Сохранённые L и D'
        tip=0 if shape=='column' else TIP*diameter
        volume=branches*HEX_AREA*diameter**2*(length+tip/3)
        if branches==1:
            row['dmax_um']=max(math.hypot(length,diameter),math.hypot(length+tip,diameter/2))
        row['model_diameter_um']=diameter
    else:
        return
    equivalent(row,(volume*3/(4*math.pi))**(1/3))
