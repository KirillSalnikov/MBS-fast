"""Read the converged full Mueller matrices in the joined rosette FP64 comparison snapshot."""
import json
import math
from functools import lru_cache

import numpy as np

from settings import state_dir
import size_axes

ROOT=state_dir()/'iitm-rosette'
SHAPE='bullet_rosette'
WAVE=.355


def available():
    return all((ROOT/name).is_file() for name in ('case_metadata.json','comparison_FP64.npz','latest_comparison.json'))


@lru_cache(maxsize=1)
def snapshot(path, version):
    info=json.loads((path/'latest_comparison.json').read_text())
    cases=json.loads((path/'case_metadata.json').read_text())
    with np.load(path/'comparison_FP64.npz',allow_pickle=False) as data:
        theta=data['IITM_theta_deg']
        matrix=data['IITM']
        xeq=data['xeq']
        jobs=data['job_id']
    if (info['wavelength_um']!=WAVE or len(cases)!=len(jobs) or len(xeq)!=len(jobs)
            or matrix.shape!=(len(cases),len(theta),4,4) or theta[0]!=0 or theta[-1]!=180
            or not np.isfinite(theta).all() or not (np.diff(theta)>0).all()):
        raise ValueError('Несогласованный архив IITM.')
    records=[]
    for i,case in enumerate(cases):
        if (case['job_id']!=jobs[i] or '_bullet_rosette_w0p355' not in jobs[i]
                or not math.isclose(float(xeq[i]),case['xeq'],rel_tol=1e-12)):
            raise ValueError('Не совпадают размеры или идентификаторы IITM.')
        if not case.get('IITM_matrix_converged') or not np.isfinite(matrix[i]).all():
            continue
        x=float(xeq[i])
        size=x*WAVE/(2*math.pi)
        row=dict(id='iitm-'+case['job_id'],method='IITM',shape=SHAPE,shape_label='Буллит-розетты',
                 mode='orientation_average',state='converged',series_label='IITM · FP64',
                 size=size,size_label=f'r_eq = {size:.9g} мкм · ka_eq = {x:.7g}',xeq=x,wave=WAVE,
                 source='IITM · '+case['grid'],m_real=info['nr'],m_imag=0,
                 matrix_path='comparison_FP64.npz',source_row=i,
                 error_percent=case.get('IITM_last_grid_change_pct'),
                 ldr_converged=case.get('IITM_ldr_converged',False))
        size_axes.add_sizes(row)
        records.append(row)
    return theta,matrix,records


def series(element,integrals,moments):
    if not available():
        return []
    version=tuple((ROOT/n).stat().st_mtime_ns for n in ('case_metadata.json','comparison_FP64.npz','latest_comparison.json'))
    theta,matrix,records=snapshot(ROOT,version)
    rows=[]
    for r in records:
        a=matrix[r['source_row']]
        m11=a[:,0,0]
        props=moments(theta,m11) if element in ('g','g2','integral_M11') else {}
        curve=None
        if element not in integrals:
            field='M22' if element=='LDR' else element
            curve={'theta':theta,'M11':m11.copy(),field:a[:,int(field[1])-1,int(field[2])-1].copy()}
        rows.append(dict(r,curve=curve,integrals=props))
    return rows


def matrix_tsv(ident):
    if not available():
        raise KeyError(ident)
    version=tuple((ROOT/n).stat().st_mtime_ns for n in ('case_metadata.json','comparison_FP64.npz','latest_comparison.json'))
    theta,matrix,records=snapshot(ROOT,version)
    for row in records:
        if row['id']==ident:
            import io
            output=io.StringIO()
            header='theta_deg\t'+'\t'.join(f'M{i}{j}' for i in range(1,5) for j in range(1,5))
            np.savetxt(output,np.column_stack((theta,matrix[row['source_row']].reshape(-1,16))),
                       fmt='%.17g',delimiter='\t',header=header,comments='')
            return output.getvalue()
    raise KeyError(ident)
