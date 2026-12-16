import math
from types import SimpleNamespace

import numpy as np
import pytest

import scice
import size_series as ss


def test_moments():
    theta=np.array([0,45,90,135,180])
    y=np.ones(5)
    m=ss.angular_moments(theta,y)
    assert m['integral_M11']==pytest.approx(4*math.pi)
    assert abs(m['g'])<1e-14
    assert abs(ss.angular_moments(np.linspace(0,180,1801),np.ones(1801))['g2'])<1e-5
    assert ss.angular_moments(theta[1:],y[1:])=={}
    assert ss.angular_moments(theta,y,y)=={}
    bins=np.array([1.,2.,4.,2.,1.])*4*math.pi/10
    assert ss.angular_moments(theta,y,bins)['integral_M11']==pytest.approx(4*math.pi)
    assert ss.angular_moments(theta,y*0)=={}


def test_select_series_and_direction():
    meta=dict(shape='column',wave=.532,size=10,source='test',integrals={'Cext':'12','Cabs':'nan'})
    rows=[dict(meta,id='server-1'),dict(meta,id='server-2',wave=.355),
          dict(meta,id='server-3',method='ADDA',adda_latest=False)]
    def curve(ident,el):
        return dict(theta=[0,180],M11=[1,2],**({el:[3,4]} if el!='M11' else {}))
    pub=SimpleNamespace(catalog=lambda:rows,curve=curve)
    one=ss.series(pub,'column',.532,'PO+GO','LDR')
    assert not one['unreadable'] and len(one['rows'])==1
    assert one['rows'][0]['curve']['M22']==[3,4]
    assert one['rows'][0]['integrals']=={'Cext':12,'LR':6}
    assert not ss.series(pub,'column',.532,'ADDA','M11')['rows']
    assert ss.series(pub,'column',.532,'PO','g')['rows'][0]['curve'] is None
    with pytest.raises(ValueError):
        ss.series(pub,'column',.532,'PO','M99')


def test_reference_overlay(tmp_path,monkeypatch):
    monkeypatch.setattr(scice,'ROOT',tmp_path)
    folder=tmp_path/'Arbitrary2'
    folder.mkdir()
    (folder/'Arbitrary2_complete_lmd0.532_n1.31_k0.txt').write_text(
        'xeq,Dmax,M11,M22,DR,Cext,Qext,S/4,LR\n1,2,3,4,0.1,5,6,7,8\n')
    pub=SimpleNamespace(catalog=lambda:[])
    row,=ss.series(pub,'arb2',.532,'ScIce','Cext')['reference']
    assert row['integrals']==dict(Cext=5,Qext=6,projected_area=7,LR=8)
    assert row['xeq']==1 and row['values']==dict(M11=3,M22=4)
    assert not ss.series(pub,'arb2',.355,'ScIce','Cext')['reference']


def test_integrals_linked_by_archive(tmp_path,monkeypatch):
    path=tmp_path/'matrix.dat'
    path.touch()
    entry=SimpleNamespace(file=path,group=False)
    monkeypatch.setattr(ss.matrices,'_index',lambda:{'local-1':entry})
    monkeypatch.setattr(ss.matrices,'archive_detail',lambda ident:{'integrals':{'Qext':'2','Cext':'8'}})
    pub=SimpleNamespace(curve=lambda ident,el:dict(theta=[0,25],M11=[1,4]))
    row=ss.record(pub,dict(id='local-1',source='test',method='PO'),'Qext')
    assert row['integrals']==dict(Qext=2,Cext=8)
    assert row['curve'] is None


def test_common_sizes_and_estimates():
    from size_axes import add_sizes
    c=dict(method='PO',shape='column',wave=.532,size=10,diameter_um=4)
    add_sizes(c)
    assert c['dmax_um']==pytest.approx(math.hypot(10,4))
    assert 4*math.pi*c['r_eq_um']**3/3==pytest.approx(103.92304845413261)
    assert not c['size_estimated']
    b=dict(method='PO',shape='bullet',wave=.532,size=10,diameter_um=4)
    add_sizes(b)
    assert 4*math.pi*b['r_eq_um']**3/3==pytest.approx(115.20740724621058)
    assert b['dmax_um']==pytest.approx(13.407522961932521)
    m=dict(method='GO',shape='column',wave=.532,size=10)
    add_sizes(m)
    assert m['size_estimated'] and m['model_diameter_um']==7
    r=dict(method='PO',shape='bullet_rosette',wave=.355,size=10)
    add_sizes(r)
    assert 4*math.pi*r['r_eq_um']**3/3==pytest.approx(130.64973612840578)
    assert r['xeq']==pytest.approx(r['r_eq_um']*2*math.pi/.355)


def test_iitm_fp64(tmp_path,monkeypatch):
    import json
    import iitm_catalog
    monkeypatch.setattr(iitm_catalog,'ROOT',tmp_path)
    pub=SimpleNamespace(catalog=lambda:[])
    assert not ss.series(pub,'bullet_rosette',.355,'IITM','M11')['rows']
    jobs=['s000_bullet_rosette_w0p355','s001_bullet_rosette_w0p355']
    data=np.arange(96).reshape(2,3,4,4)+1.
    np.savez(tmp_path/'comparison_FP64.npz',IITM=data,job_id=jobs,xeq=[1,2],IITM_theta_deg=[0,90,180])
    (tmp_path/'latest_comparison.json').write_text(json.dumps(dict(nr=1.3243,wavelength_um=.355)))
    cases=[dict(job_id=j,xeq=i+1,IITM_matrix_converged=i==0,grid='sample') for i,j in enumerate(jobs)]
    (tmp_path/'case_metadata.json').write_text(json.dumps(cases))
    one,=ss.series(pub,'bullet_rosette',.355,'IITM','M34')['rows']
    assert np.array_equal(one['curve']['M34'],data[0,:,2,3])
    assert one['size']==pytest.approx(.355/(2*math.pi))
    assert not ss.series(pub,'bullet_rosette',.532,'IITM','M11')['rows']
    assert len(iitm_catalog.matrix_tsv(one['id']).splitlines())==4
    with pytest.raises(KeyError):
        iitm_catalog.matrix_tsv('../bad')
