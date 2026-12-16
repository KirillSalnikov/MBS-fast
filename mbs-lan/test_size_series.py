import math
from types import SimpleNamespace

import numpy as np
import pytest

import scice
import size_series as ss


def test_moments():
    theta=np.array([0,45,90,135,180])
    y=np.ones(5)
    assert ss.angular_moments(theta,y)==pytest.approx(dict(integral_M11=4*math.pi,g=0))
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
