import shlex
import pytest

import parameters
from shape_series import expand,label


def series(shape, **dimensions):
    return expand(dict(params={'shape':shape},dimensions=dimensions))


def args(shape, row):
    return parameters.build_arguments(dict(row,shape=shape),geometry_file='geometry.dat')


def test_pairs_and_duplicate_primary_sizes():
    rows=series('column',size_um='25 10 10',diameter_um='8 3,5 4')
    assert [(r['size_um'],r['diameter_um']) for r in rows]==[(25,8),(10,3.5),(10,4)]
    assert len(set(label('column',r) for r in rows))==3
    assert ['--particle 1 25 8','--particle 1 10 3.5','--particle 1 10 4']==[
        shlex.join(args('column',r)[4:8]) for r in rows]
    assert len(series('column',size_um='10 10',diameter_um='5 5'))==2


def test_each_field_can_vary():
    seq=dict(min='0,1',max='0,3',step='0,1')
    cases=series('hollow',size_um='1',diameter_um=seq,cavity_deg='10 20 30')
    assert [(r['diameter_um'],r['cavity_deg']) for r in cases]==[(.1,10),(.2,20),(.3,30)]
    cases=series('rosette_custom',size_um='2 3 4',diameter_um='1',cap_um='1 1.5 2')
    assert '--particle 3 3 1 1.5 --rosette-joined' in shlex.join(args('rosette_custom',cases[1]))
    assert len(series('bullet',size_um=seq,diameter_um=''))==3
    assert len(series('column',size_um='1',diameter_um='1 2 3'))==3


def test_invalid_input_points_to_offending_set():
    with pytest.raises(ValueError,match='не совпадает'):
        series('column',size_um='1 2',diameter_um='1 2 3')
    with pytest.raises(ValueError,match='№2'):
        series('hollow',size_um='1 1',diameter_um='1 2',cavity_deg='30')
    for raw in ('','0','-1','NaN','inf','.', '1000001', '1e1000', '1 '*257,
                dict(min=1,max=257,step=1),dict(min=2,max=1,step=1),dict(min=1,max=2,step=0)):
        with pytest.raises(ValueError):
            series('column',size_um=raw)
    with pytest.raises(ValueError):
        series('bullet',size_um='1',cap_um='2')
    assert len(series('droxtal',size_um=dict(min=1,max=256,step=1)))==256


def test_scale_and_equivalent_size():
    row=expand(dict(params={'shape':'droxtal'},dimensions={'size_um':'7'},droxtal_scale=True))[0]
    assert row['size_um']==14
    assert '--particle 4 32.35 71.81 7 ' in shlex.join(args('droxtal',row))
    for shape in parameters.SHAPE_BY_NAME:
        rows=series(shape,size_um='10',k_eq='1 2')
        command=args(shape,rows[1])
        assert command[command.index('--k-eq')+1]=='2'
        assert '--resize-dmax-um' not in command
    assert '--k-eq' not in args('column',series('column',size_um='1')[0])


def test_legacy_requests():
    assert [r['size_um'] for r in expand(dict(sizes=[3,2,2]))]==[2,3]
    assert [r['size_um'] for r in expand(dict(size_mode='range',size_min=1,size_max=2,size_step=.5))]==[1,1.5,2]
    rows=expand(dict(params={'shape':'column','diameter_um':[2,4]},sizes=[7,7]))
    assert [r['diameter_um'] for r in rows]==[2,4]


def test_publication_keeps_scale_and_pairs(monkeypatch):
    from publications import portal_dimensions
    import geometry_preview
    monkeypatch.setattr(geometry_preview,'geometry',lambda p:{'dmax_um':2 if p.get('k_eq') else 10})
    out=portal_dimensions(dict(shape='column',size_um=8,diameter_um=6,k_eq=12))
    assert out['size']==pytest.approx(1.6)
    assert out['diameter_um']==pytest.approx(1.2)
    assert out['xeq']==12 and out['dmax_um']==2
