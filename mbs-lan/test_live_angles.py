import json
from unittest.mock import patch

import pytest

from live_angles_remote import live_points


def sample(root):
    folder = root/'public_snapshots'/'ab12'
    folder.mkdir(parents=True)
    (root/'fullauto_status.json').write_text('{"seeds":[1,2,3,4]}')
    marker = root/'intermediate_current.json'
    marker.write_text(json.dumps(dict(snapshot_folder=str(folder),round=3)))
    (folder/'parameters_accuracy.csv').write_text(
        'theta_deg,is_support,N_level0,N_level1,estimated95_M11_scaled_M11,estimated95_M12_over_M11,phi_points\n'
        '155.2,0,512,256,1.3,1e100,64\n151.1,1,16,16,0.12,1e100,16\n152,1,32,8,1.5,0.4,32\n')
    (folder/'integral_replicas.tsv').write_text('seed\tx\n11\t5\n23\t4\n')
    return folder,marker.stat().st_mtime


def test_angles_use_published_replicas_and_sort(tmp_path):
    folder, stamp = sample(tmp_path)
    data = live_points(tmp_path,False,stamp,3)
    assert data['seeds']==2
    assert data['points'][-1]==dict(kind='guard',theta=155.2,error=1.3,unresolved=['M12'],per_seed=[512,256],phi=64)
    assert [p['theta'] for p in data['points'] if 'unresolved' not in p]==[151.1,152]
    (folder/'integral_replicas.tsv').unlink()
    assert live_points(tmp_path,False,stamp,3)['seeds'] is None


@pytest.mark.parametrize('direct,name',[(True,'result'),(False,'work')])
def test_angles_refuse_changed_round_and_external_file(tmp_path,direct,name):
    folder,stamp = sample(tmp_path/name)
    assert live_points(tmp_path,direct,stamp,3)['round']==3
    assert live_points(tmp_path,direct,stamp,4)=={'changed':True}
    assert live_points(tmp_path,direct,stamp-1,3)=={'changed':True}
    table = folder/'parameters_accuracy.csv'
    dest = table.rename(tmp_path/'outside')
    table.symlink_to(dest)
    assert live_points(tmp_path,direct,stamp,3) is None


def test_angles_only_running_po():
    import portal
    row=dict(host='x',id='job',direct=True,state='running',method='po')
    with patch.object(portal,'queue',return_value=[row]),patch('job_detail.live_angles',return_value='{}') as fetch:
        for host,method,state in [('bad','po','running'),('x','adda','running'),('x','go','running'),('x','po','converged')]:
            row.update(method=method,state=state)
            with pytest.raises(portal.HTTPException) as exc:
                portal.job_angles(host,'job')
            assert exc.value.status_code==404
        fetch.assert_not_called()
        row.update(method='po',state='running')
        assert portal.job_angles('x','job').body==b'{}'
        fetch.assert_called_once_with(row)
