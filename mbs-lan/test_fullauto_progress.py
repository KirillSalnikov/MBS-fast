import json
from pathlib import Path
from unittest.mock import patch

from fullauto_progress import fullauto_live


def put(path, **data):
    path.write_text(json.dumps(data))


def test_unbounded_published_round_and_current_work(tmp_path):
    p=tmp_path/'public_snapshots'/'abcd'
    p.mkdir(parents=True)
    put(tmp_path/'execution_progress.json',controller_pid=3,phase='interpolation_validation',round=6,
        phase_elapsed_seconds=4,phase_native_blocks_committed=11)
    put(tmp_path/'intermediate_current.json',snapshot_folder=str(p),round=5,combined_output95=1e100)
    (p/'parameters_accuracy.csv').write_text('theta_deg,estimated95_M11_scaled_M11,estimated95_M12_over_M11\n'
                                            '150,1.08,1e100\n151,0.07,0.04\n152,1.5,1e100\n153,1.8,0.03\n')
    status=dict(controller_pid=3,combined_error95=1e100,max_pointwise_ratio95=1e100)
    live=fullauto_live(tmp_path,status)
    assert live['round']==6 and live['matrix_round']==5 and live['blocks']==11
    a=live['angles']
    assert (a['total'],a['count'],a['theta'],a['peak'])==(4,2,152,1.5)
    with patch('fullauto_progress.csv.reader',side_effect=AssertionError('re-read')):
        assert fullauto_live(tmp_path,status,a)['angles']==a
    put(tmp_path/'intermediate_current.json',round=6,combined_output95=.09,all_level_prefix_pass=False)
    live=fullauto_live(tmp_path,dict(controller_pid=4,combined_error95=.1),a)
    assert 'angles' not in live and 'phase' not in live
    assert live['matrix_error']==.09 and live['all_level_prefix_pass'] is False


def test_pilot_is_not_a_matrix_or_a_production_error(tmp_path):
    put(tmp_path/'depth_selection.json',target_depth=28,automatic=True,pilot_passed=False,
        reference_failed=True,reference_depth=28,comparison_depth=30,reference_upper95=.123,budget=.01)
    put(tmp_path/'intermediate_current.json',phase='depth_selection',candidate=24,round=0)
    put(tmp_path/'execution_progress.json',phase='calibrating',round=0)
    live=fullauto_live(tmp_path,dict(target_depth=28,combined_error95=None))
    assert live['phase']=='calibrating' and live['depth_passed'] is False
    assert live['reference_upper95']==.123 and 'matrix_round' not in live
    assert 'depth_passed' not in fullauto_live(tmp_path,dict(target_depth=12))


def test_no_guess_on_invalid_snapshot(tmp_path):
    status=dict(combined_error95=1e100)
    folder=tmp_path/'public_snapshots'/'a'
    folder.mkdir(parents=True)
    put(tmp_path/'intermediate_current.json',round=2,combined_output95=1e100,snapshot_folder=str(folder))
    path=folder/'parameters_accuracy.csv'
    path.write_text('broken')
    assert 'angles' not in fullauto_live(tmp_path,status)
    path.unlink()
    outside=tmp_path/'other'
    outside.write_text('theta_deg,estimated95_M11_scaled_M11,estimated95_M12_over_M11\n10,1.8,1e100\n')
    path.symlink_to(outside)
    assert 'angles' not in fullauto_live(tmp_path,status)
    (tmp_path/'execution_progress.json').write_text('{')
    assert 'phase' not in fullauto_live(tmp_path,status)


def test_checkpoint_phase_rejects_previous_invocation(tmp_path):
    from fullauto_progress import checkpoint_phase
    job=dict(state='queued',restore_attempt=True,output=str(tmp_path),command=['solver','--checkpoint'],
             pid=41,started=10,lifecycle_ack='token')
    req=dict(action='resume',token='token')
    assert checkpoint_phase(job,req)=='queued'
    job.update(state='running',restore_attempt=False)
    put(tmp_path/'execution_progress.json',controller_pid=21)
    assert checkpoint_phase(job,req)=='loading'
    assert checkpoint_phase(job,dict(req,token='other')) is None
    put(tmp_path/'execution_progress.json',controller_pid=41)
    assert checkpoint_phase(job,req)=='requested'
    storage=tmp_path/'fullauto_storage.json'
    put(storage,restore_reflink_payload_bytes=8192)
    assert checkpoint_phase(job,req)=='restored'
    put(tmp_path/'execution_progress.json',controller_pid=21)
    assert checkpoint_phase(job,req)=='loading'
    put(tmp_path/'execution_progress.json',controller_pid=41)
    job['started']=storage.stat().st_mtime+1
    assert checkpoint_phase(job,req)=='loading'
    job['state']='stopped'
    assert checkpoint_phase(job,req) is None
