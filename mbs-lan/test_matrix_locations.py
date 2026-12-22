import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import matrix_locations as locations
from job_detail_remote import detail
from run_relay import connection
from refinements import has_checkpoint_link
from log_remote import attempt_log


class TransferTest(unittest.TestCase):
    def test_cleanup_state_comes_from_a_published_receipt(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve()
            output = root/'results'/'job'
            output.mkdir(parents=True)
            (root/'config.json').write_text(json.dumps(dict(host='dst',campaign_root=str(root))))
            (root/'jobs.json').write_text(json.dumps(dict(jobs=[dict(id='job')])))
            (root/'status.json').write_text(json.dumps(dict(jobs=dict(job=dict(output=str(output),state='converged')))))
            self.assertNotIn('checkpoint_cleanup',detail(root,'dst','job',None))
            for retired,state in ((False,'requested'),(True,'retired')):
                (output/'fullauto_storage.json').write_text(json.dumps(dict(
                    delete_checkpoint_on_success=True,checkpoint_retired=retired)))
                self.assertEqual(detail(root,'dst','job',None)['checkpoint_cleanup'],state)

    def test_exact_attempt_only_no_unpinned_lookup(self):
        entry = dict(host='dst', id='job', output='/new/results/job', previous='/old/job', matrix='/new/results/job/mueller_fullauto.dat')
        registry = {'a':entry}
        with patch.object(locations, 'run_copies', return_value=registry):
            self.assertIsNone(locations.copied_attempt('dst', 'job'))
            for path in ('/new/results/job_1/mueller_fullauto.dat', '/new/other/job/foo'):
                self.assertIsNone(locations.copied_attempt('dst', 'job', publication=path))
            found = (entry['output'],entry['previous'],True)
            self.assertEqual(found, locations.copied_attempt('dst', 'job', publication=entry['matrix']))
            self.assertEqual(found, locations.copied_attempt('dst', 'job', output=entry['output']))
            self.assertIsNone(locations.copied_attempt('other','job',output=entry['output']))
            registry['b'] = dict(entry, previous='/different/job')
            self.assertIsNone(locations.copied_attempt('dst', 'job', publication=entry['matrix']))

    def test_transferred_accepted_matrix_without_live_job(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()/'current'
            root.mkdir()
            (root/'config.json').write_text(json.dumps(dict(host='dst', campaign_root=str(root))))
            output = root.parent/'saved'/'results'/'case'
            src = Path('/old/results/case')
            acc = output/'operator_accepted_6pct'
            acc.mkdir(parents=True)
            f = acc/'mueller_fullauto.dat'
            f.write_text('1 2\n')
            before = json.dumps(dict(status='converged',round=3,matrix=str(src/acc.name/f.name)))
            (acc/'acceptance.json').write_text(before)
            (output/'user_acceptance.json').write_text(before)
            (acc/'mueller_fullauto_integrals.tsv').write_text('Qext\tCsca\n2.2\t3.9\n')
            (output/'controller_command.json').write_text(json.dumps(dict(argv=['--method','po'])))
            copy = (str(output), str(src), True)
            self.assertIsNone(detail(root,'dst','case',None))
            for pinned in (str(f),None):
                result = detail(root,'dst','case',pinned,copy)
                self.assertEqual(str(f),result['matrix_path'])
                self.assertEqual('final',result['assembly']['kind'])
                self.assertEqual(3,result['assembly']['round'])
                self.assertEqual(3.9,result['integrals']['Csca'])
            self.assertEqual(before,(output/'user_acceptance.json').read_text())
            self.assertIsNone(detail(root,'dst','case',str(src/'mueller_fullauto.dat'),copy))
            with self.assertRaises(ValueError):
                detail(root,'dst','case',None,(str(root/'results'/'case'),str(src),True))
            other=output.with_name('case_again')
            other.symlink_to(output,target_is_directory=True)
            self.assertIsNone(detail(root,'dst','case',None,(str(other),str(src.with_name(other.name)),True)))

    def test_imported_accepted_result_uses_parent_run_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaigns = Path(tmp).resolve() / 'campaigns'
            active = campaigns / 'current'
            active.mkdir(parents=True)
            (active / 'status.json').write_text('{"jobs":{}}')
            old = campaigns / 'storage' / 'source' / 'old'
            output = old / 'results' / 'case_retry1'
            accepted = output / 'operator_accepted_6pct' / 'mueller_fullauto.dat'
            accepted.parent.mkdir(parents=True)
            accepted.write_text('data')
            logs = old / 'logs'
            logs.mkdir()
            (logs / 'case.log').write_text('wrong attempt')
            self.assertIsNone(attempt_log(active, 'case', str(accepted)))
            actual = logs / 'case_retry1.log'
            actual.write_text('correct attempt')
            self.assertEqual(actual, attempt_log(active, 'case', str(accepted)))
            self.assertIsNone(attempt_log(active, 'case', str(accepted.with_name('unknown.dat'))))

    def test_relay_can_be_absent_from_jobs(self):
        compute = {'new': {'address': 'example.invalid'}}
        relay = {'ssh': {'address': 'other.invalid'}}
        host, nodes = connection(relay, compute)
        self.assertEqual(relay['ssh'], nodes[host])
        self.assertNotIn(host, compute)
        self.assertEqual(('new', compute), connection({'server': 'new'}, compute))

    def test_archive_version_and_read_only_copy(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(locations.SERVERS, {'replacement': {}}):
            f = Path(tmp) / 'row.dat'
            f.write_bytes(b'original')
            old = {'id': 'job', 'host': 'original', 'origin': '/a'}
            sha = hashlib.sha256(f.read_bytes()).hexdigest()
            record = {'from': 'original', 'host': 'replacement', 'origin': '/campaigns/new/data.dat',
                      'previous': '/a', 'sha256': sha, 'segments': []}
            mapped = {'job': record}
            copied = locations.relocated(old, mapped, file=f)
            self.assertEqual('replacement', copied['host'])
            self.assertFalse(has_checkpoint_link(copied))
            self.assertEqual('/a', old['origin'])
            detail = {'matrix_path': str(f), 'origin_directory': '/old'}
            linked = locations.relocated(old, mapped, file=f, detail=detail)
            self.assertEqual('/campaigns/new', linked['origin_directory'])
            self.assertEqual(str(f), linked['matrix_path'])
            for change in ({'origin': '/b'}, {'host': 'another'}, {'sha256': 'other'}):
                row = dict(old, **change)
                self.assertIs(row, locations.relocated(row, mapped, file=f))
            f.write_bytes(b'another version')
            self.assertIs(old, locations.relocated(old, mapped, file=f))
            for change in ({'host': 'absent'}, {'origin': '/campaigns/../data'}, {'origin': 'data'}):
                version = dict(old,sha256=sha)
                self.assertIs(version, locations.relocated(version, {'job': dict(record, **change)}))

    def test_move_history_without_manufacturing_an_execution(self):
        row = dict(id='job',host='retired',output='/old/dir',state='converged',key='saved')
        entry = {'from':'retired','id':'job','previous':'/old/dir','output':'/new/dir','host':'new'}
        with patch.dict(locations.SERVERS, {'new':{}}):
            moved = locations.stored_run(row,entry)
            self.assertEqual(('new','/new/dir','saved'), (moved['host'],moved['output'],moved['key']))
            self.assertTrue(moved['storage_only'])
            self.assertFalse(moved['can_resume'])
            self.assertEqual(row['host'],'retired')
            self.assertIs(row, locations.stored_run(row,dict(entry,previous='/else')))
            self.assertIs(row, locations.stored_run(row,dict(entry,output='/a/../b')))
