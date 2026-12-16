from contextlib import contextmanager
import io
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import calculation
from history_remote import collect
from run_history import RunHistory, csv_data


class HistoryTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        db=sqlite3.connect(':memory:')
        self.addCleanup(db.close)
        db.execute('CREATE TABLE jobs (host,id,params)')
        db.execute("INSERT INTO jobs VALUES ('cpu',?,?)",('a'*32,'{"shape":"column"}'))
        @contextmanager
        def connect():
            yield db
        self.connect=connect
        self.history=RunHistory(connect,self.root)
        self.job=dict(host='cpu',id='lan_'+'a'*32,state='pending',direct=True,method='go')
        self.path=self.root/self.job['id']
        self.path.mkdir()
        self.job.update(output=str(self.path))

    def test_persistence_restart_and_attempts(self):
        self.history.sync(lambda:[self.job])
        self.job.update(state='running',started=1)
        self.history.sync(lambda:[self.job])
        self.assertEqual(len(self.history.records()),1)
        self.job.update(state='converged',finished=2)
        self.history.sync(lambda:[self.job])
        restored=RunHistory(self.connect,self.root)
        restored.sync(lambda:[])
        self.assertEqual(restored.records()[0]['state'],'converged')
        restored.sync(lambda:[dict(self.job,state='queued',started=None)])
        restored.sync(lambda:[dict(self.job,state='running',started=3)])
        self.assertEqual([r['state'] for r in restored.records()],['running','converged'])

    def test_remote_and_local_zip(self):
        self.job.update(state='converged',started=1)
        (self.path/'state.json').write_text('{"state":"converged"}')
        out=self.path/'result'
        out.mkdir()
        (out/'mueller_fullauto.dat').write_bytes(b'angles')
        (out/'fullauto_checkpoint.bin').write_bytes(b'large')
        (out/'final_parameters.json').symlink_to(self.path/'state.json')
        (self.path/'stdout.log').write_text('done')
        self.history.sync(lambda:[self.job])
        row=self.history.records()[0]
        with patch('run_history.settings.campaign',return_value='/test'), patch(
                'run_history.ssh_transport.remote',return_value=json.dumps(collect(self.job,'/test'))):
            self.history.save(row)
        (out/'mueller_fullauto.dat').unlink()
        self.history.sync(lambda:[])
        rows=self.history.records()
        self.assertEqual(rows[0]['archive'],'ready')
        data=io.BytesIO()
        self.history.export(rows,data)
        with zipfile.ZipFile(data) as outer:
            self.assertIn(row['key'].encode(),outer.read('runs.csv'))
            self.assertEqual(json.loads(outer.read('runs.json'))[0]['key'],row['key'])
            with zipfile.ZipFile(io.BytesIO(outer.read('results/'+row['key']+'.zip'))) as z:
                self.assertEqual(z.read('result/mueller_fullauto.dat'),b'angles')
                self.assertIn('stdout.log',z.namelist())
                self.assertNotIn('result/fullauto_checkpoint.bin',z.namelist())
                self.assertNotIn('result/final_parameters.json',z.namelist())
                self.assertEqual(json.loads(z.read('parameters.json'))['shape'],'column')
                self.assertEqual(json.loads(z.read('run.json'))['host'],'cpu')

    def test_guest_results_are_numeric_files_only(self):
        self.job.update(state='converged',started=1,command='private-command')
        self.history.sync(lambda:[self.job])
        key=self.history.records()[0]['key']
        with self.connect() as db,db:
            db.execute("UPDATE run_history SET archive='partial' WHERE key=?", (key,))
        with zipfile.ZipFile(self.history.path(key),'w') as archive:
            archive.writestr('result/mueller_fullauto.dat',b'final matrix')
            archive.writestr('accepted/mueller_fullauto.dat',b'old matrix')
            archive.writestr('result/mueller_fullauto_integrals.tsv',b'integrals')
            archive.writestr('result/all_mueller_confidence.csv',b'confidence')
            archive.writestr('result/controller_command.json',b'private-command')
            archive.writestr('stdout.log',b'private-log')
            archive.writestr('input.dat',b'private-input')
        rows=self.history.records({key})
        self.assertIn('matrix',rows[0]['results'])
        out=io.BytesIO()
        self.history.export_results(rows,out)
        with zipfile.ZipFile(out) as z:
            self.assertEqual(set(z.namelist()),{'runs.json','runs.csv','mueller_fullauto.dat',
                             'mueller_fullauto_integrals.tsv','all_mueller_confidence.csv'})
            self.assertEqual(z.read('mueller_fullauto.dat'),b'final matrix')
            for n in ('runs.csv','runs.json'):
                self.assertNotIn(b'private-command',z.read(n))
                self.assertNotIn(str(self.path).encode(),z.read(n))

    def test_accepted_and_adda_results(self):
        from run_history import result_members
        with zipfile.ZipFile(io.BytesIO(),'w') as z:
            z.writestr('result/mueller_fullauto.dat',b'original')
            z.writestr('result/all_mueller_confidence.csv',b'original confidence')
            z.writestr('accepted/mueller_fullauto.dat',b'accepted')
            z.writestr('result/user_acceptance.json',json.dumps(
                {'matrix':'/results/test/operator_accepted_6pct/mueller_fullauto.dat'}))
            self.assertEqual(result_members(z),{'matrix':'accepted/mueller_fullauto.dat'})
        with zipfile.ZipFile(io.BytesIO(),'w') as z:
            z.writestr('result/log',b'log')
            self.assertEqual(result_members(z),{})
            z.writestr('result/mueller',b'ADDA')
            z.writestr('result/CrossSec',b'cross sections')
            self.assertEqual(result_members(z),{'matrix':'result/mueller','integrals':'result/CrossSec'})

    def test_native_attempt_mismatch(self):
        (self.root/'status.json').write_text(json.dumps({'jobs':{self.job['id']:dict(
            started=8,state='converged',output=str(self.path))}}))
        self.job.update(direct=False,method='cuda',state='converged',started=7)
        with self.assertRaises(ValueError):
            collect(self.job,self.root)
        self.job.update(started=8)
        (self.path/'mueller_fullauto.dat').write_bytes(b'angles')
        self.assertTrue(collect(self.job,self.root)['data'])
        self.assertIn(b"'=test",csv_data([dict(batch='=test')]))

    def test_threads_per_host(self):
        with patch.dict(calculation.SERVERS,{'cpu':dict(standalone=True,cpu_binary='/test/mbs')}):
            def threads(n,**kw):
                body=dict(method='go',hosts=['cpu','other'],**kw)
                p=dict(shape='column',size_um=1,diameter_um=.6)
                calculation.prepare(body,p,'cpu',{'threads':n},'geom','out',None)
                return p['_direct']['threads']
            self.assertEqual(threads(1),1)
            self.assertEqual(threads(15),7)
            self.assertEqual(threads(256),128)
            self.assertEqual(threads(48,threads=3),3)
            self.assertEqual(threads(48,threads_by_host={'cpu':19,'other':70}),19)
            with self.assertRaises(ValueError):
                threads(48,threads_by_host={'cpu':49})
            with self.assertRaises(ValueError):
                threads(48,threads_by_host={'missing':1})
