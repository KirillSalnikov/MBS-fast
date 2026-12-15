import json
from pathlib import Path
import tempfile
import unittest
from lifecycle import attempt, checkpoint, checkpoint_args
from lifecycle_dispatch import submit_remote


class OperatorActions(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.job = {'id':'job'}
        self.rec = dict(state='running', boot_id='boot', pid=17, process_start='100',
                        output=str(self.root), command=['mbs','--fullauto','.04','--output',str(self.root)])
        self.state = {'jobs':{'job':self.rec}, 'lan_lifecycle_version':2}
        (self.root/'jobs.json').write_text(json.dumps({'jobs':[self.job]}))
        (self.root/'status.json').write_text(json.dumps(self.state))

    def test_confirmed_stop_and_idempotent_delivery(self):
        def stop(identity, allow):
            return submit_remote(self.root,'unit','job','stop',identity,'token',allow)
        for identity,allow in ((attempt(self.rec),False),('other',True)):
            with self.assertRaises(ValueError):stop(identity,allow)
        self.assertNotIn('lan_lifecycle',(self.root/'jobs.json').read_text())
        self.assertEqual(stop(attempt(self.rec),True),stop(attempt(self.rec),True))
        self.assertEqual(json.loads((self.root/'jobs.json').read_text())['jobs'][0]['lan_lifecycle']['action'],'stop')

    def test_checkpoint_detection_and_policy(self):
        self.assertIsNone(checkpoint(self.rec))
        (self.root/'mueller_fullauto.dat').write_text('matrix')
        self.assertIsNone(checkpoint(self.rec))
        path=self.root/'fullauto_checkpoint.bin'
        path.write_bytes(b'')
        self.assertIsNone(checkpoint(self.rec))
        path.write_bytes(b'data')
        self.assertEqual(checkpoint(self.rec)['path'],str(path))
        zero=['mbs','--fullauto','.06','--fullauto-checkpoint-seconds','0']
        enabled=checkpoint_args(zero)
        self.assertIn('300',enabled)
        self.assertEqual(checkpoint_args(enabled),enabled)
        self.assertEqual(checkpoint_args(zero[:-1]+['600'])[-2:],['600','--checkpoint'])
