import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import server_settings as admin


class ServerSettings(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.file = Path(tmp.name)/'config.json'
        self.servers = {
            'alpha': dict(address='192.0.2.1',user='user',port=22,campaign='/srv/alpha',password_file='private'),
            'beta': dict(address='example.test',user='ops',port=2222,campaign='/srv/beta',jump_via='alpha')
        }
        cfg = dict(servers=self.servers,queue_service='test.service',unrelated=dict(keep=True))
        self.file.write_text(json.dumps(cfg))
        self.addCleanup(patch.stopall)
        patch.object(admin.settings,'CONFIG_FILE',self.file).start()
        patch.object(admin.settings,'SERVERS',self.servers).start()

    def test_draft_save_and_conflicts(self):
        body=admin.catalog()['servers']['alpha']
        self.assertNotIn('private',json.dumps(body))
        body['values']['address']='192.0.2.2'
        with patch.object(admin,'remote',return_value='[]') as probe:
            admin.diagnose('alpha',body)
            self.assertEqual(probe.call_args.kwargs['nodes']['alpha']['address'],'192.0.2.2')
        self.assertEqual(self.servers['alpha']['address'],'192.0.2.1')
        updated=admin.save('alpha',body)
        self.assertEqual(self.servers['alpha']['address'],'192.0.2.2')
        cfg=json.loads(self.file.read_bytes())
        self.assertTrue(cfg['unrelated']['keep'])
        self.assertEqual(cfg['servers']['alpha']['password_file'],'private')
        self.assertEqual(updated,admin.catalog()['servers']['alpha'])
        with self.assertRaises(admin.Conflict):
            admin.save('alpha',body)

    def test_rejects_bad_address_cycle_and_extra_fields(self):
        for key,val in [('address','-oProxyCommand'),('address','host..'),('port',True),
                        ('campaign','/srv/../etc'),('jump_via','beta'),('password_file','/tmp/file')]:
            with self.subTest(key=key):
                body=admin.catalog()['servers']['alpha']
                body['values'][key]=val
                with self.assertRaises(ValueError):
                    admin.save('alpha',body)
        self.assertEqual(json.loads(self.file.read_bytes())['servers'],self.servers)
