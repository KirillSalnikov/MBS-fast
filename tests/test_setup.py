import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import gui


class FirstRun(unittest.TestCase):
    def test_explicit_executable_and_fractional_tolerance(self):
        with patch.dict(os.environ, {'MBS_FAST_BINARY': sys.executable}):
            self.assertEqual(gui.discover(),str(Path(sys.executable).resolve()))
        args=gui.arguments('Буллит-розетка',10,7,.532,1.31,0,4,'cpu',0,180)
        self.assertIn('--rosette-joined',args)
        self.assertEqual(args[args.index('--fullauto')+1],'0.04')

    @unittest.skipIf(os.name=='nt','Linux portal')
    def test_empty_portal_and_first_node(self):
        script="""
from unittest.mock import patch
from fastapi.testclient import TestClient
import setup_portal, json, os
from pathlib import Path
with patch('builtins.input',side_effect=['node','localhost','tester','/opt/queue','22','']), patch('getpass.getpass',return_value='local-test'):
    setup_portal.configure()
path=Path(os.environ['MBS_PORTAL_CONFIG'])
assert json.loads(path.read_text())['servers']['node']['address']=='localhost'
"""
        with tempfile.TemporaryDirectory() as d:
            env={**os.environ,'HOME':d,'XDG_CONFIG_HOME':d,'MBS_PORTAL_CONFIG':str(Path(d)/'custom.json'),'MBS_PORTAL_STATE':str(Path(d)/'state')}
            subprocess.run([sys.executable,'-c',script],cwd=gui.ROOT,env=env,check=True)
            env.pop('MBS_PORTAL_CONFIG')
            script="""
from fastapi.testclient import TestClient
from portal import app
client=TestClient(app,base_url='http://localhost:8765')
assert client.get('/api/fleet').json()==[]
assert client.get('/api/queue').json()==[]
assert client.get('/api/admin/servers').status_code==403
assert client.get('/user-matrices/').status_code==200
assert client.post('/api/login',json={'password':'local-test'}).status_code==200
assert client.get('/api/admin/servers').json()['servers']=={}
"""
            subprocess.run([sys.executable,'-c',script],cwd=gui.ROOT/'portal',env=env,check=True)


if __name__=='__main__':
    unittest.main()
