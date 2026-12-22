import json
from pathlib import Path
import tempfile
import unittest


class CpuBuildIdentity(unittest.TestCase):
    def test_only_the_selected_executable_can_claim_a_build(self):
        scope = {}
        probe = Path(__file__).with_name('node_probe.py').read_text()
        exec(probe.split('assert socket.gethostname()', 1)[0], scope)
        revision = scope['build_revision']
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/'archive'/'release'
            binary = folder/'bin'/'mbs_po'
            binary.parent.mkdir(parents=True)
            binary.touch()
            receipt = folder/'built.json'
            commit = 'a4' * 20
            for doc in ('', 'not json', '[]', json.dumps(dict(binary='/other',commit=commit)),
                        json.dumps(dict(binary=str(binary),commit='bad'))):
                receipt.write_text(doc)
                self.assertEqual(revision(str(binary)), 'archive')
            receipt.write_text(json.dumps(dict(binary=str(binary),commit=commit)))
            self.assertEqual(revision(str(binary)), commit)
