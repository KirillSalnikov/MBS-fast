import json
import tempfile
import unittest
from pathlib import Path

from dispatch_remote import edit_pending
from queue_control import consume_edits, with_queue_edits
from runner_upgrade import upgraded, with_refinement


class QueueEdits(unittest.TestCase):
    def test_order_cancel_ack_and_race(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            rows=[dict(id=k,index=i) for i,k in enumerate(('active','checkpoint','ordinary'))]
            state={'lan_edit_version':1,'jobs':{r['id']:{'state':'queued'} for r in rows}}
            state['jobs']['active']['state']='running'
            save=lambda name,value:(root/name).write_text(json.dumps(value))
            save('jobs.json',{'jobs':rows});save('status.json',state)
            def change(key,action,token):
                return edit_pending(root,key,action,token*32)['state']
            self.assertEqual(change('ordinary','front','1'),'retry')
            fresh=json.loads((root/'jobs.json').read_text())['jobs']
            self.assertEqual([r['id'] for r in fresh],['ordinary','active','checkpoint'])
            pending=rows[1:].copy()
            consume_edits(fresh,pending,state);save('status.json',state)
            self.assertEqual(change('ordinary','front','1'),'reordered')
            self.assertEqual(change('checkpoint','cancel','2'),'retry')
            fresh=json.loads((root/'jobs.json').read_text())['jobs']
            consume_edits(fresh,pending,state);save('status.json',state)
            self.assertEqual(change('checkpoint','cancel','2'),'cancelled')
            self.assertNotIn('checkpoint',[j['id'] for j in pending])
            self.assertEqual(change('active','cancel','3'),'already_started_or_finished')
            self.assertEqual(change('ordinary','cancel','4'),'retry')
            state['jobs']['ordinary']['state']='running'
            consume_edits(json.loads((root/'jobs.json').read_text())['jobs'],[],state)
            self.assertEqual(state['jobs']['ordinary']['state'],'running')
            self.assertEqual(state['jobs']['ordinary']['lan_edit_outcome'],'already_started_or_finished')
            self.assertEqual(change('absent','cancel','5'),'absent')

    def test_upgrade_is_repeatable(self):
        base=(Path(__file__).parent/'tests/fixtures/run_queue_v2.py').read_text()
        new=with_refinement(with_queue_edits(upgraded(base)))
        self.assertEqual(with_refinement(with_queue_edits(upgraded(new))),new)
        compile(new,'runner','exec')
