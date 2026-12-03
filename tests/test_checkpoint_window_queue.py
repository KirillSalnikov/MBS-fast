import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts/queue'))
import window_dispatch as windows


class GroupLifecycle(unittest.TestCase):
    def test_group_owns_one_checkpoint_and_publishes_separate_windows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            script = ROOT/'scripts/run_fullauto_windows.py'
            jobs = []
            for name, grid in [('one', [10, 11]), ('two', [90, 91])]:
                path = root/(name+'.theta')
                path.write_text(''.join('%s\n'%theta for theta in grid))
                args = ['--method','po','--fullauto','.06','--theta-grid-file',
                        str(path),'--fullauto-theta-start','2','--checkpoint']
                jobs.append(dict(id=name, review_parent='parent',review_parent_sha256='abc',
                                 review_angles=grid,arguments=args))
            state = {'jobs': {j['id']:dict(state='queued') for j in jobs}}
            cmd = ['mbs']+jobs[0]['arguments']+['--output',str(root/'one')]
            pending = jobs[1:]
            batch = windows.plan(jobs[0],pending,state,cmd,root/'one',script)
            work = windows.prepare(batch,cmd)
            work.mkdir()
            leader = state['jobs']['one']
            leader.update(state='running',command=cmd,output=str(work),started=1,
                          log='solver.log',gpu=0,binary_commit='test',binary_sha256='hash')
            windows.started(batch,pending,state,leader)
            self.assertEqual(pending,[])
            windows.validate_restore(leader)
            grid = work.parent/'requested_theta.txt'
            orig = grid.read_bytes()
            grid.write_text('10\n11\n')
            with self.assertRaises(ValueError):
                windows.validate_restore(leader)
            grid.write_bytes(orig)
            leader.update(state='stopped',returncode=-15,finished=2,elapsed_seconds=1)
            windows.complete(state,leader)
            self.assertEqual(state['jobs']['two']['state'],'stopped')
            self.assertNotIn('command',state['jobs']['two'])
            self.assertEqual(windows.batch_for(leader),batch)
            windows.validate_restore(leader)
            leader.update(state='running',started=3)
            windows.started(batch,[],state,leader)
            self.assertEqual(state['jobs']['two']['state'],'grouped')
            self.assertNotIn('finished',state['jobs']['two'])
            angles=[10,11,90,91]
            header='ScAngle 2pi*dcos '+' '.join('M%d%d'%(i,j) for i in range(1,5) for j in range(1,5))
            (work/'mueller_fullauto.dat').write_text(header+'\n'+''.join(str(t)+' 1'+' 1'*16+'\n' for t in angles))
            (work/'mueller_fullauto_annotated.csv').write_text(
                'theta_deg,point_type,value_source,max_combined95\n'+''.join('%s,support,direct,.04\n'%t for t in angles))
            leader.update(state='converged',returncode=0,finished=4,elapsed_seconds=1)
            windows.complete(state,leader)
            windows.complete(state,leader)
            for job in jobs:
                dest=root/job['id']
                self.assertEqual(state['jobs'][job['id']]['output'],str(dest))
                self.assertEqual(json.loads((dest/'fullauto_status.json').read_text())['combined_error95'],.04)
                self.assertEqual([float(l.split()[0]) for l in (dest/'mueller_fullauto.dat').read_text().splitlines()[1:]],job['review_angles'])
