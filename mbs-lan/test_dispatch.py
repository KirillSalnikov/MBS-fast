"""Native queue handoff and result ownership tests. All writes stay in a temporary directory."""
import base64
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from unittest.mock import patch
import tempfile
import unittest
from pathlib import Path

import lan_dispatch as dispatch
from dispatch_remote import handle
from runner_upgrade import upgraded


FIXTURES = Path(__file__).resolve().parent/'tests/fixtures'


class NativeHandoff(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.host = 'gpu-example'
        hosts = patch.object(dispatch, 'HOSTS', (self.host,))
        hosts.start()
        self.addCleanup(hosts.stop)
        self.server = None
        self.starts = 0
        self.active = False
        self.root.joinpath('queue.lock').touch()
        for name in ['logs', 'results']:
            (self.root / name).mkdir()
        for name in ('run_queue_v2.py', 'queue_startup_health.py'):
            shutil.copy(FIXTURES / name, self.root)
        binary = self.root / 'fixture_solver'
        binary.write_text("""#!/usr/bin/env python3
import json,sys
from pathlib import Path
out=Path(sys.argv[sys.argv.index('--output')+1])
out.mkdir()
(out/'mueller_fullauto.dat').write_text('ScAngle 2pi*dcos '+' '.join('M%d%d'%(i,j) for i in range(1,5) for j in range(1,5))+'\\n'+' '.join(['0']*18)+'\\n')
(out/'fullauto_status.json').write_text(json.dumps(dict(status='converged')))
""")
        binary.chmod(0o700)
        slot = dict(gpu=0, lane=0, threads=1, cpus=[min(os.sched_getaffinity(0))])
        self.write('config.json', dict(host=self.host, campaign_root=str(self.root), binary=str(binary),
                                       binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                                       slots=[slot], environment={}, commit='test', min_free_disk_mib=0))
        (self.root / 'arb1_planar_mbs.dat').write_bytes(b'fixture')
        self.baseline = dict(id='existing', index=2)
        self.write('jobs.json', dict(jobs=[self.baseline], geometry_sha256=hashlib.sha256(b'fixture').hexdigest()))
        self.write('status.json', dict(state='finished', active=0, jobs={'existing': {'state': 'converged'}}))
        self.jobs = {'lan_a': dispatch._record(self.host, 'lan_a', {'size_um': 10})}

    def write(self, name, obj):
        (self.root / name).write_text(json.dumps(obj))

    def ctl(self, *args):
        if args[0] == 'show':
            return ('LoadState=loaded\nRestart=no\nMainPID=0\nActiveState=' + ('active' if self.active else 'inactive')
                    + '\nExecStart={ path=/usr/bin/python3 ; argv[]=/usr/bin/python3 '
                    + str(self.root / 'run_queue_v2.py') + ' --adopt ; }')
        self.assertEqual(args, ('start', '--no-block', 'mbs-queue.service'))
        self.starts += 1
        self.server = subprocess.Popen([sys.executable, str(self.root / 'run_queue_v2.py'), '--adopt'])

    def run_op(self, op):
        return handle(self.root, self.host, op, self.jobs, ctl=self.ctl)

    def test_checkpoint_retention_reaches_the_native_job(self):
        params=dict(shape='bullet',size_um=5)
        plain=dispatch._record(self.host,'lan_smoke',params)
        opt=dispatch._record(self.host,'lan_smoke',dict(params,delete_checkpoint=True))
        self.assertNotIn('--fullauto-delete-checkpoint',plain['arguments'])
        self.assertEqual(opt['arguments'].count('--fullauto-delete-checkpoint'),1)
        self.assertNotEqual(plain['lan_request_sha256'],opt['lan_request_sha256'])
        self.assertNotIn('lan_refinement',opt)

    def test_depth_build_uses_admitted_gpu_and_verified_binary(self):
        import refine_worker
        config=json.loads((self.root/'config.json').read_text())
        config.update(binary=str(self.root/'old/bin/solver'),checkpoint=True)
        self.write('config.json',config)
        exe=self.root/'new/bin/solver'
        exe.parent.mkdir(parents=True)
        exe.write_bytes(b'checked')
        node=dict(depth_cuda_binary=str(exe),depth_cuda_parent=config['binary'],
                  depth_cuda_sha256=hashlib.sha256(exe.read_bytes()).hexdigest())
        with patch.dict(dispatch.SERVERS,{self.host:node}):
            row=dispatch._record(self.host,'lan_test',dict(depth_budget_percent=1.5,tolerance_percent=4))
        with patch.dict(os.environ,OMP_NUM_THREADS='6'),patch.object(os,'execve') as launch:
            refine_worker.launch_depth_controller(self.root,row,self.root/'result')
            binary,args,env=launch.call_args[0]
            self.assertEqual(binary,str(exe))
            self.assertEqual(args[args.index('--fullauto-dispatch-threads')+1],'6')
            self.assertEqual(args[args.index('--fullauto-depth-percent')+1],'37.5')
            self.assertIn('--checkpoint',args)
            exe.write_bytes(b'changed')
            with self.assertRaises(ValueError):
                refine_worker.launch_depth_controller(self.root,row,self.root/'result')

    def test_dry_busy_and_lock_never_write(self):
        before = (self.root / 'jobs.json').read_bytes()
        self.assertEqual(self.run_op('check')['lan_a']['state'], 'dry_run')
        self.active = True
        self.assertEqual(self.run_op('append')['lan_a']['state'], 'waiting')
        self.active = False
        with (self.root / 'queue.lock').open('rb') as lock:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
            self.assertEqual(self.run_op('append')['lan_a']['state'], 'waiting')
        (self.root / 'operator.pause').touch()
        self.assertEqual(self.run_op('append')['lan_a']['state'], 'waiting')
        self.assertEqual((self.root / 'jobs.json').read_bytes(), before)
        self.assertEqual(self.starts, 0)

    def test_interrupted_start_reuses_committed_row(self):
        def lost_ack(*args):
            if args[0] == 'start':
                raise TimeoutError('transport interrupted')
            return self.ctl(*args)

        with self.assertRaises(TimeoutError):
            handle(self.root, self.host, 'append', self.jobs, ctl=lost_ack)
        first_manifest = (self.root / 'jobs.json').read_bytes()
        self.assertEqual(len(json.loads(first_manifest)['jobs']), 2)
        with self.assertRaises(TimeoutError):
            handle(self.root, self.host, 'append', self.jobs, ctl=lost_ack)
        self.assertEqual((self.root / 'jobs.json').read_bytes(), first_manifest)
        self.assertEqual(self.run_op('status')['lan_a']['state'], 'waiting')

    def test_uploaded_geometry_range_and_replay(self):
        source = (FIXTURES/'cube.particle').read_bytes()
        with patch.dict(os.environ, MBS_PORTAL_STATE=str(self.root/'local')), patch('geometry_preview.BINARY', FIXTURES/'export_geometry.py'):
            (self.root/'local').mkdir()
            info = dispatch.particles.accept(source)
            params = dict(shape='uploaded',particle_id=info['id'],particle_name='Куб.dat',size_um=7,
                          theta_min=170.25,theta_max=180)
            def remote(host,op,rows):
                return handle(self.root,host,op,rows,ctl=self.ctl)
            with patch.object(dispatch,'_remote_request',remote), patch.object(dispatch,'campaign',return_value=str(self.root)), patch.object(dispatch,'default_parent',return_value=str(self.root/'results')):
                r=dispatch.dispatch(self.host,'cube',params,launch=True)
                self.assertIn(r['state'],('running','queued','converged'))
                self.assertEqual(self.server.wait(timeout=17),0)
                self.assertEqual(dispatch.dispatch(self.host,'cube',params,launch=True)['state'],'converged')
            rec=json.loads((self.root/'status.json').read_text())['jobs']['lan_cube']
            cmd=rec['command']
            self.assertEqual(Path(cmd[cmd.index('--particle-file')+1]).read_bytes(),source)
            i=cmd.index('--fullauto-theta-range')
            self.assertEqual(cmd[i+1:i+3],['170.25','180'])
            self.assertEqual(cmd[cmd.index('--resize-dmax-um')+1],'7')

    def test_live_reorder_and_cancel(self):
        from queue_control import with_queue_edits
        from dispatch_remote import edit_pending
        runner=self.root/'run_queue_v2.py'
        runner.write_text(with_queue_edits(upgraded(runner.read_text())))
        rows=[dict(dispatch._record(self.host,'lan_'+k,{'size_um':size}),index=i)
              for i,(k,size) in enumerate([('active',5),('remove',10),('back',15),('front',20)])]
        manifest=self.root/'jobs.json'
        data=json.loads(manifest.read_text());data['jobs']=rows;self.write('jobs.json',data)
        state=lambda:json.loads((self.root/'status.json').read_text())
        process=subprocess.Popen([sys.executable,str(runner),'--adopt'])
        try:
            deadline=time.monotonic()+7
            while time.monotonic()<deadline:
                if state()['jobs'].get('lan_active',{}).get('state')=='running':break
                time.sleep(.05)
            self.assertEqual(state()['jobs']['lan_active']['state'],'running')
            self.assertEqual(edit_pending(self.root,'lan_remove','cancel','a'*32)['state'],'retry')
            self.assertEqual(edit_pending(self.root,'lan_front','front','b'*32)['state'],'retry')
            self.assertEqual(process.wait(timeout=33),0)
            jobs=state()['jobs']
            self.assertEqual(jobs['lan_remove']['state'],'cancelled')
            self.assertFalse((self.root/'results/lan_remove').exists())
            self.assertLess(jobs['lan_front']['started'],jobs['lan_back']['started'])
            self.assertEqual(jobs['lan_front']['lan_edit_outcome'],'reordered')
        finally:
            if process.poll() is None:process.terminate();process.wait(timeout=10)

    def test_running_queue_insertion_and_custom_output(self):
        runner = self.root / 'run_queue_v2.py'
        runner.write_text(upgraded(runner.read_text()))
        first = self.jobs['lan_a']
        second = dispatch._record(self.host, 'lan_native', {'size_um':15})
        self.write('jobs.json', dict(jobs=[dict(first,index=1),dict(second,index=2)],
                                     geometry_sha256=hashlib.sha256(b'fixture').hexdigest()))
        server = subprocess.Popen([sys.executable,str(runner),'--adopt'])
        try:
            deadline = time.monotonic()+5
            while time.monotonic()<deadline:
                status = json.loads((self.root/'status.json').read_text())
                if status.get('lan_queue_version') and status['jobs']['lan_a']['state']=='running':
                    break
                time.sleep(.04)
            else:self.fail('first job did not start')
            def ctl(*args):
                self.assertEqual(args[0],'show')
                return self.ctl(*args).replace('MainPID=0','MainPID='+str(server.pid)).replace('ActiveState=inactive','ActiveState=active')
            parent = self.root/'Новая папка'
            rows={}
            for key,priority,group,seq in [('lan_z','back',1,1),('lan_f','front',2,2),('lan_g','front',2,3)]:
                rows[key]=dispatch._record(self.host,key,{'size_um':10},dict(parent=str(parent),priority=priority,batch=group,sequence=seq))
            for _ in range(2):
                handle(self.root,self.host,'append',rows,ctl=ctl)
            self.assertEqual(server.wait(timeout=40),0)
            state=json.loads((self.root/'status.json').read_text())['jobs']
            order=sorted(rows.keys()|{'lan_a','lan_native'},key=lambda k:state[k]['started'])
            self.assertEqual(order,['lan_a','lan_f','lan_g','lan_native','lan_z'])
            for key in rows:
                self.assertEqual(state[key]['output'],str(parent/key))
                self.assertEqual(state[key]['command'][-2:],['--output',str(parent/key)])
                self.assertTrue(handle(self.root,self.host,'matrix',{key:None})['source'].startswith(str(parent/key)+'/'))
        finally:
            if server.poll() is None:
                server.terminate()
                server.wait(timeout=20)

    def test_refinement_modes_use_native_queue_and_distinct_output(self):
        from refine_worker import checkpoint_info, refinement_plan
        old = self.root/'campaigns'/'original'
        old.mkdir(parents=True)
        original = old/'mueller_fullauto.dat'
        original.write_text('original')
        fixture = self.root/'mbs_fixture'
        code = (self.root/'fixture_solver').read_text().replace('out.mkdir()', """
if '--fullauto-refine-window' in sys.argv:
    out=out/'refine_theta0_180_eps0p05'
# Supported native options --fullauto-initial --fullauto-depth-start
out.mkdir(exist_ok=True)
(out/'argv.json').write_text(json.dumps(sys.argv))
""")
        fixture.write_text(code)
        fixture.chmod(0o700)
        for name in ('adaptive_checkpoint.tsv','configuration.txt','requested_theta.csv','execution_tuning.tsv'):
            (old/name).write_text('fixture')
        (old/'controller_command.json').write_text(json.dumps(dict(executable=str(fixture),cwd=str(self.root),
            argv=['--fullauto','0.04','--ri','1.31','0','--output',str(old)])))
        (old/'fullauto_status.json').write_text(json.dumps(dict(target_depth=14,counts_per_seed=[4096],automatic_depth=True,final_checks=True)))
        info=checkpoint_info(str(original))
        self.jobs={}
        for percent,mode in ((2,'fresh'),(5,'window')):
            plan=refinement_plan(info,percent,(0,180))
            self.assertEqual(plan['mode'],mode)
            spec=dict(plan,origin=str(original),token=info['token'],selected=info['selected'])
            key='lan_'+mode
            self.jobs[key]=dispatch._record(self.host,key,dict(shape='droxtal',size_um=10,wavelength_um=.532,
                ri_real=1.31,ri_imag=0,_refinement=spec),dict(parent=str(self.root/'results'),priority='back',batch=1,sequence=percent))
        self.run_op('append')
        self.assertEqual(self.server.wait(timeout=25),0)
        self.assertEqual(original.read_text(),'original')
        for key,value in self.run_op('status').items():
            self.assertEqual(value['state'],'converged', (self.root/'logs'/(key+'.log')).read_text())
            self.assertTrue((self.root/'results'/key/'mueller_fullauto.dat').is_file())
        fresh=json.loads((self.root/'results/lan_fresh/argv.json').read_text())
        self.assertEqual(fresh[fresh.index('--fullauto-initial')+1],'4096')
        self.assertNotIn('--fullauto-depth-start',fresh)
        self.assertEqual(fresh[fresh.index('--fullauto-depth-max')+1],'28')
        self.assertEqual(fresh[fresh.index('--fullauto-depth-search')+1],'on')
        self.assertEqual(fresh[fresh.index('--fullauto-final-checks')+1],'on')
        self.assertTrue((old/'refine_theta0_180_eps0p05/argv.json').is_file())

    def test_native_ack_replay_conflict_and_matrix_ownership(self):
        self.jobs['lan_b'] = dispatch._record(self.host, 'lan_b', {'size_um': 12})
        self.assertIn(self.run_op('append')['lan_a']['state'], {'queued', 'running', 'converged'})
        try:
            self.assertEqual(self.server.wait(timeout=22), 0)
        finally:
            if self.server.poll() is None:
                self.server.terminate()
                self.server.wait(timeout=20)
        answers = self.run_op('append')
        self.assertEqual([a['state'] for a in answers.values()], ['converged', 'converged'])
        rows = json.loads((self.root / 'jobs.json').read_text())['jobs']
        self.assertEqual(rows[0], self.baseline)
        self.assertEqual([r['id'] for r in rows], ['existing', 'lan_a', 'lan_b'])
        self.assertEqual(self.starts, 1)
        self.jobs['lan_a'] = dispatch._record(self.host, 'lan_a', {'size_um': 11})
        self.assertEqual(self.run_op('append')['lan_a']['state'], 'conflict')
        result = handle(self.root, self.host, 'matrix', {'lan_a': None}, ctl=self.ctl)
        self.assertTrue(base64.b64decode(result['data']).startswith(b'ScAngle'))
        self.assertEqual(result['grid'], dict(rows=1, theta_min=0, theta_max=0))
        path = self.root / 'results/lan_a/mueller_fullauto.dat'
        path.unlink()
        path.symlink_to(self.root / 'config.json')
        self.assertIsNone(handle(self.root, self.host, 'matrix', {'lan_a': None}, ctl=self.ctl))


if __name__ == '__main__':
    unittest.main()
