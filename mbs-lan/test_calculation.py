import shlex
import unittest
from unittest.mock import patch
import calculation
from mesh_io import obj_to_native
import parameters

TETRA=b"""# mesh
v 0 0 0
v 1 0 0
v 0 1 0
v 0 0 1
f 1/1 3/3 2/2
f 1 2 4
f 2 3 4
f -2 -4 -1
"""


class RefinementResourceTests(unittest.TestCase):
    def test_fresh_controller_uses_backing_disk_and_slot_limits(self):
        from refine_worker import refinement_environment
        old=dict(environment={'MBS_HOST_MEM_BUDGET_MB':'8192','OMP_THREAD_LIMIT':'16',
                              'MBS_FULLAUTO_BACKING_VOLUME':'/mnt/d','MBS_OPTICAL_TEST':'original'})
        slot={'MBS_HOST_MEM_BUDGET_MB':'4096','OMP_THREAD_LIMIT':'6','CUDA_VISIBLE_DEVICES':'GPU-A',
              'MBS_FULLAUTO_BACKING_VOLUME':'/mnt/c','MBS_FULLAUTO_PRODUCTIVE_PADDING':'1',
              'MBS_OPTICAL_TEST':'other','MBS_UNRELATED':'1'}
        env=refinement_environment(old,slot,True)
        for key in ('MBS_HOST_MEM_BUDGET_MB','OMP_THREAD_LIMIT','CUDA_VISIBLE_DEVICES',
                    'MBS_FULLAUTO_BACKING_VOLUME','MBS_FULLAUTO_PRODUCTIVE_PADDING'):
            self.assertEqual(env[key],slot[key])
        self.assertEqual(env['MBS_OPTICAL_TEST'],'original')
        self.assertNotIn('MBS_UNRELATED',env)
        self.assertEqual(old['environment']['OMP_THREAD_LIMIT'],'16')

    def test_window_keeps_original_schedule(self):
        from refine_worker import refinement_environment
        slot={'MBS_FULLAUTO_BACKING_VOLUME':'/mnt/c','MBS_FULLAUTO_PRODUCTIVE_PADDING':'1'}
        env=refinement_environment({},slot,False)
        self.assertEqual(env,{'MBS_FULLAUTO_BACKING_VOLUME':'/mnt/c'})
        self.assertEqual(refinement_environment({}, {}, True),{})


class CalculationTests(unittest.TestCase):
    def setUp(self):
        node=dict(standalone=True,cpu_binary='/test/mbs',adda_binary='/test/adda',pip_binary='/test/pip')
        fixture=patch.dict(calculation.SERVERS,{'cpu':node,'gpu':{}})
        fixture.start()
        self.addCleanup(fixture.stop)

    def plan(self,method,edited=None,**opts):
        p=dict(shape='bullet',size_um=.1)
        body=dict(threads=2,method=method,backend='cpu',**opts)
        cmd=calculation.prepare(body,p,'cpu',{'threads':4},'geom','out',edited)
        return cmd,p['_direct']

    def test_delete_checkpoint_is_an_explicit_plan_option(self):
        flag='--fullauto-delete-checkpoint'
        interval='--fullauto-checkpoint-seconds'
        for method,backend in (('po','cuda'),('po','cpu'),('go','cpu')):
            def command(opt=None,edited=None):
                p=dict(shape='bullet',size_um=.1)
                if opt is not None:
                    p['delete_checkpoint']=opt
                return calculation.prepare(dict(method=method,backend=backend),p,
                    'gpu' if backend=='cuda' else 'cpu',{'threads':4},'geom','out',edited)
            with self.subTest(method=method,backend=backend):
                default=command()
                self.assertEqual(default,command(False))
                self.assertNotIn(flag,default)
                selected=shlex.split(command(True))
                self.assertEqual(selected.count(flag),1)
                self.assertEqual(selected[selected.index(interval)+1],'300')
                self.assertEqual(selected.count(interval),1)
                self.assertEqual(interval in shlex.split(default),method=='po')
                for bad in ('false','true',1,0,[],{}):
                    with self.assertRaises(ValueError):
                        command(bad)
                with self.assertRaises(ValueError):
                    command(False,default+' '+flag)
                with self.assertRaises(ValueError):
                    command(True,command(True).replace(flag,''))
                with self.assertRaises(ValueError):
                    command(True,command(True).replace(interval+' 300',''))
        with self.assertRaisesRegex(ValueError,'чекпоинт'):
            calculation.prepare(dict(method='adda',backend='cpu'),dict(delete_checkpoint=True),
                                'cpu',{'threads':4},'geom','out',None)

    def test_refinements_do_not_inherit_cleanup(self):
        from refine_worker import refinement_plan
        info=dict(argv=['--output','old','--fullauto','0.04','--fullauto-delete-checkpoint'],
                  available=True,selected=dict(automatic_depth=True,final_checks=True),
                  support={'fullauto-refine-window':True,'fullauto-depth-start':True,'fullauto-initial':False},
                  kind='disk',root='old',output='old',percent=4)
        for percent in (2,5):
            self.assertNotIn('--fullauto-delete-checkpoint',refinement_plan(info,percent,(0,180))['args'])
        self.assertIn('--fullauto-delete-checkpoint',info['argv'])

    def test_automatic_depth(self):
        for mode in ('go','po','cuda'):
            def make(edit=None,**advanced):
                return calculation.prepare(dict(method='po' if mode=='cuda' else mode,
                    backend='cuda' if mode=='cuda' else 'cpu'),dict(shape='bullet',advanced=advanced),
                    'gpu' if mode=='cuda' else 'cpu',{'threads':4},'geom','out',edit)
            cmd=make()
            for flag in ('--fullauto-depth-search on','--fullauto-depth-max 28','--fullauto-final-checks on'):
                self.assertIn(flag,cmd)
                with self.assertRaises(ValueError): make(cmd.replace(flag,''))
            for extra in (' -n 12',' --max-reflections 12',' --fullauto-depth-start 28',' --fullauto_depth_search off'):
                with self.assertRaises(ValueError): make(cmd+extra)
            for key,val in [('fullauto-depth-search','off'),('max-reflections',12),('fullauto-final-checks','off'),('fullauto-depth-max',12),('fullauto-depth-max',29)]:
                with self.assertRaises(ValueError): make(**{key:val})
            for flag in ('--fullauto-depth-search','--fullauto-final-checks'):
                with self.assertRaises(ValueError): make(cmd.replace(flag+' on',flag+' off'))
            with self.assertRaises(ValueError): make(cmd.replace('--fullauto-depth-max 28','--fullauto-depth-max 12'))
            self.assertIn('--fullauto-depth-start 18',make(cmd+' --fullauto-depth-start 18'))
            self.assertIn('--fullauto-depth-max 22',make(**{'fullauto-depth-max':22}))

    def test_depth_share(self):
        flag='fullauto-depth-percent'
        for method,backend in [('po','cpu'),('go','cpu'),('po','cuda')]:
            def build(value):
                p=dict(shape='bullet',tolerance_percent=4,advanced={flag:value,'fullauto-depth-max':20})
                return calculation.prepare(dict(method=method,backend=backend),p,
                    'gpu' if backend=='cuda' else 'cpu',{'threads':4},'geom','out',None)
            self.assertIn('--fullauto-depth-percent 32.5',build(32.5))
            self.assertIn('--fullauto-depth-max 20',build(50))
            for bad in [0,-5,61,True,'nan']:
                with self.assertRaises(ValueError):build(bad)
        self.assertEqual(parameters.effective_tolerances({})['depth_percent'],1)
        p=dict(tolerance_percent=4,depth_budget_percent=1.5)
        self.assertIn('37.5',parameters.build_arguments(p))
        self.assertEqual(parameters.effective_tolerances(p)['depth_percent'],1.5)
        with self.assertRaises(ValueError):parameters.build_arguments(dict(p,depth_budget_percent=3))
        with self.assertRaises(ValueError):parameters.build_arguments(dict(p,advanced={flag:40}))
        p=dict(tolerance_percent=4,advanced={flag:50})
        b=parameters.effective_tolerances(p,backend='cpu')
        self.assertEqual((b['depth_percent'],b['orientation_ceiling_percent']),(2,2))
        p['angular_budget_percent']=0.5
        self.assertEqual(parameters.effective_tolerances(p)['depth_percent'],1)

    def test_old_depth_not_reused_for_refinement(self):
        from refine_worker import refinement_plan
        for flags,prior in [(['-n','12'],{}),(['--max-reflections','12'],{}),
                            (['--fullauto_depth_search','off'],{}),([] ,{'depth_selection_fallback':True}),
                            ([],{'automatic_depth':False}),([],{'final_checks':False})]:
            info=dict(argv=['--output','old','--fullauto','0.04','--fullauto-depth-start','18',
                            '--fullauto-depth-max','18','--fullauto-final-checks','off']+flags,available=True,
                      selected=dict({'target_depth':18,'automatic_depth':True,'final_checks':True},**prior),
                      support={'fullauto-refine-window':True,'fullauto-depth-start':True},
                      kind='disk',root='old',output='old',percent=4)
            plan=refinement_plan(info,5,(0,180))
            self.assertEqual(plan['mode'],'fresh')
            args=plan['args']
            self.assertEqual(args.count('--fullauto-depth-max'),1)
            self.assertEqual(args[args.index('--fullauto-depth-max')+1],'28')
            for key in ('-n','--max-reflections','--fullauto_depth_search','--fullauto-depth-start'):
                self.assertNotIn(key,args)
            for key in ('--fullauto-depth-search','--fullauto-final-checks'):
                self.assertEqual(args[args.index(key)+1],'on')

    def test_obj(self):
        data=obj_to_native(TETRA)
        self.assertTrue(data.startswith(b'0\n0\n180 360\n'))
        self.assertEqual(len(data.strip().split(b'\n\n')),5)
        for damaged in [TETRA.replace(b'f 1 2 4',b''),TETRA.replace(b'-1',b'0'),TETRA.replace(b'1 0 0',b'nan 0 0')]:
            with self.assertRaises(ValueError):
                obj_to_native(damaged)

    def test_mbs(self):
        for method in ('po','go'):
            cmd,run=self.plan(method)
            self.assertIn('--method '+method,cmd)
            self.assertIn('--threads 2',cmd)
            self.assertIn('--symmetry 1 6',cmd)
            self.assertEqual('--fullauto-theta-range' in cmd,method=='po')
            edited=cmd.replace('--fullauto 0.03' if method=='go' else '--fullauto 0.04','--fullauto 0.02')+' --fullauto-depth-start 4'
            self.assertEqual(self.plan(method,edited)[1]['argv'],shlex.split(edited))
            for invalid in [cmd+' --output out',cmd.replace('--threads 2','--threads 200'),cmd+'; echo x',
                            cmd+' --save-geometry /tmp/out',cmd+' --fullauto-pilot 3 && bad']:
                with self.assertRaises(ValueError):
                    self.plan(method,invalid)

    @patch('mesh_io.pip_input',return_value=(TETRA,1,.4))
    def test_adda(self,pip):
        cmd,run=self.plan('adda')
        self.assertEqual(run['pip'],['/test/pip','38','shape.obj'])
        self.assertIn('beta:\nmin=0\nmax=180',run['avg'])
        self.assertIn('gamma:\nmin=0\nmax=60',run['avg'])
        self.assertIn('-np 2 /test/adda -shape read shape.dat',cmd)
        self.assertIn('-orient avg avg_params.dat',cmd)
        edited=cmd.replace('-eps 5','-eps 6')+' -iter bicgstab'
        self.assertEqual(self.plan('adda',edited)[1]['argv'],shlex.split(edited))
        for bad in [cmd.replace('-np 2','-np 5'),cmd+' -dir /tmp/x',cmd+' -iter qmr | cat',cmd+' -shape read /etc/test']:
            with self.assertRaises(ValueError):
                self.plan('adda',bad)

    def test_go_cones(self):
        cmd,run=self.plan('go')
        self.assertIn('--fullauto 0.03',cmd)
        self.assertIn('--convergence-passes 2',cmd)
        self.assertIn('--scattering-grid 0 180 1 180',cmd)
        self.assertEqual(run['go_control'],[3,175])
        cmd,run=self.plan('go',go_intervals=720)
        self.assertIn('--fullauto-go-check-range 3 175',cmd)
        self.assertIn('--scattering-grid 0 180 1 720',cmd)
        self.assertEqual(self.plan('go',go_control='manual',go_min=3.1,go_max=174.6,go_intervals=720)[1]['go_control'],[3.25,174.5])
        self.assertNotIn('--fullauto-go-check-range',self.plan('go',go_control='all')[0])
        for lo,hi in [(1,1.5),(-1,180),(180,0),(0,181)]:
            with self.assertRaises(ValueError):
                self.plan('go',go_control='manual',go_min=lo,go_max=hi)
        po,_=self.plan('po')
        self.assertIn('--fullauto 0.04',po)
        self.assertNotIn('go-check-range',po)

    def test_custom_go_grid(self):
        for step,intervals in [('0,25',720),(.1,1800),(1.5,120),(2,90),(.3,600)]:
            cmd,run=self.plan('go',go_step=step)
            self.assertEqual(run['go_intervals'],intervals)
            self.assertIn(f'--scattering-grid 0 180 1 {intervals} ',cmd)
        for step in (0,-1,'',None,'nan',False,7,0.00001,0.11,181):
            with self.assertRaises(ValueError):
                self.plan('go',go_step=step)
        with self.assertRaises(ValueError):
            self.plan('go',go_step=1,go_intervals=90)

    def test_all_shapes_explicit(self):
        for s in parameters.parameter_schema()['shapes']:
            args=parameters.build_arguments(dict(shape=s['value']),geometry_file='input.dat')
            n=args.index('--symmetry')
            self.assertEqual(list(s['symmetry']),list(map(int,args[n+1:n+3])))

    def test_cuda(self):
        p=dict(shape='column',size_um=1)
        cmd=calculation.prepare({},p,'gpu',{},'geom','/test',None)
        self.assertNotIn('_direct',p)
        self.assertIn('--backend cuda',cmd)
        calculation.prepare({},p,'gpu',{},'geom','/test',cmd+' --fullauto-depth-start 4')
        self.assertNotIn('--output',p['_argv'])
        self.assertEqual(p['_argv'][-2:],['--fullauto-depth-start','4'])
        with self.assertRaises(ValueError):
            calculation.prepare({},p,'gpu',{},'geom','/test',None)
