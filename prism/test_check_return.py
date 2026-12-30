"""Numerical checks and read-only CLI test of long-range depth comparisons."""
from check_return import *
import sys
import unittest

class ReturnTest(unittest.TestCase):
    def test_selects_existing_rows(self):
        self.assertEqual(rows_for_test([0.]),[0])
        self.assertEqual(rows_for_test([179.99,180.]),[0,1])
        for grid in [[i*.01 for i in range(2501)],[170+i*.01 for i in range(1001)]]:
            rows=rows_for_test(grid)
            self.assertEqual(rows,sorted(set(rows)))
            self.assertEqual((rows[0],rows[-1]),(0,len(grid)-1))
            self.assertLessEqual(len(rows),47)

    def test_fully_correlated_and_ratio(self):
        m=[ [1.+i/32]+[.25]*15 for i in range(8)]
        z=compare(m,m)
        self.assertEqual(z['upper95'],0.)
        extra=[ [x[0]+.2]+x[1:] for x in m]
        z=compare(m,extra)
        self.assertEqual(z['element'],'M11')
        self.assertAlmostEqual(z['m11_change'],.2/(1.+3.5/32))
        self.assertAlmostEqual(z['radius'],0.)
        a=[[1.,1.]+[0.]*14 for _ in range(8)]
        b=[[1.125,.875]+[0.]*14 for _ in range(8)]
        z=compare(a,b)
        self.assertEqual(z['metric'],'ratio')
        self.assertAlmostEqual(z['upper95'],1.-.875/1.125)

    def test_reject_invalid_replica(self):
        opt=dict(depths=[6,8,36],indices=[0],theta=[180.])
        head='n,theta,shift,'+','.join(NAMES)+'\n'
        reps=[','.join(map(str,[n,180,i]+[1.]*16))+'\n' for n in opt['depths'] for i in range(8)]
        r=audit(opt,(head+''.join(reps)).encode())
        self.assertEqual([(t['start'],t['end']) for t in r['checks']],[(6,8),(6,36),(8,36)])
        for rows in [reps[:-1],reps+[reps[0]],[reps[1]]+reps[1:],[reps[0].replace('1.0','nan')]+reps[1:]]:
            with self.assertRaises(ValueError):
                audit(opt,(head+''.join(rows)).encode())

def cli(controller,probe,backend):
    with tempfile.TemporaryDirectory() as name:
        d=Path(name)
        src=d/'column'
        cmd=[controller,'--prism-fem','--method','po','--backend',backend,
             '--particle','1','8.6','6.11','--ri','1.3194','0','--symmetry','2','6',
             '--fullauto','.16','--wavelength-um','.4','--fullauto-theta-range','0','0',
             '--phi-points','4','--prism-seed','8731','--pair-control','16',
             '--threads','3','--fullauto-depth-max','14','--checkpoint','--close','--output',str(src)]
        subprocess.run(cmd,check=True)
        def manifest():
            return {f.relative_to(src):digest(f.read_bytes()) for f in src.rglob('*') if f.is_file()}
        before=manifest()
        dst=d/'probe'
        invoke=[sys.executable,str(Path(__file__).with_name('check_return.py')),str(src),str(dst),'--backend',backend,
                '--samples','128','--binary',probe,'--depths','6','8','14']
        subprocess.run(invoke,check=True)
        proof=json.loads((dst/'depth_check.json').read_bytes())
        assert digest((dst/'depth_shifts.csv').read_bytes())==proof['replica_sha256']
        assert proof['plan']['tau']==0 and proof['plan']['theta']==[0.]
        assert manifest()==before
        for opt in [dict(depths=[6,8]),dict(seed=8731),dict(samples=96),dict(cutoff=1e-4)]:
            try:plan(src,**opt)
            except ValueError:continue
            raise AssertionError('unsafe options')
        assert subprocess.call(invoke,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)!=0
        assert manifest()==before
        with (src/'mueller_fullauto.dat').open('ab') as f:f.write(b' ')
        try:plan(src)
        except ValueError:pass
        else:raise AssertionError('damaged DAT accepted')
        print('Depth CLI validated, original calculation unchanged')

if __name__=='__main__':
    args=sys.argv[1:]
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(ReturnTest)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():raise SystemExit(1)
    if args:cli(*args)
