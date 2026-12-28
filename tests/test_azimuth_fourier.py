"""Coherent PO azimuth regression tests. Pass a CPU binary and optionally a CUDA binary."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
CPU = Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'bin/mbs_po').resolve()
GPU = Path(sys.argv[2]).resolve() if len(sys.argv)>2 else None
SOLID = ('1','1','.7')
HOLLOW = ('10','1','.7','48.81407483429036')


def matrix(file):
    a = [[float(v) for v in s.split()] for s in file.read_text().splitlines()[1:] if s.strip()]
    assert a and all(len(r)==18 and r[2]>0 and all(map(math.isfinite,r)) for r in a), file
    return a


def compare(name, test, reference, tolerance=2e-6):
    assert len(test)==len(reference)
    assert all(abs(t[0]-r[0])<1e-10 for t,r in zip(test,reference))
    worst = max((abs(a-b)/r[2],r[0],j) for t,r in zip(test,reference)
                for j,(a,b) in enumerate(zip(t[2:],r[2:])))
    assert worst[0]<tolerance, (name,worst,tolerance)
    print(f'PASS {name} max |dMij|/M11 = {worst[0]:.3g}')


def run(name, flags, *, particle=SOLID, size=12, depth=4, imag=0, gpu=False, settings=None):
    folder = root/name
    args = [GPU if gpu else CPU,'--backend','cuda' if gpu else 'cpu','--method','po',
            '--particle',*particle,'--ri','1.3116',str(imag),'--wavelength-um','.532',
            '--k-eq',str(size),'--max-reflections',str(depth),'--threads','4',
            *flags,'--output',folder,'--close']
    env = dict(os.environ, OMP_NUM_THREADS='4', OMP_WAIT_POLICY='PASSIVE')
    env.update(settings or {})
    proc = subprocess.run(args,cwd=root,env=env,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180,text=True)
    assert proc.returncode==0, (args,proc.stdout[-1600:])
    if '--fullauto' in flags:
        return folder
    if '--phi-fourier' in flags:
        assert 'Fourier azimuth:' in proc.stdout
    if '--phi-bandlimit' in flags:
        assert 'CUDA azimuth quadrature:' in proc.stdout
    return matrix(folder/(name+'.dat'))


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    # One irregular packet includes exact poles, near-poles, repeated
    # transverse wavenumbers and a non-multiple of every SIMD width.
    theta = root/'theta.txt'
    theta.write_text('0\n1e-8\n.0001\n.003\n.1\n1\n22\n45\n70\n89.999\n90\n90.001\n'
                     '116\n135\n178\n179.99\n179.9999\n179.999999\n180\n')
    rule = root/'poses.txt'
    rule.write_text('0 0 0 .125\n45 15 0 .125\n90 0 0 .125\n90 30 180 .125\n180 0 0 .125\n'
                    '54.735610317 0 29.8 .125\n5 90 300 .125\n67 6 80 .125\n')
    fixed = ['--so3-rule',rule,'--theta-grid-file',theta,'--cutoff-profile','off']
    for label, opts in [('hollow',dict(particle=HOLLOW,size=40,depth=8)),('absorbing',dict(imag=.013))]:
        reference=run(label+'ref',fixed+['--phi-points','256'],**opts)
        analytic=run(label,fixed+['--phi-fourier'],**opts)
        compare(label,analytic,reference)
        if GPU:
            # At depth eight the hollow particle also exercises the CUDA 12.0
            # switch between split-beam and mixed-warp cache layouts.
            limited=run(label+'gpu',fixed+['--phi-bandlimit'],gpu=True,**opts)
            compare(label+' CUDA',limited,reference,5.e-5)
    # Long recurrences with both roots on the unit circle, spanning
    # equal-sine pairs, near tangencies and the in-place aperture divide.
    arc=root/'arc.txt'
    arc.write_text('0\n59.999\n60\n60.001\n80\n89.9\n90\n90.1\n100\n119.999\n120\n120.001\n180\n')
    arc_flags=['--so3-rule',rule,'--theta-grid-file',arc,'--cutoff-profile','off']
    reference=run('arc_ref',arc_flags+['--phi-points','1024'],size=200)
    analytic=run('arc',arc_flags+['--phi-fourier'],size=200)
    compare('long inward recurrence',analytic,reference)
    if GPU:
        # A ninth vertex used to change the evaluator for the shadow of
        # every beam in the packet, even when the new integrator was off.
        single=root/'mixed.txt'
        single.write_text('5 90 300 1\n')
        plain=['--so3-rule',single,'--theta-grid-file',theta,'--phi-points','1','--cutoff-profile','off']
        ref=run('mixedref',plain,particle=HOLLOW,size=40,depth=8)
        got=run('mixedgpu',plain,particle=HOLLOW,size=40,depth=8,gpu=True)
        compare('mixed CUDA with generic apertures',got,ref,5.e-5)
        # A long angular grid crosses the 131072-cell tile boundary. Check
        # polarization at the poles and all rows against an independent
        # double-precision Fourier series, without sharing CUDA tables.
        dense = ['--so3-rule',single,'--scattering-grid','0','180','1','512',
                 '--cutoff-profile','off']
        ref=run('multitilecpu',dense+['--phi-fourier'],size=200,depth=3)
        got=run('multitilegpu',dense+['--phi-bandlimit'],size=200,depth=3,gpu=True)
        compare('multi-tile quadrature',got,ref,8.e-5)
        # These launch paths all consume the per-cell azimuth table.
        ref=run('quadratureref',fixed+['--phi-fourier'])
        for variant in ('WARP_BEAMS','STAGE_MUELLER','NO_VERTEX_CACHE','FUSED_MUELLER'):
            settings={'MBS_GPU_'+variant:'0' if variant=='FUSED_MUELLER' else '1'}
            got=run('quadrature'+variant,fixed+['--phi-bandlimit'],gpu=True,settings=settings)
            compare('quadrature '+variant,got,ref,5.e-5)

    repeated = root/'repeated.txt'
    repeated.write_text('23 35 0 .1\n80 27 19 .2\n23 35 72 .3\n80 27 131 .4\n')
    flags = ['--so3-rule',repeated,'--theta-grid-file',theta,'--cutoff-profile','off']
    uniform = run('rotated',flags+['--phi-points','128'])
    folded = run('merged',flags+['--phi-fourier'])
    compare('repeated directions with unequal weights',folded,uniform)

    def seeded(n):
        return ['--sobol-seed',str(n),'319','--haar-alpha','--mirror-gamma',
                '--theta-grid-file',theta,'--cutoff-profile','off']

    avg = run('prefix',seeded(16)+['--phi-fourier','--orientation-prefix-output','4,8'])
    for n in (4,8,16):
        ref = run('direct'+str(n),seeded(n)+['--phi-points','128'])
        part = avg if n==16 else matrix(root/'prefix'/f'prefix_prefix{n}.dat')
        compare(f'mirrored prefix {n}',part,ref)

    # The controller must forward the flag, disable unsupported variance
    # controls, and keep the acceptance decisions in the native controller.
    grid = root/'nine.txt'
    grid.write_text(''.join(f'{22.5*i}\n' for i in range(9)))
    base = ['--fullauto','.45','--fullauto-pilot','16','--fullauto-initial','64',
            '--fullauto-min-correction','64','--fullauto-theta-start','9','--theta-grid-file',grid,
            '--fullauto-resources','off','--fullauto-cutoffs','off','--fullauto-final-checks','off']
    results=[]
    counts=None
    for label, options, gpu in [
            ('exact',['--phi-fourier'],False),
            ('dense',['--phi-points','64','--fullauto-analytic-controls','off',
                      '--fullauto-depth-sharing','off'],False),
            ('rows',['--fullauto-phi-cost','rows','--max-phi-points','4',
                     '--fullauto-analytic-controls','off'],False),
            ('bands',['--phi-bandlimit'],True)]:
        if gpu and not GPU:
            continue
        # A local work estimate can legitimately choose different orientation
        # windows for two integrators. Match the samples for this identity test.
        if label!='rows':
            options+=['--fullauto-local-orientations','off']
        out=run('fa'+label,base+options,depth=2,size=3,gpu=gpu)
        state=json.loads((out/'fullauto_status.json').read_text())
        cal=json.loads((out/'calibration.json').read_text())
        assert state['status']=='converged' and len(matrix(out/'mueller_fullauto.dat'))==9
        if label!='rows':
            budget=[s.rsplit(',',1)[0] for s in (out/'orientation_budget.csv').read_text().splitlines()]
            if counts is None:
                counts=budget
            assert counts==budget, (label,counts,budget)
        if label in ('exact','bands'):
            assert state['phi_is_output_cell'] and cal['selected_phi']==1
            assert not state['analytic_controls'] and not cal['phi_candidates']
            assert cal['azimuth_integration']==('bessel_bandlimit' if gpu else 'fourier_parseval')
        if label in ('exact','dense'):
            results.append(matrix(out/'mueller_fullauto.dat'))
        if label=='rows':
            assert cal['phi_cost']=='rows' and cal['selected_phi'] in (1,2,4)
            assert any(r.get('paired_half_phi_rms_M11',None) is not None for r in cal['phi_candidates'])
            print('PASS row-cost pilot with paired azimuth diagnostics')
        if label=='bands':
            compare('FullAuto band-limited',matrix(out/'mueller_fullauto.dat'),results[1],5.e-5)
    compare('FullAuto analytic mean',*results)
