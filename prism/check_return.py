"""Measure changes beyond n+2 on independent, paired lattice shifts.

The original matrix and its status are read-only. Reported bounds are pointwise
statistics at the selected detector rows. They neither certify the infinite
series nor change the fullauto target or the depth of a stored solution.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

NAMES = ['M%d%d' % (i,j) for i in range(1,5) for j in range(1,5)]
T7 = 2.3646242516


def require(cond, message):
    if not cond:
        raise ValueError(message)


def digest(x):
    return hashlib.sha256(x).hexdigest()


def fnv(data):
    h = 14695981039346656037
    for b in data:
        h = (h ^ b) * 1099511628211 & 0xffffffffffffffff
    return '%016x' % h


def rows_for_test(theta):
    # All selected angles are present in the DAT. Do not silently interpolate
    # to the nominal angles printed in a comparison table.
    last = len(theta)-1
    ids = {round(j*last/16) for j in range(17)}
    if theta[-1] == 180.:
        ids.update(last-i for i in [1,2,4,8,16,32,64,128,256,512,1024] if i<=last)
        for t in (170,172,174,175,176,177,178,179,179.5,179.8,179.9,179.94,179.97,179.98,179.99,179.995):
            ids.add(min(range(len(theta)),key=lambda i:abs(theta[i]-t)))
    elif theta[0] == 0.:
        ids.update(i for i in (1,2,3,4,8,12,16,32,64,128) if i<=last)
    return sorted(ids)


def plan(folder, samples=None, seed=67340213, cutoff=None, depths=None):
    raw = (folder/'mueller_fullauto.dat').read_bytes()
    state = json.loads((folder/'fullauto_status.json').read_bytes())
    proof = json.loads((folder/'prism_validation.json').read_bytes())
    require(proof['status']=='passed' and proof['matrix_fnv1a64']==fnv(raw),'matrix integrity check failed')
    require(state['status']=='converged' and state['coherent'] and state['accuracy_resolved'] and
            state['method']=='po' and state['interpolated_theta']==0 and
            state['requested_theta']==state['direct_theta']==state['accepted_theta'],'direct solution required')
    inp = iter(raw.decode().splitlines())
    require(next(inp).split()[2:]==NAMES,'invalid header')
    theta = [float(line.split(None,1)[0]) for line in inp]
    require(len(theta)==state['requested_theta'] and [theta[0],theta[-1]]==state['theta_range']
            and all(b>a for a,b in zip(theta,theta[1:])),'inconsistent angular grid')
    selected = rows_for_test(theta)
    n = state['target_depth']
    pole = theta[-1]==180.
    if not depths:
        depths = sorted(set([n,n+2,max(n+8,2*n),96 if pole else 36 if theta[0]==0. else 64]))
    require(3<=len(depths)<=10 and depths[0]==n and depths[-1]>=n+max(8,(n+1)//2)
            and all(6<=a<b<=256 for a,b in zip(depths,depths[1:])),'invalid depth ladder')
    if samples is None:
        samples = 256 if pole else 128
    require(128<=samples<=1048576 and samples&(samples-1)==0,'sample count must be a power of two')
    base = state['seeds']
    require(len(base)==8 and 0<=seed<=2000000000 and
            not set(base).intersection(seed+k for k in (11,23,37,53,71,89,107,131)),
            'use shifts independent of the final average')
    tau = float(state['selected_cutoff'].split('tau ')[-1]) if cutoff is None else cutoff
    require(0<=tau<=1e-7,'invalid cutoff')
    return dict(sha256=digest(raw),H=state['H_um'],D=state['D_um'],wave=state['wavelength_um'],ri=state['ri'],
                indices=selected,theta=[theta[i] for i in selected],depths=depths,seed=seed,
                phi=state['phi'],samples=samples,tau=tau)


def sample(opt, binary, backend):
    argv = [str(binary.resolve()),backend,opt['H'],opt['D'],opt['wave'],*opt['ri'],opt['seed'],opt['samples'],
            opt['phi'],opt['tau'],*opt['depths']]
    return subprocess.run(list(map(str,argv)),check=True,
                          input=('\n'.join(map(str,opt['theta']))+'\n').encode('ascii'),
                          stdout=subprocess.PIPE).stdout


def parse(raw, opt):
    r = iter(csv.reader(io.StringIO(raw.decode('ascii'))))
    require(next(r)==['n','theta','shift']+NAMES,'invalid replica header')
    groups = []
    for depth in opt['depths']:
        angles = []
        for angle in opt['theta']:
            shifts = []
            for shift in range(8):
                row = next(r,None)
                require(row and len(row)==19 and (int(row[0]),float(row[1]),int(row[2]))==(depth,angle,shift),
                        'missing, repeated or reordered replica')
                v = tuple(map(float,row[3:]))
                require(all(map(math.isfinite,v)),'nonfinite replica')
                shifts.append(v)
            angles.append(shifts)
        groups.append(angles)
    require(next(r,None) is None,'unexpected replicas')
    return groups


def compare(low,high):
    # The denominator of the scaled difference is fixed at the mean M11 of the
    # original calculation. For differences of ratios, propagate both means,
    # including their paired intensity fluctuations (delta method).
    a,b = [[math.fsum(col)/8 for col in zip(*m)] for m in (low,high)]
    require(a[0]>0 and b[0]>0,'invalid mean intensity')
    terms=[]
    for j in range(16):
        r,q=a[j]/a[0],b[j]/b[0]
        u=(b[j]-a[j])/a[0]
        raw=[(x[j]-y[j])/a[0]-u for y,x in zip(low,high)]
        scaled=[(x[j]-q*x[0])/b[0]-(y[j]-r*y[0])/a[0] for y,x in zip(low,high)]
        for metric,delta,errors in [('scaled',u,raw),('ratio',q-r,scaled)]:
            radius=T7*math.sqrt(math.fsum(e*e for e in errors)/56.)
            terms.append((abs(delta),radius,NAMES[j],metric))
    change,rad,el,metric=max(terms,key=lambda t:t[0])
    lower,lower_el,lower_metric=max([(max(0.,x-w),k,z) for x,w,k,z in terms],key=lambda t:t[0])
    upper=max(x+w for x,w,k,z in terms)
    return dict(change=change,element=el,metric=metric,radius=rad,lower95=lower,upper95=upper,
                lower_element=lower_el,lower_metric=lower_metric,m11_change=(b[0]-a[0])/a[0],
                m11_low=a[0],m11_high=b[0])


def audit(opt, raw):
    groups = parse(raw,opt)
    depths=opt['depths']
    trials=[]
    for k in range(1,len(depths)):
        for f in ([0] if k==1 else [0,k-1]):
            results=[]
            for j,t in enumerate(opt['theta']):
                results.append(dict(theta=t,index=opt['indices'][j],**compare(groups[f][j],groups[k][j])))
            trials.append(dict(start=depths[f],end=depths[k],rows=results))
    return dict(version=1,plan=opt,replica_sha256=digest(raw),checks=trials)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--binary',type=Path,required=True)
    parser.add_argument('--backend',choices=['cpu','cuda'],required=True)
    parser.add_argument('--samples',type=int)
    parser.add_argument('--seed',type=int,default=67340213)
    parser.add_argument('--cutoff',type=float)
    parser.add_argument('--depths',nargs='+',type=int)
    a=parser.parse_args()
    source=a.folder.resolve()
    target=a.output.absolute()
    require(not os.path.lexists(str(target)) and source not in target.resolve().parents,'choose a new output directory outside results')
    opt=plan(source,a.samples,a.seed,a.cutoff,a.depths)
    raw=sample(opt,a.binary,a.backend)
    proof=audit(opt,raw)
    with tempfile.TemporaryDirectory(dir=str(target.parent)) as tmp:
        stage=Path(tmp)/'audit'
        stage.mkdir()
        (stage/'depth_shifts.csv').write_bytes(raw)
        (stage/'depth_check.json').write_text(json.dumps(proof,indent=2,allow_nan=False)+'\n')
        require(not os.path.lexists(str(target)),'output appeared during calculation')
        stage.rename(target)
    print('Compared',opt['depths'],'on',len(opt['theta']),'sampled rows. Original DAT unchanged.')

if __name__=='__main__':
    main()
