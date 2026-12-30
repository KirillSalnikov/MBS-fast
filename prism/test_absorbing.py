"""Numerical same-input check against po_jones with positive kappa and the MBS centroid convention."""
import sys,os,subprocess as sp,tempfile
import numpy as np
from pathlib import Path
from prepare import prepare
base=Path(__file__).resolve().parent
fem=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(fem/'tools'))
from check_mbs_fields import detectors,angles,delta
worker=str(base.parent/'experiments'/'po_tmatrix'/'po_jones')
df=str(base/'build'/'fixed-absorbing')
prepare(fem,base/'build'/'fem')
src=(base/'build/fem/src/main.cpp').read_text();pat='    Shape shape(c.n, c.diameter, c.mu, c.wholeCaps);'
assert src.count(pat)==1
src=src.replace(pat,pat+'''
    if (std::getenv("TEST_KAPPA")){
        shape.kappa=std::stod(std::getenv("TEST_KAPPA"));
        shape.extinction=shape.kappa*c.sizes.at(0)/shape.req;
        if(!c.wholeCaps || !c.projected || c.tirCycles!=0 || c.sizes.size()!=1)throw std::runtime_error("expected loss-compatible fixed pose");
    }
''')
(base/'build/field.cpp').write_text(src)

sp.run([os.environ.get('CXX','g++'),'-O3','-std=c++17','-fopenmp','-I'+str(base/'build/fem/src'),str(base/'build/field.cpp'),'-o',df],check=True)
def sample(H,D,n,k,w,depth,count):
 poses=[angles(i,count) for i in range(count)];vals=list(map(str,(H,D,n,k,w,depth)))
 h,d,re,im,l,z=vals
 args=[worker,'--trace-cutoff-jones','1e-18','--keep-fragments',h,d,re,l,z,'0','--optics',im,'1','--particle','1',h,d]
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PO_CPU_INPUTS='1',TEST_KAPPA=im)
 y=sp.run(args,input=b''.join(detectors(*p) for p in poses),stdout=sp.PIPE,env=env,check=True)
 oracle=np.frombuffer(y.stdout,dtype=np.complex128).reshape(len(poses),181,4)
 fields=[]
 with tempfile.TemporaryDirectory() as tmp:
  for t,p in poses:
   cmd=[df,'--particle','1',h,d,'--caps','whole','--ri',re,'0','--wavelength-um',l,'--jones','--beta',str(np.rad2deg(t)),'--gamma',str(np.rad2deg(p)),'--theta-points','181','--depth',z,'--cutoff','1e-18','--diffraction','projected','--min-flux','0','--min-aperture','0','--precision','double','--tir-cycles','off','--output',tmp+'/a.csv']
   proc=sp.run(cmd,env=env,stdout=sp.PIPE,stderr=sp.PIPE)
   if proc.returncode:raise RuntimeError(proc.stderr[-380:])
   a=np.loadtxt(tmp+'/a_jones.csv',skiprows=1,delimiter=',')
   fields.append(np.ascontiguousarray(a[:,2:]).view(np.complex128))
 m=np.stack(fields);z=delta(m,oracle,poses)
 print('H',H,k,depth,count,'max per angle %, forward, side, back, max by beta',*[float('%.5g'%z[key]) for key in ('angle_max_pct','forward_pct','side_pct','back_pct','max_pct')],flush=True)
 assert z['angle_max_pct']<.005 and np.isfinite(m).all()
trials=[(112.2,73.72,1.3194,0.,.4,8),(631.,174.83,1.3116,1.4898e-9,.532,24),(891.3,207.79,1.3116,1.4898e-9,.532,24),(112.2,73.72,1.2906,.00042407,1.55,12),(1000,220.1,1.2906,.00042407,1.55,18),(112.2,73.72,1.3004,1.9e-6,1.064,18),(1000,220.1,1.3040,1.83e-7,.85,18)]
if __name__=='__main__':
 for vs in trials:sample(*vs,int(sys.argv[2]))
