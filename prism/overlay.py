"""Small, checked FEM source overlay for MBS real-ray attenuation in convex columns."""
from pathlib import Path

def overlay(n,data):
    if n=='src/model.hpp':
        return replace(data,'double n, mu, req;', 'double n, mu, req;\n    double kappa=0., extinction=0.;')
    if n=='src/transport.cuh':
        return replace(data,'    Jones value;\n};\nstruct Mode', '''    Jones value;
    Vec grad;
    double bias,dep;
    Wave()=default;
    EHD Wave(Vec v,double z,Jones a,Vec g={},double b=0.,double ref=0.):
        d(v),delay(z),value(a),grad(g),bias(b),dep(ref){}
};
struct Mode''')
    if n!='src/prism.cuh':return data
    data=replace(data,'namespace eik {','namespace eik {\n#include "mbs_loss.hpp"')
    data=replace(data,'        int n = split(f, w.d, model->n, b);\n        if (direct)', '''        const bool loss = model->kappa > 0.;
        double eff=1.;
        int n = loss ? lossSplit(f,w.d,model->n,model->kappa,b,eff) : split(f,w.d,model->n,b);
        if (!n) return;
        Vec center = loss ? lossAnchor(f,m) : Vec{};
        if (direct)''')
    data=replace(data,'exit.put(u.panel, {ray.d, w.delay + ray.optical, A}, m,','''exit.put(u.panel, loss ? lossExit(w,ray.d,A,center,eff,model->extinction)
                                       : Wave{ray.d,w.delay+ray.optical,A}, m,''')
    data=replace(data,'        Wave next{ray.d, w.delay + ray.optical, A};\n        Bounds bound{};', '''        Wave next=loss ? lossBounce(w,ray.d,A,f,center,eff) : Wave{ray.d,w.delay+ray.optical,A};
        Bounds bound{};''')
    return data

def replace(data,before,after):
    if data.count(before.encode())!=1: raise ValueError('FEM structure changed at '+before)
    return data.replace(before.encode(),after.encode())
