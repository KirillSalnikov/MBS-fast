#pragma once
// Included from prism.cuh inside eik::, after Wave and Mask. Lengths are in H.
// Match MBS-fast Splitting::ComputeInternalRefractiveDirection,
// ComputeEffectiveReRi and its complex-field Fresnel convention.
EHD int lossSplit(const Face& f, Vec d, double n, double k, Branch* b, double& effective) {
    double dn=dot(f.n,d), ci=fabs(dn);
    if(ci<1.e-12)return 0;
    bool ice=dn>0.;
    Vec t=d-f.n*dn,s=cross(f.n,d);
    s=norm2(s)>1.e-24 ? unit(s) : frame(d).s;
    const Z index{n,k},eps=index*index;
    Z rp,rs,tp{},ts{};
    Vec transmission{};
    int count=2;
    if(!ice){
        effective=1.;
        // The real ray follows Re q. Fresnel coefficients use the full
        // complex normal component, including the imaginary part of q.
        double x=(n-1.)*(n+1.)-k*k+ci*ci;
        double a=sqrt(.5*(x+hypot(x,eps.i)));
        Z q{a,n*k/a},air{ci,0.};
        Z ip=Z{1.,0.}/(eps*ci+q),is=Z{1.,0.}/(air+q);
        rp=(eps*ci-q)*ip;rs=(air-q)*is;
        tp=index*(2.*ci)*ip;ts=is*(2.*ci);
        transmission=unit(t-f.n*a);
    }else{
        double eff2=.5*(eps.r+hypot(eps.r,eps.i/ci));
        effective=sqrt(eff2);
        double z=1.-eff2*norm2(t);
        const Z air{ci,0.},i=index*ci;
        Z ct;
        if(z>1.e-24){
            ct={sqrt(z),0.};
            transmission=unit(t*effective+f.n*ct.r);
        }else{
            count=1;
            ct={0.,sqrt(fmax(0.,-z))};
        }
        Z p=index*ct,ip=Z{1.,0.}/(air+p),is=Z{1.,0.}/(i+ct);
        rp=(air-p)*ip;rs=(i-ct)*is;
        tp=i*2.*ip;ts=i*2.*is;
    }
    Frame basis=frame(d);
    double ca=dot(s,basis.s),sa=dot(s,basis.p);
    for(int j=0;j<count;++j){
        Vec v=j?transmission:unit(d-f.n*(2.*dn));
        Frame target=frame(v);
        double cb=dot(s,target.s),sb=dot(s,target.p);
        Z a=j?tp:rp,e=j?ts:rs;
        Z u=a*ca,w=a*(-sa),y=e*sa,h=e*ca;
        Jones op{u*cb+y*sb,w*cb+h*sb,y*cb-u*sb,h*cb-w*sb};
        // The absorbing wave has an aperture-dependent phase reference.
        b[j]={v,op,j?!ice:ice,0.};
    }
    return count;
}
EHD Vec lossAnchor(const Face& f, const Mask& m) {
    // Triangle fan about one vertex. This avoids cancellation for narrow
    // apertures far from the origin of the chart. Retain the signed weights.
    UV a=m.v[0];
    double sx=0.,sy=0.,area=0.;
    for(int i=1;i+1<m.n;++i){
        double x=m.v[i].x-a.x,y=m.v[i].y-a.y;
        double u=m.v[i+1].x-a.x,v=m.v[i+1].y-a.y;
        double w=x*v-y*u;
        area+=w;sx+=(x+u)*w;sy+=(y+v)*w;
    }
    return area==0.? f.point(a.x,a.y) : f.point(a.x+sx/(3.*area),a.y+sy/(3.*area));
}
EHD double lossPhase(const Wave& w, Vec center, double eff){
    return w.delay+eff*(dot(w.d,center)-w.dep);
}
EHD Wave lossBounce(const Wave& w,Vec v,Jones a,const Face& f,Vec point,double eff){
    // For any point X of the current footprint, L(X)=bias+grad.X is the
    // exact geometric length in ice. On reaching Y=X+t*v the new field is
    // L(Y-tv)+t with t=n.(Y-f.a)/n.v. No per-ray track reconstruction.
    double q=(1.-dot(w.grad,v))/dot(f.n,v);
    return {v,lossPhase(w,point,eff),a,w.grad+f.n*q,w.bias-dot(f.a,f.n)*q,dot(v,point)};
}
EHD Wave lossExit(const Wave& w,Vec v,Jones a,Vec center,double eff,double extinction){
    double distance=fmax(0.,w.bias+dot(w.grad,center));
    return {v,lossPhase(w,center,eff)-dot(v,center),a*Z{exp(-extinction*distance),0.}};
}
