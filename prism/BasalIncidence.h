// Included in the private FEM lattice.hpp inside namespace eik.
// u is the uniform input of the existing incidence proposal. Near the
// basal normal, 1-cos(beta) is quadratic in the angular distance, so the
// scale of the unresolved reflection is O((kD)^-2). Bias u *before*
// the original conditional map and retain both Jacobians.
struct BasalIncidence {
    static constexpr double fraction=.125;
    double h=0.;
    void enable(double kd){
        h=std::clamp(8./(kd*kd),1.e-10,1.);
    }
    // Invert F(t) = (1-p)t + p t(1+h)/(h+t). Its positive quadratic
    // root is evaluated on the side without subtractive cancellation.
    // The returned density multiplies the two existing densities.
    static double invertMixture(double& u,double h,double p){
        const double b=h+p-u, root=sqrt(b*b+4.*(1.-p)*u*h);
        u=b>=0.?2.*u*h/(b+root):(root-b)/(2.*(1.-p));
        return 1.-p+p*h*(1.+h)/((h+u)*(h+u));
    }
    double invert(double& u)const{
        return h==0.?1.:invertMixture(u,h,fraction);
    }
};

// For the two built-in sixfold meshes, the normal to a side face
// lies at gamma=pi/6 in the folded azimuth interval. A bullet also
// has a narrow lobe at grazing incidence on its horizontal base.
// Never identify the two ends of the bullet: preserve sign(cos beta).
struct SideIncidence {
    double azimuth=0.,equator=0.;
    void enable(double kLength,bool bullet) {
        azimuth=std::min(1.,(bullet ? 25. : 33.)/kLength);
        equator=bullet ? std::min(1.,6./kLength) : 0.;
    }
    double apply(double& u,double& v)const{
        if(!azimuth)return 1.;
        double t=1.-v;
        double q=BasalIncidence::invertMixture(t,azimuth,.55);
        v=1.-t;
        if(equator){
            const double mu=1.-2.*u;
            double x=std::abs(mu);
            q*=BasalIncidence::invertMixture(x,equator,.07);
            u=(1.-std::copysign(x,mu))*.5;
        }
        return 1./q;
    }
};
