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
    double invert(double& u)const{
        if(h==0.)return 1.;
        constexpr double p=fraction;
        const double b=h+p-u, root=sqrt(b*b+4.*(1.-p)*u*h);
        u=b>=0.?2.*u*h/(b+root):(root-b)/(2.*(1.-p));
        return 1.-p+p*h*(1.+h)/((h+u)*(h+u));
    }
};
