// Included in the verified FEM overlay, inside eik. A dimensionless table
// is shared by all scattering angles on a roll-independent mirror chart.
// This is a control on the intensity. It never replaces a physical aperture.
struct FacetPower {
    static constexpr int intervals=256;
    static constexpr int pitch=intervals+1;
    static constexpr int length=pitch*pitch;
    static constexpr double extent=4.*pi;
    static constexpr double step=2.*extent/intervals;
    struct Point { double x,y; };
    // Normalised squared Fourier transform of a planar polygon, evaluated
    // by the divergence theorem. The origin may be changed without affecting
    // power. Use a local origin and a nonzero frequency grid for stability.
    static double power(const std::vector<Point>& vertex,double area,double x,double y){
        const double r=x*x+y*y;
        if(!r)return 1.;
        double re=0.,im=0.;
        auto a=vertex.back();
        for(const auto b:vertex){
            const double du=b.x-a.x,dv=b.y-a.y;
            const double phase=.5*(x*(a.x+b.x)+y*(a.y+b.y));
            const double w=(x*dv-y*du)*specSinc(.5*(x*du+y*dv));
            re+=w*std::cos(phase);
            im+=w*std::sin(phase);
            a=b;
        }
        return (re*re+im*im)/((r*area)*(r*area));
    }
    // The exact Haar mean below uses *stored* nodal values, including the
    // rounding to float. For q uniform, x=sx*(q.u), y=sy*(q.v) and g=q.n>0,
    // g dOmega=dx dy/(sx sy). Integrating the four linear basis functions
    // on every rectangular cell gives the tensor trapezoid weights exactly.
    static double build(const std::vector<Point>& vertex,float* table){
        if(vertex.size()<3)return 0.;
        double area=0.;
        auto a=vertex.back();
        for(const auto b:vertex){area+=a.x*b.y-a.y*b.x;a=b;}
        area*=.5;
        if(!std::isfinite(area) || std::abs(area)<1.e-14)return 0.;
        double norm=0.;
        for(int p=0;p<length;++p){
            int i=p%pitch,j=p/pitch;
            if(p<=length/2){
                double v=power(vertex,area,(i-intervals/2)*step,(j-intervals/2)*step);
                if(!std::isfinite(v) || v>1.+1.e-7)return 0.;
                table[p]=static_cast<float>(v);
            }else table[p]=table[length-1-p];
            norm+=double(table[p])*(i==0||i==intervals?.5:1.)*(j==0||j==intervals?.5:1.);
        }
        return norm*step*step;
    }
    // Caller bounds both coordinates by extent. Clamp indices also at the
    // outer endpoints since a number just below extent can round up.
    EHD static double interpolate(const float* table,double x,double y) {
        double u=fmin(double(intervals),fmax(0.,x/step+.5*intervals));
        double v=fmin(double(intervals),fmax(0.,y/step+.5*intervals));
        int i=int(u),j=int(v);
        if(i==intervals)--i;
        if(j==intervals)--j;
        u-=i;v-=j;
        const float* t=table+i+pitch*j;
        return (1.-v)*((1.-u)*double(t[0])+u*double(t[1]))+
                     v*((1.-u)*double(t[pitch])+u*double(t[pitch+1]));
    }
};
