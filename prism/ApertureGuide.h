// Included in the private mask.hpp after Mask. Dimensionless tangent-plane
// second moments of the exit aperture, for the azimuth proposal only.
// Zero width is the sentinel for the area-only law.
struct ApertureGuide {
    float azimuth=0.f, polar=0.f, slope=0.f;

    // Project the patch onto the two directions of change of the detector.
    // Use a fan about one vertex. The common area factor cancels even for
    // clockwise masks. Local coordinates avoid subtracting the absolute
    // center of a small patch from its uncentered second moment.
    EHD static ApertureGuide moments(const Mask& m, float tu, float tv, float pu, float pv) {
        if (m.n<3 || m.n>Mask::limit) return {};
        float area=0.f, x=0.f, y=0.f, xx=0.f, yy=0.f, xy=0.f;
        const UV o=m.v[0];
        float a=float(m.v[1].x-o.x), b=float(m.v[1].y-o.y);
        float s=a*tu+b*tv, t=a*pu+b*pv;
        for(int i=2;i<m.n;++i) {
            const float c=float(m.v[i].x-o.x), d=float(m.v[i].y-o.y);
            const float u=c*tu+d*tv, v=c*pu+d*pv;
            const float w=a*d-b*c;
            area+=w;
            x+=w*(s+u);
            y+=w*(t+v);
            xx+=w*(s*s+u*u+s*u);
            yy+=w*(t*t+v*v+t*v);
            xy+=w*((s+u)*(t+v)+s*t+u*v);
            a=c; b=d; s=u; t=v;
        }
        if(!(fabsf(area)>1.e-24f)) return {};
        const float k=1.f/(12.f*area);
        x*=4.f*k;
        y*=4.f*k;
        xx=xx*(2.f*k)-x*x;
        yy=yy*(2.f*k)-y*y;
        xy=xy*k-x*y;
        if(!(xx>1.e-12f && yy>1.e-12f && xx<1.e20f && yy<1.e20f)) return {};
        const float slope=xy/xx;
        const float residual=yy-slope*xy;
        // An almost edge-on image can have an unresolved minor axis.
        if(!(residual>1.e-5f*yy && residual<=yy*1.00001f)) return {};
        return {xx,residual,slope};
    }

    EHD static ApertureGuide make(const Mask& m, Vec u, Vec v, Vec carrier, Vec sun, double kH) {
        const Vec a=cross(sun,carrier);
        if(!(norm2(a)>1.e-10)) return {};
        const Vec e=a*(kH/sqrt(norm2(a))), p=cross(e,carrier);
        return moments(m,float(dot(e,u)),float(dot(e,v)),float(dot(p,u)),float(dot(p,v)));
    }

    // Completing the square rotates the conditional maximum by
    // -slope*sin(theta-theta_beam)/sin(theta). Blend into the area law
    // outside the central lobe, where the linearization is unreliable.
    EHD float adjust(float chord2, float tangent, float sinTheta,
                     float& az, float& pol) const {
        const float shift=tangent*slope/fmaxf(1.e-4f,sinTheta);
        const float blend=fminf(1.f,.12f/fmaxf(1.e-5f,fabsf(shift))) *
                          fminf(1.f,.015f/fmaxf(1.e-9f,chord2));
        // For a square of side L the variance is L^2/12. The factor 2.2
        // approximately preserves the calibrated width 0.18 * L^2.
        az=(1.f-blend)*az+blend*(2.2f*azimuth);
        pol=(1.f-blend)*pol+blend*(2.2f*polar);
        return blend*shift;
    }
};
