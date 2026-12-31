"""Small, checked FEM source overlay for MBS real-ray attenuation in convex columns."""
from pathlib import Path

def overlay(n,data):
    if n=='src/mask.hpp':
        return replace(data,'    static constexpr int limit = 16;', '''#ifdef MBS_WIDE_PATCH
    static constexpr int limit = 48;
#elif defined(MBS_TEST_SMALL_PATCH)
    static constexpr int limit = 11;
#else
    static constexpr int limit = 16;
#endif''')
    if n=='src/cli.hpp':
        data=replace(data,'explicit Config(int argc, char** argv) {',
            'explicit Config(int argc, char** argv, const Mesh* supplied=nullptr) {')
        return replace(data,'mesh = rosette ? Mesh::rosette(', 'mesh = supplied ? *supplied : rosette ? Mesh::rosette(')
    if n=='src/mesh.hpp':
        data=replace(data,'double length = 0., req = 0.;','double span = 0., length = 0., req = 0.;')
        data=replace(data,'        m.normalize();',"""        m.normalize();
        // Mesh vertices now have units of the longest axis-aligned span.
        if (m.vertices.size() <= 2048) {
            for (auto v: m.vertices) for (auto w: m.vertices)
                m.span = std::max(m.span,norm2(v-w));
            m.span=std::sqrt(m.span);
        }""")
        return replace(data,'    static Mesh load(const std::filesystem::path& path,',"""    static Mesh iceFaces(const std::vector<std::vector<Vec>>& faces) {
        Mesh m;
        for(const auto& points : faces){
            Polygon p;
            for(Vec v : points){
                p.push_back(int(m.vertices.size()));
                m.vertices.push_back(v);
            }
            m.polygons.push_back(std::move(p));
        }
        return finish(std::move(m),false,true);
    }
    static Mesh load(const std::filesystem::path& path,""")
    if n=='src/multilevel.hpp':
        # The generic nonconvex host tracer has no affine absorption term.
        # The convex panel transport supports both CPU and CUDA.
        return replace(data,'if (c.mesh.convex && c.projected && !d.cpu)',
                       'if (c.mesh.convex && c.projected)')
    if n=='src/model.hpp':
        data=replace(data,'diameter <= 4. && mu >= 0.', 'diameter <= (mu == 0. ? 24. : 4.) && mu >= 0.')
        data=replace(data,'0.05 <= D/H <= 4,', '0.05 <= D/H <= 24 (solid) or 4 (hollow),')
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
    data=replace(data,'namespace eik {','''namespace eik {
#include "mbs_loss.hpp"
struct PatchOverflow final : std::runtime_error {
    int order;
    explicit PatchOverflow(int at):std::runtime_error(
        "facet patch exceeds " + std::to_string(Mask::limit) +
        " vertices at order " + std::to_string(at)),order(at){}
};''')
    data=replace(data,'            check_front(r.footprint.regions, r.footprint.overflow);',
        '''            if (r.footprint.overflow || r.visible.overflow) throw PatchOverflow(level);
            check_front(r.footprint.regions, r.footprint.overflow);''')
    data=replace(data,'        int n = split(f, w.d, model->n, b, {0}, model->mixedTrace);\n        if (direct)', '''        const bool loss = model->kappa > 0.;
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
