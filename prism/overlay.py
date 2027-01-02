"""Small, checked FEM source overlay for MBS real-ray attenuation in convex columns."""
from pathlib import Path

def overlay(n,data):
    if n=='src/device.hpp':
        # A prospective allocation beyond the solver's own limit is
        # recoverable. A CUDA error or a failed host allocation is not.
        hints=Path(__file__).with_name('FrontCapacity.h').read_text(encoding='utf-8')
        data=replace(data,'struct Device {','''struct BatchBudget final : std::runtime_error {
    BatchBudget(): std::runtime_error("memory limit reached, reduce --batch or raise --trace-cutoff-jones") {}
};\n'''+hints+'''
struct Device {
    FrontCapacity fronts;
    int reflectionWindow = 1;
    bool parallelPole = false;
    long long poleTiles = 0;
    bool batchGuides = false;
    long long indexedGuides = 0, splitFields = 0;
    long long interiorOrders = 0, interiorReads = 0, interiorGrows = 0;''')
        return replace(data,'throw std::runtime_error("memory limit reached, reduce --batch or raise --trace-cutoff-jones");',
                       'throw BatchBudget();')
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
    if n=='src/cone.hpp':
        code=Path(__file__).with_name('PlateCone.h').read_text(encoding='utf-8')
        data=replace(data,'struct ConeDensity {',code+'\nstruct ConeDensity {\n    PlateCone basal;')
        data=replace(data,'            x = t / flat;','            x = basal.draw(t / flat);')
        return replace(data,'double qx = raw + lens * g, qw = cross * (.55 + .45 * g);',
                       '''double qx = raw + lens * g, qw = cross * (.55 + .45 * g);
        qx += basal.correction(x, flat);''')
    if n=='src/lattice.hpp':
        code=Path(__file__).with_name('BasalIncidence.h').read_text(encoding='utf-8')
        data=replace(data,'class Lattice {',code+'\nclass Lattice {\n    BasalIncidence basal;\n    SideIncidence side;\n    bool plateCone = false;')
        data=replace(data,'    void focusPlanes(double ka)',
                     '''    void focusSides(double kLength) { side.enable(kLength,domain.cosineRange==2.); }
    void focusPlanes(double ka)''')
        data=replace(data,'        if (planes.width > 0.)',
                     '''        if (side.azimuth) weight=side.apply(u,v);
        else if (planes.width > 0.)''')
        data=replace(data,'        cone.setup(kH, diameter, index, theta);',
                     '''        cone.setup(kH, diameter, index, theta);
        if (plateCone && cone.n) cone.basal.enable(cone.kd);''')
        data=replace(data,'    void focusBackscatter(double kH, double diameter) {',
                     '''    void focusPlateCone() { plateCone = true; }
    void focusBase(double kd) { basal.enable(kd); }
    void focusBackscatter(double kH, double diameter) {''')
        data=replace(data,'            double px = x.invert(u, .055, 0., 0.);',
                     '''            const double normal = basal.invert(u);
            double px = x.invert(u, .055, 0., 0.);''')
        return replace(data,'''            weight = 1. / (px * py);
        } else if (focused) {''','''            weight = 1. / (px * py * normal);
        } else if (focused) {''')
    if n=='src/checkpoint.hpp':
        data=replace(data,'    if (c.beamFocus) s << "-b1";',
                     '''    if (c.beamFocus) s << "-b1-" << c.beamDepth << '-' << c.beamFirst << '-' << c.beamLast;
    if (c.beamFocus && c.beamScreen != 8.e-4) s << "-guide-" << c.beamScreen;
    if (c.sideStart<=180.) s << "-side1-" << c.sideStart;''')
    if n=='src/multilevel.hpp':
        # A given theta must see the same shifted samples on every level
        # and after any refinement. Partition only when crossing a bound.
        data=replace(data,'        const auto z = row.term(level);',
                     '''        return variationTerm(row.term(level),e);
    }
    double variationTerm(const Replicas& z, const Precision& e) const {''')
        data=replace(data,'        Lattice rule = lattice;',
                     '''        Lattice rule = lattice;
        if (c.theta[ids.front()]>=c.sideStart) rule.focusSides(kH);''')
        data=replace(data,'            if (c.coneFocus && c.theta[active.front()] < ConeDensity::angle &&',
                     '''            if (c.theta[active.front()] < c.sideStart && c.theta[active.back()] >= c.sideStart) {
                auto split = std::lower_bound(active.begin(),active.end(),c.sideStart,
                                              [&](int i,double angle){return c.theta[i]<angle;});
                extend(id, first, end, std::vector<int>(split, active.end()), joint);
                active.erase(split, active.end());
            }
            if (c.coneFocus && c.theta[active.front()] < ConeDensity::angle &&''')
        data=replace(data,'#include <chrono>','#include <chrono>\n#include <functional>')
        # The generic nonconvex host tracer has no affine absorption term.
        # The convex panel transport supports both CPU and CUDA.
        data=replace(data,'if (c.mesh.convex && c.projected && !d.cpu)',
                     'if (c.mesh.convex && c.projected)')
        # No accumulator is touched during transport or preparation. A
        # smaller chunk must start at the very same absolute incidence.
        data=replace(data,'    void integrateBatches(const Lattice& rule,', '''    std::function<void(int,int,int,int,int,bool)> onIncidences;
    bool adaptiveBatches = false;
    int (*deepPacketLimit)(int,double) = nullptr;
    int plateLimits[4][3] = {};
    int plateSector[4] = {-1,-1,-1,-1};
    bool selectPlateSector(int id, int sector) {
        int& active = plateSector[id];
        if (!plateLimits[id][sector]) return false;
        if (active != sector) {
            if (active >= 0) plateLimits[id][active] = levels[id].batch;
            levels[id].batch = plateLimits[id][sector];
            active = sector;
        }
        return true;
    }
    int reductions[4] = {};
    bool shrinkBatch(int id, int count) {
        if (!adaptiveBatches || d.cpu || count <= 1) return false;
        // Retaining a large output buffer from the preceding level can
        // prevent the next wavefront from fitting even at a smaller size.
        data.release();
        levels[id].batch = count / 2;
        ++reductions[id];
        return true;
    }
    void integrateBatches(const Lattice& rule,''')
        data=replace(data,'''        for (int begin = first * shifts; begin < end * shifts; begin += level.batch) {
            auto start = Clock::now();
            const int count = std::min(level.batch, end * shifts - begin);''',
            '''        const int cap = id >= 2 && deepPacketLimit
            ? deepPacketLimit(int(ids.size()), c.theta[ids.front()]) : level.batch;
        for (int begin = first * shifts; begin < end * shifts;) {
            const int count = std::min(std::min(level.batch, cap), end * shifts - begin);
            bool reducing = false;
            auto start = Clock::now();
            try {''')
        data=replace(data,'            accumulate(stats, block, fine);','')
        data=replace(data,'                avg.integrate(far, sun.p, rot, views,',
                     '''                reducing = true;
                avg.integrate(far, sun.p, rot, views,''')
        return replace(data,'''            times.diffraction += ms(start);
        }
    }
    void extend(''', '''            times.diffraction += ms(start);
            accumulate(stats, block, fine);
            } catch (const BatchBudget&) {
                if (reducing || !shrinkBatch(id, count)) throw;
                continue;
            }
            begin += count;
            // Only completed batches advance the cursor. A cancelled
            // extension unwinds before extend() appends any replica sums.
            if (onIncidences)
                onIncidences(id, int(ids.size()), first*shifts, begin, end*shifts, earlier!=nullptr);
        }
    }
    void extend(''')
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
    header=Path(__file__).with_name('ReflectionWindow.h').read_text(encoding='utf-8')
    key='template <bool imported = false>\ninline int prism('
    start=data.index(key.encode())
    end=data.index(b') {', start)+3
    signature=data[start:end].decode()
    data=replace(data,key,header+'\n'+key.replace('prism(', 'prismPass(FrontSizes& sizes, '))
    data=replace(data,'Buffer<Mode> left(d, 64 * batch), right(d, 64 * batch);',
                      'Buffer<Mode> left(d, sizes.left), right(d, sizes.right);')
    data=replace(data,'} // namespace eik',signature+'''
    const Transport original = t;
    return d.fronts.trace(depth, batch, (d.budget - d.reserved) / sizeof(Mode),
        [&](FrontSizes& sizes) {
            return prismPass<imported>(sizes, d, s, lights, batch, depth, tau, rows, t,
                                       minFlux, minAperture, nfaces, guide, cycles);
        },
        [&] { t = original; rows.release(); });
}
} // namespace eik''')
    key='    for (int level = 0; count; level++) {'
    data=replace(data,key,key+'''
#ifdef __CUDACC__
        if (!d.cpu && level == 1 && depth >= 6 && step == 0 && d.reflectionWindow > 1) {
            const int result = interiorWindows<imported>(d, s, threshold.p, depth, tau, minFlux, minAperture,
                                                        guide, front, next, rows, t, count, available);
            sizes = {left.size, right.size};
            return result;
        }
#endif''')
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
