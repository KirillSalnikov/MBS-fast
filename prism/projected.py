"""Checked overlays for coherent projected CUDA transport in the pinned FEM tree."""
from pathlib import Path
from overlay import replace


def pack(data):
    # The guide and the guide index must use exactly the same predicate.
    data = replace(data, 'template <bool projected> struct Pack {', '''
__device__ __forceinline__ bool inBeamGuide(const Packed& p) {
    return !(p.j[2].w < 3.e-6f);
}
template <bool projected> struct Pack {''')
    data = replace(data, '''    double kH;
    EHD void operator()(int i) const {
#ifdef __CUDA_ARCH__
        const Source& w = source[i];''', '''    double kH;
    const Light* lights = nullptr;
    __device__ __forceinline__ void fill(const Source& w, Packed& p, double signedArea) const {''')
    data = replace(data, '        Packed& p = out[i];\n', '')
    data = replace(data, 'p.d = vec4(d, signed_area(m));', 'p.d = vec4(d, signedArea);')
    data = replace(data, '            p.j[2] = make_float4(kH * kH * area, 0.f, 0.f, power);',
                   '''            p.j[2] = make_float4(kH * kH * area, 0.f, 0.f, power);
            // The projections depend on the incidence and the outgoing ray,
            // never on the detector. Keep the original double dot products
            // and the original float carrier. k[2] is free on this path only.
            if (lights && inBeamGuide(p)) {
                const auto& l = lights[mode[w.index].panel / model->count];
                const auto v = p.d;
                float px = l.axes.p.x * v.x + l.axes.p.y * v.y + l.axes.p.z * v.z;
                float py = l.axes.s.x * v.x + l.axes.s.y * v.y + l.axes.s.z * v.z;
                float ct = l.d.x * v.x + l.d.y * v.y + l.d.z * v.z;
                p.k[2] = make_float4(px, py, ct, sqrtf(px * px + py * py));
                if (model->apertureGuide) {
                    // j[0].w and j[2].yz are unused by the projected field.
                    const auto g = ApertureGuide::make(m, f.u, f.v, d, l.d, kH);
                    p.j[2].y = g.azimuth;
                    p.j[2].z = g.polar;
                    p.j[0].w = g.slope;
                }
            }''')
    return replace(data, '''m.v[t].y - m.v[0].y);
#else''', '''m.v[t].y - m.v[0].y);
    }
    EHD void operator()(int i) const {
#ifdef __CUDA_ARCH__
        const auto& w = source[i];
        fill(w, out[i], signed_area(mode[w.index].support));
#else''')


def sources(data):
    # The two paths share screen addressing, orientation, shadow sign and
    # area. The projected pack reads the two Jones rows directly from Mode.
    data = replace(data, '''    int screenAt, screenCount;
    EHD void operator()(int i) const {''', '''    int screenAt, screenCount;
    EHD Source aperture(int i, int face, bool screen, double area) const {
        const auto& f = model->facet(face);
        const auto& w = mode[i].wave;
        bool shadow = screen || (shadowPrefix ? i < shadowPrefix : i >= projectedCount);
        double jac = f.jacobian() * (area < 0. ? -1. : 1.);
        if (shadow) jac *= -fabs(dot(w.d, f.n));
        return Source{{}, w.d, w.delay, jac, face, i, shadow};
    }
    template <bool direct, class Writer>
    EHD void emit(int i, [[maybe_unused]] const Writer& writer) const {''')
    data = replace(data, '''        if (!projectedCount && !shadowPrefix && !screen) {''',
                   '''        if constexpr (!direct) if (!projectedCount && !shadowPrefix && !screen) {''')
    data = replace(data, '''        const auto& f = model->facet(face);
        bool shadow = screen || (shadowPrefix ? i < shadowPrefix : i >= projectedCount);
        double jac = f.jacobian() * (signed_area(m.support) < 0. ? -1. : 1.);
        if (shadow) jac *= -fabs(dot(w.d, f.n));
        Source a{{}, w.d, w.delay, jac, face, i, shadow};
        a.current.add(shadow ? w.d : f.n, w.d, 1., w.value);
        dst[j] = a;''', '''        const double area = signed_area(m.support);
        Source a = aperture(i, face, screen, area);
        if constexpr (direct) {
#ifdef __CUDA_ARCH__
            writer.fill(a, writer.out[j], area);
#endif
        } else {
            a.current.add(a.shadow ? w.d : model->facet(face).n, w.d, 1., w.value);
            dst[j] = a;
        }
    }
    EHD void operator()(int i) const {
        emit<false>(i, *this);''')
    data = replace(data, 'struct FarField {', '''#ifdef __CUDACC__
struct PackExit {
    PrepareSources rows;
    Pack<true> pack;
    EHD void operator()(int i) const { rows.emit<true>(i, pack); }
};
#endif
struct FarField {''')
    data = replace(data, '    double packedK = 0.;','''    double packedK = 0.;
    const Light* lights = nullptr;''')
    data = replace(data, 'int screenCount = 0, int beginExit = 0)',
                   'int screenCount = 0, int beginExit = 0, [[maybe_unused]] double packedWave = 0.)')
    data = replace(data, '        apertures = shadowCount > 0 || beginExit>0;',
                   '        lights = sun;\n        apertures = shadowCount > 0 || beginExit>0;')
    data = replace(data, '''        src.resize(begin.back());
        cursor.set(begin.data());
        d.run(n, PrepareSources{shape, rows, cursor.p, src.p, (shadowCount || beginExit) ? physical : 0,
                                projectedPrefix ? shadowCount : 0, physical, screenCount});''',
                   '''        cursor.set(begin.data());
        PrepareSources input{shape, rows, cursor.p, nullptr, (shadowCount || beginExit) ? physical : 0,
                             projectedPrefix ? shadowCount : 0, physical, screenCount};
#ifdef __CUDACC__
        if (!d.cpu && apertures && projectedPrefix && packedWave > 0.) {
            // Fixed wavelength. Bypass the four complex current vectors,
            // a global store and a global load per outgoing patch.
            pack.resize(begin.back());
            packedK = packedWave;
            d.run(n, PackExit{input, {shape, rows, nullptr, pack.p, packedWave, lights}});
        } else
#endif
        {
            src.resize(begin.back());
            input.dst = src.p;
            d.run(n, input);
        }''')
    data = replace(data, '        if (packedK != kH) {', '''        if (packedK != kH) {
            if (!src.p) throw std::logic_error("fixed wavelength required for direct exits");''')
    data = replace(data, 'Pack<true>{shape, rows, src.p, pack.p, kH}',
                   'Pack<true>{shape, rows, src.p, pack.p, kH, lights}')
    for launch in ('d.run(tiles.size*stride,Radiation{', 'd.run(tiles.size * stride,\n              Radiation{'):
        data = replace(data, launch, 'if (!src.p) throw std::logic_error("missing reference sources");\n        ' + launch)
    return data


def projected(n, data):
    if n == 'src/model.hpp':
        data = replace(data, '    bool mixedTrace = false;',
                       '    bool mixedTrace = false;\n    bool apertureGuide = false;')
        data = replace(data, '    const BulletLink* bullet = nullptr;',
                       '    const BulletLink* bullet = nullptr;\n    const BulletLink* convexCharts = nullptr;')
        return replace(data, '        bullet = nullptr;', '        bullet = nullptr;\n        convexCharts = nullptr;')
    if n == 'src/mask.hpp':
        moments = Path(__file__).with_name('ApertureGuide.h').read_text(encoding='utf-8')
        return replace(data, '} // namespace eik', moments + '} // namespace eik')
    if n == 'src/prism.cuh':
        cursor = Path(__file__).with_name('PanelCursor.h').read_text(encoding='utf-8')
        walk = 'template <bool imported> struct WalkPrism {'
        data = replace(data, walk, cursor + '\n' + walk)
        data = replace(data, '''        for (int k = 0; k < (imported ? count : 4); ++k) {
            int face = k;
            if constexpr (!imported) face = prismTarget(model, from, next.d, k);
            if (face == from) continue;
            const auto& g = imported ? model->panels[face] : model->f[face];
            if constexpr (imported) {
                if (!intersects(g, next.d, true, bound)) continue;
            } else if (dot(g.n, next.d) <= 1.e-12)
                continue;''',
                       '''        PanelCursor cursor;
        for (int k = 0; ; ++k) {
            int face;
            if constexpr (imported) {
                // Only the consumer mixed path enables the chart table.
                face = cursor.next(model->panels, count, from, next.d, bound, model->convexCharts != nullptr);
                if (face < 0) break;
            } else {
                if (k == 4) break;
                face = prismTarget(model, from, next.d, k);
                if (face == from || dot(model->f[face].n, next.d) <= 1.e-12) continue;
            }
            const auto& g = imported ? model->panels[face] : model->f[face];''')
        # A table of the constant affine terms replaces the same face-pair
        # dot products at each bounce. Near grazing keep the direct formula.
        data = replace(data, '''EHD bool prismExit(const Face& f, const Face& g, Vec d, const Mask& input, Mask& m) {
    Projection h(f, g, d, dot(g.n, d));''',
                       'EHD bool prismExit(const Projection& h, const Face& g, const Mask& input, Mask& m) {')
        data = replace(data, '// Select the same pilot paths',
                       '''EHD bool prismExit(const Face& f, const Face& g, Vec d, const Mask& input, Mask& m) {
    return prismExit(Projection(f, g, d, dot(g.n, d)), g, input, m);
}
// Select the same pilot paths''')
        return replace(data, '''            if constexpr (imported) {
                target.copy_active(m);
                push(f, g, next.d, dot(g.n, next.d), target, model->rims);
            } else
                complete = prismExit(f, g, next.d, m, target);''',
                       '''            const double dn = dot(g.n, next.d);
            const auto links = model->convexCharts;
            // A rounded projection can perturb the central moments of a
            // thin patch and hence the selected azimuth. Apply the same
            // reference projection to every ancestor of a guide patch.
            const bool momentPath = imported && guided && model->apertureGuide;
            Projection h = links && !momentPath && dn > 1.e-7
                ? Projection(links[from * count + face], g, next.d, dn)
                : Projection(f, g, next.d, dn);
            if constexpr (imported) {
                target.copy_active(m);
                projectMask(h, g, target, model->rims);
            } else
                complete = prismExit(h, g, m, target);''')
    if n == 'src/device.hpp':
        return replace(data, '    bool batchGuides = false;', '''    bool batchGuides = false;
    bool directExits = false;''')
    if n == 'src/mixed.cuh':
        return pack(data)
    if n == 'src/far_field.cuh':
        return sources(data)
    if n == 'src/multilevel.hpp':
        data = replace(data, '            std::unique_ptr<FarField> tail;', '''            const double packedWave = d.directExits && c.mixed ? kH : 0.;
            std::unique_ptr<FarField> tail;''')
        data = replace(data, '0.,true,sun.p,0,prefix));', '0.,true,sun.p,0,prefix,packedWave));')
        return replace(data, 'sun.p, int(c.mesh.screen.size()));',
                       'sun.p, int(c.mesh.screen.size()), 0, packedWave);')
    if n == 'src/beams.hpp':
        # Preserve the unit-length centers at the poles of a very narrow
        # Cauchy density. Normalizing the centers in float loses resolution.
        data = replace(data, '    int count;', '''    int count;
    double unit[limit];
    EHD void push(Lobe v) {
        unit[count] = 1. / sqrt(double(v.x) * v.x + double(v.y) * v.y);
        peak[count++] = v;
    }''')
        data = replace(data, '        double prob = 1.;', '        double prob = 1., norm = 1.;')
        data = replace(data, '                chosen = v;', '                chosen = v;\n                norm = unit[j];')
        data = replace(data, '        double norm = 1. / sqrt(double(chosen.x) * chosen.x + double(chosen.y) * chosen.y);\n', '')
        return replace(data, 'double f = 1. / sqrt(double(v.x) * v.x + double(v.y) * v.y);', 'double f = unit[j];')
    if n != 'src/average.cuh':
        return data
    data = replace(data, '        const auto& l = lights[u];\n', '')
    data = replace(data, '''            const auto d = b.d;
            float x = l.axes.p.x * d.x + l.axes.p.y * d.y + l.axes.p.z * d.z;
            float y = l.axes.s.x * d.x + l.axes.s.y * d.y + l.axes.s.z * d.z;
            float ct = l.d.x * d.x + l.d.y * d.y + l.d.z * d.z;
            float st = sqrtf(x * x + y * y);''', '''            const auto q = b.k[2];
            const float x = q.x, y = q.y, ct = q.z, st = q.w;''')
    data = replace(data, '''            float R = 0.18f * b.j[2].x;
            float t = 1.f + R * (h * h + z * z);
            float a = sqrtf(t / (t + 4.f * R * st * float(v.st)));''',
                   '''            float rt = 0.18f * b.j[2].x, rp = rt, delta = 0.f;
            const float chord2 = h * h + z * z;
            if (v.moments && b.j[2].y > 0.f) {
                const ApertureGuide g{b.j[2].y, b.j[2].z, b.j[0].w};
                delta = g.adjust(chord2, st * z - ct * h, float(v.st), rt, rp);
            }
            float t = 1.f + rp * chord2;
            float a = sqrtf(t / (t + 4.f * rt * st * float(v.st)));''')
    data = replace(data, '            BeamLobes::Lobe lobe{x / st, y / st, a, val};',
                   '''            BeamLobes::Lobe lobe{x / st, y / st, a, val};
            if (delta != 0.f) {
                float sn, cs;
                __sincosf(delta, &sn, &cs);
                lobe.x = (cs * x - sn * y) / st;
                lobe.y = (sn * x + cs * y) / st;
            }''')
    data = replace(data, '            if (a.w >= .003f) dst.peak[dst.count++] = a;',
                   '            if (a.w >= .003f) dst.push(a);')
    data = replace(data, '        const int bulk = (1 << 24) / count / nphi;', '''        if (beamMode && !far.lights) throw std::logic_error("missing incident lights");
        const int bulk = (1 << 24) / count / nphi;''')
    warp = Path(__file__).with_name('ProjectedWarp.cuh').read_text(encoding='utf-8')
    start = data.index(b'#pragma unroll\n    for (int di = 16;')
    end = data.index(b'\n}\ntemplate <bool mirror> struct ReduceMueller', start)
    return replace(data, data[start:end].decode(), warp.rstrip())
