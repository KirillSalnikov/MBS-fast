"""Share the early-beam azimuth mixture across paired CUDA transport depths."""
from pathlib import Path
from overlay import replace


def group_guides(n, data):
    if n != 'src/average.cuh':
        return data
    # Apply this after projected() has added the aperture moments. Only
    # the proposal may use the common angle. The detector and analytical
    # pair integral retain the requested angle.
    first = data.index(b'struct BuildBeams {')
    builder = data[first:data.index(b'\n};', first)].decode('utf-8')
    if not all(token in builder for token in ('v.ct', 'v.st')):
        raise ValueError('FEM structure changed in the beam proposal')
    return replace(data, builder, builder.replace('v.st', 'v.proposalSt').replace('v.ct', 'v.proposalCt'))


def guided(n, data):
    if n == 'src/cli.hpp':
        return replace(data, '    bool three = false, mbsLattice',
                       '    double beamFirst = 0., beamLast = 180.;\n'
                       '    std::vector<double> beamCenters;\n'
                       '    double sideStart = 181., apertureLast = -1.;\n'
                       '    double beamScreen = 8.e-4;\n'
                       '    int beamDepth = 4;\n'
                       '    bool three = false, mbsLattice')
    if n == 'src/multilevel.hpp':
        # The same guide must be present in every coupled level. Its
        # thresholds must be at least as strict as each screening level.
        data = replace(data, 'std::min(c.lowDepth, 4)', 'std::min(c.lowDepth, c.beamDepth)')
        for field in ('minFlux', 'minAperture'):
            data = replace(data, 'std::max({8.e-4, c.' + field, 'std::max({c.beamScreen, c.' + field)
        data = replace(data, '            views.back().cv = mirror(id, ids[j], active);',
                       '''            views.back().guide = c.theta[ids[j]] >= c.beamFirst &&
                                 c.theta[ids[j]] <= c.beamLast;
            views.back().moments = c.theta[ids[j]] <= c.apertureLast;
            if (!c.beamCenters.empty() && c.beamCenters.at(ids[j]) >= 0.) {
                const double angle = c.beamCenters.at(ids[j]) * pi / 180.;
                // The center changes the importance density only. The
                // detector and analytic pair control keep the physical view.
                views.back().moments = views.back().moments && views.back().guide;
                views.back().guide = true;
                views.back().proposalCt = std::cos(angle);
                views.back().proposalSt = std::sin(angle);
            }
            views.back().cv = mirror(id, ids[j], active);''')
        # A mixed prism tile still traces each incident direction only once.
        # Each detector retains its original index within the full stride nt,
        # so each warp adds to exactly one physical row in each replica.
        data = replace(data, '#endif\n        // Replica is the fastest index,',
                       '''        const double firstAngle = c.theta[ids.front()];
        const bool plate = selectPlateSector(id, firstAngle == 180. ? 2 :
                                                  firstAngle >= ConeDensity::angle ? 1 : 0);
        std::vector<View> guidedViews;
        if (c.prismFocus && c.beamFocus && !d.cpu) {
            auto cut = std::stable_partition(views.begin(), views.end(),
                                             [](const View& v) { return !v.guide; });
            guidedViews.assign(cut, views.end());
            views.erase(cut, views.end());
        }
#endif
        // Replica is the fastest index,''')
        data = replace(data,
                       '''                reducing = true;
                avg.integrate(far, sun.p, rot, views, nt, kH, units, c.mixed, earlier?earlier->p:sums.p,
                              azimuth,c.domain.mirror,c.beamFocus,tail.get(),earlier?sums.p:nullptr);''',
                       '''                // On long plate fans the packed suffix can exceed the
                // budget after part of the detector tile was reduced. Stage
                // both sums together. A smaller retry then replays only the
                // current incidence batch and cannot add it twice.
                const bool stage = plate && count > 1;
                Buffer<Mueller> pending(d), prefix(d);
                auto writeTo = [&](Buffer<Mueller>& old, Buffer<Mueller>& temp) {
                    if (!stage) return old.p;
                    temp.resize(old.size);
                    CUDA_OK(cudaMemcpyAsync(temp.p, old.p, size_t(old.size) * sizeof(Mueller),
                                            cudaMemcpyDeviceToDevice, 0));
                    return temp.p;
                };
                Mueller* sum = writeTo(sums, pending);
                Mueller* shallow = earlier ? writeTo(*earlier, prefix) : nullptr;
                reducing = !stage;
                auto observe = [&](const std::vector<View>& rows, AzimuthProposal p, bool guided) {
                    if (!rows.empty())
                        avg.integrate(far, sun.p, rot, rows, nt, kH, units, c.mixed,
                                      earlier ? shallow : sum, p, c.domain.mirror,
                                      guided, tail.get(), earlier ? sum : nullptr);
                };
                observe(views, azimuth, c.beamFocus && !c.prismFocus);
                observe(guidedViews, AzimuthProposal{}, true);
                if (stage) {
                    std::swap(sums.p, pending.p);
                    if (earlier) std::swap(earlier->p, prefix.p);
                }''')
        # The guide is complete at the selected order. A shallower prefix cannot
        # serve as a proposal for the unscreened reference.
        return replace(data, 'c.mesh.convex && c.projected)) || c.beamFocus ||',
                       'c.mesh.convex && c.projected)) ||\n'
                       '                (c.beamFocus && levels[2].depth < pilot(c).depth) ||')
    if n != 'src/average.cuh':
        return data
    header = Path(__file__).with_name('GuideIndex.cuh').read_text(encoding='utf-8')
    data = replace(data, 'struct BuildBeams {', header + '\nstruct BuildBeams {')
    data = replace(data, '    BeamLobes* lobes;', '''    BeamLobes* lobes;
    const int *lengths = nullptr, *indices = nullptr;''')
    data = replace(data, '''        for (int j = offsets[u]; j < offsets[u + 1]; ++j) {
            const auto& b = p[j];
            if (b.j[2].w < 3.e-6f) continue;''',
                   '''        const int end = indices ? offsets[u] + lengths[u] : offsets[u + 1];
        for (int k = offsets[u]; k < end; ++k) {
            const auto& b = p[indices ? indices[k] : k];
            if (!indices && !inBeamGuide(b)) continue;''')
    data = replace(data, '    MirrorControl cv{};', '''    bool guide = false, moments = false;
    double proposalCt = ct, proposalSt = st;
    MirrorControl cv{};''')
    data = replace(data, '        dst.count = 0;', '''        dst.count = 0;
        dst.offset = 0.;
        if (!v.guide) return;''')
    # A row's proposal is fixed by its physical angle, never by the
    # composition of a batch. Skip building guides in a uniform-only pass.
    data = replace(data, '        const int bulk = (1 << 24) / count / nphi;',
                   '''        beamMode = beamMode && std::any_of(views.begin(), views.end(),
                                          [](const View& v) { return v.guide; });
        const int bulk = (1 << 24) / count / nphi;''')
    # In a split launch, both depths must use exactly the same sampled
    # direction and its full mixture density, even for long aperture lists.
    data = replace(data, '    int first, total;\n    bool fast;', '''    int first, total;
    bool fast;
    const BeamLobes* lobes = nullptr;''')
    data = replace(data, '        if (distributions) {', '''        if (lobes) {
            const auto& g = lobes[i / nphi];
            wt[i] = g.draw(g.offset + double(first + p) / total, c, s);
        } else if (distributions) {''')
    # The fused reduction keeps the entire mirror control live in each
    # diffraction thread. The tiled path has lower register pressure on
    # large fans. Keep fusion for small jobs and under memory pressure.
    data = replace(data, '        if (!deeper && mixed && far.apertures',
                   '''        const bool tiled = d.batchGuides && !deeper && nphi == 32 &&
                           maxPatches <= 256 && count >= 512 && views.size() >= 8 &&
                           far.begin.back() >= 32 * count &&
                           d.budget - d.reserved >= (size_t(512) << 20) +
                               size_t(far.begin.back() - far.pack.size) * sizeof(Packed);
        if (tiled) ++d.splitFields;
        if (!tiled && !deeper && mixed && far.apertures''')
    data = replace(data, '(maxPatches <= 256 || beamMode)', 'maxPatches <= 256')
    data = replace(data, '        Buffer<double> weights(d, prop.kH ? count * span * chunk : 0);',
                   '''        const bool guided = beamMode && nphi > 1;
        if (guided && (!mixed || !far.apertures || prop.kH))
            throw std::logic_error("incompatible guided azimuth distribution");
        Buffer<double> weights(d, (prop.kH || guided) ? count * span * chunk : 0);
        Buffer<BeamLobes> lobes(d, guided ? count * span : 0);
        Buffer<int> offsets(d, guided ? count + 1 : 0);
        if (guided) {
            far.preparePacked(kH);
            offsets.set(far.begin.data());
        }''')
    # The suffix is packed later. Leave its storage available even when
    # the guide and the unscreened reference share the same detector.
    data = replace(data, '        const double scale = kH * kH / (4. * pi) * units;\n        for (int offset',
                   '''        Buffer<int> lengths(d), indices(d);
        if (guided && d.batchGuides && maxPatches > 256 && far.tiles.size <= INT_MAX / 32) {
            const size_t tail = suffix ? size_t(suffix->begin.back() - suffix->pack.size) * sizeof(Packed) : 0;
            const size_t scratch = (size_t(count) + far.pack.size) * sizeof(int);
            if (d.budget - d.reserved >= scratch + tail) {
                lengths.resize(count);
                lengths.clear();
                indices.resize(far.pack.size);
                d.run(32 * far.tiles.size,
                      IndexBeamGuide{far.pack.p, far.tiles.p, offsets.p, lengths.p, indices.p});
                ++d.indexedGuides;
            }
        }
        const double scale = kH * kH / (4. * pi) * units;
        for (int offset''')
    data = replace(data, '            const View* v = angles.p + offset;',
                   '''            const View* v = angles.p + offset;
            if (guided)
                d.run(nt * count, BuildBeams{far.pack.p, offsets.p, v, poses.p, sun, nt, lobes.p,
                                             lengths.p, indices.p});''')
    return replace(data, 'distributions.p, p, nphi, mixed});',
                   'distributions.p, p, nphi, mixed, lobes.p});')
