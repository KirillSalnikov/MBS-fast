"""Share the early-beam azimuth mixture across paired CUDA transport depths."""
from overlay import replace


def guided(n, data):
    if n == 'src/cli.hpp':
        return replace(data, '    bool three = false, mbsLattice',
                       '    double beamFirst = 0., beamLast = 180.;\n'
                       '    bool three = false, mbsLattice')
    if n == 'src/multilevel.hpp':
        data = replace(data, '            views.back().cv = mirror(id, ids[j], active);',
                       '''            views.back().guide = c.theta[ids[j]] >= c.beamFirst &&
                                 c.theta[ids[j]] <= c.beamLast;
            views.back().cv = mirror(id, ids[j], active);''')
        # A mixed prism tile still traces each incident direction only once.
        # Each detector retains its original index within the full stride nt,
        # so each warp adds to exactly one physical row in each replica.
        data = replace(data, '#endif\n        // Replica is the fastest index,',
                       '''        std::vector<View> guidedViews;
        if (c.prismFocus && c.beamFocus && !d.cpu) {
            auto cut = std::stable_partition(views.begin(), views.end(),
                                             [](const View& v) { return !v.guide; });
            guidedViews.assign(cut, views.end());
            views.erase(cut, views.end());
        }
#endif
        // Replica is the fastest index,''')
        data = replace(data,
                       '''                avg.integrate(far, sun.p, rot, views, nt, kH, units, c.mixed, earlier?earlier->p:sums.p,
                              azimuth,c.domain.mirror,c.beamFocus,tail.get(),earlier?sums.p:nullptr);''',
                       '''                auto observe = [&](const std::vector<View>& rows, AzimuthProposal p, bool guided) {
                    if (!rows.empty())
                        avg.integrate(far, sun.p, rot, rows, nt, kH, units, c.mixed,
                                      earlier ? earlier->p : sums.p, p, c.domain.mirror,
                                      guided, tail.get(), earlier ? sums.p : nullptr);
                };
                observe(views, azimuth, c.beamFocus && !c.prismFocus);
                observe(guidedViews, AzimuthProposal{}, true);''')
        # The guide is complete at order four. A shallower prefix cannot
        # serve as a proposal for the unscreened reference.
        return replace(data, 'c.mesh.convex && c.projected)) || c.beamFocus ||',
                       'c.mesh.convex && c.projected)) ||\n'
                       '                (c.beamFocus && levels[2].depth < pilot(c).depth) ||')
    if n != 'src/average.cuh':
        return data
    data = replace(data, '    MirrorControl cv{};', '    bool guide = false;\n    MirrorControl cv{};')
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
    data = replace(data, '            const View* v = angles.p + offset;',
                   '''            const View* v = angles.p + offset;
            if (guided)
                d.run(nt * count, BuildBeams{far.pack.p, offsets.p, v, poses.p, sun, nt, lobes.p});''')
    return replace(data, 'distributions.p, p, nphi, mixed});',
                   'distributions.p, p, nphi, mixed, lobes.p});')
