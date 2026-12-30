"""Checked extension of FEM's prism batches. All changes are in the build tree."""
from overlay import replace


def paired(n,data):
    if n=='src/transport.cuh':
        return replace(data,'int depth = 0, resident = 0, parallel = 0, lastDirect = 0, fallbackBatches = 0;',
                       'int depth = 0, resident = 0, parallel = 0, lastDirect = 0, fallbackBatches = 0, prefixDepth = -1, prefixExits = 0;')
    if n=='src/prism.cuh':
        # The unfused walk appends all exits of one order before advancing
        # the front. The shadow is at the head of the first list, once.
        return replace(data,'        available += r.visible.regions;', '''        available += r.visible.regions;
        if (level == t.prefixDepth) t.prefixExits=available;''')
    if n=='src/far_field.cuh':
        # The suffix already consists of projected exits. Index zero in
        # this view is an ordinary field, never an illumination shadow.
        data=replace(data,'int screenCount = 0)','int screenCount = 0, int beginExit = 0)')
        data=replace(data,'        int physical = n;', '''        if (beginExit) {
            if (!projectedPrefix || shadowCount || screenCount || beginExit<0 || beginExit>data.size-n)
                throw std::logic_error("invalid projected depth suffix");
            rows=data.p+beginExit;
        }
        int physical = n;''')
        data=replace(data,'apertures = shadowCount > 0;', 'apertures = shadowCount > 0 || beginExit>0;')
        data=replace(data,'src.p, shadowCount ? physical : 0,','src.p, (shadowCount || beginExit) ? physical : 0,')
        # All suffix tiles must add to the preexisting Jones buffer.
        data=replace(data,'i, n <= span});','i, !beginExit && n <= span});')
        data=replace(data,'    void launch(int width, double kH, bool mixed) {','''    void appendTo(FarField& prior,int width,double kH,bool mixed) {
        const int stride=(width+31)/32*32;
        if(!stride || !tiles.size || tiles.size>INT_MAX/stride)
            throw std::runtime_error("invalid depth suffix grid");
#ifdef __CUDACC__
        if(mixed) {
            preparePacked(kH);
            d.run(tiles.size*stride,Mixed<true>{pack.p,tiles.p,prior.det.p,prior.result.p,width,stride});
            return;
        }
#else
        (void)mixed;
#endif
        d.run(tiles.size*stride,Radiation{shape,rows,src.p,tiles.p,prior.det.p,prior.result.p,width,stride,kH});
    }
    void launch(int width, double kH, bool mixed) {''')
        return data
    if n=='src/average.cuh':
        data=replace(data,'bool mirror = true, bool beamMode = false) const {',
                     'bool mirror = true, bool beamMode = false, FarField* suffix=nullptr, Mueller* deeper=nullptr) const {')
        data=replace(data,'if (mixed && far.apertures &&','if (!deeper && mixed && far.apertures &&')
        data=replace(data,'(INT_MAX / far.tiles.size / 32)', '(INT_MAX / (suffix ? std::max(far.tiles.size,suffix->tiles.size) : far.tiles.size) / 32)')
        i=data.index(b'                far.launch(w, kH, mixed);')+len(b'                far.launch(w, kH, mixed);')
        j=data.index(b'\n            }',i)
        block=data[i:j].decode()
        if block.count('ReduceMueller<')!=2 or block.count('out, np')!=2:raise ValueError(n)
        # Reduce the lower depth before the suffix kernel is enqueued on
        # the very same stream. Never sum two Mueller intensities here.
        data=replace(data,block,'''
                auto reduceDepth=[&](Mueller* output) {'''+
            '\n'.join('    '+line if line else '' for line in block.replace('out, np','output, np').split('\n'))+'''
                };
                reduceDepth(out);
                if(deeper){
                    if(suffix) suffix->appendTo(far,w,kH,mixed);
                    reduceDepth(deeper);
                }''')
        return data
    if n!='src/multilevel.hpp':return data
    data=replace(data,'int cycles, bool fine, Buffer<Mueller>& sums) {',
                       'int cycles, bool fine, Buffer<Mueller>& sums, Buffer<Mueller>* earlier=nullptr) {')
    # A convex mesh uses the same layer-wise walk as a solid prism.
    # An empty frontier ends the walk early, so prefix = n then.
    data=replace(data,'            int n = transport(d, level, lights, sun.p, data, block, cycles, fine);',
                 '''            if(earlier) block.prefixDepth = levels[2].depth;
            int n = transport(d, level, lights, sun.p, data, block, cycles, fine);''')
    data=replace(data,'            FarField far(d, model, data, n, count, c.projected ? block.lastDirect : 0, level.aperture,',
                 '''            const int prefix=earlier && block.prefixExits ? block.prefixExits:n;
            if(earlier && (d.cpu || id!=3 || (!usePrism() && !(c.mesh.convex && c.projected)) || c.beamFocus ||
                (level.depth >= 30 && cycles>0) || prefix<block.lastDirect || prefix>n))
                throw std::logic_error("incompatible joint depth trace");
            std::unique_ptr<FarField> tail;
            if(prefix<n)
                tail.reset(new FarField(d,model,data,n-prefix,count,0,0.,true,sun.p,0,prefix));
            FarField far(d, model, data, prefix, count, c.projected ? block.lastDirect : 0, level.aperture,''')
    data=replace(data,'''                avg.integrate(far, sun.p, rot, views, nt, kH, units, c.mixed, sums.p, azimuth,
                              c.domain.mirror, c.beamFocus);''','''                avg.integrate(far, sun.p, rot, views, nt, kH, units, c.mixed, earlier?earlier->p:sums.p,
                              azimuth,c.domain.mirror,c.beamFocus,tail.get(),earlier?sums.p:nullptr);''')
    data=replace(data,'void extend(int id, int first, int end, const std::vector<int>& ids) {',
                      'void extend(int id, int first, int end, const std::vector<int>& ids, bool joint=false) {')
    data=replace(data,'        Buffer<Mueller> sums(d, nt * shifts);','''        Buffer<Mueller> sums(d, nt * shifts);
        Buffer<Mueller> earlier(d);
        if(joint){
            if(id!=3 || d.cpu || levels[3].depth<=levels[2].depth)
                throw std::logic_error("joint prefix requires a CUDA depth pair");
            for(int i:ids) if(rows[i].count(2)!=first)
                throw std::logic_error("mismatched depth prefix");
            earlier.resize(sums.size);earlier.clear();
        }''')
    data=replace(data,'integrateBatches(rule, id, first, end, ids, cycles, fine, sums);',
                      'integrateBatches(rule, id, first, end, ids, cycles, fine, sums,joint?&earlier:nullptr);')
    data=replace(data,'        sums.get(result.data(), sums.size);','''        if(joint){
            earlier.get(result.data(),earlier.size);
            for(int j=0;j<nt;++j)
                rows[ids[j]].append(2,end,result.data()+j,nt,c.theta[ids[j]],c.domain.mirror);
        }
        sums.get(result.data(), sums.size);''')
    data=replace(data,'void fill(int id, const std::vector<Counts>& target) {',
                      'void fill(int id, const std::vector<Counts>& target, bool joint=false) {')
    for end in ('{last}', 'std::vector<int>(split, active.end())','active'):
        data=replace(data,'extend(id, first, end, '+end+');','extend(id, first, end, '+end+', joint);')
    return data
