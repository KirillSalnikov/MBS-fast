"""Compact tables and an optional polygon control, in the verified build copy only."""
from pathlib import Path
from overlay import replace


def compact(n, data):
    if n=='src/cli.hpp':
        return replace(data,'    bool planeFocus = false;', '    bool planeFocus = false, mbsFacetPower = false;')
    if n=='src/mirror.hpp':
        return replace(data,'const Packet* onFacets', 'const FacetBin* onFacets')
    if n=='src/pair_packet.hpp':
        code='\n'.join(Path(__file__).with_name(h).read_text(encoding='utf-8')
                       for h in ('FacetPower.h','FacetBin.h'))
        data=replace(data, '#include "diffraction.hpp"', '#include "diffraction.hpp"\n#include <vector>')
        data=replace(data, 'using MeshPacket = EchoPacket<16>;',
                     'using MeshPacket = EchoPacket<16>;\n'+code)
        data=replace(data,'fieldAt(const Packet* data,','fieldAt(const FacetBin* data,')
        data=replace(data, '        p = p - (n + q) * (dot(n, p) / (1. + g));', '''        if (const float* power=data[offset].power) {
            field=data[offset].first.A;
            jac=g*mass*FacetPower::interpolate(power,x,y);
            return true;
        }
        p = p - (n + q) * (dot(n, p) / (1. + g));''')
        return replace(data,'sample(Vec q, Vec p, const Packet* data,',
                        'sample(Vec q, Vec p, const FacetBin* data,')
    if n!='src/facet_pairs.hpp':
        return data
    # On a single convex body, the external echo uses the full footprint.
    # It does not depend on the roll. A parallel back face can create an
    # internal echo whose footprint does change with roll. Keep the whole
    # chart whenever that path is possible, including coincident normals.
    data=replace(data,'    void gather(Packet& row,', '''    bool constantRoll(const Mesh& mesh, const Shape& s, int depth) const {
        if (!mesh.present() || !mesh.convex || tilt >= 0 || turn || faces.empty()) return false;
        if (depth >= 2)
            for (int j=0; j<s.count; ++j)
                if (norm2(n + s.facet(j).n) <= 1.e-19) return false;
        return true;
    }
    void gather(Packet& row,''')
    data=replace(data,'            int slices;','            int slices, distinct;')
    data=replace(data,'                size_t slots = size_t(count) * pages * slices;', '''                // Each echo has omega=0 in this case. Keep one identical
                // angular field and still sum the original expectation in order.
                const int distinct=(!matched && slices==1 && g.constantRoll(mesh,s,depth))?1:count;
                size_t slots = size_t(distinct) * pages * slices;''')
    data=replace(data,'                    t.count = count;','                    t.count = distinct;')
    data=replace(data,'                                slices});','                                slices, distinct});')
    data=replace(data,'                for (int j = 0; j < w.count; ++j)',
                      '                for (int j = 0; j < w.distinct; ++j)')
    data=replace(data,'                        for (int j1 = 0; j1 < 16; ++j1) means[k].m[j1] += w.scale * value.m[j1];',
                 '''                        const int repeats=w.distinct==1?w.count:1;
                        for (int rep=0; rep<repeats; ++rep)
                            for (int j1 = 0; j1 < 16; ++j1) means[k].m[j1] += w.scale * value.m[j1];''')
    data=replace(data,'''    Buffer<Packet> rows;
    FacetControl(Device& d) : charts(d), rows(d) {}''','''    Buffer<FacetBin> rows;
    Buffer<Echo> spill;
    FacetSpectra spectra;
    FacetControl(Device& d) : charts(d), rows(d), spill(d), spectra(d) {}''')
    powers=Path(__file__).with_name('FacetSpectra.h').read_text(encoding='utf-8')
    data=replace(data,'struct FacetControl {',powers+'\nstruct FacetControl {')
    data=replace(data, '        size_t used = 0;', '''        size_t used = 0;
        // A bounded CPU staging area and the original one-quarter device
        // budget. The tail below is charged at its actual occupancy.
        const size_t tableLimit=std::min(size_t(1024)<<20, dev.budget/4);''')
    data=replace(data,'used + slots > (size_t(1) << 21) || (used + slots) > dev.budget / (4 * sizeof(Packet))',
                 'used + slots > tableLimit / sizeof(FacetBin)')
    data=replace(data,'        std::vector<Packet> data(used);','''        std::vector<FacetBin> data(used);
        // Keep the output of each geometric chart in deterministic order.
        // Each worker is allowed one uncommitted chart at a time.
        std::vector<std::vector<Echo>> extra(jobs.size());
        const size_t freeTable=tableLimit-used*sizeof(FacetBin);
        if(cfg.mbsFacetPower && mesh.present() && mesh.convex)
            spectra.build(groups,mesh,s,depth,freeTable/2);
        const size_t available=(freeTable-spectra.table.size*sizeof(float))/sizeof(Echo);
        size_t stored=0;
        bool overBudget=false;''')
    data=replace(data,'                const auto& w = jobs[k];','''                const auto& w = jobs[k];
                std::vector<Echo> more;''')
    data=replace(data,'''                            for (int n = 0; n < bin.n; ++n)
                                data[w.first + 2 * (j * w.slices + ix) + n / Packet::limit].keep(
                                    bin.entries[n]);''','''                            Packet page[2]{};
                            for(int n=0;n<bin.n;++n)page[n/Packet::limit].keep(bin.entries[n]);
                            int begin=w.first+2*(j*w.slices+ix);
                            for(int p=0;p<2;++p)data[begin+p].assign(page[p],more);''')
    data=replace(data,'                            auto& row = data[w.first + j];',
                  '                            Packet row{};')
    data=replace(data,'                            value = PairMean::cell(row, step);',
                 '''                            data[w.first+j].assign(row,more);
                            value = PairMean::cell(row, step);''')
    data=replace(data,'''                    }
            } catch (...) {
#pragma omp critical''','''                    }
                if(!more.empty()){
                    // No partial result is consumed on overflow. A smaller
                    // tile is retried before tracing any incident direction.
#pragma omp critical(mbs_facet_bins)
                    {
                        if(more.size()>available-stored)overBudget=true;
                        else{
                            stored+=more.size();
                            extra[k]=std::move(more);
                        }
                    }
                }
            } catch (...) {
#pragma omp critical''')
    data=replace(data,'''        rows.resize(int(used));
        rows.set(data.data());''','''        if(overBudget)
            throw std::runtime_error("facet pilot exceeds memory budget, reduce --pair-control or --pair-slices");
        // Pointers are valid for the lifetime of the device buffers. No
        // host address is copied to the device or written to a checkpoint.
        spill.resize(stored);
        if(stored){
            std::vector<Echo> flat;
            flat.reserve(stored);
            for(auto& segment:extra){
                flat.insert(flat.end(),segment.begin(),segment.end());
                std::vector<Echo>().swap(segment);
            }
            size_t i=0;
            for(auto& bin:data)if(bin.n>1){
                bin.tail=spill.p+i;
                i+=size_t(bin.n-1);
            }
            if(i!=stored || i!=flat.size())throw std::logic_error("incomplete facet pair table");
            spill.set(flat.data());
        }
        rows.resize(int(used));
        rows.set(data.data());''')
    data=replace(data,'                            value = PairMean::cell(row, step);',
                '''                            if(w.distinct!=1 || w.slices!=1 || inBand(cfg.theta[w.id]) ||
                               !spectra.apply(w.group,data[w.first+j],row,value))
                                value = PairMean::cell(row, step);''')
    return data
