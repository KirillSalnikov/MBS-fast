"""Checked overlay of the two independent FEM host batch paths."""
from overlay import replace

def phasehost(n, data):
    if n=='src/device.hpp':
        return replace(data,'    double arcRadius = 0.;','''    double arcRadius = 0.;
    bool usePhaseGroups = false;
    long long phaseBase = 0, phaseEvaluated = 0, phaseGroups = 0;''')
    if n!='src/multilevel.hpp':
        return data
    data=replace(data,'#include <omp.h>','#include <omp.h>\n#include "mbs_phase_host.hpp"')
    data=replace(data,'    void integrateHost(int level, const FarField& far, const std::vector<int>& ids,',
                 '    void integrateHost(const PhaseScan& scan, int level, const FarField& far, const std::vector<int>& ids,')
    marker='        Radiation job{far.shape, far.rows, far.src.p, nullptr, nullptr, nullptr, 0, 0, kH};'
    data=replace(data,marker,marker+'''
        if(scan.accepted){
            std::vector<MirrorControl> controls(nt);
            std::vector<std::vector<MirrorFacet>> facets(nt);
            for(int j=0;j<nt;++j)controls[j]=mirror(level,ids[j],facets[j]);
            // Each task writes an exclusive span of exactly one replica.
            // Retain the original order of all incidences within the span.
            std::vector<PhaseCounts> counts(scan.size()*shifts);
            distribute(int(counts.size()),omp_get_max_threads(),[&](int k){
                const auto& b=scan.blocks[k%scan.size()];
                int replica=k/scan.size();
                PhaseEvaluate field;
                for(size_t i=0;i<sun.size();++i)if(rot[i].replica==replica){
                    if(b.valid())field.apply(b,job,far.begin[i],far.begin[i+1],sun[i],rot[i],
                         controls.data()+b.begin,c.azimuths,units,sums+replica*nt+b.begin,counts[k]);
                    else for(int j=b.begin;j<b.end;++j)
                        hostRay(job,far.begin[i],far.begin[i+1],sun[i],rot[i],controls[j],
                                c.theta[ids[j]],sums[replica*nt+j]);
                }
            });
            for(auto& h:counts)h.record(d);
            return;
        }''')
    code='        PhaseScan phaseAngles(c.theta,ids,d.cpu&&!c.prismFocus?kH*d.arcRadius:0.,d.usePhaseGroups);\n'
    for suffix in (' begin += lanes) {',') {'):
        marker='        for (int begin = first * shifts; begin < end * shifts;'+suffix
        data=replace(data,marker,code+marker)
    data=replace(data,'if (d.cpu) integrateHost(id, far, ids, lights, rot, sums.p);',
                 'if (d.cpu) integrateHost(phaseAngles, id, far, ids, lights, rot, sums.p);')
    marker='            distribute(n * nt, threads, [&](int k) {'
    return replace(data,marker,'''            if(phaseAngles.accepted){
                std::vector<PhaseCounts> counts(n*phaseAngles.size());
                distribute(int(counts.size()),threads,[&](int k){
                    int i=order[k/phaseAngles.size()];
                    const auto& b=phaseAngles.blocks[k%phaseAngles.size()];
                    auto& a=lane[i];
                    const auto& f=*a.far;
                    Radiation job{f.shape,f.rows,f.src.p,nullptr,nullptr,nullptr,0,0,kH};
                    auto out=partial.p+i*nt;
                    std::fill(out+b.begin,out+b.end,Mueller{});
                    if(b.valid()){
                        PhaseEvaluate field;
                        field.apply(b,job,f.begin[0],f.begin[1],a.sun[0],a.rot,controls.data()+b.begin,
                                    c.azimuths,units,out+b.begin,counts[k]);
                    }else for(int j=b.begin;j<b.end;++j)
                        hostRay(job,f.begin[0],f.begin[1],a.sun[0],a.rot,controls[j],c.theta[ids[j]],out[j]);
                });
                for(auto& h:counts)h.record(d);
            }else distribute(n * nt, threads, [&](int k) {''')
