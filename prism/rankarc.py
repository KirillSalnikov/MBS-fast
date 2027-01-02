"""Checked hook for optional joint evaluation of polar scans."""
from pathlib import Path
from overlay import replace

def rankarc(n, data):
    if n=='src/device.hpp':
        return replace(data,'    long long indexedGuides = 0, splitFields = 0;','''    long long indexedGuides = 0, splitFields = 0;
    double arcRadius = 0.;
    long long arcTargets = 0, arcNodes = 0;
    long long windowTargets = 0, windowNodes = 0;
    long long pivotTargets = 0, pivotNodes = 0;''')
    if n=='src/multilevel.hpp':
        data=replace(data,'        for (int begin = first * shifts; begin < end * shifts;) {','''#ifdef __CUDACC__
        // The views and the proposal do not change during this loop.
        // Keep only the real angular weights between incident packets.
        arc::Cache localArc;
#endif
        for (int begin = first * shifts; begin < end * shifts;) {''')
        return replace(data,'                DeviceAverage avg(d, pole ? 1 : c.azimuths);','''                DeviceAverage avg(d, pole ? 1 : c.azimuths);
                avg.localArc = &localArc;''')
    if n!='src/average.cuh':
        return data
    data=replace(data,'#include "far_field.cuh"','#include "far_field.cuh"\n#include "mbs_rank_arc.hpp"\n#include "mbs_phase_grid.hpp"')
    code=Path(__file__).with_name('RankArc.cuh').read_text(encoding='utf-8')
    data=replace(data,'struct DeviceAverage {',code+'\nstruct DeviceAverage {\n    arc::Cache* localArc=nullptr;')
    data=replace(data,'        const int count = int(rot.size()), nphi = azimuth.size;', '''        const int count = int(rot.size()), nphi = azimuth.size;
        if(d.arcRadius>0. && mixed && far.apertures && nphi==32 && !prop.kH){
            std::vector<View> fallback;
            arc::Cache transient;
            if(meridianBatch(d,far,sun,rot,views,nout,kH,units,out,azimuth.p,mirror,beamMode,suffix,deeper,
                             fallback,localArc?*localArc:transient)){
                if (fallback.empty()) return;
                // All remaining rows were rejected by the plan. Call the
                // original implementation directly, including its memory cap.
                direct(far,sun,rot,fallback,nout,kH,units,mixed,out,prop,mirror,beamMode,suffix,deeper);
                return;
            }
        }
        direct(far,sun,rot,views,nout,kH,units,mixed,out,prop,mirror,beamMode,suffix,deeper);
    }
    void direct(FarField& far, const Light* sun, const std::vector<Rotation>& rot,
                   const std::vector<View>& views, int nout, double kH, double units, bool mixed,
                   Mueller* out, AzimuthProposal prop, bool mirror, bool beamMode, FarField* suffix, Mueller* deeper) const {
        const int count = int(rot.size()), nphi = azimuth.size;''')
    return data
