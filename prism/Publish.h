#pragma once
#include "Control.h"
#include <cerrno>
namespace mbsprism {
inline void atomicFile(const fs::path& filename, const std::string& data) {
    auto tmp=filename;tmp+=".writing";
    std::ofstream out;
    out.exceptions(std::ios_base::badbit|std::ios_base::failbit);
    out.open(tmp,std::ios::out|std::ios::trunc|std::ios::binary);
    out.write(data.data(),static_cast<std::streamsize>(data.size()));out.close();
    fs::rename(tmp,filename);
}
inline std::string contents(const fs::path& p) {
    check(fs::is_regular_file(p)&&fs::file_size(p)<(1ULL<<30),"missing or oversized file "+p.string());
    std::ifstream in(p,std::ios::binary);check(bool(in),"cannot read "+p.string());
    std::string data(static_cast<size_t>(fs::file_size(p)),0);
    in.read(&data[0],static_cast<std::streamsize>(data.size()));
    check(bool(in),"incomplete file "+p.string());
    return data;
}
struct Record {
    double theta{};
    Statistics s{};
    Counts counts{};
    int depth{},phi{};
};
static_assert(std::is_trivially_copyable<Record>::value,"flat restart record");
inline std::string cellLabel(int j){return "M"+std::to_string(j/4+1)+std::to_string(j%4+1);}
inline std::string counted(int n,int m){return "["+std::to_string(n)+","+std::to_string(m)+"]";}
struct Report {
    const Options& o;
    std::vector<Record> rows;
    // Kept outside Record to preserve the restart layout of the local
    // depth solver. Extended runs do not write prefix checkpoints.
    struct Support {
        int evaluated,logical;
        double left,right,weight;
        int evaluatedMiddle,logicalMiddle;
        double center=0., centerWeight=0.;
        int centerLow=0,centerMiddle=0;
    };
    std::vector<Support> support;
    int corrected=0,correctedMiddle=0;
    std::ostringstream angularPlan;
    std::ostringstream orientationPlan;
    double surveySeconds=0.;
    int commonAzimuthRows=0,skippedFitRows=0;
    double scoutSeconds=0.;
    long long scoutTraced=0;
    int autoPlanned=0,autoDirect=0;
    int lock=-1,depth=0,rounds=0,tileStart=0,tileEnd=0;
    int tileLimit=o.tile;
    double start=monotonic(),prior=0.,lastWrite=0.;
    // Keep the most recent *measured* values separate from work in progress.
    // A partial incidence prefix is neither an estimate nor a restart point.
    struct Measurement {
        std::string phase;
        double error,depthError;
        int evaluated;
        Counts counts;
    } measured{};
    double lastProgress=0.;
    std::string id;
    Counts maxima{};
    Counts batches{}, reductions{};
    double stat=0.,ratio=0.,paired=0.,peak=0.;
    long long traced=0;
    bool resuming=false;
    int importedRows=0,importedDepth=0;
    double importedSeconds=0.;
    std::string importedRevision;
    int contrastCount=0;
    double contrast=0.,contrastUpper=0.;

    fs::path work;
    Report(const Options& op):o(op),id(o.identity),work(o.out/"work"){
        if(fs::exists(o.out)){
            check(fs::is_directory(o.out)&&!fs::is_symlink(o.out),"invalid output directory");
            if(!fs::is_empty(o.out)){
                check(o.checkpoint && fs::is_regular_file(marker()),"output already exists, use a fresh path");
                check(!fs::exists(o.out/"mueller_fullauto.dat") ||
                      (fs::exists(o.out/"fullauto_status.json") &&
                       contents(o.out/"fullauto_status.json").find("\"status\":\"converged\"")==std::string::npos),
                      "refusing to overwrite a published matrix");
                resuming=true;
            }
        }
        check(!fs::is_symlink(work),"work directory must be local");
        fs::create_directories(work);
        lock=::open((work/"prism.lock").c_str(),O_RDWR|O_CREAT|O_NOFOLLOW,0600);
        check(lock>=0 && flock(lock,LOCK_EX|LOCK_NB)==0,"another prism process owns this output");
        if(resuming){
            restore();
            if(fs::exists(work/"import.tsv")){
                std::istringstream meta(contents(work/"import.tsv"));
                check(bool(meta>>importedRevision>>importedRows>>importedDepth>>importedSeconds) &&
                      (importedRevision==tileRelease || importedRevision==MBS_REV) &&
                      importedRows>0 && importedRows<=o.grid && importedDepth>=o.start &&
                      importedDepth<=o.maxDepth && importedSeconds>=0.,"invalid imported block metadata");
            }
        }else {
            atomicFile(o.out/"prism_launch.json","{\"scheme\":"+quote(scheme)+",\"solver\":"+quote(solver)+
                 ",\"fem_revision\":"+quote(femRevision)+",\"mbs_revision\":"+quote(MBS_REV)+
                 ",\"configuration_fnv1a64\":"+quote(id)+",\"argv\":"+o.invocation+"}\n");
            if(!o.importTiles.empty()){
                restore(true);
                // Only complete, validated blocks are copied. The old
                // controller and its in-progress orientation sums stay intact.
                resuming=true;
                atomicFile(work/"import.tsv",importedRevision+" "+std::to_string(importedRows)+" "+
                           std::to_string(importedDepth)+" "+str(importedSeconds)+"\n");
                saveIndex();
                note("import_verified_tiles","{\"source_revision\":"+quote(importedRevision)+
                     ",\"rows\":"+std::to_string(importedRows)+",\"depth\":"+std::to_string(importedDepth)+
                     ",\"prior_seconds\":"+str(importedSeconds)+"}");
            }
        }
    }
    Report(const Report&)=delete;
    ~Report(){if(lock>=0)::close(lock);}
    double seconds()const{return prior+monotonic()-start;}
    fs::path marker()const{return work/"prism_fem_checkpoint";}
    fs::path tile(int j)const{return work/("tile-"+std::to_string(depth)+"-"+std::to_string(j)+".bin");}
    fs::path prefix(int j)const{return work/("prefix-"+std::to_string(depth)+"-"+std::to_string(j)+".fem");}
    void tally(const Record& row){
        check(rows.size()<size_t(o.grid) && row.depth==depth && row.phi==o.phi &&
              row.theta==o.angle(o.thetaIndex(int(rows.size()))),"tile index mismatch");
        check(row.s.worst()<=o.statBudget() && row.s.paired<=o.depthBudget() && physical(row.s.mean),"unverified tile row");
        rows.push_back(row);stat=std::max(stat,row.s.scaled);ratio=std::max(ratio,row.s.ratio);paired=std::max(paired,row.s.paired);
        for(int i=0;i<4;i++)maxima[i]=std::max(maxima[i],row.counts[i]);
    }
    void saveIndex(){
        if(!o.checkpoint)return;
        auto data=std::string(scheme)+" "+id+" "+std::to_string(depth)+" "+std::to_string(rows.size())+" "+
                  std::to_string(rounds)+" "+str(seconds())+" "+std::to_string(traced)+" "+str(peak)+" "+
                  std::to_string(contrastCount)+" "+str(contrast)+" "+str(contrastUpper);
        atomicFile(marker(),data+" "+digest(data)+"\n");
    }
    void restore(bool importing=false){
        const auto dir=importing?o.importTiles/"work":work;
        if(importing)
            check(fs::is_directory(dir) && !fs::is_symlink(o.importTiles) && !fs::is_symlink(dir) &&
                  !fs::equivalent(dir,work),"expected a separate saved prism folder");
        const auto index=dir/marker().filename();
        check(!fs::is_symlink(index),"invalid checkpoint path");
        auto content=contents(index);
        size_t sep=content.find_last_of(' ');
        check(sep!=std::string::npos && content.substr(sep+1)==digest(content.substr(0,sep))+"\n","bad checkpoint index");
        std::istringstream s(content);
        int n;std::string version,identity;
        check(bool(s>>version>>identity>>depth>>n>>rounds>>prior>>traced>>peak>>contrastCount>>contrast>>contrastUpper)&&version==scheme&&
              (id==identity || (importing && o.priorIdentity==identity)) &&
              (rounds>=0 && prior>=0. && traced>=0 && peak>=0.) &&
              n>=0 && n<=o.grid && (n==o.grid||n%o.tile==0) &&
              ((depth==0 && n==0) || (depth>=o.start && depth<=o.maxDepth && depth%2==0)) &&
              contrastCount>=0 && contrastCount<=o.cap && contrast>=0. && contrastUpper>=contrast,
              "incompatible prism checkpoint");
        if(importing){
            check(n>0 && !fs::is_symlink(o.importTiles/"prism_launch.json"),"no verified blocks in source");
            const auto launch=contents(o.importTiles/"prism_launch.json");
            importedRevision=id==identity?MBS_REV:tileRelease;
            const auto prefix=std::string("{\"scheme\":")+quote(scheme)+",\"solver\":"+quote(solver)+
                     ",\"fem_revision\":"+quote(femRevision)+",\"mbs_revision\":"+quote(importedRevision)+
                     ",\"configuration_fnv1a64\":"+quote(identity)+",\"argv\":[";
            check(launch.compare(0,prefix.size(),prefix)==0,"inconsistent publication metadata");
            importedRows=n;importedDepth=depth;importedSeconds=prior;
        }
        for(int j=0;j<n;j+=o.tile){
            const auto path=dir/tile(j).filename();
            check(!fs::is_symlink(path),"invalid tile path");
            const auto part=contents(path);
            int width=std::min(n-j,o.tile);
            size_t bytes=width*sizeof(Record);
            check(part.size()==bytes+16&&part.substr(bytes)==digest(part.substr(0,bytes)),"damaged tile");
            for(int k=0;k<width;k++){
                Record r;std::memcpy(&r,part.data()+k*sizeof(r),sizeof(r));
                for(int l=0;l<4;l++){
                    check(dyadic(r.counts[l])&&r.counts[l]>=128&&r.counts[l]<=o.cap&&
                          (l==0||r.counts[l]<=r.counts[l-1]),"invalid saved prefix length");
                }
                check(r.s.scaled>=0. && r.s.ratio>=0. && r.s.paired>=r.s.change && r.s.change>=0.,
                      "invalid saved uncertainty");
                tally(r);
            }
            if(importing)atomicFile(tile(j),part);
        }
        if(importing)check(contents(index)==content,"source changed during copy");
    }
    void complete(const std::vector<Record>& part,const Timing& t){
        int j=static_cast<int>(rows.size());
        for(const auto& r:part)tally(r);
        traced+=t.traced;peak=std::max(peak,t.peak/1048576.);
        if(o.checkpoint){
            std::string data(reinterpret_cast<const char*>(part.data()),part.size()*sizeof(Record));
            atomicFile(tile(j),data+digest(data));saveIndex();
            std::error_code e;fs::remove(prefix(j),e);
        }
    }
    void note(const std::string& event,const std::string& data){
        std::ofstream f;
        f.exceptions(std::ios_base::badbit|std::ios_base::failbit);
        f.open(o.out/"fullauto_history.jsonl",std::ios::app);
        f<<"{\"schema\":1,\"unix_seconds\":"<<str(unixTime())<<",\"elapsed_seconds\":"<<str(seconds())<<
           ",\"method\":\"po\",\"controller_pid\":"<<getpid()<<",\"event\":"<<quote(event)<<",\"data\":"<<data<<"}\n";
        f.close();
    }
    std::string status(std::string phase,double error=-1.,int evaluated=0,Counts counts={},double depthError=0.){
        bool done=phase=="converged";
        auto model=o.model(depth);
        if(done){
            counts=maxima;error=std::max(stat,ratio);depthError=paired;evaluated=o.grid;
        }
        for(int i=0;i<4;++i)counts[i]=std::max(maxima[i],counts[i]);
        std::string total=error<0.?"null":str(std::max({stat,ratio,error})+o.reserve()+std::max(0.,depthError-o.depthBudget()));
        std::string seeds="[";
        for(int s:{11,23,37,53,71,89,107,131}){if(seeds.size()>1)seeds+=",";seeds+=std::to_string(s+o.seed);}
        seeds+="]";
        std::ostringstream x;
        x<<std::setprecision(17)<<"{\"status\":"<<quote(phase)<<",\"unix_seconds\":"<<unixTime()<<",\"solver\":"<<quote(solver)
         <<",\"method\":\"po\",\"coherent\":true,\"fem_revision\":"<<quote(femRevision)<<",\"mbs_revision\":"<<quote(MBS_REV)
         <<",\"configuration_fnv1a64\":"<<quote(id)<<",\"controller_pid\":"<<getpid()
         <<",\"transport_backend\":"<<quote(o.cpu?"cpu":"cuda")<<",\"precision\":"<<quote(o.mixed?"mixed":"double")
         <<",\"round\":"<<rounds<<",\"elapsed_seconds\":"<<seconds()<<",\"requested_theta\":"<<o.grid
         <<",\"evaluated_theta\":"<<evaluated<<",\"accepted_theta\":"<<rows.size()
         <<",\"direct_theta\":"<<rows.size()<<",\"interpolated_theta\":0,\"theta_policy\":"
         <<quote(corrected?"direct_with_paired_angular_control":"all_requested_direct")
         <<",\"angular_control_requested\":"<<yes(o.angleControl)
         <<",\"angular_control_levels\":"<<(o.pairMiddle?2:o.angleControl?1:0)
         <<",\"angular_control_rear_requested\":"<<yes(o.pairRear)
         <<",\"angular_control_groups_requested\":"<<yes(o.angleGroups)
         <<",\"angular_control_group_span\":"<<model.groupStep()
         <<",\"angular_control_group_divisor\":"<<model.groupDivisor()
         <<",\"angular_control_rows\":"<<corrected
         <<",\"angular_control_middle_rows\":"<<correctedMiddle
         <<",\"angular_auto_requested\":"<<yes(o.angleAuto)
         <<",\"orientation_auto_requested\":"<<yes(o.orientationAuto)
         <<",\"orientation_survey_seconds\":"<<surveySeconds
         <<",\"common_azimuth_rows\":"<<commonAzimuthRows
         <<",\"orientation_direct_only_rows\":"<<skippedFitRows
         <<",\"facet_power_requested\":"<<yes(o.facetPower)
         <<",\"field_blocks_requested\":"<<yes(o.fieldBlocks)
         <<",\"phase_groups_requested\":"<<yes(o.phaseGroups)
         <<",\"azimuth_span\":"<<o.azimuthSpan
         <<",\"angular_auto_scout_seconds\":"<<scoutSeconds
         <<",\"angular_auto_scout_incidents\":"<<scoutTraced
         <<",\"angular_auto_planned_rows\":"<<autoPlanned
         <<",\"angular_auto_direct_rows\":"<<autoDirect
         <<",\"shared_trace_eligible\":"<<yes(o.shareTrace(model))
         <<",\"theta_grid_source\":"<<quote(o.explicitAngles.empty()?"size":"file")
         <<",\"theta_start_offset\":"<<o.firstThetaIndex()<<",\"ice_depth_hint\":"<<o.iceStart()
         <<",\"habit\":"<<quote(o.habit())<<",\"dmax_um\":"<<o.span()
         <<",\"theta_range\":["<<o.a<<","<<o.b<<"],\"H_um\":"<<o.H<<",\"D_um\":"<<o.D
         <<",\"wavelength_um\":"<<o.lambda<<",\"ri\":["<<o.re<<","<<o.im<<"],\"seeds\":"<<seeds
         <<",\"absorption_scheme\":"<<quote(o.im>0.?"complex_fresnel_affine_path_centroid":"lossless")
         <<",\"pair_reference\":\"real_analytic_pairs\""
         <<",\"counts_per_seed\":"<<numbers(counts)<<",\"counts_scope\":\"level maxima including depth audit\""
         <<",\"target_depth\":"<<depth<<",\"levels\":["<<model.low<<','<<model.middle<<','<<depth<<','<<model.extra<<"]"
         <<",\"automatic_depth\":true,\"depth_selection_fallback\":false,\"depth_max\":"<<o.maxDepth
         <<",\"depth_start_effective\":"<<(o.explicitStart?o.start:std::max(o.start,o.depthFloor()))
         <<",\"depth_reference\":"<<model.extra<<",\"depth_limited_to_model\":true"
         <<",\"depth_policy\":"<<quote(o.tail?"extended_pair":o.explicitStart?"explicit_start":o.useCeiling()?"back_cone_ceiling":"local_pair")
         <<",\"transverse_optical_depth\":"<<o.transverseOpticalDepth()<<",\"theta_tile_size\":"<<o.tile
         <<",\"theta_tile_limit\":"<<tileLimit<<",\"max_per_seed\":"<<o.cap
         <<",\"imported_theta\":"<<importedRows<<",\"imported_depth\":"<<importedDepth
         <<",\"imported_seconds\":"<<importedSeconds<<",\"imported_revision\":"<<quote(importedRevision)
         <<",\"joint_depth_requested\":"<<yes(o.joinDepth)<<",\"unscreened_pilot_only\":"<<yes(o.shortPilot)
         <<",\"pole_six_step_count\":"<<contrastCount
         <<",\"pole_six_step_change\":"<<(contrastCount?str(contrast):"null")
         <<",\"pole_six_step_upper95\":"<<(contrastCount?str(contrastUpper):"null")
         <<",\"depth_accuracy_scope\":"<<quote(o.tail?"paired n to extended order at every direct angle":"paired n to n+2 at every direct angle")
         <<",\"batch_limit\":"<<o.batchLimit<<",\"depth_budget\":"<<o.depthBudget()
         <<",\"incident_batches\":"<<numbers(batches)<<",\"batch_reductions\":"<<numbers(reductions)
         <<",\"estimated_depth95\":"<<std::max(paired,depthError)<<",\"phi\":"<<o.phi<<",\"phi_scope\":\"randomized conditional azimuth\""
         <<",\"selected_cutoff\":\"paired staged, final trace tau "<<o.tau<<"\",\"cutoff_budget\":0"
         <<",\"mirror_gamma\":"<<yes(o.orbit().vertical)<<",\"rotation_beta\":"<<o.beta()<<",\"rotation_gamma\":"<<o.gamma()
         <<",\"gamma_sector_degrees\":"<<360./o.orbit().sectors()
         <<",\"sampling\":"<<quote(std::string(o.kind!=1?"convex mesh extended":o.b>=175.?"prism extended + cone 175-180":"prism extended")+
                                     (model.beamAzimuth()?" + beam azimuth":""))<<",\"pair_bins\":"<<o.bins
         <<",\"beam_azimuth\":"<<yes(model.beamAzimuth())
         <<",\"beam_aperture_moments\":"<<yes(model.apertureGuide())
         <<",\"beam_aperture_max_deg\":"<<(model.apertureGuide()?str(model.apertureLast):"null")
         <<",\"pair_depth\":"<<(model.bins?std::to_string(model.pairDepth()):"null")
         <<",\"beam_azimuth_depth\":"<<(model.beamAzimuth()?std::to_string(model.guideDepth()):"null")
         <<",\"beam_azimuth_screen\":"<<(model.beamAzimuth()?str(model.guideScreen()):"null")
         <<",\"column_control\":"<<yes(model.columnControl)
         <<",\"mesh_control\":"<<yes(model.meshControl)
         <<",\"coarse_flux\":"<<model.controlScreen()<<",\"coarse_aperture\":"<<model.controlScreen()
         <<",\"mid_flux\":"<<model.middleFlux()<<",\"mid_aperture\":"<<model.middleArea()
         <<",\"beam_azimuth_start_per_seed\":"<<(model.beamAzimuth()?std::to_string(o.guidedStart(model)):"null")
         <<",\"beam_azimuth_range\":"<<(model.beamAzimuth()?"["+str(model.beamFirst())+","+str(model.beamLast())+"]":"null")
         <<",\"basal_pole_focus\":"<<yes(model.basalPole()&&o.b==180.)
         <<",\"plate_cone_focus\":"<<yes(model.plateCone()&&o.containsRearAngles())
         <<",\"side_incidence_from_deg\":"<<(model.sideStart()<=o.b?str(model.sideStart()):"null")
         <<",\"final_checks\":"<<yes(o.finalChecks)<<",\"independent_final_validation\":false"
         <<",\"epsilon\":"<<o.epsilon<<",\"statistical_budget\":"<<o.statBudget()<<",\"interpolation_budget\":0,\"fixed_reserve\":"<<o.reserve()
         <<",\"error_budget_policy\":\"direct-plus-depth-reserve-v1\",\"combined_error95\":"<<total
         <<",\"max_pointwise95_scaled_M11\":"<<(done?str(stat):"null")<<",\"max_pointwise_ratio95\":"<<(done?str(ratio):"null")
         <<",\"max_guard_residual95_scaled_M11\":0,\"ratio_accuracy\":true,\"accuracy_scope\":"
         <<quote(done?"production":"partial direct grid")<<",\"accuracy_resolved\":"<<yes(done)
         <<",\"max_tile_memory_mib\":"<<peak<<",\"traced\":"<<traced<<",\"checkpoint\":"<<yes(o.checkpoint)
         <<",\"resumed\":"<<yes(resuming)<<"}";
        return x.str();
    }
    void writeProgress(const std::string& extra={}){
        const auto& phase=measured.phase;
        auto data=status(phase,measured.error,measured.evaluated,measured.counts,measured.depthError);
        if(!extra.empty()){
            data.pop_back();
            data+=",\"in_flight\":"+extra+"}";
        }
        atomicFile(o.out/"execution_progress.json","{\"schema\":1,\"phase\":"+quote(phase)+",\"native_blocks_completed\":"+
                   std::to_string(rows.size())+",\"theta_first_index\":"+std::to_string(tileStart)+",\"theta_end_index\":"+
                   std::to_string(tileEnd)+","+data.substr(1)+"\n");
        atomicFile(o.out/"fullauto_status.json",data+"\n");
        lastProgress=monotonic();
    }
    void publish(const std::string& phase,double error=-1.,int evaluated=0,Counts counts={},double depthError=0.){
        measured={phase,error,depthError,evaluated,counts};
        writeProgress();
    }
    void progress(int level,int angles,int first,int next,int end,bool joint){
        if(monotonic()-lastProgress<60. || measured.phase.empty())return;
        writeProgress("{\"level\":"+std::to_string(level)+",\"joint\":"+yes(joint)+
            ",\"active_theta\":"+std::to_string(angles)+",\"replicas\":8"+
            ",\"first_incidence\":"+std::to_string(first)+",\"next_incidence\":"+std::to_string(next)+
            ",\"end_incidence\":"+std::to_string(end)+"}");
    }
    void finish();
};
}
