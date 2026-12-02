// These are references to validated pilot jobs, never production samples.
// Keep only one eight-seed source set per (phi,count) in this controller.
struct RawPhiSource {
    std::array<std::string,8> ids;
    bool correctedCutoff=false,dispatchPipeline=false;
};
std::map<std::pair<int,int>,RawPhiSource> rawPhiSources;

void RememberRawPhi(const std::vector<Job>& jobs,int count){
    if(go||!coherent||fixedPhi||controlPolicy!="auto"||jobs.size()!=8)return;
    RawPhiSource source;
    source.correctedCutoff=balancedCorrection;
    source.dispatchPipeline=dispatchPipeline;
    for(size_t seed=0;seed<8;++seed){
        const auto& job=jobs[seed];
        if(!job.hasControls||job.seed!=validation[seed]||job.controls.size()!=job.matrix.size()
                ||!cache.count(job.identity))return;
        source.ids[seed]=job.identity;
    }
    rawPhiSources[{phi,count}]=source;
}

const RawPhiSource* FindRawPhi(int rule,int count,int depth,const std::vector<double>& x)const{
    const auto found=rawPhiSources.find({rule,count});
    if(found==rawPhiSources.end()||found->second.correctedCutoff!=balancedCorrection
            ||found->second.dispatchPipeline!=dispatchPipeline)return nullptr;
    for(size_t seed=0;seed<8;++seed){
        const auto it=cache.find(found->second.ids[seed]);
        if(it==cache.end())return nullptr;
        const Job& j=it->second;
        if(!j.hasControls||j.offset||j.paired||j.pairedDepth||j.depth!=depth||j.count!=count
                ||j.phi!=rule||j.seed!=validation[seed]||j.mirrored!=mirror||j.inputAngles!=x
                ||j.executionHash!=ExecutionHash()||j.block!=kernel.block||j.warp!=kernel.warp
                ||j.pipeline!=kernel.pipeline||j.weightHash!=Hash(""))return nullptr;
    }
    return &found->second;
}

// Price plain PO on two actual plain scrambles. The other six raw observations
// affect only phi ranking. Never publish reconstructed blocks into the cache.
Samples CheckedRawPhi(const RawPhiSource& source,int count,int depth,const std::vector<double>& x,
                     double& projectedSeconds){
    const auto direct=Stage(count,validation,2,depth,x,false);
    Samples samples;samples.reserve(8);
    double error=0;
    for(size_t s=0;s<8;++s){
        auto job=Payload(cache.at(source.ids[s]));
        Matrix raw=job->matrix;
        Require(raw.size()==x.size()&&job->controls.size()==x.size(),"raw phi source dimensions differ");
        for(size_t r=0;r<x.size();++r){
            raw[r][0]=job->controls[r][0];
            if(!(raw[r][0]>0 && std::isfinite(raw[r][0])))error=1e100;
        }
        if(s<direct.size()){
            Job reconstructed;reconstructed.matrix=std::move(raw);
            error=std::max(error,KernelCalibration::Error(reconstructed,direct[s],true));
            samples.push_back(direct[s].matrix);
        }else samples.push_back(std::move(raw));
    }
    const double limit=eps/4096;
    const bool pass=std::isfinite(error)&&error<=limit;
    projectedSeconds=4*(direct[0].seconds+direct[1].seconds);
    std::ostringstream ids,grid;
    for(size_t s=0;s<8;++s)ids<<(s?",":"")<<Quoted(source.ids[s]);
    for(double angle:x)grid<<Number(angle)<<'\n';
    Log("raw_phi_validation","{\"phi\":"+Number(phi)+",\"depth\":"+Number(depth)+",\"count_per_seed\":"+Number(count)
        +",\"theta_rows\":"+Number(x.size())+",\"theta_grid_fnv1a64\":"+Quoted(Hash(grid.str()))
        +",\"source_ids\":["+ids.str()+"],\"plain_timing_seeds\":["+Number(validation[0])+","+Number(validation[1])+"]"
        +",\"max_matrix_or_ratio_difference\":"+Number(error)+",\"gate\":"+Number(limit)
        +",\"reused_scrambles\":"+Number(pass?6:0)+",\"production_accuracy_accepted\":false}");
    if(!pass)samples.clear();
    return samples;
}
