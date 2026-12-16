// Only references to the original, unweighted pilot jobs live here. A
// training scramble must never become a validation or production sample.
// Calls to Stage are still responsible for checkpoint validation and I/O.
struct PhiPilotPart {
    std::array<std::string,8> ids;
    // A view of a nested azimuth rule points at the real parent receipt.
    // The two standalone timing samples, if present, remain direct jobs.
    int parent=0,rule=0;
    size_t direct=8;
    std::string recipe,parentRecipe;
    PhiPilotPart()=default;
    PhiPilotPart(const std::array<std::string,8>& value):ids(value){}
    bool operator==(const PhiPilotPart& b)const{
        return ids==b.ids&&parent==b.parent&&rule==b.rule&&direct==b.direct
            &&recipe==b.recipe&&parentRecipe==b.parentRecipe;
    }
    const std::string& operator[](size_t i)const{return ids[i];}
    std::string& operator[](size_t i){return ids[i];}
};
using PhiPilotParts=std::vector<PhiPilotPart>;
#include "FullAutoPackedPhi.inc"

bool MatchPhiParts(const PhiPilotParts& parts,const unsigned* family,int rule,int count,
                   int depth,const std::vector<double>& x,bool withControls)const{
    if(parts.empty()||count<=0||!family)return false;
    const auto recipe=ExecutionHash(),emptyWeights=Hash("");
    int offset=0;
    for(const auto& ids:parts){
        if(ids.parent&&(ids.rule!=rule||ids.recipe!=recipe||ids.parentRecipe.empty()||
                ids.direct!=(family==validation?2u:0u)||rule<=0||ids.parent<rule||
                ids.parent%rule||((ids.parent/rule)&(ids.parent/rule-1))))return false;
        if(!ids.parent&&ids.direct!=8)return false;
        int length=0;
        for(size_t s=0;s<8;++s){
            const auto it=cache.find(ids[s]);
            if(it==cache.end())return false;
            const auto& j=it->second;
            if(!s)length=j.count;
            const bool nested=s>=ids.direct;
            if(j.hasControls!=withControls||j.offset!=offset||j.count!=length||length<=0
                    ||length>count-offset||(offset&&length!=offset)||j.paired||j.pairedDepth
                    ||j.depth!=depth||j.phi!=(nested?ids.parent:rule)||j.seed!=family[s]||j.mirrored!=mirror
                    ||j.inputAngles!=x||j.executionHash!=(nested?ids.parentRecipe:recipe)||j.block!=kernel.block
                    ||(nested&&j.assembled)
                    ||j.warp!=kernel.warp||j.pipeline!=kernel.pipeline||j.weightHash!=emptyWeights)
                return false;
        }
        offset+=length;
    }
    return offset==count;
}

bool ExtendPhiPilot(const PhiPilotParts& parts,const unsigned* family,int count,
                    int depth,const std::vector<double>& x)const{
    if(!incremental||!angularCache||go||!coherent||!args.IsCatched("rosette_joined")
            ||fixedPhi||args.IsCatched("fullauto_pilot")||config.adaptive.loadedFromFile
            ||!memoryMode||workerPolicy!="persistent"
            ||!kernelTrialNonce.empty()||phiCutoffPilot||measuringPhiMemory||shortPacketVerifying
            ||collecting||correctionExecuting||!angleBatchPilotRecipe.empty()||(controls&&!sharedMeans)
            ||count<1024||count>4096||(count&(count-1))||parts.empty()
            ||x.empty()||x.size()>257||depth<6
            ||(family!=training&&family!=validation))return false;
    const auto off=std::find(base.begin(),base.end(),"--cutoff-profile");
    if(off==base.end()||off+1==base.end()||off[1]!="off"||
            !MatchPhiParts(parts,family,phi,count/2,depth,x,controls))return false;
    for(size_t s=0;s<8;++s){
        if(std::find(seeds.begin(),seeds.end(),family[s])!=seeds.end())return false;
        // An older controller may have already dispatched full jobs, even
        // for only a subset of scrambles. Let Stage honour those receipts.
        for(const auto& item:SamplingCandidates(count,family[s],depth,0)){
            const auto& j=*item.second;
            if(SameSampling(j,count,family[s],depth)&&j.inputAngles==x)return false;
        }
    }
    return true;
}

// [0,m) + [m,2m) for ONE scramble. Collapse each dyadic pair before
// regression or computing ratios. The analytic expectation is a mean too.
// Never give the in-memory estimate a native identity, cost observation,
// complete.txt or a place in the production cache.
Job JoinPhiPilot(const PhiPilotParts& parts,size_t seed){
    Require(!parts.empty()&&seed<8,"invalid phi pilot parts");
    if(parts.size()==1)return PhiPilotView(parts.front(),seed);
    Job joined;
    for(const auto& part:parts){
        const auto j=PhiPilotView(part,seed);
        Require(j.offset==joined.count&&j.count>0&&(!joined.count||j.count==joined.count)
            &&j.matrix.size()==j.inputAngles.size()
            &&(!j.hasControls||j.controls.size()==j.matrix.size()),"invalid phi pilot interval");
        if(!joined.count){
            joined.inputAngles=j.inputAngles;joined.angles=j.angles;joined.phi=j.phi;
            joined.seed=j.seed;joined.depth=j.depth;joined.hasControls=j.hasControls;
            joined.matrix=j.matrix;joined.controls=j.controls;joined.rowRefinement=j.rowRefinement;
            joined.assembled=true;
        }else{
            Require(joined.seed==j.seed&&joined.depth==j.depth&&joined.phi==j.phi
                &&joined.hasControls==j.hasControls&&joined.inputAngles==j.inputAngles,
                "different phi pilot samples");
            if(j.rowRefinement.empty())joined.rowRefinement.clear();
            for(size_t i=0;i<j.matrix.size();++i){
                if(!joined.rowRefinement.empty())
                    joined.rowRefinement[i]=std::max(joined.rowRefinement[i],j.rowRefinement.at(i));
                for(size_t k=0;k<16;++k)
                    joined.matrix[i][k]=.5*joined.matrix[i][k]+.5*j.matrix[i][k];
                if(j.hasControls)for(size_t k=0;k<5;++k)
                    joined.controls[i][k]=.5*joined.controls[i][k]+.5*j.controls[i][k];
            }
        }
        joined.count+=j.count;
        joined.seconds+=std::max(1.e-6,j.seconds-j.controlSetup);
        joined.controlSetup=std::max(joined.controlSetup,j.controlSetup);
        joined.controlRefinement=std::max(joined.controlRefinement,j.controlRefinement);
    }
    joined.seconds+=joined.controlSetup;
    return joined;
}

std::vector<Job> PhiPilotStage(PhiPilotParts& parts,int count,const unsigned* family,int depth,
                               const std::vector<double>& x,const PackedPhi* pack=nullptr){
    const bool grow=ExtendPhiPilot(parts,family,count,depth,x);
    const int offset=grow?count/2:0;
    if(!grow)parts.clear();
    PhiPilotPart ids;
    auto jobs=pack&&pack->active?PackedPhiStage(*pack,ids,count-offset,family,depth,x,offset)
                                :Stage(count-offset,family,8,depth,x,false,false,offset);
    Require(jobs.size()==8,"wrong phi pilot scramble count");
    if(!ids.parent)for(size_t s=0;s<8;++s)ids[s]=jobs[s].identity;
    parts.push_back(ids);
    if(!grow&&!ids.parent)return jobs;
    Require(MatchPhiParts(parts,family,phi,count,depth,x,controls),"incompatible phi pilot intervals");
    if(!grow)return jobs;
    for(size_t s=0;s<8;++s)jobs[s]=JoinPhiPilot(parts,s);
    Log("phi_pilot_prefix",std::string("{\"family\":")+Quoted(family==training?"training":"validation")
        +",\"phi\":"+Number(phi)+",\"depth\":"+Number(depth)+",\"theta_rows\":"+Number(x.size())
        +",\"count_per_seed\":"+Number(count)+",\"offset\":"+Number(offset)
        +",\"suffix_per_seed\":"+Number(count-offset)+",\"scrambles\":8,\"reused_prefix_samples\":"+Number(offset*8)
        +",\"production_accuracy_accepted\":false}");
    return jobs;
}
