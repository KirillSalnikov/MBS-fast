// Kept separate from production sample identities. A parent with a larger N
// can reuse an earlier fast, balanced, or off child only for the SAME profile.
// Pointers refer to stable entries of the sampling index. The first matching
// part owns a direction. Only complete dyadic intervals can be combined.
struct CutoffWindow {
    std::vector<const Job*> parts;
    explicit operator bool()const{return !parts.empty();}
};
struct CutoffGrowth {
    Job target;
    CutoffWindow prefix;
    std::vector<std::string> command;
    // Index in the native array. New entries are appended after all
    // original children, so zero always means a two-window growth.
    size_t secondQuarter;
};
std::vector<std::string> CutoffWindowPhysics(const std::vector<std::string>& args)const{
    std::vector<std::string> physics;
    for(size_t i=0;i<args.size();++i){
        // Same two placement-only overrides as ApplyDispatchThreads. Never
        // elide --threads, pipeline, chunk, optical or sampling options.
        if(productivePadding&&dispatchThreads>0&&(args[i]=="--po-prepare-threads"||args[i]=="--analytic-mean-threads")){
            Require(i+1<args.size(),"missing dispatch thread count");++i;continue;
        }
        // An embedded prefix is a side output. Only full native matrices are
        // candidates here; targets requesting that side output are excluded below.
        if(args[i]=="--orientation-prefix-output"||args[i]=="--output"||args[i]=="--theta-grid-file"||args[i]=="--sobol-offset"||args[i]=="--analytic-control-weights"){++i;continue;}
        if(args[i]=="--no-text-reports")continue;
        if(args[i]=="--sobol-seed"){i+=2;continue;}
        physics.push_back(args[i]);
    }
    return physics;
}
using CutoffWeights=std::vector<std::array<double,2>>;
CutoffWeights CutoffWindowWeights(const std::vector<std::string>& cmd,const std::vector<double>& angles,const std::string& expected)const{
    CutoffWeights out(angles.size(),{{1.,1.}});
    const auto option=std::find(cmd.begin(),cmd.end(),"--analytic-control-weights");
    if(option==cmd.end()){Require(expected==Hash(""),"missing signed control recipe");return out;}
    Require(std::next(option)!=cmd.end(),"missing cutoff weights path");
    const auto text=Read(*std::next(option));Require(Hash(text)==expected,"signed control weights changed");
    std::istringstream file(text);std::string header;std::getline(file,header);
    double x,a,b;size_t row=0;
    while(row<angles.size()&&file>>x>>a>>b){
        if(x<angles[row])continue;
        Require(x==angles[row]&&std::isfinite(a)&&std::isfinite(b),"inconsistent signed control weights");
        out[row++]={{a,b}};
    }
    Require(row==angles.size(),"missing signed control weights");return out;
}
static std::string MixedNativeHalf(const Job& j){
    return Hash(j.identity+" exact mixed native first half v1");
}
CutoffWindow CutoffWindowSource(const Job& target,int count,const std::vector<std::string>& cmd){
    const auto original=CutoffWindowPhysics(cmd);
    auto actual=cmd;Job dispatch=target;
    // The worker records its final thread and pipeline arguments after its
    // optical request is assembled. Reproduce those choices without launching
    // a timing pilot or weakening comparison of the physical CLI parameters.
    ApplyDispatchThreads(dispatch,actual);
    ApplyAutomaticPreparation(dispatch,actual);
    const auto physics=CutoffWindowPhysics(actual);
    auto match=[&](const Job& s,bool project,const std::vector<double>& rows)->const Job*{
        // LowerView registers its derived result in the same-depth index. Always
        // enter through the native paired parent, including after restoration,
        // so an old view cannot bypass verification or the role of its source.
        if(s.folder==target.folder||s.folder==root+"/jobs/d"+s.identity)return nullptr;
        if(s.executionHash!=target.executionHash||s.pairedDepth!=(project?target.depth:target.pairedDepth)||s.hasControls!=target.hasControls||s.paired||
           s.block!=target.block||s.phi!=target.phi||s.warp!=target.warp||s.pipeline!=target.pipeline||s.mirrored!=target.mirrored||
           (!target.hasControls&&s.weightHash!=target.weightHash)||!std::includes(s.inputAngles.begin(),s.inputAngles.end(),rows.begin(),rows.end()))return nullptr;
        // An embedded prefix view's replay command is reconstructed for standalone
        // execution. Compare the original native invocation which wrote the view.
        // Confirm its unique parent and the exact count encoded in the view ID.
        std::string commandFolder=s.folder;
        if(s.assembled&&s.folder==root+"/jobs/v"+s.identity){
            std::istringstream parents(Read(s.folder+"/angular_sources.tsv"));
            std::string parent,extra;
            if(!std::getline(parents,parent)||std::getline(parents,extra))return nullptr;
            const auto tab=parent.find('\t');
            if(tab==std::string::npos)return nullptr;
            const auto path=parent.substr(0,tab);
            if(path.compare(0,root.size()+7,root+"/jobs/c")!=0)return nullptr;
            const auto id=path.substr(root.size()+7);
            if(Hash(id+"\nembedded cutoff prefix v1 "+Number(s.count))!=s.identity)return nullptr;
            commandFolder=path;
        }
        std::istringstream input(Read(commandFolder+"/command.args"));std::string name;
        if(!std::getline(input,name))return nullptr;
        if(name!=exe&&!(productivePadding&&certifiedCutoffOrigin&&
           (name==compatibleBinary||certifiedCutoffSources.count(name))))return nullptr;
        std::vector<std::string> saved;while(std::getline(input,name))saved.push_back(name);
        if(project){
            // Only project a native paired child or its authenticated native prefix.
            // Other assembled jobs can carry replay commands from production.
            if(s.folder!=root+"/jobs/c"+s.identity&&s.folder!=root+"/jobs/v"+s.identity)return nullptr;
            if(s.assembled&&s.folder!=root+"/jobs/v"+s.identity)return nullptr;
            const auto stem=s.folder+"/result/result_depth"+Number(target.depth);
            if(!Exists(stem+"_integrals_revision.txt")||Read(stem+"_integrals_revision.txt")!="paired_extinction_v1\n")return nullptr;
            auto pair=std::find(saved.begin(),saved.end(),"--paired-depth");
            if(pair==saved.end()||std::next(pair)==saved.end()||*std::next(pair)!=Number(target.depth))return nullptr;
            saved.erase(pair,pair+2);
            auto maxDepth=std::find(saved.begin(),saved.end(),"--max-reflections");
            auto sobol=std::find(saved.begin(),saved.end(),"--sobol-seed");
            if(maxDepth==saved.end()||std::next(maxDepth)==saved.end()||*std::next(maxDepth)!=Number(s.depth)
                ||sobol==saved.end()||saved.end()-sobol<3||sobol[2]!=Number(s.seed))return nullptr;
            maxDepth[1]=Number(target.depth);sobol[1]=Number(count);
            auto prefix=std::find(saved.begin(),saved.end(),"--orientation-prefix-output");
            if(prefix!=saved.end()){
                if(std::next(prefix)==saved.end())return nullptr;
                saved.erase(prefix,prefix+2);
            }
        }
        const auto previous=CutoffWindowPhysics(saved);
        if(previous!=physics&&!(s.assembled&&previous==original))return nullptr;
        if(target.hasControls&&CutoffWindowWeights(saved,rows,s.weightHash)!=CutoffWindowWeights(cmd,rows,target.weightHash))return nullptr;
        const Job* candidate=&s;
        if(project){
            std::set<std::string> verified;ValidateStoredJob(s.folder,verified);
            const auto view=LowerView(s,target.depth,false,&saved);
            candidate=&cache.at(view.identity);
        }
        // A legacy table only proves the maximum on its original grid.
        // Growing a window has a fresh suffix on the target grid; an equal
        // window must already prove the bound for every retained direction.
        if(target.hasControls&&candidate->inputAngles!=target.inputAngles
                &&!AnalyticFacetAverage::IndependentRefinementRows())return nullptr;
        if(count==target.count&&target.hasControls&&candidate->inputAngles!=target.inputAngles){
            if(Payload(*candidate)->rowRefinement.empty())return nullptr;
            if(target.pairedDepth&&LowerView(*candidate,target.pairedDepth).rowRefinement.empty())return nullptr;
        }
        return candidate;
    };
    const auto& candidates=SamplingCandidates(count,target.seed,target.depth,target.offset);
    for(const auto& item:candidates)
        if(const auto* found=match(*item.second,false,target.inputAngles))return {{found}};
    // Skip whole depth buckets, regardless of the number of saved offsets.
    if(reuseCutoffDepth&&depthSharing&&depthVerified&&!target.pairedDepth&&!target.paired){
        for(auto it=samplingIndex.upper_bound(SamplingSlot(count,target.seed,target.depth,INT_MAX));
            it!=samplingIndex.end()&&it->first[0]==uint64_t(count)&&it->first[1]==target.seed;){
            const int depth=int(it->first[2]);
            for(const auto& item:SamplingCandidates(count,target.seed,depth,target.offset))
                if(const auto* found=match(*item.second,true,target.inputAngles))return {{found}};
            it=samplingIndex.upper_bound(SamplingSlot(count,target.seed,depth,INT_MAX));
        }
    }
    // Short refinements often straddle previous angular packets. Prefer
    // sources of one length. A singleton refinement also has an anchor:
    // it may already have the complete N rows but no stored half. In that
    // case keep the full row intact and extend only the other rows.
    if(!productivePadding||target.pairedDepth||target.paired||target.inputAngles.size()<2||
        target.inputAngles.size()>256||candidates.empty())return {};
    const bool allowComplete=2LL*count==target.count&&count>=64&&coherent&&!go&&
        !depthSharing&&(!target.hasControls||sharedMeans)&&CanGrowCutoffQuarter(target,cmd);
    const bool allowHalf=4LL*count==target.count&&count>=128&&ShareCutoffSlices()&&
        CanGrowCutoffQuarter(target,cmd);
    if(candidates.size()<2&&!allowComplete&&!allowHalf)return {};
    CutoffWindow covered;
    const size_t maxParts=automaticJoinedRosette&&StagedCutoff()&&target.inputAngles.size()<=128?128:32;
    auto remaining=target.inputAngles;
    std::vector<double> common,next;
    const auto append=[&](const JobBucket& bucket){
        for(const auto& item:bucket){
            if(covered.parts.size()>=maxParts)break;
            const auto& s=*item.second;
            if(s.executionHash!=target.executionHash||s.pairedDepth||
                    (s.folder!=root+"/jobs/c"+s.identity&&s.folder!=root+"/jobs/v"+s.identity))continue;
            common.clear();
            std::set_intersection(remaining.begin(),remaining.end(),s.inputAngles.begin(),s.inputAngles.end(),std::back_inserter(common));
            if(common.empty()||!match(s,false,common))continue;
            covered.parts.push_back(&s);
            if(common.size()==remaining.size())return true;
            next.clear();
            std::set_difference(remaining.begin(),remaining.end(),common.begin(),common.end(),std::back_inserter(next));
            remaining.swap(next);
        }
        return false;
    };
    if(append(candidates))return covered;
    // A verified half is always first in a twofold growth. A complete
    // source already represents the integral over the whole interval.
    if(allowComplete&&!covered.parts.empty()&&
       append(SamplingCandidates(target.count,target.seed,target.depth,target.offset)))return covered;
    // Some rows grew directly to N/2, others only have N/4. The nested
    // commit below builds a common first half before adding the last half.
    // A flat provenance list here would count the second quarter twice.
    if(allowHalf&&!covered.parts.empty()){
        // A usable completed half would have matched the preceding N/2
        // lookup. Never overwrite an incompatible or unindexed receipt.
        const auto half=MixedNativeHalf(target);
        if(!cache.count(half)&&!Exists(root+"/jobs/c"+half+"/complete.txt")&&
           append(SamplingCandidates(target.count/2,target.seed,target.depth,target.offset)))return covered;
    }
    return {};
}
Job CutoffWindowRows(const Job& source,const std::vector<double>& x){
    std::set<std::string> visited;ValidateStoredJob(source.folder,visited);
    auto s=Materialize(source);if(s.angles==x)return s;
    Matrix selected;selected.reserve(x.size());std::vector<std::array<double,5>> cv;
    std::vector<double> bounds;
    for(double t:x){auto at=std::lower_bound(s.inputAngles.begin(),s.inputAngles.end(),t);
        Require(at!=s.inputAngles.end()&&*at==t,"cutoff child missing requested angle");const size_t index=at-s.inputAngles.begin();selected.push_back(s.matrix[index]);if(s.hasControls)cv.push_back(s.controls.at(index));
        if(!s.rowRefinement.empty())bounds.push_back(s.rowRefinement.at(index));}
    if(!bounds.empty())s.controlRefinement=*std::max_element(bounds.begin(),bounds.end());
    s.rowRefinement.swap(bounds);
    s.matrix.swap(selected);s.controls.swap(cv);s.angles=x;return s;
}
Job JoinCutoffRows(const CutoffWindow& window,const Job& target,std::vector<bool>& complete){
    const auto& x=target.inputAngles;
    Job out;out.matrix.resize(x.size());out.angles=out.inputAngles=x;
    out.hasControls=target.hasControls;
    if(out.hasControls){out.controls.resize(x.size());out.rowRefinement.resize(x.size());}
    std::vector<bool> filled(x.size(),false);
    std::set<std::string> visited;
    for(const Job* source:window.parts){
        ValidateStoredJob(source->folder,visited);
        const auto part=Payload(*source);
        out.controlSetup+=part->controlSetup;
        // Model one interval, even if it came from multiple angular grids.
        // A retained full row already includes the suffix. Charging it as
        // a half would count that same interval a second time downstream.
        if(source->count==window.parts.front()->count)
            out.seconds=std::max(out.seconds,part->seconds);
        for(size_t r=0;r<x.size();++r){
            if(filled[r])continue;
            auto at=std::lower_bound(part->inputAngles.begin(),part->inputAngles.end(),x[r]);
            if(at==part->inputAngles.end()||*at!=x[r])continue;
            const auto idx=at-part->inputAngles.begin();
            complete[r]=source->count==target.count;
            out.matrix[r]=part->matrix.at(idx);
            if(out.hasControls){
                out.controls[r]=part->controls.at(idx);
                if(part->rowRefinement.empty())out.rowRefinement.clear();
                if(!out.rowRefinement.empty())out.rowRefinement[r]=part->rowRefinement.at(idx);
            }
            filled[r]=true;
        }
    }
    Require(std::find(filled.begin(),filled.end(),false)==filled.end(),"incomplete native cutoff window");
    if(!out.rowRefinement.empty())out.controlRefinement=*std::max_element(out.rowRefinement.begin(),out.rowRefinement.end());
    return out;
}
// During a 4x growth some rows may already have the half window, others
// only the quarter. Preserve dyadic native counts and absolute Sobol
// offsets. The missing second quarter and last half are independently
// checkpointable. Neither may publish a partial parent on its own.
bool CanGrowCutoffQuarter(const Job& j,const std::vector<std::string>& cmd)const{
    return productivePadding&&automaticJoinedRosette&&StagedCutoff()&&!j.paired&&!j.pairedDepth&&
           j.count>=256&&(j.count&(j.count-1))==0&&j.offset>=0&&j.offset<=INT_MAX-j.count&&
           j.inputAngles.size()<=128&&std::find(cmd.begin(),cmd.end(),"--haar-alpha")!=cmd.end();
}
#include "FullAutoCutoffSlices.inc"
// The staged estimator already requests both B_m and B_64 for a given
// parent. Use B_64 as a live dependency of B_m only for an exact match.
// The signed B_64 term keeps its own durable native output.
bool CanFeedBalancedWindow(const Job& b,const std::vector<std::string>& bc,
                           const Job& k,const std::vector<std::string>& kc)const{
    if((b.count!=128&&b.count!=256)||k.count!=64||b.offset||k.offset||
       b.paired||k.paired||b.pairedDepth||k.pairedDepth||b.assembled||k.assembled||
       b.inputAngles.size()<2||b.inputAngles.size()>64||b.inputAngles!=k.inputAngles||
       b.seed!=k.seed||b.depth!=k.depth||b.executionHash!=k.executionHash||
       b.phi!=k.phi||b.block!=k.block||b.warp!=k.warp||b.pipeline!=k.pipeline||
       b.mirrored!=k.mirrored||b.hasControls!=k.hasControls||b.weightHash!=k.weightHash||
       b.folder!=root+"/jobs/c"+b.identity||k.folder!=root+"/jobs/c"+k.identity)return false;
    // Both commands are fresh children of one parent. They must match
    // byte for byte except for sample count and output directory.
    auto expected=bc;
    const auto n=std::find(expected.begin(),expected.end(),"--sobol-seed");
    const auto dest=std::find(expected.begin(),expected.end(),"--output");
    const auto profile=std::find(expected.begin(),expected.end(),"--cutoff-profile");
    if(expected.end()-n<3||n[1]!=Number(b.count)||n[2]!=Number(b.seed)||
       expected.end()-dest<2||dest[1]!=b.folder+"/result"||
       expected.end()-profile<2||profile[1]!="balanced"||
       std::find(bc.begin(),bc.end(),"--haar-alpha")==bc.end()||
       std::find(bc.begin(),bc.end(),"--sobol-offset")!=bc.end()||
       std::find(bc.begin(),bc.end(),"--orientation-prefix-output")!=bc.end())return false;
    n[1]=Number(k.count);dest[1]=k.folder+"/result";
    return expected==kc;
}
void PlanCutoffGrowth(std::vector<Job>& jobs,std::vector<std::vector<std::string>>& commands,
                      std::vector<size_t>& launch,std::map<size_t,CutoffGrowth>& growth,
                      const std::map<size_t,size_t>& balanced){
    if(!extendCutoffChild||!coherent||(controls&&!sharedMeans)||go)return;
    std::vector<size_t> pending;size_t aliases=0,savedSamples=0,quarters=0;
    auto suffix=[&](size_t i,int count,const std::string& tag){
        auto& j=jobs[i];auto& cmd=commands[i];
        j.count=count;j.offset+=count;j.identity=Hash(j.identity+tag);
        j.folder=root+"/jobs/h"+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";
        for(size_t k=0;k<cmd.size();++k){
            if(cmd[k]=="--sobol-seed")cmd[k+1]=Number(j.count);
            if(cmd[k]=="--output")cmd[k+1]=j.folder+"/result";
            if(cmd[k]=="--sobol-offset"){cmd.erase(cmd.begin()+k,cmd.begin()+k+2);--k;}
        }
        cmd.push_back("--sobol-offset");cmd.push_back(Number(j.offset));
        if(cache.count(j.identity)){j=Materialize(cache.at(j.identity));return;}
        if(Exists(j.folder+"/complete.txt")){std::set<std::string> seen;ValidateStoredJob(j.folder,seen);
            std::istringstream marker(Read(j.folder+"/complete.txt"));std::string key;marker>>key>>j.seconds;
            Require(key==j.identity,"cutoff suffix identity changed");j=Load(j);CacheJob(j);return;}
        if(RestoreCutoffSlice(j,cmd)){++aliases;savedSamples+=count;return;}
        if(Exists(j.folder+"/worker.pid"))Require(!WorkerAlive(j.folder+"/worker.pid"),"cutoff suffix still running");
        pending.push_back(i);
    };
    for(size_t i:launch){auto& j=jobs[i];auto& cmd=commands[i];
        // Only raw correction legs. A standalone direct, paired output, or
        // embedded prefix has a different output contract.
        if(j.folder.compare(0,root.size()+7,root+"/jobs/c")!=0||j.paired||
            std::find(cmd.begin(),cmd.end(),"--orientation-prefix-output")!=cmd.end()){
            pending.push_back(i);continue;
        }
        const auto equal=CutoffWindowSource(j,j.count,cmd);
        if(equal){
            if(equal.parts.size()==1&&equal.parts.front()->inputAngles==j.inputAngles)
                j=CutoffWindowRows(*equal.parts.front(),j.inputAngles);
            else j=CommitCutoffGrowth(CutoffGrowth{j,equal,cmd,0},nullptr);
            ++aliases;savedSamples+=j.count;continue;
        }
        const int half=j.count/2;
        auto source=half>=64&&half*2==j.count?CutoffWindowSource(j,half,cmd):CutoffWindow{};
        if(!source&&CanGrowCutoffQuarter(j,cmd))source=CutoffWindowSource(j,j.count/4,cmd);
        if(!source&&!balanced.count(i)){pending.push_back(i);continue;}
        // Prefer a complete cached window. An empty prefix instead means
        // "await this recipe's native B_64", never a zero approximation.
        const int saved=source?source.parts.front()->count:64;
        const size_t extra=saved==half?0:jobs.size();
        const auto& step=growth.emplace(i,CutoffGrowth{j,std::move(source),cmd,extra}).first->second;
        if(extra){
            ++quarters;
            // jobs and commands may reallocate. Only use the stable map
            // entry and integer indices after appending the second quarter.
            jobs.push_back(step.target);commands.push_back(step.command);
            suffix(extra,saved," exact native second quarter v1");
        }
        suffix(i,half," exact native second half v1");
        savedSamples+=saved;
    }
    launch.swap(pending);
    if(savedSamples)Log("cutoff_child_growth","{\"exact_windows_reused\":"+Number(aliases)+",\"half_windows_reused\":"+Number(growth.size()-quarters)+",\"quarter_windows_reused\":"+Number(quarters)+",\"saved_native_orientations\":"+Number(savedSamples)+"}");
}
Job CommitCutoffGrowth(const CutoffGrowth& g,const Job* suffix,const Job* quarter=nullptr,
                       const Job* unprunedLevel=nullptr){
    Job j=g.target;
    // A null suffix is a projection of a whole source onto fewer directions.
    // Both depths and the integral provenance then refer to that same source.
    const bool extend=suffix!=nullptr;
    const auto& parts=g.prefix.parts;
    Require(!parts.empty()&&(parts.size()==1||!j.pairedDepth),"incomplete or paired cutoff union");
    const auto& prefix=*parts.front();
    const auto sourceHash=unprunedLevel?WideLevelSourceHash(*unprunedLevel,g,suffix,quarter):j.executionHash;
    for(const Job* p:parts)
        Require(p->hasControls==j.hasControls&&p->pairedDepth==j.pairedDepth&&p->offset==j.offset&&
                p->seed==j.seed&&p->depth==j.depth&&p->executionHash==sourceHash&&
                (p->count==(extend?prefix.count:j.count)||(extend&&!j.pairedDepth&&
                    p->count==(quarter?j.count/2:j.count)&&CanGrowCutoffQuarter(j,g.command))),
                "incompatible native cutoff prefix");
    auto checkWindow=[&](const Job& part,int n){
        Require(n>0&&part.count==n&&part.offset==j.offset+n&&part.depth==j.depth&&
                part.pairedDepth==j.pairedDepth&&part.seed==j.seed&&part.executionHash==sourceHash&&
                part.hasControls==j.hasControls,"incompatible native cutoff suffix");
        if(part.inputAngles!=j.inputAngles){
            Require(ShareCutoffSlices()&&IsCutoffSlice(part)&&part.phi==j.phi&&part.block==j.block&&
                    part.warp==j.warp&&part.pipeline==j.pipeline&&part.mirrored==j.mirrored&&
                    std::includes(part.inputAngles.begin(),part.inputAngles.end(),j.inputAngles.begin(),j.inputAngles.end())
                    &&(!j.hasControls||!part.rowRefinement.empty()),"incompatible native cutoff rows");
        }
    };
    Require(bool(g.secondQuarter)==bool(quarter),"missing native second quarter");
    if(quarter){
        Require(extend&&prefix.count*4LL==j.count&&CanGrowCutoffQuarter(j,g.command),"invalid fourfold cutoff growth");
        checkWindow(*quarter,prefix.count);
    }else if(extend)Require(prefix.count*2LL==j.count,"invalid twofold cutoff growth");
    if(extend)checkWindow(*suffix,j.count/2);
    if(quarter&&parts.back()->count==j.count/2){
        // A first-half estimate is a normal two-window union: retain the
        // existing N/2 rows and add [N/4,N/2) only to the shorter estimates.
        // Its own complete marker lets recovery reuse it even between the
        // two commits. IntegralReader always sees a disjoint cover at each
        // level of the dependency graph, including on older controllers.
        Require(ShareCutoffSlices()&&j.count>=512&&parts.size()>1&&
                std::all_of(parts.begin(),parts.end(),[&](const Job* p){
                    return p->count==prefix.count||p->count==j.count/2;}),
                "invalid mixed native cutoff prefixes");
        Job half=j;half.count/=2;
        half.identity=MixedNativeHalf(j);
        half.folder=root+"/jobs/c"+half.identity;
        half.data=half.folder+"/result/result.dat";
        half.summary=half.folder+"/result/result_analytic_facets.tsv";
        auto cmd=g.command;
        const auto n=std::find(cmd.begin(),cmd.end(),"--sobol-seed");
        const auto out=std::find(cmd.begin(),cmd.end(),"--output");
        Require(n!=cmd.end()&&cmd.end()-n>=3&&out!=cmd.end()&&cmd.end()-out>=2&&
                n[1]==Number(j.count)&&out[1]==j.folder+"/result","invalid mixed prefix replay command");
        n[1]=Number(half.count);out[1]=half.folder+"/result";
        Require(!cache.count(half.identity)&&!Exists(half.folder+"/complete.txt"),
                "mixed native half already present outside the validated sampling index");
        const auto joined=CommitCutoffGrowth({half,g.prefix,cmd,0},quarter);
        Log("cutoff_mixed_prefix","{\"depth\":"+Number(j.depth)+",\"seed\":"+Number(j.seed)+
            ",\"count\":"+Number(j.count)+",\"rows\":"+Number(j.inputAngles.size())+
            ",\"saved_native_orientations\":"+Number(prefix.count)+"}");
        return CommitCutoffGrowth({j,{{&joined}},g.command,0},suffix);
    }
    auto meanAt=[&](int depth){
        const auto view=[&](const Job& src){return CutoffWindowRows(depth==j.depth?src:LowerView(src,depth),j.inputAngles);};
        std::vector<bool> complete(j.inputAngles.size(),false);
        Job left=parts.size()==1?view(prefix):JoinCutoffRows(g.prefix,j,complete);
        if(!extend){
            Require(!j.hasControls||!left.rowRefinement.empty(),"missing projected analytic bound");
            return left;
        }
        const auto right=view(*suffix);
        const auto middle=quarter?view(*quarter):Job{};
        for(size_t r=0;r<left.matrix.size();++r){
            if(complete[r])continue;
            if(quarter){
                for(int k=0;k<16;++k)left.matrix[r][k]=.5*left.matrix[r][k]+.5*middle.matrix[r][k];
                if(j.hasControls)for(int k=0;k<5;++k)left.controls[r][k]=.5*left.controls[r][k]+.5*middle.controls[r][k];
            }
            for(int k=0;k<16;++k)left.matrix[r][k]=.5*left.matrix[r][k]+.5*right.matrix[r][k];
            if(j.hasControls)for(int k=0;k<5;++k)left.controls[r][k]=.5*left.controls[r][k]+.5*right.controls[r][k];
        }
        // The right view selects exactly the target theta rows. The shared
        // analytic reference defines the bound as their maximum, independent
        // of the orientation window. A larger source grid can have a larger maximum.
        left.controlRefinement=right.controlRefinement;
        left.rowRefinement=right.rowRefinement;
        left.controlSetup+=right.controlSetup+middle.controlSetup;
        return left;
    };
    const auto upper=meanAt(j.depth);Job lower;if(j.pairedDepth)lower=meanAt(j.pairedDepth);
    j.angles=j.inputAngles;j.assembled=true;j.seconds=upper.seconds+(extend?suffix->seconds:0.)+(quarter?quarter->seconds:0.);
    const auto weights=CutoffWindowWeights(g.command,j.inputAngles,j.weightHash);
    auto publish=[&](const Job& view,const std::string& stem){
        WriteMatrix(stem+".dat",j.angles,view.matrix);
        if(!j.hasControls)return;
        std::ostringstream os;os<<std::setprecision(17)<<"theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight";
        if(!view.rowRefinement.empty())os<<"\trow_refinement";
        os<<'\n';
        for(size_t r=0;r<j.angles.size();++r){
            const auto& c=view.controls[r];const auto& w=weights[r];os<<j.angles[r];
            for(double v:c)os<<'\t'<<v;
            os<<'\t'<<c[0]-w[0]*c[3]-w[1]*c[4]<<'\t'<<view.matrix[r][0]<<'\t'<<view.controlRefinement<<'\t'<<view.controlSetup<<'\t'<<w[0]<<'\t'<<w[1];
            if(!view.rowRefinement.empty())os<<'\t'<<view.rowRefinement.at(r);
            os<<'\n';
        }
        Atomic(stem+"_analytic_facets.tsv",os.str());
    };
    Directory(j.folder+"/result");
    {DerivedFileBatch files(j.folder,PrepareDerivedPublication(),false);
        publish(upper,j.folder+"/result/result");
        std::ostringstream command;command<<exe<<'\n';for(const auto& arg:g.command)command<<arg<<'\n';Atomic(j.folder+"/command.args",command.str());
        const bool mixed=extend&&parts.back()->count==j.count;
        Atomic(j.folder+"/stdout.log",std::string(mixed?"Complete angular rows retained. Other rows use two disjoint native cutoff windows.":quarter?"Exact mean of three disjoint native cutoff windows with weights 1/4, 1/4 and 1/2.":extend?"Exact mean of two disjoint native cutoff windows.":"Exact direction subset of a native cutoff window.")+"\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
        const auto origin=[](const Job& part){return part.folder+"\t"+FileHash(part.folder+"/complete.txt")+"\n";};
        std::string sources;
        for(const auto* part:parts)sources+=origin(*part);
        if(quarter)sources+=origin(*quarter);
        if(extend)sources+=origin(*suffix);
        Atomic(j.folder+"/angular_sources.tsv",sources);
        std::string lowerIntegrity;
        if(j.pairedDepth){
            const auto path=j.folder+"/result/result_depth"+Number(j.pairedDepth)+".dat";
            const auto stem=path.substr(0,path.size()-4);
            publish(lower,stem);
            std::string manifest=path+" "+FileHash(path)+"\n";
            if(j.hasControls){const auto cv=stem+"_analytic_facets.tsv";manifest+=cv+" "+FileHash(cv)+"\n";}
            Atomic(j.folder+"/integral_outputs.fnv",manifest);
            lowerIntegrity=" "+Hash(manifest);
        }
        PublishDerivedComplete(j,j.identity+" "+Number(j.seconds)+" "+FileHash(j.data)+" "+(j.hasControls?FileHash(j.summary):"none")+" "+Hash(sources)+lowerIntegrity+"\n",files);
    }
    std::set<std::string> seen;ValidateStoredJob(j.folder,seen);j.matrix.clear();j.angles.clear();j.controls.clear();j=Load(j);CacheJob(j);
    if(parts.size()>1)Log("cutoff_window_union","{\"parts\":"+Number(parts.size())+",\"angles\":"+Number(j.inputAngles.size())
        +",\"retained_full_rows\":"+std::string(extend&&parts.back()->count==j.count?"true":"false")
        +",\"seed\":"+Number(j.seed)+",\"offset\":"+Number(j.offset)+",\"depth\":"+Number(j.depth)
        +",\"saved_native_orientations\":"+Number(prefix.count)+",\"suffix\":"+Number(j.count-prefix.count)+"}");
    return j;
}
