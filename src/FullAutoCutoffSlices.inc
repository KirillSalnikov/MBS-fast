// One Sobol interval can be the second half of a doubling and the second
// quarter of a fourfold refinement. Both jobs have already been requested.
// Only their angular grids differ. Run the union once, then let each original
// parent select its own rows. The durable source is the native worker itself.
using CutoffSlices=std::map<size_t,std::vector<size_t>>;

bool ShareCutoffSlices()const{
    return productivePadding&&automaticJoinedRosette&&StagedCutoff()&&coherent&&!go&&
           !depthSharing&&thetaPhi.empty()&&dispatchThreads>0&&
           (!controls||(sharedMeans&&AnalyticFacetAverage::IndependentRefinementRows()));
}
bool IsCutoffSlice(const Job& j)const{
    return !j.paired&&!j.pairedDepth&&!j.assembled&&j.count>=64&&j.offset==j.count&&
           j.inputAngles.size()>=2&&j.inputAngles.size()<=64&&
           j.folder==root+"/jobs/h"+j.identity;
}
// A checkpoint can contain the shared worker while only one of its parents
// has been published. The next batch may no longer have the other member.
bool RestoreCutoffSlice(Job& j,const std::vector<std::string>& command){
    if(!ShareCutoffSlices()||!IsCutoffSlice(j)||
       SamplingCandidates(j.count,j.seed,j.depth,j.offset).empty())return false;
    const auto window=CutoffWindowSource(j,j.count,command);
    if(window.parts.size()!=1)return false;
    const Job& hit=*window.parts.front();
    if(!IsCutoffSlice(hit))return false;
    std::set<std::string> seen;
    ValidateStoredJob(hit.folder,seen);
    j=Materialize(hit);
    return true;
}
void PrepareCutoffSlice(const Job& j,size_t index){
    if(j.folder!=root+"/jobs/h"+j.identity)return;
    Directory(j.folder);
    if(Exists(j.folder+"/worker.pid"))
        Require(!WorkerAlive(j.folder+"/worker.pid"),"cutoff suffix still running");
    if(Exists(j.folder+"/result"))
        Require(RenamePath(j.folder+"/result",j.folder+"/result_incomplete_"
                +Number(getpid())+"_"+Number(index))==0,"cannot preserve incomplete cutoff suffix");
}

CutoffSlices PackCutoffSlices(std::vector<Job>& jobs,std::vector<std::vector<std::string>>& commands,
                               std::vector<size_t>& launch){
    CutoffSlices slices;
    if(launch.size()<2||!ShareCutoffSlices())return slices;
    // Keep all switches except the three paths which we rebuild. In
    // particular, signed legs, offsets, seeds, depth and phi never mix.
    std::map<std::vector<std::string>,std::vector<size_t>> groups;
    for(size_t i:launch){
        const auto& j=jobs[i];
        if(!IsCutoffSlice(j)||j.hasControls!=controls)continue;
        const auto& cmd=commands[i];
        std::vector<std::string> key{j.executionHash,Number(j.seed),Number(j.depth),Number(j.count),
            Number(j.phi),Number(j.block),j.warp,Number(j.pipeline),Number(j.mirrored)};
        bool grid=false,output=false,eligible=false;
        for(size_t a=0;a<cmd.size();++a){
            const auto& arg=cmd[a];
            if(arg=="--orientation-prefix-output"){eligible=false;break;}
            if(arg=="--haar-alpha")eligible=true;
            key.push_back(arg);
            if(arg=="--theta-grid-file"||arg=="--output"||arg=="--analytic-control-weights"){
                grid|=arg=="--theta-grid-file";output|=arg=="--output";
                Require(++a<cmd.size(),"missing native interval path");
            }
        }
        if(eligible&&grid&&output)groups[key].push_back(i);
    }
    std::set<size_t> omitted;
    size_t pairs=0;long long saved=0;
    for(const auto& item:groups){
        const auto& slots=item.second;
        if(slots.size()!=2)continue;
        const size_t first=slots[0],second=slots[1];
        const auto& a=jobs[first];const auto& b=jobs[second];
        if(!controls&&(a.weightHash!=b.weightHash||a.weightHash!=Hash("")))continue;
        auto x=a.inputAngles;
        x.insert(x.end(),b.inputAngles.begin(),b.inputAngles.end());
        std::sort(x.begin(),x.end());x.erase(std::unique(x.begin(),x.end()),x.end());
        if(x.size()>64||x.size()>size_t(maxTheta))continue;
        Job combined=a;combined.inputAngles=x;
        combined.identity=Hash("common native interval v1\n"+std::min(a.identity,b.identity)
                               +"\n"+std::max(a.identity,b.identity));
        combined.folder=root+"/jobs/h"+combined.identity;
        combined.data=combined.folder+"/result/result.dat";
        combined.summary=combined.folder+"/result/result_analytic_facets.tsv";
        auto command=commands[first];
        const auto weightsFile=WriteWeights(x);
        const auto option=std::find(command.begin(),command.end(),"--analytic-control-weights");
        if((option==command.end())!=weightsFile.empty())continue;
        if(!weightsFile.empty())*std::next(option)=weightsFile;
        combined.weightHash=Hash(weightsFile.empty()?"":Read(weightsFile));
        if(controls){
            bool match=true;
            for(size_t i:slots){
                const auto& rows=jobs[i].inputAngles;
                if(CutoffWindowWeights(command,rows,combined.weightHash)!=
                   CutoffWindowWeights(commands[i],rows,jobs[i].weightHash))match=false;
            }
            if(!match)continue;
        }
        // A pre-existing incompatible result must never be replaced. A
        // compatible committed interval was already found by the lookup.
        if(cache.count(combined.identity)||Exists(combined.folder+"/complete.txt"))continue;
        std::ostringstream coordinates;
        for(double t:x)coordinates<<Number(t)<<'\n';
        const auto grid=root+"/theta_"+Hash(coordinates.str())+".csv";
        Atomic(grid,coordinates.str());
        *std::next(std::find(command.begin(),command.end(),"--theta-grid-file"))=grid;
        *std::next(std::find(command.begin(),command.end(),"--output"))=combined.folder+"/result";
        ++pairs;saved+=combined.count;
        Log("cutoff_shared_interval","{\"offset\":"+Number(combined.offset)+",\"count\":"+Number(combined.count)
            +",\"seed\":"+Number(combined.seed)+",\"depth\":"+Number(combined.depth)+",\"phi\":"+Number(combined.phi)
            +",\"first_rows\":"+Number(a.inputAngles.size())+",\"second_rows\":"+Number(b.inputAngles.size())
            +",\"union_rows\":"+Number(x.size())+",\"source\":"+Quoted(combined.folder)+"}");
        jobs[first]=std::move(combined);commands[first]=std::move(command);
        slices.emplace(first,slots);omitted.insert(second);
    }
    if(pairs){
        launch.erase(std::remove_if(launch.begin(),launch.end(),[&](size_t i){return omitted.count(i);}),launch.end());
        Log("cutoff_shared_batch","{\"workers_avoided\":"+Number(pairs)+",\"saved_native_orientations\":"+Number(saved)+"}");
    }
    return slices;
}
