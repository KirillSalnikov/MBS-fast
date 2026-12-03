#define main cutoff_correction_probe_main
#include "fullauto_cutoff_correction_probe.cpp"
#undef main

int main(int argc,char** argv){
    try{
        Require(argc==3,"OUTPUT BINARY");
        ArgPP args;
        RunConfig config;
        const std::string root=argv[1],binary=argv[2];
        auto setup=[&](Engine& engine){
            Setup(engine,root,binary,false,false);
            engine.cutoffPolicy="staged";
            engine.balancedCorrection=true;
            engine.WarmCache();
        };
        Engine e(args,config);
        setup(e);
        const int offset=2048;
        auto run=[&](Engine& engine){
            return engine.DirectStage(1024,engine.seeds.data(),1,8,engine.theta,true,false,offset).at(0);
        };
        const Job parent=run(e);
        const auto originalSources=Read(parent.folder+"/cutoff_sources.tsv");
        std::istringstream rows(Read(parent.folder+"/cutoff_sources.tsv"));
        std::vector<std::string> folders;
        int depth,sign;
        std::string folder;
        while(rows>>depth>>sign>>folder)folders.push_back(folder);
        Require(folders.size()==5,"expected five signed sources");
        const auto& balanced=*e.folderIndex.at(folders[1]);
        const auto& prefix=*e.folderIndex.at(folders[4]);
        Require(balanced.count==128&&prefix.count==64&&prefix.assembled,"missing native balanced prefix");
        Require(Read(prefix.folder+"/angular_sources.tsv").find(balanced.folder+'\t')==0,"wrong balanced parent");
        Require(Read(balanced.folder+"/command.args").find("\n--cutoff-profile\nbalanced\n")!=std::string::npos,"wrong native cutoff profile");
        // Lose the view and its parent immediately before their commits. Both
        // must be reconstructed from durable sources without running a worker.
        for(const auto& path:{parent.folder,prefix.folder})
            Require(std::remove((path+"/complete.txt").c_str())==0,"cannot remove test marker");
        DropUncommittedJournalJobs(root,{parent.folder,prefix.folder});
        Engine restored(args,config);
        setup(restored);
        restored.forbidNativeWork=true;
        const auto recovered=run(restored);
        Require(recovered.matrix==parent.matrix,"recovery changed staged matrix");
        Require(Read(recovered.folder+"/cutoff_sources.tsv")==originalSources,"recovery changed sources");
        std::cout<<"PASS balanced prefix reused same-scramble native data and recovered without a worker\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
