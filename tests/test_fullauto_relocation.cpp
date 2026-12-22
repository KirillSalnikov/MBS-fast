#include "FullAutoRelocation.h"
#include "FullAutoMemoryStore.h"
#include <cassert>
#include <map>
#include <unistd.h>

template<class F> void reject(F fn){
    bool caught=false;
    try{fn();}catch(const std::exception&){caught=true;}
    assert(caught);
}
static std::string fnv(const std::string& data){
    std::ostringstream stream;stream<<std::hex<<FullAutoMemoryStore::Hash(data);return stream.str();
}
int main(){
    using namespace FullAutoRelocation;
    const auto version=[](std::string target,std::string compiler,std::string phase){
        return "MBS-fast abc0123\nbackend-build: CUDA sm_"+target+" fp32-diffraction-storage "+phase+
            " precise-math\ncompiler: GCC "+compiler+"\nopenmp: enabled (_OPENMP=201511)\nmpi: disabled\n";
    };
    const auto old=version("120","14.3.0","phase-build-double-single");
    auto current=version("86","12.0.0","phase-build-double-single");
    std::string row="12 1 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1";
    std::string replay;
    for(int i=1;i<=3;++i)replay+="job"+std::to_string(i)+" 1 0.00001\n"+row+" "+row+"\n";
    std::map<std::string,std::string> files={{"configuration.txt","abc\n"},{"controller_command.json","inputs"},
        {"relocation_origin.txt",old},{"relocation_replay.tsv",replay}};
    std::string body="MBS_FULLAUTO_RELOCATION_V1\n123 456 abc "+fnv("inputs")+" "+fnv(old)+" "+fnv(replay)+
        " nodeA nodeB /original /dest 2 6 8\n";
    std::string receipt=fnv(body)+"\n"+body;
    auto read=[&](std::string name){return files.at(name);};
    auto verify=[&](){return Verify(receipt,"/dest","nodeB","123","456",current,fnv,read);};
    auto t=verify();
    assert(t.Active()&&t.threads==6&&t.meanThreads==8&&t.sourceMask=="2");
    reject([&](){Verify(receipt,"/other","nodeB","123","456",current,fnv,read);});
    reject([&](){Verify(receipt,"/dest","nodeC","123","456",current,fnv,read);});
    reject([&](){Verify(receipt,"/dest","nodeB","123","457",current,fnv,read);});
    reject([&](){ValidateReplay(replay.substr(replay.find("job2")));});
    reject([&](){ValidateReplay(replay+"job4 1 0 "+row+" "+row.substr(0,row.size()-1)+"0.99");});
    reject([&](){ValidateReplay(replay+"job4 1 0.01 "+row+" "+row);});
    reject([&](){ValidateReplay(replay+"job4 1 0 "+row+" nan");});
    files["configuration.txt"]="other\n";reject(verify);files["configuration.txt"]="abc\n";
    files["controller_command.json"]="wrong";reject(verify);files["controller_command.json"]="inputs";
    files["relocation_replay.tsv"]+=" ";reject(verify);files["relocation_replay.tsv"]=replay;
    current=version("86","12.0.0","phase-build-double-single vertex-phase-fused");reject(verify);
    current=version("70","12.0.0","phase-build-fp64");reject(verify);
    using FullAutoMemoryStore::Store;
    char tmp[]="/tmp/mbs-move-XXXXXX";assert(mkdtemp(tmp));const std::string dir=tmp;
    const auto original=dir+"/source",destination=dir+"/new/and/longer",cp=dir+"/checkpoint.bin";
    for(bool v2:{false,true}){
        Store src(original,65536,dir);src.Write(original+"/jobs/1/data","data");
        src.Write(original+"/jobs/2/ref",original+"/jobs/1/data");
        if(v2)src.SnapshotIncremental(cp,"sig");else src.Snapshot(cp,"sig");
        Store wrong(destination,65536,dir);reject([&](){wrong.Restore(cp);});
        reject([&](){wrong.RelocateFrom(destination+"/child");});
        reject([&](){wrong.RelocateFrom(dir);});
        Store s(destination,65536,dir);s.RelocateFrom(original);
        assert(s.Restore(cp)=="sig"&&s.Read(s.Read(destination+"/jobs/2/ref"))=="data");
        assert(!s.Owns(original+"0/jobs/1/data")&&!s.Owns(original+"/../other"));
        s.Write(destination+"/jobs/3/new","new");
        s.SnapshotIncremental(cp,"updated");
        Store after(destination,65536,dir);after.RelocateFrom(original);
        assert(after.Restore(cp)=="updated"&&after.Read(after.Read(destination+"/jobs/2/ref"))=="data");
        assert(after.Read(destination+"/jobs/3/new")=="new");
        reject([&](){after.Write(original+"/jobs/1/data","replacement");});
        assert(!unlink(cp.c_str()));
    }
    assert(!rmdir(tmp));
}
