#include "OrientationPrefixCounts.h"
#include "PhiSubrules.h"
#include "FullAutoBinaryProfile.h"
#include "FullAutoRoundPath.h"
#include "DevTimeline.h"
#include <memory>
#include <functional>
#include <exception>
#include "FullAuto.h"
#include "FullAutoPhiCost.h"
#include "FullAutoPrismControls.h"
#include "math/HollowHaar.h"
#include "AnalyticFacetAverage.h"
#include "TraceCachePolicy.h"
#include "FullAutoPhiTileMemory.h"
#include "FullAutoWorkerLog.h"
#include "FullAutoInterpolationPolicy.h"
#include "FullAutoKnotWork.h"
#include "FullAutoAngularPilotCost.h"
#include "FullAutoAngularCohort.h"
#include "FullAutoAngleReuse.h"
#include "FullAutoTraceEvidence.h"
#include "ArgPP.h"
#include "CliOptions.h"
#include "RunConfig.h"
#include "GOMirror.h"
#include "cuda/GpuSupport.h"
#include "FullAutoDispatchReplay.h"
#include "FullAutoRelocation.h"
#include "RuntimeInfo.h"
#include "WorkerProtocol.h"
#include "WorkerMemoryStage.h"
#include "NativeWorkerCapabilities.h"
#include "FullAutoAuditPlan.h"
#include "FullAutoPreparation.h"
#include "FullAutoScheduling.h"
#include "FullAutoDepthSelection.h"
#include "FullAutoThetaPilotPlan.h"
#include "BoundedCache.h"
#include "CheckedFileCache.h"
#include "CheckpointTableReader.h"
#include "ValidatedGraphCache.h"
#include "FullAutoValidationRootPlan.h"
#include "FullAutoMemoryStore.h"
#include "FullAutoStorageBudget.h"
#include "HostMemoryReserve.h"
#include "IntegralCharacteristics.h"
#include <poll.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <cerrno>
#include <csignal>
#include <sys/file.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>
#include <dirent.h>

namespace FullAuto {
namespace {
const double t95 = 2.3646242510102993;
const unsigned production[8] = {11,23,37,53,71,89,107,131};
const unsigned training[8] = {1009,1013,1019,1021,1031,1033,1039,1049};
const unsigned validation[8] = {2003,2011,2017,2027,2029,2039,2053,2063};
const unsigned mirrorValidation[8] = {4003,4007,4013,4019,4021,4027,4049,4051};
const unsigned angularValidation[8] = {6007,6011,6029,6037,6043,6047,6053,6067};
volatile sig_atomic_t activeWorkers[8] = {};
void StopWorkers(int signal) {
    for(int i=0;i<8;++i)if(activeWorkers[i]>0)kill(activeWorkers[i],SIGTERM);
    _exit(128+signal);
}
struct WorkerCleanup {
    ~WorkerCleanup() {
        for(int i=0;i<8;++i)if(activeWorkers[i]>0)kill(activeWorkers[i],SIGTERM);
        for(int i=0;i<8;++i)if(activeWorkers[i]>0){int status;while(waitpid(activeWorkers[i],&status,0)<0&&errno==EINTR){}activeWorkers[i]=0;}
    }
};
void Require(bool ok,const std::string& message) { if(!ok) throw std::runtime_error("fullauto: "+message); }
double Seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int Power2(double n) {
    Require(std::isfinite(n) && n>=0,"nonfinite sample allocation");
    int v=1;while(v<n && v<(1<<30))v*=2;return v;
}
std::string Number(double x) { std::ostringstream s;s<<std::setprecision(17)<<x;return s.str(); }
std::string Hash(const std::string& s) {
    uint64_t h=14695981039346656037ULL;for(unsigned char c:s){h^=c;h*=1099511628211ULL;}
    std::ostringstream o;o<<std::hex<<h;return o.str();
}
bool MemoryPath(const std::string& p) {return FullAutoMemoryStore::Active()&&FullAutoMemoryStore::Active()->Owns(p);}
std::string Read(const std::string& p) { return MemoryPath(p)?FullAutoMemoryStore::Active()->Read(p):CheckedFileCache::Read(p); }
CheckedFileCache& ValidationFiles(){static thread_local CheckedFileCache files;return files;}
std::string FileHash(const std::string& path) { if(MemoryPath(path)){std::ostringstream out;out<<std::hex<<FullAutoMemoryStore::Active()->Digest(path);return out.str();}return ValidationFiles().Hash(path); }
std::string ReadValidationText(const std::string& path) { return MemoryPath(path)?Read(path):ValidationFiles().Text(path); }
std::string ReadVerifiedText(const std::string& path,const std::string& expected) { if(MemoryPath(path)){Require(FileHash(path)==expected,"memory source digest changed");return Read(path);}return ValidationFiles().VerifiedText(path,expected); }
bool Exists(const std::string& p) { if(MemoryPath(p))return FullAutoMemoryStore::Active()->Exists(p);struct stat s;return stat(p.c_str(),&s)==0||PackedJobStore::Exists(p); }
void RequireMutableMemoryPath(const std::string& path){
    if(!MemoryPath(path))return;
    const auto canonical=FullAutoMemoryStore::Canonical(path);
    const auto root=FullAutoMemoryStore::Active()->Root();const auto prefix=root+"/jobs/";
    Require(canonical!=root&&canonical!=root+"/jobs","cannot mutate the memory job namespace");
    if(canonical.compare(0,prefix.size(),prefix)!=0)return;
    const auto end=canonical.find('/',prefix.size());const auto folder=end==std::string::npos?canonical:canonical.substr(0,end);
    Require(!Exists(folder+"/complete.txt"),"completed in-memory job is immutable: "+folder);
}
int RenamePath(const std::string& from,const std::string& to){if(MemoryPath(from)||MemoryPath(to)){Require(MemoryPath(from)&&MemoryPath(to),"cannot move across memory storage boundary");RequireMutableMemoryPath(from);RequireMutableMemoryPath(to);FullAutoMemoryStore::Active()->Rename(from,to);return 0;}return rename(from.c_str(),to.c_str());}
int RemovePath(const std::string& path){if(MemoryPath(path)){if(!Exists(path)){errno=ENOENT;return -1;}RequireMutableMemoryPath(path);FullAutoMemoryStore::Active()->Remove(path);return 0;}return std::remove(path.c_str());}
bool ResolveSavedRound(const std::string& root,const std::string& candidate,std::string& resolved){
    if(!MemoryPath(root))return FullAutoRoundPath::Resolve(root,candidate,resolved);
    try{const auto path=FullAutoMemoryStore::Canonical(candidate),prefix=root+"/round_snapshots/";
        if(path.compare(0,prefix.size(),prefix)!=0||!FullAutoMemoryStore::Active()->IsDirectory(path))return false;
        resolved=path;return true;
    }catch(const std::exception&){return false;}
}
// A deployment may certify another exact binary pair after numerical tests.
// The receipt is an installation artifact, not inferred from a version label.
bool VerifiedCompatibleExecutable(const std::string& executable,const std::string& origin,const std::string& current,bool requireDoubleSingle=false){
    const auto path=executable+".native-compatibility.tsv";if(!Exists(path))return false;
    const auto text=Read(path);const auto split=text.find('\n');
    Require(split!=std::string::npos&&Hash(text.substr(split+1))==text.substr(0,split),"native compatibility receipt changed");
    std::istringstream rows(text.substr(split+1));std::string magic,line;
    Require(bool(std::getline(rows,magic))&&(magic=="FULLAUTO_NATIVE_COMPATIBILITY_V1"||magic=="FULLAUTO_NATIVE_COMPATIBILITY_DS_NONABS_V2"),"unsupported native compatibility receipt");
    if(requireDoubleSingle&&magic!="FULLAUTO_NATIVE_COMPATIBILITY_DS_NONABS_V2")return false;
    bool matched=false;
    while(std::getline(rows,line)){
        if(line.empty())continue;
        std::istringstream row(line);std::string oldHash,newHash,evidence,digest,extra;
        Require(bool(row>>oldHash>>newHash>>evidence>>digest)&&!(row>>extra),"invalid native compatibility record");
        if(oldHash==origin&&newHash==current){
            Require(!evidence.empty()&&evidence[0]=='/'&&FileHash(evidence)==digest,"native compatibility evidence changed");
            matched=true;
        }
    }
    return matched;
}
// A checkpoint can span several controller upgrades. Do not infer native
// equivalence transitively or open an executable named by a checkpoint.
// The installation can pin an intermediate build to this exact original,
// current executable and native profile after *direct* numerical tests.
// Missing or stale optional evidence only prevents reuse of these windows.
std::set<std::string> VerifiedCutoffSources(const std::string& executable,
        const std::string& origin,const std::string& current,const std::string& profile){
    const auto path=executable+".native-windows.tsv";
    if(!Exists(path))return {};
    std::set<std::string> accepted;
    try {
        const auto text=Read(path);const auto split=text.find('\n');
        Require(split!=std::string::npos&&Hash(text.substr(split+1))==text.substr(0,split),
                "native window receipt changed");
        std::istringstream rows(text.substr(split+1));std::string line;
        Require(bool(std::getline(rows,line))&&line=="FULLAUTO_NATIVE_WINDOWS_V1","unsupported native window receipt");
        while(std::getline(rows,line)){
            if(line.empty())continue;
            std::istringstream row(line);
            std::string rootHash,targetHash,profileHash,sourceHash,source,evidence,digest,extra;
            Require(bool(row>>rootHash>>targetHash>>profileHash>>sourceHash>>source>>evidence>>digest)&&!(row>>extra),
                    "invalid native window record");
            if(rootHash!=origin||targetHash!=current||profileHash!=Hash(profile))continue;
            struct stat info;
            if(source[0]!='/'||evidence[0]!='/'||lstat(source.c_str(),&info)||!S_ISREG(info.st_mode)||
               lstat(evidence.c_str(),&info)||!S_ISREG(info.st_mode)||info.st_size==0||
               FileHash(source)!=sourceHash||FileHash(evidence)!=digest)continue;
            // A direct test of source vs current is mandatory even when both
            // builds have passed their respective original-resume tests.
            if(VerifiedCompatibleExecutable(source,origin,sourceHash))accepted.insert(source);
        }
    }catch(const std::exception& e){
        std::cerr<<"fullauto: ignoring optional native window sources: "<<e.what()<<'\n';
        return {};
    }
    return accepted;
}
// Explicit compatibility bridge for controller scheduling and CUDA scratch
// allocation changes whose native optical matrices are numerically equivalent.
// Normal resume still requires the exact executable hash. Never extend this
// release allowlist without numerical equivalence tests for the new change.
std::string ExecutableVersion(const std::string& executable){
    int fd[2];Require(pipe2(fd,O_CLOEXEC)==0,"cannot create version pipe");
    const pid_t child=fork();
    if(child<0){close(fd[0]);close(fd[1]);Require(false,"cannot start version check");}
    if(child==0){close(fd[0]);dup2(fd[1],STDOUT_FILENO);dup2(fd[1],STDERR_FILENO);close(fd[1]);
        execl(executable.c_str(),executable.c_str(),"--version",static_cast<char*>(nullptr));_exit(127);}
    close(fd[1]);std::string text;char buffer[1024];bool valid=true;
    for(;;){pollfd p={fd[0],POLLIN,0};int ready;do{ready=poll(&p,1,10000);}while(ready<0&&errno==EINTR);
        if(ready<=0){valid=false;break;}
        ssize_t n;do{n=read(fd[0],buffer,sizeof(buffer));}while(n<0&&errno==EINTR);
        if(n==0)break;
        if(n<0||text.size()+n>16384){valid=false;
            break;
            }text.append(buffer,n);
        }
    close(fd[0]);if(!valid)kill(child,SIGKILL);int status=0;while(waitpid(child,&status,0)<0&&errno==EINTR){}
    Require(valid&&WIFEXITED(status)&&WEXITSTATUS(status)==0,"cannot verify compatible executable "+executable);return text;
}
void Directory(const std::string& p) {
    if(MemoryPath(p)){FullAutoMemoryStore::Active()->Directory(p);return;}
    if(p.empty() || p=="/" || Exists(p))return;
    size_t slash=p.find_last_of('/');if(slash!=std::string::npos)Directory(p.substr(0,slash));
    Require(mkdir(p.c_str(),0755)==0 || errno==EEXIST,"cannot create "+p);
}
// New derived jobs are private until complete.txt is published. Write their
// small files together, then flush every file and each directory before that
// commit marker. This lets the filesystem coalesce writeback instead of
// forcing a separate directory/journal transaction for every tiny file.
// Native launch metadata may also use it to overlap its durability fence
// with worker execution. Native results and completed jobs never enter it.
struct AtomicFileBatch;
thread_local AtomicFileBatch* activeAtomicFileBatch=nullptr;
struct AtomicFileBatch {
    std::string folder;std::set<std::string> files,directories,durableLinks;
    explicit AtomicFileBatch(const std::string& path):folder(path){
        Require(!activeAtomicFileBatch,"nested derived-file transaction");
        Require(!Exists(folder+"/complete.txt"),"cannot rewrite completed derived job");
        activeAtomicFileBatch=this;
    }
    ~AtomicFileBatch(){if(activeAtomicFileBatch==this)activeAtomicFileBatch=nullptr;}
    bool Accepts(const std::string& path)const{return path.compare(0,folder.size()+1,folder+"/")==0;}
    void Added(const std::string& path){
        Require(path!=folder+"/complete.txt","derived completion precedes file flush");
        files.insert(path);durableLinks.erase(path);directories.insert(path.substr(0,path.find_last_of('/')));
    }
    void AddedDurableLink(const std::string& path){Added(path);durableLinks.insert(path);}
    static void FlushPath(const std::string& path,bool directory){
        if(MemoryPath(path))return;
        const int fd=open(path.c_str(),O_RDONLY|(directory?O_DIRECTORY:0));
        Require(fd>=0,"cannot open checkpoint for flush "+path);int rc;
        do{rc=fsync(fd);}while(rc<0&&errno==EINTR);close(fd);
        Require(rc==0,"checkpoint flush failed "+path);
    }
    void Commit(bool newDirectory=true){
        Require(activeAtomicFileBatch==this,"inactive derived-file transaction");
        for(const auto& path:files)if(!durableLinks.count(path))FlushPath(path,false);
        directories.insert(folder);
        for(const auto& path:directories)FlushPath(path,true);
        // Persist the new job directory itself as well as its contents.
        if(newDirectory)FlushPath(folder.substr(0,folder.find_last_of('/')),true);
        activeAtomicFileBatch=nullptr;
    }
};
void Atomic(const std::string& p,const std::string& text) {
    if(MemoryPath(p)){
        auto& store=*FullAutoMemoryStore::Active();
        if(!store.Exists(p)||FileHash(p)!=Hash(text)||store.Read(p)!=text){RequireMutableMemoryPath(p);store.Write(p,text);}
        if(activeAtomicFileBatch&&activeAtomicFileBatch->Accepts(p))activeAtomicFileBatch->Added(p);
        return;
    }
    if(Exists(p)&&Read(p)==text){
        // A prior interrupted transaction may have left matching but not yet
        // flushed files. Include them in this transaction's durability fence.
        if(activeAtomicFileBatch&&activeAtomicFileBatch->Accepts(p))activeAtomicFileBatch->Added(p);
        return;
    }
    const std::string tmp=p+".tmp";std::ofstream f(tmp.c_str());Require(bool(f),"cannot write "+tmp);
    f<<text;f.close();Require(bool(f),"write failed "+tmp);
    if(activeAtomicFileBatch&&activeAtomicFileBatch->Accepts(p)){
        // Without complete.txt these files are an unfinished derived view,
        // and a restart reconstructs them from the durable source blocks.
        Require(p!=activeAtomicFileBatch->folder+"/complete.txt","derived completion precedes file flush");
        Require(rename(tmp.c_str(),p.c_str())==0,"rename failed "+p);
        activeAtomicFileBatch->Added(p);return;
    }
    int fd=open(tmp.c_str(),O_RDONLY);Require(fd>=0&&fsync(fd)==0,"checkpoint flush failed "+tmp);close(fd);
    Require(rename(tmp.c_str(),p.c_str())==0,"rename failed "+p);
    const size_t slash=p.find_last_of('/');const std::string parent=slash==std::string::npos?".":p.substr(0,slash);
    fd=open(parent.c_str(),O_RDONLY|O_DIRECTORY);if(fd>=0){fsync(fd);close(fd);}
}
std::string SamplingIndexPath(const std::string& folder){
    return folder+(Exists(folder+"/sampling.index")?"/sampling.index":"/complete.txt");
}
std::string DecodeSamplingIndex(const std::string& path,const std::string& text){
    if(path.size()>=14&&path.substr(path.size()-14)=="sampling.index")return text;
    const auto first=text.find('\n'),second=first==std::string::npos?first:text.find('\n',first+1);
    Require(second!=std::string::npos,"missing compact sampling index");
    std::istringstream header(text.substr(first+1,second-first-1));std::string magic,hash,extra;size_t size=0;
    Require(bool(header>>magic>>hash>>size)&&!(header>>extra)&&magic=="MBS_SAMPLING_V1","invalid compact sampling header");
    Require(size<=text.size()-second-1,"truncated compact sampling index");
    const auto index=text.substr(second+1,size);
    Require(Hash(index)==hash,"compact sampling index changed");return index;
}
std::string ProcessStart(pid_t pid){
    const std::string path="/proc/"+std::to_string(pid)+"/stat";if(!Exists(path))return "";
    const std::string stat=Read(path);const size_t end=stat.rfind(')');if(end==std::string::npos)return "";
    std::istringstream fields(stat.substr(end+2));std::string value;for(int i=0;i<=19;++i)if(!(fields>>value))return "";return value;
}
bool WorkerAlive(const std::string& path){
    std::istringstream file(Read(path));int pid=0;std::string start,boot;file>>pid>>start>>boot;
    if(pid<=0)return false;
    const auto statPath="/proc/"+std::to_string(pid)+"/stat";
    // On immediate restart a worker killed with the old process group can
    // briefly still have a live PID. Never submit twice for a live owner.
    for(int attempt=0;;++attempt){
        if(kill(pid,0)!=0)return errno!=ESRCH;
        std::string state;
        if(!std::getline(std::ifstream(statPath),state))return kill(pid,0)==0||errno!=ESRCH;
        const auto end=state.rfind(')');
        if(end!=std::string::npos&&end+2<state.size()&&(state[end+2]=='Z'||state[end+2]=='X'))return false;
        if(start.empty()||boot.empty()||end==std::string::npos)return true;
        std::istringstream fields(state.substr(end+2));std::string actual;
        for(int i=0;i<=19;++i)if(!(fields>>actual))return true;
        if(start!=actual)return false;
        if(!attempt){
            std::string currentBoot=Read("/proc/sys/kernel/random/boot_id");
            currentBoot.erase(currentBoot.find_last_not_of("\n\r ")+1);
            if(boot!=currentBoot)return false;
        }
        if(!FullAutoMemoryStore::Active()||attempt>=20)return true;
        usleep(25000);
    }
}
std::string Quoted(const std::string& x) {
    std::ostringstream o;o<<'"';for(unsigned char c:x){if(c=='"'||c=='\\')o<<'\\'<<c;
        else if(c=='\n')o<<"\\n";else if(c<32)o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else o<<c;}o<<'"';return o.str();
}
std::string CompactJson(const std::string& text){
    std::string result;result.reserve(text.size());bool quoted=false,escaped=false;
    for(char c:text){if(quoted){result+=c;if(escaped)escaped=false;else if(c=='\\')escaped=true;else if(c=='"')quoted=false;}
        else if(c=='"'){quoted=true;result+=c;}else if(c!=' '&&c!='\n'&&c!='\r'&&c!='\t')result+=c;}
    return result;
}
struct Lock {
    int fd;explicit Lock(const std::string& p):fd(open(p.c_str(),O_CREAT|O_RDWR|O_CLOEXEC,0644)) {
        if(fd<0)throw std::runtime_error("fullauto: cannot open controller lock");
        if(flock(fd,LOCK_EX|LOCK_NB)!=0){close(fd);throw std::runtime_error("fullauto: another controller owns this output");}
    }
    ~Lock(){close(fd);}
};
Matrix Mean(const Samples& s) {
    Require(s.size()==8 && !s[0].empty(),"need eight nonempty independent scrambles");
    Matrix m(s[0].size());for(const auto& a:s){Require(a.size()==m.size(),"angular row mismatch");
        for(size_t i=0;i<m.size();++i)for(int j=0;j<16;++j){Require(std::isfinite(a[i][j]),"nonfinite matrix");m[i][j]+=a[i][j]/8.;}}
    return m;
}
Matrix Variance(const Samples& s) {
    Matrix m=Mean(s),v(m.size());for(const auto& a:s)for(size_t i=0;i<m.size();++i)for(int j=0;j<16;++j)v[i][j]+=std::pow(a[i][j]-m[i][j],2)/7.;return v;
}
Samples Subtract(Samples a,const Samples& b) {
    Require(a.size()==b.size(),"seed mismatch");for(size_t s=0;s<a.size();++s){Require(a[s].size()==b[s].size(),"row mismatch");
        for(size_t i=0;i<a[s].size();++i)for(int j=0;j<16;++j)a[s][i][j]-=b[s][i][j];}return a;
}
Samples Combine(const std::vector<Samples>& levels) {
    Require(!levels.empty(),"no multilevel samples");Samples a=levels[0];
    for(size_t l=1;l<levels.size();++l)for(size_t s=0;s<a.size();++s)for(size_t i=0;i<a[s].size();++i)
        for(int j=0;j<16;++j)a[s][i][j]+=levels[l][s][i][j];
    return a;
}
std::vector<double> ReadGrid(const std::string& p) {
    std::istringstream f(Read(p));std::vector<double> x;std::string line;
    while(std::getline(f,line)){size_t c=line.find('#');if(c!=std::string::npos)line.erase(c);
        std::replace(line.begin(),line.end(),',',' ');std::istringstream row(line);double v;
        while(row>>v){Require(std::isfinite(v)&&v>=0&&v<=180,"theta must be finite in [0,180]");x.push_back(v);}
        Require(row.eof(),"nonnumeric theta row");}
    Require(x.size()>=2,"theta interpolation needs at least two distinct angles");
    for(size_t i=1;i<x.size();++i)Require(x[i]>x[i-1],"theta must be strictly increasing");
    return x;
}
void WriteGrid(const std::string& p,const std::vector<double>& x) {
    std::ostringstream f;for(double v:x)f<<Number(v)<<'\n';Atomic(p,f.str());
}
void WriteMatrix(const std::string& p,const std::vector<double>& x,const Matrix& y) {
    std::ostringstream f;f<<"ScAngle 2pi*dcos M11 M12 M13 M14 M21 M22 M23 M24 M31 M32 M33 M34 M41 M42 M43 M44\n"<<std::setprecision(17);
    for(size_t i=0;i<x.size();++i){double lower=i?(.5*(x[i-1]+x[i])):x[i];
        double upper=i+1<x.size()?(.5*(x[i+1]+x[i])):x[i];
        f<<x[i]<<' '<<2*3.14159265358979323846*(std::cos(lower*3.14159265358979323846/180)-std::cos(upper*3.14159265358979323846/180));
        for(double v:y[i])f<<' '<<v;
        f<<'\n';}Atomic(p,f.str());
}
}

// Not-a-knot cubic spline. Its coefficients are linear in the observations,
// so the same interpolation can propagate each independent seed estimate.
Matrix CubicInterpolate(const std::vector<double>& x,const Matrix& y,const std::vector<double>& query) {
    const size_t n=x.size();Require(n>=2&&y.size()==n,"invalid spline dimensions");
    std::vector<double> h(n-1);for(size_t i=0;i+1<n;++i){h[i]=x[i+1]-x[i];Require(h[i]>0,"nonincreasing spline coordinates");}
    Matrix second(n);
    for(int j=0;j<16;++j){
        if(n==3){double v=2*((y[2][j]-y[1][j])/h[1]-(y[1][j]-y[0][j])/h[0])/(h[0]+h[1]);for(auto& r:second)r[j]=v;}
        if(n>=4){size_t k=n-2;std::vector<double> low(k),diag(k),up(k),rhs(k);
            for(size_t i=1;i+1<n;++i){size_t r=i-1;low[r]=h[i-1];diag[r]=2*(h[i-1]+h[i]);up[r]=h[i];
                rhs[r]=6*((y[i+1][j]-y[i][j])/h[i]-(y[i][j]-y[i-1][j])/h[i-1]);}
            diag[0]+=h[0]*(h[0]+h[1])/h[1];up[0]-=h[0]*h[0]/h[1];low[0]=0;
            diag[k-1]+=h[n-2]*(h[n-3]+h[n-2])/h[n-3];low[k-1]-=h[n-2]*h[n-2]/h[n-3];up[k-1]=0;
            for(size_t i=1;i<k;++i){double f=low[i]/diag[i-1];diag[i]-=f*up[i-1];rhs[i]-=f*rhs[i-1];}
            for(size_t ii=k;ii-->0;){second[ii+1][j]=(rhs[ii]-(ii+1<k?up[ii]*second[ii+2][j]:0))/diag[ii];}
            second[0][j]=((h[0]+h[1])*second[1][j]-h[0]*second[2][j])/h[1];
            second[n-1][j]=((h[n-3]+h[n-2])*second[n-2][j]-h[n-2]*second[n-3][j])/h[n-3];}
    }
    Matrix result(query.size());for(size_t r=0;r<query.size();++r){double q=query[r];Require(q>=x.front()-1e-12&&q<=x.back()+1e-12,"spline extrapolation forbidden");
        size_t i=std::upper_bound(x.begin(),x.end(),q)-x.begin();i=i?i-1:0;i=std::min(i,n-2);
        double a=(x[i+1]-q)/h[i],b=(q-x[i])/h[i];
        for(int j=0;j<16;++j)result[r][j]=a*y[i][j]+b*y[i+1][j]+((a*a*a-a)*second[i][j]+(b*b*b-b)*second[i+1][j])*h[i]*h[i]/6.;}
    return result;
}
Statistics Estimate(const Samples& s) {
    Statistics r;r.mean=Mean(s);Matrix v=Variance(s);r.interval.resize(v.size());r.ratioInterval.resize(v.size());
    for(size_t i=0;i<v.size();++i){Require(r.mean[i][0]>0,"mean M11 must be positive");
        for(int j=0;j<16;++j){r.interval[i][j]=t95*std::sqrt(v[i][j]/8)/r.mean[i][0];r.maxInterval=std::max(r.maxInterval,r.interval[i][j]);
            if(!j)continue;
            double covariance=0;for(const auto& a:s)covariance+=(a[i][0]-r.mean[i][0])*(a[i][j]-r.mean[i][j])/7;
            // Fieller interval for the ratio of means, with paired covariance.
            const double q=t95*t95/8,m0=r.mean[i][0],mj=r.mean[i][j],ratio=mj/m0;
            const double aa=m0*m0-q*v[i][0];
            double error=1e100;
            if(aa>0){double transformed=0;for(const auto& a:s){const double z=(a[i][j]-mj)-ratio*(a[i][0]-m0);transformed+=z*z/7;}
                const double disc=std::max(0.,q*m0*m0*transformed-q*q*std::max(0.,v[i][0]*v[i][j]-covariance*covariance));
                const double centre=(m0*mj-q*covariance)/aa;error=std::fabs(centre-ratio)+std::sqrt(disc)/aa;}
            r.ratioInterval[i][j]=error;r.maxRatioInterval=std::max(r.maxRatioInterval,error);
        }}
    return r;
}
double RotationEquivalenceBound(const Samples& candidate,const Samples& reference,bool ratios){
    if(candidate.size()!=8||reference.size()!=8||reference[0].empty())return 1e100;
    double relative=0,largestRatio=0;
    for(size_t s=0;s<8;++s){
        if(candidate[s].size()!=reference[0].size()||reference[s].size()!=reference[0].size())return 1e100;
        for(size_t r=0;r<reference[s].size();++r){
            const auto& a=candidate[s][r];const auto& b=reference[s][r];
            for(int j=0;j<16;++j)if(!std::isfinite(a[j])||!std::isfinite(b[j]))return 1e100;
            if(!(a[0]>0&&b[0]>0)){
                // Identically dark pairs carry no intensity or ratio bias.
                bool dark=true;for(int j=0;j<16;++j)dark=dark&&a[j]==0&&b[j]==0;
                if(dark)continue;
                return 1e100;
            }
            for(int j=0;j<16;++j){
                relative=std::max(relative,std::fabs(a[j]-b[j])/b[0]);
                if(j)largestRatio=std::max(largestRatio,std::fabs(b[j])/b[0]);
            }
        }
    }
    // If |delta Mij| <= e*M11 in every paired block, the same bound holds
    // for any positive weighted sum of those blocks. Its ratio difference
    // is bounded by e*(1+max|Mij/M11|)/(1-e), even when the individual
    // orientation means have unbounded Fieller intervals. Geometry must
    // independently establish the symmetry; this is a numerical audit only.
    if(!std::isfinite(relative)||!std::isfinite(largestRatio)||relative>=1)return 1e100;
    return ratios?std::max(relative,relative*(1+largestRatio)/(1-relative)):relative;
}
double LocalDerivativeWeight(const std::vector<double>& x,size_t first,size_t width,size_t i,size_t j){
    double coefficient=0;
    if(j==i){for(size_t k=first;k<first+width;++k)if(k!=i)coefficient+=1/(x[i]-x[k]);}
    else{coefficient=1/(x[j]-x[i]);for(size_t k=first;k<first+width;++k)if(k!=i&&k!=j)coefficient*=(x[i]-x[k])/(x[j]-x[k]);}
    return coefficient;
}
Matrix LocalCubicInterpolate(const std::vector<double>& x,const Matrix& y,const std::vector<double>& query){
    const size_t n=x.size();Require(n>=2&&y.size()==n,"invalid local spline dimensions");for(size_t i=1;i<n;++i)Require(x[i]>x[i-1],"nonincreasing local spline coordinates");
    Matrix derivative(n);const size_t width=std::min(size_t(4),n);
    for(size_t i=0;i<n;++i){const size_t first=std::min(i?i-1:0,n-width);
        for(size_t j=first;j<first+width;++j){const double coefficient=LocalDerivativeWeight(x,first,width,i,j);
            for(int c=0;c<16;++c)derivative[i][c]+=coefficient*y[j][c];}}
    Matrix output(query.size());for(size_t r=0;r<query.size();++r){const double q=query[r];Require(q>=x.front()-1e-12&&q<=x.back()+1e-12,"local spline extrapolation forbidden");
        size_t i=std::upper_bound(x.begin(),x.end(),q)-x.begin();i=i?i-1:0;i=std::min(i,n-2);const double h=x[i+1]-x[i],u=(q-x[i])/h;
        for(int c=0;c<16;++c)output[r][c]=(2*u*u*u-3*u*u+1)*y[i][c]+(u*u*u-2*u*u+u)*h*derivative[i][c]+(-2*u*u*u+3*u*u)*y[i+1][c]+(u*u*u-u*u)*h*derivative[i+1][c];}
    return output;
}
std::vector<std::pair<size_t,double>> LocalCubicWeights(const std::vector<double>& x,double q){
    const size_t n=x.size();Require(n>=2&&q>=x.front()-1e-12&&q<=x.back()+1e-12,"invalid local spline query");
    size_t i=std::upper_bound(x.begin(),x.end(),q)-x.begin();i=std::min(i?i-1:0,n-2);
    const double h=x[i+1]-x[i],u=(q-x[i])/h;Require(h>0,"invalid local spline interval");
    std::map<size_t,double> weights;weights[i]=2*u*u*u-3*u*u+1;weights[i+1]=-2*u*u*u+3*u*u;
    const size_t width=std::min(size_t(4),n);
    for(size_t at:{i,i+1}){const size_t first=std::min(at?at-1:0,n-width);const double factor=h*(at==i?u*u*u-2*u*u+u:u*u*u-u*u);
        for(size_t j=first;j<first+width;++j){const double coefficient=LocalDerivativeWeight(x,first,width,at,j);
            weights[j]+=factor*coefficient;}}
    std::vector<std::pair<size_t,double>> result;for(const auto& w:weights)if(w.second!=0)result.push_back(w);return result;
}
double Difference(const Matrix& a,const Matrix& b,const Matrix& reference) {
    Require(a.size()==b.size()&&a.size()==reference.size(),"difference dimensions differ");double e=0;
    for(size_t i=0;i<a.size();++i){Require(reference[i][0]>0,"invalid difference scale");for(int j=0;j<16;++j)e=std::max(e,std::fabs(a[i][j]-b[i][j])/reference[i][0]);}return e;
}
std::vector<int> Allocate(const std::vector<Samples>& levels,const std::vector<double>& costs,
        const std::vector<int>& counts,const Matrix& reference,double eps) {
    Require(levels.size()==costs.size()&&levels.size()==counts.size()&&eps>0,"invalid allocation dimensions");
    std::vector<Matrix> v;for(size_t l=0;l<levels.size();++l){Require(costs[l]>0&&std::isfinite(costs[l]),"invalid native cost");v.push_back(Variance(levels[l]));}
    std::vector<double> maximum(levels.size(),1.);
    for(size_t i=0;i<reference.size();++i){Require(reference[i][0]>0,"invalid allocation M11");
        for(int j=0;j<16;++j){double root=0;for(size_t l=0;l<v.size();++l)root+=std::sqrt(v[l][i][j]*counts[l]*costs[l]);
            double target=8*std::pow(eps*reference[i][0]/t95,2);
            for(size_t l=0;l<v.size();++l)maximum[l]=std::max(maximum[l],std::sqrt(v[l][i][j]*counts[l]/costs[l])*root/target);}}
    std::vector<int> result;for(double n:maximum)result.push_back(Power2(n));return result;
}

#include "FullAutoAllocation.inc"

// Schedule, never accept, an estimator. First learn from a cheap dominant
// correction before multiplying a much larger prefix whose noise is small.
// The 1/N work model affects only the order of refinements; all observed
// confidence, prefix, interpolation and independent-final gates remain live.
std::vector<int> PrioritizeAllocation(const std::vector<Samples>& levels,
        const std::vector<double>& costs,const std::vector<int>& counts,
        const std::vector<int>& proposed,double tolerance,bool ratios,bool useCovariance){
    Require(levels.size()==costs.size()&&levels.size()==counts.size()&&levels.size()==proposed.size()
            &&tolerance>0,"invalid priority allocation dimensions");
    if(levels.size()<2)return proposed;
    const auto stats=Estimate(Combine(levels));Require(stats.mean.size()==1,"priority allocation needs one angular row");
    int element=0;bool ratio=false;double worst=0;
    for(int j=0;j<16;++j){if(stats.interval[0][j]>worst){worst=stats.interval[0][j];element=j;ratio=false;}
        if(ratios&&stats.ratioInterval[0][j]>worst){worst=stats.ratioInterval[0][j];element=j;ratio=true;}}
    if(worst<=tolerance)return proposed; // Retain stability/interpolation work.
    const double r=ratio?stats.mean[0][element]/stats.mean[0][0]:0;
    std::vector<double> variance(levels.size()),score(levels.size());double sum=0;
    size_t best=0;
    for(size_t l=0;l<levels.size();++l){
        Require(counts[l]>0&&proposed[l]>=counts[l]&&costs[l]>0&&std::isfinite(costs[l]),"invalid priority work estimate");
        double mean=0;for(const auto& s:levels[l])mean+=(s[0][element]-r*s[0][0])/8;
        for(const auto& s:levels[l])variance[l]+=std::pow(s[0][element]-r*s[0][0]-mean,2)/7;
        sum+=variance[l];
        if(proposed[l]>counts[l]){
            // The gain includes covariance with the other levels. Refining
            // one member of a cancelling pair can otherwise increase noise.
            double covariance=0;
            for(int s=0;s<8;++s){double total=0;for(size_t k=0;k<levels.size();++k){double km=0;for(int t=0;t<8;++t)km+=(levels[k][t][0][element]-r*levels[k][t][0][0])/8;
                    total+=levels[k][s][0][element]-r*levels[k][s][0][0]-km;}
                covariance+=(levels[l][s][0][element]-r*levels[l][s][0][0]-mean)*total/7;}
            const double shrink=std::sqrt(double(counts[l])/proposed[l]);
            const double gain=useCovariance?std::max(0.,2*(1-shrink)*covariance-std::pow(1-shrink,2)*variance[l]):variance[l]*(1-double(counts[l])/proposed[l]);
            score[l]=gain/(costs[l]*(proposed[l]-counts[l]));}
        if(score[l]>score[best])best=l;
    }
    auto result=proposed;
    if(score[best]>0&&variance[best]>.5*sum)
        for(size_t l=0;l<levels.size();++l)
            if(l!=best&&score[l]*8<score[best]&&variance[l]<.25*sum)result[l]=counts[l];
    return result;
}

namespace {
struct Kernel {bool pipeline=false;int block=64;std::string warp="auto";};
struct Job {
    int offset=0,pairedDepth=0;
    std::string folder,data,summary,identity,weightHash,executionHash,indexMarkerHash;
    Matrix matrix;std::vector<double> angles,inputAngles;std::vector<std::array<double,5>> controls;
    std::vector<double> rowRefinement; // Optional native facet-mean bounds in input-angle order.
    int preparationThreads=0,dispatchChunk=0;double assemblySeconds=0;
    double seconds=0,controlRefinement=0,controlSetup=0,traceSeconds=0,diffractionSeconds=0,processingSeconds=-1,preparedWaitSeconds=-1,producerWaitSeconds=-1;
    double gpuDiffractionSeconds=-1,analyticControlSeconds=-1;uint64_t pipelineChunks=0;pid_t pid=-1;
    int count=0,depth=0,phi=0,block=0;unsigned seed=0;
    bool pipeline=false,mirrored=false,paired=false,assembled=false,hasControls=false;std::string warp;
    // Phase sums overlap in the producer/consumer pipeline. Only the measured
    // processing wall clock can separate worker launch/output costs from work.
    double NativeWall()const{return processingSeconds>=0?processingSeconds:traceSeconds+diffractionSeconds;}
    double OutsideProcessing()const{return std::max(0.,seconds-NativeWall());}
    double OverlapFraction()const{
        const double smaller=std::min(traceSeconds,diffractionSeconds);
        return pipeline&&processingSeconds>=0&&smaller>0
            ?std::max(0.,std::min(1.,(traceSeconds+diffractionSeconds-processingSeconds)/smaller)):0.;
    }
};
// Production charges the maximum weighted facet/shadow refinement over all
// Mueller elements. Use the same numerator when screening optional controls.
double WeightedControlRefinement(const Job& job,size_t row,const std::array<double,2>& scalar,
                                 const std::array<Mueller,2>& polar,bool byAngle=false){
    const auto& c=job.controls.at(row);
    const double relative=byAngle?FullAutoPrismControls::Refinement(job.controlRefinement,
        job.rowRefinement,job.controls.size(),row):job.controlRefinement;
    double bound=0;
    for(int j=0;j<16;++j){
        const double wr=j?polar[0][j]:scalar[0],ws=j?polar[1][j]:scalar[1];
        bound=std::max(bound,relative*(std::fabs(wr*c[1])+std::fabs(ws*c[2])));
    }
    return bound;
}

// Kernel timing is an execution experiment, not an orientation estimator.
// Its requests must be fresh, bounded, and checked on identical orientations.
namespace KernelCalibration {
std::string Key(const Kernel& k){return Number(k.pipeline)+" "+Number(k.block)+" "+k.warp;}
std::vector<Kernel> Candidates(const Kernel& baseline,bool pipeline,bool block,bool warp){
    std::vector<Kernel> proposals(5);proposals[1].pipeline=proposals[2].pipeline=proposals[3].pipeline=proposals[4].pipeline=true;
    proposals[2].block=128;proposals[3].block=256;proposals[4].warp="thread";
    std::vector<Kernel> result{baseline};std::set<std::string> seen{Key(baseline)};
    for(auto k:proposals){if(pipeline)k.pipeline=baseline.pipeline;if(block)k.block=baseline.block;if(warp)k.warp=baseline.warp;
        if(seen.insert(Key(k)).second)result.push_back(k);}
    return result;
}
double Error(const Job& candidate,const Job& reference,bool ratios){
    if(candidate.matrix.size()!=reference.matrix.size()||reference.matrix.empty())return 1e100;
    double error=0;
    for(size_t r=0;r<reference.matrix.size();++r){
        const auto& a=candidate.matrix[r];const auto& b=reference.matrix[r];
        const double scale=reference.hasControls&&r<reference.controls.size()?reference.controls[r][0]:b[0];
        if(!(scale>0&&std::isfinite(scale)))return 1e100;
        if(ratios&&!(a[0]>0&&b[0]>0))return 1e100;
        for(int j=0;j<16;++j){if(!std::isfinite(a[j])||!std::isfinite(b[j]))return 1e100;
            error=std::max(error,std::fabs(a[j]-b[j])/scale);
            if(ratios&&j)error=std::max(error,std::fabs(a[j]/a[0]-b[j]/b[0]));}
    }return error;
}
struct Trial {
    Kernel kernel;std::vector<double> seconds;double maximumError=0;bool accepted=true;
    double Score()const{return seconds.empty()?1e100:std::accumulate(seconds.begin(),seconds.end(),0.)/seconds.size();}
};
struct Result {
    Kernel selected;std::vector<Trial> trials;size_t requests=0;double elapsed=0,budget=5,forecastProduction=0,previousSearchEstimate=0;
    std::string reason="default fallback";
};
using Run=std::function<Job(const Kernel&,int,bool)>;
using Observe=std::function<void(const Kernel&,int,bool,const Job&,double)>;
Result Select(const Kernel& baseline,const std::vector<Kernel>& candidates,int count,int warmCount,
        int initial,double tolerance,bool ratios,bool warmCache,const Run& run,const Observe& observe,const std::function<double()>& now){
    Result result;result.selected=baseline;const double started=now();
    if(candidates.size()<2){result.reason="all kernel choices explicitly fixed";return result;}
    // The first small request is the only unforecast bootstrap. A request
    // already running cannot be preempted; this is a soft launch budget.
    const auto warm=run(baseline,warmCount,true);++result.requests;
    observe(baseline,warmCount,true,warm,0);result.elapsed=now()-started;
    const double warmWall=std::max(result.elapsed,std::max(1e-6,warm.seconds));
    const double warmProcessing=warm.processingSeconds>0?warm.processingSeconds:warmWall;
    // CUDA context creation is paid by the bootstrap, not for every future
    // orientation. Use the measured processing slope only for a forecast;
    // selection itself always uses the complete, fresh request wall time.
    double forecast=warmProcessing*double(count)/warmCount+std::min(.01,std::max(0.,warmWall-warmProcessing));
    result.forecastProduction=warmProcessing*8.*std::max(1,initial)/warmCount;
    result.budget=std::min(5.,.1*result.forecastProduction);
    auto fits=[&](double cost){return std::isfinite(cost)&&cost>=0&&now()-started+cost<=result.budget;};
    if(!fits(forecast)){result.reason="baseline forecast exceeds remaining soft budget";result.elapsed=now()-started;return result;}
    const auto reference=run(baseline,count,false);++result.requests;observe(baseline,count,false,reference,Error(reference,reference,ratios));
    forecast=std::max(1e-6,reference.seconds);
    result.forecastProduction=forecast*8.*std::max(1,initial)/count;
    result.budget=std::min(5.,.1*result.forecastProduction);
    result.previousSearchEstimate=forecast*candidates.size();
    Trial first;first.kernel=baseline;first.seconds.push_back(reference.seconds);first.maximumError=Error(reference,reference,ratios);
    first.accepted=std::isfinite(reference.seconds)&&reference.seconds>0&&first.maximumError<=tolerance;result.trials.push_back(first);
    // Warm each new layout, then time its full request. Neither setup nor
    // output/IPC costs are subtracted from the measured request wall time.
    for(size_t i=1;i<candidates.size();++i){
        const double warmForecast=forecast*double(warmCount)/count;
        if(!fits(warmForecast+forecast))break;
        const auto pre=run(candidates[i],warmCount,true);++result.requests;observe(candidates[i],warmCount,true,pre,0);
        const double preProcessing=pre.processingSeconds>0?pre.processingSeconds:pre.seconds;
        const double nextForecast=preProcessing*double(count)/warmCount+std::min(.01,std::max(0.,pre.seconds-preProcessing));
        if(!fits(std::max(forecast,nextForecast)))break;
        const auto job=run(candidates[i],count,false);++result.requests;const double error=Error(job,reference,ratios);
        observe(candidates[i],count,false,job,error);Trial trial;trial.kernel=candidates[i];trial.maximumError=error;
        trial.accepted=std::isfinite(job.seconds)&&job.seconds>0&&error<=tolerance;trial.seconds.push_back(job.seconds);result.trials.push_back(trial);
        if(std::isfinite(job.seconds)&&job.seconds>0)forecast=std::max(forecast,job.seconds);
    }
    std::vector<size_t> order;for(size_t i=0;i<result.trials.size();++i)if(result.trials[i].accepted)order.push_back(i);
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){return result.trials[a].Score()<result.trials[b].Score();});
    if(order.size()<2){result.reason="fewer than two numerically valid measured layouts";result.elapsed=now()-started;return result;}
    order.resize(2);
    // Repeat the two fastest layouts in reverse order. Both repeats must
    // finish before either may replace the default; partial timing never wins.
    const double repeatForecast=(warmCache?2.:1.)*(result.trials[order[0]].Score()+result.trials[order[1]].Score());
    if(!fits(repeatForecast)){result.reason="top-two repeat exceeds remaining soft budget";result.elapsed=now()-started;return result;}
    size_t repeated=0;
    for(auto at=order.rbegin();at!=order.rend();++at){auto& trial=result.trials[*at];if(!fits(trial.Score()))break;
        if(warmCache){if(!fits(2*trial.Score()))break;const auto pre=run(trial.kernel,count,true);++result.requests;observe(trial.kernel,count,true,pre,0);
            if(!fits(trial.Score()))break;}
        const auto job=run(trial.kernel,count,false);++result.requests;const double error=Error(job,reference,ratios);
        observe(trial.kernel,count,false,job,error);trial.maximumError=std::max(trial.maximumError,error);
        trial.accepted=trial.accepted&&std::isfinite(job.seconds)&&job.seconds>0&&error<=tolerance;
        trial.seconds.push_back(job.seconds);++repeated;}
    if(repeated==2){
        size_t winner=size_t(-1);for(size_t i:order)if(result.trials[i].accepted&&(winner==size_t(-1)||result.trials[i].Score()<result.trials[winner].Score()))winner=i;
        if(winner!=size_t(-1)&&result.trials[winner].Score()<result.trials[0].Score()*.97){result.selected=result.trials[winner].kernel;result.reason="validated top-two repeated request wall; at least 3% saving";}
        else result.reason="repeat did not establish a faster valid layout";
    }else result.reason="soft budget interrupted top-two repeat; default retained";
    result.elapsed=now()-started;return result;
}
}
void ReadPhaseTimings(Job& j,const std::string& text){
    std::istringstream profile(text);std::string line;std::getline(profile,line);
    while(std::getline(profile,line)){
        std::istringstream row(line);std::string phase,clock;double seconds;
        if(!(row>>phase>>seconds)||!std::isfinite(seconds)||seconds<0)continue;
        row>>clock;
        if(phase=="trace_prepare")j.traceSeconds=seconds;
        if(phase=="diffraction_and_controls")j.diffractionSeconds=seconds;
        if(phase=="gpu_diffraction_including_packing")j.gpuDiffractionSeconds=seconds;
        if(phase=="analytic_controls")j.analyticControlSeconds=seconds;
        if(phase=="pipeline_chunks")j.pipelineChunks=uint64_t(seconds);
        if(phase=="processing"&&clock=="wall")j.processingSeconds=seconds;
        if(phase=="pipeline_wait_for_prepared")j.preparedWaitSeconds=seconds;
        if(phase=="pipeline_producer_wait")j.producerWaitSeconds=seconds;
    }
}
// A completed source graph is immutable while its controller owns the output
// lock. Share graph traversal within one adaptive round (or the local evaluation
// scope when called outside that loop), never across rounds or restarts. Root
// payloads/manifests and direct source markers are still checked on every call.
// Cache only compound nodes, not native leaves.
struct ValidationBatch;
thread_local ValidationBatch* activeValidationBatch=nullptr;
struct ValidationBatch {
    ValidationBatch* previous;const char* scope;const ValidationBatch* fallback;
    ValidatedGraphCache compounds;
    size_t checked=0,reused=0;
    explicit ValidationBatch(const char* name="one evaluation",bool isolated=false,const ValidationBatch* shared=nullptr,size_t limit=256*1024*1024)
        :previous(activeValidationBatch),scope(name),fallback(shared){compounds.SetLimit(limit);if(isolated||!previous)activeValidationBatch=this;}
    ~ValidationBatch(){if(activeValidationBatch==this)activeValidationBatch=previous;}
};
void ValidateStoredJob(const std::string& folder,std::set<std::string>& visited,const std::string& expectedMarkerHash=""){
    if(!visited.insert(folder).second){
        if(!expectedMarkerHash.empty())Require(FileHash(folder+"/complete.txt")==expectedMarkerHash,"angular cache source metadata changed");
        return;
    }
    // Authenticate and read the same marker bytes once on a first visit.
    // Duplicate edges and memo hits still verify each direct source marker.
    const auto marker=expectedMarkerHash.empty()?ReadValidationText(folder+"/complete.txt")
        :ReadVerifiedText(folder+"/complete.txt",expectedMarkerHash);
    auto* batch=activeValidationBatch;std::shared_ptr<const std::string> prior;
    if(batch){++batch->checked;prior=batch->compounds.Get(folder);
        for(const auto* ancestor=batch->fallback;!prior&&ancestor;ancestor=ancestor->fallback)prior=ancestor->compounds.Peek(folder);}
    // Compact markers contain the whole sampling grid and diagnostics. Keep
    // their existing integrity digest in the graph memo, not another copy of
    // that grid for every compound node. Direct payloads and source markers
    // below are still checked on every visit; the memo dies with this scope.
    const auto markerHash=Hash(marker);
    const bool verifiedGraph=prior&&*prior==markerHash;
    std::istringstream metadata(marker.substr(0,marker.find('\n')));std::string id,dataHash,summaryHash,sourceHash,integralHash;double seconds=0;
    Require(bool(metadata>>id>>seconds>>dataHash>>summaryHash)&&seconds>0,"invalid cached metadata");metadata>>sourceHash>>integralHash;
    Require(FileHash(folder+"/result/result.dat")==dataHash&&(summaryHash=="none"||FileHash(folder+"/result/result_analytic_facets.tsv")==summaryHash),"cached job changed; do not reuse corrupted files");
    if(!integralHash.empty()){
        const auto manifest=ReadVerifiedText(folder+"/integral_outputs.fnv",integralHash);
        std::istringstream rows(manifest);std::string path,hash;while(rows>>path>>hash)Require(FileHash(path)==hash,"worker integral output changed");
    }
    const bool hasPaired=Exists(folder+"/paired_depth.tsv"),hasAngular=Exists(folder+"/angular_sources.tsv");
    const bool hasCutoff=hasPaired&&Exists(folder+"/cutoff_sources.tsv");
    // The fifth field authenticates native paired outputs or derived sources.
    // Balanced paired jobs use the angular digest, not the paired manifest.
    // Missing manifests must not silently turn a derived job into a leaf.
    Require(sourceHash.empty()||sourceHash=="none"||hasAngular||(hasPaired&&!hasCutoff),"missing cached source manifest");
    if(hasPaired){const std::string manifest=ReadValidationText(folder+"/paired_depth.tsv");if(!hasCutoff)Require(Hash(manifest)==sourceHash,"paired depth manifest changed");
        else Require(!integralHash.empty(),"missing corrected depth integrity manifest");
        std::istringstream rows(manifest);std::string path,hash;while(rows>>path>>hash)Require(FileHash(path)==hash,"paired depth matrix changed");}
    // In-memory results are authoritative values, produced under this
    // controller's lock. Restoring a memory snapshot authenticates EVERY
    // record before exposing it. A derived value therefore does not need to
    // reread its complete historical source graph on every cache miss.
    // Its own payload/receipt checks remain above; spill reads verify bytes.
    if(MemoryPath(folder)){
        if(hasAngular)Require(FileHash(folder+"/angular_sources.tsv")==sourceHash,"memory source manifest changed");
        return;
    }
    if(hasAngular){
        const std::string sources=ReadVerifiedText(folder+"/angular_sources.tsv",sourceHash);
        std::istringstream rows(sources);std::string row;while(std::getline(rows,row)){
            size_t tab=row.find('\t');Require(tab!=std::string::npos,"invalid angular cache source");
            const std::string source=row.substr(0,tab),expected=row.substr(tab+1);
            Require(!expected.empty(),"missing angular cache source hash");
            if(verifiedGraph)Require(FileHash(source+"/complete.txt")==expected,"angular cache source metadata changed");
            else ValidateStoredJob(source,visited,expected);
        }
        if(batch){if(verifiedGraph)++batch->reused;
            batch->compounds.Put(folder,std::make_shared<std::string>(markerHash),sizeof(std::string)+markerHash.capacity());}
    }
}
// Independent replica roots can be verified concurrently. Parent memo entries
// are read-only while workers run; each worker owns its traversal and hash cache.
// Publish no new memo entries until every root succeeds. Matrix accumulation
// and all checkpoint mutations remain on the controller thread.
void ValidateStoredRootsPhase(const std::vector<std::string>& roots,int requestedThreads,size_t memoLimitBytes){
    if(roots.empty())return;
    ValidationBatch scope("one independent-root validation");auto& parent=*activeValidationBatch;
#ifdef _OPENMP
    const int threads=std::max(1,std::min(4,std::min(requestedThreads,int(roots.size()))));
#else
    const int threads=1;(void)requestedThreads;
#endif
    if(threads==1){for(const auto& root:roots){std::set<std::string> visited;ValidateStoredJob(root,visited);}return;}
    // The caller divides the fixed temporary memo budget between staging and
    // this phase. Independent root workers never mutate their parent's memo.
    const size_t limit=memoLimitBytes/roots.size();
    std::vector<std::unique_ptr<ValidationBatch>> batches(roots.size());
    std::vector<std::exception_ptr> errors(roots.size());std::vector<std::string> markers(roots.size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic,1)
#endif
    for(int k=0;k<int(roots.size());++k){
        try{
            std::unique_ptr<ValidationBatch> batch(new ValidationBatch(parent.scope,true,&parent,limit));
            std::set<std::string> visited;ValidateStoredJob(roots[size_t(k)],visited);
            const auto marker=batch->compounds.Peek(roots[size_t(k)]);if(marker)markers[size_t(k)]=*marker;
            // Detach the memo before transferring ownership to the main thread.
            activeValidationBatch=batch->previous;batch->previous=nullptr;batch->fallback=nullptr;
            batches[size_t(k)]=std::move(batch);
        }catch(...){errors[size_t(k)]=std::current_exception();}
    }
    for(const auto& error:errors)if(error)std::rethrow_exception(error);
    for(const auto& batch:batches){parent.checked+=batch->checked;parent.reused+=batch->reused;
        batch->compounds.LeastRecentFirst([&](const std::string& key,std::shared_ptr<const std::string> value){
            parent.compounds.Put(key,value,sizeof(std::string)+value->capacity());});}
    // Keep all completed roots most recent, even if merging descendants evicts
    // the earliest worker's root. Only compound roots can skip descendants.
    for(size_t k=0;k<roots.size();++k)if(!markers[k].empty())
        parent.compounds.Put(roots[k],std::make_shared<std::string>(markers[k]),sizeof(std::string)+markers[k].capacity());
}
// Root planning is an I/O-order hint, never an integrity decision. Read no
// more than the remaining planning budget and never follow descendant paths.
// Actual validation below still authenticates every requested root and edge.
bool ReadValidationPlanManifest(const std::string& path,size_t budget,std::string& text){
    if(MemoryPath(path)){if(!Exists(path)){text.clear();return true;}text=Read(path);return text.size()<=budget;}
    text.clear();PackedJobStore::Descriptor fd(CheckpointRead::Open(path.c_str(),O_NONBLOCK));
    if(fd.fd<0){const int error=errno;try{PackedJobStore::Member member;
            if(!PackedJobStore::Locate(path,member))return error==ENOENT||error==ENOTDIR;
            if(member.directory||member.size>budget)return false;
            text=PackedJobStore::Read(member);return true;
        }catch(const std::runtime_error&){return false;}}
    struct stat before{},after{},named{};
    if(fstat(fd.fd,&before)!=0||!S_ISREG(before.st_mode)||before.st_size<0||uint64_t(before.st_size)>budget)return false;
    text.resize(size_t(before.st_size));size_t at=0;
    while(at<text.size()){const auto n=read(fd.fd,&text[at],text.size()-at);
        if(n<0&&errno==EINTR)continue;
        if(n<0)return false;
        if(n==0){text.resize(at);break;}
        at+=size_t(n);
    }
    return fstat(fd.fd,&after)==0&&PackedJobStore::Same(before,after)
        &&stat(path.c_str(),&named)==0&&PackedJobStore::Same(before,named);
}
struct RootValidationStats {
    size_t roots=0,firstRoots=0,secondRoots=0,manifestBytes=0,edges=0,checked=0,reused=0;
    size_t waveWidth=0,plannedWaves=0,completedWaves=0,validatedRoots=0;
    double planningSeconds=0,firstSeconds=0,secondSeconds=0,seconds=0;
    bool ordered=false,incompletePlan=false,boundedWaves=false;const char* reason="fewer than two roots";
};
RootValidationStats ValidateStoredRoots(const std::vector<std::string>& roots,int requestedThreads,
        const std::function<void(const RootValidationStats&)>& onPlan={},
        const std::function<void(const RootValidationStats&)>& onProgress={},
        size_t planningByteLimit=8*1024*1024){
    RootValidationStats stats;stats.roots=roots.size();if(roots.empty())return stats;
    const double started=Seconds();
    if(MemoryPath(roots.front())){for(const auto& root:roots){std::set<std::string> visited;ValidateStoredJob(root,visited);++stats.validatedRoots;}
        stats.seconds=Seconds()-started;stats.reason="verified in-process values";return stats;}
    const auto plan=PlanValidationRoots(roots,[&](size_t i,size_t budget,std::string& text){
        return ReadValidationPlanManifest(roots[i]+"/angular_sources.tsv",budget,text);
    },512,planningByteLimit);
    stats.planningSeconds=Seconds()-started;stats.manifestBytes=plan.manifestBytes;stats.edges=plan.edges;
    stats.firstRoots=plan.first.size();stats.secondRoots=plan.second.size();stats.ordered=plan.Ordered();stats.reason=plan.reason;
#ifdef _OPENMP
    const size_t threads=size_t(std::max(1,std::min(4,requestedThreads)));
#else
    const size_t threads=1;
#endif
    stats.incompletePlan=plan.incomplete;stats.boundedWaves=plan.incomplete&&roots.size()>threads;
    stats.waveWidth=stats.boundedWaves?threads:0;
    stats.plannedWaves=stats.boundedWaves?((plan.first.size()+threads-1)/threads
        +(plan.second.size()+threads-1)/threads):(plan.Ordered()?2:1);
    if(onPlan)onPlan(stats);
    ValidationBatch context("one root validation plan");auto& parent=*activeValidationBatch;
    const auto checked=parent.checked,reused=parent.reused;
    // Complete independent plans keep their original dynamic scheduling: a
    // wave barrier must not hold idle workers behind one heavier replica.
    if(!stats.boundedWaves&&!plan.Ordered()){
        const double phaseStarted=Seconds();ValidateStoredRootsPhase(roots,requestedThreads,64*1024*1024);
        stats.firstSeconds=Seconds()-phaseStarted;stats.completedWaves=1;stats.validatedRoots=roots.size();
        stats.checked=parent.checked-checked;stats.reused=parent.reused-reused;stats.seconds=Seconds()-started;return stats;
    }
    // Keep the old 64 MiB temporary memo allowance, but divide private memory
    // between the ACTIVE wave, not every root in a large fallback plan. Later
    // waves can borrow completed graphs from staging and the original round.
    // Neither worker threads nor progress callbacks publish to the parent.
    ValidationBatch staging("transactional root validation waves",true,&parent,32*1024*1024);
    std::vector<std::string> rootMarkers(roots.size());
    for(size_t phase=0;phase<2;++phase){
        const auto& indices=phase?plan.second:plan.first;const double phaseStarted=Seconds();
        // A complete ordered plan retains the original two full phases.
        const size_t width=stats.boundedWaves?threads:std::max(size_t(1),indices.size());
        for(size_t first=0;first<indices.size();first+=width){
            const size_t end=std::min(indices.size(),first+width);
            std::vector<std::string> paths;for(size_t k=first;k<end;++k)paths.push_back(roots[indices[k]]);
            ValidateStoredRootsPhase(paths,requestedThreads,32*1024*1024);
            for(size_t k=first;k<end;++k){const size_t index=indices[k];
                const auto marker=staging.compounds.Peek(roots[index]);if(marker)rootMarkers[index]=*marker;}
            ++stats.completedWaves;stats.validatedRoots+=paths.size();
            stats.checked=staging.checked;stats.reused=staging.reused;stats.seconds=Seconds()-started;
            // This callback runs only on the controller after a whole wave.
            // An observer/write failure still leaves the parent unchanged.
            if(onProgress)onProgress(stats);
        }
        (phase?stats.secondSeconds:stats.firstSeconds)=Seconds()-phaseStarted;
    }
    // Preserve all proven compound roots, including early waves displaced by
    // later descendants. Every direct root/edge was authenticated above.
    for(size_t k=0;k<roots.size();++k)if(!rootMarkers[k].empty())
        staging.compounds.Put(roots[k],std::make_shared<std::string>(rootMarkers[k]),sizeof(std::string)+rootMarkers[k].capacity());
    parent.checked+=staging.checked;parent.reused+=staging.reused;
    staging.compounds.LeastRecentFirst([&](const std::string& key,std::shared_ptr<const std::string> value){
        parent.compounds.Put(key,value,sizeof(std::string)+value->capacity());
    });
    stats.checked=parent.checked-checked;stats.reused=parent.reused-reused;stats.seconds=Seconds()-started;return stats;
}
struct WorkerService {
    pid_t pid;int fd;std::string identity,memoryRoot;unsigned long long requests=0;
    WorkerService(pid_t p,int f,const std::string& key,const std::string& workingRoot=""):pid(p),fd(f),identity(key),memoryRoot(workingRoot){}
    ~WorkerService(){
        close(fd);kill(pid,SIGTERM);int status;while(waitpid(pid,&status,0)<0&&errno==EINTR){}
        for(auto& active:activeWorkers)if(active==pid)active=0;
        if(memoryRoot.empty())WorkerMemoryStage::CleanupForPid(pid);
        else WorkerMemoryStage::CleanupForPid(pid,memoryRoot);
    }
};
const char* BudgetPolicy();
struct UnavailableCachedWork : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct CheckpointYield {};
struct Engine {
    const ArgPP& args;const RunConfig& config;std::string exe,root,signature,binaryHash,weightFile;
    std::string compatibleBinary,compatibleHash;
    FullAutoRelocation::Ticket relocation;
    bool certifiedCutoffOrigin=false;
    std::set<std::string> certifiedCutoffSources;
    std::string publicRoot,lastCompactGeneration;double compactPublishedAt=-1;
    bool refinementWindow=false;double refinementLo=0,refinementHi=0,refinementEps=0;
    std::string refinementParent,refinementPolicy,meanReferenceOverride;
    bool legacyProjectedShadowIdentity=false;
    bool peerDispatchResume=false;
    bool joinedRosetteCpuFacets=false;
    bool restoreImplicitGpuPrefilter=false;
    std::set<std::string> refinementLocalJobs;bool refinementLocalJobsIndexed=false;
    void IndexRefinementLocalJobs(){
        if(refinementParent.empty()||refinementLocalJobsIndexed)return;
        DIR* directory=opendir((root+"/jobs").c_str());Require(directory!=nullptr,"cannot open refinement jobs");
        while(auto* entry=readdir(directory))if(entry->d_name[0]!='.'&&Exists(root+"/jobs/"+entry->d_name+"/complete.txt"))
            refinementLocalJobs.insert(entry->d_name);
        closedir(directory);for(const auto& name:PackedJobStore::Jobs(root))refinementLocalJobs.insert(name);refinementLocalJobsIndexed=true;
    }
    std::string CachedJobFolder(const std::string& name){
        if(refinementParent.empty())return root+"/jobs/"+name;
        IndexRefinementLocalJobs();
        return (refinementLocalJobs.count(name)?root:refinementParent)+"/jobs/"+name;
    }
    std::string MeanReferenceGrid()const{return meanReferenceOverride.empty()?root+"/requested_theta.csv":meanReferenceOverride;}
    std::string RefinementFields()const{
        if(!refinementWindow)return "";
        return ",\"refinement_window\":{\"theta_min\":"+Number(refinementLo)+",\"theta_max\":"+Number(refinementHi)
            +",\"target_epsilon\":"+Number(refinementEps)+",\"parent_output\":"+Quoted(refinementParent)
            +",\"policy_fnv1a64\":"+Quoted(refinementPolicy)+",\"outside_window_revalidated\":false}";
    }
    std::set<bool> warmedCacheControls;
    long pendingLegacyAuditSerial=-1;int pendingLegacyAuditRound=-1;std::string pendingLegacyAuditSources;
    std::ofstream journal;std::string requestedOptions;size_t journalSequence=0;double runStarted=Seconds();
    // Keep the saved execution recipe stable when moving a checkpoint to other cards.
    std::string angularAuditPolicy="auto",shortPacketPolicy="auto";
    bool balancedCorrection=false, correctionExecuting=false, phiCutoffPilot=false;
    bool shortPacketVerifying=false;std::map<std::string,bool> shortPacketChecks;
    std::string angleBatchPilotRecipe;
    bool forbidNativeWork=false; // read-only checkpoint/planning probes only
    int dispatchThreads=0,dispatchHostMiB=0;bool dispatchPipeline=false;
    std::vector<std::string> dispatchGpus;
    const std::vector<std::string>& WorkerGpus()const{return dispatchGpus.empty()?gpus:dispatchGpus;}
    size_t WorkersOnGpu(const std::string& gpu)const{return std::count(WorkerGpus().begin(),WorkerGpus().end(),gpu);}
    double WorkerGpuFraction(const std::string& gpu)const{
        const char* value=getenv("MBS_GPU_MEM_FRACTION");
        return value&&*value?std::strtod(value,nullptr):.88/WorkersOnGpu(gpu);
    }
    void ValidateDispatchHost(const HostMemoryReserve::Snapshot& live)const{
        if(!dispatchHostMiB)return;
        Require(config.useGpu&&!go&&dispatchThreads>0&&dispatchGpus.size()==1,
                "worker RAM override requires one explicit CUDA PO worker");
        Require(dispatchHostMiB>=64&&dispatchHostMiB<=1048576&&dispatchHostMiB<=hostBudgetMb,
                "worker RAM override exceeds the FullAuto per-worker budget or is invalid");
        Require(live.totalKb>0&&live.availableKb>=1024LL*dispatchHostMiB+HostMemoryReserve::ReserveKb(live.totalKb),
                "insufficient available RAM above the host reserve for the requested worker allowance");
    }
    void ValidateDispatchResources()const{
        if(dispatchHostMiB)ValidateDispatchHost(HostMemoryReserve::Read());
        Require(!WorkerGpus().empty()&&WorkerGpus().size()<=8,"dispatch list must contain 1..8 worker slots");
        for(const auto& gpu:WorkerGpus()){
            const size_t copies=WorkersOnGpu(gpu);
            if(copies==1)continue;
            Require(config.useGpu&&copies<=4,"at most four worker slots may share a CUDA GPU");
            Require(dispatchThreads>0,"shared GPU dispatch requires explicit --fullauto-dispatch-threads per worker");
            const char* fraction=getenv("MBS_GPU_MEM_FRACTION");
            if(fraction&&*fraction){char* end=nullptr;double value=std::strtod(fraction,&end);
                Require(end&&!*end&&std::isfinite(value)&&value>.1&&value<=.88/copies,
                    "explicit MBS_GPU_MEM_FRACTION exceeds shared GPU budget or is invalid; use at most 0.88 divided by workers on this GPU");}
            const char* host=getenv("MBS_HOST_MEM_BUDGET_MB");
            if(host&&*host){char* end=nullptr;double value=std::strtod(host,&end);
                Require(end&&!*end&&std::isfinite(value)&&value>=64&&value<=hostBudgetMb,
                    "explicit MBS_HOST_MEM_BUDGET_MB exceeds per-worker shared RAM budget or is invalid");}
        }
    }
    // Default number of worker processes per GPU for CUDA PO when
    // --fullauto-gpu-workers is not given: 2 where the machine has room, else 1.
    // Two workers share the card: one traces on the CPU while the other's
    // diffraction runs on the GPU, and the many small calibration requests
    // overlap. Measured on an RTX 4070 Laptop with 8 physical cores (README
    // column at 5%): median 44 s against 68 s with one worker, answers equal to
    // GPU rounding. Every request is the same independent job either way; only
    // its placement changes. Anything set by hand (thread pools, placement,
    // memory limits, automatic GPU selection) keeps one worker, as before, and
    // so do bullets, droxtals and joined rosettes. A new run decides from the machine as it is at the
    // start and stores the decision in its result folder; a resumed run (also a
    // compatible resume with a newer binary) reads it back, so the run identity
    // (which contains the thread count) is repeated.
    int AutomaticGpuWorkers(const std::vector<int>& devices,int& threadsPerWorker){
        threadsPerWorker=0;
        std::ostringstream report;report<<"{\"policy\":\"auto\"";
        auto finish=[&](int workers,const std::string& reason){
            report<<",\"workers_per_gpu\":"<<workers<<",\"threads_per_worker\":"<<threadsPerWorker<<",\"reason\":"<<Quoted(reason)<<"}";
            automaticGpuWorkersReport=report.str();return workers;};
        // The decision file is a plain file of the result folder. After a depth
        // promotion Init runs again while the run's in-memory store is active,
        // which would hide it, so look at the disk directly.
        PhysicalStorageScope physical;
        const std::string path=root+"/gpu_workers_auto_v1.txt",header="workers_per_gpu threads_per_worker";
        auto readSaved=[&](int& threads){
            std::istringstream saved(Read(path));std::string line;int workers=0;threads=-1;
            Require(std::getline(saved,line)&&line==header&&bool(saved>>workers>>threads)&&(workers==1||workers==2)&&threads>=0,"invalid "+path);
            if(workers>1)Require(threads>0&&size_t(threads)*gpus.size()*2<=size_t(FullAutoPreparation::AllowedPhysicalCores()),
                "the two GPU workers saved in this result folder exceed the allowed physical CPU cores; resume with the CPU affinity of the first run");
            return workers;};
        // A compatible resume keeps the first run's decision; Init then applies
        // it like the dispatch overrides that compatible resume allows.
        if(args.IsCatched("fullauto_resume_compatible")){
            if(!Exists(path))return finish(1,"--fullauto-resume-compatible of a run without an automatic decision");
            int threads=0;const int workers=readSaved(threads);threadsPerWorker=threads;
            return finish(workers,"decision saved in this result folder (compatible resume)");
        }
        // Explicit settings: these depend only on the command and environment,
        // which a resume must repeat anyway, so nothing is stored for them.
        for(const char* key:{"threads","po_prepare_threads","analytic_mean_threads","fullauto_dispatch_threads",
                "fullauto_dispatch_gpus","fullauto_dispatch_pipeline"})
            if(args.IsCatched(key))return finish(1,std::string("--")+key+" given");
        for(const char* name:{"MBS_GPU_MEM_FRACTION","MBS_HOST_MEM_BUDGET_MB"}){
            const char* value=getenv(name);if(value&&*value)return finish(1,std::string(name)+" is set");}
        if(autoGpus)return finish(1,"--fullauto-gpus auto");
        // Bullets, droxtals and joined rosettes can use GPU tracing paths that
        // run only with one worker per GPU (packet-hybrid tracing,
        // PacketTracingCandidate, tiled phi pilots). Keep them on one worker.
        const bool gpuTracingShape=args.IsCatched("rosette_joined")||(args.IsCatched("p")&&(args.GetIntValue("p")==2||args.GetIntValue("p")==4)
            &&!args.IsCatched("incoh")&&config.refractiveImag==0&&tracePolicy=="auto");
        if(gpuTracingShape)return finish(1,"particle that may use one-worker GPU tracing (bullet, droxtal, joined rosette)");
        Require(devices.size()==gpus.size(),"GPU device list mismatch");
        if(Exists(path)){
            int threads=0;const int workers=readSaved(threads);threadsPerWorker=threads;
            return finish(workers,"decision saved in this result folder");
        }
        // A folder with a run but without a saved decision was started without
        // this rule; keep its single worker.
        if(Exists(root+"/configuration.txt")||Exists(root+"/memory_storage_v1.txt"))
            return finish(1,"existing result folder without an automatic decision");
        auto decide=[&](int workers,const std::string& reason){
            Atomic(path,header+"\n"+Number(workers)+" "+Number(threadsPerWorker)+"\n");return finish(workers,reason);};
        const int allowed=FullAutoPreparation::AllowedPhysicalCores(),slots=int(gpus.size())*2;
        report<<",\"allowed_physical_cores\":"<<allowed<<",\"gpus\":"<<gpus.size();
        if(slots>8)return decide(1,"more than four GPUs selected");
        // Measured: 2 x 4 threads on 8 cores. One worker gained nothing from 8
        // threads over 4, so a worker gets at most 8.
        const int threads=std::min(8,allowed/slots);
        if(threads<4)return decide(1,"fewer than 4 physical cores per worker");
        // fullauto gives each worker 65% of the available RAM divided by the
        // number of workers (hostBudgetMb); keep at least 2 GiB each.
        const long long availableMib=QueryRuntimeResourceSnapshot().ramAvailableKb/1024;
        report<<",\"ram_available_mib\":"<<availableMib;
        if(availableMib*65/100/slots<2048)return decide(1,"less than 2 GiB host memory budget per worker");
        // Each worker sizes its GPU batches from 0.44 of the free memory it sees
        // (0.88 shared by two), so a large particle gets smaller batches, not a
        // failure. Require a card of 8 GB class and one that no other job holds:
        // upstream left this mode off by default because extra workers only add
        // contention on a GPU that other calculations already use.
        report<<",\"devices\":[";
        for(size_t i=0;i<devices.size();++i){
            long long freeBytes=0,totalBytes=0;std::string error;
            // Exclusive-process mode would refuse the second worker's context.
            const bool shared=VisibleGpuAllowsSharedProcesses(devices[i]);
            const bool ok=shared&&QueryVisibleGpuMemoryTransient(devices[i],freeBytes,totalBytes,error);
            report<<(i?",":"")<<"{\"device\":"<<Quoted(gpus[i])<<",\"shared_compute_mode\":"<<(shared?"true":"false")
                <<",\"total_mib\":"<<totalBytes/1048576<<",\"free_mib\":"<<freeBytes/1048576<<"}";
            const std::string problem=!shared?"GPU not in the default (shared) compute mode"
                :!ok?"GPU memory query failed: "+error
                :totalBytes<7680LL*1048576?"GPU with less than 7.5 GiB of memory"
                :(freeBytes<4096LL*1048576||freeBytes<totalBytes/2)?"GPU memory held by other work (less than half or 4 GiB free)":"";
            if(!problem.empty()){report<<"]";return decide(1,problem);}
        }
        report<<"]";threadsPerWorker=threads;
        return decide(2,"enough physical cores, host memory and free GPU memory");
    }
    std::string WorkerIdentity(const std::string& gpu)const{
        return exe+"\n"+gpu+"\n"+Number(hostBudgetMb)+"\n"+Number(WorkersOnGpu(gpu))+"\n"+Number(WorkerGpuFraction(gpu))
            +(dispatchHostMiB?"\ndispatch_host_mib="+Number(dispatchHostMiB):"");
    }
    void ConfigureWorkerEnvironment(const std::string& gpu)const{
        if(config.useGpu){setenv("CUDA_VISIBLE_DEVICES",gpu.c_str(),1);unsetenv("MBS_GPU_DEVICE");
            if(WorkersOnGpu(gpu)>1&&(!getenv("MBS_GPU_MEM_FRACTION")||!*getenv("MBS_GPU_MEM_FRACTION")))
                setenv("MBS_GPU_MEM_FRACTION",Number(WorkerGpuFraction(gpu)).c_str(),1);
            // A CUDA worker's OpenMP team runs short packing regions between GPU
            // calls while its own tracing threads do the CPU work. Spinning idle
            // team threads took about a third of all worker CPU and slowed the
            // tracing threads on a busy machine; sleeping threads change no result.
            // An explicit user setting is kept.
            if(!getenv("OMP_WAIT_POLICY"))setenv("OMP_WAIT_POLICY","PASSIVE",1);}
        // Called only after fork. Keep the controller environment, saved inputs
        // and admission check intact. The child still enforces the live reserve.
        if(dispatchHostMiB){
            if(setenv("MBS_HOST_MEM_BUDGET_MB",Number(dispatchHostMiB).c_str(),1)!=0)_exit(125);
        }else if(!getenv("MBS_HOST_MEM_BUDGET_MB"))setenv("MBS_HOST_MEM_BUDGET_MB",Number(hostBudgetMb).c_str(),1);
    }
    std::string DispatchHostField()const{
        return dispatchHostMiB?",\"dispatch_host_mib\":"+Number(dispatchHostMiB):"";
    }
    std::string WorkerResourceFields(const std::string& gpu)const{
        return ",\"workers_on_gpu\":"+Number(WorkersOnGpu(gpu))+",\"host_budget_mb\":"+Number(hostBudgetMb)
            +DispatchHostField()+",\"gpu_memory_fraction\":"+Number(WorkerGpuFraction(gpu));
    }
    std::vector<std::string> base,gpus;std::vector<double> theta,weightTheta;
    std::vector<std::array<double,2>> weights;std::vector<unsigned> seeds;
    std::map<std::string,Job> cache;Kernel kernel;int phi=4,target=12,pilot=512,kernelCount=256;
    std::string kernelTrialNonce;size_t kernelTrialSequence=0;
    BoundedCache<Job> payloads{128*1024*1024};
    bool memoryMode=false,btrfsOutput=false;int checkpointInterval=0;double memoryCheckpointAt=0;
    std::unique_ptr<FullAutoMemoryStore::Store> memoryStore;
    std::unique_ptr<FullAutoMemoryStore::Scope> memoryScope;
    std::map<std::string,double> memoryLogTimes;
    std::map<std::string,uint64_t> memoryExportedGenerations;
    std::set<std::string> memoryPublishedGenerations;
    double memoryPublicAt=-1;size_t memoryCheckpoints=0;
    size_t memoryAbandonedTemps=0;
    double memoryCheckAt=-1;
    void CheckHostMemory(){
        const double now=Seconds();if(memoryCheckAt>=0&&now-memoryCheckAt<1)return;memoryCheckAt=now;
        const auto memory=HostMemoryReserve::Read();if(!HostMemoryReserve::Low(memory))return;
        payloads.Clear();
        const std::string detail="{\"reason\":\"host RAM reserve exhausted\",\"available_kib\":"+Number(memory.availableKb)
            +",\"reserve_kib\":"+Number(HostMemoryReserve::ReserveKb(memory.totalKb))+",\"completed_checkpoints_preserved\":true,\"automatic_restart\":false}";
        Record(root+"/resource_stop.json",detail);Log("host_memory_stop",detail);
        Require(false,"host RAM reserve exhausted; completed checkpoints are preserved. Free RAM or reduce concurrent jobs, then resume this output directory.");
    }
    static void DropPayload(Job& job){Matrix().swap(job.matrix);std::vector<double>().swap(job.angles);std::vector<std::array<double,5>>().swap(job.controls);std::vector<double>().swap(job.rowRefinement);}
    static size_t JobBytes(const Job& job){
        size_t bytes=sizeof(Job)+job.matrix.capacity()*sizeof(Mueller)+job.angles.capacity()*sizeof(double)
            +(job.inputAngles.capacity()+job.rowRefinement.capacity())*sizeof(double)+job.controls.capacity()*sizeof(std::array<double,5>);
        for(const auto* value:{&job.folder,&job.data,&job.summary,&job.identity,&job.weightHash,&job.executionHash,&job.warp,&job.indexMarkerHash})bytes+=value->capacity();
        return bytes;
    }
    std::shared_ptr<const Job> Payload(const Job& job){
        auto found=payloads.Get(job.identity);if(found)return found;
        // Restored indices are candidates only. Validate the complete source
        // graph before first use; eviction never removes this integrity check.
        if(job.matrix.empty()){
            if(!job.indexMarkerHash.empty())Require(FileHash(job.folder+"/complete.txt")==job.indexMarkerHash,"journal source marker changed");
            std::set<std::string> verified;ValidateStoredJob(job.folder,verified);
        }
        auto loaded=std::make_shared<Job>(job.matrix.empty()?Load(job,false):job);
        Require(loaded->angles.size()==loaded->inputAngles.size(),"sampling coordinates changed");
        for(size_t row=0;row<loaded->angles.size();++row)Require(std::fabs(loaded->angles[row]-loaded->inputAngles[row])<1e-10,"sampling coordinates changed");
        payloads.Put(job.identity,loaded,JobBytes(*loaded));return loaded;
    }
    Job Materialize(const Job& job){return *Payload(job);}
    // This is only a candidate index. SameSampling still verifies all optical
    // and execution options. Keep identity order identical to the old map scan:
    // overlapping angular rows must select the very same saved estimator.
    using SamplingKey=std::array<uint64_t,4>;
    using JobBucket=std::map<std::string,const Job*>;
    std::map<SamplingKey,JobBucket> samplingIndex;
    std::map<std::string,const Job*> folderIndex;
    static SamplingKey SamplingSlot(int n,unsigned seed,int depth,int offset){
        return {{uint64_t(n),uint64_t(seed),uint64_t(depth),uint64_t(offset)}};
    }
    #include "FullAutoCompactIndex.inc"
    #include "FullAutoSharedSources.inc"
    void CacheJob(const Job& job){
        // Timing-only matrices never become an estimator source or a saved
        // scientific job. The private request is removed after it is read.
        if(!kernelTrialNonce.empty()&&job.folder.compare(0,root.size()+15,root+"/kernel_trials/")==0)return;
        const auto key=SamplingSlot(job.count,job.seed,job.depth,job.offset);
        auto found=cache.find(job.identity);
        if(found!=cache.end()){
            const auto& old=found->second;
            Require(SamplingSlot(old.count,old.seed,old.depth,old.offset)==key&&old.folder==job.folder,
                    "cached identity changed sampling coordinates");
        }
        const bool newEntry=found==cache.end();
        if(newEntry&&job.count<=orientationBlock)++prefixLeafGeneration;
        if(!refinementParent.empty()&&job.folder.compare(0,root.size()+6,root+"/jobs/")==0)
            refinementLocalJobs.insert(job.folder.substr(root.size()+6));
        Job metadata=job;DropPayload(metadata);
        Job& stored=cache[job.identity];stored=std::move(metadata);
        if(!job.matrix.empty())payloads.Put(job.identity,std::make_shared<Job>(job),JobBytes(job));
        else payloads.Erase(job.identity);
        samplingIndex[key][job.identity]=&stored;folderIndex[job.folder]=&stored;
        if(newEntry)AppendIndex(job);
        if(packJobs&&!restoringIndex&&!unpackedOversizeJobs.count(job.identity)&&job.folder.compare(0,root.size()+6,root+"/jobs/")==0){
            try{packedInodesReleased+=PackedJobStore::Pack(job.folder);}
            catch(const PackedJobStore::Oversize& error){unpackedOversizeJobs.insert(job.identity);
                Log("checkpoint_pack_oversize_retained","{\"folder\":"+Quoted(job.folder)+",\"message\":"+Quoted(error.what())+",\"original_preserved\":true}");}
        }
    }
    const JobBucket& SamplingCandidates(int n,unsigned seed,int depth,int offset=0)const{
        static const JobBucket empty;
        const auto found=samplingIndex.find(SamplingSlot(n,seed,depth,offset));
        return found==samplingIndex.end()?empty:found->second;
    }
    // Grids are sorted. Narrow interpolation stencils must not scan every row
    // of each wide saved matrix just to select a handful of exact coordinates.
    // The caller still visits candidates in identity order, preserving the
    // first overlapping source and the last complete exact source.
    template<class Consumer> static void MatchingAngularRows(const std::vector<double>& stored,
            const std::vector<double>& requested,Consumer consume){
        if(requested.size()<stored.size()/8){
            for(double angle:requested){const auto at=std::lower_bound(stored.begin(),stored.end(),angle);
                if(at!=stored.end()&&*at==angle)consume(size_t(at-stored.begin()));}
        }else{
            size_t q=0;for(size_t r=0;r<stored.size()&&q<requested.size();++r){
                while(q<requested.size()&&requested[q]<stored[r])++q;
                if(q<requested.size()&&requested[q]==stored[r])consume(r);
            }
        }
    }
    int initial=1024,minimum=256,maxCount=67108864,roundLimit=32,baseRoundLimit=32,startTheta=33;
    int maxTheta=2147483647,stablePasses=1,minPhi=1,maxPhi=2147483647;
    int prepareThreadCap=1;std::map<std::string,FullAutoPreparation::Profile> preparationProfiles;
    int workerThreads=4,workerChunk=0,analyticMeanThreads=1;long long hostBudgetMb=0;
    // Workers per GPU chosen by AutomaticGpuWorkers (1 when it was not used) and
    // its report, recorded once the result folder's storage is configured.
    int automaticGpuWorkers=1;std::string automaticGpuWorkersReport;
    std::string resourcePolicy="auto",rotationPolicy="auto",cutoffPolicy="auto",selectedCutoff="requested";
    bool cutoffUpgrade=false;
    bool tuneCutoffs=false,autoGpus=false;int rotationBeta=1,rotationGamma=1;double rotationError=0,cutoffError=0;
    std::vector<std::string> gpuCandidates;
    double eps=.01,interpolation=.0025,statistical=.0075;bool controls=true;
    bool mirror=false;std::string mirrorPolicy="auto";double mirrorError=0;
    bool symmetryChecks=true, pairedMirrorAudit=false;
    bool bodyXZMirror=false;
    std::string recordedMirrorDecision;
    std::set<std::string> verifiedMirrorGrids;
    bool angularCache=true,sharedMeans=false;size_t assembledJobs=0,reusedRows=0,newRows=0;
    bool incremental=true;int orientationBlock=65536;size_t savedOrientationBlocks=0;
    std::string controlPolicy="auto";int thetaAuditCount=0;
    bool extendCutoffChild=false,reuseCutoffDepth=false,shareMiddleDepth=false;
    bool phiScoreFloor=false,unknownRoundFeedback=false,pricedSubround=false;
    bool phiRowCost=false,automaticRowCost=false;
    bool costedInterpolationKnots=false,packColumnSuffix=false;

    static bool PlanningOption(const char* name,bool fallback){
        const char* mode=std::getenv(name);
        if(!mode)return fallback;
        const std::string value(mode);
        Require(value=="0"||value=="1",std::string("invalid planning option ")+name);
        return value=="1";
    }
    void ConfigurePlanning(bool defaults){
        packColumnSuffix=PlanningOption("MBS_FULLAUTO_PACK_COLUMN_SUFFIX",defaults)&&
            config.useGpu&&coherent&&!go&&!nonconvexGeometry&&args.IsCatched("p")&&args.GetIntValue("p")==1;
        productivePadding=PlanningOption("MBS_FULLAUTO_PRODUCTIVE_PADDING",false)&&config.useGpu
            &&nonconvexGeometry&&coherent&&!go&&angularCache;
        extendCutoffChild=PlanningOption("MBS_FULLAUTO_EMBEDDED_PREFIX_GROWTH",defaults)&&coherent&&!go&&incremental&&angularCache;
        reuseCutoffDepth=PlanningOption("MBS_FULLAUTO_CUTOFF_DEPTH_WINDOWS",defaults)&&extendCutoffChild&&depthSharing;
        shareMiddleDepth=PlanningOption("MBS_FULLAUTO_SHARE_MIDDLE_DEPTH",defaults)&&reuseCutoffDepth;
        // A pole can give exactly the same maximum interval for several
        // azimuth rules. Price the *other* rows as well on dense hollow
        // column grids, where the queue can sample each row separately.
        // Keep old/compatible resume policies and explicit choices intact.
        automaticRowCost=defaults && compatibleHash.empty() && config.useGpu && coherent && !go
            && !fixedPhi && !args.IsCatched("fullauto_phi_cost") && local && incremental
            && angularCache && QueueEnabled() && kernel.pipeline && nonconvexGeometry
            && args.IsCatched("p") && args.GetIntValue("p")==10 && !config.adaptive.loadedFromFile
            && !refinementWindow && !args.IsCatched("fullauto_theta_audit")
            && FullAutoThetaPilotPlan::PreferDirect(theta,33,maximumDiameter,config.wavelengthUm);
        phiRowCost=automaticRowCost || (args.IsCatched("fullauto_phi_cost")
            && args.GetStringValue("fullauto_phi_cost")=="rows");
        // The peak-error lower bound is not a bound for the mean row cost.
        phiScoreFloor=PlanningOption("MBS_FULLAUTO_PHI_SCORE_FLOOR",defaults)&&coherent&&!go&&!fixedPhi&&!phiRowCost;
        unknownRoundFeedback=PlanningOption("MBS_FULLAUTO_UNKNOWN_ROUND_FEEDBACK",defaults);
        pricedSubround=PlanningOption("MBS_FULLAUTO_PRICED_SUBROUND",defaults)&&unknownRoundFeedback;
    }
    bool local=true,ratios=true,phiRecheck=true,polarControls=true,finalChecks=false,finalAudit=false,physicsAudit=false;
    std::vector<std::array<Mueller,2>> polarWeights;
    double lastRatio=0,lastAnalyticError=0,lastCombined=-1,lastIndependentCombined=-1;bool independentPassed=false,independentNeedsSampling=true;
    std::string angularSamplingStatus=",\"angular_sampling_checked\":false";
    int fixedPhi=0;std::string requestedMeanCache;bool coherent=true,fixedPipeline=false,fixedBlock=false,fixedWarp=false;
    // Sparse exceptions to the current phi rule. Each theta has one complete
    // estimator (all depths and seeds); never average unlike phi prefixes.
    std::map<size_t,int> thetaPhi;
    int PhiForTheta(size_t id)const{const auto p=thetaPhi.find(id);return p==thetaPhi.end()?phi:p->second;}
    bool depthSharing=true,depthVerified=false,nonconvexGeometry=false;
    bool DepthSharingRequested(){
        if (go || UsesIntegratedPhi(args)) return false;
        if (!nonconvexGeometry) return On("fullauto_depth_share");
        // A shared tree can still repeat a lower solution already cached
        // from the previous level. Keep this explicit on hollow particles.
        return args.IsCatched("p") && args.GetIntValue("p",0)==10 &&
            !args.IsCatched("gpu_trace") && On("fullauto_depth_share",false);
    }
    bool completedCheckpoint=false;
    bool automaticJoinedRosette=false;
    bool capNonconvexDepth=false;
    int AnchorDepth()const{return capNonconvexDepth?std::min(12,FullAutoDepthSelection::Anchor(depthMaximum)):FullAutoDepthSelection::Anchor(depthMaximum);}
    int ReferenceDepth()const{return capNonconvexDepth?std::min(10,FullAutoDepthSelection::Reference(depthMaximum)):FullAutoDepthSelection::Reference(depthMaximum);}
    int AuditDepth()const{return capNonconvexDepth?(target==12?10:std::min(12,target+2)):target+2;}
    bool autoDepth=false,depthFallback=false;int depthStart=6,depthMaximum=18;double depthFraction=.25,depthBudget=0,maximumEdge=0,maximumDiameter=0,particleVolume=0;
    double estimatedOrientations=0,estimatedBeta=0,estimatedGamma=0,empiricalFinal=0;
    int depthPilot=512;std::string initialModel="empirical",depthOrder="auto";bool startupKernel=false;std::string initialSource="explicit";
    std::vector<bool> goCheckRows;double goCheckLo=0,goCheckHi=180;
    bool GOChecked(size_t row)const{return goCheckRows.empty()||goCheckRows.at(row);}
    std::string GOCheckFields()const{
        if(!go)return "";
        return ",\"go_check_range_deg\":"+(goCheckRows.empty()?std::string("null"):("["+Number(goCheckLo)+","+Number(goCheckHi)+"]"))
            +",\"go_check_scope\":"+Quoted(goCheckRows.empty()?"all finite bins and observed positive poles":"selected finite-bin centers inclusive; poles excluded")
            +",\"go_excluded_rows_retained\":true";
    }
    bool collecting=false;bool go=false;std::string workQueuePolicy="auto";
    std::vector<Job> pendingJobs;
    std::vector<std::vector<std::string>> pendingCommands;
    std::string workerPolicy="auto",tracePolicy="auto";
    std::array<std::unique_ptr<WorkerService>,8> services;
    // A refused wide resident packet lowers only execution chunk caps for
    // this controller invocation/resource identity. Never checkpoint it as
    // an optical or sampling parameter.
    std::map<std::string,int> gpuChunkRetryCaps;
    std::string localPolicy="auto";
    Engine(const ArgPP& a,const RunConfig& c):args(a),config(c){}
    void Log(const std::string& event,const std::string& payload){
        if(memoryMode){
            const bool noisy=event=="worker_start"||event=="worker_complete"||event=="worker_cache_reuse"
                ||event=="cutoff_correction_start"||event=="cutoff_correction_complete"
                ||event=="worker_dispatch_summary"||event=="prefix_assembly_profile"||event=="work_queue_lookahead"
                ||(event=="parameter_snapshot"&&(payload.find("orientation_progress.json")!=std::string::npos
                    ||payload.find("execution_progress.json")!=std::string::npos));
            // MBSDEV_LOG_ALL=1 keeps every event for profiling; it changes no decision.
            // The name deliberately lacks the MBS_ prefix, so it stays out of run signatures.
            static const bool logAll=[]{const char* v=getenv("MBSDEV_LOG_ALL");return v&&std::string(v)=="1";}();
            if(noisy&&!logAll){const auto previous=memoryLogTimes.find(event);const double now=Seconds();
                if(previous!=memoryLogTimes.end()&&now-previous->second<10)return;
                memoryLogTimes[event]=now;
            }
        }
        if(!journal.is_open()){
            const std::string path=root+(publicRoot.empty()?"/fullauto_history.jsonl":"/run.log");
            if(Exists(path)){std::ifstream previous(path.c_str(),std::ios::binary);previous.seekg(0,std::ios::end);
                if(previous.tellg()>0){previous.seekg(-1,std::ios::end);char last;previous.get(last);if(last!='\n'){std::ofstream repair(path.c_str(),std::ios::app);repair<<'\n';}}}
            journal.open(path.c_str(),std::ios::app);Require(bool(journal),"cannot open adaptive history");
        }
        const double utc=std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
        journal<<"{\"schema\":1,\"unix_seconds\":"<<Number(utc)<<",\"elapsed_seconds\":"<<Number(Seconds()-runStarted)
            <<",\"method\":"<<Quoted(go?"go":"po")<<",\"cpu_workers\":"<<(config.useGpu?0:gpus.size())<<",\"controller_pid\":"<<getpid()<<",\"sequence\":"<<++journalSequence<<",\"event\":"<<Quoted(event)<<",\"data\":"<<CompactJson(payload)<<"}\n";
        journal.flush();Require(bool(journal),"adaptive history write failed");
    }
    void Record(const std::string& path,const std::string& text){
        Atomic(path,text);const auto slash=path.find_last_of('/');const std::string name=path.substr(slash==std::string::npos?0:slash+1);
        const bool json=name.size()>5&&name.substr(name.size()-5)==".json";
        Log("parameter_snapshot","{\"file\":"+Quoted(name)+",\"value\":"+(json?text:Quoted(text))+"}");
        if(memoryMode&&name=="execution_progress.json")ExportMemoryObservation(path,text);
        ExportMemoryPublic(name=="intermediate_current.json"||name=="final_parameters.json");
        ExportCompactResults(name=="intermediate_current.json"||name=="final_parameters.json");
    }
    #include "FullAutoMemoryRuntime.inc"
    #include "FullAutoResultLayout.inc"
    #include "FullAutoExecutionProgress.inc"
    std::string DepthAccuracyFields()const{
        return ",\"depth_selection_fallback\":"+std::string(depthFallback?"true":"false")
            +",\"depth_accuracy_scope\":"+Quoted(depthFallback?"unverified at requested maximum":autoDepth?"automatic finite-depth pilot":"explicit fixed depth")
            +",\"accuracy_conditional_on_fixed_depth\":"+std::string(depthFallback?"true":"false");
    }
    std::string PhiIntegrationFields() const {
        if(args.IsCatched("phi_fourier"))return R"(,"azimuth_integration":"fourier_parseval","phi_is_output_cell":true)";
        if(args.IsCatched("phi_bandlimit"))return R"(,"azimuth_integration":"bessel_bandlimit","phi_is_output_cell":true)";
        if(automaticRowCost)return R"(,"phi_cost":"rows","phi_cost_source":"automatic_hollow_column")";
        if(phiRowCost)return R"(,"phi_cost":"rows")";
        if(args.IsCatched("fullauto_phi_cost"))return R"(,"phi_cost":"peak")";
        return "";
    }
    std::string Parameters(const std::string& state)const{
        std::ostringstream out;out<<"{\"configuration_fnv1a64\":"<<Quoted(signature)<<",\"binary_fnv1a64\":"<<Quoted(binaryHash)
            <<PhiIntegrationFields()<<DepthAccuracyFields()<<",\"working_storage\":"<<MemoryStorageReport()
            <<",\"compatible_origin_binary_fnv1a64\":"<<Quoted(compatibleHash)
            <<RefinementFields()<<GOCheckFields()<<",\"requested_options\":"<<requestedOptions<<",\"effective_worker_base\":[";
        for(size_t i=0;i<base.size();++i)out<<(i?",":"")<<Quoted(base[i]);
        out<<"],\"epsilon\":"<<Number(eps)<<",\"interpolation_budget\":"<<Number(interpolation)<<",\"statistical_budget\":"<<Number(statistical)<<",\"error_budget_policy\":"<<Quoted(go?"fixed-go":BudgetPolicy())<<",\"statistical_budget_role\":\"conservative floor; PO uses component pointwise sums\""
            <<",\"pilot_count\":"<<pilot<<",\"kernel_pilot_count\":"<<kernelCount<<",\"dense_theta_pilot_count\":"<<thetaAuditCount
            <<",\"initial_model\":"<<Quoted(initialModel)<<",\"estimated_final_orientation_count\":"<<Number(empiricalFinal)<<",\"depth_pilot_count\":"<<depthPilot<<",\"depth_search_order\":"<<Quoted(depthOrder)<<",\"initial_source\":"<<Quoted(initialSource)<<",\"maximum_edge_um\":"<<Number(maximumEdge)<<",\"maximum_diameter_um\":"<<Number(maximumDiameter)<<",\"oldauto_N_beta_estimate\":"<<Number(estimatedBeta)<<",\"oldauto_N_gamma_estimate\":"<<Number(estimatedGamma)<<",\"oldauto_orientation_estimate\":"<<Number(estimatedOrientations)<<",\"initial_count\":"<<initial<<",\"minimum_correction_count\":"<<minimum<<",\"max_count\":"<<maxCount<<",\"base_max_rounds\":"<<baseRoundLimit<<",\"max_rounds\":"<<roundLimit
            <<",\"initial_theta_support\":"<<startTheta<<",\"max_theta_evaluations\":"<<maxTheta<<",\"min_phi\":"<<minPhi<<",\"max_phi\":"<<maxPhi
            <<",\"stable_passes\":"<<stablePasses<<",\"automatic_depth\":"<<(autoDepth?"true":"false")<<",\"depth_start\":"<<depthStart<<",\"depth_maximum\":"<<depthMaximum<<",\"depth_budget\":"<<Number(depthBudget)<<",\"physical_target_depth\":"<<target<<",\"phi\":"<<phi
            <<",\"effective_analytic_mean_threads\":"<<(dispatchThreads?dispatchThreads:analyticMeanThreads)<<",\"angular_audit_policy\":"<<Quoted(angularAuditPolicy)<<",\"short_packet_policy\":"<<Quoted(shortPacketPolicy)<<DispatchHostField()<<",\"dispatch_threads\":"<<dispatchThreads<<",\"worker_lifetime\":"<<Quoted(workerPolicy)<<",\"trace_policy\":"<<Quoted(tracePolicy)<<",\"joined_rosette_cpu_facets_default\":"<<(joinedRosetteCpuFacets?"true":"false")<<",\"analytic_mean_threads\":"<<analyticMeanThreads<<",\"worker_threads\":"<<workerThreads<<",\"worker_chunk\":"<<workerChunk<<",\"orientation_block\":"<<orientationBlock
            <<",\"host_memory_budget_mib\":"<<hostBudgetMb<<",\"selected_gpus\":[";
        for(size_t i=0;i<gpus.size();++i)out<<(i?",":"")<<Quoted(gpus[i]);
        out<<"],\"dispatch_gpus\":[";for(size_t i=0;i<WorkerGpus().size();++i)out<<(i?",":"")<<Quoted(WorkerGpus()[i]);
        out<<"],\"active_worker_slots\":"<<std::min(WorkerGpus().size(),size_t(8))<<",\"resource_policy\":"<<Quoted(resourcePolicy)<<",\"rotation_policy\":"<<Quoted(rotationPolicy)<<",\"cutoff_policy\":"<<Quoted(cutoffPolicy)
            <<",\"symmetry_numerical_checks\":"<<(pairedMirrorAudit?"true":"false")<<",\"mirror_check_mode\":"<<Quoted(go?"go":!symmetryChecks?"manual":pairedMirrorAudit?"audit":"geometry")<<",\"mirror_policy\":"<<Quoted(mirrorPolicy)<<",\"controls_policy\":"<<Quoted(controlPolicy)<<",\"local_policy\":"<<Quoted(localPolicy)
            <<",\"work_queue_policy\":"<<Quoted(workQueuePolicy)<<",\"angular_cache\":"<<(angularCache?"true":"false")<<",\"incremental\":"<<(incremental?"true":"false")
            <<",\"nonconvex_geometry\":"<<(nonconvexGeometry?"true":"false")
            <<",\"coherent\":"<<(coherent?"true":"false")<<",\"depth_sharing\":"<<(depthSharing?"true":"false")<<",\"ratio_accuracy\":"<<(ratios?"true":"false")
            <<",\"phi_recheck\":"<<(phiRecheck?"true":"false")<<",\"polarization_controls\":"<<(polarControls?"true":"false")
            <<",\"final_checks\":"<<(finalChecks?"true":"false")<<",\"final_physics_audit\":"<<(PhysicalAuditEnabled()?"true":"false")<<",\"independent_final_audit\":"<<(finalAudit?"true":"false")<<",\"physics_audit\":"<<(physicsAudit?"true":"false")
            <<",\"requested_theta_rows\":"<<theta.size()<<",\"requested_theta_file\":"<<Quoted(root+"/requested_theta.csv")
            <<",\"final_orientation_budget_file\":"<<Quoted(root+"/orientation_budget.csv")<<",\"selected_state\":"<<state<<"}";return out.str();
    }
    int Int(const std::string& key,int fallback){return args.IsCatched(key)?args.GetIntValue(key):fallback;}
    bool On(const char* key,bool fallback=true){return args.IsCatched(key)?args.GetStringValue(key)=="on":fallback;}
    bool PhysicalAuditEnabled()const{return finalChecks&&(physicsAudit||autoDepth);}
    bool ConfiguredFinalChecks(){
        // Explicit master policy wins. An explicit positive audit request is
        // itself an opt-in; never silently ignore it because of the new default.
        if(args.IsCatched("fullauto_final_checks"))return On("fullauto_final_checks",false);
        return (args.IsCatched("fullauto_final_audit")&&On("fullauto_final_audit",false))
            ||(args.IsCatched("fullauto_physics_audit")&&On("fullauto_physics_audit",false));
    }
    int RequiredProductionPasses() const {
        const int count=(!args.IsCatched("convergence_passes")&&!config.adaptive.stablePassesExplicit)
            ?1:config.adaptive.stablePasses;
        Require(count>=1&&count<=8,"convergence passes must be in [1,8]");return count;
    }
    void RecordFinalChecksPolicy(){
        const std::string path=root+"/final_checks_policy.json";
        const bool saved= !Exists(path)||CompactJson(Read(path)).find("\"final_checks\":false")==std::string::npos;
        Require(!Exists(root+"/final_outputs.fnv")||saved==finalChecks,
            "completed final-checks policy differs; preserve the saved policy or use a new output directory");
        if(Exists(root+"/final_outputs.fnv"))return; // Verify the original hashed receipt, never repair it here.
        Record(path,"{\"schema\":1,\"final_checks\":"+std::string(finalChecks?"true":"false")
            +",\"independent_audit_enabled\":"+(finalAudit?"true":"false")
            +",\"final_physics_audit_enabled\":"+(PhysicalAuditEnabled()?"true":"false")
            +",\"required_production_passes\":"+Number(stablePasses)
            +",\"production_passes_explicit\":"+((args.IsCatched("convergence_passes")||config.adaptive.stablePassesExplicit)?"true":"false")
            +",\"production_convergence_retained\":true,\"startup_depth_selection_retained\":true,\"skipped_checks_are_unverified\":true}");
    }
    void Init(int argc,const char* argv[],double edge=0,double diameter=0,double volume=0,bool nonconvex=false) {
        maximumEdge=edge;maximumDiameter=diameter;particleVolume=volume;
        go=config.method==RunMethod::GeometricalOptics;Require(!config.useFft,"requires a direct solver");
        for(const char* key:{"analytic_mean_reference","haar_mirror_audit","multigrid","multikeq","multikeq_list","orientfile_dedup","analytic_facet_samples","analytic_control_weights","analytic_backscatter","analytic_azimuth_gaussian","owen_avg"})
            Require(!args.IsCatched(key),std::string("unsupported modifier --")+key+"; run one coherent size without external controls");
        shortPacketPolicy=args.IsCatched("fullauto_short_packets")?args.GetStringValue("fullauto_short_packets"):"auto";
        angularAuditPolicy=args.IsCatched("fullauto_audit_angular")?args.GetStringValue("fullauto_audit_angular"):"auto";
        dispatchThreads=Int("fullauto_dispatch_threads",0);
        dispatchHostMiB=Int("fullauto_dispatch_host_mib",0);
        if(args.IsCatched("fullauto_dispatch_host_mib"))
            Require(dispatchHostMiB>=64&&dispatchHostMiB<=1048576&&args.IsCatched("fullauto_resume_compatible")&&
                    args.IsCatched("fullauto_dispatch_gpus")&&dispatchThreads>0&&config.useGpu&&!go,
                    "worker RAM override requires compatible CUDA PO resume with explicit dispatch");
        dispatchPipeline=args.IsCatched("fullauto_dispatch_pipeline");
        if(dispatchPipeline)Require(config.useGpu&&!go&&args.GetStringValue("fullauto_dispatch_pipeline")=="on"&&args.IsCatched("fullauto_resume_compatible"),
            "dispatch pipeline override requires CUDA PO, on, and certified compatible resume");
        Require(!dispatchThreads||(config.useGpu&&!go&&dispatchThreads>0),"dispatch threads require CUDA physical optics and a positive count");
        Require(!dispatchThreads||args.IsCatched("fullauto_resume_compatible")||(!args.IsCatched("threads")&&!args.IsCatched("po_prepare_threads")&&!args.IsCatched("analytic_mean_threads")),
            "dispatch threads override saved explicit pools only with --fullauto-resume-compatible; otherwise conflicting thread flags");
        const RuntimeEnvironmentSnapshot environment=QueryRuntimeEnvironmentSnapshot();
        Require(environment.experimental.empty() || args.IsCatched("allow_experimental_environment"),"unset experimental MBS_* variables or acknowledge --allow-experimental-environment");
        for(const char* name:{"OMPI_COMM_WORLD_SIZE","PMI_SIZE","MV2_COMM_WORLD_SIZE"}){const char* v=getenv(name);Require(!v||std::atoi(v)<=1,"use one MPI rank; controller launches its own GPU workers");}
        char path[4096];ssize_t n=readlink("/proc/self/exe",path,sizeof(path)-1);Require(n>0,"cannot locate executable");path[n]=0;exe=path;binaryHash=FileHash(exe);
        root=args.IsCatched("o")?args.GetStringValue("o"):"fullauto_result";
        if(args.IsCatched("fullauto_extend_rounds")||args.IsCatched("fullauto_check_resume")){
            for(const char* item:{"/configuration.txt","/memory_storage_v1.txt","/fullauto_checkpoint.bin"})
                Require(Exists(root+item),"existing PO memory checkpoint required: missing "+root+item);
        }
        Require(root.find('%')==std::string::npos,"output placeholders are not supported; use an explicit directory");Directory(root);
        char* full=realpath(root.c_str(),nullptr);Require(full!=nullptr,"cannot resolve output directory");root=full;free(full);
        ConfigureResultLayout();
        eps=args.GetDoubleValue("fullauto");interpolation=eps*.25;statistical=eps-interpolation;
        if(args.IsCatched("fullauto_refine_window")){
            refinementWindow=true;refinementLo=args.GetDoubleValue("fullauto_refine_window",0);
            refinementHi=args.GetDoubleValue("fullauto_refine_window",1);refinementEps=args.GetDoubleValue("fullauto_refine_window",2);
            Require(!go&&std::isfinite(refinementLo)&&std::isfinite(refinementHi)&&refinementLo>=0&&refinementHi<=180&&refinementLo<refinementHi,
                "refinement window requires PO and 0 <= TH1 < TH2 <= 180");
            Require(std::isfinite(refinementEps)&&refinementEps>0&&refinementEps<1,"refinement tolerance must be a fraction in (0,1)");
        }
        localPolicy=args.IsCatched("fullauto_local")?args.GetStringValue("fullauto_local"):"auto";local=localPolicy!="off";ratios=On("fullauto_ratios");phiRecheck=On("fullauto_phi_recheck");
        polarControls=On("fullauto_polar_controls");finalChecks=ConfiguredFinalChecks();finalAudit=finalChecks&&On("fullauto_final_audit");physicsAudit=On("fullauto_physics_audit",false);
        if(go&&args.IsCatched("cutoff_profile")&&args.GetStringValue("cutoff_profile")=="balanced")physicsAudit=true;
        coherent=!go&&!args.IsCatched("incoh");
        nonconvexGeometry=nonconvex;depthSharing=DepthSharingRequested();
        fixedPhi=args.IsCatched("nphi")?args.GetIntValue("nphi"):(args.IsCatched("grid")?args.GetIntValue("grid",args.GetArgNumber("grid")-2):0);
        if(UsesIntegratedPhi(args)) {
            // This slot holds the average over the full azimuth.
            fixedPhi=1;
            phiRecheck=false;
            polarControls=false;
        }
        // CUDA PO starts from the orientation pipeline (CPU tracing overlaps GPU
        // diffraction; its two host packets share the same memory budget).
        // Kernel calibration still times the plain layout and can select it;
        // when its soft budget ends early the default is kept, so the default
        // is what most short runs use. A resumed run restores its saved layout.
        fixedPipeline=args.IsCatched("orientation_pipeline");kernel.pipeline=fixedPipeline||(config.useGpu&&!go);
        if(const char* v=getenv("MBS_GPU_BLOCK")){int n=std::atoi(v);Require(std::string(v)==std::to_string(n)&&(n==64||n==128||n==256),"MBS_GPU_BLOCK must be 64, 128 or 256");kernel.block=n;fixedBlock=true;}
        if(const char* v=getenv("MBS_GPU_WARP_BEAMS")){Require(std::string(v)=="0"||std::string(v)=="1","MBS_GPU_WARP_BEAMS must be 0 or 1");kernel.warp=std::string(v)=="1"?"warp":"thread";fixedWarp=true;}
        if(args.IsCatched("analytic_mean_cache"))requestedMeanCache=args.GetStringValue("analytic_mean_cache");
        angularCache=!args.IsCatched("fullauto_angular_cache")||args.GetStringValue("fullauto_angular_cache")!="off";
        workerPolicy=args.IsCatched("fullauto_workers")?args.GetStringValue("fullauto_workers"):"auto";
        tracePolicy=args.IsCatched("po_trace_backend")?args.GetStringValue("po_trace_backend"):(args.IsCatched("fullauto_trace")?args.GetStringValue("fullauto_trace"):"auto");
        if(args.IsCatched("prism_azimuth") && tracePolicy=="auto")tracePolicy="cpu";
        if(tracePolicy=="hybrid"||tracePolicy=="packet-hybrid")kernel.pipeline=fixedPipeline=true;
        workQueuePolicy=args.IsCatched("fullauto_work_queue")?args.GetStringValue("fullauto_work_queue"):"auto";
        incremental=!args.IsCatched("fullauto_incremental")||args.GetStringValue("fullauto_incremental")!="off";
        orientationBlock=Int("fullauto_orientation_block",65536);
        Require(orientationBlock>0&&(orientationBlock&(orientationBlock-1))==0,"orientation block must be a positive power of two");
        resourcePolicy=args.IsCatched("fullauto_resources")?args.GetStringValue("fullauto_resources"):"auto";
        rotationPolicy=args.IsCatched("fullauto_rotation")?args.GetStringValue("fullauto_rotation"):"auto";
        cutoffPolicy=args.IsCatched("fullauto_cutoffs")?args.GetStringValue("fullauto_cutoffs"):"auto";
        cutoffUpgrade=args.IsCatched("fullauto_cutoff_upgrade");
        if(cutoffUpgrade){
            Require(args.GetStringValue("fullauto_cutoff_upgrade")=="staged"&&cutoffPolicy=="auto"&&!go,
                "cutoff upgrade requires PO, original auto policy, and target staged");
            Require(args.IsCatched("fullauto_resume_compatible"),"cutoff upgrade requires certified compatible resume");
            for(const char* key:{"r","cutoff_profile","beam_cutoff","beam_cutoff_j","beam_cutoff_area","beam_cutoff_importance","trace_cutoff","trace_cutoff_j","trace_cutoff_area","trace_cutoff_importance"})
                Require(!args.IsCatched(key),"cutoff upgrade cannot override explicit native cutoffs");
        }
        workerChunk=Int("chunk",0);
        mirrorPolicy=args.IsCatched("mirror_gamma")?"on":(args.IsCatched("fullauto_mirror")?args.GetStringValue("fullauto_mirror"):"auto");
        symmetryChecks=!args.IsCatched("fullauto_symmetry_checks")||args.GetStringValue("fullauto_symmetry_checks")!="off";
        pairedMirrorAudit=args.IsCatched("fullauto_symmetry_checks")&&args.GetStringValue("fullauto_symmetry_checks")=="audit";
        Require(symmetryChecks||(!go&&args.IsCatched("sym")),"manual symmetry requires PO and explicit --symmetry");
        pilot=Int("fullauto_pilot",512);kernelCount=Int("fullauto_kernel",256);initial=Int("fullauto_initial",1024);
        thetaAuditCount=Int("fullauto_theta_audit",(!args.IsCatched("grid")&&!args.IsCatched("tgrid"))?std::min(pilot,256):0);
        Require(thetaAuditCount>=0&&thetaAuditCount<=2147483646,"invalid theta audit count");
        minimum=Int("fullauto_correction",256);maxCount=Int("maxorient",67108864);roundLimit=Int("fullauto_rounds",32);startTheta=Int("fullauto_theta_start",33);
        for(int v:{pilot,kernelCount,initial,minimum,maxCount})Require(v>0&&v<2147483647,"counts must fit positive signed32bit");
        Require(roundLimit>0&&startTheta>=2,"invalid round/theta limits");
        if(config.adaptive.loadedFromFile){
            pilot=Int("fullauto_pilot",std::max(config.adaptive.minPilotOrientations,std::min(512,config.adaptive.maxPilotOrientations)));
            initial=Int("fullauto_initial",config.adaptive.minOrientations);
            if(!args.IsCatched("maxorient")&&config.adaptive.maxOrientations>0)maxCount=config.adaptive.maxOrientations;
            roundLimit=Int("fullauto_rounds",config.adaptive.maxJointSweeps);
            startTheta=Int("fullauto_theta_start",config.adaptive.minThetaPoints);maxTheta=config.adaptive.maxThetaPoints;
            minPhi=config.adaptive.minPhiPoints;maxPhi=config.adaptive.maxPhiPoints;
        }
        if(args.IsCatched("max_theta_points"))maxTheta=config.adaptive.maxThetaPoints;
        if(args.IsCatched("max_phi_points"))maxPhi=config.adaptive.maxPhiPoints;
        if(fixedPhi){phi=fixedPhi;minPhi=fixedPhi;if(!args.IsCatched("max_phi_points"))maxPhi=fixedPhi;}
        if(!args.IsCatched("fullauto_theta_start"))startTheta=std::min(startTheta,std::max(2,(maxTheta<1000?(maxTheta+3)/4:33)));
        Require(startTheta<=maxTheta,"initial theta support exceeds explicit theta limit");
        stablePasses=RequiredProductionPasses();
        if(!args.IsCatched("fullauto_initial"))initial=std::min(initial,maxCount);
        if(!args.IsCatched("fullauto_correction"))minimum=std::min(minimum,maxCount);
        if(!args.IsCatched("fullauto_pilot"))pilot=std::min(pilot,maxCount);
        if(!args.IsCatched("fullauto_kernel"))kernelCount=std::min(kernelCount,maxCount);
        initial=Power2(initial);minimum=Power2(minimum);Require(initial<=maxCount&&minimum<=maxCount,"rounded counts exceed max-orientations");
        for(int v:{pilot,kernelCount,initial,minimum,maxCount})Require(v>0&&v<2147483647,"invalid configured counts");
        Require(roundLimit>0&&startTheta>=2&&maxTheta>=2&&minPhi>0&&maxPhi>=minPhi,"invalid configured limits");
        baseRoundLimit=roundLimit;
        if(args.IsCatched("fullauto_extend_rounds")){
            const int extended=Int("fullauto_extend_rounds",0);
            Require(extended>baseRoundLimit,"--fullauto-extend-rounds must exceed the original round limit");
            roundLimit=extended;
        }
        autoDepth=!args.IsCatched("n")&&On("fullauto_depth_search");
        automaticJoinedRosette=autoDepth && coherent && args.IsCatched("rosette_joined");
        depthStart=Int("fullauto_depth_start",6);
        depthMaximum=Int("fullauto_depth_max",nonconvex&&!automaticJoinedRosette?12:18);
        capNonconvexDepth=nonconvex&&autoDepth&&depthMaximum<=12;
        if(args.IsCatched("fullauto_depth_percent"))depthFraction=args.GetDoubleValue("fullauto_depth_percent")/100.;
        target=args.IsCatched("n")?config.maxReflections:depthStart;depthBudget=autoDepth?eps*depthFraction:0;
        Require(!autoDepth||depthBudget>0,"automatic depth budget underflow");
        Require(target>0&&depthStart>0&&depthMaximum>=depthStart&&depthMaximum<=28,"invalid depth search range");
        if(maximumEdge>0||(args.IsCatched("p")&&args.GetIntValue("p")==1)){
            if(!(maximumEdge>0)&&args.IsCatched("p")&&args.GetIntValue("p")==1)maximumEdge=std::max(args.GetDoubleValue("p",1),args.GetDoubleValue("p",2)/2);
            const double xi=.69*config.wavelengthUm/maximumEdge,step=xi/16;
            const double betaFactor=args.IsCatched("sym")?args.GetDoubleValue("sym",0):1,gammaFactor=args.IsCatched("sym")?args.GetDoubleValue("sym",1):1;
            estimatedBeta=std::max(3.,std::ceil(3.14159265358979323846/betaFactor/step));
            estimatedGamma=std::max(3.,std::ceil(2*3.14159265358979323846/gammaFactor/step));
            estimatedOrientations=estimatedBeta*estimatedGamma;
        }
        initialModel=args.IsCatched("fullauto_initial_model")?args.GetStringValue("fullauto_initial_model"):"empirical";
        depthOrder=args.IsCatched("fullauto_depth_order")?args.GetStringValue("fullauto_depth_order"):"auto";
        initialSource=args.IsCatched("fullauto_initial")?"explicit CLI":(config.adaptive.loadedFromFile?"adaptive-config":"pending empirical geometry model");

        controlPolicy=args.IsCatched("fullauto_controls")?args.GetStringValue("fullauto_controls"):((args.IsCatched("analytic_facet_average")||args.IsCatched("analytic_shadow_control"))?"on":"auto");
        if(controlPolicy=="auto"&&(args.IsCatched("analytic_facet_average")||args.IsCatched("analytic_shadow_control")))controlPolicy="on";
        // The sampled controls use individual azimuths. They would be
        // inconsistent with a worker returning only the full integral.
        if(UsesIntegratedPhi(args))controlPolicy="off";
        // These controls are facet SELF intensities, with a Haar mean of the
        // same scalar function. F + b*(E[C]-C) is valid for both a coherent
        // field intensity and an incoherent per-beam Mueller sum. No coherent
        // cross term is inserted into the target; fit b on separate seeds.
        // A tight facet-mean budget on this geometry often exhausts all
        // candidates. Avoid this setup at 1% and tighter. An explicit
        // request for facet controls still takes precedence.
        if(!config.hollowFocus.empty() && controlPolicy=="auto" && eps<=.01)
            controlPolicy="off";
        controls=!go&&controlPolicy!="off"&&config.refractiveReal>=1.;
        Require(controlPolicy!="on"||controls,"analytic facet controls require refractive REAL>=1");
        if(go){angularCache=false;pilot=0;kernelCount=0;thetaAuditCount=0;minimum=0;startTheta=0;controlPolicy="off";resourcePolicy="off";rotationPolicy="off";cutoffPolicy="off";
            if(!args.IsCatched("fullauto_mirror")&&!args.IsCatched("mirror_gamma"))mirrorPolicy="off";
            interpolation=0;statistical=eps;local=false;localPolicy="off";phi=1;fixedPhi=1;phiRecheck=false;polarControls=false;depthSharing=false;}
        SetMirror(false);
        seeds.assign(production,production+8);if(args.IsCatched("owen_seeds")){Require(args.GetArgNumber("owen_seeds")==8,"need exactly eight production seeds");
            for(int i=0;i<8;++i){int s=args.GetIntValue("owen_seeds",i);Require(s>=0,"negative seed");seeds[i]=s;}}
        std::set<unsigned> unique(seeds.begin(),seeds.end());Require(unique.size()==8,"production seeds must be distinct");
        for(unsigned s:seeds)for(int i=0;i<8;++i)Require(s!=training[i]&&s!=validation[i]&&s!=4001,"production/calibration seed overlap");
        for(unsigned s:seeds){for(unsigned reserved:{8001u,8023u,8501u,8513u,8101u,8111u,8117u,8123u,8147u,8161u,8167u,8171u,9001u,9007u,9011u,9013u,9029u,9041u,9043u,9049u})Require(s!=reserved,"production/tuning seed overlap");Require(s!=3001&&s!=5003,"production/geometry/mean-provider seed overlap");for(unsigned v:mirrorValidation)Require(s!=v,"production/mirror verification seed overlap");for(unsigned v:angularValidation)Require(s!=v,"production/theta pilot seed overlap");}
        if(go){const int intervals=args.IsCatched("grid")?args.GetIntValue("grid",3):36;
            Require(intervals>0&&intervals<1000000,"invalid GO bin count");Require(intervals+1<=maxTheta,"GO angular bins exceed explicit theta limit");
            for(int i=0;i<=intervals;++i)theta.push_back(180.*i/intervals);
            if(args.IsCatched("fullauto_go_check_range")){
                goCheckLo=args.GetDoubleValue("fullauto_go_check_range",0);goCheckHi=args.GetDoubleValue("fullauto_go_check_range",1);
                goCheckRows.assign(theta.size()+2,false);
                for(size_t i=0;i<theta.size();++i)goCheckRows[i]=theta[i]>=goCheckLo&&theta[i]<=goCheckHi;
                Require(std::find(goCheckRows.begin(),goCheckRows.end(),true)!=goCheckRows.end(),"GO check range contains no finite-bin center");
            }
        }else if(args.IsCatched("tgrid"))theta=ReadGrid(args.GetStringValue("tgrid"));
        else {double lo=0,hi=180;int intervals=720;
            if(args.IsCatched("fullauto_theta_range")){lo=args.GetDoubleValue("fullauto_theta_range",0);hi=args.GetDoubleValue("fullauto_theta_range",1);}
            if(!args.IsCatched("grid")){
                // A default 0.25-degree reference grid would miss narrow
                // forward lobes of large particles. Bound phase variation by
                // a geometric diameter before the interpolation search.
                double extent=0,volume=0;
                if(args.IsCatched("p")){
                    if(args.GetIntValue("p")==1){double height=args.GetDoubleValue("p",1),diameter=args.GetDoubleValue("p",2);
                        extent=std::hypot(height,diameter);volume=3*std::sqrt(3.)*diameter*diameter*height/8.;
                    }else{Require(maximumDiameter>0,"supply a scattering grid for this built-in geometry");extent=maximumDiameter;volume=particleVolume;}
                }else{
                    std::istringstream input(Read(args.GetStringValue("pf")));std::string line;int header=0;
                    std::array<double,3> loBox={{1e300,1e300,1e300}},hiBox={{-1e300,-1e300,-1e300}};
                    std::vector<std::array<double,3>> facet;size_t vertices=0;
                    auto finish=[&](){for(size_t i=1;i+1<facet.size();++i){const auto& a=facet[0];const auto& b=facet[i];const auto& c=facet[i+1];
                        volume+=(a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]))/6.;}facet.clear();};
                    while(std::getline(input,line)){size_t comment=line.find('#');if(comment!=std::string::npos)line.erase(comment);
                        if(line.find_first_not_of(" \t\r")==std::string::npos){if(header>=3)finish();continue;}
                        if(header<3){++header;continue;}std::istringstream row(line);std::array<double,3> p;std::string extra;
                        Require(bool(row>>p[0]>>p[1]>>p[2])&&!(row>>extra),"unrecognized particle coordinates; supply an explicit theta grid");
                        for(int j=0;j<3;++j){Require(std::isfinite(p[j]),"nonfinite particle coordinate");loBox[j]=std::min(loBox[j],p[j]);hiBox[j]=std::max(hiBox[j],p[j]);}facet.push_back(p);++vertices;
                    }finish();Require(vertices>=4,"cannot bound particle coordinates");
                    extent=std::hypot(std::hypot(hiBox[0]-loBox[0],hiBox[1]-loBox[1]),hiBox[2]-loBox[2]);volume=std::fabs(volume);
                    if(args.IsCatched("rs"))extent=std::sqrt(3.)*args.GetDoubleValue("rs");
                }
                if(args.IsCatched("k_eq")){Require(volume>0,"cannot determine k-eq scaling; supply an explicit theta grid");
                    double radius=config.wavelengthUm*args.GetDoubleValue("k_eq")/(2*3.14159265358979323846);
                    extent*=radius/std::cbrt(3*volume/(4*3.14159265358979323846));}
                Require(extent>0&&std::isfinite(extent),"invalid particle diameter bound");
                double required=std::ceil((hi-lo)*3.14159265358979323846/180*16*extent/config.wavelengthUm);
                Require(required<=1000000,"default reference grid exceeds one million points; supply a narrower explicit theta grid");
                intervals=std::max(32,int(required));
            }
            if(args.IsCatched("grid")){unsigned count=args.GetArgNumber("grid");lo=count==3?180-args.GetDoubleValue("grid"):args.GetDoubleValue("grid");hi=count==3?180:args.GetDoubleValue("grid",1);intervals=args.GetIntValue("grid",count-1);}
            Require(hi>lo&&intervals>0,"fullauto needs a nonzero theta range");for(int i=0;i<=intervals;++i)theta.push_back(lo+(hi-lo)*i/intervals);}
        if (coherent && config.useGpu && nonconvexGeometry && !args.IsCatched("rosette_joined")
                && (args.IsCatched("grid") || args.IsCatched("tgrid"))
                && !config.adaptive.loadedFromFile && !UsesIntegratedPhi(args)
                && !args.IsCatched("fullauto_theta_start") && !args.IsCatched("fullauto_theta_audit")
                && !refinementWindow && theta.size()<=size_t(maxTheta)
                && FullAutoThetaPilotPlan::PreferDirect(theta,startTheta,maximumDiameter,config.wavelengthUm))
            startTheta=int(theta.size());
        if(!args.IsCatched("fullauto_initial")&&!config.adaptive.loadedFromFile){
            Require(maximumEdge>0,"cannot determine geometric sampling estimate; supply fullauto-initial");
            Require(maxCount>=512,"automatic initial count needs max-orientations >=512 or an explicit fullauto-initial");
            double proposed=512;
            if(initialModel=="xi"){proposed=std::max(512.,estimatedOrientations);initialSource="legacy max(512, beta*gamma at xi/16)";}
            else if(go){
                // With real index GO is invariant to uniform body scaling.
                // Absorption introduces an optical path / wavelength scale.
                const double tau=4*3.14159265358979323846*std::fabs(config.refractiveImag)*maximumDiameter/config.wavelengthUm;
                proposed=512*(1+std::sqrt(std::max(0.,tau)));empiricalFinal=proposed*16;initialSource="GO scale invariance; optical-depth pilot";
            }else if(!coherent){
                proposed=FullAutoScheduling::IncoherentInitial(maximumDiameter,config.wavelengthUm,config.refractiveImag);
                // No completed-data convergence fit exists for this mode.
                // Do not present a multiple of the pilot as a final forecast.
                empiricalFinal=0;initialSource="incoherent diffraction pilot: clamp(max(pi*Dmax/lambda, optical-depth pilot),512,8192)";
            }else{
                const bool prism=args.IsCatched("p")&&args.GetIntValue("p")==1;
                const double relative=maximumEdge/config.wavelengthUm;
                // empirical-v1: 234 completed records, 73 unique coherent
                // settings, measured variance removes excessive old floors.
                const double score=8.512893398898298+2.026426731719961*std::log2(1+relative/8)
                    +.6416260243693346*(theta.back()>90)+4.040351838305495*(theta.back()-theta.front()>90)
                    +.8222766179222369*(!controls)-2.703521520753631*(!prism);
                empiricalFinal=std::pow(2.,score)*std::pow(.01/eps,2);
                proposed=std::max(512.,empiricalFinal/16);initialSource="empirical-v1: completed-data variance model, predicted final/16";
            }
            const int cap=std::max(512,maxCount/4);initial=Power2(int(std::min(double(cap),proposed)));
        }
        depthPilot=Int("fullauto_depth_pilot",std::min(512,initial));
        Require(depthPilot>0&&depthPilot<=maxCount&&(depthPilot&(depthPilot-1))==0,"depth pilot must be a power of two within max-orientations");
        // The generated reference grid already bounds the angular search.
        // Share authoritative, lazily computed means. Independent per-row
        // refinement gives the same values for every requested subset; a
        // large reference grid no longer forces a cold calculation of all rows.
        sharedMeans=controls;
        std::vector<int> gpuDevices; // visible device index of each entry of gpus
        if(config.useGpu){int count=VisibleGpuDeviceCount();Require(count>0,"no visible CUDA GPU");
            std::vector<std::string> visible;const char* env=getenv("CUDA_VISIBLE_DEVICES");if(env){std::istringstream f(env);std::string v;while(std::getline(f,v,','))visible.push_back(v);}
            std::string list=args.IsCatched("fullauto_gpus")?args.GetStringValue("fullauto_gpus"):"0";autoGpus=list=="auto";if(autoGpus){list="";for(int i=0;i<std::min(count,8);++i)list+=(i?",":"")+std::to_string(i);}
            std::istringstream f(list);std::string v;std::set<int> used;
            while(std::getline(f,v,',')){size_t pos=0;int id=std::stoi(v,&pos);Require(pos==v.size()&&id>=0&&id<count&&used.insert(id).second,"invalid/duplicate visible GPU index");gpus.push_back(visible.empty()?v:visible.at(id));gpuDevices.push_back(id);}
        Require(!gpus.empty(),"empty GPU list");
        if(args.IsCatched("fullauto_dispatch_gpus")){
            Require(args.IsCatched("fullauto_resume_compatible"),"dispatch override requires --fullauto-resume-compatible and an existing checkpoint");
            std::istringstream dispatch(args.GetStringValue("fullauto_dispatch_gpus"));used.clear();
            while(std::getline(dispatch,v,',')){size_t pos=0;int id=std::stoi(v,&pos);Require(pos==v.size()&&id>=0&&id<count,"invalid dispatch GPU index");dispatchGpus.push_back(visible.empty()?v:visible.at(id));}
            Require(!dispatchGpus.empty()&&dispatchGpus.size()<=8,"dispatch GPU list must contain 1..8 worker slots");
        }
        }else{Require(!args.IsCatched("fullauto_gpus")&&!args.IsCatched("fullauto_dispatch_gpus"),"GPU list requires CUDA backend");gpus.assign(size_t(Int("fullauto_cpu_workers",1)),"");}
        int gpuWorkers=Int("fullauto_gpu_workers",1);
        Require(gpuWorkers==1||gpuWorkers==2||gpuWorkers==4,"fullauto GPU workers must be 1, 2 or 4");
        if(args.IsCatched("fullauto_gpu_workers")){
            Require(config.useGpu&&!go,"fullauto GPU workers require CUDA physical optics");
            Require(dispatchGpus.empty()&&!args.IsCatched("fullauto_resume_compatible"),
                "GPU workers conflict with compatible dispatch overrides");
        }
        int automaticIdentityThreads=0;
        if(!args.IsCatched("fullauto_gpu_workers")&&config.useGpu&&!go){
            int threads=0;automaticGpuWorkers=AutomaticGpuWorkers(gpuDevices,threads);
            if(automaticGpuWorkers>1&&args.IsCatched("fullauto_resume_compatible")){
                // The run identity keeps the first run's threads per worker. Its
                // two-worker layout is repeated as a dispatch override unless the
                // command gives its own (--fullauto-dispatch-gpus/-threads).
                automaticIdentityThreads=threads;
                if(dispatchGpus.empty()){
                    if(!dispatchThreads)dispatchThreads=threads;
                    for(const auto& gpu:gpus)for(int slot=0;slot<2;++slot)dispatchGpus.push_back(gpu);
                    Require(size_t(dispatchThreads)*dispatchGpus.size()<=size_t(FullAutoPreparation::AllowedPhysicalCores()),
                        "GPU workers exceed allowed physical CPU cores; reduce workers/threads or widen CPU affinity");
                }
            }else if(automaticGpuWorkers>1){gpuWorkers=2;dispatchThreads=threads;}
        }
        if(gpuWorkers>1){
            Require(!autoGpus&&dispatchGpus.empty()&&!args.IsCatched("fullauto_resume_compatible"),
                "GPU workers require fixed GPU selection; use compatible dispatch overrides separately");
            Require(dispatchThreads>0,"GPU workers require explicit --fullauto-dispatch-threads per worker");
            Require(gpus.size()*gpuWorkers<=8,"GPU workers exceed eight slots");
            for(const auto& gpu:gpus)for(int slot=0;slot<gpuWorkers;++slot)dispatchGpus.push_back(gpu);
            Require(size_t(dispatchThreads)*dispatchGpus.size()<=size_t(FullAutoPreparation::AllowedPhysicalCores()),
                "GPU workers exceed allowed physical CPU cores; reduce workers/threads or widen CPU affinity");
        }
        workerThreads=config.threads>0?config.threads:std::max(1,std::min(16,QueryRuntimeResourceSnapshot().physicalCores/int(gpus.size())));
        if(gpuWorkers>1)workerThreads=dispatchThreads;
        if(automaticIdentityThreads>0)workerThreads=automaticIdentityThreads;
        // A shared mean cache has one CPU owner per controller, not per GPU.
        // Reserve the selected GPUs' share of host cores for its independent
        // theta rows. Small GPU-pilot thread tuning must not shrink this pool.
        const int physical=std::max(1,QueryRuntimeResourceSnapshot().physicalCores);
        prepareThreadCap=config.useGpu?FullAutoPreparation::PreparationCandidateCap(physical,FullAutoPreparation::AllowedPhysicalCores(),FullAutoPreparation::AllowedLogicalCores(),VisibleGpuDeviceCount()):1;
        const int share=config.useGpu?std::max(1,physical*int(gpus.size())/VisibleGpuDeviceCount())
                                     :std::max(1,physical/int(gpus.size()));
        analyticMeanThreads=Int("analytic_mean_threads",config.threads>0?config.threads:std::min(32,share));
        Require(analyticMeanThreads>0,"analytic mean threads must be positive");
        std::set<std::string> drop={"fullauto","autofull","o","n","grid","tgrid","nphi","haar_alpha","mirror_gamma","analytic_facet_average","analytic_shadow_control","analytic_mean_cache","analytic_control_weights","close","profile_phases","orientation_pipeline","checkpoint","maxorient","max_theta_points","max_phi_points","adaptive_config","owen_seeds","convergence_passes","threads","chunk","analytic_mean_threads"};
        std::string compatibleProfile;
        if(args.IsCatched("fullauto_resume_compatible")){
            compatibleBinary=args.GetStringValue("fullauto_resume_compatible");
            Require(Exists(root+"/configuration.txt")&&Exists(root+"/controller_command.json")&&Exists(root+"/fullauto_parameters.json"),
                "compatible resume requires an existing fullauto result");
            compatibleHash=FileHash(compatibleBinary);
            const std::string newVersion=ExecutableVersion(exe);
            if(args.IsCatched("fullauto_relocate")){
                const char* mask=getenv("CUDA_VISIBLE_DEVICES");
                Require(config.useGpu&&coherent&&!go&&!refinementWindow&&!autoGpus&&gpuWorkers==1
                    &&args.IsCatched("p")&&!args.IsCatched("pf")&&!args.IsCatched("tgrid")&&!args.IsCatched("adaptive_config")
                    &&gpus.size()==1&&dispatchGpus==gpus&&dispatchThreads>0&&mask&&gpus.front()==mask
                    &&args.GetStringValue("fullauto_dispatch_gpus")=="0"&&args.IsCatched("fullauto_gpus")
                    &&args.GetStringValue("fullauto_gpus")=="0"&&args.IsCatched("checkpoint")
                    &&Exists(root+"/memory_storage_v1.txt")&&Exists(root+"/fullauto_checkpoint.bin"),
                    "relocation needs a memory checkpoint, built-in geometry, coherent PO and one explicit CUDA device");
                char host[256]={};Require(gethostname(host,sizeof(host)-1)==0,"cannot determine relocation host");
                relocation=FullAutoRelocation::Verify(Read(root+"/relocation_v1.tsv"),root,host,compatibleHash,binaryHash,
                    newVersion,Hash,[this](const std::string& name){return Read(root+"/"+name);});
                relocation.verifyOnly=args.GetStringValue("fullauto_relocate")=="check";
                // Keep the original sampling identity separate from physical
                // dispatch. Workers use WorkerGpus() and dispatchThreads.
                gpus.front()=relocation.sourceMask;
                workerThreads=relocation.threads;
                analyticMeanThreads=relocation.meanThreads;
            }
            const std::string oldVersion=relocation.Active()?relocation.sourceVersion:ExecutableVersion(compatibleBinary);
            const size_t oldLine=oldVersion.find('\n'),newLine=newVersion.find('\n');
            Require(oldLine!=std::string::npos&&(relocation.Active()||oldVersion.substr(0,oldLine)=="MBS-fast 8ae9e85"||oldVersion.substr(0,oldLine)=="MBS-fast 89f83a3"||oldVersion.substr(0,oldLine)=="MBS-fast 336ef78"||oldVersion.substr(0,oldLine)=="MBS-fast ef50662"||oldVersion.substr(0,oldLine)=="MBS-fast a866f0d"||oldVersion.substr(0,oldLine)=="MBS-fast bbe6cea"||oldVersion.substr(0,oldLine)=="MBS-fast 3522122"||oldVersion.substr(0,oldLine)=="MBS-fast 0ee3a83"||oldVersion.substr(0,oldLine)=="MBS-fast e26308f"||VerifiedCompatibleExecutable(exe,compatibleHash,binaryHash)),
                "compatible resume requires a known origin or a native-compatibility.tsv receipt for these exact binaries");
            const bool certifiedPhaseBridge=config.refractiveImag==0.0
                &&newLine!=std::string::npos&&oldLine!=std::string::npos
                &&FullAutoDoubleSingleProfileBridge(oldVersion.substr(oldLine),newVersion.substr(newLine))
                &&VerifiedCompatibleExecutable(exe,compatibleHash,binaryHash,true);
            Require(newLine!=std::string::npos&&(oldVersion.substr(oldLine)==newVersion.substr(newLine)||certifiedPhaseBridge||relocation.Active()),
                "compatible resume requires identical CUDA architecture, precision, phase math, compiler, OpenMP and MPI profiles");
            // Legacy allowlists and cross-phase bridges are not evidence for
            // combining new native windows with the previous executable.
            certifiedCutoffOrigin=oldVersion.substr(oldLine)==newVersion.substr(newLine)
                &&VerifiedCompatibleExecutable(exe,compatibleHash,binaryHash);
            if(certifiedCutoffOrigin)compatibleProfile=newVersion.substr(newLine);
        }
        std::ostringstream fingerprint;fingerprint<<(compatibleHash.empty()?binaryHash:compatibleHash)<<'\n';
        const auto planningReceipt=root+"/coherent_cuda_planning_v1.txt";
        const bool newDefaults=config.useGpu&&coherent&&!go&&(compatibleHash.empty()
            ||(Exists(planningReceipt)&&Read(planningReceipt)=="1\n"));
        ConfigurePlanning(newDefaults);
        if(productivePadding&&extendCutoffChild&&certifiedCutoffOrigin)
            certifiedCutoffSources=VerifiedCutoffSources(exe,compatibleHash,binaryHash,compatibleProfile);
        if(extendCutoffChild)fingerprint<<"native-cutoff-window-extension-v2\n";
        if(reuseCutoffDepth)fingerprint<<"paired-native-cutoff-window-v1\n";
        if(shareMiddleDepth)fingerprint<<"shared-middle-depth-v1\n";
        if(const char* setting=std::getenv("MBS_FULLAUTO_INTERPOLATION_KNOT_COST")){
            const std::string value(setting);
            Require(value=="0"||value=="1","invalid interpolation knot cost mode");
            costedInterpolationKnots=value=="1"&&coherent&&!go&&local;
            if(costedInterpolationKnots)fingerprint<<"interpolation_knot_work_v1=1\n";
        }
        if(phiScoreFloor)fingerprint<<"phi_validation_score_floor_v1=1\n";
        if(phiRowCost)fingerprint<<"phi_row_cost_v1=1\n";
        const bool fingerprintMemory=MemoryPath(root)||Exists(root+"/memory_storage_v1.txt")
            ||((!args.IsCatched("fullauto_storage")||args.GetStringValue("fullauto_storage")!="legacy")
                &&((args.IsCatched("fullauto_storage")&&args.GetStringValue("fullauto_storage")=="memory")
                    ||(!Exists(root+"/configuration.txt")&&!refinementWindow)));
        for(int i=1;i<argc;++i){
            std::string option=argv[i];while(!option.empty()&&option[0]=='-')option.erase(0,1);
            // Verification policy only: the actual symmetry domain remains
            // in the fingerprint and the saved estimator is not rewritten.
            if(argv[i][0]=='-'&&(option=="fullauto-symmetry-checks"||option=="fullauto_symmetry_checks")){++i;continue;}
            if(argv[i][0]=='-'&&(option=="fullauto-storage"||option=="fullauto_storage"||option=="fullauto-checkpoint-seconds"||option=="fullauto_checkpoint_seconds"||option=="fullauto-memory-mib"||option=="fullauto_memory_mib")){++i;continue;}
            // Output retention is not part of the estimator. A resumed calculation
            // can keep or discard its own snapshot independently of the first launch.
            if(argv[i][0]=='-'&&fingerprintMemory&&(option=="checkpoint"||
                    option=="fullauto-delete-checkpoint"||option=="fullauto_delete_checkpoint"))continue;
            // The original round ceiling stays in the sampling identity. These
            // resume-only switches allow more work on the same saved estimator.
            if(argv[i][0]=='-'&&(option=="fullauto-extend-rounds"||option=="fullauto_extend_rounds")){++i;continue;}
            if(argv[i][0]=='-'&&(option=="fullauto-check-resume"||option=="fullauto_check_resume"))continue;
            // Physical placement only. The original controller memory policy,
            // including MBS_HOST_MEM_BUDGET_MB, remains bound to the checkpoint.
            if(argv[i][0]=='-'&&(option=="fullauto-dispatch-host-mib"||option=="fullauto_dispatch_host_mib")){++i;continue;}
            if(argv[i][0]=='-' && (option=="fullauto-dispatch-pipeline"||option=="fullauto_dispatch_pipeline"||option=="fullauto-cutoff-upgrade"||option=="fullauto_cutoff_upgrade"||option=="fullauto-resume-compatible"||option=="fullauto_resume_compatible"||option=="fullauto-dispatch-gpus"||option=="fullauto_dispatch_gpus"||option=="fullauto-dispatch-threads"||option=="fullauto_dispatch_threads"||option=="fullauto-final-checks"||option=="fullauto_final_checks")){++i;continue;}
            if(argv[i][0]=='-'&&(option=="fullauto-refine-window"||option=="fullauto_refine_window")){i+=3;continue;}
            if(argv[i][0]=='-'&&(option=="fullauto-relocate"||option=="fullauto_relocate")){++i;continue;}
            if(relocation.Active()&&i>1&&std::string(argv[i-1])=="--output"){
                Require(root==argv[i],"relocated output must use its canonical absolute path");
                fingerprint<<relocation.sourceRoot<<'\n';continue;
            }
            fingerprint<<argv[i]<<'\n';
        }
        // Canonical reconstruction avoids shell quoting and option aliases.
        std::set<std::string> seen;for(const auto& spec:GetCliOptionSpecs())if(args.IsCatched(spec.key)&&seen.insert(spec.key).second){
            if(spec.key=="pf"||spec.key=="tgrid"||spec.key=="adaptive_config")fingerprint<<FileHash(args.GetStringValue(spec.key))<<'\n';
            if(fingerprintMemory&&spec.key=="pf"){
                const auto sidecar=args.GetStringValue(spec.key)+".visibility";
                fingerprint<<"particle_visibility="<<(Exists(sidecar)?FileHash(sidecar):"absent")<<'\n';
            }
            if(drop.count(spec.key)||spec.key.compare(0,9,"fullauto_")==0)continue;
            base.push_back("--"+spec.canonical);for(unsigned i=0;i<args.GetArgNumber(spec.key);++i)base.push_back(args.GetStringValue(spec.key,i));}
        if(args.IsCatched("prism_pair_control"))
            fingerprint<<"prism_pair_control=fem6356149-v1:depth6:fade:bins="<<args.GetIntValue("prism_pair_control")<<"\n";
        if(args.IsCatched("prism_azimuth"))
            fingerprint<<"prism_azimuth=v2:axial-quantiles:mirror-haar\n";
        if(PrismForwardControls())
            fingerprint<<"prism_forward_controls=v1:identity:25-45\n";
        if(PrismRowControls())
            fingerprint<<"prism_control_budget=v1:validated-row-or-packet\n";
        if(args.IsCatched("prism_backscatter"))
            fingerprint<<"prism_incidence=v1:side-normal-sobol:12-20:6deg\n";
        if(!config.hollowFocus.empty()){
            base.push_back("--haar-focus");base.push_back(config.hollowFocus);
            fingerprint<<"hollow_haar_v1="<<config.hollowFocus<<'\n';
        }
        // File headers can declare an unverified fundamental domain. Use
        // the full Haar measure for arbitrary files unless explicitly set.
        if(!args.IsCatched("sym")){base.push_back("--symmetry");base.push_back("1");base.push_back("1");fingerprint<<"verified_orientation_domain=full_SO3_initial\n";}
        // Even a certified binary bridge cannot mix projected shadows from
        // different reference planes, or reuse the old single-hemisphere domain.
        if(args.IsCatched("p") && args.GetIntValue("p")==2)
            fingerprint<<"bullet_geometry=box_center_full_beta_v1\n";
        size_t implicitShadowFingerprint=std::string::npos,implicitShadowBase=0;
        if(!go){
            const std::string shadow=args.IsCatched("po_shadow_model")?args.GetStringValue("po_shadow_model"):"projected";
            if(!args.IsCatched("po_shadow_model")){
                implicitShadowFingerprint=fingerprint.str().size();implicitShadowBase=base.size();
                base.push_back("--po-shadow-model");base.push_back(shadow);
            }
            fingerprint<<"po_shadow_model="<<shadow<<'\n';
        }
        if(tracePolicy!="auto"&&!args.IsCatched("po_trace_backend")){base.push_back("--po-trace-backend");base.push_back(tracePolicy);}
        gpuCandidates=gpus;
        hostBudgetMb=std::max(64LL,QueryRuntimeResourceSnapshot().ramAvailableKb*65/100/1024/static_cast<long long>(std::min(WorkerGpus().size(),size_t(8))));
        if(!dispatchGpus.empty())ValidateDispatchResources();
        // Result-affecting environment forms part of resume/cache identity.
        auto opticalEnvironment=environment;
        opticalEnvironment.active.erase(std::remove_if(opticalEnvironment.active.begin(),opticalEnvironment.active.end(),
            [](const std::pair<std::string,std::string>& entry){
                return entry.first=="MBS_FULLAUTO_BACKING_VOLUME" || entry.first=="MBS_FULLAUTO_CATALOG_DIR"
                    || entry.first=="MBS_FULLAUTO_PACK_JOBS"
                    || entry.first=="MBS_FULLAUTO_INTERPOLATION_KNOT_COST";
            }),opticalEnvironment.active.end());
        fingerprint<<FormatRuntimeEnvironmentReport(opticalEnvironment);
        char host[256]={};Require(gethostname(host,sizeof(host)-1)==0,"cannot determine host identity");
        fingerprint<<"host="<<(relocation.Active()?relocation.sourceHost:std::string(host))<<"\nthreads="<<workerThreads<<"\nanalytic_mean_threads="<<analyticMeanThreads<<'\n';
        // Only the automatic two-worker layout adds a line, so single-worker
        // identities stay as they were (compatible resume compares them).
        if(automaticGpuWorkers>1)fingerprint<<"automatic_gpu_workers="<<automaticGpuWorkers<<'\n';
        const auto maskAt=size_t(fingerprint.tellp());
        const char* visible=getenv("CUDA_VISIBLE_DEVICES");fingerprint<<"visible="<<(relocation.Active()?relocation.sourceMask:std::string(visible?visible:""))<<'\n';
        for(const auto& gpu:gpus)fingerprint<<"gpu="<<gpu<<'\n';
        if(capNonconvexDepth)fingerprint<<"\nnonconvex-finite-ceiling-12";
        if(certifiedCutoffOrigin && config.useGpu && !go && !autoGpus && dispatchThreads>0
           && gpus.size()==1 && dispatchGpus.size()==1 && gpus.front()!=dispatchGpus.front()
           && args.IsCatched("fullauto_dispatch_gpus") && args.GetStringValue("fullauto_dispatch_gpus")=="1"
           && args.IsCatched("fullauto_gpus") && args.GetStringValue("fullauto_gpus")=="0"
           && Exists(root+"/fullauto_checkpoint.bin")){
            auto trial=fingerprint.str();
            peerDispatchResume=FullAutoDispatchReplay::OriginalMask(trial,maskAt,gpus.front(),
                dispatchGpus.front(),Read(root+"/configuration.txt"),implicitShadowFingerprint,
                [](const std::string& s){return Hash(s);},MatchingVisibleGpuPair);
            if(peerDispatchResume)fingerprint.str(trial);
        }
        signature=Hash(fingerprint.str());
        // Old projected-shadow checkpoints predate the explicit model field.
        // Retain their exact identity and worker recipe only after numerical
        // certification of these exact executables. Explicit model changes,
        // altered inputs and unverified binaries must still be rejected.
        if(!compatibleHash.empty()&&implicitShadowFingerprint!=std::string::npos
                &&Exists(root+"/configuration.txt")&&Read(root+"/configuration.txt")!=signature+"\n"){
            std::string legacy=fingerprint.str();
            const std::string field="po_shadow_model=projected\n";
            Require(legacy.compare(implicitShadowFingerprint,field.size(),field)==0,"invalid implicit shadow identity");
            legacy.erase(implicitShadowFingerprint,field.size());
            const std::string legacySignature=Hash(legacy);
            if(Read(root+"/configuration.txt")==legacySignature+"\n"){
                Require(relocation.Active()||VerifiedCompatibleExecutable(exe,compatibleHash,binaryHash),
                        "legacy projected-shadow resume requires numerical certification of the exact binaries");
                Require(base.at(implicitShadowBase)=="--po-shadow-model"&&base.at(implicitShadowBase+1)=="projected",
                        "invalid implicit shadow worker recipe");
                base.erase(base.begin()+implicitShadowBase,base.begin()+implicitShadowBase+2);
                signature=legacySignature;legacyProjectedShadowIdentity=true;
            }
        }
        // Joined arms form a nonconvex aggregate. The CPU trace resolves facet
        // precedence on each aperture and leaves the CUDA diffraction path active.
        // Preserve the saved recipe when explicitly resuming a compatible older run.
        const bool restorePreviousRecipe = !compatibleHash.empty() && Exists(root+"/configuration.txt")
            && Read(root+"/configuration.txt") == signature+"\n";
        const bool explicitTraceEnvironment = std::any_of(environment.active.begin(), environment.active.end(),
            [](const std::pair<std::string,std::string>& entry) {return entry.first.find("MBS_GPU_TRACE_")==0;});
        const bool automaticRosetteFacets = coherent && config.useGpu && args.IsCatched("rosette_joined")
            && (tracePolicy=="auto" || tracePolicy=="cpu")
            && !args.IsCatched("gpu_trace") && !args.IsCatched("no_gpu_trace")
            && !args.IsCatched("no_trace_prefilter") && !args.IsCatched("trace_prefilter_stats")
            && !explicitTraceEnvironment;
        joinedRosetteCpuFacets = automaticRosetteFacets && !restorePreviousRecipe;
        restoreImplicitGpuPrefilter = automaticRosetteFacets && restorePreviousRecipe;
        if (joinedRosetteCpuFacets) {
            base.push_back("--no-gpu-trace-prefilter");
            signature = Hash(signature+"\njoined_rosette_cpu_facets_v1");
        }
        Require(!relocation.Active()||relocation.signature==signature,
            "relocation refused: reconstructed configuration differs from the original");
        std::ostringstream supplied;supplied<<"{\"priority\":\"explicit CLI > config file > automatic selection\",\"options\":[";bool first=true;
        for(const auto& spec:GetCliOptionSpecs())if(args.IsCatched(spec.key)){
            supplied<<(first?"":",")<<"{\"flag\":"<<Quoted(CliCanonicalFlag(spec.key))<<",\"policy\":"<<Quoted(FullAutoOptionPolicy(spec.key))<<",\"values\":[";
            for(unsigned i=0;i<args.GetArgNumber(spec.key);++i)supplied<<(i?",":"")<<Quoted(args.GetStringValue(spec.key,i));
            supplied<<"]}";
            first=false;
        }supplied<<"]}";requestedOptions=supplied.str();
    }
    void State(const std::string& status,int round,const std::vector<int>& counts,size_t nodes,double ci,double ie,int streak) {
        SetExecutionPhase(status,round);
        std::ostringstream s;s<<std::setprecision(17)<<"{\n\"status\":"<<Quoted(status)<<",\"configuration_fnv1a64\":"<<Quoted(signature)
            <<DepthAccuracyFields()<<RefinementFields()<<GOCheckFields()<<",\"resident_matrix_cache_bytes\":"<<payloads.Bytes()<<",\"resident_matrix_cache_limit_bytes\":"<<payloads.Limit()
            <<",\"resident_matrix_cache_evictions\":"<<payloads.evictions<<",\"cached_job_metadata_count\":"<<cache.size()
            <<",\"method\":"<<Quoted(go?"go":"po")<<",\"cpu_workers\":"<<(config.useGpu?0:gpus.size())<<",\"controller_pid\":"<<getpid()<<",\"round\":"<<round<<",\"counts_per_seed\":[";
        for(size_t i=0;i<counts.size();++i)s<<(i?",":"")<<counts[i];
        s<<"],\"seeds\":[";
        for(size_t i=0;i<seeds.size();++i)s<<(i?",":"")<<seeds[i];
        s<<"],\"phi\":"<<phi<<",\"phi_scope\":"<<Quoted(args.IsCatched("prism_azimuth")?
            (thetaPhi.empty()?"conditional azimuth, uniform count":"conditional azimuth with per-theta counts"):
            (thetaPhi.empty()?"uniform":"default with per-theta exceptions"))<<",\"retained_phi_theta_rows\":"<<thetaPhi.size()<<",\"target_depth\":"<<target<<",\"requested_theta\":"<<theta.size()<<",\"evaluated_theta\":"<<nodes
            <<",\"extend_cutoff_windows\":"<<(extendCutoffChild?"true":"false")<<",\"reuse_cutoff_depth\":"<<(reuseCutoffDepth?"true":"false")
            <<",\"share_middle_depth\":"<<(shareMiddleDepth?"true":"false")<<",\"phi_score_floor\":"<<(phiScoreFloor?"true":"false")
            <<",\"round_timing_feedback\":"<<(unknownRoundFeedback?"true":"false")<<",\"priced_subround\":"<<(pricedSubround?"true":"false")
            <<",\"automatic_depth\":"<<(autoDepth?"true":"false")<<",\"depth_budget\":"<<depthBudget<<",\"statistical_budget\":"<<statistical<<",\"error_budget_policy\":"<<Quoted(go?"fixed-go":BudgetPolicy())<<",\"interpolation_budget\":"<<interpolation<<",\"max_pointwise95_scaled_M11\":"<<ci
            <<",\"combined_error95\":"<<(lastCombined>=0?Number(lastCombined):"null")<<",\"independent_combined_error95\":"<<(lastIndependentCombined>=0?Number(lastIndependentCombined):"null")<<",\"max_guard_residual95_scaled_M11\":"<<ie<<",\"pass_streak\":"<<streak<<",\"pipeline\":"<<((kernel.pipeline||dispatchPipeline)?"true":"false")<<",\"saved_pipeline\":"<<(kernel.pipeline?"true":"false")<<",\"dispatch_pipeline\":"<<(dispatchPipeline?"true":"false")
            <<",\"block\":"<<kernel.block<<",\"warp\":"<<Quoted(kernel.warp)
            <<",\"symmetry_numerical_checks\":"<<(pairedMirrorAudit?"true":"false")<<",\"mirror_check_mode\":"<<Quoted(go?"go":!symmetryChecks?"manual":pairedMirrorAudit?"audit":"geometry")<<",\"mirror_gamma\":"<<(mirror?"true":"false")<<",\"mirror_policy\":"<<Quoted(mirrorPolicy)
            <<",\"analytic_controls\":"<<(controls?"true":"false")<<",\"analytic_control_policy\":"<<Quoted(controlPolicy)<<",\"shared_analytic_reference\":"<<(sharedMeans?"true":"false")<<",\"angular_cache\":"<<(angularCache?"true":"false")<<",\"work_queue\":"<<(QueueEnabled()?"true":"false")<<",\"work_queue_policy\":"<<Quoted(workQueuePolicy)<<",\"assembled_jobs_this_invocation\":"<<assembledJobs<<",\"reused_angular_rows_this_invocation\":"<<reusedRows<<",\"computed_new_angular_rows_this_invocation\":"<<newRows
            <<",\"mirror_budget\":"<<(mirror?eps/256:0)<<",\"max_mirror_residual95_scaled_M11\":"<<(pairedMirrorAudit&&mirror?Number(mirrorError):"null")
            <<",\"final_checks\":"<<(finalChecks?"true":"false")<<",\"final_physics_audit\":"<<(PhysicalAuditEnabled()?"true":"false")<<",\"prepare_thread_cap\":"<<prepareThreadCap<<",\"accuracy_scope\":"<<Quoted(depthFallback?"production at fixed depth; depth adequacy unverified":"production")<<",\"adaptive_schema\":2,\"local_orientations\":"<<(local?"true":"false")<<",\"ratio_accuracy\":"<<(ratios?"true":"false")<<",\"max_pointwise_ratio95\":"<<lastRatio<<",\"independent_final_validation\":"<<(independentPassed?"true":"false")<<",\"saved_orientation_blocks_this_invocation\":"<<savedOrientationBlocks
            <<",\"analytic_mean_budget\":"<<(controls?eps/64:0)<<",\"max_estimated_analytic_mean_error_scaled_M11\":"<<lastAnalyticError
            <<",\"execution_budget\":"<<((resourcePolicy=="auto"||config.useGpu)?eps/1024:0)<<",\"host_memory_budget_mib\":"<<hostBudgetMb<<",\"effective_analytic_mean_threads\":"<<(dispatchThreads?dispatchThreads:analyticMeanThreads)<<",\"angular_audit_policy\":"<<Quoted(angularAuditPolicy)<<",\"short_packet_policy\":"<<Quoted(shortPacketPolicy)<<DispatchHostField()<<",\"dispatch_threads\":"<<dispatchThreads<<",\"worker_lifetime\":"<<Quoted(workerPolicy)<<",\"trace_policy\":"<<Quoted(tracePolicy)<<",\"joined_rosette_cpu_facets_default\":"<<(joinedRosetteCpuFacets?"true":"false")<<",\"analytic_mean_threads\":"<<analyticMeanThreads<<",\"worker_threads\":"<<workerThreads<<",\"worker_chunk\":"<<workerChunk<<",\"orientation_block\":"<<orientationBlock
            <<",\"rotation_beta_factor\":"<<rotationBeta<<",\"rotation_gamma_factor\":"<<rotationGamma<<",\"rotation_budget\":"<<((rotationBeta>1||rotationGamma>1)?eps/256:0)
            <<(args.IsCatched("prism_azimuth")?",\"prism_azimuth\":\"axial-pairs-v2\"":"")
            <<(args.IsCatched("prism_pair_control")?",\"prism_pair_control\":{\"version\":\"fem6356149-v1\",\"pilot_depth\":6,\"pilot_imaginary_index\":0,\"bins\":"+Number(args.GetIntValue("prism_pair_control"))+"}":"")
            <<((controls&&PrismForwardControls())?",\"prism_forward_controls\":\"identity-25-45-v1\"":"")
            <<((controls&&PrismRowControls())?",\"prism_control_budget\":\"validated-row-or-packet-v1\"":"")
            <<(args.IsCatched("prism_backscatter")?
               ",\"prism_incidence\":{\"version\":1,\"rule\":\"side-normal-sobol\",\"inner_kD_delta\":12,\"outer_kD_delta\":20,\"cap_deg\":6}":"")
            <<(config.hollowFocus.empty() ? "" : ",\"hollow_sampling_rule\":" +
                Quoted(!mirror || rotationBeta!=2 || rotationGamma!=6 ? "ordinary-haar" :
                       HollowHaar::isLattice(config.hollowFocus) ? "lattice" : "sobol"))
            <<",\"cutoff_estimator\":"<<Quoted(balancedCorrection?CutoffEstimator():"direct")<<",\"cutoff_correction_fraction\":"<<(balancedCorrection?CorrectionFraction():0)<<",\"cutoff_off_correction_nominal_fraction\":"<<(balancedCorrection?(StagedCutoff()?1./64:CorrectionFraction()):0)
            <<",\"cutoff_correction_minimum_count\":"<<CorrectionMinimum()
            <<",\"selected_cutoff\":"<<Quoted(selectedCutoff)<<",\"cutoff_budget\":"<<(selectedCutoff!="requested"&&selectedCutoff!="off"?eps/8:0)<<",\"max_cutoff_residual95\":"<<cutoffError
            <<PhiIntegrationFields()<<angularSamplingStatus<<",\"coherent\":"<<(coherent?"true":"false")<<",\"fixed_phi\":"<<fixedPhi<<",\"scope\":\"eight-seed pointwise intervals; interpolation guards on requested grid; mirror paired pilot when enabled; current target physics; final audit policy is reported separately; no global simultaneous confidence claim\"}\n";
        Record(root+"/fullauto_status.json",s.str());
        if(status=="converged")Record(root+"/final_parameters.json",Parameters(s.str()));
        std::cout<<"fullauto "<<status<<" round="<<round<<" theta="<<nodes;
        if(status=="evaluating")std::cout<<" accuracy=pending";
        else if(status=="validating")std::cout<<" production_ci="<<ci<<" production_interpolation="<<ie<<" production_passes="<<streak<<'/'<<stablePasses<<" independent_audit=pending";
        else std::cout<<" ci="<<ci<<" interpolation="<<ie<<" streak="<<streak;
        if(!go&&status!="evaluating"&&lastCombined>=0)std::cout<<" combined_error="<<lastCombined<<" target="<<eps;
        if(depthFallback)std::cout<<" depth_accuracy=unverified fixed_n="<<target;
        std::cout<<std::endl;
    }
    void LoadDiagnostics(Job& j,bool loadControls) const {
        if(Exists(j.folder+"/cutoff_sources.tsv"))j.assembled=true;
        j.rowRefinement.clear();
        if(j.hasControls){
            auto table=Read(j.summary);
            const auto end=table.find('\n');
            const std::string column="\trow_refinement";
            const bool hasRowBounds=end!=std::string::npos&&end>=column.size()
                &&table.compare(end-column.size(),column.size(),column)==0;
            CheckpointTableReader r(std::move(table));while(r.Next()){double angle;std::array<double,5> a;
            Require(r.Number(angle),"invalid controls");for(double& v:a)Require(r.Number(v),"invalid control summary");if(loadControls)j.controls.push_back(a);
            double residual,hybrid,refinement,setup,wr,ws;
            Require(r.Number(residual)&&r.Number(hybrid)&&r.Number(refinement)&&r.Number(setup)&&r.Number(wr)&&r.Number(ws),"invalid control diagnostic fields");
            if(hasRowBounds&&loadControls){
                const size_t i=j.rowRefinement.size();double bound;
                Require((i<j.angles.size()&&std::fabs(angle-j.angles[i])<1e-9)&&r.Number(bound)
                        &&r.End()&&bound>=0&&bound<=refinement,"invalid angle-specific analytic refinement");
                j.rowRefinement.push_back(bound);
            }
            j.controlRefinement=refinement;j.controlSetup=setup;
        }if(loadControls){
            Require(j.controls.size()==j.matrix.size(),"incomplete controls");
            if(hasRowBounds)Require(!j.rowRefinement.empty()&&j.rowRefinement.size()==j.matrix.size()&&
                    *std::max_element(j.rowRefinement.begin(),j.rowRefinement.end())==j.controlRefinement,
                    "angle-specific analytic refinement differs from the native bound");
        }}
        const std::string log=Read(j.folder+"/stdout.log");const auto preparation=log.find("PO preparation threads: ");
        if(preparation!=std::string::npos){std::istringstream count(log.substr(preparation+24));count>>j.preparationThreads;}
        for(const char* label:{"Hard tree-limit hits:","Orientations still incomplete:"}){
            size_t pos=log.find(label);Require(pos!=std::string::npos,"missing tree diagnostics");std::istringstream r(log.substr(pos+std::string(label).size()));int n=-1;r>>n;Require(n==0,"worker tree limit or incomplete orientation");}
        if(Exists(j.folder+"/result/result_phase_timings.tsv"))ReadPhaseTimings(j,Read(j.folder+"/result/result_phase_timings.tsv"));
        if(Exists(j.folder+"/angular_reuse.json")){const auto text=Read(j.folder+"/angular_reuse.json");const std::string key="\"controller_assembly_seconds\":";const auto pos=text.find(key);
            if(pos!=std::string::npos){std::istringstream timing(text.substr(pos+key.size()));double value=0;if(timing>>value&&std::isfinite(value)&&value>=0)j.assemblySeconds=value;}}

    }
    Job Load(Job j,bool publishIndex=true) {
        if(Exists(j.folder+"/cutoff_sources.tsv"))j.assembled=true;
        CheckpointTableReader r(Read(j.data));
        size_t row=0;
        while(r.Next()){
            ++row;
            double thetaValue,area;
            if(!r.Number(thetaValue)||!r.Number(area))
                Require(false,"invalid worker angle or weight in "+j.data+" at data row "+std::to_string(row)+", got "+r.ColumnPreview());
            j.angles.push_back(thetaValue);
            Mueller m;
            for(size_t k=0;k<m.size();++k){
                if(!r.Number(m[k]))
                    Require(false,"invalid worker matrix "+j.data+" at data row "+std::to_string(row)
                        +", theta="+Number(thetaValue)+", M"+std::to_string(k/4+1)+std::to_string(k%4+1)
                        +", got "+r.ColumnPreview());
            }
            if(!r.End())
                Require(false,"extra worker columns in "+j.data+" at data row "+std::to_string(row)+", got "+r.ColumnPreview());
            j.matrix.push_back(m);
        }
        LoadDiagnostics(j,true);
        j.indexMarkerHash.clear();

        if(publishIndex&&!compactIndex){const auto index=SamplingText(j);
            Atomic(j.folder+"/sampling.index",index);Atomic(j.folder+"/sampling.index.fnv",Hash(index));}
        return j;
    }
    bool ReadCachedIndex(const std::string& folder,Job& j) const {
        if(!Exists(folder+"/complete.txt"))return false;
        const auto path=SamplingIndexPath(folder);
        if(path==folder+"/complete.txt"&&Read(path).find("\nMBS_SAMPLING_V1 ")==std::string::npos)return false;
        const auto stored=Read(path);
        const std::string text=DecodeSamplingIndex(path,stored);
        if(path==folder+"/sampling.index")Require(Hash(text)==Read(folder+"/sampling.index.fnv"),"sampling index changed");
        if(!ParseSampling(text,folder,j))return false;
        if(path==folder+"/complete.txt")ReadCompactDiagnostics(stored,text,j);
        const auto marker=path==folder+"/complete.txt"?stored:Read(folder+"/complete.txt");
        std::istringstream meta(marker);std::string identity;meta>>identity>>j.seconds;Require(identity==j.identity&&std::isfinite(j.seconds)&&j.seconds>0,"sampling identity changed");
        j.indexMarkerHash=Hash(marker);
        // Keep scheduling/control metadata identical to eager restoration.
        // Payload() verifies the immutable source graph and coordinates
        // before any of these rows can enter an optical estimator.
        LoadDiagnostics(j,false);return true;
    }
    void WarmCache(int requestedRestoreThreads=0){
        // The controller lock excludes outside writers. Completed workers are
        // inserted by CompleteNative/CacheJob, so each controls domain needs
        // one index pass per process, independent of tuning/depth.
        if(warmedCacheControls.count(controls)){
            Log("cache_restore_reuse","{\"indexed_jobs\":"+Number(cache.size())+",\"controls\":"+(controls?"true":"false")+"}");return;
        }
        const double journalStarted=Seconds();
        struct RestoreScope {bool& flag;explicit RestoreScope(bool& v):flag(v){flag=true;}~RestoreScope(){flag=false;}} restoreScope(restoringIndex);
        const size_t journalJobs=RestoreIndexJournal();
        struct ImportScope {Engine& e;explicit ImportScope(Engine& v):e(v){e.BeginIndexImport();}~ImportScope(){e.CancelIndexImport();}} importScope(*this);
        std::vector<std::string> folders,cacheRoots{root};
        if(!refinementParent.empty()){IndexRefinementLocalJobs();cacheRoots.push_back(refinementParent);}
        for(const auto& cacheRoot:cacheRoots){
            if(MemoryPath(cacheRoot)){
                for(const auto& folder:memoryStore->List(cacheRoot+"/jobs",false))if(memoryStore->IsDirectory(folder)&&!folderIndex.count(folder))folders.push_back(folder);
                continue;
            }
            std::set<std::string> discovered;
            DIR* directory=opendir((cacheRoot+"/jobs").c_str());if(!directory)continue;
            while(auto* entry=readdir(directory)){if(entry->d_name[0]!='.'){
                const std::string name=entry->d_name;
                if(cacheRoot!=root&&refinementLocalJobs.count(name))continue;
                const auto folder=cacheRoot+"/jobs/"+name;
                if(!compactIndex||!folderIndex.count(folder)){folders.push_back(folder);discovered.insert(name);}
            }}closedir(directory);
            for(const auto& name:PackedJobStore::Jobs(cacheRoot)){
                if(discovered.count(name)||(cacheRoot!=root&&refinementLocalJobs.count(name)))continue;
                const auto folder=cacheRoot+"/jobs/"+name;
                if(!compactIndex||!folderIndex.count(folder))folders.push_back(folder);
            }
        }
        Log("cache_index_journal","{\"enabled\":"+std::string(compactIndex?"true":"false")+",\"journal_jobs\":"+Number(journalJobs)
            +",\"fallback_folders\":"+Number(folders.size())+",\"seconds\":"+Number(Seconds()-journalStarted)+"}");
        cpu_set_t allowed;CPU_ZERO(&allowed);
        const int available=sched_getaffinity(0,sizeof(allowed),&allowed)==0?std::max(1,CPU_COUNT(&allowed)):1;
        const int assigned=dispatchThreads>0?dispatchThreads:(args.IsCatched("threads")?workerThreads:available);
#ifdef _OPENMP
        const int restoreThreads=std::max(1,std::min(std::min(4,available),requestedRestoreThreads>0?requestedRestoreThreads:assigned));
#else
        const int restoreThreads=1;
        (void)requestedRestoreThreads;
#endif
        const double started=journalStarted;double reported=-1;size_t scanned=0;
        auto progress=[&](bool finished){
            const double now=Seconds();if(!finished&&reported>=0&&now-reported<5)return;reported=now;
            Record(root+"/cache_restore_status.json","{\"status\":"+Quoted(finished?"indexed":"indexing")+",\"controller_pid\":"+Number(getpid())
                +",\"restore_threads\":"+Number(restoreThreads)+",\"scanned_folders\":"+Number(journalJobs+scanned)+",\"total_folders\":"+Number(journalJobs+folders.size())+",\"indexed_jobs\":"+Number(cache.size())
                +",\"journal_jobs\":"+Number(journalJobs)+",\"fallback_folders\":"+Number(folders.size())
                +",\"elapsed_seconds\":"+Number(now-started)+",\"payload_validation\":\"before use, including dependencies\"}");
        };
        progress(false);
        // I/O and parsing may run concurrently, but insertion remains in the
        // original directory order. No matrices or hash-cache state are touched
        // by readers. A bounded batch prevents an unbounded read-ahead buffer.
        const size_t batchSize=size_t(restoreThreads)*4;
        for(size_t first=0;first<folders.size();first+=batchSize){
            CheckHostMemory();const size_t count=std::min(batchSize,folders.size()-first);
            std::vector<Job> jobs(count);std::vector<unsigned char> ready(count,0);
            std::vector<std::exception_ptr> errors(count);
#ifdef _OPENMP
#pragma omp parallel for num_threads(restoreThreads) schedule(dynamic,1) if(restoreThreads>1)
#endif
            for(int k=0;k<int(count);++k){
                try{ready[size_t(k)]=ReadCachedIndex(folders[first+size_t(k)],jobs[size_t(k)]);}
                catch(...){errors[size_t(k)]=std::current_exception();}
            }
            for(size_t k=0;k<count;++k){
                if(errors[k])std::rethrow_exception(errors[k]);
                if(ready[k]){CacheJob(jobs[k]);if(compactIndex){restoringIndex=false;AppendIndex(jobs[k]);restoringIndex=true;}}
                ++scanned;progress(false);
            }
        }
        FinishIndexImport();
        warmedCacheControls.insert(controls);
        progress(true);
        Log("cache_restored","{\"restore_threads\":"+Number(restoreThreads)+",\"indexed_jobs\":"+Number(cache.size())+",\"payload_validation\":\"before use, including dependencies\",\"seconds\":"+Number(Seconds()-started)+"}");
        std::cout<<"fullauto restored cached index: "<<cache.size()<<" (matrices and sources verified before use)"<<std::endl;
    }
    std::string EncodedWeights(const std::vector<double>& x)const{
        if(!controls||weights.empty())return "";
        std::ostringstream f;f<<"theta_deg reflection_weight shadow_weight\n"<<std::setprecision(17);
        for(double q:x){size_t k=std::upper_bound(weightTheta.begin(),weightTheta.end(),q)-weightTheta.begin();k=k?k-1:0;k=std::min(k,weightTheta.size()-2);
            double t=(q-weightTheta[k])/(weightTheta[k+1]-weightTheta[k]);f<<q;for(int j=0;j<2;++j)f<<' '<<((1-t)*weights[k][j]+t*weights[k+1][j]);f<<'\n';}
        return f.str();
    }
    std::string WriteWeights(const std::vector<double>& x) {
        const auto text=EncodedWeights(x);if(text.empty())return "";
        std::string path=root+"/weights_"+Hash(text)+".tsv";Atomic(path,text);return path;
    }
    std::string MeanCache(const std::string& gridHash)const{return requestedMeanCache.empty()?(sharedMeans?root+"/means_shared.cache":root+"/mean_"+gridHash+".cache"):requestedMeanCache;}
    void SetSampling(Job& j,int n,unsigned seed,int depth,const std::vector<double>& x,bool paired){
        j.executionHash=ExecutionHash();j.count=n;j.seed=seed;j.depth=depth;j.phi=phi;j.block=kernel.block;j.pipeline=kernel.pipeline;j.warp=kernel.warp;
        j.mirrored=mirror&&!paired;j.paired=paired;j.inputAngles=x;j.hasControls=controls;
    }
    bool SameSampling(const Job& j,int n,unsigned seed,int depth,int offset=0)const{
        return j.offset==offset&&j.count==n&&j.seed==seed&&j.depth==depth&&j.phi==phi&&j.block==kernel.block
            &&j.pipeline==kernel.pipeline&&j.warp==kernel.warp&&j.mirrored==mirror&&!j.paired&&j.hasControls==controls&&j.executionHash==ExecutionHash();
    }
    std::string PreparationKey(const std::string& recipe,int n,int depth,int paired,int points,bool mirrored,bool controlled,size_t rows)const{
        return recipe+" "+Number(depth)+" "+Number(paired)+" "+Number(points)+" "+Number(mirrored)+" "+Number(controlled)
            +" "+Number(FullAutoPreparation::Bucket(size_t(n)))+" "+Number(FullAutoPreparation::Bucket(rows));
    }
    bool PreparationSample(const Job& j)const{
        return !j.assembled&&!j.paired&&j.count>=256&&!j.inputAngles.empty()&&j.traceSeconds>0
            &&std::isfinite(j.traceSeconds)&&std::isfinite(j.diffractionSeconds)&&j.diffractionSeconds>=0;
    }
    void ObservePreparation(const Job& j){
        if(preparationProfiles.empty()||!PreparationSample(j))return;
        const auto key=PreparationKey(j.executionHash,j.count,j.depth,j.pairedDepth,j.phi,j.mirrored,j.hasControls,j.inputAngles.size());
        auto found=preparationProfiles.find(key);
        // Uninitialized groups will include this completed job in their cache
        // restoration. Never count a restored job twice as fresh evidence.
        if(found!=preparationProfiles.end()&&found->second.initialized){
            found->second.ObserveWait(j.preparedWaitSeconds,j.processingSeconds);
            if(j.processingSeconds>=0)found->second.ObserveCost(j.preparationThreads?j.preparationThreads:workerThreads,j.inputAngles.size(),j.processingSeconds/j.count);
            found->second.Observe(j.traceSeconds*std::max(workerThreads,j.preparationThreads)/j.count,
                j.diffractionSeconds/j.count/j.inputAngles.size());}
    }
    int AutoPrepareThreads(int n,int depth,int paired,size_t rows,const std::string& actualRecipe=""){
        if(dispatchThreads)return dispatchThreads;
        if(!config.useGpu||go||resourcePolicy!="auto"||args.IsCatched("threads")||args.IsCatched("po_prepare_threads")||n<256||prepareThreadCap<=workerThreads)return 0;
        const auto recipe=actualRecipe.empty()?ExecutionHash():actualRecipe;const auto key=PreparationKey(recipe,n,depth,paired,phi,mirror,controls,rows);
        auto& profile=preparationProfiles[key];
        if(!profile.initialized){std::vector<double> trace,diffraction,waiting;
            const size_t countBucket=FullAutoPreparation::Bucket(size_t(n)),rowBucket=FullAutoPreparation::Bucket(rows);
            for(const auto& item:cache){const auto& j=item.second;
                if(!PreparationSample(j)||j.executionHash!=recipe||j.depth!=depth||j.pairedDepth!=paired||j.phi!=phi||j.mirrored!=mirror||j.hasControls!=controls
                    ||FullAutoPreparation::Bucket(size_t(j.count))!=countBucket||FullAutoPreparation::Bucket(j.inputAngles.size())!=rowBucket)continue;
                trace.push_back(j.traceSeconds*std::max(workerThreads,j.preparationThreads)/j.count);
                diffraction.push_back(j.diffractionSeconds/j.count/j.inputAngles.size());
                if(j.preparedWaitSeconds>=0&&j.processingSeconds>0&&j.preparedWaitSeconds<=j.processingSeconds)
                    waiting.push_back(j.preparedWaitSeconds/j.processingSeconds);
                if(j.processingSeconds>=0)profile.ObserveCost(j.preparationThreads?j.preparationThreads:workerThreads,j.inputAngles.size(),j.processingSeconds/j.count);}
            profile.Restore(trace,diffraction,waiting);
        }
        // Comparable total phase times can hide stalls within a short pipeline.
        // Use measured consumer waiting as a second reason for a useful-work
        // trial. SelectThreads still requires a measured wall-time improvement.
        const auto estimate=profile.Estimate();const bool waiting=profile.WaitFraction()>.05;
        const double baselineCost=profile.Cost(workerThreads,rows),candidateCost=profile.Cost(prepareThreadCap,rows);
        const bool measuredFaster=baselineCost>0&&candidateCost>0&&candidateCost<.97*baselineCost;
        const bool boost=!profile.recent.empty()&&(estimate[0]/workerThreads>1.25*estimate[1]*rows||waiting||measuredFaster);
        const int choice=boost?profile.SelectThreads(workerThreads,prepareThreadCap,rows):workerThreads;
        const int selected=choice>workerThreads?choice:0;
        if(profile.lastSelected!=selected){
            Log("worker_preparation_decision","{\"execution_recipe\":"+Quoted(recipe)+",\"count\":"+Number(n)+",\"depth\":"+Number(depth)+",\"paired_depth\":"+Number(paired)
                +",\"theta_rows\":"+Number(rows)+",\"threads\":"+Number(choice)
                +",\"median_wait_for_prepared_fraction\":"+Number(profile.WaitFraction())
                +",\"baseline_wall_per_orientation\":"+Number(profile.Cost(workerThreads,rows))+",\"candidate_wall_per_orientation\":"+Number(profile.Cost(prepareThreadCap,rows))+",\"baseline_threads\":"+Number(workerThreads)+",\"prepare_thread_cap\":"+Number(prepareThreadCap)
                +",\"one_thread_trace_seconds_forecast\":"+Number(estimate[0]*n)+",\"diffraction_seconds_forecast\":"+Number(estimate[1]*n*rows)
                +",\"restored_profile_samples\":"+Number(profile.restoredSamples)+",\"fresh_profile_samples\":"+Number(profile.liveSamples)
                +",\"profile_policy\":\"rolling median; comparable count and theta buckets\",\"reason\":"+Quoted(profile.recent.empty()?"no comparable production profile":boost?(selected?(waiting?"pipeline waits for preparation; measured candidate or useful-work trial":"CPU-limited; measured candidate or bounded useful-work trial"):"retain baseline until candidate is faster"):"diffraction limits pipeline")
                +",\"ordered_accumulation_unchanged\":true}");
            profile.lastSelected=selected;
        }
        return selected;
    }
    // Prefetch may combine a fresh row with a row available on only some
    // scrambles. Assemble the latter from its signed sources, not a second
    // run of those scrambles. Group equal grids so weights are written once.
    struct SeedGrids {
        std::map<unsigned,std::vector<double>> subsets;
        std::map<std::vector<double>,std::vector<unsigned>> deferred;
        void Select(const std::vector<std::set<double>>& covered,const unsigned* seedSet,
                    const std::vector<double>& angles){
            for(size_t i=0;i<covered.size();++i){
                if(covered[i].empty())continue;
                std::vector<double> needed;
                for(double angle:angles)if(!covered[i].count(angle))needed.push_back(angle);
                // A fixed anchor is needed on every scramble. Some scrambles
                // may need nothing else after a restart. The worker needs two
                // angles: retain one deterministic mate from this very grid
                // instead of replaying every already covered row. Prefer the
                // mate needed on the most other scrambles, without consulting
                // its values. Leave unrelated singleton packets untouched.
                if(needed.size()==1&&angles.size()>2&&covered.size()==8&&
                   std::none_of(covered.begin(),covered.end(),[&](const std::set<double>& rows){
                       return rows.count(needed.front())!=0;
                   })){
                    size_t least=covered.size();
                    double mate=needed.front();
                    for(double angle:angles)if(angle!=needed.front()){
                        size_t done=0;
                        for(const auto& rows:covered)done+=rows.count(angle);
                        if(done<least){least=done;mate=angle;}
                    }
                    if(least<covered.size()){
                        needed.push_back(mate);
                        if(needed.back()<needed.front())std::swap(needed.front(),needed.back());
                    }
                }
                if(needed.size()>=2&&needed.size()<angles.size())
                    subsets.emplace(seedSet[i],std::move(needed));
            }
        }
        bool Defer(unsigned seed,const std::string& folder){
            const auto part=subsets.find(seed);
            // A cutoff child may be durable while its parent is unfinished.
            // Keep the exact command and its original recipe in that case.
            if(part==subsets.end()||Exists(folder))return false;
            deferred[part->second].push_back(seed);
            return true;
        }
    };
    bool CanUseSeedGrids(int count,int offset,int depth,int pairedDepth,const unsigned* seedSet)const{
        return productivePadding&&automaticJoinedRosette&&coherent&&!go&&nonconvexGeometry&&
            ((config.useGpu&&kernel.pipeline)||(!config.useGpu&&workQueuePolicy=="on"))&&
            local&&incremental&&angularCache&&
            balancedCorrection&&cutoffPolicy=="staged-trace"&&!depthSharing&&thetaPhi.empty()&&
            (!controls||(sharedMeans&&AnalyticFacetAverage::IndependentRefinementRows()))&&
            !offset&&!pairedDepth&&depth>=6&&depth==target-4&&count>=1024&&count<=orientationBlock&&
            !phiCutoffPilot&&seeds.size()==8&&std::equal(seeds.begin(),seeds.end(),seedSet);
    }
    std::vector<Job> DirectStage(int n,unsigned const* seedSet,size_t ns,int depth,const std::vector<double>& x,bool weighted=true,bool pairedMirror=false,int offset=0,int pairedDepth=0,SeedGrids* grids=nullptr) {
        Require(!capNonconvexDepth||(depth<=12&&pairedDepth<=12),"nonconvex trace exceeds 12 reflections");
        Require(x.size()<=size_t(maxTheta)+(go?2:0),"explicit theta evaluation limit exceeded");Require(FileHash(exe)==binaryHash,"binary changed during run");std::ostringstream angles;for(double q:x)angles<<Number(q)<<'\n';std::string gridHash=Hash(angles.str());
        std::string grid=root+"/theta_"+gridHash+".csv";Atomic(grid,angles.str());std::string wf=weighted?WriteWeights(x):"";
        const int preparationThreads=AutoPrepareThreads(n,depth,pairedDepth,x.size());
        std::vector<Job> result(ns);std::vector<std::vector<std::string>> commands(ns);std::vector<size_t> todo;
        for(size_t s=0;s<ns;++s){std::vector<std::string> command=base;
            for(const std::string& v:std::vector<std::string>{"--max-reflections",std::to_string(depth),"--sobol-seed",std::to_string(n),std::to_string(seedSet[s]),"--threads",std::to_string(workerThreads),"--close"})command.push_back(v);
            if(go){for(const auto& v:std::vector<std::string>{"--scattering-grid","0","180","1",Number(theta.size()-1),"--go-fullauto-worker"})command.push_back(v);}
            else{for(const auto& v:std::vector<std::string>{"--haar-alpha","--theta-grid-file",grid,"--phi-points",std::to_string(phi)})command.push_back(v);}
            if(pairedMirror)command.push_back("--haar-mirror-audit");else if(mirror)command.push_back("--mirror-gamma");
            if(offset){command.push_back("--sobol-offset");command.push_back(std::to_string(offset));}
            if(pairedDepth){command.push_back("--paired-depth");command.push_back(std::to_string(pairedDepth));}
            if(!go)command.push_back("--profile-phases");
            if(controls){command.push_back("--analytic-mean-threads");command.push_back(Number(analyticMeanThreads));command.push_back("--analytic-facet-average");command.push_back("--analytic-shadow-control");command.push_back(args.IsCatched("analytic_shadow_control")?args.GetStringValue("analytic_shadow_control"):"circular");command.push_back("--analytic-mean-cache");command.push_back(MeanCache(gridHash));if(sharedMeans){command.push_back("--analytic-mean-reference-grid");command.push_back(MeanReferenceGrid());}}
            if(workerChunk>0){command.push_back("--orientation-chunk");command.push_back(Number(workerChunk));}
            if(kernel.pipeline)command.push_back("--orientation-pipeline");
            if(!wf.empty()){command.push_back("--analytic-control-weights");command.push_back(wf);}
            std::ostringstream identity;identity<<signature<<ExecutionHash()<<'\n'<<kernel.block<<'\n'<<kernel.warp<<'\n';for(const auto& v:command)identity<<v<<'\n';if(!wf.empty())identity<<Read(wf);
            if(!kernelTrialNonce.empty())identity<<"\nfresh kernel timing request "<<kernelTrialNonce<<'\n';
            Job j;SetSampling(j,n,seedSet[s],depth,x,pairedMirror);j.offset=offset;j.pairedDepth=pairedDepth;j.weightHash=Hash(wf.empty()?"":Read(wf));j.identity=Hash(identity.str());j.folder=root+(kernelTrialNonce.empty()?"/jobs/j":"/kernel_trials/t")+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";
            if(collecting&&grids&&!cache.count(j.identity)&&grids->Defer(j.seed,j.folder))continue;
            Directory(j.folder);
            auto correctAngles=[&](const Job& job){Require(job.angles.size()==x.size(),"wrong theta count");for(size_t r=0;r<x.size();++r)Require(std::fabs(job.angles[r]-x[r])<1e-10,"worker theta grid differs");};
            if(cache.count(j.identity)){result[s]=Materialize(cache.at(j.identity));correctAngles(result[s]);continue;}
            const std::string meta=j.folder+"/complete.txt";
            if(Exists(meta)){std::istringstream m(Read(meta));std::string id,dataHash,summaryHash;m>>id>>j.seconds>>dataHash>>summaryHash;
                Require(id==j.identity&&j.seconds>0&&std::isfinite(j.seconds)&&FileHash(j.data)==dataHash&&(!controls||FileHash(j.summary)==summaryHash),"cached job changed; do not reuse corrupted files");
                {std::set<std::string> visited;ValidateStoredJob(j.folder,visited);}j=Load(j);correctAngles(j);CacheJob(j);result[s]=j;Log("worker_cache_reuse","{\"folder\":"+Quoted(j.folder)+",\"verified_from_disk\":true}");continue;}
            if(Exists(j.folder+"/worker.pid"))Require(!WorkerAlive(j.folder+"/worker.pid"),"an incomplete cached worker is still running; avoid duplicate launch");
            if(Exists(j.folder+"/result")){std::string saved=j.folder+"/result_incomplete_"+std::to_string(getpid())+"_"+std::to_string(s);
                Require(RenamePath(j.folder+"/result",saved)==0,"cannot preserve incomplete worker output");}
            if(preparationThreads){
                j.preparationThreads=preparationThreads;
                // A compatible restart can retain the original preparation
                // flag in base. ApplyDispatchThreads replaces its value after
                // the job and cutoff child identities have been assembled.
                if(std::find(command.begin(),command.end(),"--po-prepare-threads")==command.end()){
                    command.push_back("--po-prepare-threads");command.push_back(Number(preparationThreads));
                }
            }
            // This side product does not change the requested estimator. Keep
            // its existing cache key, including on recovery of an older run.
            if(weighted&&SaveLevelHalf(j,command)){
                command.push_back("--orientation-prefix-output");
                command.push_back(j.count==512 && j.depth==4 && HollowHalfEnabled(4) ?
                                  "128,256" : Number(j.count/2));
            }
            command.push_back("--output");command.push_back(j.folder+"/result");commands[s]=command;result[s]=j;todo.push_back(s);
        }
        if(collecting){for(size_t index:todo){pendingJobs.push_back(result[index]);pendingCommands.push_back(commands[index]);}return result;}
        ExecutePrepared(result,commands,todo);
        return result;
    }
    #include "FullAutoWorkers.inc"
    static int ShortPacketCandidate(size_t rows){
#ifdef MBS_GPU_FP32
        return FullAutoScheduling::ShortPacketCandidate(rows,true);
#else
        return FullAutoScheduling::ShortPacketCandidate(rows,false);
#endif
    }
    // Pipeline workers now cap every packet at 1/8 of the request themselves
    // (TracerPOTotal.cpp, "Overlap needs several packets per request"). The
    // narrow-packet trial below validates on 2048-orientation pilots, where that
    // cap (256) is already below both candidate sizes (512/1024): its baseline
    // and candidate would run identical packets, so it could only add work.
    static constexpr bool WorkerCapsPipelinePackets=true;
    int ShortPacketChunk(const Job& job)const{
        const int cap=ShortPacketCandidate(job.inputAngles.size());
        if(WorkerCapsPipelinePackets||shortPacketVerifying||shortPacketPolicy=="off"||!config.useGpu||go||!kernel.pipeline||resourcePolicy!="auto"||!FullAutoScheduling::ShortPacket(job.inputAngles.size(),job.phi,job.count,workerChunk,args.IsCatched("chunk"),cap))return 0;
        return cap; // cap the adaptive memory chunk; never bypass its memory guard
    }
    static double PacketIntegralDifference(const std::string& first,const std::string& second){
        std::istringstream a(first),b(second);
        std::string ah,bh,x,y;
        if(!std::getline(a,ah)||!std::getline(b,bh)||ah!=bh)return 1e100;
        std::istringstream columns(ah);
        std::string column;
        double error=0;
        while(columns>>column){
            if(!(a>>x)||!(b>>y))return 1e100;
            if(x==y)continue; // Includes identical labels and unavailable diagnostics.
            char* endX=nullptr;char* endY=nullptr;
            const double u=std::strtod(x.c_str(),&endX),v=std::strtod(y.c_str(),&endY);
            if(*endX||*endY||!std::isfinite(u)||!std::isfinite(v))return 1e100;
            // Error estimates already express a fraction of the integral.
            const bool fraction=column=="partial_integral_error_estimate_rel"||column=="Csca_error_estimate_rel";
            const double scale=fraction?1.:std::max(std::fabs(u),1e-30);
            error=std::max(error,std::fabs(u-v)/scale);
        }
        return (a>>x)||(b>>y)?1e100:error;
    }
    std::string ShortPacketValidationKey(const Job& job,bool traceTrial)const{
        const int cap=traceTrial?workerChunk:ShortPacketCandidate(job.inputAngles.size());
        const std::string policy=traceTrial?"packet-hybrid-v1 ":"short-packet-v5 ";
        const std::string placement=traceTrial?Number(workerThreads)+" "+Number(dispatchThreads)+" "+Number(job.preparationThreads)+" "+WorkerGpus().front():"";
        return Hash(policy+placement+job.executionHash+Number(workerChunk)+" "+Number(cap)+" "+Number(job.depth)+" "+Number(job.pairedDepth)+" "+Number(job.phi)+" "+Number(job.mirrored)+" "+Number(job.hasControls)
            +" "+Number(FullAutoPreparation::Bucket(job.inputAngles.size()))+" "+Number(int(job.inputAngles.front()/15))+" "+Number(int(job.inputAngles.back()/15)));
    }
    bool VerifyShortPacketChunk(const Job& job,const std::vector<std::string>& actualCommand,bool traceTrial=false,const std::string& profile="",bool allowNew=true){
        // The pilot changes N to 2048. Retaining a larger requested prefix can
        // make M >= N, and testing only the full matrix does not validate the
        // separately accumulated prefix after changing chunk boundaries.
        if(std::find(actualCommand.begin(),actualCommand.end(),"--orientation-prefix-output")!=actualCommand.end())return false;
        const int cap=traceTrial?workerChunk:ShortPacketCandidate(job.inputAngles.size());
        const std::string key=profile.empty()?ShortPacketValidationKey(job,traceTrial):profile;
        auto known=shortPacketChecks.find(key);if(known!=shortPacketChecks.end())return known->second;
        const std::string path=root+"/short_packet_validation_"+key+".json";
        if(Exists(path)){const auto saved=CompactJson(Read(path));
            if(saved.find("\"binary_fnv1a64\":"+Quoted(binaryHash))!=std::string::npos){const bool passed=saved.find("\"passed\":true")!=std::string::npos;shortPacketChecks[key]=passed;return passed;}}
        if(!allowNew)return false;
        const bool savedCollecting=collecting;const int savedChunk=workerChunk;collecting=false;shortPacketVerifying=true;
        double error=0,baselineSeconds=0,candidateSeconds=0,integralError=0;
        bool gpuExecuted=true;
        auto pilotJob=[&](unsigned seed,int chunk,bool hybrid){
            Job j=job;j.count=2048;j.seed=seed;j.offset=0;j.assembled=false;j.pid=-1;
            j.identity=Hash("short-packet-pilot-v5 "+binaryHash+key+Number(seed)+" "+Number(chunk)+(hybrid?" hybrid":""));
            j.executionHash=Hash(job.executionHash+" short-packet-validation-v5 "+Number(chunk)+(hybrid?" hybrid":""));
            j.folder=root+"/jobs/v"+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";
            if(cache.count(j.identity))return Materialize(cache.at(j.identity));
            if(Exists(j.folder+"/complete.txt")){std::set<std::string> seen;ValidateStoredJob(j.folder,seen);j=Load(j);CacheJob(j);return j;}
            Directory(j.folder);
            if(Exists(j.folder+"/worker.pid"))Require(!WorkerAlive(j.folder+"/worker.pid"),"short packet pilot still running");
            if(Exists(j.folder+"/result"))Require(RenamePath(j.folder+"/result",j.folder+"/result_incomplete_"+Number(getpid()))==0,"cannot preserve pilot partial output");
            auto command=actualCommand;
            auto remove=[&](const std::string& name){for(size_t i=0;i+1<command.size();)if(command[i]==name)command.erase(command.begin()+i,command.begin()+i+2);else ++i;};
            for(size_t i=0;i+2<command.size();++i)if(command[i]=="--sobol-seed"){command[i+1]="2048";command[i+2]=Number(seed);}
            remove("--sobol-offset");remove("--orientation-chunk");remove("--output");
            if(traceTrial){
                remove("--po-trace-backend");
                command.push_back("--po-trace-backend");command.push_back(hybrid?"packet-hybrid":"cpu");
            }
            if(chunk){command.push_back("--orientation-chunk");command.push_back(Number(chunk));}
            command.push_back("--output");command.push_back(j.folder+"/result");j.dispatchChunk=chunk;
            std::vector<Job> jobs{j};std::vector<std::vector<std::string>> commands{command};ExecutePrepared(jobs,commands,{0});return jobs[0];
        };
        try{for(unsigned seed:{8501u,8513u}){
            workerChunk=savedChunk;const Job baseline=pilotJob(seed,savedChunk,false);
            workerChunk=cap;const Job candidate=pilotJob(seed,cap,traceTrial);
            if(traceTrial)gpuExecuted=gpuExecuted&&FullAutoTraceEvidence::ExecutedWithReader(candidate.folder,[](const std::string& path){return Exists(path)?Read(path):std::string();});
            baselineSeconds+=baseline.NativeWall();candidateSeconds+=candidate.NativeWall();
            for(int depth:{job.depth,job.pairedDepth}){if(!depth)continue;
                if(traceTrial){
                    const std::string suffix="/result/result"+(depth==job.depth?std::string():"_depth"+Number(depth))+"_integrals.tsv";
                    integralError=std::max(integralError,PacketIntegralDifference(Read(baseline.folder+suffix),Read(candidate.folder+suffix)));
                }
                const auto a=Data({depth==job.depth?baseline:LowerView(baseline,depth)});
                const auto b=Data({depth==job.depth?candidate:LowerView(candidate,depth)});
                for(size_t r=0;r<a[0].size();++r){const auto& x=a[0][r];const auto& y=b[0][r];if(!(x[0]>0&&y[0]>0)){error=1e100;continue;}
                    for(int j=0;j<16;++j)error=std::max(error,std::fabs(x[j]-y[j])/x[0]);
                    if(traceTrial||ratios)for(int j=1;j<16;++j)error=std::max(error,std::fabs(x[j]/x[0]-y[j]/y[0]));}
            }
        }}catch(...){workerChunk=savedChunk;collecting=savedCollecting;shortPacketVerifying=false;throw;}
        workerChunk=savedChunk;collecting=savedCollecting;shortPacketVerifying=false;
#ifdef MBS_GPU_FP32
        // Stay within a quarter of the execution allowance and at most 1 ppm.
        // A double-only 1e-7 cap rejected useful float schedules on roundoff.
        const double tolerance=std::min(1e-6,eps/4096);
#else
        const double tolerance=std::min(1e-7,eps/1024);
#endif
        const bool passed=gpuExecuted&&integralError<=tolerance&&baselineSeconds>0&&candidateSeconds>0&&error<=tolerance&&candidateSeconds<baselineSeconds*(traceTrial?.90:.97);
        const std::string report="{\"execution_recipe\":"+Quoted(job.executionHash)+",\"paired_depth_checked\":"+Number(job.pairedDepth)+",\"passed\":"+std::string(passed?"true":"false")+",\"binary_fnv1a64\":"+Quoted(binaryHash)+",\"count_per_pilot\":2048,\"paired_pilots\":2,\"theta_rows\":"+Number(job.inputAngles.size())+",\"baseline_chunk_cap\":"+Number(savedChunk)+",\"chunk_cap\":"+Number(cap)+",\"candidate_policy\":"+Quoted(traceTrial?"packet-hybrid-v1":"narrow-packets-512-v5")+",\"max_all16_and_ratios_difference\":"+Number(error)
            +",\"numerical_tolerance\":"+Number(tolerance)+",\"baseline_processing_seconds\":"+Number(baselineSeconds)+",\"candidate_processing_seconds\":"+Number(candidateSeconds)+",\"minimum_saving_fraction\":"+Number(traceTrial?.10:.03)+"}";
        const std::string receipt=traceTrial?report.substr(0,report.size()-1)+",\"gpu_execution_verified\":"+std::string(gpuExecuted?"true":"false")+",\"max_integral_difference\":"+Number(integralError)+"}":report;
        Record(path,receipt);Log(traceTrial?"packet_trace_validation":"short_packet_validation",receipt);shortPacketChecks[key]=passed;return passed;
    }
    bool PacketTracingCandidate(const Job& job,const std::vector<std::string>& command)const{
        if(tracePolicy!="auto"||shortPacketPolicy=="off"||shortPacketVerifying||!config.useGpu||go||args.IsCatched("incoh")
           ||config.refractiveImag!=0||config.geometry==GeometryClassification::Nonconvex
           ||!args.IsCatched("p")||(args.GetIntValue("p")!=2&&args.GetIntValue("p")!=4)
           ||workerThreads<2||WorkerGpus().size()!=1||job.count<8192||job.depth<6||job.depth>18
           ||job.inputAngles.empty()||job.inputAngles.size()>8||job.paired
           ||args.IsCatched("no_gpu_trace")||args.IsCatched("trace_cache_mb")
           ||getenv("MBS_GPU_TRACE_CONVEX_QUEUE")||getenv("MBS_GPU_TRACE_CONVEX_DIRECT")||getenv("MBS_GPU_TRACE_HYBRID"))return false;
        auto backend=std::find(command.begin(),command.end(),"--po-trace-backend");
        if(backend!=command.end()&&*(backend+1)!="cpu")return false;
        return std::find(command.begin(),command.end(),"--orientation-prefix-output")==command.end();
    }
    bool ApplyPacketTracing(Job& job,std::vector<std::string>& command,const std::string& profile,long long planned){
        if(!VerifyShortPacketChunk(job,command,true,profile,planned>=32768))return false;
        auto backend=std::find(command.begin(),command.end(),"--po-trace-backend");
        if(backend!=command.end())*(backend+1)="packet-hybrid";
        else{command.push_back("--po-trace-backend");command.push_back("packet-hybrid");}
        return true;
    }
    void ApplyShortPacketChunk(Job& job,std::vector<std::string>& command){
        if(std::find(command.begin(),command.end(),"--orientation-prefix-output")!=command.end()){job.dispatchChunk=0;return;}
        job.dispatchChunk=ShortPacketChunk(job);if(!job.dispatchChunk)return;
        if(!VerifyShortPacketChunk(job,command)){job.dispatchChunk=0;return;}
        bool found=false;for(size_t i=0;i+1<command.size();++i)if(command[i]=="--orientation-chunk"){command[i+1]=Number(job.dispatchChunk);found=true;}
        if(!found){command.push_back("--orientation-chunk");command.push_back(Number(job.dispatchChunk));}
        Log("worker_chunk_decision","{\"count\":"+Number(job.count)+",\"theta_rows\":"+Number(job.inputAngles.size())+",\"chunk_cap\":"+Number(job.dispatchChunk)+",\"reason\":\"short angular packet; bounded producer-consumer chunks\",\"saved_recipe_unchanged\":true}");
    }
    void ApplyAutomaticPreparation(Job& job,std::vector<std::string>& command){
        // A certified legacy resume must still use its implicit CUDA facet
        // ordering. Spell it out only at dispatch, after deriving the saved
        // job identity, and do not duplicate the switch on a retry.
        if (restoreImplicitGpuPrefilter &&
            std::find(command.begin(),command.end(),"--gpu-trace-prefilter")==command.end() &&
            std::find(command.begin(),command.end(),"--no-gpu-trace-prefilter")==command.end())
            command.push_back("--gpu-trace-prefilter");
        if(shortPacketVerifying||dispatchThreads||!config.useGpu||go||resourcePolicy!="auto"||args.IsCatched("threads")||args.IsCatched("po_prepare_threads"))return;
        const int selected=AutoPrepareThreads(job.count,job.depth,job.pairedDepth,job.inputAngles.size(),job.executionHash);
        // Re-evaluate at dispatch, after previous children have contributed timings.
        // Remove only controller-generated settings; explicit CLI options return above.
        for(size_t i=0;i+1<command.size();)if(command[i]=="--po-prepare-threads")command.erase(command.begin()+i,command.begin()+i+2);else ++i;
        job.preparationThreads=selected;
        if(selected){command.push_back("--po-prepare-threads");command.push_back(Number(selected));}
    }
    void ApplyDispatchThreads(Job& job,std::vector<std::string>& command)const{
        if(dispatchPipeline&&std::find(command.begin(),command.end(),"--orientation-pipeline")==command.end())command.push_back("--orientation-pipeline");
        if(!dispatchThreads)return;
        // Placement-only override, after saved native identities are formed.
        // Per-orientation accumulation threads and ordering remain unchanged.
        for(const char* option:{"--po-prepare-threads","--analytic-mean-threads"}){
            bool present=false;
            for(size_t i=0;i+1<command.size();++i)if(command[i]==option){command[i+1]=Number(dispatchThreads);present=true;}
            if(!present&&(std::string(option)=="--po-prepare-threads"||job.hasControls)){
                command.push_back(option);command.push_back(Number(dispatchThreads));
            }
        }
        job.preparationThreads=dispatchThreads;
    }
    #include "FullAutoCutoffCorrection.inc"
    #include "FullAutoLevelHalf.inc"
    #include "FullAutoWideLevel.inc"
    void ExecutePrepared(std::vector<Job>& result,std::vector<std::vector<std::string>>& commands,const std::vector<size_t>& todo,const std::function<void(size_t)>& onComplete={}){
        if(balancedCorrection&&!correctionExecuting&&memoryMode&&checkpointInterval>0&&
           ExecuteWideLevels(result,commands,todo,onComplete))return;
        if(balancedCorrection&&!correctionExecuting&&ExecuteCorrected(result,commands,todo,onComplete))return;
        if(forbidNativeWork&&!todo.empty()){
            const auto& job=result[todo.front()];
            throw UnavailableCachedWork("fullauto: read-only probe would launch native optical work N="+Number(job.count)
                +" seed="+Number(job.seed)+" depth="+Number(job.depth)+" folder="+job.folder);
        }
        std::map<size_t,std::string> packetProfiles;
        std::map<std::string,long long> packetOrientations;
        for(size_t index:todo){
            // Presentation-only: add after cache identities are formed. Keep
            // the real recipe in command.args for forked and persistent jobs.
            auto& command=commands[index];
            if(std::find(command.begin(),command.end(),"--no-text-reports")==command.end())
                command.push_back("--no-text-reports");
            ApplyDispatchThreads(result[index],command);
            if(PacketTracingCandidate(result[index],command)){
                const auto profile=ShortPacketValidationKey(result[index],true);
                packetProfiles.emplace(index,profile);
                packetOrientations[profile]+=result[index].count;
            }
        }
        for(size_t index:todo){
            auto& command=commands[index];const auto profile=packetProfiles.find(index);
            if(profile==packetProfiles.end()||!ApplyPacketTracing(result[index],command,profile->second,packetOrientations.at(profile->second)))
                ApplyShortPacketChunk(result[index],command);
        }
        if(PersistentEnabled()){ExecutePersistent(result,commands,todo,onComplete);return;}
        for(auto& service:services)service.reset();
        DispatchProgressScope progress(*this,todo.size());WorkerCleanup cleanup;
        const auto& workerGpus=WorkerGpus();
        const size_t slots=std::min(workerGpus.size(),size_t(8));
        std::vector<int> slotSeed(slots,-1);std::vector<double> begun(result.size());
        size_t next=0,completed=0;
        auto launch=[&](size_t slot,size_t s){CheckHostMemory();Job& j=result[s];ApplyAutomaticPreparation(j,commands[s]);begun[s]=Seconds();std::string text=exe+"\n";for(const auto& v:commands[s])text+=v+"\n";Atomic(j.folder+"/command.args",text);
                std::vector<char*> argv;argv.push_back(const_cast<char*>(exe.c_str()));for(auto& v:commands[s])argv.push_back(const_cast<char*>(v.c_str()));argv.push_back(nullptr);
                j.pid=fork();Require(j.pid>=0,"cannot fork worker");
                if(j.pid==0){signal(SIGTERM,SIG_DFL);signal(SIGINT,SIG_DFL);int log=open((j.folder+"/stdout.log").c_str(),O_WRONLY|O_CREAT|O_TRUNC,0644);if(log<0)_exit(126);dup2(log,1);dup2(log,2);close(log);
                    ConfigureWorkerEnvironment(workerGpus[slot]);
                    setenv("MBS_GPU_BLOCK",std::to_string(j.block).c_str(),1);
                    if(j.warp=="auto")unsetenv("MBS_GPU_WARP_BEAMS");else setenv("MBS_GPU_WARP_BEAMS",j.warp=="warp"?"1":"0",1);
                    execv(exe.c_str(),argv.data());_exit(127);}
                activeWorkers[slot]=j.pid;slotSeed[slot]=int(s);
                Log("worker_start","{\"folder\":"+Quoted(j.folder)+",\"command_file\":"+Quoted(j.folder+"/command.args")+",\"pid\":"+Number(j.pid)
                    +",\"gpu\":"+Quoted(workerGpus[slot])+WorkerResourceFields(workerGpus[slot])+",\"count\":"+Number(j.count)+",\"offset\":"+Number(j.offset)+",\"seed\":"+Number(j.seed)
                    +",\"depth\":"+Number(j.depth)+",\"paired_depth\":"+Number(j.pairedDepth)+",\"phi\":"+Number(j.phi)+",\"theta_rows\":"+Number(j.inputAngles.size())
                    +",\"block\":"+Number(j.block)+",\"warp\":"+Quoted(j.warp)+",\"pipeline\":"+(j.pipeline?"true":"false")+",\"threads\":"+Number(workerThreads)+",\"chunk\":"+Number(j.dispatchChunk?j.dispatchChunk:workerChunk)+"}");std::string boot=Read("/proc/sys/kernel/random/boot_id");
                Atomic(j.folder+"/worker.pid",std::to_string(j.pid)+" "+ProcessStart(j.pid)+" "+boot);NativeStarted(j,workerGpus[slot]);};
        for(size_t slot=0;slot<slots&&next<todo.size();++slot)launch(slot,todo[next++]);
        while(completed<todo.size()){
                int status=0;pid_t waited;do{waited=waitpid(-1,&status,0);}while(waited<0&&errno==EINTR);
                Require(waited>0,"cannot reap worker");
                size_t slot=0;while(slot<slots&&activeWorkers[slot]!=waited)++slot;Require(slot<slots,"unknown worker PID");
                size_t s=size_t(slotSeed[slot]);Job& j=result[s];activeWorkers[slot]=0;slotSeed[slot]=-1;
                RemovePath(j.folder+"/worker.pid");
                Require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"worker failed; see "+j.folder+"/stdout.log");
                NativeReturned(j);j.pid=-1;j.seconds=Seconds()-begun[s];
                if(next<todo.size())launch(slot,todo[next++]);
                const double commitBegin=Seconds();CompleteNative(j);NativeCommitted(j,Seconds()-commitBegin);++completed;if(onComplete)onComplete(s);
        }
    }
    bool MergeInterpolationWork()const{
#ifdef MBS_GPU_FP32
        // Changing the angular batch changes the order of FP32 atomic Mueller
        // sums. The strict per-scramble gate is not met on every tested batch.
        // Keep the original native grouping; graph reuse and parallel source
        // validation remain enabled and do not alter the arithmetic.
        if(config.useGpu&&!go)return false;
#endif
        return true;
    }
    bool QueueEnabled()const{return (go||angularCache)&&workQueuePolicy!="off"&&(workQueuePolicy=="on"||config.useGpu||gpus.size()>1);}
    struct WorkRequest {int count,offset,depth,pairedDepth;std::vector<double> angles;};
    // A one-round lookahead is a cache opportunity only. Never serialize it
    // as a completed prefix, or let it alter a holdout or a validation pass.
    struct TraceLookahead {
        int round=-1,phi=0,depth=0,count=0;
        std::vector<double> anchors,extra;
        bool Attach(std::vector<WorkRequest>& requests)const{
            for(auto& q:requests){
                if(q.count!=count||q.depth!=depth||q.offset||q.pairedDepth||
                   !std::is_sorted(q.angles.begin(),q.angles.end())||
                   !std::includes(q.angles.begin(),q.angles.end(),anchors.begin(),anchors.end()))continue;
                for(double x:extra)if(std::binary_search(q.angles.begin(),q.angles.end(),x))return false;
                q.angles.insert(q.angles.end(),extra.begin(),extra.end());
                std::inplace_merge(q.angles.begin(),q.angles.end()-extra.size(),q.angles.end());
                return true;
            }
            return false;
        }
    } traceLookahead;
    void AttachLookahead(std::vector<WorkRequest>& requests,const unsigned* population){
        if(traceLookahead.round<0||population!=seeds.data()||executionPhase!="evaluating")return;
        TraceLookahead plan;std::swap(plan,traceLookahead);
        const bool ok=plan.round==executionRound && phi==plan.phi && plan.Attach(requests);
        Log("trace_lookahead","{\"round\":"+Number(executionRound)+",\"depth\":"+Number(plan.depth)
            +",\"count\":"+Number(plan.count)+",\"base_rows\":"+Number(plan.anchors.size())
            +",\"additional_rows\":"+Number(plan.extra.size())+",\"production_prefixes_unchanged\":true"
            +",\"attached\":"+(ok?"true":"false")+"}");
    }
    // Rebuilt from required prefix work after each publication.
    struct PaddingDemand {
        std::map<double,int> counts;
        std::map<int,std::vector<double>> angles;
    };
    bool productivePadding=false;
    std::map<std::pair<int,int>,PaddingDemand> paddingDemand;
    double PrefixPadding(const WorkRequest& request,const std::vector<std::set<double>>& covered,
                         double target,double fallback,const unsigned* seedSet)const{
        if(!productivePadding||(controls&&!sharedMeans)||covered.size()!=8||request.pairedDepth||request.angles.size()!=2||seeds.size()!=8
                ||!std::equal(seeds.begin(),seeds.end(),seedSet))return fallback;
        const auto group=paddingDemand.find({request.depth,phi});
        if(group==paddingDemand.end())return fallback;
        // Preserve an existing exact request on partially completed seed sets.
        for(const auto& rows:covered)if(rows.count(target)||!rows.count(fallback))return fallback;
        const auto at=group->second.counts.find(target);
        if(at==group->second.counts.end())return fallback;
        const auto& candidates=group->second.angles.at(at->second);
        auto right=std::upper_bound(candidates.begin(),candidates.end(),target);
        auto left=std::lower_bound(candidates.begin(),candidates.end(),target);
        while(left!=candidates.begin()||right!=candidates.end()){
            const bool useLeft=left!=candidates.begin()&&(right==candidates.end()
                ||target-*std::prev(left)<=*right-target);
            const double angle=useLeft?*--left:*right++;
            if(std::fabs(angle-target)>1.)break;
            if(std::none_of(covered.begin(),covered.end(),[&](const std::set<double>& rows){return rows.count(angle);}))
                return angle;
        }
        return fallback;
    }
    // A worker evaluates every angle for one scramble. Keep the requested
    // grid intact, but skip scrambles for which every row is already covered.
    static std::vector<unsigned> MissingSeeds(const std::vector<std::set<double>>& covered,
            const unsigned* seeds,const std::vector<double>& angles){
        std::vector<unsigned> result;
        for(size_t i=0;i<covered.size();++i){
            const auto& rows=covered[i];
            if(std::any_of(angles.begin(),angles.end(),[&](double angle){return !rows.count(angle);}))
                result.push_back(seeds[i]);
        }
        return result;
    }
    using AnglePlans=std::map<int,FullAutoAngleReuse::Plan>;
    AnglePlans TraceRowPlans(const std::vector<int>& depths,const std::vector<std::vector<int>>& counts,
                            const unsigned* population,const std::vector<size_t>& ids) const {
        AnglePlans plans;
        if (!QueueEnabled() || !config.useGpu || !nonconvexGeometry || go || !coherent
            || !local || !kernel.pipeline || !incremental || !thetaPhi.empty()
            || depthSharing || (controls&&!sharedMeans) || UsesIntegratedPhi(args)
            || args.IsCatched("rosette_joined") || ids.size()<8 || theta.size()>FullAutoThetaPilotPlan::compactRows
            || executionPhase!="evaluating" || executionRound<=0
            || population!=seeds.data() || seeds.size()!=8 || depths.size()!=counts.size())
            return plans;
        for (size_t l=0;l<depths.size();++l) {
            if (counts[l].size()!=theta.size() ||
                (l+1<depths.size() && counts[l+1].size()!=theta.size())) return {};
            const auto at=traceRowRates.find({depths[l],phi});
            if (at==traceRowRates.end()) continue;
            const size_t width=at->second.width();
            if (width<=2) continue;
            auto& plan=plans[depths[l]];
            plan.width=std::min(size_t(maxTheta),width);
            if(!config.hollowFocus.empty()) {
                // At a short phi rule filling additional active rows avoids
                // re-tracing many intervals. Wide rules are GPU-bound.
                const int cap=phi<=16?181:(phi<=32?64:16);
                plan.width=size_t(std::min(maxTheta,cap));
            }
            // Only the active stencil is eligible. Rows outside it may
            // still be subject to interpolation or an independent audit.
            plan.demand.assign(theta.size(),0);
            // An unpaired correction requests the same depth again as its
            // lower term. Both use the same physical sampling identity.
            for (size_t i:ids) {
                if (i>=theta.size()) return {};
                plan.demand[i]=counts[l][i];
                if (l+1<depths.size())
                    plan.demand[i]=std::max(plan.demand[i],counts[l+1][i]);
            }
        }
        return plans;
    }
    void Prefetch(const std::vector<WorkRequest>& requests,const unsigned* seedSet,size_t angleCap=0,
                  const AnglePlans& plans={}){
        if(!QueueEnabled()||requests.empty())return;
        int maximum=0;for(const auto& request:requests)maximum=std::max(maximum,request.count);
        const int block=incremental?orientationBlock:maximum;
        int nextOffset=0;size_t nextLeaf=0;std::vector<WorkRequest> leaves;
        std::vector<std::vector<double>> angleBatches;size_t nextAngleBatch=0;
        WorkRequest boundedRequest;
        std::vector<std::set<double>> covered;
        auto prepareBatch=[&](){
            const auto& angles=angleBatches[nextAngleBatch++];
            const auto needed=MissingSeeds(covered,seedSet,angles);
            if(needed.empty())return;
            SeedGrids grids;
            if(angles.size()>2&&angles.size()<=128&&
               CanUseSeedGrids(boundedRequest.count,boundedRequest.offset,boundedRequest.depth,
                               boundedRequest.pairedDepth,seedSet))
                grids.Select(covered,seedSet,angles);
            const bool wasCollecting=collecting;collecting=true;
            try{DirectStage(boundedRequest.count,needed.data(),needed.size(),boundedRequest.depth,angles,
                    true,false,boundedRequest.offset,boundedRequest.pairedDepth,&grids);
                for(const auto& part:grids.deferred){
                    DirectStage(boundedRequest.count,part.second.data(),part.second.size(),boundedRequest.depth,
                                part.first,true,false,boundedRequest.offset,boundedRequest.pairedDepth);
                    Log("angular_seed_subset","{\"count\":"+Number(boundedRequest.count)
                        +",\"depth\":"+Number(boundedRequest.depth)+",\"seeds\":"+Number(part.second.size())
                        +",\"packet_rows\":"+Number(angles.size())+",\"missing_rows\":"+Number(part.first.size())
                        +",\"saved_row_seeds\":"+Number(part.second.size()*(angles.size()-part.first.size()))+"}");
                }}
            catch(...){collecting=wasCollecting;throw;}collecting=wasCollecting;
        };
        // Stream at most one lookahead batch (128 descriptors). Its filesystem
        // and sampling-cache work runs after feeding another native GPU job.
        auto prepareOne=[&]()->bool{
            // Emit only one bounded angular packet per lookahead step. A large
            // union must not enqueue all its subdivisions beyond the 128-job
            // descriptor limit.
            if(nextAngleBatch<angleBatches.size()){prepareBatch();return true;}
            if(nextLeaf==leaves.size()){
                if(nextOffset>=maximum)return false;
                std::map<std::string,WorkRequest> merged;
                const int offset=nextOffset;nextOffset+=block;
                for(const auto& request:requests){if(offset>=request.count)continue;const int count=std::min(block,request.count-offset);
                    const std::string key=Number(count)+" "+Number(request.depth)+" "+Number(request.pairedDepth);
                    auto found=merged.find(key);if(found==merged.end())found=merged.emplace(key,WorkRequest{count,offset,request.depth,request.pairedDepth,{}}).first;
                    auto& angles=found->second.angles;angles.insert(angles.end(),request.angles.begin(),request.angles.end());}
                leaves.clear();nextLeaf=0;for(auto& entry:merged)leaves.push_back(std::move(entry.second));
            }
            if(leaves.empty())return true;
            auto& request=leaves[nextLeaf++];auto& x=request.angles;std::sort(x.begin(),x.end());x.erase(std::unique(x.begin(),x.end()),x.end());
            if(x.size()>size_t(maxTheta))return true;
            covered.assign(8,{});
            for(size_t seed=0;seed<8;++seed)for(const auto& item:SamplingCandidates(request.count,seedSet[seed],request.depth,request.offset)){
                const Job& job=*item.second;if(!SameSampling(job,request.count,seedSet[seed],request.depth,request.offset))continue;
                if(request.pairedDepth&&job.pairedDepth!=request.pairedDepth)continue;
                covered[seed].insert(job.inputAngles.begin(),job.inputAngles.end());}
            std::vector<double> missing;for(double angle:x){bool complete=true;for(const auto& rows:covered)complete=complete&&rows.count(angle);if(!complete)missing.push_back(angle);}
            if(!missing.empty()&&!plans.empty()&&!request.pairedDepth&&!angleCap){
                const auto plan=plans.find(request.depth);
                const size_t extra=plan==plans.end()?0:plan->second.extend(theta,request.count,request.offset,covered,missing);
                if(extra)Log("trace_row_reuse","{\"round\":"+Number(executionRound)+",\"depth\":"+Number(request.depth)
                    +",\"count\":"+Number(request.count)+",\"offset\":"+Number(request.offset)
                    +",\"requested_rows\":"+Number(missing.size()-extra)+",\"extra_rows\":"+Number(extra)
                    +",\"requested_prefixes_unchanged\":true}");
            }
            if(missing.size()==1){
                const double target=missing.front(),fallback=x.front()==target?x.back():x.front();
                const double padding=PrefixPadding(request,covered,target,fallback,seedSet);
                if(padding!=fallback)Log("prefix_padding","{\"target\":"+Number(target)+",\"previous_padding\":"+Number(fallback)
                    +",\"theta\":"+Number(padding)+",\"depth\":"+Number(request.depth)+",\"phi\":"+Number(phi)
                    +",\"orientations\":"+Number(request.count)+",\"offset\":"+Number(request.offset)+"}");
                missing.push_back(padding);std::sort(missing.begin(),missing.end());
            }
            if(!missing.empty()){
                boundedRequest=WorkRequest{request.count,request.offset,request.depth,request.pairedDepth,{}};
                angleBatches=FullAutoScheduling::AngleBatches(missing,angleCap);nextAngleBatch=0;
                prepareBatch();
            }
            return true;
        };
        bool more=true;
        try{for(;;){
            while(more&&pendingJobs.size()<=120)more=prepareOne();
            if(pendingJobs.empty())break;
            std::vector<Job> jobs;std::vector<std::vector<std::string>> commands;
            jobs.swap(pendingJobs);commands.swap(pendingCommands);
            std::vector<FullAutoScheduling::NativePacket> packets;
            for(const auto& job:jobs){
                // All jobs in this Prefetch share the physics recipe. A
                // seed/prefix/depth/phi change cannot reuse prepared beams.
                const std::string key=Number(job.seed)+" "+Number(job.offset)+" "+Number(job.count)+" "+Number(job.depth)+" "+Number(job.pairedDepth)+" "+Number(job.phi);
                packets.push_back({key,double(job.count)*job.depth*job.inputAngles.size()});
            }
            const auto todo=FullAutoScheduling::NativePacketOrder(packets);
            const double begin=Seconds();double aheadSeconds=0;size_t pumps=0;
            ExecutePrepared(jobs,commands,todo,[&](size_t){
                if(more&&pendingJobs.size()<=120){const double start=Seconds();more=prepareOne();aheadSeconds+=Seconds()-start;++pumps;}
            });
            double seconds=0;for(const auto& job:jobs)seconds+=job.seconds;
            std::ofstream log;if(!memoryMode)log.open((root+"/work_queue.tsv").c_str(),std::ios::app);
            log<<todo.size()<<'\t'<<WorkerGpus().size()<<'\t'<<Number(Seconds()-begin)<<'\t'<<Number(seconds)<<'\n';
            Log("work_queue_lookahead","{\"completed_jobs\":"+Number(todo.size())+",\"prepared_next_jobs\":"+Number(pendingJobs.size())
                +",\"preparation_pumps\":"+Number(pumps)+",\"lookahead_cpu_seconds\":"+Number(aheadSeconds)+",\"max_pending_jobs\":128}");
        }}catch(...){pendingJobs.clear();pendingCommands.clear();throw;}
    }
    std::string Replay(const Job& job,const std::vector<double>& x){
        std::ostringstream coordinates;for(double v:x)coordinates<<Number(v)<<'\n';const std::string grid=root+"/theta_"+Hash(coordinates.str())+".csv";Atomic(grid,coordinates.str());
        std::vector<std::string> command=base;for(const auto& v:std::vector<std::string>{"--max-reflections",Number(job.depth),"--sobol-seed",Number(job.count),Number(job.seed),"--haar-alpha","--theta-grid-file",grid,"--phi-points",Number(phi),"--threads",Number(workerThreads),"--close"})command.push_back(v);
        if(job.offset){command.push_back("--sobol-offset");command.push_back(Number(job.offset));}if(mirror)command.push_back("--mirror-gamma");
        if(controls){command.push_back("--analytic-mean-threads");command.push_back(Number(analyticMeanThreads));command.push_back("--analytic-facet-average");command.push_back("--analytic-shadow-control");command.push_back(args.IsCatched("analytic_shadow_control")?args.GetStringValue("analytic_shadow_control"):"circular");command.push_back("--analytic-mean-cache");command.push_back(MeanCache("shared"));command.push_back("--analytic-mean-reference-grid");command.push_back(MeanReferenceGrid());const auto wf=WriteWeights(x);if(!wf.empty()){command.push_back("--analytic-control-weights");command.push_back(wf);}}
        if(workerChunk>0){command.push_back("--orientation-chunk");command.push_back(Number(workerChunk));}
        command.push_back("--output");command.push_back(job.folder+"/result");std::ostringstream recipe;recipe<<exe<<'\n';for(const auto& v:command)recipe<<v<<'\n';return recipe.str();
    }
    Job LowerView(const Job& source,int depth,bool materialize=true,const std::vector<std::string>* nativeReplay=nullptr){
        const std::string identity=Hash(signature+(nativeReplay?"\nraw paired cutoff view v1\n":"\npaired view\n")+source.identity+" "+Number(depth));
        // SharedStage registers all available lower views before selecting
        // rows. Do not read matrices for discarded candidates. The selected
        // rows still pass Payload's complete dependency validation.
        const auto resident=cache.find(identity);if(resident!=cache.end())return materialize?Materialize(resident->second):resident->second;
        Job job=source;job.depth=depth;job.pairedDepth=0;job.assembled=true;job.identity=identity;job.folder=root+"/jobs/d"+job.identity;
        job.data=job.folder+"/result/result.dat";job.summary=job.folder+"/result/result_analytic_facets.tsv";job.matrix.clear();job.controls.clear();job.angles.clear();job.seconds=source.seconds*.5;
        if(!Exists(job.folder+"/complete.txt")){DerivedFileBatch outputFiles(job.folder,PrepareDerivedPublication(),false);Directory(job.folder+"/result");const auto name=source.folder+"/result/result_depth"+Number(depth);
            Atomic(job.data,Read(name+".dat"));if(controls)Atomic(job.summary,Read(name+"_analytic_facets.tsv"));if(nativeReplay){
                auto replay=*nativeReplay;
                auto output=std::find(replay.begin(),replay.end(),"--output");
                Require(output!=replay.end()&&++output!=replay.end(),"missing raw lower window output");
                *output=job.folder+"/result";
                std::ostringstream text;text<<exe<<'\n';for(const auto& word:replay)text<<word<<'\n';
                Atomic(job.folder+"/command.args",text.str());
            }else Atomic(job.folder+"/command.args",Replay(job,job.inputAngles));
            Atomic(job.folder+"/stdout.log","Validated paired-depth view; standalone replay recipe.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
            const std::string sources=source.folder+"\t"+FileHash(source.folder+"/complete.txt")+"\n";Atomic(job.folder+"/angular_sources.tsv",sources);
            PublishDerivedComplete(job,job.identity+" "+Number(job.seconds)+" "+FileHash(job.data)+" "+(controls?FileHash(job.summary):"none")+" "+Hash(sources)+"\n",outputFiles);}
        std::set<std::string> visited;ValidateStoredJob(job.folder,visited);job=Load(job);CacheJob(job);return job;
    }
    // All derived angle and prefix summaries use one schema. A native
    // row-bound column survives only if every contributing leg provided it.
    static void WriteControlSummary(Job& j,const std::vector<double>& x,
                                    const std::vector<std::array<double,2>>& coefficients){
        Require(j.controls.size()==x.size() && coefficients.size()==x.size() &&
                (j.rowRefinement.empty()||j.rowRefinement.size()==x.size()),"incomplete derived control summary");
        std::ostringstream f;f<<"theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight";
        if(!j.rowRefinement.empty()){
            j.controlRefinement=*std::max_element(j.rowRefinement.begin(),j.rowRefinement.end());
            f<<"\trow_refinement";
        }
        f<<'\n'<<std::setprecision(17);
        for(size_t r=0;r<x.size();++r){const auto& c=j.controls[r];const auto& b=coefficients[r];f<<x[r];for(double v:c)f<<'\t'<<v;
            f<<'\t'<<c[0]-b[0]*c[3]-b[1]*c[4]<<'\t'<<j.matrix[r][0]<<'\t'<<j.controlRefinement<<'\t'<<j.controlSetup<<'\t'<<b[0]<<'\t'<<b[1];
            if(!j.rowRefinement.empty())f<<'\t'<<j.rowRefinement[r];
            f<<'\n';
        }
        Atomic(j.summary,f.str());
    }
    std::vector<Job> AssemblePairParts(const std::vector<std::vector<Job>>& parts,int n,const std::vector<double>& x,const std::string& tag){
        if(parts.size()==1)return parts[0];
        const size_t ns=parts[0].size();std::vector<Job> result(ns);const auto wf=WriteWeights(x);
        std::vector<std::array<double,2>> coefficients(x.size(),{{1,1}});if(!wf.empty()){std::istringstream input(Read(wf));std::string line;std::getline(input,line);for(auto& b:coefficients){double angle;input>>angle>>b[0]>>b[1];}}
        for(size_t s=0;s<ns;++s){Job job=parts[0][s];job.count=n;job.offset=0;job.pairedDepth=0;job.assembled=true;std::ostringstream dependencies,key;key<<signature<<tag<<n;
            job.matrix.assign(x.size(),Mueller{});job.controls.assign(controls?x.size():0,std::array<double,5>{});job.angles=x;job.seconds=0;
            job.rowRefinement.clear();
            if(controls&&PrismRowControls())job.rowRefinement.assign(x.size(),0.);
            for(const auto& group:parts){const auto& p=group[s];const double fraction=double(p.count)/n;key<<p.identity;dependencies<<p.folder<<'\t'<<FileHash(p.folder+"/complete.txt")<<'\n';job.seconds+=p.seconds;
                job.controlRefinement=std::max(job.controlRefinement,p.controlRefinement);
                for(size_t r=0;r<x.size();++r){
                    for(int j=0;j<16;++j)job.matrix[r][j]+=fraction*p.matrix[r][j];
                    if(controls)for(int j=0;j<5;++j)job.controls[r][j]+=fraction*p.controls[r][j];
                    FullAutoPrismControls::IncludeBound(job.rowRefinement,r,p.rowRefinement,
                                                        p.controls.size(),r,p.controlRefinement);
                }
            }
            job.identity=Hash(key.str());
            const auto existing=cache.find(job.identity);if(existing!=cache.end()){result[s]=Materialize(existing->second);continue;}
            job.folder=root+"/jobs/q"+job.identity;job.data=job.folder+"/result/result.dat";job.summary=job.folder+"/result/result_analytic_facets.tsv";Directory(job.folder+"/result");
            if(!Exists(job.folder+"/complete.txt")){DerivedFileBatch outputFiles(job.folder,PrepareDerivedPublication(),false);WriteMatrix(job.data,x,job.matrix);if(controls)WriteControlSummary(job,x,coefficients);
                Atomic(job.folder+"/command.args",Replay(job,x));Atomic(job.folder+"/stdout.log","Exact paired orientation-prefix assembly.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");Atomic(job.folder+"/angular_sources.tsv",dependencies.str());
                PublishDerivedComplete(job,job.identity+" "+Number(job.seconds)+" "+FileHash(job.data)+" "+(controls?FileHash(job.summary):"none")+" "+Hash(dependencies.str())+"\n",outputFiles);}
            std::set<std::string> visited;ValidateStoredJob(job.folder,visited);job.matrix.clear();job.controls.clear();job.angles.clear();job=Load(job);CacheJob(job);result[s]=job;
        }return result;
    }
    bool CachedPairPrefix(int n,const unsigned* seedSet,size_t ns,int upper,int lower,const std::vector<double>& x,
                          std::pair<std::vector<Job>,std::vector<Job>>& result){
        if(!angularCache||!incremental||n<=orientationBlock||!ns)return false;
        const double started=Seconds();
        const std::string wf=WriteWeights(x),weightHash=Hash(wf.empty()?"":Read(wf));
        std::vector<std::string> upperKeys(ns,signature+"upper paired prefix"+Number(n));
        std::vector<std::string> lowerKeys(ns,signature+"lower paired prefix"+Number(n));
        for(int offset=0;offset<n;offset+=orientationBlock){
            const int count=std::min(orientationBlock,n-offset);
            for(size_t s=0;s<ns;++s){
                std::set<double> covered;const Job* high=nullptr;const Job* low=nullptr;
                for(const auto& entry:SamplingCandidates(count,seedSet[s],upper,offset)){
                    const Job& job=*entry.second;if(!SameSampling(job,count,seedSet[s],upper,offset))continue;
                    if(job.pairedDepth==lower){
                        // A new lower view could change Stage's authoritative
                        // identity. Fall back until all these views exist.
                        if(!cache.count(Hash(signature+"\npaired view\n"+job.identity+" "+Number(lower))))return false;
                        covered.insert(job.inputAngles.begin(),job.inputAngles.end());
                    }
                    if(job.inputAngles==x&&job.weightHash==weightHash)high=&job;
                }
                for(double angle:x)if(!covered.count(angle))return false;
                for(const auto& entry:SamplingCandidates(count,seedSet[s],lower,offset)){
                    const Job& job=*entry.second;
                    if(SameSampling(job,count,seedSet[s],lower,offset)&&job.inputAngles==x&&job.weightHash==weightHash)low=&job;
                }
                // Same identity order and last-exact selection as Stage.
                // No shortcut for partial angular assemblies.
                if(!high||!low)return false;
                upperKeys[s]+=high->identity;lowerKeys[s]+=low->identity;
            }
        }
        std::vector<const Job*> high(ns),low(ns),roots;
        for(size_t s=0;s<ns;++s){
            auto a=cache.find(Hash(upperKeys[s])),b=cache.find(Hash(lowerKeys[s]));
            if(a==cache.end()||b==cache.end())return false;
            high[s]=&a->second;low[s]=&b->second;
            if(high[s]->inputAngles!=x||low[s]->inputAngles!=x)return false;
            roots.push_back(high[s]);roots.push_back(low[s]);
        }
        Require(FileHash(exe)==binaryHash,"binary changed during run");
        ValidationBatch validation("cached paired prefix");
        // Validate the stored prefix AND its entire selected source graph.
        // Reusing a persisted result preserves its original summation order.
        PrevalidateCachedJobs(roots,n,"cached paired prefix");
        for(size_t s=0;s<ns;++s){result.first.push_back(Materialize(*high[s]));result.second.push_back(Materialize(*low[s]));}
        Log("paired_prefix_reuse","{\"count_per_seed\":"+Number(n)+",\"seeds\":"+Number(ns)+",\"theta_rows\":"+Number(x.size())
            +",\"blocks_per_seed\":"+Number((n-1)/orientationBlock+1)+",\"seconds\":"+Number(Seconds()-started)
            +",\"source_identity_order_preserved\":true,\"dependency_validation_preserved\":true}");
        return true;
    }
    std::pair<std::vector<Job>,std::vector<Job>> SharedStage(int n,const unsigned* seedSet,size_t ns,int upper,int lower,const std::vector<double>& x){
        std::pair<std::vector<Job>,std::vector<Job>> saved;if(CachedPairPrefix(n,seedSet,ns,upper,lower,x,saved))return saved;
        std::vector<std::vector<Job>> uppers,lowers;const int block=incremental?orientationBlock:n;
        for(int offset=0;offset<n;offset+=block){const int count=std::min(block,n-offset);std::vector<std::set<double>> covered(ns);std::vector<const Job*> candidates;
            for(size_t s=0;s<ns;++s)for(const auto& entry:SamplingCandidates(count,seedSet[s],upper,offset)){
                const auto& job=*entry.second;if(job.pairedDepth!=lower||!SameSampling(job,count,seedSet[s],upper,offset))continue;
                candidates.push_back(&job);covered[s].insert(job.inputAngles.begin(),job.inputAngles.end());}
            for(const auto* job:candidates)LowerView(*job,lower,false);
            std::vector<double> missing;for(double angle:x){bool complete=true;for(const auto& rows:covered)complete=complete&&rows.count(angle);if(!complete)missing.push_back(angle);}
            if(missing.size()==1){missing.push_back(x.front()==missing.front()?x.back():x.front());std::sort(missing.begin(),missing.end());}
            if(!missing.empty()){
                const auto needed=MissingSeeds(covered,seedSet,missing);
                auto fresh=DirectStage(count,needed.data(),needed.size(),upper,missing,true,false,offset,lower);
                for(const auto& job:fresh)LowerView(job,lower,false);
            }
            auto jobs=Stage(count,seedSet,ns,upper,x,true,false,offset);auto views=Stage(count,seedSet,ns,lower,x,true,false,offset);
            for(auto& job:jobs){job.seconds*=.5;}
            uppers.push_back(jobs);lowers.push_back(views);}
        return {AssemblePairParts(uppers,n,x,"upper paired prefix"),AssemblePairParts(lowers,n,x,"lower paired prefix")};
    }
    void VerifyDepthSharing(const std::vector<double>& x){
        if(!depthSharing||depthVerified||target<=1)return;
        const unsigned seeds[2]={7001,7013};const int lower=std::max(1,target-2),n=std::min(pilot,64);double maximum=0,ratioError=0;
#ifdef MBS_GPU_FP32
        // Shared lower-depth reductions may reorder FP32 sums. Match the
        // short-packet allowance, still below a quarter of execution reserve.
        const double tolerance=std::min(1e-6,eps/4096);
#else
        const double tolerance=std::min(1e-7,eps/1024);
#endif
        try{auto paired=DirectStage(n,seeds,2,target,x,true,false,0,lower);
            for(int depth:{target,lower}){auto standalone=DirectStage(n,seeds,2,depth,x);
                for(size_t s=0;s<2;++s){const Job view=depth==target?paired[s]:LowerView(paired[s],lower);
                    const Matrix a=Data({view})[0],b=Data({standalone[s]})[0];Matrix reference=b;
                    if(controls)for(size_t r=0;r<reference.size();++r)reference[r][0]=standalone[s].controls[r][0];
                    maximum=std::max(maximum,Difference(a,b,reference));
                    for(size_t r=0;r<a.size();++r){if(!(a[r][0]>0&&b[r][0]>0)){ratioError=1e100;continue;}
                        for(int k=1;k<16;++k){const double ar=a[r][k]/a[r][0],br=b[r][k]/b[r][0];
                            ratioError=std::max(ratioError,std::fabs(ar-br)/std::max(1.,std::max(std::fabs(ar),std::fabs(br))));}}
                }}depthSharing=std::max(maximum,ratioError)<=tolerance;
        }catch(const std::exception& error){
            const std::string message=error.what();const size_t pos=message.find("see ");
            std::string log=message;
            // A worker can exit before returning its diagnostic stream. Do not
            // replace that failure with a secondary missing/unreadable log error.
            if(pos!=std::string::npos){try{log=Read(message.substr(pos+4));}catch(...){}}
            if(log.find("paired-depth cache unsupported")==std::string::npos)throw;
            depthSharing=false;
        }
        depthVerified=true;Record(root+"/depth_sharing_verification.json","{\"enabled\":"+std::string(depthSharing?"true":"false")+",\"max_all16_difference_scaled_M11\":"+Number(maximum)
            +",\"max_ratio_difference\":"+Number(ratioError)+",\"numerical_tolerance\":"+Number(tolerance)+",\"probe_count\":"+Number(n)+",\"probe_seeds\":2,\"coherent\":"+(coherent?"true":"false")
            +",\"scope\":\"both depth matrices versus independent traces on identical orientations; unsupported shapes use independent traces\"}");
    }
    #include "FullAutoPrefixCache.inc"
    #include "FullAutoPrefixBatch.inc"
    int SourceValidationThreads()const{
        cpu_set_t allowed;CPU_ZERO(&allowed);const int available=sched_getaffinity(0,sizeof(allowed),&allowed)==0?std::max(1,CPU_COUNT(&allowed)):1;
        const int assigned=dispatchThreads>0?dispatchThreads:(args.IsCatched("threads")?workerThreads:available);
#ifdef _OPENMP
        return std::max(1,std::min(4,std::min(available,assigned)));
#else
        (void)assigned;return 1;
#endif
    }
    void PrevalidateCachedJobs(const std::vector<const Job*>& jobs,int count,const char* kind){
        if(jobs.size()<2)return;
        // A small orientation count does not imply a cheap source graph:
        // angular views can depend on many earlier grids at the SAME count.
        // Retain the cheap-native cutoff, but verify compound roots in parallel.
        const bool compound=std::any_of(jobs.begin(),jobs.end(),[](const Job* job){return job&&job->assembled;});
        if(count/orientationBlock<32&&!compound)return;
        const int threads=SourceValidationThreads();
        if(threads==1)return;
        std::vector<std::string> roots;for(const auto* j:jobs)if(j&&!payloads.Peek(j->identity)&&Exists(j->folder+"/complete.txt"))roots.push_back(j->folder);
        if(roots.size()<2)return;
        CheckHostMemory();const double started=Seconds();
        Log("parallel_source_validation_start","{\"kind\":"+Quoted(kind)+",\"roots\":"+Number(roots.size())+",\"threads\":"+Number(std::min(threads,int(roots.size())))+",\"count_per_seed\":"+Number(count)+",\"compound_roots\":"+(compound?"true":"false")+"}");
        const auto validation=ValidateStoredRoots(roots,threads,[&](const RootValidationStats& plan){
            Log("parallel_source_validation_plan","{\"kind\":"+Quoted(kind)+",\"roots_total\":"+Number(plan.roots)
                +",\"maximal_first\":"+Number(plan.firstRoots)+",\"covered_second\":"+Number(plan.secondRoots)
                +",\"ordered\":"+(plan.ordered?"true":"false")+",\"reason\":"+Quoted(plan.reason)
                +",\"incomplete_plan\":"+(plan.incompletePlan?"true":"false")+",\"bounded_waves\":"+(plan.boundedWaves?"true":"false")
                +",\"planning_seconds\":"+Number(plan.planningSeconds)+",\"planning_manifest_bytes\":"+Number(plan.manifestBytes)
                +",\"root_edges\":"+Number(plan.edges)+",\"max_roots_per_wave\":"+Number(plan.waveWidth)
                +",\"planned_waves\":"+Number(plan.plannedWaves)+",\"temporary_graph_memo_limit_bytes\":67108864}");
        },[&](const RootValidationStats& progress){
            Log("parallel_source_validation_progress","{\"kind\":"+Quoted(kind)+",\"validated_roots\":"+Number(progress.validatedRoots)
                +",\"roots_total\":"+Number(progress.roots)+",\"completed_waves\":"+Number(progress.completedWaves)
                +",\"planned_waves\":"+Number(progress.plannedWaves)+",\"checked_nodes\":"+Number(progress.checked)
                +",\"reused_compound_graphs\":"+Number(progress.reused)+",\"seconds\":"+Number(progress.seconds)
                +",\"parent_memo_published\":false,\"accuracy_recomputed\":false}");
        });
        Log("parallel_source_validation","{\"kind\":"+Quoted(kind)+",\"roots\":"+Number(roots.size())+",\"threads\":"+Number(std::min(threads,int(roots.size())))
            +",\"seconds\":"+Number(Seconds()-started)+",\"maximal_first\":"+Number(validation.firstRoots)+",\"covered_second\":"+Number(validation.secondRoots)
            +",\"checked_nodes\":"+Number(validation.checked)+",\"reused_compound_graphs\":"+Number(validation.reused)
            +",\"planning_seconds\":"+Number(validation.planningSeconds)+",\"first_phase_seconds\":"+Number(validation.firstSeconds)
            +",\"second_phase_seconds\":"+Number(validation.secondSeconds)
            +",\"validated_roots\":"+Number(validation.validatedRoots)+",\"completed_waves\":"+Number(validation.completedWaves)
            +",\"temporary_graph_memo_limit_bytes\":67108864,\"thread_hash_cache_limit_bytes\":33554432,\"all_selected_source_checks_preserved\":true}");
    }
    std::vector<Job> PrefixStage(int n,unsigned const* seedSet,size_t ns,int depth,const std::vector<double>& x,bool weighted=true,bool paired=false){
        bool production=weighted&&!paired;
        if(!incremental||!production||n<=orientationBlock)return DirectStage(n,seedSet,ns,depth,x,weighted,paired);
        Require(FileHash(exe)==binaryHash,"binary changed during run");
        const std::string wf=WriteWeights(x),weightHash=Hash(wf.empty()?"":Read(wf));
        std::ostringstream coordinates;for(double q:x)coordinates<<Number(q)<<'\n';
        const std::string gridHash=Hash(coordinates.str()),grid=root+"/theta_"+gridHash+".csv";Atomic(grid,coordinates.str());
        ValidationBatch prefixValidation("one prefix assembly");
        std::vector<Job> result(ns);std::vector<bool> completed(ns,false);bool ready=true;
        for(size_t s=0;s<ns;++s){Job j;SetSampling(j,n,seedSet[s],depth,x,false);j.assembled=true;j.weightHash=weightHash;
            j.identity=Hash(signature+ExecutionHash()+"\norientation prefix v1\n"+Number(n)+" "+Number(seedSet[s])+" "+Number(depth)+" "+Number(phi)+" "+Number(kernel.block)+" "+Number(kernel.pipeline)+" "+kernel.warp+" "+Number(mirror)+" "+Number(controls)+"\n"+gridHash+"\n"+weightHash);
            j.folder=root+"/jobs/p"+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";
            result[s]=std::move(j);
        }
        std::vector<const Job*> candidates;for(const auto& job:result)candidates.push_back(&job);
        PrevalidateCachedJobs(candidates,n,"prefix");
        for(size_t s=0;s<ns;++s){Job j=result[s];
            if(cache.count(j.identity)){j=Materialize(cache.at(j.identity));completed[s]=true;}
            else if(Exists(j.folder+"/complete.txt")){std::set<std::string> visited;ValidateStoredJob(j.folder,visited);
                std::istringstream meta(Read(j.folder+"/complete.txt"));std::string id;meta>>id>>j.seconds;Require(id==j.identity,"prefix cache identity changed");j=Load(j);CacheJob(j);completed[s]=true;
            }else{ready=false;j.matrix.assign(x.size(),Mueller{});if(controls)j.controls.assign(x.size(),std::array<double,5>{{0,0,0,0,0}});}
            result[s]=j;
        }
        if(ready)return result;
        // Every part is a mean over its own exact contiguous Sobol window.
        // Combining by part_count/total_count preserves the full estimator,
        // including its analytic corrections and every Mueller entry.
        for(auto& j:result){j.matrix.assign(x.size(),Mueller{});if(controls)j.controls.assign(x.size(),std::array<double,5>{{0,0,0,0,0}});j.seconds=0;}
        if(controls&&PrismRowControls())for(auto& j:result)j.rowRefinement.assign(x.size(),0.);
        std::vector<std::ostringstream> sources(ns);std::set<std::string> verified;
        std::vector<std::array<double,2>> coefficients(x.size(),{{1.,1.}});
        if(!wf.empty()){std::istringstream f(Read(wf));std::string header;std::getline(f,header);for(auto& b:coefficients){double theta;Require(bool(f>>theta>>b[0]>>b[1]),"incomplete prefix weights");}}
        const double assemblyStarted=Seconds();double progressAt=-1;size_t cachedBlocks=0;
        const auto sourceLinksBefore=sharedSourceLinks,sourceBytesBefore=sharedSourceBytes,journalFlushesBefore=indexJournalFlushes;
        auto prepared=TakePreparedPrefix(n,seedSet,ns,depth,x);
        if(prepared){cachedBlocks=prepared->blocks;for(size_t s=0;s<ns;++s){
            auto& j=result[s];auto& p=prepared->values[s];j.matrix=std::move(p.matrix);j.controls=std::move(p.controls);
            j.rowRefinement=std::move(p.rowRefinement);
            j.seconds=p.seconds;j.controlRefinement=p.controlRefinement;j.controlSetup=p.controlSetup;
        }savedOrientationBlocks+=ns*cachedBlocks;
            Record(root+"/orientation_progress.json","{\"completed_prefix\":"+Number(n)+",\"requested_prefix\":"+Number(n)+",\"depth\":"+Number(depth)
                +",\"seeds\":"+Number(ns)+",\"theta_rows\":"+Number(x.size())+",\"phase\":\"prefix_assembly_batch\",\"native_work\":0}\n");
        }
        else for(int start=0;start<n;start+=orientationBlock){const int count=std::min(orientationBlock,n-start);
            const bool cached=AccumulateCachedPrefixBlock(count,start,n,seedSet,ns,depth,x,weightHash,coefficients,result,sources,verified);
            if(cached)++cachedBlocks;
            else{auto parts=Stage(count,seedSet,ns,depth,x,true,false,start);const double fraction=double(count)/n;
            for(size_t s=0;s<ns;++s){Job& j=result[s];const Job& p=parts[s];
                for(size_t r=0;r<x.size();++r){for(int k=0;k<16;++k)j.matrix[r][k]+=fraction*p.matrix[r][k];
                    FullAutoPrismControls::IncludeBound(j.rowRefinement,r,p.rowRefinement,
                                                        p.controls.size(),r,p.controlRefinement);
                    if(controls)for(int k=0;k<5;++k)j.controls[r][k]+=fraction*p.controls[r][k];}
                j.seconds+=p.seconds;j.controlRefinement=std::max(j.controlRefinement,p.controlRefinement);j.controlSetup+=p.controlSetup;
                sources[s]<<p.folder<<'\t'<<FileHash(p.folder+"/complete.txt")<<'\n';
            }}
            savedOrientationBlocks+=ns;
            // Native completion markers remain durable for every block. This
            // UI snapshot can be reconstructed and must not fsync each cache hit.
            const double now=Seconds();if(progressAt<0||now-progressAt>=2||start+count==n){
                Record(root+"/orientation_progress.json","{\"completed_prefix\":"+Number(start+count)+",\"requested_prefix\":"+Number(n)+",\"depth\":"+Number(depth)+",\"seeds\":"+Number(ns)+",\"block_size\":"+Number(orientationBlock)+",\"theta_rows\":"+Number(x.size())+",\"theta_grid_fnv1a64\":"+Quoted(gridHash)+",\"phase\":\"prefix_assembly\",\"scope\":\"verified saved blocks, per seed; intermediate status throttled to two seconds\"}\n");progressAt=now;}
        }
        IndexAppendBatch indexWrites(*this);
        for(size_t s=0;s<ns;++s){Job& j=result[s];
            // A partial eight-seed prefix must never rewrite already complete
            // source payloads, especially when they belong to a frozen parent.
            if(completed[s]){j=Materialize(cache.at(j.identity));continue;}
            DerivedFileBatch outputFiles(j.folder,PrepareDerivedPublication());
            Directory(j.folder+"/result");WriteMatrix(j.data,x,j.matrix);
            if(controls)WriteControlSummary(j,x,coefficients);
            std::vector<std::string> command=base;
            for(const auto& v:std::vector<std::string>{"--max-reflections",std::to_string(depth),"--sobol-seed",std::to_string(n),std::to_string(seedSet[s]),"--haar-alpha","--theta-grid-file",grid,"--phi-points",std::to_string(phi),"--threads",std::to_string(workerThreads),"--close"})command.push_back(v);
            if(mirror)command.push_back("--mirror-gamma");
            if(workerChunk>0){command.push_back("--orientation-chunk");command.push_back(Number(workerChunk));}
            if(kernel.pipeline)command.push_back("--orientation-pipeline");
            if(controls){command.push_back("--analytic-mean-threads");command.push_back(Number(analyticMeanThreads));command.push_back("--analytic-facet-average");command.push_back("--analytic-shadow-control");command.push_back(args.IsCatched("analytic_shadow_control")?args.GetStringValue("analytic_shadow_control"):"circular");command.push_back("--analytic-mean-cache");command.push_back(MeanCache("shared"));command.push_back("--analytic-mean-reference-grid");command.push_back(MeanReferenceGrid());}
            if(!wf.empty()){command.push_back("--analytic-control-weights");command.push_back(wf);}command.push_back("--output");command.push_back(j.folder+"/result");
            std::string recipe=exe+"\n";for(const auto& v:command)recipe+=v+"\n";Atomic(j.folder+"/command.args",recipe);
            Atomic(j.folder+"/stdout.log","Controller exact orientation-prefix assembly. command.args is a full-prefix replay recipe.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
            std::string provenance;
            if(prepared){std::ostringstream text;
                for(const auto& source:prepared->references[s])
                text<<source.first->folder<<'\t'<<std::hex<<source.second<<std::dec<<'\n';
                provenance=text.str();std::vector<PrefixSource>().swap(prepared->references[s]);
            }else provenance=sources[s].str();
            WriteSharedSources(j.folder+"/angular_sources.tsv",provenance);
            Atomic(j.folder+"/orientation_reuse.json","{\"kind\":\"exact_sobol_prefix\",\"count\":"+Number(n)+",\"block\":"+Number(orientationBlock)+",\"seconds_scope\":\"represented full native work, including reused blocks\"}\n");
            PublishDerivedComplete(j,j.identity+" "+Number(j.seconds)+" "+FileHash(j.data)+" "+(controls?FileHash(j.summary):"none")+" "+Hash(provenance)+"\n",outputFiles);
            j.matrix.clear();j.controls.clear();j.angles.clear();j=Load(j);CacheJob(j);
        }
        indexWrites.Commit();
        Log("prefix_assembly_profile","{\"count\":"+Number(n)+",\"depth\":"+Number(depth)+",\"theta_rows\":"+Number(x.size())+",\"seeds\":"+Number(ns)+",\"cached_blocks_without_intermediate_views\":"+Number(cachedBlocks)+",\"elapsed_seconds\":"+Number(Seconds()-assemblyStarted)
            +",\"shared_source_links\":"+Number(sharedSourceLinks-sourceLinksBefore)+",\"shared_source_linked_bytes\":"+Number(sharedSourceBytes-sourceBytesBefore)
            +",\"index_journal_flushes\":"+Number(indexJournalFlushes-journalFlushesBefore)+",\"native_block_checkpoints_unchanged\":true}");
        return result;
    }
    double ForecastFullGridCost(int n,unsigned seed,int depth,size_t points,double setup,double conservative)const{
        double sx=0,sy=0,sxx=0,sxy=0;size_t count=0;
        for(const auto& entry:SamplingCandidates(n,seed,depth)){const Job& j=*entry.second;
            if(j.assembled||!SameSampling(j,n,seed,depth))continue;
            const double x=j.inputAngles.size(),y=std::max(1e-9,j.seconds-j.controlSetup);
            sx+=x;sy+=y;sxx+=x*x;sxy+=x*y;++count;
        }
        const double denominator=count*sxx-sx*sx;
        if(count<2||denominator<=0)return conservative;
        const double slope=std::max(0.,(count*sxy-sx*sy)/denominator);
        const double intercept=std::max(0.,(sy-slope*sx)/count);
        return std::max(1e-9,std::min(conservative,setup+intercept+slope*points));
    }
    std::vector<Job> Stage(int n,unsigned const* seedSet,size_t ns,int depth,const std::vector<double>& x,bool weighted=true,bool pairedMirror=false,int offset=0){
        if(!angularCache||pairedMirror)return offset?DirectStage(n,seedSet,ns,depth,x,weighted,pairedMirror,offset):PrefixStage(n,seedSet,ns,depth,x,weighted,pairedMirror);
        ValidationBatch angularValidation("one angular assembly");
        Require(x.size()<=size_t(maxTheta),"explicit theta evaluation limit exceeded");Require(FileHash(exe)==binaryHash,"binary changed during run");
        const std::string wf=weighted?WriteWeights(x):"",weightHash=Hash(wf.empty()?"":Read(wf));
        typedef std::pair<const Job*,size_t> SourceRow;std::vector<std::map<double,SourceRow>> rows(ns);
        std::vector<const Job*> exactSources(ns,nullptr);
        bool anySeedHasRows=false,exact=true;
        for(size_t s=0;s<ns;++s){bool exactSeed=false;
            for(const auto& cached:SamplingCandidates(n,seedSet[s],depth,offset)){const Job& j=*cached.second;if(!SameSampling(j,n,seedSet[s],depth,offset))continue;
                if(j.inputAngles==x&&j.weightHash==weightHash){exactSeed=true;exactSources[s]=&j;}
                MatchingAngularRows(j.inputAngles,x,[&](size_t r){rows[s].insert({j.inputAngles[r],{&j,r}});});
            }
            exact=exact&&exactSeed;anySeedHasRows=anySeedHasRows||!rows[s].empty();
        }
        // Keep all eight GPU workers available when a complete new sample
        // budget is needed. Only the theta-refinement path assembles rows.
        if(exact){
            // The last exact identity is authoritative only when all seeds
            // have an exact match. Do not load discarded candidates while
            // scanning: partial stages select their first matching row below.
            PrevalidateCachedJobs(exactSources,n,"exact angular stage");
            std::vector<Job> exactJobs;for(const auto* source:exactSources)exactJobs.push_back(Materialize(*source));return exactJobs;
        }
        if(!anySeedHasRows)return offset?DirectStage(n,seedSet,ns,depth,x,weighted,pairedMirror,offset):PrefixStage(n,seedSet,ns,depth,x,weighted,pairedMirror);
        std::ostringstream coordinates;for(double q:x)coordinates<<Number(q)<<'\n';const std::string gridHash=Hash(coordinates.str());
        const std::string grid=root+"/theta_"+gridHash+".csv";Atomic(grid,coordinates.str());
        std::vector<Job> result(ns);bool allCached=true;
        for(size_t s=0;s<ns;++s){Job j;SetSampling(j,n,seedSet[s],depth,x,false);j.offset=offset;j.weightHash=weightHash;j.assembled=true;
            j.identity=Hash(signature+ExecutionHash()+"\nangular assembly v2\n"+Number(offset)+" "+Number(n)+" "+Number(seedSet[s])+" "+Number(depth)+" "+Number(phi)+" "+Number(kernel.block)+" "+Number(kernel.pipeline)+" "+kernel.warp+" "+Number(mirror)+" "+Number(controls)+" "+Number(sharedMeans)+"\n"+gridHash+"\n"+weightHash);
            j.folder=root+"/jobs/a"+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";Directory(j.folder);
            result[s]=std::move(j);
        }
        std::vector<const Job*> candidates;for(const auto& job:result)candidates.push_back(&job);
        PrevalidateCachedJobs(candidates,n,"assembled angular stage");
        for(size_t s=0;s<ns;++s){Job j=result[s];
            if(cache.count(j.identity)){result[s]=Materialize(cache.at(j.identity));continue;}
            if(Exists(j.folder+"/complete.txt")){
                std::set<std::string> visited;ValidateStoredJob(j.folder,visited);
                std::istringstream meta(Read(j.folder+"/complete.txt"));std::string id;meta>>id>>j.seconds;Require(id==j.identity,"angular cache identity changed");
                j=Load(j);Require(j.matrix.size()==x.size(),"wrong assembled theta count");CacheJob(j);result[s]=j;
            }else{allCached=false;result[s]=j;}
        }
        if(allCached)return result;
        std::vector<double> missing;
        for(double q:x){bool found=true;for(const auto& r:rows)found=found&&r.count(q);if(!found)missing.push_back(q);}
        // Native theta files need two endpoints. A single missing point uses
        // one existing row as an anchor; its cached estimate remains valid.
        if(missing.size()==1){for(double q:x)if(q!=missing[0]){missing.push_back(q);break;}std::sort(missing.begin(),missing.end());}
        std::vector<Job> fresh(ns);
        if(!missing.empty()){
            std::vector<unsigned> neededSeeds;
            std::vector<size_t> positions;
            for(size_t s=0;s<ns;++s){
                if(rows[s].size()==x.size())continue;
                neededSeeds.push_back(seedSet[s]);
                positions.push_back(s);
            }
            auto jobs=offset?DirectStage(n,neededSeeds.data(),neededSeeds.size(),depth,missing,weighted,false,offset)
                            :PrefixStage(n,neededSeeds.data(),neededSeeds.size(),depth,missing,weighted);
            for(size_t i=0;i<positions.size();++i)fresh[positions[i]]=std::move(jobs[i]);
            if(positions.size()<ns)Log("angular_seed_reuse","{\"fully_covered_seeds\":"+Number(ns-positions.size())
                +",\"missing_seeds\":"+Number(positions.size())+",\"theta_rows\":"+Number(x.size())+"}");
        }
        Job means;if(controls&&!sharedMeans){unsigned seed=5003;means=DirectStage(1,&seed,1,1,x,false)[0];}
        std::vector<std::array<double,2>> coefficients(x.size(),{{1.,1.}});
        if(!wf.empty()){std::istringstream file(Read(wf));std::string header;std::getline(file,header);
            for(size_t r=0;r<x.size();++r){double angle;Require(bool(file>>angle>>coefficients[r][0]>>coefficients[r][1]),"invalid assembled control weights");}}
        // A new angular view has no completed root to prevalidate above.
        // Verify its selected existing sources together before Payload loads
        // them one by one. Selection and matrix accumulation stay unchanged.
        std::map<std::string,const Job*> partialSources;
        for(size_t s=0;s<ns;++s)if(!cache.count(result[s].identity))
            for(const auto& row:rows[s])partialSources.emplace(row.second.first->identity,row.second.first);
        std::vector<const Job*> partialRoots;for(const auto& entry:partialSources)partialRoots.push_back(entry.second);
        PrevalidateCachedJobs(partialRoots,n,"partial angular source rows");
        IndexAppendBatch indexWrites(*this);
        for(size_t s=0;s<ns;++s){Job& j=result[s];if(cache.count(j.identity))continue;
            const double assemblyStarted=Seconds();
            std::set<std::string> sources;size_t reused=0;
            j.angles=x;j.matrix.resize(x.size());if(controls)j.controls.resize(x.size());
            if((productivePadding||PrismRowControls())&&sharedMeans&&controls)j.rowRefinement.resize(x.size());
            for(size_t r=0;r<x.size();++r){const Job* source;size_t index;auto existing=rows[s].find(x[r]);
                if(existing!=rows[s].end()){source=existing->second.first;index=existing->second.second;++reused;}
                else{source=&fresh[s];index=std::lower_bound(missing.begin(),missing.end(),x[r])-missing.begin();}
                const auto sourceData=Payload(*source);
                sources.insert(source->folder);j.matrix[r]=sourceData->matrix.at(index);
                if(controls){j.controls[r]=sourceData->controls.at(index);
                    if(!sharedMeans){j.controls[r][1]=means.controls[r][1];j.controls[r][2]=means.controls[r][2];}
                    else{
                        j.controlRefinement=std::max(j.controlRefinement,sourceData->controlRefinement);
                        j.controlSetup=sourceData->controlSetup;
                        if(!j.rowRefinement.empty()){
                            if(sourceData->rowRefinement.empty())j.rowRefinement.clear();
                            else j.rowRefinement[r]=sourceData->rowRefinement.at(index);
                        }
                    }
                    const auto& c=j.controls[r];const auto& b=coefficients[r];j.matrix[r][0]=c[0]+b[0]*(c[1]-c[3])+b[1]*(c[2]-c[4]);}
            }
            if(!j.rowRefinement.empty())j.controlRefinement=*std::max_element(j.rowRefinement.begin(),j.rowRefinement.end());
            if(controls&&!sharedMeans){sources.insert(means.folder);j.controlRefinement=means.controlRefinement;j.controlSetup=means.controlSetup;}
            std::set<std::string> visited;std::ostringstream dependencies;
            for(const std::string& source:sources){ValidateStoredJob(source,visited);dependencies<<source<<'\t'<<FileHash(source+"/complete.txt")<<'\n';
                const auto cached=folderIndex.find(source);if(cached!=folderIndex.end())j.seconds+=cached->second->seconds;}
            Require(j.seconds>0,"missing angular source cost");const double representedSeconds=j.seconds;
            DerivedFileBatch outputFiles(j.folder,PrepareDerivedPublication());
            j.seconds=ForecastFullGridCost(n,seedSet[s],depth,x.size(),j.controlSetup,j.seconds);Directory(j.folder+"/result");WriteMatrix(j.data,x,j.matrix);
            if(controls)WriteControlSummary(j,x,coefficients);
            std::vector<std::string> command=base;
            for(const std::string& v:std::vector<std::string>{"--max-reflections",std::to_string(depth),"--sobol-seed",std::to_string(n),std::to_string(seedSet[s]),"--haar-alpha","--theta-grid-file",grid,"--phi-points",std::to_string(phi),"--threads",std::to_string(workerThreads),"--close"})command.push_back(v);
            if(mirror)command.push_back("--mirror-gamma");
            if(offset){command.push_back("--sobol-offset");command.push_back(std::to_string(offset));}
            if(workerChunk>0){command.push_back("--orientation-chunk");command.push_back(Number(workerChunk));}
            if(kernel.pipeline)command.push_back("--orientation-pipeline");
            if(controls){command.push_back("--analytic-mean-threads");command.push_back(Number(analyticMeanThreads));command.push_back("--analytic-facet-average");command.push_back("--analytic-shadow-control");command.push_back(args.IsCatched("analytic_shadow_control")?args.GetStringValue("analytic_shadow_control"):"circular");command.push_back("--analytic-mean-cache");command.push_back(MeanCache(gridHash));if(sharedMeans){command.push_back("--analytic-mean-reference-grid");command.push_back(MeanReferenceGrid());}}
            if(!wf.empty()){command.push_back("--analytic-control-weights");command.push_back(wf);}command.push_back("--output");command.push_back(j.folder+"/result");
            std::string recipe=exe+"\n";for(const auto& v:command)recipe+=v+"\n";Atomic(j.folder+"/command.args",recipe);
            Atomic(j.folder+"/stdout.log","Controller angular assembly; command.args is a reproducible full-grid recipe, not a launched worker.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
            WriteSharedSources(j.folder+"/angular_sources.tsv",dependencies.str());
            j.assemblySeconds=Seconds()-assemblyStarted;
            std::ostringstream provenance;provenance<<"{\"controller_assembly_seconds\":"<<Number(j.assemblySeconds)<<",\"kind\":\"angular_assembly\",\"requested_rows\":"<<x.size()<<",\"reused_rows\":"<<reused<<",\"new_worker_rows\":"<<missing.size()<<",\"cost_scope\":\"full-grid forecast from matching native jobs; not assembly wall time\",\"represented_native_seconds\":"<<Number(representedSeconds)<<",\"forecast_full_grid_seconds\":"<<Number(j.seconds)<<",\"M11_rebased_to_authoritative_full_grid_means\":"<<(controls?"true":"false")<<"}\n";
            Atomic(j.folder+"/angular_reuse.json",provenance.str());
            PublishDerivedComplete(j,j.identity+" "+Number(j.seconds)+" "+FileHash(j.data)+" "+(controls?FileHash(j.summary):"none")+" "+Hash(dependencies.str())+"\n",outputFiles);
            j.matrix.clear();j.controls.clear();j.angles.clear();j=Load(j);CacheJob(j);++assembledJobs;reusedRows+=reused;newRows+=missing.size();
            std::cout<<"fullauto angular cache: seed="<<seedSet[s]<<" N="<<n<<" depth="<<depth<<" reused="<<reused<<" new="<<missing.size()<<std::endl;
        }
        indexWrites.Commit();
        return result;
    }
    bool DisableUnsupportedControls(const std::exception& error){
        if(!controls||controlPolicy!="auto")return false;
        const std::string message=error.what();size_t start=message.find("see ");
        const std::string log=start==std::string::npos?message:Read(message.substr(start+4));
        if(log.find("analytic facet kernel exceeds radial-table budget")==std::string::npos
           &&log.find("analytic facet mean did not converge")==std::string::npos
           &&log.find("analytic facet mean is nonfinite or negative")==std::string::npos
           &&log.find("mean M11 must be positive")==std::string::npos
           &&log.find("analytic mean numerical budget")==std::string::npos
           &&log.find("analytic combined radial kernel exceeds memory budget")==std::string::npos)return false;
        const bool previousMirror=mirror;
        controls=false;sharedMeans=false;weights.clear();polarWeights.clear();SetMirror(false);verifiedMirrorGrids.clear();
        Record(root+"/analytic_control_fallback.json","{\"enabled\":false,\"reason\":\"analytic mean budget/convergence limit; full sampled PO retained\",\"exception\":"+Quoted(message)+",\"diagnostic\":"+Quoted(log)
            +",\"mirror_previously_enabled\":"+(previousMirror?"true":"false")+",\"mirror_policy\":"+Quoted(mirrorPolicy)
            +",\"mirror_recheck_required\":"+(pairedMirrorAudit&&mirrorPolicy!="off"?"true":"false")+"}\n");
        std::cout<<"fullauto: analytic mean unavailable; retaining complete sampled PO without facet controls"<<std::endl;return true;
    }
    void CalibrateWithMirror(const std::vector<double>& x,bool retune=false,bool screenMean=false){
        PrepareMirror();Calibrate(x,retune,false,screenMean);
        if(!VerifyMirror(x)){SetMirror(false);Calibrate(x,retune,false,screenMean);}
    }
    bool RecoverUnsupportedControls(const std::exception& error,const std::vector<double>& x,bool retune=false){
        if(!DisableUnsupportedControls(error))return false;
        // A failed analytic mean does not reject the particle's reflection.
        // The shape decision survives estimator changes. Only audit mode
        // needs a new paired optical comparison for a different recipe.
        CalibrateWithMirror(x,retune);
        Record(root+"/analytic_fallback_mirror.json","{\"controls\":false,\"policy\":"+Quoted(mirrorPolicy)
            +",\"enabled\":"+(mirror?"true":"false")+",\"phi\":"+Number(phi)+",\"target_depth\":"+Number(target)
            +",\"theta_count\":"+Number(x.size())+",\"verification_key\":"+(pairedMirrorAudit?Quoted(MirrorVerificationKey(x)):"null")
            +",\"residual_bound_plus95_scaled_M11\":"+(mirror&&pairedMirrorAudit?Number(mirrorError):"null")+",\"budget\":"+Number(eps/256)
            +",\"decision\":"+Quoted(mirror?(!symmetryChecks?"user-supplied mirror":pairedMirrorAudit?"paired mirror verified":"body XZ mirror verified"):mirrorPolicy=="off"?"explicit mirror off":"full gamma after mirror rejection")+"}\n");
        return true;
    }
    bool PrismRowControls()const{
        // Auto uses the circular shadow. Explicit shadow/estimator policies
        // retain their original contract and checkpoint identity.
        return controlPolicy=="auto" &&
            (args.IsCatched("prism_azimuth") || args.IsCatched("prism_backscatter"));
    }
    bool PrismForwardControls()const{
        return polarControls && args.IsCatched("prism_azimuth") && !theta.empty()
            && theta.front()<FullAutoPrismControls::transitionEnd;
    }
    std::array<Mueller,2> Polar(double angle)const{
        std::array<Mueller,2> result{};if(polarWeights.empty())return result;
        size_t k=std::upper_bound(weightTheta.begin(),weightTheta.end(),angle)-weightTheta.begin();k=k?k-1:0;k=std::min(k,weightTheta.size()-2);
        const double f=(angle-weightTheta[k])/(weightTheta[k+1]-weightTheta[k]);
        for(int c=0;c<2;++c)for(int j=0;j<16;++j)result[c][j]=(1-f)*polarWeights[k][c][j]+f*polarWeights[k+1][c][j];
        return result;
    }
    std::array<double,2> ScalarWeights(double angle)const{std::array<double,2> b{{1,1}};if(weights.empty())return b;
        size_t k=std::upper_bound(weightTheta.begin(),weightTheta.end(),angle)-weightTheta.begin();k=k?k-1:0;k=std::min(k,weightTheta.size()-2);double t=(angle-weightTheta[k])/(weightTheta[k+1]-weightTheta[k]);for(int c=0;c<2;++c)b[c]=(1-t)*weights[k][c]+t*weights[k+1][c];return b;}
    void CorrectPolarRow(const Job& job,size_t r,Mueller& row)const{
        const auto b=Polar(job.angles[r]);const auto& c=job.controls[r];
        for(int j=1;j<16;++j)row[j]+=b[0][j]*(c[1]-c[3])+b[1][j]*(c[2]-c[4]);
    }
    Samples Data(const std::vector<Job>& jobs,bool correctPolar=true){Samples s;for(const auto& job:jobs){Matrix m=job.matrix;
        if(correctPolar&&controls&&!polarWeights.empty())for(size_t r=0;r<m.size();++r)CorrectPolarRow(job,r,m[r]);
        s.push_back(std::move(m));}return s;}
    double Cost(const std::vector<Job>& j,int n){double s=0;for(const auto& v:j)s+=v.seconds;return s/j.size()/n;}
    void SetMirror(bool value){if(mirror!=value)mirrorError=0;mirror=value;statistical=eps-interpolation-depthBudget-(mirror?eps/256:0)-(controls?eps/64:0)-((rotationBeta>1||rotationGamma>1)?eps/256:0)-(selectedCutoff!="requested"&&selectedCutoff!="off"?eps/8:0)-((resourcePolicy=="auto"||config.useGpu)?eps/1024:0);}
    void PrepareGOCutoffs(){
        if(args.IsCatched("cutoff_profile")){
            selectedCutoff=args.GetStringValue("cutoff_profile");
            if(selectedCutoff=="balanced") physicsAudit=true;
            SetMirror(mirror);
        }
    }
    void PrepareGOMirror(){
        const bool supported=SupportsGOMirror(args);
        Require(mirrorPolicy!="on"||supported,"unsupported GO mirror geometry/domain");
        SetMirror(mirrorPolicy!="off"&&supported);
        Record(root+"/mirror_verification.json","{\"method\":\"go\",\"policy\":"+Quoted(mirrorPolicy)
            +",\"enabled\":"+(mirror?std::string("true"):"false")
            +",\"geometry_supported\":"+(supported?std::string("true"):"false")
            +",\"verification\":\"nonabsorbing built-in regular hexagonal type 1/10 and supported rotational domain\",\"reconstruction\":\"(M+PMP)/2, P=diag(1,1,-1,-1); includes finite bins and pole masses\",\"numerical_pilot_performed\":false}");
    }
    void RecordMirrorDecision(){
        const std::string mode=symmetryChecks?"geometry":"manual";
        const std::string decision=mode+(mirror?"-enabled":"-disabled");
        if(decision==recordedMirrorDecision)return;
        if(!symmetryChecks)RecordManualSymmetry();
        Record(root+"/mirror_verification.json","{\"policy\":"+Quoted(mirrorPolicy)
            +",\"mode\":"+Quoted(mode)+",\"enabled\":"+(mirror?"true":"false")
            +",\"geometry_verified\":"+(mirrorPolicy=="off"||!symmetryChecks?"null":bodyXZMirror?"true":"false")
            +",\"paired_verified\":false,\"numerical_pilot_performed\":false}\n");
        recordedMirrorDecision=decision;
    }
    void PrepareMirror(){
        SetMirror(mirrorPolicy!="off"&&(!symmetryChecks||bodyXZMirror));
        if(!pairedMirrorAudit||!mirror)RecordMirrorDecision();
    }
    std::string MirrorVerificationKey(const std::vector<double>& x)const{
        // A proof for an analytic estimator or another phi/depth must not
        // authorize a new native recipe merely because the angles match.
        std::ostringstream context;context<<std::setprecision(17)<<"mirror-verification-v2\n"
            <<binaryHash<<'\n'<<ExecutionHash()<<'\n'<<phi<<' '<<target<<' '<<controls<<' '<<sharedMeans
            <<' '<<kernel.block<<' '<<kernel.pipeline<<' '<<kernel.warp<<' '<<eps<<'\n';
        for(double q:x)context<<q<<'\n';
        if(controls){
            context<<"weights\n";for(double q:weightTheta)context<<q<<'\n';
            for(const auto& row:weights)for(double v:row)context<<v<<'\n';
            context<<"polar\n";for(const auto& row:polarWeights)for(const auto& component:row)for(double v:component)context<<v<<'\n';
        }
        return Hash(context.str());
    }
    void RecordManualSymmetry(){
        Record(root+"/symmetry_checks_policy.json","{\"policy\":\"explicit-user-symmetry-v1\",\"numerical_pilots\":false,\"rotation_beta_factor\":"+Number(rotationBeta)
            +",\"rotation_gamma_factor\":"+Number(rotationGamma)+",\"mirror_enabled\":"+(mirror?"true":"false")
            +",\"symmetry_error_verified\":false,\"saved_estimator_preserved\":true,\"scope\":\"user-supplied geometric symmetry; no numerical symmetry accuracy claim\"}");
    }
    bool VerifyMirror(const std::vector<double>& x){
        if(mirror && symmetryChecks && !bodyXZMirror)
            throw std::runtime_error("saved mirror domain disagrees with particle geometry; choose a fresh output directory");
        if(!pairedMirrorAudit){
            RecordMirrorDecision();
            return true;
        }
        if(!mirror)return true;
        const std::string key=MirrorVerificationKey(x);
        if(verifiedMirrorGrids.count(key))return true;
        const int n=std::min(pilot,256);double worst=0,mirrorSeconds=0,pairedSeconds=0;std::ostringstream records;bool first=true;
        const auto depths=EstimatorDepths();
        auto finalPairs=Stage(n,mirrorValidation,8,target,x,true,true);Matrix reference=Mean(Data(finalPairs));
        bool positive=true;for(const auto& row:reference)positive=positive&&row[0]>0;
        if(!positive){Record(root+"/mirror_verification.json","{\"mode\":\"audit\",\"numerical_pilot_performed\":true,\"enabled\":false,\"geometry_verified\":true,\"paired_verified\":false,\"reason\":\"nonpositive corrected mirror pilot M11; full gamma selected\"}\n");
            if(mirrorPolicy=="on")throw std::runtime_error("fullauto: mirror pilot M11 is not positive; use --fullauto-mirror off");
            return false;}
        for(int depth:depths){auto reduced=Stage(n,mirrorValidation,8,depth,x);auto paired=depth==target?finalPairs:Stage(n,mirrorValidation,8,depth,x,true,true);
            Samples delta=Subtract(Data(reduced),Data(paired));Matrix mean=Mean(delta),variance=Variance(delta);double maximum=0;
            for(size_t r=0;r<x.size();++r)for(int j=0;j<16;++j)maximum=std::max(maximum,(std::fabs(mean[r][j])+t95*std::sqrt(variance[r][j]/8))/reference[r][0]);
            worst=std::max(worst,maximum);for(const auto& j:reduced)mirrorSeconds+=j.seconds;for(const auto& j:paired)pairedSeconds+=j.seconds;
            records<<(first?"":",")<<"{\"depth\":"<<depth<<",\"max_residual_plus95_scaled_M11\":"<<Number(maximum)<<"}";first=false;
        }
        const double bound=(2*depths.size()-1)*worst;mirrorError=std::max(mirrorError,bound);
        bool pass=bound<=eps/256;std::ostringstream report;
        report<<"{\"mode\":\"audit\",\"numerical_pilot_performed\":true,\"enabled\":"<<(pass?"true":"false")<<",\"geometry_verified\":true,\"paired_verified\":"<<(pass?"true":"false")
              <<",\"verification_key\":"<<Quoted(key)<<",\"analytic_controls\":"<<(controls?"true":"false")<<",\"target_depth\":"<<target
              <<",\"base_count_per_seed\":"<<n<<",\"phi\":"<<phi<<",\"theta_count\":"<<x.size()
              <<",\"seeds\":[4003,4007,4013,4019,4021,4027,4049,4051],\"levels\":["<<records.str()<<"]"
              <<",\"mlmc_residual_bound_plus95_scaled_M11\":"<<Number(bound)<<",\"budget\":"<<Number(eps/256)
              <<",\"reduced_native_seconds\":"<<Number(mirrorSeconds)<<",\"paired_native_seconds\":"<<Number(pairedSeconds)<<"}\n";
        Record(root+"/mirror_verification_"+key+".json",report.str());Record(root+"/mirror_verification.json",report.str());
        std::cout<<"fullauto mirror: bound="<<bound<<" budget="<<eps/256<<" verified="<<pass<<std::endl;
        if(pass)verifiedMirrorGrids.insert(key);
        else if(mirrorPolicy=="on")throw std::runtime_error("fullauto: paired Haar mirror verification failed; use --fullauto-mirror off");
        return pass;
    }
    // A pilot can reject a variance-reduction option, never certify accuracy.
    // Use native M11 and its upper pointwise t estimate so an unusually dim
    // pilot is less likely to discard a useful model. Keep the final test on
    // the assembled production M11, including when a pilot was inconclusive.
    bool PilotControlBudget(const std::vector<Job>& jobs,const std::vector<double>& x,
            const std::vector<std::array<double,2>>& scalar,const std::vector<std::array<Mueller,2>>& polar,
            const char* stage){
        Require(jobs.size()==8 && x.size()==scalar.size() && x.size()==polar.size(),"invalid analytic pilot layout");
        const bool localBounds=PrismRowControls();
        double worst=0,packetWorst=0;size_t worstRow=0,packetRow=0,certified=0;
        for(size_t r=0;r<x.size();++r){
            double mean=0,ss=0,bound=0,packetBound=0;
            bool rowAvailable=localBounds;
            for(const auto& job:jobs){
                mean+=job.controls.at(r)[0]/8;
                bound=std::max(bound,WeightedControlRefinement(job,r,scalar[r],polar[r],localBounds));
                if(localBounds){
                    rowAvailable=rowAvailable && job.rowRefinement.size()==x.size();
                    packetBound=std::max(packetBound,WeightedControlRefinement(job,r,scalar[r],polar[r]));
                }
            }
            if(rowAvailable)++certified;
            for(const auto& job:jobs){const double delta=job.controls[r][0]-mean;ss+=delta*delta;}
            const double upper=mean+t95*std::sqrt(ss/56);
            if(mean>0 && std::isfinite(upper) && bound/upper>worst){worst=bound/upper;worstRow=r;}
            if(localBounds && mean>0 && std::isfinite(upper) && packetBound/upper>packetWorst){
                packetWorst=packetBound/upper;packetRow=r;
            }
        }
        const bool keep=worst<=eps/64;
        Log("analytic_mean_pilot","{\"stage\":"+Quoted(stage)+",\"phi\":"+Number(phi)+",\"depth\":"+Number(jobs.front().depth)
            +",\"theta_rows\":"+Number(x.size())+",\"worst_theta_deg\":"+Number(x.at(worstRow))
            +(localBounds?",\"certified_rows\":"+Number(certified)+",\"packet_maximum\":"+Number(packetWorst)
              +",\"packet_worst_theta_deg\":"+Number(x.at(packetRow)):"")
            +",\"weighted_error_over_upper_M11\":"+Number(worst)+",\"budget\":"+Number(eps/64)
            +",\"keep_candidate\":"+(keep?"true":"false")+",\"additional_jobs\":0,\"production_accuracy_accepted\":false}");
        return keep;
    }
    std::vector<size_t> AuditThetaSupport(std::vector<size_t> knots){
        if(!thetaAuditCount)return knots;
        if(theta.size()>size_t(maxTheta)){
            Require(!args.IsCatched("fullauto_theta_audit"),"explicit dense theta pilot exceeds explicit theta limit");
            Record(root+"/dense_theta_pilot.json","{\"enabled\":false,\"reason\":\"explicit theta limit\"}\n");return knots;
        }
        const int plannedCount=FullAutoThetaPilotPlan::Count(thetaAuditCount,theta.size(),phi,args.IsCatched("fullauto_theta_audit")||args.IsCatched("fullauto_pilot")||config.adaptive.loadedFromFile);
        int actualCount=plannedCount;std::vector<Job> jobs;Samples data;Matrix reference;
        for(;;){
            std::cout<<"fullauto: independent dense theta pilot N="<<actualCount<<" rows="<<theta.size()<<std::endl;
            jobs=DirectStage(actualCount,angularValidation,8,target,theta);data=Data(jobs);reference=Mean(data);
            // A finite control-variate pilot is a signed estimator. A negative
            // corrected mean does not make the underlying physical M11 negative.
            // Scale interpolation checks by native positive M11 from the SAME
            // independent jobs; retain the corrected matrices in the residual.
            if(controls)for(size_t row=0;row<reference.size();++row){
                double raw=0;for(const auto& job:jobs)raw+=job.controls.at(row)[0]/8;
                reference[row][0]=raw;
            }
            bool positive=true;for(const auto& row:reference)positive=positive&&row[0]>0;
            if(positive)break;
            if(actualCount>=thetaAuditCount)throw std::runtime_error("mean M11 must be positive in theta pilot");
            actualCount=std::min(thetaAuditCount,actualCount*2);
        }
        if(controls&&controlPolicy=="auto"){
            std::vector<std::array<double,2>> scalar;std::vector<std::array<Mueller,2>> polar;
            scalar.reserve(theta.size());polar.reserve(theta.size());
            for(double angle:theta){scalar.push_back(ScalarWeights(angle));polar.push_back(Polar(angle));}
            Require(PilotControlBudget(jobs,theta,scalar,polar,"dense_theta"),
                    "analytic mean numerical budget exceeded in independent dense theta pilot");
        }
        Log("dense_theta_pilot_work_budget","{\"requested_count_per_seed\":"+Number(thetaAuditCount)+",\"planned_count_per_seed\":"+Number(plannedCount)+",\"actual_count_per_seed\":"+Number(actualCount)+",\"theta_rows\":"+Number(theta.size())+",\"phi\":"+Number(phi)+",\"all_requested_angles_retained\":true,\"production_accuracy_accepted\":false}");
        double maximum=0;int refinements=0;
        for(;;){Samples support(8),predicted(8);std::vector<double> kx;
            for(size_t k:knots){kx.push_back(theta[k]);for(int seed=0;seed<8;++seed)support[seed].push_back(data[seed][k]);}
            for(int seed=0;seed<8;++seed)predicted[seed]=POOutputInterpolate(go,coherent,kx,support[seed],theta);
            Samples delta=Subtract(predicted,data);Matrix mean=Mean(delta),variance=Variance(delta);std::vector<double> errors(theta.size());maximum=0;
            for(size_t r=0;r<theta.size();++r)for(int j=0;j<16;++j){double v=(std::fabs(mean[r][j])+t95*std::sqrt(variance[r][j]/8))/reference[r][0];errors[r]=std::max(errors[r],v);maximum=std::max(maximum,v);}
            std::ostringstream step;step<<"{\"iteration\":"<<refinements<<",\"max_residual95_scaled_M11\":"<<Number(maximum)<<",\"budget\":"<<Number(interpolation*.5)<<",\"support_indices\":[";
            for(size_t i=0;i<knots.size();++i)step<<(i?",":"")<<knots[i];
            step<<"]}";
            Log("theta_pilot_refinement",step.str());
            if(maximum<=interpolation*.5||knots.size()==theta.size())break;
            std::set<size_t> next(knots.begin(),knots.end());for(size_t i=1;i<knots.size();++i){size_t worst=knots[i-1];for(size_t r=knots[i-1]+1;r<knots[i];++r)if(errors[r]>errors[worst])worst=r;
                if(errors[worst]>interpolation*.5)next.insert(worst);}
            Require(next.size()>knots.size(),"theta audit cannot refine support");knots.assign(next.begin(),next.end());++refinements;
        }
        std::ostringstream report;report<<"{\"count_per_seed\":"<<actualCount<<",\"requested_count_per_seed\":"<<thetaAuditCount<<",\"reference_rows\":"<<theta.size()<<",\"support_rows\":"<<knots.size()<<",\"refinements\":"<<refinements<<",\"max_paired_residual95_scaled_M11\":"<<Number(maximum)<<",\"pilot_budget\":"<<Number(interpolation*.5)<<",\"independent_production_seeds\":true}\n";
        Record(root+"/dense_theta_pilot.json",report.str());
        Log("theta_pilot_normalization","{\"native_M11\":"+std::string(controls?"true":"false")+",\"signed_control_residuals_retained\":"+(controls?"true":"false")+"}");return knots;
    }
    #include "FullAutoTuning.inc"
    void RemoveKernelTrial(const std::string& folder){
        const auto prefix=root+"/kernel_trials/t";
        Require(folder.compare(0,prefix.size(),prefix)==0&&folder.size()>prefix.size()
            &&folder.find('/',prefix.size())==std::string::npos,"kernel timing escaped private output");
        if(memoryMode)memoryStore->Remove(folder,true);else WorkerMemoryStage::RemoveTree(folder);
    }
    struct KernelCalibrationScope {
        Engine& e;std::vector<std::string> base;std::string resource;int checkpoint;bool pack,verifying,keepKernel=false;Kernel baseline;
        explicit KernelCalibrationScope(Engine& engine):e(engine),base(e.base),resource(e.resourcePolicy),checkpoint(e.checkpointInterval),pack(e.packJobs),verifying(e.shortPacketVerifying),baseline(e.kernel){
            Require(e.kernelTrialNonce.empty(),"nested kernel calibration");
            if(!e.args.IsCatched("trace_cache_mb")){const auto flag=CliCanonicalFlag("trace_cache_mb");e.RemoveOption(flag);e.base.push_back(flag);e.base.push_back("0");}
            e.resourcePolicy="off";e.shortPacketVerifying=true;e.packJobs=false;e.checkpointInterval=0;
        }
        ~KernelCalibrationScope(){e.base.swap(base);e.resourcePolicy=resource;e.checkpointInterval=checkpoint;e.packJobs=pack;e.shortPacketVerifying=verifying;e.kernelTrialNonce.clear();if(!keepKernel)e.kernel=baseline;}
    };
    void CalibrateKernel(const std::vector<double>& x){
        const Kernel baseline=kernel;const auto candidates=KernelCalibration::Candidates(baseline,fixedPipeline,fixedBlock,fixedWarp);
        const bool explicitCache=args.IsCatched("trace_cache_mb");
        // The default production workload prepares new orientations. Cached
        // beams from the preceding layout must not make its neighbour win.
        // An explicit user cache remains untouched and selects warm-cache work.
        const bool warmCache=explicitCache&&args.GetIntValue("trace_cache_mb")>0;
        // Do not let a CPU-thread or chunk tuner change resources between
        // kernel trials. Explicit threads/chunks and the production policy
        // are restored unchanged by the scope guard.
        KernelCalibrationScope restore(*this);
        unsigned seed=4001;while(std::find(seeds.begin(),seeds.end(),seed)!=seeds.end())++seed;
        const std::string session=Number(getpid())+" "+Number(Seconds())+" "+Number(++kernelTrialSequence);
        size_t serial=0;std::ostringstream samples;samples<<'[';bool first=true;
        auto run=[&](const Kernel& choice,int count,bool warmup){
            kernel=choice;kernelTrialNonce=Hash(session+" "+Number(++serial));
            // DirectStage bypasses angular/prefix assembly. The fresh nonce
            // changes only the private timing destination, never seed/grid.
            Job job;std::string folder;
            try{job=DirectStage(count,&seed,1,target,x,false)[0];folder=job.folder;}
            catch(...){
                if(memoryMode){for(const auto& path:memoryStore->List(root+"/kernel_trials",false)){
                    if(memoryStore->Exists(path+"/stdout.log"))Record(root+"/kernel_calibration_error.log",Read(path+"/stdout.log"));
                    memoryStore->Remove(path,true);}}
                kernel=baseline;throw;}
            RemoveKernelTrial(folder);
            (void)warmup;return job;
        };
        auto observe=[&](const Kernel& k,int count,bool warmup,const Job& job,double error){
            const std::string detail="{\"pipeline\":"+std::string(k.pipeline?"true":"false")+",\"block\":"+Number(k.block)+",\"warp\":"+Quoted(k.warp)
                +",\"seconds\":"+Number(job.seconds)+",\"processing_seconds\":"+Number(job.processingSeconds)
                +",\"trace_seconds\":"+Number(job.traceSeconds)+",\"diffraction_seconds\":"+Number(job.diffractionSeconds)
                +",\"analytic_setup_seconds\":"+Number(job.controlSetup)+",\"count\":"+Number(count)+",\"seed\":"+Number(seed)
                +",\"warmup\":"+(warmup?"true":"false")+",\"fresh_timing_identity\":"+Quoted(job.identity)
                +",\"trace_cache_explicit\":"+(explicitCache?"true":"false")+",\"trace_cache_mib\":"+Number(explicitCache?args.GetIntValue("trace_cache_mb"):0)
                +",\"all16_and_ratios_difference_scaled_M11\":"+Number(error)+",\"budget\":"+Number(eps/1024)
                +",\"numerically_accepted\":"+(!warmup&&error<=eps/1024?"true":"false")
                +",\"fixed_pipeline\":"+(fixedPipeline?"true":"false")+",\"fixed_block\":"+(fixedBlock?"true":"false")+",\"fixed_warp\":"+(fixedWarp?"true":"false")+"}";
            Log(warmup?"kernel_warmup":"kernel_candidate",detail);samples<<(first?"":",")<<detail;first=false;
        };
        const auto result=KernelCalibration::Select(baseline,candidates,kernelCount,warmCache?kernelCount:std::min(16,kernelCount),initial,eps/1024,ratios,warmCache,run,observe,Seconds);
        kernel=result.selected;restore.keepKernel=true;samples<<']';std::ostringstream report;
        report<<"{\"policy\":\"fresh-bounded-top-two-v1\",\"requests\":"<<result.requests<<",\"elapsed_seconds\":"<<Number(result.elapsed)
            <<",\"soft_launch_budget_seconds\":"<<Number(result.budget)<<",\"inflight_preemptible\":false,\"maximum_requests\":"<<(warmCache?14:12)
            <<",\"forecast_minimum_production_seconds\":"<<Number(result.forecastProduction)<<",\"previous_five_probe_warm_estimate_seconds\":"<<Number(result.previousSearchEstimate)
            <<",\"selected_pipeline\":"<<(kernel.pipeline?"true":"false")<<",\"selected_block\":"<<kernel.block<<",\"selected_warp\":"<<Quoted(kernel.warp)
            <<",\"reason\":"<<Quoted(result.reason)<<",\"score\":\"mean of fresh request wall; setup and output included\",\"trace_objective\":"<<Quoted(warmCache?"explicit prepared cache warmed for each timed request":"new orientations; automatic prepared cache disabled only inside calibration")
            <<",\"production_options_restored\":true,\"trial_matrices_retained\":false,\"samples\":"<<samples.str()<<"}";
        Record(root+"/kernel_calibration.json",report.str());Log("kernel_selection",report.str());
    }
#include "FullAutoPhiScoreFloor.inc"
#include "FullAutoTiledPhi.inc"
#include "FullAutoPhiPrefix.inc"
#include "FullAutoRawPhi.inc"
    void Calibrate(const std::vector<double>& x,bool working=false,bool kernelOnly=false,bool screenMean=false) {
        const int previousPhi=phi;weightTheta=x;weights.clear();polarWeights.clear();phi=fixedPhi?fixedPhi:std::max(minPhi,std::min(maxPhi,4));
        if(config.useGpu&&!working&&!startupKernel)CalibrateKernel(x);
        if(kernelOnly){Log("startup_kernel_only","{\"phi\":"+Number(phi)+",\"full_phi_search_deferred\":true}");return;}
        double best=std::numeric_limits<double>::max();bool bestResolved=false;int chosen=4;std::vector<std::array<double,2>> selected;
        double minimumResolved=best,selectedRows=0.,selectedPeak=0.;
        const bool priceTrace=automaticRowCost && !config.hollowFocus.empty();
        double tracePerSample=0.;
        std::vector<std::array<Mueller,2>> selectedPolar;std::vector<int> phiCandidates;
        for(int p:{1,2,4,8,16,32,64})if(p>=minPhi&&p<=maxPhi)phiCandidates.push_back(p);
        if(working&&!fixedPhi){
            std::vector<int> nearby;for(int p:phiCandidates)if(p==previousPhi||p==previousPhi/2||p==previousPhi*2||p==minPhi)nearby.push_back(p);
            if(!nearby.empty())phiCandidates=nearby;
        }
        const bool scoreFloor=phiScoreFloor&&controls;
        Samples previousRaw;
        int previousRule=0,previousCount=0;
        size_t meanRejected=0;
        if(scoreFloor&&working){
            const auto prior=std::find(phiCandidates.begin(),phiCandidates.end(),previousPhi);
            if(prior!=phiCandidates.end())std::rotate(phiCandidates.begin(),prior,prior+1);
        }
        if(phiCandidates.empty())phiCandidates.push_back(std::max(1,minPhi));
        if(fixedPhi)phiCandidates.assign(1,fixedPhi);
        std::ostringstream candidatesJson;candidatesJson<<'[';bool first=true;
        // Tune the first-stage control weights on the actual base level.
        // In the two-level hollow estimator D-4 is not a production level.
        const int depth=working?target:EstimatorDepths().front();
        // With no control coefficients to fit and a single allowed phi, the
        // validation score cannot affect this choice. Keep the angular,
        // symmetry and production checks, all of which use different seeds.
        const bool solePlainPhi=!go && !controls && phiCandidates.size()==1;
        if(solePlainPhi){
            chosen=phiCandidates.front();
            Require(chosen>=minPhi && chosen<=maxPhi,"phi outside configured limits");
            selected.resize(x.size());selectedPolar.resize(x.size());
            Log("single_phi_without_controls","{\"phi\":"+Number(chosen)+",\"theta_rows\":"+Number(x.size())
                +",\"depth\":"+Number(depth)+",\"validation_scrambles_skipped\":8,\"production_accuracy_accepted\":false}");
            phiCandidates.clear();
        }
        PhiPilotTable tiled;
        const bool haveRaw=!controls&&std::any_of(phiCandidates.begin(),phiCandidates.end(),
            [&](int rule){return FindRawPhi(rule,pilot,depth,x)!=nullptr;});
        const bool useTiles=!haveRaw&&CanTilePhi(phiCandidates) && BuildTiledPhi(phiCandidates,depth,x,tiled);
        auto packedPhi=PlanPackedPhi(phiCandidates,depth,x.size(),!working&&!useTiles&&!haveRaw);
        for(int candidate:phiCandidates){Require(candidate>=minPhi&&candidate<=maxPhi,"phi outside configured limits");phi=candidate;
            StartPackedPhi(packedPhi,depth,x);
            int calibrationCount=pilot;
            PhiPilotParts fitParts,validationParts;
            const int pilotLimit=FullAutoScheduling::PilotLimit(pilot,maxCount,fixedPhi||args.IsCatched("fullauto_pilot")||config.adaptive.loadedFromFile);
            for(;;){
            // Training fits control coefficients only. With controls disabled
            // its eight native solves were discarded; keep the independent
            // validation scrambles and the complete accuracy contract.
            const bool prepared=useTiles&&calibrationCount==pilot;
            const bool screen=scoreFloor&&bestResolved;
            const bool trained=prepared && !tiled.fit.empty();
            std::vector<Job> train;
            if(controls&&!screen)train=trained?tiled.fit.at(candidate):PhiPilotStage(fitParts,calibrationCount,training,depth,x,&packedPhi);
            double plainSeconds=0;
            Samples adjusted;
            if(!controls){
                const auto* source=FindRawPhi(candidate,calibrationCount,depth,x);
                if(source)adjusted=CheckedRawPhi(*source,calibrationCount,depth,x,plainSeconds);
            }
            const bool reusedRaw=!adjusted.empty();
            std::vector<Job> valid;
            if(!reusedRaw){
                valid=prepared?tiled.validation.at(candidate):PhiPilotStage(validationParts,calibrationCount,validation,depth,x,&packedPhi);
                if(controls&&!prepared)RememberRawPhi(validationParts,calibrationCount,depth,x);
                adjusted=Data(valid,false);
            }
            if(screen){
                double seconds=0,setup=0,errorFloor=0;
                for(const Job& j:valid){seconds+=std::max(1e-6,j.seconds-j.controlSetup);setup=std::max(setup,j.controlSetup);}
                if(prepared)seconds=tiled.standaloneSeconds.at(candidate);
                if(packedPhi.active)seconds=PlainPhiSeconds(valid);
                const bool finite=PhiValidationErrorFloor(valid,errorFloor);
                const double floor=seconds*std::max(double(initial)/calibrationCount,std::pow(errorFloor/statistical,2))+setup;
                if(finite&&floor>best*(1+1e-8)){
                    const std::string info="{\"phi\":"+Number(phi)+",\"pilot_count\":"+Number(calibrationCount)
                        +",\"depth\":"+Number(depth)+",\"score_lower_bound\":"+Number(floor)
                        +",\"incumbent_score\":"+Number(best)+",\"training_skipped\":true}";
                    Log("phi_score_floor",info);candidatesJson<<(first?"":",")<<info;first=false;
                    break;
                }
                train=PhiPilotStage(fitParts,calibrationCount,training,depth,x,&packedPhi);
            }
            Samples raw;
            if(phiRowCost){
                raw=adjusted;
                // A facet worker may already have replaced M11 in the
                // matrix file. Compare the paired, unadjusted estimates.
                if(controls)for(size_t s=0;s<valid.size();++s)
                    for(size_t r=0;r<x.size();++r)raw[s][r][0]=valid[s].controls[r][0];
            }
            std::vector<std::array<double,2>> fitted(x.size(),{{0.,0.}});
            std::vector<std::array<Mueller,2>> fittedPolar(x.size());std::array<int,16> accepted{};
            if(controls)for(size_t r=0;r<x.size();++r){
                double cm[2]={};for(int seed=0;seed<8;++seed)for(int c=0;c<2;++c)cm[c]+=train[seed].controls[r][c+3]/8;
                double scale[2]={};for(int seed=0;seed<8;++seed)for(int c=0;c<2;++c)scale[c]+=std::pow(train[seed].controls[r][c+3]-cm[c],2)/7;
                for(double& v:scale)v=std::sqrt(v);
                for(int element=0;element<(polarControls?16:1);++element){
                    double ym=0;for(int seed=0;seed<8;++seed)ym+=(element?train[seed].matrix[r][element]:train[seed].controls[r][0])/8;
                    bool active[2];for(int c=0;c<2;++c)active[c]=scale[c]>std::max(std::fabs(ym),1e-100)*1e-12;
                    double cov=0,cy[2]={};for(int seed=0;seed<8;++seed){double v[2]={};const double y=element?train[seed].matrix[r][element]:train[seed].controls[r][0];
                        for(int c=0;c<2;++c)if(active[c]){v[c]=(train[seed].controls[r][c+3]-cm[c])/scale[c];cy[c]+=v[c]*(y-ym)/7;}
                        cov+=v[0]*v[1]/7;}
                    std::array<double,2> b=element?std::array<double,2>{{0,0}}:std::array<double,2>{{1,1}};
                    if(active[0]&&active[1]){const double det=1.21-cov*cov;b[0]=(1.1*cy[0]-cov*cy[1])/det/scale[0];b[1]=(1.1*cy[1]-cov*cy[0])/det/scale[1];}
                    else {for(int c=0;c<2;++c)if(active[c])b[c]=cy[c]/1.1/scale[c];}
                    for(double& v:b)v=std::max(-4.,std::min(4.,v));
                    double def[8],prop[8],rawValues[8],dm=0,pm=0,rm=0;
                    for(int seed=0;seed<8;++seed){const auto& c=valid[seed].controls[r];const double raw=element?valid[seed].matrix[r][element]:c[0];
                        rawValues[seed]=raw;rm+=raw/8;
                        def[seed]=element?raw:raw+c[1]-c[3]+c[2]-c[4];prop[seed]=raw+b[0]*(c[1]-c[3])+b[1]*(c[2]-c[4]);dm+=def[seed]/8;pm+=prop[seed]/8;}
                    double dv=0,pv=0,rv=0;for(int seed=0;seed<8;++seed){dv+=std::pow(def[seed]-dm,2);pv+=std::pow(prop[seed]-pm,2);rv+=std::pow(rawValues[seed]-rm,2);}
                    const bool useDefault=!element&&dm>0&&dv<.7*rv;
                    const bool accept=(element||pm>0)&&pv<.7*rv&&(!useDefault||pv<dv);
                    if(accept||useDefault){++accepted[element];const auto chosen=accept?b:std::array<double,2>{{1.,1.}};
                        if(!element)fitted[r]=chosen;else for(int c=0;c<2;++c)fittedPolar[r][c][element]=chosen[c];}
                    for(int seed=0;seed<8;++seed)adjusted[seed][r][element]=accept?prop[seed]:(useDefault?def[seed]:rawValues[seed]);
                }
            }
            // Score the actual coupled correction before selecting phi. The
            // production and interpolation paths both consume fittedPolar.
            if(controls&&PrismForwardControls()){
                for(size_t r=0;r<x.size();++r){
                    const double w=FullAutoPrismControls::ForwardWeight(x[r]);
                    if(w==0.)continue;
                    for(int j=1;j<16;++j){
                        auto& b=fittedPolar[r];
                        for(int c=0;c<2;++c)b[c][j]=FullAutoPrismControls::Blend(b[c][j],fitted[r][c],w,j);
                        for(size_t seed=0;seed<valid.size();++seed){
                            const auto& c=valid[seed].controls[r];
                            adjusted[seed][r][j]=valid[seed].matrix[r][j]+b[0][j]*(c[1]-c[3])+b[1][j]*(c[2]-c[4]);
                        }
                    }
                }
                for(int j=1;j<16;++j){
                    accepted[j]=0;
                    for(const auto& b:fittedPolar)if(b[0][j]!=0.||b[1][j]!=0.)++accepted[j];
                }
            }
            if(screenMean&&controls&&controlPolicy=="auto"&&!PilotControlBudget(valid,x,fitted,fittedPolar,"phi_validation")){
                candidatesJson<<(first?"":",")<<"{\"phi\":"<<phi<<",\"analytic_mean_pilot_rejected\":true}";
                first=false;++meanRejected;
                break;
            }
            Statistics stats=Estimate(adjusted);double seconds=reusedRaw?plainSeconds:0,setup=0;
            for(const auto& job:valid){seconds+=std::max(1e-6,job.seconds-job.controlSetup);setup=std::max(setup,job.controlSetup);}
            if(prepared)seconds=tiled.standaloneSeconds.at(candidate);
            if(packedPhi.active)seconds=PlainPhiSeconds(valid);
            const double uncertainty=ratios?std::max(stats.maxInterval,stats.maxRatioInterval):stats.maxInterval;
            // Predict finite work to reach the requested budget. Once the
            // minimum production sample count suffices, lower variance
            // alone must not justify a more expensive azimuth rule.
            const bool resolved=FullAutoScheduling::Resolved(uncertainty);
            const int next=FullAutoScheduling::NextPilot(calibrationCount,pilotLimit);
            if(!resolved&&next>calibrationCount){
                Log("phi_pilot_refinement","{\"phi\":"+Number(phi)+",\"count_per_seed\":"+Number(calibrationCount)+",\"next_count_per_seed\":"+Number(next)+",\"reason\":\"unresolved ratio or matrix interval\",\"accuracy_accepted\":false}");
                calibrationCount=next;continue;
            }
            // If every bounded pilot is inconclusive, use a documented raw
            // matrix scheduling proxy. Never rank all candidates by 1e100.
            const double schedulingError=resolved?uncertainty:(FullAutoScheduling::Resolved(stats.maxInterval)?stats.maxInterval:1e25);
            const double minimumMultiplier=double(initial)/calibrationCount;
            const double peakMultiplier=std::max(minimumMultiplier,std::pow(schedulingError/statistical,2));
            const double pointwiseMultiplier=phiRowCost && resolved
                ? FullAutoPhiCost::RowMultiplier(stats,ratios,statistical,minimumMultiplier)
                : peakMultiplier;
            std::string costDetails;
            if(phiRowCost){
                double nested=-1.;
                if(previousRule*2==candidate && previousCount==calibrationCount)
                    nested=FullAutoPhiCost::NestedRms(previousRaw,raw);
                previousRaw.swap(raw);previousRule=candidate;previousCount=calibrationCount;
                costDetails=",\"peak_multiplier\":"+Number(peakMultiplier)
                    +",\"paired_half_phi_rms_M11\":"+(nested<0.?std::string("null"):Number(nested));
            }
            // The final incoherent decision also resolves angular contrasts.
            // Rank the already computed pilots against that same contract;
            // this forecast never requests additional pilots or accepts a
            // production result. Coherent/GO and explicit global sampling
            // retain their existing cost objective.
            const bool angularCostEnabled=!go&&!coherent&&local;
            const auto angularCost=angularCostEnabled
                ?FullAutoAngularPilotCost::Evaluate(adjusted,stats,x,eps,interpolation,ratios,t95)
                :FullAutoAngularPilotCost::Result{};
            const bool candidateResolved=resolved&&(!angularCostEnabled||angularCost.resolved);
            const double angularMultiplier=!angularCostEnabled?0.:
                angularCost.resolved?angularCost.maximumRatio*angularCost.maximumRatio:
                std::max(1.,double(maxCount)/calibrationCount);
            const double multiplier=std::max(pointwiseMultiplier,angularMultiplier);
            // Cache construction/lock waiting happens once, not N/pilot
            // times. Do not make the first cold phi/kernel candidate lose
            // solely because it prepared authoritative analytic rows.
            if(priceTrace && tracePerSample==0. && !reusedRaw && !prepared && valid.size()==8){
                // A shared-phi pilot includes two standalone jobs. The
                // other six came from a common parent with a different
                // cost. Keep one measurement across candidate phi rules.
                const size_t direct=packedPhi.active?2:valid.size();
                double trace=0.;
                for(size_t i=0;i<direct;++i) {
                    if(valid[i].assembled || valid[i].count!=calibrationCount ||
                       !(valid[i].traceSeconds>0.)||!std::isfinite(valid[i].traceSeconds)) {
                        trace=0.;break;
                    }
                    trace+=valid[i].traceSeconds;
                }
                tracePerSample=trace/(direct*calibrationCount);
            }
            const double trace=8.*tracePerSample*calibrationCount;
            const double longest=priceTrace ? FullAutoPhiCost::TraceMultiplier(peakMultiplier,
                minimumMultiplier,double(maxCount)/calibrationCount) : peakMultiplier;
            const double score=FullAutoPhiCost::TraceAwareSeconds(seconds,multiplier,longest,trace)+setup;
            if(priceTrace)
                costDetails+=",\"standalone_trace_seconds\":"+Number(trace)
                    +",\"longest_prefix_multiplier\":"+Number(longest)
                    +",\"extra_trace_seconds\":"+Number(score-setup-seconds*multiplier)
                    +",\"mean_row_seconds\":"+Number(seconds*multiplier);
            if(candidateResolved)minimumResolved=std::min(minimumResolved,score);
            const bool fewerSamples=automaticRowCost && candidateResolved && bestResolved && score>=best
                && FullAutoPhiCost::PreferFewerSamples(score,minimumResolved,pointwiseMultiplier,
                                                       selectedRows,peakMultiplier,selectedPeak);
            if(automaticRowCost)
                costDetails+=",\"timing_tie_fewer_samples\":"+std::string(fewerSamples?"true":"false");
            const std::string angularDetails=costDetails+",\"angular_pilot_finite\":"+std::string(angularCost.finite?"true":"false")
                +",\"angular_max_noise95_scaled_M11\":"+Number(angularCostEnabled?angularCost.maximumNoise95:0.)
                +",\"angular_worst_element\":"+Number(angularCost.worstElement)
                +",\"angular_worst_normalized\":"+(angularCost.worstNormalized?"true":"false")
                +",\"angular_worst_span\":"+Number(angularCost.worstSpan)
                +",\"angular_worst_indices\":["+Number(angularCost.worstLeft)+","+Number(angularCost.worstCenter)+","+Number(angularCost.worstRight)+"]"
                +",\"angular_fallback_reason\":"+Quoted(angularCost.reason);
            Log("phi_candidate","{\"phi\":"+Number(phi)+",\"validation_seconds\":"+Number(seconds)+",\"projected_seconds\":"+Number(score)
                +",\"analytic_setup_once_seconds\":"+Number(setup)+",\"statistical95_scaled_M11\":"+Number(stats.maxInterval)+",\"ratio95\":"+Number(stats.maxRatioInterval)+",\"pilot_count\":"+Number(calibrationCount)+",\"interval_resolved\":"+(resolved?"true":"false")
                +",\"depth\":"+Number(depth)+",\"theta_rows\":"+Number(x.size())+",\"fixed_phi\":"+Number(fixedPhi)+",\"working_recheck\":"+(working?"true":"false")
                +",\"shared_parent_phi\":"+Number(packedPhi.active?packedPhi.parent:0)
                +",\"standalone_timing_seeds\":"+Number(packedPhi.active||reusedRaw||prepared?2:8)
                +",\"angular_cost_enabled\":"+(angularCostEnabled?"true":"false")
                +",\"angular_pilot_resolved\":"+(angularCost.resolved?"true":"false")
                +",\"angular_noise_allowance_ratio\":"+Number(angularCostEnabled?angularCost.maximumRatio:0.)
                +",\"pointwise_multiplier\":"+Number(pointwiseMultiplier)+",\"angular_multiplier\":"+Number(angularMultiplier)
                +",\"candidate_resolved\":"+(candidateResolved?"true":"false")
                +angularDetails+",\"angular_extra_optical_jobs\":0,\"accuracy_accepted\":false}");
            candidatesJson<<(first?"":",")<<"{\"phi\":"<<phi<<",\"native_seconds\":"<<Number(seconds)
                <<",\"seconds_estimated_from_two_plain_seeds\":"<<(reusedRaw?"true":"false")
                <<",\"shared_parent_phi\":"<<(packedPhi.active?packedPhi.parent:0)
                <<",\"standalone_timing_seeds\":"<<(packedPhi.active||reusedRaw||prepared?2:8)
                <<",\"analytic_setup_once_seconds\":"<<Number(setup)<<",\"score\":"<<Number(score)<<",\"validation95\":"<<Number(stats.maxInterval)<<",\"ratio95\":"<<Number(stats.maxRatioInterval)<<",\"count_per_seed\":"<<calibrationCount<<",\"interval_resolved\":"<<(resolved?"true":"false")<<",\"accepted_control_rows\":[";
            for(int j=0;j<16;++j)candidatesJson<<(j?",":"")<<accepted[j];
            candidatesJson<<"],\"angular_cost_enabled\":"<<(angularCostEnabled?"true":"false")
                <<",\"angular_pilot_resolved\":"<<(angularCost.resolved?"true":"false")
                <<",\"angular_noise_allowance_ratio\":"<<Number(angularCostEnabled?angularCost.maximumRatio:0.)
                <<",\"pointwise_multiplier\":"<<Number(pointwiseMultiplier)<<",\"angular_multiplier\":"<<Number(angularMultiplier)
                <<",\"candidate_resolved\":"<<(candidateResolved?"true":"false")<<angularDetails<<",\"angular_extra_optical_jobs\":0}";first=false;
            if((candidateResolved&&!bestResolved)||(candidateResolved==bestResolved&&score<best)||fewerSamples){
                best=score;bestResolved=candidateResolved;chosen=phi;selected=fitted;selectedPolar=fittedPolar;
                selectedRows=pointwiseMultiplier;selectedPeak=peakMultiplier;
            }
            break;
            }
        }
        if(meanRejected && meanRejected==phiCandidates.size())
            throw std::runtime_error("fullauto: analytic mean numerical budget exceeded for all calibration candidates");
        phi=chosen;if(controls){weights=selected;polarWeights=selectedPolar;}candidatesJson<<']';
        std::ostringstream polar;polar<<"theta_deg";for(int j=0;j<16;++j)polar<<" R_M"<<j/4+1<<j%4+1<<" S_M"<<j/4+1<<j%4+1;polar<<'\n'<<std::setprecision(17);
        for(size_t r=0;r<x.size();++r){polar<<x[r];for(int j=0;j<16;++j)polar<<' '<<(j?selectedPolar[r][0][j]:selected[r][0])<<' '<<(j?selectedPolar[r][1][j]:selected[r][1]);polar<<'\n';}
        Record(root+"/polarization_weights.tsv",polar.str());const std::string weightPath=WriteWeights(x);
        std::ostringstream c;c<<"{\"selected_phi\":"<<phi<<PhiIntegrationFields()<<",\"block\":"<<kernel.block<<",\"pipeline\":"<<(kernel.pipeline?"true":"false")<<",\"warp\":"<<Quoted(kernel.warp)<<",\"pilot_count\":"<<(solePlainPhi?0:pilot)<<",\"score\":"<<(solePlainPhi?"null":Number(best))<<",\"weights\":"<<Quoted(weightPath)<<",\"phi_candidates\":"<<candidatesJson.str()
          <<",\"selection_resolved\":"<<(bestResolved?"true":"false")<<",\"single_phi_without_controls\":"<<(solePlainPhi?"true":"false")<<",\"score_model\":"<<Quoted(solePlainPhi?"single allowed phi; no fit or ranking":priceTrace?"mean row work plus trace for remaining prefix doublings":phiRowCost?"mean of per-row pilot work with minimum production count":!go&&!coherent&&local?"bounded pointwise and angular-noise pilot; finite scheduling proxy for unresolved candidates":"bounded ratio pilot; raw-matrix proxy only if all candidates unresolved")<<",\"calibration_depth\":"<<depth<<",\"calibration_theta\":"<<x.size()<<",\"working_grid_recheck\":"<<(working?"true":"false")<<",\"score_includes_ratios\":"<<(ratios?"true":"false")<<",\"polarization_controls\":"<<(polarControls?"true":"false")
          <<",\"control_training_required\":"<<(controls?"true":"false")<<",\"training_scrambles_per_phi\":"<<(controls?8:0)
          <<",\"validation_scrambles_per_phi\":"<<(solePlainPhi?0:8)<<",\"independent_training_validation\":"<<(solePlainPhi?"false":"true")<<",\"mirror_gamma\":"<<(mirror?"true":"false")<<",\"mirror_policy\":"<<Quoted(mirrorPolicy)<<"}";
        Record(root+"/calibration.json",c.str());
        if(working)TuneTracing(x);
    }
};
std::vector<size_t> Guards(const std::vector<size_t>& knots,size_t size) {
    std::set<size_t> all(knots.begin(),knots.end());for(size_t i=1;i<knots.size();++i){size_t a=knots[i-1],b=knots[i];for(int k=1;k<=3;++k){size_t q=a+(b-a)*k/4;if(q>a&&q<b)all.insert(q);}}
    // Every unsampled interval is checked at interior positions. Once the
    // requested grid itself is exhausted the interpolation residual is zero.
    Require(!all.empty()&&*all.rbegin()<size,"invalid theta guard indices");return std::vector<size_t>(all.begin(),all.end());
}
std::vector<double> Angles(const std::vector<double>& theta,const std::vector<size_t>& ids){std::vector<double> x;for(size_t i:ids)x.push_back(theta.at(i));return x;}
Samples Support(const Samples& s,const std::vector<size_t>& evaluated,const std::vector<size_t>& knots) {
    Samples result(8);for(size_t k:knots){size_t row=std::lower_bound(evaluated.begin(),evaluated.end(),k)-evaluated.begin();Require(row<evaluated.size()&&evaluated[row]==k,"missing support node");
        for(int seed=0;seed<8;++seed)result[seed].push_back(s[seed][row]);}return result;
}
}

namespace { double PhysicalDepthBound(const Samples&,const Samples&,const Matrix&,bool,size_t,bool,const std::vector<bool>* = nullptr); }
#include "FullAutoIntegrals.inc"
#include "FullAutoAdaptive.inc"
#include "FullAutoGO.inc"
#include "FullAutoPhysics.inc"
#include "FullAutoWindow.inc"

int Run(const ArgPP& args,const RunConfig& config,int argc,const char* argv[],double maximumEdge,double maximumDiameter,double volume,bool nonconvex,bool bodyXZMirror) {
    std::unique_ptr<Engine> controller(new Engine(args,config));controller->Init(argc,argv,maximumEdge,maximumDiameter,volume,nonconvex);
    controller->bodyXZMirror=bodyXZMirror;
    Require(controller->go||controller->mirrorPolicy!="on"||!controller->symmetryChecks||bodyXZMirror,
            "geometry has no verified body xz reflection; use full gamma");
    if(args.IsCatched("fullauto_check_resume")||args.IsCatched("fullauto_extend_rounds")){
        Require(Read(controller->root+"/configuration.txt")==controller->signature+"\n",
                "resume configuration differs from the original");
        if(args.IsCatched("fullauto_check_resume")){
            std::cout<<"resume configuration verified: "<<controller->signature
                     <<" base_max_rounds="<<controller->baseRoundLimit<<" max_rounds="<<controller->roundLimit<<'\n';
            return 0;
        }
    }
    Lock lock(controller->root+"/controller.lock");
    if(controller->relocation.verifyOnly){
        // No publication, sampling or checkpoint write on the check path.
        const auto& root=controller->root;
        FullAutoMemoryStore::Store preview(root,128u<<20,root,32u<<20,FullAutoMemoryStore::ExtOutput(root));
        preview.RelocateFrom(controller->relocation.sourceRoot);
        Require(preview.Restore(root+"/fullauto_checkpoint.bin")==controller->signature+"\n","relocation checkpoint identity mismatch");
        Require(preview.IsDirectory(root+"/jobs")&&preview.Stats().files>0,"empty relocation store");
        std::cout<<"relocation verified: "<<controller->signature<<" files="<<preview.Stats().files
                 <<" adaptive="<<preview.Exists(root+"/adaptive_checkpoint.tsv")<<'\n';
        return 0;
    }
    std::unique_ptr<Lock> refinementLock;
    if(controller->refinementWindow){PrepareRefinementWindow(*controller);refinementLock.reset(new Lock(controller->root+"/controller.lock"));}
    controller->ConfigureMemoryStorage();
    const std::string identity=controller->root+"/configuration.txt";
    controller->ConfigureIndex(!Exists(identity));
    if(Exists(identity))Require(Read(identity)==controller->signature+"\n","resume inputs/binary/environment changed; choose a new output directory");else Atomic(identity,controller->signature+"\n");
    if(controller->config.useGpu&&controller->coherent&&controller->compatibleHash.empty())
        controller->Record(controller->root+"/coherent_cuda_planning_v1.txt","1\n");
    controller->RecordFinalChecksPolicy();
    if(!controller->automaticGpuWorkersReport.empty())
        controller->Record(controller->root+"/gpu_workers_decision.json",controller->automaticGpuWorkersReport);
    controller->Record(controller->root+"/worker_output_policy.json",
        "{\"policy\":\"no-duplicate-worker-text-v1\",\"new_workers_only\":true,"
        "\"omitted\":[\"*_log.txt\",\"*_out.txt\"],\"stdout_preserved\":true,"
        "\"matrices_and_integrals_preserved\":true,\"checkpoint_graph_preserved\":true,"
        "\"existing_files_deleted\":false}");
    // A legacy audit may have committed native blocks but never assembled or
    // inspected its holdout. Preserve that reserved namespace during the
    // verified controller upgrade, only while the production sources agree.
    if(!controller->compatibleHash.empty()&&!Exists(controller->root+"/independent_audit_reservation.tsv")
        &&Exists(controller->root+"/adaptive_checkpoint.tsv")&&Exists(controller->root+"/fullauto_status.json")
        &&Exists(controller->root+"/final_stage_sources.tsv")){
        const auto status=CompactJson(Read(controller->root+"/fullauto_status.json"));
        if(status.find("\"status\":\"validating\"")!=std::string::npos){
            std::istringstream saved(Read(controller->root+"/adaptive_checkpoint.tsv"));int version=0;std::string hash,signature,phase;int round=0,streak=0;unsigned serial=0;
            saved>>version>>hash;std::string header;std::getline(saved,header);std::getline(saved,header);std::istringstream fields(header);fields>>signature>>phase>>round>>streak;
            if(version>=3&&signature==controller->signature&&streak>=controller->stablePasses&&(saved>>serial)&&serial>0
                &&!Exists(controller->root+"/independent_final_validation_serial"+Number(serial-1)+".json")){
                controller->pendingLegacyAuditSerial=serial-1;controller->pendingLegacyAuditRound=round;
                controller->pendingLegacyAuditSources=Hash(Read(controller->root+"/final_stage_sources.tsv"));
            }
        }
    }
    if(!controller->compatibleHash.empty()){
        const std::string previous=controller->root+"/fullauto_parameters.before_compatible_resume.json";
        if(!Exists(previous))Atomic(previous,Read(controller->root+"/fullauto_parameters.json"));
        controller->Record(controller->root+"/binary_compatibility_resume.json",
            "{\"reason\":\"verified native-kernel compatibility; local independent audit and bounded CUDA workspace\",\"origin_executable\":"+Quoted(controller->compatibleBinary)
            +",\"origin_binary_fnv1a64\":"+Quoted(controller->compatibleHash)+",\"executable\":"+Quoted(controller->exe)
            +",\"certified_cutoff_sources\":"+Number(controller->certifiedCutoffSources.size())
            +",\"binary_fnv1a64\":"+Quoted(controller->binaryHash)+"}");
    }
    char originalDirectory[4096];Require(getcwd(originalDirectory,sizeof(originalDirectory))!=nullptr,"cannot capture original working directory");
    std::ostringstream replay;replay<<"{\"schema\":1,\"executable\":"<<Quoted(controller->exe)<<",\"cwd\":"<<Quoted(originalDirectory)<<",\"argv\":[";
    for(int i=1;i<argc;++i)replay<<(i>1?",":"")<<Quoted(argv[i]);
    replay<<"],\"environment\":{";
    bool firstVariable=true;
    for(char** variable=environ;*variable;++variable){std::string value=*variable;const auto equal=value.find('=');const auto name=value.substr(0,equal);
        if(name.compare(0,4,"MBS_")!=0&&name!="CUDA_VISIBLE_DEVICES"&&name!="LD_LIBRARY_PATH"&&name!="OMP_NUM_THREADS")continue;
        replay<<(firstVariable?"":",")<<Quoted(name)<<':'<<Quoted(value.substr(equal+1));firstVariable=false;}
    replay<<"}}";
    const std::string commandFile=controller->root+"/controller_command.json";
    // Environment iteration order is not stable across exec/reboots. Keep
    // the original JSON; signature validation checks result-affecting values.
    if(!Exists(commandFile))Atomic(commandFile,replay.str());
    if(!controller->compatibleHash.empty())Atomic(controller->root+"/controller_resume_command.json",replay.str());
    if(controller->relocation.Active())
        controller->Record(controller->root+"/relocation_resume.json",
            "{\"source_host\":"+Quoted(controller->relocation.sourceHost)
            +",\"source_root\":"+Quoted(controller->relocation.sourceRoot)
            +",\"output\":"+Quoted(controller->root)+",\"dispatch_gpu\":"+Quoted(controller->WorkerGpus().front())
            +",\"signature\":"+Quoted(controller->signature)+",\"target_binary\":"+Quoted(controller->binaryHash)+"}");
    if(controller->peerDispatchResume)
        controller->Record(controller->root+"/gpu_dispatch_resume.json",
            "{\"policy\":\"certified-single-peer-v1\",\"source_gpu\":"+Quoted(controller->gpus.front())
            +",\"dispatch_gpu\":"+Quoted(controller->WorkerGpus().front())
            +",\"signature\":"+Quoted(controller->signature)
            +",\"profiles_match\":true,\"configuration_preserved\":true,\"native_blocks_deleted\":0}");
    if(controller->legacyProjectedShadowIdentity)
        controller->Record(controller->root+"/legacy_shadow_resume.json",
            "{\"policy\":\"certified-implicit-projected-v1\",\"model\":\"projected\","
            "\"configuration_preserved\":true,\"worker_recipe_preserved\":true,"
            "\"exact_binary_pair_verified\":true,\"native_blocks_deleted\":0}");
    signal(SIGTERM,StopWorkers);signal(SIGINT,StopWorkers);
    for(;;){Engine& e=*controller;
        if(e.go){e.PrepareGOCutoffs();e.PrepareGOMirror();}
        e.Record(e.root+"/explicit_options.json",e.requestedOptions);e.Record(e.root+"/fullauto_parameters.json",e.Parameters("{}"));
        WriteGrid(e.root+"/requested_theta.csv",e.theta);Directory(e.root+"/jobs");
        try {
            PrepareDepthStartup(e);if(!SelectAutomaticDepth(e)){e.FinishMemoryRun();return 4;}e.Record(e.root+"/fullauto_parameters.json",e.Parameters("{}"));
            const int result=e.go?RunGO(e):RunAdaptive(e);
            if(!PromoteAutomaticDepth(e,result)){e.FinishMemoryRun(result==0);return result;}
        }catch(const CheckpointYield&) {
            // The on-disk generation is already durable. Leave public accuracy
            // and status unchanged, so a resumption can continue normally.
            std::cerr<<"fullauto: yielded GPU after checkpoint in "<<e.root<<std::endl;
            return 75;
        }catch(...) {
            const auto failure=std::current_exception();
            try{
            if(Exists(e.root+"/fullauto_status.json")){std::string text=Read(e.root+"/fullauto_status.json");const size_t key=text.find("\"status\":\"");
                if(key!=std::string::npos){const size_t begin=key+10,end=text.find('"',begin);text.replace(begin,end-begin,"failed");Atomic(e.root+"/fullauto_status.json",text);}}
            else e.State("failed",0,{},0,0,0,0);
            e.FinishMemoryRun();
            }catch(const std::exception& saving){std::cerr<<"fullauto: failed-state publication was not completed: "<<saving.what()<<'\n';}
            std::rethrow_exception(failure);
        }
        const bool wasMemory=e.memoryMode,wasBtrfs=e.btrfsOutput;const int interval=e.checkpointInterval;const double checkpointAt=e.memoryCheckpointAt;
        const size_t checkpointCount=e.memoryCheckpoints;
        auto workingStore=std::move(e.memoryStore);auto workingScope=std::move(e.memoryScope);
        auto workingGpuChunkCaps=std::move(e.gpuChunkRetryCaps);
        controller.reset(new Engine(args,config));controller->Init(argc,argv,maximumEdge,maximumDiameter,volume,nonconvex);
        controller->gpuChunkRetryCaps=std::move(workingGpuChunkCaps);
        if(wasMemory){controller->memoryMode=true;controller->btrfsOutput=wasBtrfs;controller->checkpointInterval=interval;controller->memoryCheckpointAt=checkpointAt;
            controller->memoryCheckpoints=checkpointCount;controller->memoryStore=std::move(workingStore);controller->memoryScope=std::move(workingScope);
            controller->ConfigureIndex(false);}
        if(controller->refinementWindow)PrepareRefinementWindow(*controller);
    }
}
}
