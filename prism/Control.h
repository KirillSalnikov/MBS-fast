#pragma once
#include "Diagnostics.h"
#include "AzimuthOrbit.h"
#include <chrono>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <unistd.h>
#include <fcntl.h>
#include <sys/file.h>
#include <omp.h>
#ifndef MBS_REV
#define MBS_REV "local"
#endif
namespace mbsprism {
namespace fs=std::filesystem;
constexpr char femRevision[]="d4270f59fe30cb431b6985104ebce8766d28e39a";
constexpr char tileRelease[]="26c844a49777df5b6f0e0dcb50fa2043a9cc1a7a";
constexpr char solver[]="MBS-fast / FEM projected pairs";
constexpr char scheme[]="fem-ice-direct-4";
inline void check(bool valid,const std::string& msg){if(!valid)throw std::runtime_error(msg);}
inline std::string str(double value){
    check(std::isfinite(value),"nonfinite input or output");
    std::ostringstream s;s<<std::setprecision(17)<<value;return s.str();
}
inline std::string yes(bool b){return b?"true":"false";}
inline std::string quote(const std::string& s){
    std::string x="\"";
    for(unsigned char c:s){
        check(c>=32,"control character");
        if(c=='"'||c=='\\')x+='\\';
        x+=c;
    }
    return x+'"';
}
inline uint64_t hashData(const char* x,size_t n){
    uint64_t h=14695981039346656037ull;
    for(size_t j=0;j<n;++j){h^=static_cast<uint8_t>(x[j]);h*=1099511628211ull;}
    return h;
}
inline std::string digest(const std::string& s){
    std::ostringstream r;r<<std::hex<<std::setw(16)<<std::setfill('0')<<hashData(s.data(),s.size());return r.str();
}
inline std::string numbers(const Counts& a){
    return "["+std::to_string(a[0])+","+std::to_string(a[1])+","+std::to_string(a[2])+","+std::to_string(a[3])+"]";
}
inline bool dyadic(int n){return n>0&&(n&(n-1))==0;}
inline double unixTime(){return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();}
inline double monotonic(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
struct Options {
    double H=0.,D=0.,lambda=0.,re=0.,im=0.,epsilon=0.,a=0.,b=180.,tau=0.;
    int kind=1; std::string file;
    int start=6,maxDepth=28,phi=32,seed=82091,cap=4194304,bins=128,rounds=512,threads=0;
    int tile=1024,checkpointSeconds=0,memory=1024,grid=0;
    bool tail=false;
    int batchLimit=0;
    bool joinDepth=false,shortPilot=false,independentDepth=false;
    bool uniformAzimuth=false;
    bool classicAzimuth=false;
    bool angleControl=false;
    bool pairMiddle=false;
    bool pairRear=false;
    bool angleGroups=false;
    bool angleAuto=false;
    bool orientationAuto=false;
    bool facetPower=false;
    bool fieldBlocks=false;
    bool phaseGroups=false;
    int azimuthSpan=0;
    bool mixed=true,cpu=false,checkpoint=false,finalChecks=true,explicitStart=false;
    fs::path out,importTiles;
    std::string priorIdentity;
    std::vector<double> explicitAngles;
    std::string readGrid(const std::string& path){
        check(fs::is_regular_file(path)&&fs::file_size(path)<=64u*1024u*1024u,
              "expected a regular theta file up to 64 MiB");
        std::ifstream in(path);
        check(bool(in),"cannot open the theta grid");
        std::string line,canonical;
        while(std::getline(in,line)){
            const auto comment=line.find('#');
            if(comment!=std::string::npos)line.resize(comment);
            std::istringstream row(line);
            row>>std::ws;
            if(row.eof())continue;
            double v=0.;
            check(bool(row>>v)&&std::isfinite(v)&&v>=0.&&v<=180.,
                  "expected one angle in degrees per line in [0,180]");
            row>>std::ws;
            check(row.eof(),"unexpected column in theta grid");
            check(explicitAngles.size()<1000000 &&
                  (explicitAngles.empty()||explicitAngles.back()<v),"expected strictly increasing theta grid up to 1000000 rows");
            explicitAngles.push_back(v);
            canonical+=str(v)+"\n";
        }
        check(in.eof()&&!explicitAngles.empty(),"empty or unreadable theta grid");
        return digest(canonical);
    }
    std::string identity,invocation;
    // A short n:n+2 test can miss a family returning after several facet
    // encounters. In an optically thin rear cone, test against the requested
    // ceiling. This bounds the comparison depth, not the physical series.
    double span()const{
        if(kind==2){
            const double cap=std::sqrt(3.)*.25*std::tan(62.*pi/180.)*D;
            return std::max(std::hypot(H,D),std::hypot(H+cap,D*.5));
        }
        return kind==1?std::hypot(H,D):D;
    }
    AzimuthOrbit orbit()const{return AzimuthOrbit::forKind(kind);}
    int beta()const{return orbit().horizontal?2:1;}
    int gamma()const{return orbit().order;}
    const char* habit()const{
        switch(kind){
            case 2:return "bullet";
            case 4:return "droxtal";
            case 0:return "arb";
            default:return H<D?"plate":"column";
        }
    }
    double transverseOpticalDepth()const{return opticalDepth(im,D,lambda);}
    bool useCeiling()const{
        return !explicitStart && b>=175. && maxDepth>20 && transverseOpticalDepth()<.1;
    }
    // A starting hint for the optically thin ice series. These are ratios
    // to the wavelength in the ambient medium, not equivalent radii. Do not
    // change the requested depth, budgets or acceptance test for other jobs.
    int iceStart() const {
        if(!tail || explicitStart || (kind!=2 && kind!=4) ||
           epsilon>.01 || transverseOpticalDepth()>=.1 || re<1.30 || re>1.33)return 0;
        // A sparse file may contain the same demanding directions as a
        // full grid, but stop just short of the pole. Inspect the actual
        // penultimate angle if the last one is exactly 180 degrees.
        if(!(explicitAngles.empty() && b==180.) && !containsRearAngles())return 0;
        if(kind==4 && D/lambda>=200.)return 40;
        if(kind==2 && H/lambda>=170.)return 64;
        return 0;
    }
    int depthFloor()const{
        const int base=std::min(maxDepth,b>=145.?18:6);
        if(tail && kind==1 && D>8.*H && b>=175.)return 96;
        if(const int hint=iceStart())return std::min(maxDepth,hint);
        if(tail)return transverseOpticalDepth()<.1?26:18;
        return useCeiling()?std::max(base,maxDepth-2):base;
    }
    // Evaluate the last block of direct angles first on the two mesh
    // families with late depth increases near the backward pole. Keep the
    // original tile boundaries. Include the preceding tile if fewer than
    // 33 rows remain, so the narrow rear cone is checked early too.
    int firstThetaIndex() const {
        if(!tail || checkpoint || (kind!=2 && kind!=4) || b!=180. ||
           !explicitAngles.empty() || grid<=tile)return 0;
        return std::max(0,grid-33)/tile*tile;
    }
    int thetaIndex(int ordinal)const{return (firstThetaIndex()+ordinal)%grid;}
    int blockEnd(int first,int limit)const{
        const int pivot=firstThetaIndex();
        return std::min(first+limit,first<pivot?pivot:grid);
    }
    int reference(int n)const{
        if(!tail)return n+2;
        return n>=192?256:n>=160?224:192;
    }
    int nextDepth(int n)const{
        if(!tail)return n+2;
        for(int candidate:{26,40,64,96,128,160,192})
            if(candidate>n)return std::min(maxDepth,candidate);
        return maxDepth;
    }
    double depthBudget()const{return .25*epsilon;}
    double reserve()const{return .2744140625*epsilon;}
    // Do not consume the whole interpolation allowance merely because
    // every output row is direct. Keep extra room for independent shifts
    // on a dense rear cone. This is not a familywise confidence guarantee.
    double statBudget()const{return (b>=145.?.40:.53)*epsilon;}
    bool shareTrace(const Model& m)const{
        // The large-plate cost is often in the higher corrections. A
        // low-prefix barrier needlessly delays those separate refinements.
        return m.meshControl || (tail && epsilon==.01 && m.beamAzimuth() &&
               m.depth<=40 && (kind==2 || kind==4 || (kind==1 && H>=D)));
    }
    // At fixed depth a row can advance each of its four dyadic prefixes
    // from 128 to cap at most log2(cap/128) times. A shared trace can
    // require extra controller passes. Leave enough passes for ordinary
    // refinement of all remaining tiles at the current depth and width.
    bool canGroupPrefixes(int used,int completed,int tileWidth)const{
        int passes=1;
        for(int n=128;n<cap;n*=2)passes+=4;
        const auto tiles=(grid-completed+tileWidth-1)/tileWidth;
        return rounds-used>int64_t(tiles)*passes;
    }
    // With both increments coupled, do not stop a guided mesh detector
    // before its low prefix is long enough to reuse its two anchors.
    static constexpr int angularMinimum=2048;
    int guidedStart(const Model& m)const{
        // On dense grids eight short shifts occasionally agree before
        // the first level resolves the broad side-scattering lobes.
        if(epsilon>.01 || !m.beamAzimuth())return 1024;
        if(!m.mesh())return std::min(cap,8192);
        // A selected common guide can correlate deceptively quiet
        // neighbouring rows. The adaptive survey may change its choice
        // with hardware timings. Protect both candidates identically,
        // before any production value is observed.
        if(orientationAuto && m.meshControl)return std::min(cap,2*angularMinimum);
        if(pairMiddle && !angleAuto && m.meshControl)return std::min(cap,angularMinimum);
        return m.resolvedControl ? std::min(cap,4096) : 1024;
    }
    // A group index is a function of the physical angle alone. Never
    // recenter the density on the list of detectors still being refined.
    // This also keeps angular-control anchors paired across memory retries.
    std::vector<double> fieldCenters(const Model& m,const std::vector<double>& x)const{
        if(!azimuthSpan || !m.beamAzimuth(x))return {};
        const double steps=m.groupIntervals();
        if(!std::isfinite(steps) || steps<=0.)
            throw std::invalid_argument("invalid angular scale for the beam proposal");
        const double dx=180./steps;
        std::vector<double> ans(x.size(),-1.);
        for(size_t h=0;h<x.size();++h)if(m.guides(x[h])){
            const double start=std::floor(std::round(x[h]/dx)/azimuthSpan)*azimuthSpan;
            ans[h]=std::clamp(dx*(start+.5*(azimuthSpan-1)),m.beamFirst(),m.beamLast());
        }
        return ans;
    }
    Counts firstSample(const Model& m,double theta)const{
        // Extend just the cheap prefix. The three corrections and the
        // depth pilot keep their independent starting budgets.
        const bool pole=m.basalPole() && theta==180. && epsilon<=.01;
        const int base=pole ? std::min(cap,8192) : m.guides(theta) ? guidedStart(m) : 1024;
        return {base,128,128,128};
    }
    double angle(int j)const{
        if(!explicitAngles.empty())return explicitAngles[j];
        return j==0?a:j==grid-1?b:a+(b-a)*j/(grid-1);
    }
    bool containsRearAngles()const{
        if(b<175. || a==180.)return false;
        // A sparse explicit grid can jump straight from the side to the pole.
        const int n=explicitAngles.empty()?grid:int(explicitAngles.size());
        const int last=n-1-int(b==180.);
        return last>=0 && angle(last)>=175.;
    }
    Model model(int n,bool pilot=false)const{
        // Screened depth captures strong returning paths before the expensive
        // unscreened difference. Equal-prefix subtraction keeps the fine target.
        const int middle=n>=24?24:std::min(n,12);
        Model m{H,D,lambda,re,im,tau,statBudget(),std::min(n,6),middle,n,reference(n),
                phi,(tail&&pilot?0:bins),seed+(pilot?131071:0),cap,mixed,cpu,joinDepth,kind,file,batchLimit};
        m.guideAzimuth=tail && !uniformAzimuth && !classicAzimuth;
        if(m.beamAzimuth()){
            // Move the resolved paths out of the expensive middle correction.
            // Choose the ladder before any pilot samples or tile selection.
            if(m.largeFacetedIce() && middle>=10){
                m.low=10;
                m.resolvedControl=true;
                // Long, weakly absorbing columns have important paths beyond
                // order ten. Capture them before taking paired differences.
                // Do this once per depth, independently of the active angles.
                if(kind==1 && H>=1.5*D && n>=64 && epsilon<=.01 && tau==1.e-7){
                    m.columnControl=true;
                    m.low=18;
                    m.middle=36;
                }
            }
            // A sparse file may jump over the entire interval.
            int first=0,last=grid;
            while(first<last){
                const int mid=first+(last-first)/2;
                if(angle(mid)<m.beamFirst())first=mid+1;else last=mid;
            }
            m.guideAzimuth=first<grid && m.guides(angle(first));
            if(m.guideAzimuth && angle(first)>m.apertureLast)m.apertureLast=-1.;
            // Choose this once from the entire requested grid, before the
            // depth pilot. Late narrow peaks in convex files can otherwise
            // enter the field without entering the detector proposal. Keep
            // the same screen and proposal in all paired prefix differences.
            if(m.guideAzimuth && kind==0 && n>=24 && epsilon<=.01 &&
               m.largeClearIce() && D>=256.*lambda && tau==1.e-7){
                m.low=12;
                m.meshControl=true;
                m.angleGroups=angleGroups;
            }
        }
        m.angleAuto=angleAuto;
        m.facetPower=facetPower;
        m.fieldBlocks=fieldBlocks;
        m.phaseGroups=phaseGroups;
        m.previewAzimuth=tail && !pilot && !uniformAzimuth && !classicAzimuth;
        return m;
    }
    Options(int argc,char**argv){
        bool customTile=false, resized=false;int symBeta=0, symGamma=0;
        bool enabled=false,coherent=false,solid=false,symmetry=false,wave=false,material=false;
        std::set<std::string> seen;
        std::string sig=std::string(scheme)+" "+femRevision+" "+MBS_REV;
        const auto prefixBytes=sig.size();
        invocation="[";
        for(int i=1;i<argc;++i){
            const int pos=i;
            const std::string k=argv[i];
            check(seen.insert(k).second,"duplicate option "+k);
            auto text=[&](){check(++i<argc,"missing argument to "+k);return std::string(argv[i]);};
            auto real=[&](){auto x=text();size_t l=0;double v=std::stod(x,&l);
                check(l==x.size()&&std::isfinite(v),"invalid number for "+k);return v;};
            auto integer=[&](int lo,int hi){double x=real();check(x>=lo&&x<=hi&&int(x)==x,"invalid integer for "+k);return int(x);};
            auto require=[&](const std::string& value){check(text()==value,"expected "+k+" "+value);};
            if(k=="--prism-fem")enabled=true;
            else if(k=="--prism-depth-tail")tail=true;
            else if(k=="--method"){require("po");coherent=true;}
            else if(k=="--backend"){auto v=text();check(v=="cpu"||v=="cuda","invalid backend");cpu=v=="cpu";}
            else if(k=="--particle"){
                check(!solid,"specify only one particle");
                kind=integer(1,4);
                if(kind==1||kind==2){H=real();D=real();}
                else {
                    check(kind==4,"expected a solid column, plate, bullet or droxtal");
                    check(real()==32.35&&real()==71.81,"expected standard droxtal facet angles");
                    D=2.*real();
                }
                solid=true;
            }
            else if(k=="--particle-file"){
                check(!solid,"specify only one particle");
                kind=0;file=text();solid=true;
                check(fs::is_regular_file(file)&&fs::file_size(file)<=1024*1024,"invalid convex mesh file");
                std::ifstream in(file,std::ios::binary);
                std::ostringstream bytes;bytes<<in.rdbuf();
                check(in.good()&&bytes.str().size()==fs::file_size(file),"cannot read mesh");
                sig+=" mesh="+digest(bytes.str());
            }
            else if(k=="--resize-dmax-um"){resized=true;D=real();}
            else if(k=="--symmetry"){symBeta=integer(1,2);symGamma=integer(1,6);symmetry=true;}
            else if(k=="--wavelength-um"){lambda=real();wave=true;}
            else if(k=="--ri"){re=real();im=real();material=true;}
            else if(k=="--fullauto")epsilon=real();
            else if(k=="--fullauto-theta-range"){a=real();b=real();}
            else if(k=="--theta-grid-file")sig+=" theta-values="+readGrid(text());
            else if(k=="--fullauto-depth-percent")integer(25,25);
            else if(k=="--fullauto-depth-start"){start=integer(6,28);explicitStart=true;}
            else if(k=="--fullauto-depth-max")maxDepth=integer(6,192);
            else if(k=="--fullauto-depth-search")require("on");
            else if(k=="--fullauto-cutoffs")require("staged");
            else if(k=="--fullauto-symmetry-checks")require("off");
            else if(k=="--fullauto-rotation-symmetry")require("off");
            else if(k=="--fullauto-mirror")require(kind==0?"off":"auto");
            else if(k=="--fullauto-resources")require("off");
            else if(k=="--fullauto-workers")require("persistent");
            else if(k=="--fullauto-trace-backend")require("cuda");
            else if(k=="--fullauto-final-checks"){
                auto v=text();check(v=="on"||v=="off","expected on or off");finalChecks=v=="on";
            }
            else if(k=="--fullauto-final-audit")require("off");
            else if(k=="--fullauto-max-rounds")rounds=integer(1,65536);
            else if(k=="--fullauto-memory-mib")memory=integer(512,1048576);
            else if(k=="--fullauto-checkpoint-seconds")checkpointSeconds=integer(0,86400);
            else if(k=="--fullauto-gpus")require("0");
            else if(k=="--fullauto-dispatch-threads"||k=="--threads"){
                auto v=integer(1,1024);check(!threads||v==threads,"inconsistent thread limits");threads=v;
            }
            else if(k=="--phi-points")phi=integer(4,256);
            else if(k=="--pair-control")bins=integer(8,128);
            else if(k=="--prism-seed")seed=integer(0,2000000000);
            else if(k=="--max-orientations")cap=integer(1024,16777216);
            else if(k=="--trace-cutoff-jones")tau=real();
            else if(k=="--prism-precision"){auto v=text();check(v=="double"||v=="mixed","precision");mixed=v=="mixed";}
            else if(k=="--batch")batchLimit=integer(1,4096);
            else if(k=="--prism-tile"){tile=integer(1,8192);customTile=true;}
            else if(k=="--prism-independent-depth")independentDepth=true;
            else if(k=="--prism-uniform-azimuth")uniformAzimuth=true;
            else if(k=="--prism-angle-control")angleControl=true;
            else if(k=="--prism-angle-auto")angleAuto=true;
            else if(k=="--prism-auto-orientations")orientationAuto=true;
            else if(k=="--prism-facet-power")facetPower=true;
            else if(k=="--prism-field-blocks")fieldBlocks=true;
            else if(k=="--prism-phase-groups")phaseGroups=fieldBlocks=true;
            else if(k=="--prism-azimuth-span")azimuthSpan=integer(2,256);
            else if(k=="--prism-angle-rear")pairRear=true;
            else if(k=="--prism-angle-groups")angleGroups=true;
            else if(k=="--prism-angle-levels"){
                pairMiddle=integer(1,2)==2;
                angleControl=true;
            }
            else if(k=="--prism-classic-azimuth")classicAzimuth=true;
            else if(k=="--prism-join-depth")joinDepth=true;
            else if(k=="--prism-short-pilot")shortPilot=true;
            else if(k=="--prism-import-tiles"){importTiles=text();check(!importTiles.empty(),"empty checkpoint source");}
            else if(k=="--checkpoint")checkpoint=true;
            else if(k=="--close"){}
            else if(k=="--output")out=text();
            else throw std::invalid_argument("unsupported prism option "+k);
            for(int j=pos;j<=i;++j){
                if(j>1)invocation+=",";
                invocation+=quote(argv[j]);
                if(k!="--prism-import-tiles" && k!="--output" && k!="--close" && k!="--fullauto-checkpoint-seconds" && k!="--threads" &&
                   k!="--fullauto-dispatch-threads" && k!="--fullauto-max-rounds")sig+=" "+quote(argv[j]);
            }
        }
        invocation+="]";
        check(enabled&&coherent&&solid&&symmetry&&material&&wave,"expected --prism-fem --method po with a supported shape, --symmetry, --ri and --wavelength-um");
        check(symBeta==beta() && symGamma==gamma() && (kind==0)==resized,"inconsistent shape symmetry or size");
        check(!uniformAzimuth || (tail && kind!=1),"--prism-uniform-azimuth requires an extended convex mesh run");
        check(!classicAzimuth || (tail && kind==1),"--prism-classic-azimuth requires an extended solid prism run");
        check((kind==0||kind==4||(H>0.&&D/H>=.05&&D/H<=(kind==1?24.:4.)))&&D>0.&&lambda>0.&&re>1.&&re<=4.&&im>=0.&&im<=.0005,"unsupported geometry or material");
        check(start<=maxDepth&&start%2==0&&maxDepth%2==0,"even depth interval required");
        check(tau>=0.&&tau<=1e-7&&epsilon>0.&&epsilon<=.2&&a>=0.&&a<=b&&b<=180.,"invalid cutoff, range or target");
        check(dyadic(phi)&&dyadic(cap)&&!out.empty()&&out.filename()!=".."&&out.filename()!=".","invalid phi, sample limit or output path");
        if(!explicitAngles.empty()){
            if(seen.count("--fullauto-theta-range"))
                check(a==explicitAngles.front()&&b==explicitAngles.back(),"theta range does not match the grid");
            a=explicitAngles.front();b=explicitAngles.back();
        }
        check(tail?(!explicitStart && maxDepth==192 && tau==1.e-7 && !checkpoint &&
                    checkpointSeconds==0 && importTiles.empty()):maxDepth<=28,
              "extended depth requires --prism-depth-tail --fullauto-depth-max 192 --trace-cutoff-jones 1e-7 and no checkpoint");
        // A wide, thin plate can require more than 2^22 samples on its
        // cheapest level at 180 degrees. Avoid forcing expensive reflected
        // levels to grow simply because the cheap one hit the old cap.
        if(tail && !seen.count("--max-orientations"))cap=16777216;
        if(checkpoint && !seen.count("--fullauto-checkpoint-seconds"))checkpointSeconds=300;
        if(cpu)mixed=false;
        check(!independentDepth || !(joinDepth||shortPilot),"conflicting depth transport options");
        // Apply the shared prefix only on the tested CUDA path. The projected
        // high order and its audit use identical incident quadrature. Explicit
        // feature flags can also be benchmarked one at a time.
        if(kind==1 && !cpu && mixed && !independentDepth && !joinDepth && !shortPilot && b>=145. &&
           (phi==16 || phi==32) && transverseOpticalDepth()<.1 && maxDepth>=18)
            joinDepth=shortPilot=true;
        // The diffraction kernel subtiles detectors independently. Sharing
        // a wider set of angles reuses the costly incidence traces in depth.
        if(kind!=1) {
            check(importTiles.empty()&&!joinDepth,"only solid prisms can import earlier tiles or join depth prefixes");
            shortPilot=true;
        }
        if(tail){
            // Distinct incidence panels in a convex mesh exit in walk order.
            // Compare to an extended order with the same incident light.
            shortPilot=true;
            joinDepth=!cpu && !independentDepth;
        }
        if(!cpu && !customTile && memory>=1024 && (useCeiling() || tail))tile=2048;
        if(!threads)threads=std::min(16,omp_get_max_threads());
        omp_set_num_threads(threads);
        double n=std::ceil((b-a)*pi/180.*16.*span()/lambda);
        if(explicitAngles.empty()){
            check(std::isfinite(n)&&n<=999999,"angular grid too large");
            grid=(a==b)?1:1+std::max(32,int(n));
        }else grid=static_cast<int>(explicitAngles.size());
        check(!angleControl || (epsilon==.01 && kind==0 && model(maxDepth).meshControl &&
                               cap>2048 && tile>=17 && grid>=17),
              "--prism-angle-control requires a large weakly absorbing convex file, "
              "mixed CUDA --prism-depth-tail at 1%, at least 17 detectors and a sample cap above 2048");
        check(!pairMiddle || (tile>=33 && grid>=33),
              "--prism-angle-levels 2 requires at least 33 detectors per tile and grid");
        check(!pairRear || pairMiddle,
              "--prism-angle-rear requires --prism-angle-levels 2");
        check(!angleGroups || (pairMiddle && tile>=2*model(maxDepth).groupStep()+1 &&
                               std::isfinite(model(maxDepth).groupIntervals())),
              "--prism-angle-groups requires --prism-angle-levels 2 and a tile of at least two group spans plus one");
        angleAuto|=orientationAuto;
        if(angleAuto){
            check(!angleControl && !pairRear && !angleGroups && !checkpoint,
                  "--prism-angle-auto requires a fresh run without fixed angular controls or checkpoints");
            angleControl=pairMiddle=true;
        }
        check(tile<=2048 || (pairMiddle && memory>=1024),
              "tiles above 2048 require --prism-angle-levels 2 or --prism-angle-auto and --fullauto-memory-mib >= 1024");
        check(importTiles.empty() || checkpoint,"--prism-import-tiles requires --checkpoint");
        check(!fieldBlocks || !checkpoint,"--prism-field-blocks currently requires no checkpoints");
        check(!phaseGroups || (kind!=1 && (cpu || (mixed && model(maxDepth).phi==32))),
              "--prism-phase-groups requires a convex mesh, droxtal or bullet and CPU or mixed CUDA with 32 azimuths");
        check(!azimuthSpan || (!angleAuto && !angleGroups && !checkpoint &&
                  tail && !cpu && mixed && !classicAzimuth && !uniformAzimuth && model(maxDepth).phi==32),
              "--prism-azimuth-span requires a fresh mixed CUDA depth-tail run, 32 azimuths, "
              "and no other azimuth policy or automatic angular survey");
        priorIdentity=digest(std::string(scheme)+" "+femRevision+" "+tileRelease+sig.substr(prefixBytes));
        identity=digest(sig);
    }
};

// Each angular row has its own accuracy test and four target counts.
// While some rows are only refining a correction, hold the rows that
// would start a longer low-order prefix. They can then share the next
// incidence trace. A held row keeps all four counts together, so no
// difference is ever formed against a missing lower-level prefix.
template<class RowType>
inline int groupIncidentPrefixes(const std::vector<RowType>& rows,std::vector<Counts>& targets){
    check(rows.size()==targets.size(),"inconsistent angular prefix plan");
    int next=0;
    for(size_t i=0;i<rows.size();++i)
        if(targets[i]!=rows[i].counts && (!next || targets[i][0]<next))next=targets[i][0];
    if(next<2048)return 0;
    int held=0;
    for(size_t i=0;i<rows.size();++i){
        if(targets[i][0]>next && targets[i]!=rows[i].counts){
            targets[i]=rows[i].counts;
            ++held;
        }
    }
    return held;
}
}
