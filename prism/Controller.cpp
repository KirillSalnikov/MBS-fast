#include "Publish.h"
#include <sys/stat.h>
namespace mbsprism {
volatile sig_atomic_t interrupted=0;
void stop(int){interrupted=1;}
namespace {
struct BatchStop {};
Model observed(Report& out,int n,bool pilot=false){
    auto model=out.o.model(n,pilot);
    if(!model.cpu){
        model.onIncidences=[&out](int level,int active,int first,int next,int end,bool joint){
            // With checkpoints the existing round boundary is required to
            // persist a mutually consistent set of low and high prefixes.
            if(interrupted&&!out.o.checkpoint)throw BatchStop{};
            out.progress(level,active,first,next,end,joint);
        };
    }
    return model;
}
}
static std::string patchInfo(const Timing& t){
    return ",\"facet_vertex_capacity\":"+std::to_string(t.patchLimit)+
           ",\"facet_widened_at_order\":"+std::to_string(t.widenedAt)+
           ",\"incident_batches\":"+numbers(t.batches)+",\"batch_reductions\":"+numbers(t.reductions)+
           ",\"interior_orders\":"+std::to_string(t.interiorOrders)+
           ",\"interior_reads\":"+std::to_string(t.interiorReads)+
           ",\"interior_grows\":"+std::to_string(t.interiorGrows)+
           ",\"front_capacity_reuse\":"+std::to_string(t.frontReuse)+
           ",\"front_capacity_retries\":"+std::to_string(t.frontRetries)+
           ",\"indexed_guide_batches\":"+std::to_string(t.indexedGuides)+
           ",\"split_field_batches\":"+std::to_string(t.splitFields)+
           ",\"pole_field_tiles\":"+std::to_string(t.poleTiles);
}
void Report::finish(){
    check(int(rows.size())==o.grid&&paired<=o.depthBudget()&&std::max(stat,ratio)+o.reserve()<=o.epsilon,
          "pending matrix cannot be published");
    const int pivot=o.firstThetaIndex();
    if(pivot)std::rotate(rows.begin(),rows.end()-pivot,rows.end());
    std::ostringstream data,stats,ratios,theta,plan,physicalReport;
    data<<std::setprecision(17)<<"ScAngle 2pi*dcos";
    stats<<std::setprecision(17)<<"theta_deg";
    ratios<<std::setprecision(17)<<"theta_deg";
    for(int j=0;j<16;++j){
        data<<" "<<cellLabel(j);
        stats<<",estimated95_"<<cellLabel(j)<<"_scaled_M11";
        ratios<<",estimated95_"<<cellLabel(j)<<"_over_M11";
    }
    data<<'\n';stats<<'\n';ratios<<'\n';
    theta<<std::setprecision(17);plan<<std::setprecision(17);
    plan<<"theta_deg,depth,check_depth,phi_points,seeds,low_per_seed,middle_per_seed,full_per_seed,depth_check_per_seed,scaled95,ratio95,paired_depth95,combined95,min_coherency\n";
    double power=0,cosMoment=0,minEigen=1.,maxOff=0.,area=0.;
    for(int i=0;i<o.grid;++i){
        const auto& r=rows[i];const auto& m=r.s.mean;
        check(r.theta==o.angle(i) && r.depth==depth,"misordered or stale angular row");
        const double lower=(i? .5*(rows[i-1].theta+r.theta):r.theta)*pi/180.;
        const double upper=(i+1<o.grid?.5*(r.theta+rows[i+1].theta):r.theta)*pi/180.;
        double w=4*pi*std::sin((upper+lower)*.5)*std::sin((upper-lower)*.5);
        check(std::isfinite(w)&&w>=0.,"invalid solid angle");
        area+=w;power+=m[0]*w;cosMoment+=m[0]*w*std::cos(r.theta*pi/180.);
        data<<r.theta<<" "<<w;stats<<r.theta;ratios<<r.theta;theta<<r.theta<<'\n';
        for(int j=0;j<16;++j){
            data<<" "<<m[j];stats<<","<<r.s.width[j];ratios<<","<<r.s.ratioWidth[j];
        }
        data<<'\n';stats<<'\n';ratios<<'\n';
        double e=minimumCoherency(m);minEigen=std::min(e,minEigen);maxOff=std::max(maxOff,std::abs(m[1]-m[4])/m[0]);
        plan<<r.theta<<','<<depth<<','<<o.reference(depth)<<','<<o.phi<<",8";
        for(auto n:r.counts)plan<<','<<n;
        plan<<','<<r.s.scaled<<','<<r.s.ratio<<','<<r.s.paired<<','<<r.s.worst()+o.reserve()<<','<<e<<'\n';
    }
    double exact=2*pi*(std::cos(o.a*pi/180.)-std::cos(o.b*pi/180.));
    check(std::abs(area-exact)<1.e-10&&minEigen>=-2e-10,"matrix or solid-angle validation failed");
    auto text=data.str();
    atomicFile(o.out/"theta_evaluated.csv",theta.str());
    atomicFile(o.out/"theta_support.csv",theta.str());
    atomicFile(o.out/"theta_validation.csv","");
    atomicFile(o.out/"prism_counts.csv",plan.str());
    atomicFile(o.out/"all_mueller_confidence.csv",stats.str());
    atomicFile(o.out/"normalized_mueller_confidence.csv",ratios.str());
    atomicFile(o.out/"mueller_evaluated.dat",text);
    physicalReport<<std::setprecision(17)<<"{\"status\":\"passed\",\"min_normalized_coherency_eigenvalue\":"<<minEigen
                 <<",\"max_M12_minus_M21_relative\":"<<maxOff<<",\"matrix_fnv1a64\":"<<quote(digest(text))<<"}\n";
    atomicFile(o.out/"prism_validation.json",physicalReport.str());
    if(o.grid>1)atomicFile(o.out/"angular_integrals.tsv",
       "from_deg\tto_deg\tsolid_angle_sr\tpartial_scattering_um2\tpartial_first_moment_um2\n"+
       str(o.a)+"\t"+str(o.b)+"\t"+str(area)+"\t"+str(power)+"\t"+str(cosMoment)+"\n");
    atomicFile(o.out/"final_parameters.json",status("converged")+"\n");
    atomicFile(o.out/"mueller_fullauto.dat",text);
    note("final_matrix",status("converged"));publish("converged");
    std::cout<<"converged: "<<o.grid<<" direct rows, combined95="<<std::max(stat,ratio)+o.reserve()
             <<" depth95="<<paired<<" n="<<depth<<" time="<<seconds()<<std::endl;
}

std::vector<double> pilotGrid(const Options& o){
    const int steps=o.grid-1;
    std::set<int> ids;
    for(int j=0;j<=48;j++)ids.insert(std::lround(steps*j/48.));
    for(int j=1;j<=64&&j<steps;j*=2){ids.insert(j);ids.insert(steps-j);}
    std::vector<double> theta;for(int j:ids)theta.push_back(o.angle(j));
    return theta;
}
// Limit the global screening to a small, independent pilot. Only the
// paired comparison on every output angle authorizes publication.
int selectExtended(Report& out,int first) {
    const auto& o=out.o;
    auto x=pilotGrid(o);
    // A very thin slab has families with many returns. A deeper initial
    // order here changes the cost of the pilot only, never the tolerance.
    const int initial=o.depthFloor();
    for(int n=std::max(first,initial);;n=o.nextDepth(n)) {
        out.depth=n;
        out.batches={};out.reductions={};
        out.tileStart=out.tileEnd=0;
        out.publish("depth_selection");
        auto m=observed(out,n,true);
        auto transport=make(m,x);
        std::vector<int> counts(x.size(),pilotStart);
        std::vector<Statistics> rows(x.size());
        for(;;){
            transport->fillPilot(counts,true);
            double shift=0.,upper=0.;
            size_t worst=0,changed=0;
            int samples=0;
            long long total=0;
            for(size_t i=0;i<x.size();++i){
                auto r=transport->readPilot(int(i),true);
                check(r.counts[2]==counts[i]&&r.counts[3]==counts[i],"pilot prefix length mismatch");
                rows[i]=measure(r);
                if(rows[i].change>shift){shift=rows[i].change;changed=i;}
                if(rows[i].paired>upper){upper=rows[i].paired;worst=i;}
                samples=std::max(samples,counts[i]);
                total+=counts[i];
            }
            auto targets=counts;
            const auto action=depthPilotStep(rows,o.depthBudget(),o.cap,targets);
            const auto timing=transport->timing();
            out.batches=timing.batches;out.reductions=timing.reductions;
            const bool passed=action==PilotAction::accept;
            const char* decision=passed?"accept":action==PilotAction::deepen?"shift_exceeds_budget":
                action==PilotAction::refine?"extend_uncertain_angles":"sample_limit";
            std::string extra="[";
            int active=0;
            for(size_t i=0;i<x.size();++i)if(targets[i]>counts[i]){
                if(active++)extra+=",";
                extra+=str(x[i]);
            }
            extra+="]";
            out.note("depth_trial","{\"depth\":"+std::to_string(n)+",\"reference\":"+std::to_string(m.extra)+
                     ",\"beam_azimuth\":"+yes(m.beamAzimuth(x))+
                     ",\"beam_aperture_moments\":"+yes(m.apertureGuide(x))+
                     ",\"samples_per_seed\":"+std::to_string(samples)+",\"total_theta\":"+std::to_string(x.size())+
                     ",\"angle_samples_per_seed\":"+std::to_string(total)+patchInfo(timing)+
                     ",\"paired_angle_orientations\":"+std::to_string(timing.joined)+
                     ",\"change\":"+str(shift)+",\"change_theta_deg\":"+str(x[changed])+
                     ",\"paired_depth95\":"+str(upper)+",\"theta_deg\":"+str(x[worst])+
                     ",\"depth_budget\":"+str(o.depthBudget())+",\"decision\":"+quote(decision)+
                     ",\"extend_theta_deg\":"+extra+",\"passed\":"+yes(passed)+"}");
            std::cout<<"n="<<n<<" vs "<<m.extra<<" theta="<<x[worst]<<" change="<<shift
                     <<" depth95="<<upper<<" samples="<<samples<<" extend="<<active
                     <<" decision="<<decision<<std::endl;
            if(interrupted)return 0;
            if(action==PilotAction::refine){counts.swap(targets);continue;}
            if(passed)return n;
            if(n==o.maxDepth){
                out.note("depth_pending","{\"depth\":"+std::to_string(n)+"}");
                return n; // Publication still requires a paired pass at every angle.
            }
            break;
        }
    }
}
int select(Report& out,int first){
    if(out.o.tail)return selectExtended(out,first);
    const Options& o=out.o;
    auto x=pilotGrid(o);
    // A small n to n+2 difference need not precede a small later pair.
    // For side and backward scattering the 16 -> 18 family can be dominant.
    const int lower=o.depthFloor();
    int n=o.explicitStart?first:std::max(first,lower);
    for(;;n+=2){
        check(n<=o.maxDepth,"no resolved depth within the requested interval");
        out.depth=n;
        out.contrastCount=0;out.contrast=out.contrastUpper=0.;
        out.publish("depth_selection");
        auto m=observed(out,n,true);
        auto transport=make(m,x);
        // Grow a small pilot only if its uncertainty changes the decision.
        // Every output angle still has to pass the full paired test.
        int count=std::min(o.cap,o.useCeiling()?256:(n>=14?1024:512));
        bool accept=false,provisional=false;
        for(;;){
            if(o.shortPilot)transport->fillPilot(count,true);
            else transport->fill(std::vector<Counts>(x.size(),{count,count,count,count}));
            double diff=0.,upper=0.,where=x[0];
            for(size_t i=0;i<x.size();++i){
                auto r=measure(o.shortPilot?transport->readPilot(int(i),true):transport->read(int(i)));
                if(r.paired>upper){upper=r.paired;where=x[i];}
                diff=std::max(diff,r.change);
            }
            out.note("depth_trial","{\"depth\":"+std::to_string(n)+",\"reference\":"+std::to_string(n+2)+
                     ",\"samples_per_seed\":"+std::to_string(count)+",\"total_theta\":"+std::to_string(x.size())+patchInfo(transport->timing())+
                     ",\"paired_angle_orientations\":"+std::to_string(transport->timing().joined)+
                     ",\"change\":"+str(diff)+",\"paired_depth95\":"+str(upper)+",\"theta_deg\":"+str(where)+
                     ",\"passed\":"+yes(upper<=o.depthBudget())+"}");
            std::cout<<"n="<<n<<" vs "<<n+2<<" theta="<<where<<" depth95="<<upper<<" samples="<<count<<std::endl;
            if(upper<=o.depthBudget()){accept=true;break;}
            // The first ceiling pair is only a pilot. If uncertainty, rather
            // than a resolved discrepancy, dominates, refine it in the final
            // all-angle run instead of repeating all pilot directions.
            const bool uncertain=refineOnGrid(diff,upper,o.depthBudget());
            if((o.useCeiling() && n==o.maxDepth-2 && uncertain) ||
               (n==o.maxDepth && n>=18 && o.b>=145.)){
                provisional=true;break;
            }
            if(count>=std::min(o.cap,2048)){
                provisional=uncertain && n>=18 && o.b>=145.;
                break;
            }
            if(diff>1.3*o.depthBudget() && !uncertain && (!o.useCeiling() || count>=1024))break;
            count*=2;
        }
        if(interrupted)return 0;
        if(n<lower){n=lower-2;continue;}
        if(accept||provisional||n==o.maxDepth){
            // A short paired difference is a local check. Log an independent
            // diagnostic over six orders at the pole to expose plateaus.
            // Compare common pilot shifts, never add this to the estimate.
            if(o.b==180. && n>=18 && o.transverseOpticalDepth()<.1){
                const auto ref=(o.shortPilot?transport->readPilot(int(x.size()-1),true):transport->read(int(x.size()-1))).final;
                transport.reset();
                auto probe=make(observed(out,n-6,true),std::vector<double>{180.});
                if(o.shortPilot)probe->fillPilot(count,false);
                else probe->fill(std::vector<Counts>(1,{count,count,count,count}));
                auto diff=measure((o.shortPilot?probe->readPilot(0,false):probe->read(0)).final,ref);
                out.contrastCount=count;out.contrast=diff.change;out.contrastUpper=diff.paired;
                out.note("pole_six_step","{\"theta_deg\":180,\"lower\":"+std::to_string(n-6)+
                   ",\"depth\":"+std::to_string(n)+",\"samples_per_seed\":"+std::to_string(count)+
                   ",\"change\":"+str(diff.change)+",\"upper95\":"+str(diff.paired)+"}");
            }
            if(interrupted)return 0;
            if(accept)return n;
            // A noisy pilot can fail. The final paired test remains compulsory.
            out.note("depth_pending","{\"depth\":"+std::to_string(n)+"}");
            return n;
        }
    }
}
enum class Decision { more,done,deeper,unresolved,stopped };

Decision decide(const Options& o,const Row& row,const Statistics& s,Counts& counts){
    const bool valid=physical(s.mean);
    const bool depth=s.paired<=o.depthBudget();
    const bool stable=s.worst()<=o.statBudget();
    if(stable&&depth&&valid)return Decision::done;
    Counts k=row.counts;
    auto increase=[&](int i){k[i]=std::min(2*k[i],o.cap);};
    if(!depth){
        if(rejectDepth(s,row.counts[3],o.cap,o.depthBudget()))return Decision::deeper;
        increase(3);
    }
    if(!stable||!valid){
        const auto& v=row.variation;
        // Never allow the separate depth audit to select the numerical level.
        const double largest=std::max({v[0],v[1],v[2]});
        bool changed=false;
        for(int i=0;i<3;i++)if(k[i]<o.cap&&(v[i]>=.5*largest||!valid)){
            increase(i);changed=true;
        }
        if(!changed){
            for(int i=0;i<3;i++)if(k[i]<o.cap)increase(i);
        }
    }
    for(int i=3;i>0;i--)k[i-1]=std::max(k[i-1],k[i]);
    if(k==row.counts)return Decision::unresolved;
    counts=k;return Decision::more;
}
Decision process(Report& out){
    const auto& o=out.o;
    const int done=int(out.rows.size());
    const int j=o.thetaIndex(done);
    const auto m=observed(out,out.depth);
    int end=0;
    std::vector<double> x;
    std::unique_ptr<Transport> transport;
    // The pair quadrature is stored per detector. Split only before any
    // sample is traced. Preserve the angle, seed and pilot resolution of
    // every row, and keep the remaining angles on the same global grid.
    for(;;){
        end=o.blockEnd(j,out.tileLimit);
        out.tileStart=j;out.tileEnd=end;
        out.batches={};out.reductions={};
        x.clear();
        for(int k=j;k<end;k++)x.push_back(o.angle(k));
        out.publish("evaluating",-1.,done);
        try{
            transport=make(m,x);
            break;
        }catch(const std::runtime_error& e){
            const std::string cause=e.what();
            const bool pairLimit=cause.find("facet pilot exceeds memory budget,")==0 ||
                cause.find("facet charts exceed memory budget,")==0 ||
                cause.find("pair pilot exceeds memory budget,")==0;
            if(!o.tail || o.checkpoint || !pairLimit || end-j<=1 || interrupted)throw;
            out.tileLimit=(end-j+1)/2;
            out.note("split_angle_tile","{\"first_index\":"+std::to_string(j)+
                     ",\"from_count\":"+std::to_string(end-j)+",\"to_count\":"+
                     std::to_string(out.tileLimit)+",\"reason\":"+quote(cause)+"}");
            std::cout<<"pair table: split "<<end-j<<" angles to "<<out.tileLimit
                     <<" starting at "<<j<<std::endl;
        }
    }
    const auto cp=out.prefix(j);
    bool loaded=o.checkpoint&&out.resuming&&fs::is_regular_file(cp);
    if(loaded)transport->load(cp);
    const size_t width=x.size();
    std::vector<Counts> targets;
    targets.reserve(width);
    for(double angle:x)targets.push_back(o.firstSample(m,angle));
    std::vector<Record> piece(width);
    for(;;){
        if(!loaded){
            if(out.rounds>=o.rounds){
                if(o.checkpoint && transport->timing().traced){transport->save(cp,out.seconds());out.saveIndex();}
                return Decision::unresolved;
            }
            transport->fill(targets);
            ++out.rounds;
        }
        bool more=false,badDepth=false,stuck=false;
        int remain=0;
        Counts maxima{};
        int doubtful=0,largeCount=0;
        double maxShift=0.,largeAngle=x[0],largeUpper=0.;
        double error=0.,depth=0.,worst=x[0],worstDepth=x[0];
        for(size_t i=0;i<width;++i){
            auto r=transport->read(int(i));auto s=measure(r);
            piece[i]={x[i],s,r.counts,out.depth,o.phi};
            targets[i]=r.counts;
            for(int k=0;k<4;k++)maxima[k]=std::max(maxima[k],r.counts[k]);
            if(s.worst()>error){error=s.worst();worst=x[i];}
            if(s.paired>depth){depth=s.paired;worstDepth=x[i];}
            auto decision=decide(o,r,s,targets[i]);
            if(s.paired>o.depthBudget()){
                if(decision==Decision::more)++doubtful;
                if(s.change>maxShift){
                    maxShift=s.change;largeUpper=s.paired;largeAngle=x[i];largeCount=r.counts[3];
                }
            }
            more|=decision==Decision::more;
            badDepth|=decision==Decision::deeper;
            stuck|=decision==Decision::unresolved;
            remain+=decision!=Decision::done;
        }
        auto t=transport->timing();
        out.batches=t.batches;out.reductions=t.reductions;
        out.peak=std::max(out.peak,t.peak/1048576.);
        out.note(loaded?"restored_round":"round_decision","{\"round\":"+std::to_string(out.rounds)+
          ",\"theta_index_range\":"+counted(j,end-1)+",\"theta_range\":["+str(x.front())+","+str(x.back())+
          "],\"remaining_in_tile\":"+std::to_string(remain)+",\"counts_per_seed\":"+numbers(maxima)+
          ",\"paired_depth95\":"+str(depth)+",\"theta_depth\":"+str(worstDepth)+",\"theta_stat\":"+str(worst)+
          ",\"depth_points_refining\":"+std::to_string(doubtful)+",\"depth_escalation\":"+yes(badDepth)+
          ",\"max_pending_depth_shift\":"+str(maxShift)+",\"shift_angle\":"+str(largeAngle)+
          ",\"shift_upper95\":"+str(largeUpper)+",\"shift_samples_per_seed\":"+std::to_string(largeCount)+
          ",\"target_depth\":"+std::to_string(out.depth)+",\"phi\":"+std::to_string(o.phi)+
          ",\"beam_azimuth\":"+yes(m.beamAzimuth(x))+
          ",\"beam_aperture_moments\":"+yes(m.apertureGuide(x))+
          ",\"estimated95\":"+str(error)+",\"combined_error95\":"+str(std::max(out.stat,std::max(out.ratio,error))+o.reserve()+std::max(0.,depth-o.depthBudget()))+
          ",\"output_statistics_pass\":"+yes(error<=o.statBudget())+",\"depth_pass\":"+yes(depth<=o.depthBudget())+
          ",\"statistics_pass\":"+yes(error<=o.statBudget())+",\"round_pass\":"+yes(remain==0)+
          ",\"transport_ms\":"+str(t.transport)+",\"preparation_ms\":"+str(t.preparation)+
          patchInfo(t)+
          ",\"diffraction_ms\":"+str(t.diffraction)+",\"paired_angle_orientations\":"+std::to_string(t.joined)+",\"traced\":"+std::to_string(t.traced)+"}");
        std::cout<<"round="<<out.rounds<<" theta=["<<j<<","<<end<<") remaining="<<remain
                 <<" max95="<<error<<" depth95="<<depth<<" theta="<<worst<<" depth_theta="<<worstDepth
                 <<" samples="<<numbers(maxima)<<" elapsed="<<out.seconds()<<std::endl;
        loaded=false;
        out.publish("evaluating",error,done+int(width),maxima,depth);
        if(remain==0){out.complete(piece,t);return interrupted?Decision::stopped:Decision::done;}
        if(o.checkpoint&&(interrupted||stuck||out.seconds()-out.lastWrite>=o.checkpointSeconds)){
            transport->save(cp,out.seconds());out.saveIndex();out.lastWrite=out.seconds();
        }
        if(interrupted)return Decision::stopped;
        if(badDepth)return Decision::deeper;
        if(stuck||!more)return Decision::unresolved;
    }
}
int run(Report& out){
    const auto& o=out.o;
    if(!out.resuming||!out.depth){
        // A crash during a long depth pilot must remain restartable without
        // ever promoting a partially checked candidate into an output depth.
        out.depth=0;
        out.saveIndex();
        out.depth=select(out,o.start);
        if(!out.depth){out.depth=o.start;out.publish("stopped");return 130;}
        out.saveIndex();
    }
    while(int(out.rows.size())<o.grid){
        auto d=process(out);
        if(d==Decision::stopped){out.publish("stopped",-1.,int(out.rows.size()));return 130;}
        if(d==Decision::unresolved){out.publish("unresolved");return 3;}
        if(d==Decision::deeper){
            if(out.depth==o.maxDepth){out.publish("depth_unresolved");return 3;}
            const int first=o.nextDepth(out.depth);
            out.note("depth_restart","{\"from_depth\":"+std::to_string(out.depth)+
                     ",\"next_trial_depth\":"+std::to_string(first)+
                     ",\"discarded_rows\":"+std::to_string(out.rows.size())+"}");
            out.rows.clear();out.maxima={};out.stat=out.ratio=out.paired=0.;
            int next=select(out,first);
            if(!next){out.publish("stopped");return 130;}
            out.depth=next;
            out.saveIndex();
        }
    }
    out.finish();
    return 0;
}
}
int main(int argc,char**argv){
    using namespace mbsprism;
    if(argc==2&&std::string(argv[1])=="--version"){
        std::cout<<solver<<" "<<MBS_REV<<" FEM "<<femRevision<<" schema "<<scheme<<'\n';return 0;
    }
    try{
        umask(0077);
        std::signal(SIGINT,stop);std::signal(SIGTERM,stop);
        Options options(argc,argv);
        Report report(options);
        try{return run(report);}
        catch(const BatchStop&){report.publish("stopped",-1.,int(report.rows.size()));return 130;}
        catch(const std::exception& e){report.publish("failed");throw;}
    }catch(const std::exception& e){std::cerr<<"prism-fem: "<<e.what()<<'\n';return 2;}
}
