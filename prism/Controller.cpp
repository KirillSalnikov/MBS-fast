#include "Publish.h"
#include "AngularControl.h"
#include "AngularSurvey.h"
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
           ",\"block_field_evaluations\":"+std::to_string(t.arcNodes)+
           ",\"block_field_targets\":"+std::to_string(t.arcTargets)+
           ",\"window_evaluations\":"+std::to_string(t.windowNodes)+
           ",\"window_targets\":"+std::to_string(t.windowTargets)+
           ",\"stencil_evaluations\":"+std::to_string(t.pivotNodes)+
           ",\"stencil_targets\":"+std::to_string(t.pivotTargets)+
           ",\"phase_equivalent_apertures\":"+std::to_string(t.phaseBase)+
           ",\"phase_evaluated_apertures\":"+std::to_string(t.phaseEvaluated)+
           ",\"phase_groups\":"+std::to_string(t.phaseGroups)+
           ",\"pole_field_tiles\":"+std::to_string(t.poleTiles);
}
void Report::finish(){
    check(int(rows.size())==o.grid&&paired<=o.depthBudget()&&std::max(stat,ratio)+o.reserve()<=o.epsilon,
          "pending matrix cannot be published");
    const int pivot=o.firstThetaIndex();
    check(!o.angleControl || support.size()==rows.size(),"incomplete angular support");
    if(pivot && o.angleControl)std::rotate(support.begin(),support.end()-pivot,support.end());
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
    if(o.angleControl){
        std::ostringstream aux;
        aux<<std::setprecision(17)<<"theta_deg,low_used_per_seed,low_evaluated_per_seed,"
             "low_target_per_seed,left_theta_deg,right_theta_deg,right_weight";
        if(o.pairMiddle)aux<<",middle_used_per_seed,middle_evaluated_per_seed,middle_target_per_seed";
        if(o.angleGroups)aux<<",center_theta_deg,center_fraction,center_low_per_seed,center_middle_per_seed";
        aux<<'\n';
        for(size_t i=0;i<rows.size();++i){
            const auto& p=support[i];
            aux<<rows[i].theta<<','<<rows[i].counts[0]<<','<<p.evaluated<<','<<p.logical
               <<','<<p.left<<','<<p.right<<','<<p.weight;
            if(o.pairMiddle)
                aux<<','<<rows[i].counts[1]<<','<<p.evaluatedMiddle<<','<<p.logicalMiddle;
            if(o.angleGroups)aux<<','<<p.center<<','<<p.centerWeight<<','<<p.centerLow<<','<<p.centerMiddle;
            aux<<'\n';
        }
        atomicFile(o.out/"prism_angular_control.csv",aux.str());
        if(o.angleAuto){
            std::string header=
                "first_index,last_index,left_theta_deg,right_theta_deg,pilot_per_seed,"
                "choice,low_divisor,middle_divisor,R_low,R_middle,R_total,worst_low,worst_middle,worst_total,"
                "raw_over_peak,ratio_over_peak,direct_work,plan_work";
            for(int j=0;j<16;++j)header+=",R_"+cellLabel(j);
            for(int j=1;j<16;++j)header+=",R_"+cellLabel(j)+"_over_M11";
            atomicFile(o.out/"prism_angular_plan.csv",header+"\n"+angularPlan.str());
        }
    }
    if(o.orientationAuto || o.azimuthSpan)
        atomicFile(o.out/"prism_orientation_plan.csv",
            "first_index,last_index,left_theta_deg,right_theta_deg,azimuth_density,"
            "center_deg,angular_fit_allowed\n"+orientationPlan.str());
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
void selectOrientations(Report& out,Transport& transport,const Model& m,
                        const std::vector<double>& x,const std::vector<Counts>& targets,
                        angular::Regions& regions){
    using Survey=angular::ProposalSurvey;
    const Survey trial(m,x,regions,out.o.span());
    const auto t=trial.screen(transport,m,x,targets,regions);
    out.commonAzimuthRows+=t.changed;
    out.skippedFitRows+=t.skipped;
    out.surveySeconds+=t.elapsed;
    const auto density=[&](size_t i){
        return t.centers.empty()?-1.:t.centers[i];
    };
    for(size_t i=0,end;i<x.size();i=end){
        end=i+1;
        while(end<x.size() && density(i)==density(end) && regions.active[i]==regions.active[end] &&
              m.guides(x[i])==m.guides(x[end]) &&
              angular::Regions::domain(m,x[i])==angular::Regions::domain(m,x[end]))++end;
        auto& csv=out.orientationPlan;
        csv<<std::setprecision(17)<<out.tileStart+i<<','<<out.tileStart+end-1<<','
           <<x[i]<<','<<x[end-1]<<','<<(density(i)>=0.?"common_beam_center":"native")<<',';
        if(density(i)>=0.)csv<<density(i);
        csv<<','<<int(regions.active[i])<<'\n';
    }
    // Per-region price forecasts are milliseconds, not speedups.
    // Both estimates of the control and the ordinary proposal use the
    // same private lattice. The full-field estimates use fresh shifts.
    const auto pair=[](const Survey::Pair& p){
        auto costs=[](const Survey::Cost& v){
            return v.valid && std::isfinite(v.base+v.shortened)?
                   "["+str(v.base)+","+str(v.shortened)+"]":std::string("null");
        };
        return "{\"short\":"+costs(p.first)+",\"long\":"+costs(p.confirmed)+
               ",\"pilot\":"+(std::isfinite(p.pilot)?str(p.pilot):"null")+"}";
    };
    std::string decisions;
    for(size_t i=0;i<t.scores.size();++i){
        const auto& z=trial.zones[i];const auto& v=t.scores[i];
        if(i)decisions+=',';
        decisions+="{\"first\":"+std::to_string(out.tileStart+z.l)+
            ",\"last\":"+std::to_string(out.tileStart+z.r)+
            ",\"witness_rows\":"+std::to_string(z.samples)+",\"compare\":"+yes(v.compare)+
            ",\"common_center\":"+yes(v.select)+",\"fit\":"+yes(v.fit)+
            ",\"native_ms\":"+pair(v.ordinary)+",\"alternative_ms\":"+pair(v.alternate)+"}";
    }
    out.note("orientation_survey","{\"first_index\":"+std::to_string(out.tileStart)+
        ",\"angles\":"+std::to_string(x.size())+",\"witness_rows\":"+std::to_string(t.witness)+
        ",\"confirmed_rows\":"+std::to_string(t.confirmed)+",\"compared_rows\":"+std::to_string(t.tested)+
        ",\"changed_rows\":"+std::to_string(t.changed)+",\"skipped_fit\":"+std::to_string(t.skipped)+
        ",\"seconds\":"+str(t.elapsed)+",\"regions\":["+decisions+"]}");
}
AngularControl selectAngularControl(Report& out,Transport& transport,const Model& m,
                                    const std::vector<double>& x,std::vector<Counts>& targets){
    const auto& o=out.o;
    if(!o.angleAuto)return AngularControl(o.angleControl,m,x,o.pairMiddle,o.pairRear);
    const auto started=out.seconds();
    const auto initial=transport.timing();
    angular::Regions regions(m,x);
    if(o.orientationAuto)selectOrientations(out,transport,m,x,targets,regions);
    angular::Plan final;
    int proposed=0,expanded=0,calibrated=0,skipped=0;
    double traceCost=0.,net=0.,confirmed=0.;
    angular::Prices prices;
    int commonLow=0,commonMiddle=0;
    double pilotCost=0.;
    int pruned=0;
    const auto logGroups=[&](const angular::Plan& plan,int n){
        auto& csv=out.angularPlan;
        csv<<std::setprecision(12);
        for(const auto& g:plan.blocks){
            csv<<out.tileStart+g.l<<','<<out.tileStart+g.r<<','<<x[g.l]<<','<<x[g.r]<<','
               <<n<<','<<(g.paired()?(n==angular::scoutStart?"probe":"paired"):"direct")
               <<','<<g.factor[0]<<','<<g.factor[1];
            for(double risk:g.risk)csv<<','<<risk;
            for(double risk:g.local)csv<<','<<risk;
            csv<<','<<g.rawRisk<<','<<g.ratioRisk<<','<<g.direct<<','<<g.forecast;
            for(double risk:g.channel){
                csv<<',';
                if(g.measured && risk>=0. && std::isfinite(risk))csv<<risk;
            }
            csv<<'\n';
        }
    };
    if(regions.count && m.cap>angular::scoutEnd){
        ScoutClock shortTime,followUp;
        auto values=transport.scout(angular::scoutStart,regions.active,0,&shortTime);
        const auto first=transport.timing();
        const double diffraction=first.diffraction-initial.diffraction;
        const double trace=first.transport+first.preparation-initial.transport-initial.preparation;
        traceCost=diffraction>0.?std::max(0.,trace)/diffraction:1.;
        angular::Planner planner(m,x,targets);
        prices=angular::Prices::estimate(m,shortTime,regions.count);
        const auto shortlist=planner.choose(regions.span,values,false,prices);
        pruned=shortlist.pruned;
        proposed=shortlist.rows;
        logGroups(shortlist,angular::scoutStart);
        const auto mask=shortlist.qualify(x.size());
        const int candidates=angular::cardinality(mask);
        net=shortlist.totalCredit()-prices.pilot(regions.count,candidates);
        pilotCost=prices.pilot(regions.count,0);
        if(proposed && net>0.){
            auto firstMask=shortlist.sample(x.size());
            const int sample=angular::cardinality(firstMask);
            // A second launch would trace the same shifts once more.
            // Only stage the long pilot if the field work that could
            // be skipped is more expensive than that extra launch.
            const bool sparse=(candidates-sample)*prices.longField>prices.fixed-prices.start;
            if(!sparse)firstMask=mask;
            calibrated=sparse?sample:0;
            expanded=angular::cardinality(firstMask);
            values.clear();
            values=transport.scout(angular::scoutEnd,firstMask,angular::scoutStart,&followUp);
            prices=angular::Prices::estimate(m,shortTime,regions.count,&followUp,expanded);
            const auto refine=planner.screen(shortlist,values,prices,sparse);
            if(sparse){
                std::vector<uint8_t> rest(x.size());
                for(const auto& z:refine)
                    for(int i=z.first;i<=z.second;++i)rest[i]=!firstMask[i];
                const int extra=angular::cardinality(rest);
                if(extra){
                    ScoutClock clock;
                    const auto more=transport.scout(angular::scoutEnd,rest,angular::scoutStart,&clock);
                    for(size_t i=0;i<rest.size();++i)if(rest[i])values[i]=more[i];
                    angular::combine(followUp,clock);
                    expanded+=extra;
                    prices=angular::Prices::estimate(m,shortTime,regions.count,&followUp,expanded);
                }
                skipped=candidates-expanded;
            }
            final=planner.choose(refine,values,true,prices);
            commonLow=final.common[0];
            commonMiddle=final.common[1];
            pruned+=final.pruned;
            pilotCost=prices.pilot(regions.count,expanded);
            confirmed=final.totalCredit()-pilotCost;
            if(confirmed<=0.)final.revert();
            logGroups(final,angular::scoutEnd);
        }
    }
    // Preserve the initial direct prefix of unguided rows, including
    // expensive equal-prefix depth comparisons close to a pole.
    if(m.beamAzimuth())for(const auto& g:final.chosen)if(g.factor[0]>1 && m.guides(x[g.l]))
        for(int i=g.l;i<=g.r;++i)targets[i][0]=std::max(targets[i][0],Options::angularMinimum);
    const auto seconds=out.seconds()-started;
    const auto traced=transport.timing().traced-initial.traced;
    out.scoutSeconds+=seconds;
    out.scoutTraced+=traced;
    out.autoPlanned+=final.rows;
    out.autoDirect+=int(x.size())-final.rows;
    out.note("angular_pilot","{\"first_index\":"+std::to_string(out.tileStart)+
             ",\"angles\":"+std::to_string(x.size())+",\"seed\":"+std::to_string(angularPilotSeed(m.seed))+
             ",\"short_theta\":"+std::to_string(regions.count)+",\"proposed\":"+std::to_string(proposed)+
             ",\"long_theta\":"+std::to_string(expanded)+",\"selected\":"+std::to_string(final.rows)+
             ",\"screen_theta\":"+std::to_string(calibrated)+",\"skipped_long_theta\":"+std::to_string(skipped)+
             ",\"unscreened_per_shift\":"+std::to_string(expanded?angular::scoutStart:0)+
             ",\"intervals\":"+std::to_string(final.chosen.size())+",\"trace_to_diffraction\":"+str(traceCost)+
             ",\"trace_price_low\":"+str(prices.ray[0])+",\"trace_price_middle\":"+str(prices.ray[1])+
             ",\"field_price_middle\":"+str(prices.field[1])+",\"scout_work\":"+str(pilotCost)+
             ",\"pooled_low\":"+std::to_string(commonLow)+",\"pooled_middle\":"+std::to_string(commonMiddle)+
             ",\"shortlist_net_gain\":"+str(net)+
             ",\"replay_cost\":"+str(final.retrace)+",\"replay_pruned\":"+std::to_string(pruned)+
             ",\"predicted_saved_detector_samples_per_shift\":"+str(std::max(0.,confirmed))+
             ",\"seconds\":"+str(seconds)+",\"traced\":"+std::to_string(traced)+"}");
    return AngularControl(m,x,final.chosen,prices);
}
Decision process(Report& out){
    const auto& o=out.o;
    const int done=int(out.rows.size());
    const int j=o.thetaIndex(done);
    const auto m=observed(out,out.depth);
    int end=0;
    std::vector<double> x;
    std::unique_ptr<Transport> transport;
    std::vector<double> fixedCenters;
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
            fixedCenters=o.fieldCenters(m,x);
            if(fixedCenters.empty())transport=make(m,x);
            else{
                // Only configure the existing fixed proposal interface.
                // Keep both the depth pilot and the angular estimator unchanged.
                auto sampled=m;
                sampled.angleAuto=true;
                sampled.proposalAngles=fixedCenters;
                transport=make(sampled,x);
            }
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
    auto panel=selectAngularControl(out,*transport,m,x,targets);
    if(o.azimuthSpan){
        auto center=[&](size_t k){return fixedCenters.empty()?-1.:fixedCenters[k];};
        for(size_t a=0,b;a<x.size();a=b){
            for(b=a+1;b<x.size() && center(b)==center(a);++b){}
            const bool shared=center(a)>=0.;
            auto& csv=out.orientationPlan;
            csv<<std::setprecision(17)<<j+a<<','<<j+b-1<<','<<x[a]<<','<<x[b-1]<<','
               <<(shared?"common_beam_center":"native")<<',';
            if(shared){csv<<center(a);out.commonAzimuthRows+=int(b-a);}
            csv<<','<<int(o.angleControl)<<'\n';
        }
    }
    const angular::Regions directRegions(m,o.angleAuto?x:std::vector<double>{});
    for(;;){
        if(!loaded){
            if(out.rounds>=o.rounds){
                if(o.checkpoint && transport->timing().traced){transport->save(cp,out.seconds());out.saveIndex();}
                return Decision::unresolved;
            }
            transport->fill(panel.targets(targets));
            ++out.rounds;
        }
        const int reused=panel.reuseAvailable();
        bool more=false,badDepth=false,stuck=false;
        int remain=0;
        Counts maxima{};
        int doubtful=0,largeCount=0;
        double maxShift=0.,largeAngle=x[0],largeUpper=0.;
        double error=0.,depth=0.,worst=x[0],worstDepth=x[0];
        for(size_t i=0;i<width;++i){
            auto r=transport->read(int(i),panel.spec(i));auto s=measure(r);
            piece[i]={x[i],s,r.counts,out.depth,o.phi};
            targets[i]=r.counts;
            for(int k=0;k<4;k++)
                maxima[k]=std::max(maxima[k],panel.evaluated(i,r.counts[k],k));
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
        int deferred=0,isolated=0,local=0,joinedDirect=0;
        bool repeatedLocal=false;
        if(more && !stuck && !badDepth && (o.shareTrace(m) || o.angleAuto) &&
           o.canGroupPrefixes(out.rounds,done,out.tileLimit)){
            const auto requested=(panel.enabled()||o.angleAuto)?targets:std::vector<Counts>{};
            if(o.shareTrace(m))deferred=groupIncidentPrefixes(piece,targets);
            if(o.angleAuto){
                const double bridge=o.orientationAuto?AngularControl::bridgeWidth(m.lambda,o.span()):0.;
                joinedDirect=panel.includeDirect(directRegions,piece,requested,targets,m.cap,x,bridge);
                remain+=joinedDirect;
            }
            if(o.shareTrace(m) && panel.enabled()){
                isolated=panel.includeIsolated(piece,requested,targets);
                remain+=isolated;
                local=panel.refineLocal(piece,targets,&repeatedLocal);
            }
        }
        auto t=transport->timing();
        out.batches=t.batches;out.reductions=t.reductions;
        out.peak=std::max(out.peak,t.peak/1048576.);
        out.note(loaded?"restored_round":"round_decision","{\"round\":"+std::to_string(out.rounds)+
          ",\"theta_index_range\":"+counted(j,end-1)+",\"theta_range\":["+str(x.front())+","+str(x.back())+
          "],\"remaining_in_tile\":"+std::to_string(remain)+",\"counts_per_seed\":"+numbers(maxima)+
          ",\"deferred_for_shared_trace\":"+std::to_string(deferred)+
          ",\"isolated_with_neighbors\":"+std::to_string(isolated)+
          ",\"direct_with_neighbors\":"+std::to_string(joinedDirect)+
          ",\"reused_angular_prefixes\":"+std::to_string(reused)+
          ",\"direct_cost_fallbacks\":"+std::to_string(panel.fallbacks())+
          ",\"angular_direct_domains\":"+std::to_string(panel.sectorFallbacks())+
          ",\"angular_work_direct\":"+str(panel.directWork())+
          ",\"angular_work_proposed\":"+str(panel.proposedWork())+
          ",\"angular_work_scheduled\":"+str(panel.scheduledWork())+
          ",\"local_direct_refinements\":"+std::to_string(local)+
          ",\"second_local_refinement\":"+yes(repeatedLocal)+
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
        if(remain==0){
            if(o.angleControl)for(size_t i=0;i<width;++i){
                const auto* p=panel.spec(i);
                const int logical=piece[i].counts[0];
                const int middle=piece[i].counts[1];
                const bool shared=p && (p->shared() || p->sharedMiddle());
                if(shared){
                    piece[i].counts[0]=p->direct;
                    piece[i].counts[1]=p->directMiddle;
                    if(p->sharedMiddle())++out.correctedMiddle;
                    ++out.corrected;
                }
                const int evaluated=panel.evaluated(i,logical);
                const int evaluatedMiddle=panel.evaluated(i,middle,1);
                out.maxima[0]=std::max(out.maxima[0],evaluated);
                out.maxima[1]=std::max(out.maxima[1],evaluatedMiddle);
                out.support.push_back({evaluated,logical,
                    shared?x[p->left]:x[i],shared?x[p->right]:x[i],shared?p->weight:0.,
                    evaluatedMiddle,middle});
                if(shared && p->pivot>=0 && p->pivot!=int(i)){
                    auto& record=out.support.back();
                    record.center=x.at(p->pivot);
                    record.centerWeight=p->pivotWeight;
                    const int a=p->pivotCount(0,panel.evaluated(p->pivot,0));
                    const int b=p->pivotCount(1,panel.evaluated(p->pivot,0,1));
                    if(a>p->direct)record.centerLow=a;
                    if(b>p->directMiddle)record.centerMiddle=b;
                }
            }
            out.complete(piece,t);
            return interrupted?Decision::stopped:Decision::done;
        }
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
            out.support.clear();out.corrected=out.correctedMiddle=0;
            out.angularPlan.str("");out.autoPlanned=out.autoDirect=0;
            out.orientationPlan.str("");out.commonAzimuthRows=out.skippedFitRows=0;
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
