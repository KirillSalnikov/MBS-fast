#pragma once
#include "mbs_rank_arc.hpp"
#include "mbs_phase_arc.hpp"

// Included after the FEM far-field, lattice and mirror definitions.
namespace eik {
struct PhaseBlock {
    struct Direction {
        double ct,st;
        bool guide=false,moments=false;
        double proposalCt=0.,proposalSt=0.;
    };
    int begin=0,end=0;
    double centre=0.;
    std::vector<double> nodes,coeff,targets;
    std::vector<phasearc::Shift> shiftsAt;
    std::vector<arc::Target> rows;
    phasearc::Budget budget{0.};
    std::vector<phasearc::Rule> rules;
    bool valid()const{return !nodes.empty();}
    void build(const std::vector<double>& x,double kr,bool group){
        std::vector<Direction> d;
        d.reserve(x.size());
        for(double t:x)d.push_back({std::cos(t),std::sin(t)});
        auto p=arc::split(d,kr,false,128);
        const int n=int(x.size()),m=int(p.nodes.size()+p.fallback.size());
        if(!m||m>96||m*3>n*2||p.targets.empty())return;
        targets=x;rows.resize(n);
        for(auto q:p.nodes){
            // The analytic extension of a local interpolation window can
            // cross the branch cut at pi. Keep the meridian unwrapped.
            double t=std::atan2(q.st,q.ct);
            if(t-x[n/2]>pi)t-=2.*pi;
            if(t-x[n/2]<-pi)t+=2.*pi;
            nodes.push_back(t);
        }
        for(const auto& r:p.targets)rows[r.row]=r;
        for(int i:p.fallback){
            rows[i]={i,0,int(nodes.size()),1,int(p.coeff.size())};
            nodes.push_back(x[i]);p.coeff.push_back(1.);
        }
        coeff=std::move(p.coeff);
        // For small ranks the partition and carrier rotations cost more
        // than the few nodes saved, even with a compact aperture.
        if(!group || m<16)return;
        auto pair=std::minmax_element(nodes.begin(),nodes.end());
        centre=.5*(*pair.first+*pair.second);
        double h=.5*(*pair.second-*pair.first);
        budget=phasearc::Budget(h);
        if(budget.axes.empty())return;
        for(double v:nodes)shiftsAt.emplace_back(v-centre);
        rules.resize(m);
        for(int r=2;r<m;r+=2)rules[r].make(nodes,r,centre,h);
    }
};
struct PhaseScan {
    std::vector<PhaseBlock> blocks;
    int accepted=0;
    template<class Values>
    PhaseScan(const Values& degrees,const std::vector<int>& ids,double kr,bool group){
        if(!(kr>0.)||ids.size()<32)return;
        const int n=int(ids.size());
        auto t=[&](int i){return degrees[ids[i]]*pi/180.;};
        int start=0;
        while(start<n){
            int stop=start+1;
            if(degrees[ids[start]]>0.&&degrees[ids[start]]<180.){
                while(stop<n && t(stop)>t(stop-1) && degrees[ids[stop]]<180. &&
                      (t(stop)-t(stop-1))*kr<=1.)++stop;
            }
            int parts=(stop-start+511)/512,first=start;
            for(int j=0;j<parts;++j){
                int last=start+(stop-start)*(j+1)/parts;
                PhaseBlock b;b.begin=first;b.end=last;
                if(last-first>=32){
                    std::vector<double> x;
                    for(int i=first;i<last;++i)x.push_back(t(i));
                    b.build(x,kr,group);
                }
                if(b.valid())++accepted;
                // Keep direct islands compact without serialising the whole tail.
                if(!b.valid()&&!blocks.empty()&&!blocks.back().valid()&&last-blocks.back().begin<=16)
                    blocks.back().end=last;
                else blocks.push_back(std::move(b));
                first=last;
            }
            start=stop;
        }
    }
    int size()const{return int(blocks.size());}
};
struct PhaseCounts {
    long long targets=0,nodes=0,base=0,evaluated=0,groups=0;
    void record(Device& d)const{
        d.arcTargets+=targets;
        d.arcNodes+=nodes;
        d.phaseBase+=base;
        d.phaseEvaluated+=evaluated;
        d.phaseGroups+=groups;
    }
};
struct PhaseEvaluate {
    std::vector<phasearc::Aperture> apertures;
    phasearc::Partition partition;
    std::vector<Jones> parent,child;
    static void add(Jones& a,const Jones& b,double w){
        a.a=a.a+b.a*w;a.b=a.b+b.b*w;a.c=a.c+b.c*w;a.d=a.d+b.d*w;
    }
    bool project(const Radiation& job,int first,int end,const Detector& mid,const PhaseBlock& b){
        if(b.rules.empty()||end-first<16)return false;
        apertures.resize(end-first);
        for(int k=first;k<end;++k){
            const auto& a=job.sources[k];
            const auto& f=job.shape->facet(a.face);
            const auto& mask=job.rows[a.index].support;
            phasearc::Box box;
            if(mask.n<3)return false;
            for(int i=0;i<mask.n;++i){
                auto uv=mask.v[i];
                auto x=f.point(uv.x,uv.y);
                // Same orthogonal projection as radiate() for the silhouette.
                if(a.shadow)x=x-a.carrier*dot(a.carrier,x);
                box.add({job.kH*dot(mid.axes.p,x),job.kH*dot(mid.d,x),
                         job.kH*(a.delay+dot(a.carrier-mid.d,x))});
            }
            box.beams=1;box.edges=mask.n;
            apertures[k-first]={box,k};
        }
        return partition.make(apertures,int(b.nodes.size()),b.budget);
    }
    Jones sum(const Radiation& job,const phasearc::Group& group,const Detector& d)const{
        Jones v{};
        for(int l=group.first;l<group.last;++l){
            const auto& a=job.sources[apertures[l].id];
            v=v+radiate(job.shape->facet(a.face),job.rows[a.index].support,a,d,job.kH);
        }
        return v;
    }
    void apply(const PhaseBlock& b,const Radiation& job,int first,int end,const Light& sun,const Rotation& rot,
               const MirrorControl* cv,int nphi,double units,Mueller* out,PhaseCounts& stats){
        const int n=b.end-b.begin,m=int(b.nodes.size());
        double scale=job.kH*job.kH/(4.*pi)*units;
        const double offset=std::atan2(rot.s,rot.c);
        parent.resize(m);child.resize(m);
        stats.nodes+=m;stats.targets+=n;
        stats.base+=static_cast<long long>(end-first)*m*nphi;
        for(int p=0;p<nphi;++p){
            double phi=offset+2.*pi*p/nphi;
            if(!project(job,first,end,Detector::make(sun,b.centre,phi),b)){
                for(int i=0;i<m;++i)
                    parent[i]=job.integrate(first,end,Detector::make(sun,b.nodes[i],phi));
                stats.evaluated+=static_cast<long long>(end-first)*m;
            }else{
                std::fill(parent.begin(),parent.end(),Jones{});
                for(auto& g:partition.groups){
                    stats.evaluated+=static_cast<long long>(g.b.beams)*g.r;
                    if(g.r==m){
                        for(int i=0;i<m;++i)parent[i]=parent[i]+sum(job,g,Detector::make(sun,b.nodes[i],phi));
                        continue;
                    }
                    ++stats.groups;
                    const auto ref=g.b.centre();
                    const auto& rule=b.rules[g.r];
                    for(int i=0;i<g.r;++i){
                        Jones z=sum(job,g,Detector::make(sun,rule.theta[i],phi));
                        child[i]=z*cis(-rule.phase[i].phase(ref));
                    }
                    for(int i=0;i<m;++i){
                        Jones v{};
                        const double* w=rule.weights.data()+i*g.r;
                        for(int j=0;j<g.r;++j)add(v,child[j],w[j]);
                        parent[i]=parent[i]+v*cis(b.shiftsAt[i].phase(ref));
                    }
                }
            }
            for(int i=0;i<n;++i){
                const auto& r=b.rows[i];
                Jones a{};
                for(int j=0;j<r.count;++j)add(a,parent[r.first+j],b.coeff[r.coeff+j]);
                const auto d=Detector::make(sun,b.targets[i],phi);
                auto z=Mueller::from(d.finish(a,job.kH)*Z{units,0.});
                if(cv[i].gain>0.)cv[i].remove(z,sun.d,d.d,scale*scale);
                for(int j=0;j<16;++j)out[i].m[j]+=z.m[j]*rot.weight/nphi;
            }
        }
        for(int i=0;i<n;++i)if(cv[i].gain>0.)cv[i].restore(out[i],scale*scale);
    }
};
}
