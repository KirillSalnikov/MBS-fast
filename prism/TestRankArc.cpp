#include "RankArc.h"
#include <cassert>
#include <complex>
#include <cstdio>

namespace {
struct View {
    double ct,st;
    bool guide=false,moments=false;
    double proposalCt=ct,proposalSt=st;
    explicit View(double t):ct(std::cos(t)),st(std::sin(t)){}
};
using Z=std::complex<double>;
void check(const std::vector<View>& rows,double kr,bool guided,int cap,bool any){
    auto p=arc::split(rows,kr,guided,cap);
    assert(p.targets.empty()!=any);
    int k=0;
    for(auto chunk:p.batches){
        const int stop=p.quad0.at(chunk.stop);
        assert(k==p.row0.at(chunk.start));
        for(int i=p.quad0.at(chunk.start);i<stop;++i){
            auto q=p.quads.at(i);
            assert(k==q.index && q.size>=1 && q.size<=4);
            const auto& a=p.targets.at(k);
            for(int j=0;j<q.size;++j){
                const auto& b=p.targets.at(k++);
                assert(b.group==a.group && b.first==a.first && b.count==a.count);
                assert(b.coeff==a.coeff+j*a.count);
            }
        }
        assert(k==p.row0.at(chunk.stop));
    }
    assert(k==int(p.targets.size()) && p.widest<=cap);
    std::vector<int> hits(rows.size()),groups(p.representatives.size());
    for(int i:p.fallback)hits.at(i)++;
    for(auto g:p.batches){
        int width=0;
        for(int i=g.start;i<g.stop;++i)groups.at(i)++;
        for(const auto& a:p.nodes)if(a.group>=g.start && a.group<g.stop)++width;
        assert(width<=cap && width>0);
    }
    for(int n:groups)assert(n==1);
    for(const auto& r:p.targets){
        ++hits.at(r.row);
        auto& v=rows[r.row];
        auto& c=rows[p.representatives.at(r.group)];
        assert(v.st>1.e-13);
        assert(!guided || (v.guide==c.guide &&
            (!v.guide || (v.proposalCt==c.proposalCt && v.proposalSt==c.proposalSt && v.moments==c.moments))));
        for(double a:{-.91,.13,1.31,2.52,3.8,5.6}){
            auto field=[&](double ct,double st){
                return std::polar(1.,kr*(ct*std::cos(a)+st*std::sin(a)))*Z(ct,st);
            };
            Z x{};
            for(int j=0;j<r.count;++j){
                auto& node=p.nodes.at(r.first+j);assert(node.group==r.group);
                x+=p.coeff.at(r.coeff+j)*field(node.ct,node.st);
            }
            assert(std::abs(x-field(v.ct,v.st))<2.e-10);
        }
    }
    for(int n:hits)assert(n==1);
}
}
int main(){
    using namespace arc;
    const double pi=std::acos(-1.);
    assert(bound(10.,0.,1.e-9,28).count>28);
    assert(bound(10.,.15,0.,28).count>28);
    assert(bound(2500.,.01,1.e-10).count>bound(1250.,.01,1.e-10).count);
    std::vector<View> v;
    for(int i=0;i<513;++i)v.emplace_back(double(i)*.0001);
    v.emplace_back(pi);
    check(v,2000.,false,7,false);
    check(v,2000.,false,24,true);
    check(v,2000.,false,4096,true);
    check(v,20000.,false,4096,false);
    for(auto& x:v)x.guide=true;
    check(v,2000.,true,64,false);
    for(int i=0;i<510;++i){
        auto& x=v[i];
        x.proposalCt=std::cos(.004*(i/40));x.proposalSt=std::sin(.004*(i/40));
        x.moments=i<157;
    }
    check(v,2000.,true,31,true);
    for(int i=0;i<205;++i)v[i].guide=false;
    v.erase(v.begin()+46,v.begin()+81);
    check(v,2000.,true,32,true);
    std::vector<View> irregular;
    for(int i=0;i<142;++i)irregular.emplace_back(3.094+.000093*(i+std::sin(.79*i)*.4));
    check(irregular,1900.,false,64,true);
    {
        const auto stencil=split(irregular,1900.,false,64);
        assert(stencil.pivotRows==142 && stencil.pivotNodes<36);
        int direct=0;
        for(const auto& r:stencil.targets)if(r.count==1){
            const auto& v=irregular.at(r.row);
            assert(stencil.nodes.at(r.first).st==v.st && stencil.nodes.at(r.first).ct==v.ct);
            assert(stencil.coeff.at(r.coeff)==1.);
            ++direct;
        }
        assert(direct==stencil.pivotNodes);
        std::vector<double> x;
        for(auto t:irregular)x.push_back(std::atan2(t.st,t.ct));
        HarmonicStencil f;
        Spectrum s(1900.,1.e-10);
        assert(!f.build(x,s,6) && f.build(x,s,64));
        assert(double(f.rank)<x.size() && f.boundError<=1.e-10);
        assert(f.maxRow<=16. && f.maxNorm<=2.5);
        const double center=(x.front()+x.back())*.5;
        for(int p=0;p<=256;++p){
            const double frequency=s.band*(p/128.-1.);
            auto wave=[&](size_t k){return std::polar(1.,frequency*(x[k]-center));};
            for(size_t j=0;j<x.size();++j){
                Z y{};
                for(int l=0;l<f.rank;++l)y+=wave(f.chosen[l])*f.matrix[j*f.rank+l];
                assert(std::abs(y-wave(j))*std::sqrt(2*s.band+1.)<1.e-10);
            }
        }
    }
    for(double kr:{500.,4000.,17000.}){
        std::vector<View> dense;
        const double step=pi/(16.*kr);
        for(int i=1;i<=3264;++i)dense.emplace_back((i+.09*std::sin(i*.1))*step);
        for(int side=0;side<=1;++side){
            for(int cap:{76,192,2048}){
                auto p=split(dense,kr,false,cap);
                if(cap>=192)assert(p.windowRows>=2048 && p.windowNodes*5<p.windowRows);
                check(dense,kr,false,cap,true);
            }
            std::reverse(dense.begin(),dense.end());
            for(auto& d:dense)d.ct=-d.ct;
        }
        Spectrum s(kr,1.e-10);
        for(double omega:{-.999,-.53,.1,.821,1.}){
            std::vector<double> x;
            for(int j=0;j<2048;++j)x.push_back(j*step);
            Window w;w.plan(x,s,2048);
            assert(w.rows==int(x.size()));
            for(int j=0;j<=32;++j){
                Z y{};
                for(int a=1-w.radius;a<=w.radius;++a){
                    const double v=j/32.-a;
                    y+=w.weight(v)*std::polar(1.,omega*s.band*w.step*v);
                }
                assert(std::abs(y-Z(1.,0.))<1.e-11);
            }
        }
    }
    {
        std::vector<View> views;
        for(int i=0;i<512;++i)views.emplace_back(.2+.00001*i);
        Cache reuse;
        auto& first=reuse.get(views,4000.,true,256);
        assert(first.widest && !first.quads.empty());
        const double* same=first.coeff.data();
        assert(reuse.get(views,4000.,true,256).coeff.data()==same);
        views[3].guide=true;
        auto& change=reuse.get(views,4000.,true,256);
        assert(std::find(change.fallback.begin(),change.fallback.end(),3)!=change.fallback.end());
        assert(reuse.get(views,4000.,true,7).targets.empty());
        assert(!reuse.get(views,4000.,false,256).targets.empty());
        assert(reuse.get(views,400000.,false,256).targets.empty());
    }
    std::puts("meridian plan, phase, projections, laws, gaps, cache, shared fields and poles passed");
}
