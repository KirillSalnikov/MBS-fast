#include "CpuTraceSchedule.h"
#include <omp.h>
#include <atomic>
#include <cassert>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>

using namespace CpuTraceSchedule;

static void Run(int count,int requested,bool fine,bool synchronizeFirstWave) {
    const int grain=Grain(fine);
    std::vector<int> seen(count,0),owner(count,-1);
    std::vector<unsigned long long> values(count,0);
    std::vector<ThreadProfile> profiles(requested);
    std::atomic<int> arrived(0);
    int actual=0;
    #pragma omp parallel num_threads(requested)
    {
        const int tid=omp_get_thread_num(),team=omp_get_num_threads();
        #pragma omp single
        actual=team;
        auto& p=profiles[tid];p.present=true;
        const double cpuStart=ThreadCpuSeconds();
        const auto started=Clock::now();
        bool first=true;
        #pragma omp for schedule(dynamic,grain) nowait
        for(int i=0;i<count;++i){
            TaskProfile task(&p);
            if(first && synchronizeFirstWave){
                first=false;arrived.fetch_add(1);
                // A bounded first-wave rendezvous makes the scheduler's group
                // parallelism observable without a fragile elapsed-time test.
                const int target=std::min(team,(count+grain-1)/grain);
                const auto deadline=Clock::now()+std::chrono::seconds(10);
                while(arrived.load()<target){assert(Clock::now()<deadline);std::this_thread::yield();}
            }
            ++seen[i];owner[i]=tid;
            // Indexed cached and exception paths must still count one task.
            if(i%7==1){values[i]=123;continue;}
            try {
                if(i%11==3)throw std::runtime_error("synthetic caught trace failure");
                unsigned long long value=17;
                const int repetitions=2000+(i%5)*137;
                for(int k=0;k<repetitions;++k)value=value*6364136223846793005ULL+1;
                values[i]=value;
            }catch(const std::runtime_error&){values[i]=456;}
        }
        p.loop=Seconds(started,Clock::now());
        const auto wait=Clock::now();
        #pragma omp barrier
        p.barrier=Seconds(wait,Clock::now());
        const double cpuEnd=ThreadCpuSeconds();
        p.cpu=cpuStart>=0&&cpuEnd>=cpuStart?cpuEnd-cpuStart:-1;
    }
    const auto s=Summarize(profiles);
    assert(s.threads==size_t(actual)&&s.tasks==size_t(count));
    assert(s.active<=size_t(std::min(actual,(count+grain-1)/grain)));
    if(synchronizeFirstWave)assert(s.active==size_t(std::min(actual,(count+grain-1)/grain)));
    assert(s.work>=0&&s.maxWork>=0&&s.barrier>=0&&s.maxBarrier>=0);
    if(s.cpuAvailable)assert(std::isfinite(s.cpu)&&s.cpu>=0);
    for(int i=0;i<count;++i){
        assert(seen[i]==1&&owner[i]>=0&&owner[i]<actual);
        unsigned long long reference=17;
        for(int k=0;k<2000+(i%5)*137;++k)reference=reference*6364136223846793005ULL+1;
        if(i%7==1)reference=123;else if(i%11==3)reference=456;
        assert(values[i]==reference);
    }
    std::cout<<"count="<<count<<" grain="<<grain<<" team="<<s.threads<<" active="<<s.active<<" tasks="<<s.tasks<<" PASS\n";
}

int main(){
    omp_set_dynamic(0);
    assert(!Fine(nullptr)&&!Fine("")&&!Fine("0")&&!Fine("true")&&!Fine("10")&&Fine("1"));
    assert(ReserveCount(nullptr)==65536&&ReserveCount("0")==65536&&ReserveCount("-1")==65536);
    assert(ReserveCount("8x")==65536&&ReserveCount("8")==8);
    assert(TraceTreeReserve::Count(nullptr,true)==4096);
    assert(TraceTreeReserve::Count(nullptr,false,true)==8192);
    assert(TraceTreeReserve::Count("invalid",false,true)==8192);
    assert(TraceTreeReserve::Count("16384",false,true)==16384);
    size_t scratch=0;assert(ScratchBytes(2248,65536,17*1024*1024,scratch));
    assert(scratch==2ULL*2248*65536+17*1024*1024);
    assert(Threads(false,16,16,0,0)==16);
    assert(Threads(true,16,16,3*scratch,scratch)==3);
    assert(Threads(true,16,2,32*scratch,scratch)==2);
    assert(Threads(true,16,16,scratch-1,scratch)==0);
    assert(Threads(true,16,16,16*scratch,scratch)==16);
    assert(RootLanes(5,1,16*scratch,scratch)==4);
    assert(RootLanes(5,1,3*scratch,scratch)==3);
    assert(RootLanes(5,2,4*scratch,scratch)==2);
    assert(RootLanes(5,2,4*scratch-1,scratch)==1);
    assert(RootLanes(5,3,16*scratch,scratch)==1);
    assert(RootLanes(5,5,16*scratch,scratch)==1);
    assert(RootLanes(5,0,16*scratch,scratch)==1);
    assert(RootLanes(5,1,16*scratch,0)==1);
    assert(!PlanRootTeam(8,1,1,7*scratch,scratch).threads);
    assert(!PlanRootTeam(8,8,2,15*scratch,scratch).threads);
    assert(!PlanRootTeam(8,8,17,32*scratch,scratch).threads);
    assert(!PlanRootTeam(8,1,1,32*scratch,0).threads);
    assert(PlanRootTeam(8,1,1,16*scratch,scratch).lanes==8);
    assert(PlanRootTeam(22,17,17,64*scratch,scratch).threads==22);
    assert(PlanRootTeam(22,6,6,64*scratch,scratch,true).lanes==12);
    assert(PlanRootTeam(22,6,6,64*scratch,scratch,false).lanes==4);
    assert(PlanRootTeam(22,6,6,14*scratch,scratch,true).lanes==7);
    assert(PlanRootTeam(22,6,6,12*scratch,scratch,true).lanes==4);
    for(int t=1;t<=32;++t)for(int count=1;count<=80;++count)for(int m=0;m<=64;++m){
        const int owners=Threads(true,t,count,m*scratch,scratch);
        const auto plan=PlanRootTeam(t,owners,count,m*scratch,scratch);
        const auto deep=PlanRootTeam(t,owners,count,m*scratch,scratch,true);
        assert(deep.threads==plan.threads && deep.lanes>=plan.lanes && deep.lanes<=12);
        assert(deep.lanes<=unsigned(deep.threads));
        if(count>=plan.threads)assert(deep.lanes==plan.lanes);
        if(!plan.threads)continue;
        assert(plan.threads>=owners && plan.threads<=t && plan.threads*2<=m);
        assert(plan.lanes>=4 && plan.lanes<=8 && plan.lanes<=unsigned(plan.threads));
        assert(count<=plan.threads*2);
    }
    // All owners remain free to help one another. A throw must join
    // outstanding helpers before the original orientation goes out of scope.
    for(bool team:{false,true}){
        std::atomic<int> done(0),caught(0);
        #pragma omp parallel num_threads(4)
        {
            #pragma omp for schedule(dynamic,1)
            for(int i=0;i<12;++i){
                std::atomic<int> calls(0);
                try{
                    RunLanes(4,team,[&](unsigned lane){
                        assert(!team||omp_get_thread_num()<4);
                        ++calls;
                        if(lane==2&&i%2)throw std::runtime_error("helper failed");
                    });
                }catch(const std::runtime_error&){++caught;}
                assert(calls==4);++done;
            }
        }
        assert(done==12&&caught==6);
    }
    for (int t=1;t<=32;++t) for (int n=1;n<=t;++n) {
        for (int m=n;m<=48;++m) {
            const size_t lanes=RootLanes(t,n,m*scratch,scratch);
            assert(lanes>=1 && lanes<=4 && lanes*n<=size_t(t) && lanes*n<=size_t(m));
        }
    }
    assert(!ScratchBytes(std::numeric_limits<size_t>::max(),2,0,scratch));
    assert(!ScratchBytes(1,std::numeric_limits<size_t>::max(),17,scratch));
    assert(!ScratchBytes(0,1,0,scratch));
    for(bool fine:{false,true}){
        Run(16,16,fine,true);
        for(int count:{0,1,2,3,4,7,17,97})Run(count,16,fine,false);
        Run(16,1,fine,false);
    }
    std::cout<<"PASS fine CPU orientation scheduling, exact-once indexed results, cached/error continuations, thread timing and bounded scratch admission\n";
}
