// Included after FullAutoTracePacking.inc. Change the next round only.
// The same n, seeds, offsets, controls, correction levels and interpolation
// requests remain in force. In particular, never resize an unfinished leaf.
struct ColumnPacket {
    size_t anchors=0,measured=0,limit=0,shortened=0,unpriced=0;
    std::vector<size_t> rows;
    int start=0;
    double before=0.,linear=0.,predicted=0.;
};
template<class Quote>
ColumnPacket PackColumnTrace(Engine& e,const AdditionalWork& work,const Budgets& current,
        const Budgets& wanted,const Budgets& required,const Budgets& residual,
        const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        Budgets& selected,WorkForecast& forecast,Quote quote,double budget){
    if(!ColumnRates::Eligible(e)||depths.size()!=3||depths[0]!=e.target-4||
       depths[1]!=e.target-2||depths[2]!=e.target||e.executionRound<1||
       !forecast.CoversBase(depths.front())||!forecast.jobs||forecast.packetRates||!(forecast.seconds>0.)||
       !std::isfinite(forecast.seconds)||e.theta.empty()||residual.size()!=3)return {};
    // Independent correction requests are invariant under changes of the
    // base count. A missing upper timing must remain missing and must never
    // be used to claim a whole-round time. A paired quote still needs every
    // timing, since middle-depth reuse can depend on the base counts.
    if(!forecast.profiled&&e.depthSharing)return {};
    auto comparable=[&](const WorkForecast& q){
        return q.profiled==forecast.profiled&&q.unknownJobs==forecast.unknownJobs&&
            q.firstUnknown==forecast.firstUnknown&&q.CoversBase(depths.front());
    };
    const auto offer=work.ColumnOffer();
    const size_t limit=std::min(offer.cap,size_t(e.maxTheta));
    if(limit<4)return {};
    std::set<int> intervals;
    for(size_t id:ids){
        const int n=current[0][id];
        if(n>=16*e.orientationBlock&&n<=e.maxCount/2&&!(n%e.orientationBlock)&&
           selected[0][id]==2*n)intervals.insert(n);
    }
    // At most one distinct interval can expand per decision. Earlier offsets
    // take priority, preserving all other existing work in the same round.
    for(int n:intervals){
        const int end=2*n;
        std::set<size_t> anchors,blocked,quadrupled;
        bool conflict=false;
        for(size_t id:ids){
            // A previously completed, longer prefix (also used in the audit)
            // does not join this interval. Verify the number of missing
            // groups with and without the anchors below.
            if(residual[0][id]>n&&residual[0][id]>current[0][id])conflict=true;
            for(size_t l=1;l<3;++l)
                if(residual[l][id]>n||selected[l][id]>n)conflict=true;
            if(selected[0][id]<=n||current[0][id]>=end)continue;
            if(current[0][id]!=n){conflict=true;break;}
            if(selected[0][id]!=end){
                // Only shorten a fresh mixed 2x/4x base stencil. Keep all
                // its members together for a complete 2x assessment.
                if(e.depthSharing||forecast.seconds<=budget||n>e.maxCount/4||
                   selected[0][id]!=4*n){conflict=true;break;}
                quadrupled.insert(id);
            }
            anchors.insert(id);
        }
        if(conflict||anchors.empty()||anchors.size()>=limit||
           (!forecast.profiled&&quadrupled.empty()))continue;
        for(const auto& item:rank)if(item.second.size()>1)
            blocked.insert(item.second.begin(),item.second.end());
        // Include unfinished child commands as well as complete parents.
        // Staged children start at their parent's 4096-aligned offset.
        std::set<double> started;
        const int checkedEnd=quadrupled.empty()?end:4*n;
        for(const auto& pair:e.cache){
            const auto& j=pair.second;
            if(j.offset>=checkedEnd||int64_t(j.offset)+j.count<=n||j.phi!=e.phi||
               (j.depth!=depths.front()&&j.pairedDepth!=depths.front())||
               std::find(e.seeds.begin(),e.seeds.end(),j.seed)==e.seeds.end())continue;
            started.insert(j.inputAngles.begin(),j.inputAngles.end());
        }
        for(size_t id:anchors)if(started.count(e.theta[id]))conflict=true;
        if(conflict)continue;
        auto joint=selected;
        for(size_t id:quadrupled)joint[0][id]=end;
        const auto anchorPrice=quadrupled.empty()?forecast:quote(joint);
        if(!comparable(anchorPrice)||!(anchorPrice.seconds>0.)||!std::isfinite(anchorPrice.seconds)||
           (!quadrupled.empty()&&(anchorPrice.jobs>=forecast.jobs||anchorPrice.seconds>.80*forecast.seconds)))continue;
        std::vector<size_t> rows;
        for(const auto& item:rank){
            if(item.second.size()!=1)continue;
            const size_t id=item.second.front();
            if(current[0][id]!=n||joint[0][id]!=n||required[0][id]<end||wanted[0][id]<end||
               selected[1][id]!=current[1][id]||selected[2][id]!=current[2][id]||
               blocked.count(id)||started.count(e.theta[id]))continue;
            joint[0][id]=end;
            rows.push_back(id);
            if(anchors.size()+rows.size()==limit)break;
        }
        size_t width=anchors.size()+rows.size();
        if(rows.empty()||width<4)continue;
        auto rest=selected;
        for(size_t id:anchors)rest[0][id]=n;
        const auto other=quote(rest);
        const size_t stages=size_t(n/e.orientationBlock)*8;
        // The legacy forecast conservatively charges the embedded F512 as
        // a fifth launch. Prove the exact number of leaf groups both ways.
        if(!comparable(other)||other.jobs+5*stages!=anchorPrice.jobs||
           other.seconds<0.||!(anchorPrice.seconds>other.seconds))continue;
        // Measured price of all four actual legs at the slowest seed. Allow
        // one small trial increase in width, then re-fit on the next round.
        const double ceiling=quadrupled.empty()?
            std::max(budget,forecast.seconds+std::min(180.,.10*forecast.seconds)):.80*forecast.seconds;
        auto price=[&](size_t w){
            return other.seconds+(w>offer.measured?1.25:1.10)*offer.seconds*stages;
        };
        // A wider trial may exceed the cap while a width timed on every
        // seed still fits. Keep the highest-priority prefix of the additions.
        if(width>offer.measured&&price(width)>ceiling){
            if(offer.measured<4||offer.measured<=anchors.size())continue;
            while(width>offer.measured){
                joint[0][rows.back()]=n;
                rows.pop_back();--width;
            }
        }
        const double predicted=price(width);
        if(!(predicted>0.)||!std::isfinite(predicted)||predicted>ceiling)continue;
        const auto combined=quote(joint);
        if(!comparable(combined)||combined.jobs!=anchorPrice.jobs||!(combined.seconds>other.seconds)||
           !std::isfinite(combined.seconds)||(!quadrupled.empty()&&combined.seconds>ceiling))continue;
        ColumnPacket result;
        result.shortened=quadrupled.size();result.unpriced=forecast.unknownJobs;
        result.start=n;result.anchors=anchors.size();result.rows.swap(rows);result.limit=limit;
        result.measured=offer.measured;
        result.linear=combined.seconds;result.before=forecast.seconds;result.predicted=predicted;
        selected.swap(joint);forecast=combined;forecast.seconds=predicted;
        return result;
    }
    return {};
}
