// Inside eik::pairs, immediately after SlabPilot. A convex mirror face
// may be stored as several coplanar pieces. Keep their interference.
struct FacetSpectra {
    struct Slot { size_t offset=0; double integral=0.; int pieces=0; };
    std::vector<Slot> slots;
    Buffer<float> table;
    explicit FacetSpectra(Device& d):table(d){}
    void build(const std::vector<SlabPilot>& groups,const Mesh& mesh,const Shape& shape,
               int depth,size_t bytes) {
        slots.resize(groups.size());
        const size_t maxTables=bytes/(sizeof(float)*FacetPower::length);
        std::vector<float> data;
        for(size_t i=0;i<groups.size();++i){
            if(data.size()/FacetPower::length>=maxTables)break;
            const auto& g=groups[i];
            if(g.faces.size()>Packet::limit || !g.constantRoll(mesh,shape,depth))continue;
            Vec origin{};
            bool usable=true;
            std::vector<FacetPower::Point> v;
            for(int id:g.faces){
                const auto& f=shape.facet(id);
                Mask m{};
                m.fullFace(f,shape.rims);
                if(m.n<3 || m.n>Mask::limit){usable=false;break;}
                auto at=[&](int j){return f.point(m.v[j].x,m.v[j].y);};
                if(v.empty())origin=at(0);
                const size_t first=v.size();
                double signedArea=0.;
                for(int j=0;j<m.n;++j){
                    const Vec d=at(j)-origin;
                    if(std::abs(dot(d,g.n))>1.e-10*std::max(g.width,g.height))usable=false;
                    v.push_back({2.*dot(d,g.u)/g.width,2.*dot(d,g.v)/g.height});
                    signedArea+=dot(g.n,cross(d,at((j+1)%m.n)-origin));
                }
                if(signedArea<0.)std::reverse(v.begin()+first,v.end());
                if(g.faces.size()>1){
                    // Join rings by traversing the connector in both
                    // directions. Internal edges cancel in the transform.
                    const auto start=v[first];
                    v.push_back(start);
                    v.push_back({0.,0.});
                }
            }
            if(!usable)continue;
            size_t pos=data.size();
            data.resize(pos+FacetPower::length);
            double I=FacetPower::build(v,data.data()+pos);
            if(I>0.)slots[i]={pos,I,int(g.faces.size())};
            else data.resize(pos);
        }
        if(!data.empty()){table.resize(data.size());table.set(data.data());}
    }
    bool apply(int group,FacetBin& dst,const Packet& row,Mueller& expectation)const{
        if(!row.n || group<0 || size_t(group)>=slots.size())return false;
        const auto& info=slots[group];
        if(!(info.integral>0.) || row.n!=info.pieces)return false;
        // A missing piece (e.g. filtered by the pilot aperture floor)
        // rejects the entire replacement. Never sum Mueller intensities
        // of a triangulated face independently.
        Jones sum{};
        for(int j=0;j<row.n;++j){
            if(row.entries[j].omega!=0.)return false;
            sum=sum+row.entries[j].A;
        }
        dst.power=table.p+info.offset;
        dst.first.A=sum;
        expectation=Mueller::from(sum);
        for(double& v:expectation.m)v*=info.integral;
        return true;
    }
};
