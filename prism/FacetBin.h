// Included inside namespace eik after the original EchoPacket definitions.
// Keep the original ranking, complex amplitudes and accumulation order.
// Most convex-facet pilot cells contain only the specular contribution.
// The first echo is inline. Only the occupied tail lives in the side array.
struct FacetBin {
    Echo first{};
    const Echo* tail=nullptr;
    const float* power=nullptr;
    int n=0;
    void assign(const Packet& bin, std::vector<Echo>& overflow) {
        n=bin.n;
        if(n)first=bin.entries[0];
        if(n>1)overflow.insert(overflow.end(),bin.entries+1,bin.entries+n);
    }
    EHD Jones field(double x,double y,double t)const {
        Jones out{};
        if(n>0)out=out+first.eval(x,y,t);
        for(int i=1;i<n;++i)out=out+tail[i-1].eval(x,y,t);
        return out;
    }
};
