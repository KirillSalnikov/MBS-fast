// Included next to the direct kernel dispatcher. The cache owns only
// angle-independent data. Scratch fields and every direction-dependent
// sum remain private to the ordinary GPU workspace.
namespace GpuBeamReuse {
namespace {
constexpr size_t MiB = size_t(1) << 20;
struct Packet {
    void *base = nullptr;
    size_t bytes = 0, count4 = 0, count8 = 0, large = 0;
    int vertices = 0;
    double wave = 0;
    std::vector<double> incoming, outgoing, weights, extinction;
    Packet() = default;
    Packet(const Packet&) = delete;
    Packet& operator=(const Packet&) = delete;
    ~Packet() { if (base) cudaFree(base); }
    template<class T>
    static size_t extent(size_t count) { return (sizeof(T)*count + 255) & ~size_t(255); }
    size_t Size(int n) const {
        return extent<GpuBeam4>(count4) + extent<GpuBeam8>(count8-count4)
              +extent<GpuBeam>(large) + extent<GpuReal>(n) + 4*extent<int>(n+1);
    }
};
using Range = std::pair<int,int>;
using Index = std::map<Range,std::shared_ptr<Packet>>;
struct Group {
    std::string recipe;
    Index packets;
    size_t bytes = 0;
};
struct Pool {
    int device = -1;
    size_t used = 0, limit = 0;
    std::list<Group> lru;
    void Trim(size_t bound) {
        while (used>bound && !lru.empty()) {
            used-=lru.back().bytes;
            lru.pop_back();
        }
    }
};
thread_local Pool pool;
struct Transfer {
    Packet *packet;
    bool read;
    size_t available;
    bool bound;
};
thread_local Transfer *pending = nullptr;

// All offsets refer to one contiguous, aligned allocation. Redirect the
// existing uploads into the new packet on the first pass, without a second
// device copy. Restore the scratch pointers even on a failed CUDA call.
struct Binding {
    GpuWorkspace& ws;
    GpuBeam4 *four;
    GpuBeam8 *eight;
    GpuBeam *other;
    GpuReal *weight;
    int *offsets, *offsets4, *quads, *offsets8;
    explicit Binding(GpuWorkspace& w)
        :ws(w),four(w.beams4),eight(w.beams8),other(w.beams),weight(w.weights),
         offsets(w.beamOffsets),offsets4(w.beamOffsets4),quads(w.beamOffsets4Quad),offsets8(w.beamOffsets8){}
    Binding(const Binding&) = delete;
    ~Binding() {
        ws.beams4=four; ws.beams8=eight; ws.beams=other; ws.weights=weight;
        ws.beamOffsets=offsets; ws.beamOffsets4=offsets4;
        ws.beamOffsets4Quad=quads; ws.beamOffsets8=offsets8;
    }
    template<class T>
    static void take(char *&p,T *&field,size_t n) {
        field=n ? reinterpret_cast<T*>(p) : nullptr;
        p+=Packet::extent<T>(n);
    }
    void Bind(Transfer& t,int n) {
        auto& b=*t.packet;
        if (!t.read) {
            b.bytes=b.Size(n);
            if (b.bytes>t.available) return;
            pool.Trim(t.available-b.bytes);
            const auto code=cudaMalloc(&b.base,b.bytes);
            if(code==cudaErrorMemoryAllocation){cudaGetLastError();return;}
            if(code!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(code));
        }
        char *p=static_cast<char*>(b.base);
        take(p,ws.beams4,b.count4); take(p,ws.beams8,b.count8-b.count4);
        take(p,ws.beams,b.large); take(p,ws.weights,n);
        take(p,ws.beamOffsets,n+1); take(p,ws.beamOffsets4,n+1);
        take(p,ws.beamOffsets4Quad,n+1); take(p,ws.beamOffsets8,n+1);
        t.bound=true;
    }
};
} // namespace

void SetCacheLimit(std::size_t bytes) {
    pool.limit=bytes;
    pool.Trim(bytes);
}

struct Session::State {
    Group old;
    Index fresh;
    size_t available=0, saved=0, hits=0, added=0;
};
Session::Session() = default;
Session::~Session() = default;

void Session::Open(const std::string& key) {
    if(!pool.limit || std::getenv("MBS_GPU_MEM_FRACTION") ||
       g_gpuMultiWorker || g_gpuFftLowDirect || g_gpuPackingWork || g_gpuPackCacheToken ||
       gpu_multi_device_count(2)!=1) return;
    int device=-1;
    size_t free=0,total=0;
    if(cudaGetDevice(&device)!=cudaSuccess || (pool.device>=0&&pool.device!=device)
       || cudaMemGetInfo(&free,&total)!=cudaSuccess) return;
    pool.device=device;
    if(free+pool.used<4096*MiB){pool.Trim(0);return;}
    // Keep at least 3/4 of initially free memory for the solver and others.
    const size_t budget=std::min(pool.limit,(free+pool.used)/4);
    pool.Trim(budget);
    if(!budget) return;
    state.reset(new State);
    state->old.recipe=key;
    for(auto i=pool.lru.begin();i!=pool.lru.end();++i) if(i->recipe==key) {
        state->old=std::move(*i);
        pool.used-=state->old.bytes;
        pool.lru.erase(i);
        break;
    }
    state->available=budget-state->old.bytes;
}

bool Session::Restore(int start,std::vector<PreparedOrientation>& prepared,
                      std::vector<double>& incoming,std::vector<double>& outgoing) const {
    if(!state)return false;
    const auto& snapshot=state->old.packets;
    const auto item=snapshot.find({start,int(prepared.size())});
    if(item==snapshot.end())return false;
    const auto& b=*item->second;
    incoming=b.incoming;outgoing=b.outgoing;
    for(size_t i=0;i<prepared.size();++i) {
        prepared[i].sinZenith=b.weights[i];
        prepared[i].extinctionOt=b.extinction[i];
    }
    return true;
}

bool Session::Evaluate(HandlerPO& handler,int start,const std::vector<PreparedOrientation>& prepared,
                       const std::vector<double>& incoming,const std::vector<double>& outgoing,
                       Arr2D& full,Arr2D& noShadow) {
    const Range range(start,int(prepared.size()));
    const auto& snapshot=state->old.packets;
    const auto item=snapshot.find(range);
    const bool read=item!=snapshot.end();
    auto b=read ? item->second : std::make_shared<Packet>();
    Transfer transfer{b.get(),read,state->available-state->saved,false};
    struct Reset { ~Reset(){pending=nullptr;} } reset;
    pending=&transfer;
    if(!handler.HandleOrientationsToLocalGpu(prepared,0,range.second,full,noShadow))return false;
    if(read) {
        if(!transfer.bound)throw std::logic_error("unconsumed GPU beam packet");
        state->hits+=prepared.size();
    }else if(transfer.bound) {
        b->incoming=incoming; b->outgoing=outgoing;
        for(const auto& p:prepared) {
            b->weights.push_back(p.sinZenith);
            b->extinction.push_back(p.extinctionOt);
        }
        state->fresh.emplace(range,b);
        state->saved+=b->bytes;
        state->added+=prepared.size();
    }
    return true;
}

void Session::Commit() {
    if(!state)return;
    auto& group=state->old;
    group.packets.insert(state->fresh.begin(),state->fresh.end());
    group.bytes+=state->saved;
    if(group.bytes) {
        pool.used+=group.bytes;
        pool.lru.push_front(std::move(group));
    }
    std::fprintf(stderr,"GPU beam reuse: hits=%zu saved=%zu bytes=%zu\n",
                 state->hits,state->added,pool.used);
    state.reset();
}
} // namespace GpuBeamReuse
