#pragma once

#include "../Beam.h"
#include <cstring>
#include <memory>
#include <vector>

// A traced aperture can contain up to MAX_VERTEX_NUM vertices, but usually
// occupies only a fraction of that array. Keep terminal rays in trace order
// and store their actual vertices contiguously at full geometry precision.
class ReturnedBeams
{
    struct Ray
    {
        Light light;
        Track track;
        Matrix2x2c jones;
        double opticalPath, front;
        int reflections, facet, vertexCount;
        Location location;
        size_t firstVertex;
#ifdef _DEBUG
        std::vector<Polygon> pols;
        std::vector<Vector3f> dirs;
        std::vector<double> ops;
#endif
    };
    // A deep trace can emit hundreds of thousands of rays before diffraction.
    // Append fixed-size blocks without relocating the entire orientation.
    static constexpr size_t rayBlockSize=1024, vertexBlockSize=8192;
    static_assert(MAX_VERTEX_NUM <= vertexBlockSize, "aperture must fit in a vertex block");
    std::vector<std::vector<Ray>> rays;
    std::vector<std::vector<Point3f>> vertices;
    size_t rayCount=0, vertexBlock=0;
    struct Span { size_t lane=0, first=0, count=0; };
    std::vector<std::unique_ptr<ReturnedBeams>> buffers;
    std::vector<Span> spans;
    size_t gathered=0;
public:
    unsigned traceLanes=1;
    bool shareTeam=false;
    bool profileRoots=false;
    double helperCpuSeconds=0,prepareHelperCpuSeconds=0;
    size_t TraceGroupCount() const { return spans.size(); }
    void OpenLanes(unsigned count, size_t groups)
    {
        for(unsigned n=0;n<count;++n) buffers.emplace_back(new ReturnedBeams);
        spans.resize(groups);
    }
    ReturnedBeams &Lane(size_t n) { return *buffers[n]; }
    void RecordSpan(size_t group,size_t lane,size_t start)
    {
        auto &span=spans[group];span.lane=lane;span.first=start;
        span.count=buffers[lane]->rayCount-start;
    }
    void FinishLanes()
    {
        for(const auto &span:spans) gathered+=span.count;
    }
    void Clear()
    {
        for(auto &block:rays) block.clear();
        for(auto &block:vertices) block.clear();
        buffers.clear();spans.clear();gathered=0;helperCpuSeconds=prepareHelperCpuSeconds=0;
        rayCount=0;
        vertexBlock=0;
    }

    size_t size() const { return rayCount+gathered; }

    void Append(const Beam &beam)
    {
        if (beam.nVertices < 0 || beam.nVertices > MAX_VERTEX_NUM)
            throw std::runtime_error("invalid returned aperture vertex count");
        const size_t block=rayCount/rayBlockSize;
        if(block==rays.size()){
            rays.emplace_back();
            rays.back().reserve(rayBlockSize);
        }
        if(!vertices.empty() && vertices[vertexBlock].size()+beam.nVertices>vertexBlockSize)
            ++vertexBlock;
        if(vertexBlock==vertices.size()){
            vertices.emplace_back();
            vertices.back().reserve(vertexBlockSize);
        }
        auto &points=vertices[vertexBlock];
        rays[block].emplace_back();
        Ray &ray=rays[block].back();
        ++rayCount;
        ray.light = static_cast<const Light &>(beam);
        ray.track.locations = beam.locations;
#ifdef _TRACK_ALLOW
        ray.track.id = beam.id;
#endif
        ray.jones = beam.J;
        ray.opticalPath = beam.opticalPath;
        ray.front = beam.front;
        ray.reflections = beam.nActs;
        ray.facet = beam.lastFacetId;
        ray.location = beam.location;
        ray.vertexCount = beam.nVertices;
        ray.firstVertex = vertexBlock*vertexBlockSize+points.size();
        points.insert(points.end(), beam.arr, beam.arr + beam.nVertices);
#ifdef _DEBUG
        ray.pols = beam.pols;
        ray.dirs = beam.dirs;
        ray.ops = beam.ops;
#endif
    }

    // Each iterator reconstructs one mutable Beam for the existing PO
    // preprocessing pass. Changes to that beam stay local to the pass.
    class Iterator
    {
        const ReturnedBeams &storage;
        size_t index;
        size_t local, endIndex, nextSpan=0;
        const ReturnedBeams *part;
        Beam beam;
        void SetSpan()
        {
            // A slice may start inside a span of another root worker.
            while(index>=endIndex && nextSpan<storage.spans.size()){
                const Span &span=storage.spans[nextSpan++];
                part=storage.buffers[span.lane].get();
                local=span.first+(index-endIndex);
                endIndex+=span.count;
            }
        }
    public:
        Iterator(const ReturnedBeams &s, size_t i) : storage(s), index(i), local(i),
            endIndex(s.rayCount), part(&s) { if(i<s.size()) SetSpan(); }
        Iterator(const Iterator &o) : storage(o.storage),index(o.index),local(o.local),
            endIndex(o.endIndex),nextSpan(o.nextSpan),part(o.part) {}
        bool operator!=(const Iterator &other) const { return index != other.index; }
        void operator++() { ++index; ++local; if(index==endIndex) SetSpan(); }
        Beam &operator*()
        {
            const Ray &ray=part->rays[local/rayBlockSize][local%rayBlockSize];
            static_cast<Light &>(beam) = ray.light;
            beam.locations = ray.track.locations;
#ifdef _TRACK_ALLOW
            beam.id = ray.track.id;
#endif
            beam.J = ray.jones;
            beam.opticalPath = ray.opticalPath;
            beam.front = ray.front;
            beam.nActs = ray.reflections;
            beam.lastFacetId = ray.facet;
            beam.location = ray.location;
            beam.nVertices = ray.vertexCount;
            if (ray.vertexCount)
                std::memcpy(beam.arr, part->vertices[ray.firstVertex/vertexBlockSize].data() + ray.firstVertex%vertexBlockSize,
                            ray.vertexCount * sizeof(Point3f));
#ifdef _DEBUG
            beam.pols = ray.pols;
            beam.dirs = ray.dirs;
            beam.ops = ray.ops;
#endif
            return beam;
        }
    };
    Iterator begin() const { return Iterator(*this, 0); }
    Iterator end() const { return Iterator(*this, size()); }
};
