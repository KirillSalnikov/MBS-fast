#include "../src/scattering/ReturnedBeams.h"
#include <cassert>

int main()
{
    {
        ReturnedBeams deep;
        Beam ray;
        ray.nVertices=0;
        for(int i=0;i<=240;++i)
            ray.SetTracingParams(2,i,(i%7==2||i==240)?Location::Out:Location::In);
        deep.Append(ray);
        auto it=deep.begin();
        for(int i=0;i<=240;++i)
            assert((*it).GetLocationByActNumber(i)==((i%7==2||i==240)?Location::Out:Location::In));
        ray.SetTracingParams(2,240,Location::In);
        assert(ray.GetLocationByActNumber(240)==Location::In);
    }
    ReturnedBeams storage;
    for (int count : {0, 3, MAX_VERTEX_NUM}) {
        Beam ray;
        ray.nVertices = count;
        for (int i = 0; i < count; ++i)
            ray.arr[i] = Point3f(i + .25, -i, count + .75, -i - .5);
        ray.direction = Point3f(0, 0, 1);
        ray.polarizationBasis = Point3f(0, 1, 0);
        ray.J.Fill(complex(count, -count));
        ray.nActs = 7;
        ray.location = Location::Out;
        ray.locations = 65;
        ray.lastFacetId = count + 3;
        ray.id = count + 2;
        ray.opticalPath = 12.25;
        ray.front = -1.5;
        storage.Append(ray);
    }
    for (int pass = 0; pass < 2; ++pass) {
        auto it = storage.begin();
        for (int count : {0, 3, MAX_VERTEX_NUM}) {
            assert(it != storage.end());
            Beam &ray = *it;
            assert(ray.nVertices == count && ray.lastFacetId == count + 3);
            assert(ray.nActs == 7 && ray.location == Location::Out && ray.locations == 65);
#ifdef _TRACK_ALLOW
            assert(ray.id == count + 2);
#endif
            assert(ray.front == -1.5 && ray.opticalPath == 12.25);
            assert(ray.direction.cz == 1 && ray.polarizationBasis.cy == 1);
            assert(abs(ray.J.m12 - complex(count, -count)) == 0);
            for (int i = 0; i < count; ++i) {
                const auto &point = ray.arr[i];
                assert(point.cx == i + .25 && point.cy == -i && point.cz == count + .75);
                assert(point.d_param == -i - .5);
                ray.arr[i] = Point3f(0, 0, 0);
            }
            ray.J.Fill(complex(0, 0));
            ++it;
        }
        assert(!(it != storage.end()));
    }
    storage.Clear();
    assert(storage.size() == 0);
    // Crossing both arena boundaries, out-of-order task completion, empty
    // spans, and a shadow prefix must all preserve depth-first iteration.
    Beam ray;
    ray.direction = Point3f(0, 0, 1);
    ray.polarizationBasis = Point3f(0, 1, 0);
    ray.J.Fill(complex(1, 0));
    ray.locations = 0;
    ray.nActs = 1;
    ray.location = Location::Out;
    ray.opticalPath = 1;
    ray.front = 0;
    ray.nVertices=9;
    for(int v=0;v<9;++v) ray.arr[v]=Point3f(v,0,0);
    ray.lastFacetId=-1;
    storage.Append(ray);
    storage.OpenLanes(2,4);
    for(int group:{2,0,3,1}){
        const int lane=group%2;
        auto &target=storage.Lane(lane);
        const size_t first=target.size();
        for(int i=0;i<(group==1?0:1100);++i){
            ray.lastFacetId=group*1100+i;
            target.Append(ray);
        }
        storage.RecordSpan(group,lane,first);
    }
    storage.FinishLanes();
    assert(storage.size()==3301);
    auto it=storage.begin();
    assert((*it).lastFacetId==-1);
    ++it;
    for(int group:{0,2,3})
        for(int n=0;n<1100;++n,++it){
            assert(it!=storage.end());
            assert((*it).lastFacetId==group*1100+n && (*it).arr[8].cx==8);
        }
    assert(!(it!=storage.end()));
    storage.Clear();
    assert(storage.size()==0);
}
