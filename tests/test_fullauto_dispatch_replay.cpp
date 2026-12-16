#include "FullAutoDispatchReplay.h"
#include <cassert>

int main()
{
    using namespace FullAutoDispatchReplay;
    const std::string a="GPU-11111111-2222-3333-4444-555555555555";
    const std::string b="GPU-22222222-2222-3333-4444-555555555555";
    const std::string prefix="path/visible="+a+","+b+"\nthreads=6\n";
    const std::string shadow="po_shadow_model=projected\n";
    const auto at=prefix.size()+shadow.size();
    const std::string trial=prefix+shadow+"visible="+a+","+b+"\ngpu="+a+"\n";
    const std::string saved=prefix+shadow+"visible="+a+"\ngpu="+a+"\n";
    const auto hash=[](const std::string& text){return "["+text+"]";};
    int calls=0;
    auto peer=[&](const std::string& x,const std::string& y){++calls;return x==a&&y==b;};
    for (const auto& id:{hash(saved),hash(hash(saved)+"\njoined_rosette_cpu_facets_v1"),
                         hash(prefix+saved.substr(at))}) {
        auto current=trial;
        assert(OriginalMask(current,at,a,b,id+"\n",prefix.size(),hash,peer));
        assert(current==saved);
    }
    assert(calls==3);
    auto current=trial;
    const auto id=hash(saved)+"\n";
    assert(!OriginalMask(current,at,a,b,id,0,hash,[](std::string,std::string){return false;}));
    assert(!OriginalMask(current,at,b,a,id,0,hash,peer));
    assert(!OriginalMask(current,at,a,a,id,0,hash,peer));
    assert(!OriginalMask(current,at,a,b,hash("other inputs")+"\n",0,hash,peer));
    assert(!OriginalMask(current,5,a,b,id,0,hash,peer));
    assert(!OriginalMask(current,at,a,b,hash(prefix+saved.substr(at))+"\n",std::string::npos,hash,peer));
    assert(current==trial && calls==3);
    current.replace(0,4,"changed");
    const auto before=current;
    assert(!OriginalMask(current,at+3,a,b,id,0,hash,peer));
    assert(current==before && calls==3);
    return 0;
}
