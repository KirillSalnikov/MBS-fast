#pragma once

#include <string>

namespace FullAutoDispatchReplay {
// A single saved worker can move between equivalent boards on one host.
// The operator explicitly exposes both UUIDs and selects only the second
// for dispatch. Restore the exact previous *mask field* in a trial copy.
// Never remove a user-supplied argument or search for a substring in paths.
template<class HashFn, class PeerCheck>
bool OriginalMask(std::string& fingerprint, size_t maskAt,
                  const std::string& source, const std::string& target,
                  const std::string& saved, size_t implicitShadow,
                  HashFn hash, PeerCheck peers)
{
    if (source.size()!=40 || target.size()!=40 || source==target ||
        source.compare(0,4,"GPU-") || target.compare(0,4,"GPU-")) return false;
    const std::string field="visible="+source+","+target+"\ngpu="+source+"\n";
    if (maskAt>=fingerprint.size() || fingerprint.compare(maskAt,field.size(),field)) return false;
    std::string trial=fingerprint;
    trial.erase(maskAt+8+source.size(),1+target.size());
    const std::string id=hash(trial);
    bool matches=saved==id+"\n" || saved==hash(id+"\njoined_rosette_cpu_facets_v1")+"\n";
    const std::string shadow="po_shadow_model=projected\n";
    if (!matches && implicitShadow<maskAt && !trial.compare(implicitShadow,shadow.size(),shadow)) {
        std::string legacy=trial;
        legacy.erase(implicitShadow,shadow.size());
        matches=saved==hash(legacy)+"\n";
    }
    if (!matches || !peers(source,target)) return false;
    fingerprint.swap(trial);
    return true;
}
}
