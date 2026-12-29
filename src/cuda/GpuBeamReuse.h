#pragma once

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

class HandlerPO;
class Arr2D;
struct PreparedOrientation;

namespace GpuBeamReuse {
// Apply the worker's current policy even when this particular request
// has no packets to restore. Zero also evicts previously saved groups.
void SetCacheLimit(std::size_t bytes);

// A session spans one worker request. Only the consumer performs CUDA
// operations. The producer reads an immutable snapshot of completed packets.
class Session {
    struct State;
    std::unique_ptr<State> state;
public:
    Session();
    ~Session();
    void Open(const std::string& key);
    bool Active() const { return bool(state); }
    bool Restore(int start, std::vector<PreparedOrientation>& prepared,
                 std::vector<double>& incoming, std::vector<double>& outgoing) const;
    bool Evaluate(HandlerPO& handler, int start, const std::vector<PreparedOrientation>& prepared,
                  const std::vector<double>& incoming, const std::vector<double>& outgoing,
                  Arr2D& full, Arr2D& noShadow);
    void Commit();
};
} // namespace GpuBeamReuse
