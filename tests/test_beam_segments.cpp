#include "../src/cuda/BeamSegmentPlan.h"
#include <cassert>
#include <iostream>

int main()
{
    using namespace BeamSegmentPlan;
    assert(WideVoltaGrid(7, 0, 64, 1024));
    assert(WideVoltaGrid(7, 0, 64, 1197 * 64));
    assert(!WideVoltaGrid(7, 0, 64, 1023));
    assert(!WideVoltaGrid(7, 0, 64, 15 * 4));
    assert(!WideVoltaGrid(7, 0, 128, 6144));
    assert(!WideVoltaGrid(7, 5, 64, 6144));
    assert(!WideVoltaGrid(8, 6, 64, 6144));
    assert(Consumer(0, 100000) == 0 && Consumer(8193, 100000) == 0);
    assert(Consumer(128, 100940) == 256);
    assert(Consumer(256, 100940) == 256);
    assert(Consumer(512, 100940) == 512);
    assert(Consumer(4096, 8451) == 256);
    assert(Consumer(12, 68200) == 512);
    assert(Consumer(12, 16000) == Standard(12, 16000));
    for (std::size_t cells=1; cells<=8192; ++cells) {
        for (auto beams : {2048, 4096, 8191, 8192, 16384, 32768, 65536, 1048576}) {
            const int count=Consumer(cells, beams);
            const int old=std::min({256, beams/64, int((65536+cells-1)/cells)});
            assert(Standard(cells, beams)==old);
            assert(count>=old && count<=512 && count<=beams/32);
            assert(cells*count<=1048576);
        }
    }
    std::cout << "PASS segment limits, legacy dispatch and scratch capacity\n";
}
