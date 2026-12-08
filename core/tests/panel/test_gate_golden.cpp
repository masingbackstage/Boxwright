// Gate test (MODEL §9.0): with ModelOptions::enablePanels == false the engine must reproduce the pre-panel IR bit for
// bit. The reference hash was captured from the build that preceded the panel module (phase 4, commit 094c901) with the
// default configuration and the default RenderSpec. The hash is of the float32 bit patterns, so it is platform specific
// (gcc/Linux); see the caveat in the phase 4 report.
#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;

namespace {

// Golden value of the pre-panel engine (commit 094c901): defaultConfig(), RenderSpec{}, enablePanels = false.
constexpr uint64_t kGoldenDefaultIrHash = 0x050d5959090636caull;

// FNV-1a, 64 bit, over the little-endian bytes of each float32 bit pattern. Integer arithmetic only (no FP compare).
uint64_t hashFloats(const std::vector<float>& x) {
    uint64_t h = 1469598103934665603ull;
    for (const float v : x) {
        uint32_t bits = 0;
        std::memcpy(&bits, &v, sizeof bits);
        for (int b = 0; b < 4; ++b) {
            h ^= static_cast<uint64_t>((bits >> (8 * b)) & 0xFFu);
            h *= 1099511628211ull;
        }
    }
    return h;
}

} // namespace

TEST_CASE("panel gate: enablePanels=false reproduces the pre-panel default IR bit for bit", "[panel][gate]") {
    const CabinetConfig c = presets::defaultConfig();
    REQUIRE(!c.model.enablePanels);
    RenderSpec spec;
    IrEngine engine;
    const IrResult r = engine.generate(c, spec);
    REQUIRE(!r.ir.empty());
    const uint64_t h = hashFloats(r.ir);
    INFO("hash 0x" << std::hex << h << " samples " << std::dec << r.ir.size());
    CHECK(h == kGoldenDefaultIrHash);
}
