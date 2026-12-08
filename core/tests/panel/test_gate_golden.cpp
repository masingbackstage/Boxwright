// Gate test (MODEL §9.0): with ModelOptions::enablePanels == false the engine must reproduce the pre-panel IR bit for
// bit. Two checks:
//  - portable, run everywhere: with panels off, the panel-only inputs (wall material, tolex, plate boundary) leave the IR
//    bit for bit unchanged, so the panel module is not reached at all;
//  - golden, hidden ([.] tag, run by hand): a hash of the float32 IR against the build that preceded the panel module
//    (commit 094c901). Libm and compiler differ between toolchains, so the hash holds only on the toolchain that captured
//    it (gcc 15, Arch Linux); the CI runners (gcc 11 / MSVC) give other bits for the same arithmetic. Run it there with
//    `bw_core_tests "[panel][gate][golden]"`.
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

TEST_CASE("panel gate: with panels off the panel-only inputs leave the IR bit for bit unchanged", "[panel][gate]") {
    const CabinetConfig base = presets::defaultConfig();
    REQUIRE(!base.model.enablePanels);
    CabinetConfig changed = base;
    changed.cabinet.materialId = "mdf";
    changed.cabinet.tolex = !base.cabinet.tolex;
    changed.cabinet.panelBoundary = PanelBoundary::Clamped;
    RenderSpec spec;
    IrEngine a;
    IrEngine b;  // a separate engine, so no cache is shared between the two
    const IrResult ra = a.generate(base, spec);
    const IrResult rb = b.generate(changed, spec);
    REQUIRE(!ra.ir.empty());
    REQUIRE(ra.ir.size() == rb.ir.size());
    CHECK(hashFloats(ra.ir) == hashFloats(rb.ir));
    CHECK(std::memcmp(ra.ir.data(), rb.ir.data(), ra.ir.size() * sizeof(float)) == 0);
}

TEST_CASE("panel gate: enablePanels=false reproduces the pre-panel default IR bit for bit", "[.][panel][gate][golden]") {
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
