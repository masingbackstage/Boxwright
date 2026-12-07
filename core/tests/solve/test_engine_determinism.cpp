// Cache-history independence (MODEL §11.5, §12): a warm engine must return the bit-identical IR of a cold engine
// for the same configuration, whatever it rendered before. The per-grid caches (one entry per N_fft of the aliasing
// loop) and the even-bin reuse across grids are exact only if every cached value is a pure function of its key.
//
// The configuration is reduced (no breakup, no cavity modes, coarse waveguide) only to keep the run time short;
// every cache layer is still exercised.
#include <catch2/catch_test_macros.hpp>

#include <cstdio>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;

namespace {

CabinetConfig smallConfig() {
    CabinetConfig c = presets::defaultConfig();
    c.model.enableBreakup = false;
    c.model.enableCavityModes = false;
    c.model.waveguideSections = 8;
    c.model.waveguideMaxModes = 6;
    c.mic.reference = MicReference::BafflePlane;
    c.mic.distance = 0.05;
    return c;
}

bool sameIr(const IrResult& a, const IrResult& b) {
    if (a.ir.size() != b.ir.size()) return false;
    for (std::size_t n = 0; n < a.ir.size(); ++n)
        if (a.ir[n] != b.ir[n]) return false;
    return true;
}

} // namespace

TEST_CASE("engine: warm caches give the bit-identical IR of a cold engine", "[engine][determinism]") {
    const CabinetConfig target = smallConfig();
    RenderSpec spec;
    spec.irLength = 1024;

    IrEngine cold;
    const IrResult ref = cold.generate(target, spec);
    REQUIRE(!ref.ir.empty());
    std::printf("[determinism] reference N_fft %d\n", ref.diag.nfftUsed);

    SECTION("same config twice") {
        IrEngine e;
        (void)e.generate(target, spec);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
    SECTION("after a different mic position (L3 changed, L0-L2 warm)") {
        IrEngine e;
        CabinetConfig other = target;
        other.mic.distance = 0.10;
        other.mic.offsetX += 0.02;
        (void)e.generate(other, spec);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
    SECTION("after a longer IR (larger grids cached first)") {
        IrEngine e;
        RenderSpec longer = spec;
        longer.irLength = 4096;
        (void)e.generate(target, longer);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
    SECTION("after a different amp (only L4 changed)") {
        IrEngine e;
        CabinetConfig other = target;
        other.amp.outputResistance = 2.0;
        (void)e.generate(other, spec);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
}
