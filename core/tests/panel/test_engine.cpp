// Panels in the engine (MODEL §9.2, §9.5, §9.6): enablePanels reaches the coupled solve, the walls load the cavity and radiate to
// the microphone, and the engine's guarantees hold with panels on: caches are pure functions of their keys, a cancelled call
// leaves them exact, and the causality criterion of §16 test 6 still holds.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;

namespace {

CabinetConfig withPanels(CabinetConfig c, bool on) {
    c.model.enablePanels = on;
    return c;
}

// The reduced configuration of the determinism tests (no breakup, coarse waveguide); the cavity modes and the panels stay on.
CabinetConfig reducedPanelConfig() {
    CabinetConfig c = presets::defaultConfig();
    c.model.enableBreakup = false;
    c.model.waveguideSections = 8;
    c.model.waveguideMaxModes = 6;
    c.mic.reference = MicReference::BafflePlane;
    c.mic.distance = 0.05;
    c.model.enablePanels = true;
    return c;
}

bool sameIr(const IrResult& a, const IrResult& b) {
    if (a.ir.size() != b.ir.size()) return false;
    for (std::size_t n = 0; n < a.ir.size(); ++n)
        if (a.ir[n] != b.ir[n]) return false;
    return true;
}

bool bitIdentical(const std::vector<float>& a, const std::vector<float>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
}

} // namespace

TEST_CASE("panels: the engine couples the walls and reports the panel share", "[panel][engine]") {
    RenderSpec spec;
    const CabinetConfig c = presets::defaultConfig();
    IrEngine eOn, eOff;
    const auto t0 = std::chrono::steady_clock::now();
    const IrResult on = eOn.generate(withPanels(c, true), spec);
    const auto t1 = std::chrono::steady_clock::now();
    const IrResult off = eOff.generate(withPanels(c, false), spec);
    std::printf("[panel-engine] generate on %.1f ms, off %.1f ms\n",
                std::chrono::duration<double, std::milli>(t1 - t0).count(),
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count());
    std::printf("[panel-engine] active %d, f_pan %.6e, warnings %zu\n", on.diag.panelsActive ? 1 : 0, on.diag.panelFraction,
                on.diag.warnings.size());
    for (const auto& w : on.diag.warnings) std::printf("[panel-engine]   warning: %s\n", w.c_str());
    for (const auto& p : on.diag.plates) {
        std::printf("[panel-engine]   %-7s lowest Hz:", p.wall.c_str());
        for (const double f : p.lowestHz) std::printf(" %.2f", f);
        std::printf("\n");
    }
    for (const auto& s : on.diag.stageMs) std::printf("[panel-engine]   stage %-24s %.1f ms\n", s.stage.c_str(), s.ms);
    double eDiff = 0.0, eRef = 0.0;
    for (std::size_t n = 0; n < off.ir.size() && n < on.ir.size(); ++n) {
        const double d = static_cast<double>(on.ir[n]) - off.ir[n];
        eDiff += d * d;
        eRef += static_cast<double>(off.ir[n]) * off.ir[n];
    }
    std::printf("[panel-engine] IR change re rigid: %.3e (energy ratio)\n", std::sqrt(eDiff / eRef));
    CHECK(on.diag.panelsActive);
    CHECK(!off.diag.panelsActive);
}

TEST_CASE("panels: warm caches give the bit-identical IR of a cold engine", "[panel][determinism]") {
    const CabinetConfig target = reducedPanelConfig();
    RenderSpec spec;
    spec.irLength = 1024;

    IrEngine cold;
    const IrResult ref = cold.generate(target, spec);
    REQUIRE(!ref.ir.empty());
    REQUIRE(ref.diag.panelsActive);

    SECTION("same config twice") {
        IrEngine e;
        (void)e.generate(target, spec);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
    SECTION("after a different mic position (transfers re-made, coupling warm)") {
        IrEngine e;
        CabinetConfig other = target;
        other.mic.distance = 0.10;
        other.mic.offsetX += 0.02;
        (void)e.generate(other, spec);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
    SECTION("after a different width (coupling re-made)") {
        IrEngine e;
        CabinetConfig other = target;
        other.cabinet.width += 0.05;
        (void)e.generate(other, spec);
        CHECK(sameIr(e.generate(target, spec), ref));
    }
}

TEST_CASE("panels: a cancelled generate throws and leaves the caches exact", "[panel][cancel]") {
    const CabinetConfig target = reducedPanelConfig();
    RenderSpec spec;
    spec.irLength = 1024;

    IrEngine cold;
    const IrResult ref = cold.generate(target, spec);
    REQUIRE(!ref.ir.empty());

    SECTION("flag set before the call") {
        IrEngine e;
        std::atomic<bool> cancel{true};
        e.setCancelFlag(&cancel);
        CHECK_THROWS_AS(e.generate(target, spec), GenerationCancelled);
        cancel = false;
        CHECK(sameIr(e.generate(target, spec), ref));
    }
    SECTION("flag set while the call runs, at several points") {
        for (const int delayMs : {2, 10, 25, 50, 100}) {
            IrEngine e;
            std::atomic<bool> cancel{false};
            e.setCancelFlag(&cancel);
            std::thread trigger([&cancel, delayMs] {
                std::this_thread::sleep_for(std::chrono::milliseconds(delayMs));
                cancel = true;
            });
            bool threw = false;
            try {
                (void)e.generate(target, spec);
            } catch (const GenerationCancelled&) {
                threw = true;
            }
            trigger.join();
            std::printf("[panel-cancel] delay %d ms: %s\n", delayMs, threw ? "cancelled" : "finished first");
            cancel = false;
            CHECK(sameIr(e.generate(target, spec), ref));
        }
    }
}

TEST_CASE("panels: test 6 causality holds with panels on (48 kHz, default 1x12)", "[validation][test6][panel]") {
    CabinetConfig c = withPanels(presets::defaultConfig(), true);
    c.output.trimBulkDelay = false;  // the pre-onset criterion needs the full propagation delay (MODEL §16)
    c.mic.reference = MicReference::BafflePlane;
    c.mic.distance = 1.0;  // t0 ≈ 2.9 ms, so the pre-onset window is non-empty
    RenderSpec spec;
    spec.sampleRate = 48000.0;
    spec.irLength = 4096;
    IrEngine e1, e2;
    const IrResult a = e1.generate(c, spec);
    const IrResult b = e2.generate(c, spec);
    const IrResult a2 = e1.generate(c, spec);  // cached path
    REQUIRE(a.diag.panelsActive);
    const double t0 = a.diag.bulkDelaySeconds;
    const double fs = spec.sampleRate;
    const auto nPre = static_cast<std::size_t>(std::max(0.0, std::floor(t0 * fs - 32.0)));
    double ePre = 0.0, eTot = 0.0;
    for (std::size_t n = 0; n < a.ir.size(); ++n) {
        const double v = static_cast<double>(a.ir[n]) * a.ir[n];
        eTot += v;
        if (n < nPre) ePre += v;
    }
    const double preDb = 10.0 * std::log10(std::max(ePre, 1e-300) / eTot);
    std::printf("[panel-test6] t0 %.4f ms, pre-onset window %zu samples, energy %.1f dB re total, tail residual %.1f dB, "
                "nfft %d, f_pan %.3e, generate %.1f ms\n",
                t0 * 1e3, nPre, preDb, a.diag.tailResidualDb, a.diag.nfftUsed, a.diag.panelFraction, a.diag.generateMs);
    CHECK(nPre > 0);
    CHECK(preDb < -60.0);
    CHECK(a.diag.tailResidualDb < -80.0);
    CHECK(bitIdentical(a.ir, b.ir));
    CHECK(bitIdentical(a.ir, a2.ir));
}
