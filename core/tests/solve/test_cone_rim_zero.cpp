// D1 (MODEL §8.1, §4.2): a cone-rim microphone at 0 cm sits on the aperture plane of its driver, so its diaphragm points
// lie on a stair-case face. An exact face test left every point outside the stair-case, and the IR was silent (−2966 dB
// on the 4x12). These engine-level checks cover that placement on the 1x12 and the 4x12.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;

namespace {

// Non-silent, stated before the run: peak |IR| above 1e-4 of full scale. The same bound as test_engine_closemic.
constexpr double kNonSilentPeak = 1e-4;

// Default configuration with the layout's external size and driver placement (as in test_engine_closemic).
CabinetConfig withLayout(Layout layout) {
    CabinetConfig c = presets::defaultConfig();
    const ExternalSize s = defaultCabinetSize(layout);
    c.cabinet.layout = layout;
    c.cabinet.width = s.width;
    c.cabinet.height = s.height;
    c.cabinet.depth = s.depth;
    c.cabinet.drivers.clear();
    applyLayout(c);
    return c;
}

CabinetConfig coneRimAtZero(CabinetConfig c) {
    c.mic.reference = MicReference::ConeRim;
    c.mic.distance = 0.0;
    c.mic.speakerIndex = 0;
    return c;
}

bool allFinite(const std::vector<float>& x) {
    for (const float v : x)
        if (!std::isfinite(v)) return false;
    return true;
}

double peakAbs(const std::vector<float>& x) {
    double p = 0.0;
    for (const float v : x) p = std::max(p, std::abs(static_cast<double>(v)));
    return p;
}

void requireFiniteNonSilent(const std::string& label, const CabinetConfig& c) {
    IrEngine eng;
    const IrResult r = eng.generate(c, RenderSpec{});  // 48 kHz, default length
    const double pk = peakAbs(r.ir);
    std::printf("[cone-rim] %-5s peak %.3e, warnings %zu\n", label.c_str(), pk, r.diag.warnings.size());
    CHECK(allFinite(r.ir));
    CHECK(pk > kNonSilentPeak);
    // With the face tolerance every diaphragm point is inside the stair-case, so no point is left out.
    for (const auto& w : r.diag.warnings) {
        std::printf("[cone-rim]   warning: %s\n", w.c_str());
        CHECK(w.find("lie outside the waveguide") == std::string::npos);
    }
}

}  // namespace

TEST_CASE("cone-rim mic at 0 cm: 1x12 gives a finite non-silent IR with every diaphragm point inside",
          "[engine][cone-rim]") {
    requireFiniteNonSilent("1x12", coneRimAtZero(withLayout(Layout::L1x12)));
}

TEST_CASE("cone-rim mic at 0 cm: 4x12 gives a finite non-silent IR with every diaphragm point inside",
          "[engine][cone-rim]") {
    requireFiniteNonSilent("4x12", coneRimAtZero(withLayout(Layout::L4x12)));
}
