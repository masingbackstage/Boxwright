// Close-mic cases of the multi-driver layouts (MODEL §8.1, §15 item 27). With the default microphone (2 cm from the dust
// cap of speaker 0) the capsule sits in that driver's waveguide, and every other driver reaches it only through that
// mouth. These engine-level checks cover every builtin cabinet, every layout, speaker index 1, the baffle plane at 0 cm,
// the test-6 pre-onset criterion, and the bit-identity of cold and warm runs.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;

namespace {

// Non-silent (stated before the run): peak |IR| above 1e-4 of full scale. The default applied gain is 0.01.
constexpr double kNonSilentPeak = 1e-4;

CabinetConfig closeMic(CabinetConfig c, int speaker = 0) {
    c.mic.reference = MicReference::DustCap;
    c.mic.distance = 0.02;
    c.mic.speakerIndex = speaker;
    return c;
}

// Default configuration with the layout's external size and driver placement (applyLayout keeps the size as it is).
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

const char* layoutName(Layout l) {
    switch (l) {
        case Layout::L1x12: return "1x12";
        case Layout::L2x12: return "2x12";
        case Layout::L4x12: return "4x12";
        case Layout::L4x12Oversized: return "4x12 oversized";
        case Layout::Custom: return "custom";
        case Layout::L4x12Slant: return "4x12 slant";
    }
    return "?";
}

double peakAbs(const std::vector<float>& x) {
    double p = 0.0;
    for (const float v : x) p = std::max(p, std::abs(static_cast<double>(v)));
    return p;
}

bool allFinite(const std::vector<float>& x) {
    for (const float v : x)
        if (!std::isfinite(v)) return false;
    return true;
}

bool bitIdentical(const std::vector<float>& a, const std::vector<float>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
}

// Any warning that says a driver's path was left out (MODEL §8.1). The close-mic cases must not trigger one.
bool hasOmittedPath(const std::vector<std::string>& warnings) {
    for (const std::string& w : warnings)
        if (w.find("omitted") != std::string::npos || w.find("behind the baffle plane") != std::string::npos) return true;
    return false;
}

void checkRun(const std::string& label, const CabinetConfig& c) {
    const RenderSpec spec;  // 48 kHz, default length
    IrEngine eng;
    const IrResult r = eng.generate(c, spec);
    const double pk = peakAbs(r.ir);
    std::printf("[closemic] %-30s N_fft %d, peak %.3e, residual %.1f dB, warnings %zu, generate %.0f ms\n", label.c_str(),
                r.diag.nfftUsed, pk, r.diag.tailResidualDb, r.diag.warnings.size(), r.diag.generateMs);
    CHECK(allFinite(r.ir));
    CHECK(pk > kNonSilentPeak);
    // Slanted box with a tilt (MODEL §15 item 33): with the close mic in an upper driver's waveguide, the lower drivers' paths into
    // that mouth are omitted with a warning by design. At θ = 0 the drivers are coplanar and nothing is omitted.
    const bool expectOmission = c.cabinet.layout == Layout::L4x12Slant && c.cabinet.slantAngleDeg > 0.0;
    if (expectOmission) CHECK(hasOmittedPath(r.diag.warnings));
    else CHECK(!hasOmittedPath(r.diag.warnings));
}

} // namespace

TEST_CASE("close mic: every builtin cabinet preset gives a finite non-silent IR at 48 kHz", "[engine][closemic]") {
    for (const auto& p : presets::builtinCabinets()) checkRun(p.id, closeMic(p.config, 0));
}

TEST_CASE("close mic: every layout gives a finite non-silent IR at 48 kHz", "[engine][closemic]") {
    for (const Layout l : {Layout::L1x12, Layout::L2x12, Layout::L4x12, Layout::L4x12Oversized})
        checkRun(std::string("layout ") + layoutName(l), closeMic(withLayout(l), 0));
}

TEST_CASE("close mic: speaker index 1 and the baffle plane at 0 cm give finite non-silent IRs", "[engine][closemic]") {
    for (const Layout l : {Layout::L2x12, Layout::L4x12}) {
        checkRun(std::string(layoutName(l)) + " speaker 1", closeMic(withLayout(l), 1));
        CabinetConfig plane = withLayout(l);
        plane.mic.reference = MicReference::BafflePlane;
        plane.mic.distance = 0.0;
        plane.mic.speakerIndex = 0;
        checkRun(std::string(layoutName(l)) + " baffle plane 0 cm", plane);
    }
}

TEST_CASE("close mic: test-6 pre-onset criterion (2x12, 4x12); window reported, asserted only when non-empty",
          "[engine][closemic][causality]") {
    for (const Layout l : {Layout::L2x12, Layout::L4x12}) {
        CabinetConfig c = closeMic(withLayout(l), 0);
        c.output.trimBulkDelay = false;  // the pre-onset criterion needs the full propagation delay (MODEL §16 test 6)
        const RenderSpec spec;
        IrEngine eng;
        const IrResult r = eng.generate(c, spec);
        const double fs = spec.sampleRate;
        const double t0 = r.diag.bulkDelaySeconds;
        // Test 6 uses a 32-sample guard band; at the close mic the nominal onset is only a few samples into the buffer.
        const auto nPre = static_cast<std::size_t>(std::max(0.0, std::floor(t0 * fs - 32.0)));
        double ePre = 0.0, eTot = 0.0;
        for (std::size_t n = 0; n < r.ir.size(); ++n) {
            const double v = static_cast<double>(r.ir[n]) * r.ir[n];
            eTot += v;
            if (n < nPre) ePre += v;
        }
        const double preDb = 10.0 * std::log10(std::max(ePre, 1e-300) / eTot);
        std::printf("[closemic] %s pre-onset: t0 %.4f ms (%.2f samples), window %zu samples, energy %.1f dB re total%s\n",
                    layoutName(l), 1e3 * t0, t0 * fs, nPre, preDb, nPre == 0 ? " (window empty: check not applicable)" : "");
        if (nPre > 0) CHECK(preDb < -60.0);
    }
}

TEST_CASE("close mic: cold and warm runs are bit-identical (2x12, 4x12)", "[engine][closemic][determinism]") {
    for (const Layout l : {Layout::L2x12, Layout::L4x12}) {
        const CabinetConfig c = closeMic(withLayout(l), 0);
        const RenderSpec spec;
        IrEngine e1, e2;
        const IrResult a = e1.generate(c, spec);
        const IrResult b = e2.generate(c, spec);   // second cold engine
        const IrResult a2 = e1.generate(c, spec);  // warm engine
        CHECK(bitIdentical(a.ir, b.ir));
        CHECK(bitIdentical(a.ir, a2.ir));
        CHECK(a.configHash == b.configHash);
    }
}
