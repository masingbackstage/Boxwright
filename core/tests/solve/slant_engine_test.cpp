// Slanted box at the engine level (MODEL §5.6, §16 rows 31–35). Criteria and tolerances are those of §16, stated before the
// run. Where §15 item 28 says the long-ring residual is not met, the affected case is tagged [!shouldfail] and its measured
// values are printed; no bound is changed.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;

namespace {

// Non-silent (as in test_engine_closemic.cpp): peak |IR| above 1e-4 of full scale.
constexpr double kNonSilentPeak = 1e-4;

// The built-in generic-4x12-slant-closed preset (front-loaded, closed, 15° slant, 0.77 × 0.755 × 0.365 m).
CabinetConfig slantPreset() {
    const std::vector<presets::CabinetPreset> all = presets::builtinCabinets();
    const auto found = std::find_if(all.begin(), all.end(), [](const presets::CabinetPreset& p) { return p.id == "generic-4x12-slant-closed"; });
    REQUIRE(found != all.end());
    return found->config;
}

// The default close mic: 2 cm from the dust cap of speaker 0 (MODEL §10).
CabinetConfig closeMic(CabinetConfig c) {
    c.mic.reference = MicReference::DustCap;
    c.mic.distance = 0.02;
    c.mic.speakerIndex = 0;
    return c;
}

// The baffle-plane mic at 1 m, as in test 6 of test_cabinet_presets.cpp.
CabinetConfig mic1m(CabinetConfig c) {
    c.mic.reference = MicReference::BafflePlane;
    c.mic.distance = 1.0;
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

std::size_t peakIndex(const std::vector<float>& x) {
    std::size_t best = 0;
    for (std::size_t n = 1; n < x.size(); ++n)
        if (std::abs(x[n]) > std::abs(x[best])) best = n;
    return best;
}

bool bitIdentical(const std::vector<float>& a, const std::vector<float>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
}

// Warnings that say a path was left out (MODEL §8.1), reported for the slant (§15 item 33) and not asserted.
std::vector<std::string> omissionWarnings(const std::vector<std::string>& warnings) {
    std::vector<std::string> out;
    for (const std::string& w : warnings)
        if (w.find("omitted") != std::string::npos || w.find("behind the baffle plane") != std::string::npos) out.push_back(w);
    return out;
}

// 1/3-octave power averages of a magnitude response (MODEL §16 row 34): the nominal ISO 266 centres, each band spanning
// centre·2^(±1/6); the power is the mean of 10^(dB/10) over the response points inside the band.
struct BandDb {
    double centre = 0.0;
    double db = 0.0;
};
std::vector<BandDb> thirdOctaveDb(const std::vector<CurvePoint>& r, const std::vector<double>& centres) {
    std::vector<BandDb> out;
    const double half = std::pow(2.0, 1.0 / 6.0);
    for (const double centre : centres) {
        const double f1 = centre / half, f2 = centre * half;
        double sum = 0.0;
        std::size_t n = 0;
        for (const CurvePoint& p : r) {
            if (p.frequency >= f1 && p.frequency <= f2) {
                sum += std::pow(10.0, p.magnitudeDb / 10.0);
                ++n;
            }
        }
        if (n == 0) continue;
        out.push_back({centre, 10.0 * std::log10(sum / static_cast<double>(n))});
    }
    return out;
}

// MODEL §16 row 6 for one configuration at one rate, with the criteria of test_cabinet_presets.cpp: trim off, the pre-onset
// window floor(t0·fs − 32), the tail residual, and two cold runs that are bit-identical with equal config hashes.
struct Test6Result {
    double t0Ms = 0.0;
    std::size_t nPre = 0;
    double preDb = 0.0;
    double tailDb = 0.0;
    bool identical = false;
    bool hashEqual = false;
    bool aliasing = false;  // the engine's time-aliasing warning of MODEL §15 item 28 is in the first run's diagnostics
    double seconds = 0.0;
};
Test6Result test6(CabinetConfig c, double fs) {
    c.output.trimBulkDelay = false;  // the pre-onset criterion needs the full propagation delay (MODEL §16 test 6)
    RenderSpec spec;
    spec.sampleRate = fs;
    spec.irLength = 4096;
    IrEngine e1, e2;
    const auto start = std::chrono::steady_clock::now();
    const IrResult a = e1.generate(c, spec);
    const IrResult b = e2.generate(c, spec);
    Test6Result out;
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const double t0 = a.diag.bulkDelaySeconds;
    out.t0Ms = 1e3 * t0;
    out.nPre = static_cast<std::size_t>(std::max(0.0, std::floor(t0 * fs - 32.0)));
    double ePre = 0.0, eTot = 0.0;
    for (std::size_t n = 0; n < a.ir.size(); ++n) {
        const double v = static_cast<double>(a.ir[n]) * a.ir[n];
        eTot += v;
        if (n < out.nPre) ePre += v;
    }
    out.preDb = 10.0 * std::log10(std::max(ePre, 1e-300) / eTot);
    out.tailDb = a.diag.tailResidualDb;
    for (const std::string& w : a.diag.warnings)
        if (w.find("time-aliasing") != std::string::npos) out.aliasing = true;
    out.identical = bitIdentical(a.ir, b.ir);
    out.hashEqual = a.configHash == b.configHash;
    return out;
}

constexpr double kRates[] = {44100.0, 48000.0, 88200.0, 96000.0};

// Nominal 1/3-octave centres between 100 Hz and 2 kHz (ISO 266 preferred numbers).
const std::vector<double> kCentres = {100.0, 125.0, 160.0, 200.0, 250.0, 315.0, 400.0, 500.0, 630.0, 800.0, 1000.0, 1250.0, 1600.0, 2000.0};

} // namespace

// MODEL §16 row 31. The slanted preset at 48 kHz, for the default close mic and for a mic at 1 m: every sample is finite and the
// peak is above 1e-4 of full scale. The omitted-path warnings of §15 item 33 are printed, not asserted.
TEST_CASE("test 31: slanted preset at 48 kHz gives a finite non-silent IR for the close mic and a mic at 1 m",
          "[slant][solve][validation][test31]") {
    const RenderSpec spec;  // 48 kHz, default length
    const std::vector<std::pair<std::string, CabinetConfig>> cases = {
        {"close mic", closeMic(slantPreset())},
        {"mic at 1 m", mic1m(slantPreset())},
    };
    for (const auto& [label, c] : cases) {
        IrEngine eng;
        const IrResult r = eng.generate(c, spec);
        const double pk = peakAbs(r.ir);
        const std::vector<std::string> omitted = omissionWarnings(r.diag.warnings);
        std::printf("[test31] %-11s N_fft %d, peak %.4e, residual %.1f dB, omitted-path warnings %zu\n", label.c_str(),
                    r.diag.nfftUsed, pk, r.diag.tailResidualDb, omitted.size());
        for (const std::string& w : omitted) std::printf("[test31]   %s\n", w.c_str());
        INFO(label);
        CHECK(allFinite(r.ir));
        CHECK(pk > kNonSilentPeak);
    }
}

// MODEL §16 row 32, the 1 m mic: the row 6 criteria at 44.1, 48, 88.2 and 96 kHz.
TEST_CASE("test 32: slanted preset passes test 6 at four rates with the mic at 1 m",
          "[slant][validation][test32][test6]") {
    for (const double fs : kRates) {
        const Test6Result t = test6(mic1m(slantPreset()), fs);
        std::printf("[test32 1 m] fs %.0f: t0 %.4f ms, pre-onset window %zu samples, energy %.1f dB re total, tail residual %.1f dB, "
                    "two runs %.2f s\n",
                    fs, t.t0Ms, t.nPre, t.preDb, t.tailDb, t.seconds);
        INFO("fs " << fs);
        CHECK(t.nPre > 0);
        CHECK(t.preDb < -60.0);
        CHECK(t.tailDb < -80.0);
        CHECK(t.identical);
        CHECK(t.hashEqual);
        CHECK(t.aliasing == (t.tailDb >= -80.0));  // MODEL §15 item 28, as above
    }
}

// MODEL §16 row 32, the close mic: finite and bit-identical at four rates. The pre-onset window is empty at this mic (row 22),
// so only the finite and identity checks apply; the tail residual is a separate case below.
TEST_CASE("test 32: slanted preset at the close mic: runs are finite and bit-identical at four rates",
          "[slant][validation][test32][test6]") {
    for (const double fs : kRates) {
        const Test6Result t = test6(closeMic(slantPreset()), fs);
        std::printf("[test32 close] fs %.0f: t0 %.4f ms, pre-onset window %zu samples (%s), tail residual %.1f dB, two runs %.2f s\n",
                    fs, t.t0Ms, t.nPre, t.nPre == 0 ? "empty: not applicable" : "asserted", t.tailDb, t.seconds);
        INFO("fs " << fs);
        CHECK(t.identical);
        CHECK(t.hashEqual);
        if (t.nPre > 0) CHECK(t.preDb < -60.0);
        // MODEL §15 item 28: the engine flags each residual that misses the -80 dB threshold, and only those.
        CHECK(t.aliasing == (t.tailDb >= -80.0));
    }
}

// MODEL §16 row 32, the close-mic tail residual of §15 item 28 (−80 dB). One case per rate, so that a case that does not meet the
// threshold can be tagged [!shouldfail] without hiding the other rates. The measured value is printed in each case.
// Tagged [!shouldfail] as MODEL §16 row 32 allows for the long-ring residual of §15 item 28. The four rates are measured and
// their values printed; the -80 dB bound is unchanged. The tag applies to the whole case, so the engine-flag check above
// (identity case) stays active.
TEST_CASE("test 32 close mic tail residual at 44.1 kHz (section 15 item 28)", "[slant][validation][test32][test6][!shouldfail]") {
    const Test6Result t = test6(closeMic(slantPreset()), 44100.0);
    std::printf("[test32 tail] close mic, fs 44100: tail residual %.2f dB (threshold -80), time-aliasing warning %s\n", t.tailDb, t.aliasing ? "raised" : "not raised");
    CHECK(t.tailDb < -80.0);
}

TEST_CASE("test 32 close mic tail residual at 48 kHz (section 15 item 28)", "[slant][validation][test32][test6][!shouldfail]") {
    const Test6Result t = test6(closeMic(slantPreset()), 48000.0);
    std::printf("[test32 tail] close mic, fs 48000: tail residual %.2f dB (threshold -80), time-aliasing warning %s\n", t.tailDb, t.aliasing ? "raised" : "not raised");
    CHECK(t.tailDb < -80.0);
}

TEST_CASE("test 32 close mic tail residual at 88.2 kHz (section 15 item 28)", "[slant][validation][test32][test6][!shouldfail]") {
    const Test6Result t = test6(closeMic(slantPreset()), 88200.0);
    std::printf("[test32 tail] close mic, fs 88200: tail residual %.2f dB (threshold -80), time-aliasing warning %s\n", t.tailDb, t.aliasing ? "raised" : "not raised");
    CHECK(t.tailDb < -80.0);
}

TEST_CASE("test 32 close mic tail residual at 96 kHz (section 15 item 28)", "[slant][validation][test32][test6][!shouldfail]") {
    const Test6Result t = test6(closeMic(slantPreset()), 96000.0);
    std::printf("[test32 tail] close mic, fs 96000: tail residual %.2f dB (threshold -80), time-aliasing warning %s\n", t.tailDb, t.aliasing ? "raised" : "not raised");
    CHECK(t.tailDb < -80.0);
}

// MODEL §16 row 33: cold, second cold and warm engine give bit-identical IRs and equal config hashes (as row 23).
TEST_CASE("test 33: slanted box: cold, second cold and warm runs are bit-identical with equal config hashes",
          "[slant][validation][test33][determinism]") {
    const CabinetConfig c = closeMic(slantPreset());
    const RenderSpec spec;
    IrEngine e1, e2;
    const IrResult a = e1.generate(c, spec);
    const IrResult b = e2.generate(c, spec);   // second cold engine
    const IrResult a2 = e1.generate(c, spec);  // warm engine
    std::printf("[test33] close mic, 48 kHz: config hash %llx, peak %.4e\n", static_cast<unsigned long long>(a.configHash),
                peakAbs(a.ir));
    CHECK(bitIdentical(a.ir, b.ir));
    CHECK(bitIdentical(a.ir, a2.ir));
    CHECK(a.configHash == b.configHash);
    CHECK(a.configHash == a2.configHash);
}

// MODEL §16 row 34. L4x12Slant at θ = 0 and the straight L4x12, the same closed cabinet otherwise: the 1/3-octave magnitudes
// between 100 Hz and 2 kHz agree within 0.2 dB, and the IR peak sample is within one sample at 48 kHz. For both the close mic
// and the mic at 1 m.
TEST_CASE("test 34: slanted box at theta = 0 matches the straight 4x12 (1/3-octave within 0.2 dB, peak within one sample)",
          "[slant][validation][test34]") {
    const CabinetConfig slant0 = [] {
        CabinetConfig c = slantPreset();
        c.cabinet.slantAngleDeg = 0.0;
        return c;
    }();
    const RenderSpec spec;
    const std::vector<std::pair<std::string, CabinetConfig>> mics = {
        {"close mic", closeMic(slant0)},
        {"mic at 1 m", mic1m(slant0)},
    };
    for (const auto& [label, cs] : mics) {
        CabinetConfig cst = cs;
        cst.cabinet.layout = Layout::L4x12;
        IrEngine e1, e2;
        const IrResult rs = e1.generate(cs, spec);
        const IrResult rr = e2.generate(cst, spec);
        const std::vector<BandDb> bs = thirdOctaveDb(rs.diag.response, kCentres);
        const std::vector<BandDb> br = thirdOctaveDb(rr.diag.response, kCentres);
        REQUIRE(bs.size() == br.size());
        REQUIRE(bs.size() >= 12);
        std::printf("[test34] %s: peaks at samples %zu (slant) and %zu (straight)\n", label.c_str(), peakIndex(rs.ir),
                    peakIndex(rr.ir));
        INFO(label);
        double worst = 0.0;
        for (std::size_t i = 0; i < bs.size(); ++i) {
            const double d = std::abs(bs[i].db - br[i].db);
            worst = std::max(worst, d);
            std::printf("[test34]   band %7.1f Hz  slant %8.3f dB  straight %8.3f dB  diff %.4f\n", bs[i].centre, bs[i].db, br[i].db, d);
            CHECK(d <= 0.2);
        }
        std::printf("[test34] %s: worst 1/3-octave difference %.4f dB (bound 0.2)\n", label.c_str(), worst);
        const long dPeak = static_cast<long>(peakIndex(rs.ir)) - static_cast<long>(peakIndex(rr.ir));
        CHECK(std::abs(dPeak) <= 1);
        CHECK(allFinite(rs.ir));
        CHECK(allFinite(rr.ir));
    }
}

// MODEL §16 row 35. The refusals of §5.6.7 are std::invalid_argument: open or half-open back, panels enabled, a nonzero slant with
// another layout, θ ≥ 90° or an inadmissible Ω, and a driver cutout that crosses the hinge. The engine validates before it works,
// so each refusal is immediate.
TEST_CASE("test 35: slanted box refusals throw std::invalid_argument", "[slant][validation][test35]") {
    const RenderSpec spec;
    const CabinetConfig base = slantPreset();
    const double W = base.cabinet.width, H = base.cabinet.height;
    const double tw = base.cabinet.wallThickness;

    SECTION("open back") {
        CabinetConfig c = base;
        c.cabinet.backType = BackType::Open;
        CHECK(!validate(c).empty());
        IrEngine eng;
        REQUIRE_THROWS_AS(eng.generate(c, spec), std::invalid_argument);
    }
    SECTION("half-open back, with the opening of the half-open preset") {
        CabinetConfig c = base;
        c.cabinet.backType = BackType::HalfOpen;
        c.cabinet.openingWidth = W - 2.0 * tw;
        c.cabinet.openingHeight = 0.30 * (H - 2.0 * tw);
        c.cabinet.openingCenterY = H - tw - 0.5 * c.cabinet.openingHeight;
        CHECK(!validate(c).empty());
        IrEngine eng;
        REQUIRE_THROWS_AS(eng.generate(c, spec), std::invalid_argument);
    }
    SECTION("panels enabled") {
        CabinetConfig c = base;
        c.model.enablePanels = true;
        CHECK(!validate(c).empty());
        IrEngine eng;
        REQUIRE_THROWS_AS(eng.generate(c, spec), std::invalid_argument);
    }
    SECTION("nonzero slant with the straight layout") {
        CabinetConfig c = base;
        c.cabinet.layout = Layout::L4x12;
        CHECK(!validate(c).empty());
        IrEngine eng;
        REQUIRE_THROWS_AS(eng.generate(c, spec), std::invalid_argument);
    }
    SECTION("theta = 90 degrees") {
        CabinetConfig c = base;
        c.cabinet.slantAngleDeg = 90.0;
        CHECK(!validate(c).empty());
        IrEngine eng;
        REQUIRE_THROWS_AS(eng.generate(c, spec), std::invalid_argument);
    }
    SECTION("theta = 60 degrees: inadmissible cross-section (L_z <= h_3)") {
        CabinetConfig c = base;
        c.cabinet.slantAngleDeg = 60.0;
        CHECK(!validate(c).empty());
        IrEngine eng;
        REQUIRE_THROWS_AS(eng.generate(c, spec), std::invalid_argument);
    }
    SECTION("driver cutout crossing the hinge") {
        CabinetConfig c = base;
        c.cabinet.drivers[0].y = 0.5 * H + 0.02;  // the upper-left driver, 2 cm above the hinge
        // Checked on validate's messages, not through IrEngine::generate: generate calls applyLayout before it validates
        // (engine.cpp), and applyLayout re-places the drivers of a fixed layout, so a hand-placed cutout of L4x12Slant never
        // reaches the validation there. The refusal of MODEL §5.6.7(v) is the configuration check, and it is what is tested.
        bool hinge = false;
        for (const std::string& e : validate(c)) hinge = hinge || e.find("hinge") != std::string::npos;
        CHECK(hinge);
    }
}
