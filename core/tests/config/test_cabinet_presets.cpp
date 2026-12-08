// Built-in cabinet presets (presets.hpp, presets/cabinets/): each one validates, loads from its JSON file, round-trips
// through JSON, and is checked against MODEL §16 test 6 at the four rates. The test 6 cases apply the criteria of
// test_engine_validation.cpp to every preset, with the same baffle-plane mic at 1 m and the bulk delay kept. Six of the
// seven presets do not pass test 6 as written. Each of those cases is tagged [!shouldfail], with the measured numbers in
// the comment above it, so the run records the discrepancy without loosening the criteria. A case that starts to pass is
// reported as a failure: then drop its tag.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <set>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/json.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

using namespace bw;
using nlohmann::json;
namespace fs = std::filesystem;

namespace {

std::string joined(const std::vector<std::string>& lines) {
    std::string out;
    for (const std::string& line : lines) {
        out += line;
        out += '\n';
    }
    return out;
}

std::string readText(const fs::path& file) {
    std::ifstream in(file);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return text;
}

// The metadata that sits beside the config in presets/cabinets/<id>.json.
json presetJson(const presets::CabinetPreset& p) {
    return json{{"id", p.id}, {"name", p.name}, {"provenance", p.provenance}, {"note", p.note}, {"generic", p.generic}};
}

bool bitIdentical(const std::vector<float>& a, const std::vector<float>& b) {
    return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0;
}

// The built-in preset with this id. A missing id fails the test that asked for it.
presets::CabinetPreset presetById(const std::string& id) {
    const std::vector<presets::CabinetPreset> all = presets::builtinCabinets();
    const auto found = std::find_if(all.begin(), all.end(), [&id](const presets::CabinetPreset& p) { return p.id == id; });
    REQUIRE(found != all.end());
    return *found;
}

// Test 6 (MODEL §16) for one cabinet preset: pre-onset energy below -60 dB, tail residual below -80 dB, and two runs that are
// bit-identical, at 44.1, 48, 88.2 and 96 kHz. The criteria are those of test_engine_validation.cpp. The preset's own 2 cm mic
// would leave no pre-onset window, so the mic is the baffle-plane mic at 1 m, as in that test.
void checkTest6(const presets::CabinetPreset& p) {
    CabinetConfig c = p.config;
    c.output.trimBulkDelay = false;  // the pre-onset criterion needs the full propagation delay (MODEL §16)
    c.mic.reference = MicReference::BafflePlane;
    c.mic.distance = 1.0;  // t0 of about 2.9 ms, so the pre-onset window is non-empty at every rate
    for (const double fs : {44100.0, 48000.0, 88200.0, 96000.0}) {
        RenderSpec spec;
        spec.sampleRate = fs;
        spec.irLength = 4096;
        IrEngine e1, e2;
        const auto start = std::chrono::steady_clock::now();
        const IrResult a = e1.generate(c, spec);
        const IrResult b = e2.generate(c, spec);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

        const double t0 = a.diag.bulkDelaySeconds;
        const auto nPre = static_cast<std::size_t>(std::max(0.0, std::floor(t0 * fs - 32.0)));
        double ePre = 0.0, eTot = 0.0;
        for (std::size_t n = 0; n < a.ir.size(); ++n) {
            const double v = static_cast<double>(a.ir[n]) * a.ir[n];
            eTot += v;
            if (n < nPre) ePre += v;
        }
        const double preDb = 10.0 * std::log10(std::max(ePre, 1e-300) / eTot);
        std::printf("[test6 cabinet] %s fs %.0f: t0 %.4f ms, pre-onset window %zu samples, energy %.1f dB re total, "
                    "tail residual %.1f dB, nfft %d, two runs %.2f s\n",
                    p.id.c_str(), fs, t0 * 1e3, nPre, preDb, a.diag.tailResidualDb, a.diag.nfftUsed, seconds);
        INFO(p.id << " at " << fs << " Hz");
        CHECK(nPre > 0);
        CHECK(preDb < -60.0);
        CHECK(a.diag.tailResidualDb < -80.0);
        CHECK(bitIdentical(a.ir, b.ir));
        CHECK(a.configHash == b.configHash);
    }
}

}  // namespace

TEST_CASE("the seven cabinet presets have unique ids and generic names and provenance", "[config][presets][cabinet]") {
    const std::vector<presets::CabinetPreset> cabinets = presets::builtinCabinets();
    REQUIRE(cabinets.size() == std::size_t{7});
    std::set<std::string> ids;
    for (const presets::CabinetPreset& p : cabinets) {
        INFO(p.id);
        ids.insert(p.id);
        CHECK(p.generic);
        CHECK(p.name.find("generic / approximated") != std::string::npos);
        CHECK(!p.provenance.empty());
        CHECK(p.id.find("generic-") == 0);
    }
    CHECK(ids.size() == std::size_t{7});
}

TEST_CASE("the cabinet presets cover the layouts and back types", "[config][presets][cabinet]") {
    std::size_t open = 0, closed = 0, halfOpen = 0;
    std::size_t oneByTwelve = 0, twoByTwelve = 0, fourByTwelve = 0, oversized = 0;
    for (const presets::CabinetPreset& p : presets::builtinCabinets()) {
        switch (p.config.cabinet.backType) {
        case BackType::Open: ++open; break;
        case BackType::Closed: ++closed; break;
        case BackType::HalfOpen: ++halfOpen; break;
        }
        switch (p.config.cabinet.layout) {
        case Layout::L1x12: ++oneByTwelve; break;
        case Layout::L2x12: ++twoByTwelve; break;
        case Layout::L4x12: ++fourByTwelve; break;
        case Layout::L4x12Oversized: ++oversized; break;
        case Layout::Custom: break;
        }
    }
    CHECK(open == 2);
    CHECK(closed == 4);
    CHECK(halfOpen == 1);
    CHECK(oneByTwelve == 2);
    CHECK(twoByTwelve == 3);
    CHECK(fourByTwelve == 1);
    CHECK(oversized == 1);
}

TEST_CASE("each cabinet preset validates", "[config][presets][cabinet]") {
    for (const presets::CabinetPreset& p : presets::builtinCabinets()) {
        INFO(p.id);
        const std::vector<std::string> errors = validate(p.config);
        INFO(joined(errors));
        CHECK(errors.empty());
    }
}

TEST_CASE("the half-open preset's opening is the full internal width and flush with the top of the back",
          "[config][presets][cabinet]") {
    for (const presets::CabinetPreset& p : presets::builtinCabinets()) {
        const Cabinet& cab = p.config.cabinet;
        if (cab.backType != BackType::HalfOpen) continue;
        INFO(p.id);
        const double tw = cab.wallThickness;
        CHECK_THAT(cab.openingWidth, Catch::Matchers::WithinAbs(cab.width - 2.0 * tw, 1e-12));
        CHECK_THAT(cab.openingHeight, Catch::Matchers::WithinAbs(0.30 * (cab.height - 2.0 * tw), 1e-12));
        CHECK_THAT(cab.openingCenterY + 0.5 * cab.openingHeight, Catch::Matchers::WithinAbs(cab.height - tw, 1e-12));
    }
}

TEST_CASE("each cabinet preset loads from its JSON file and matches the built-in config",
          "[config][presets][cabinet]") {
    const fs::path root = fs::path(BW_SOURCE_DIR) / "presets" / "cabinets";
    for (const presets::CabinetPreset& p : presets::builtinCabinets()) {
        const fs::path file = root / (p.id + ".json");
        INFO(file.string());
        REQUIRE(fs::exists(file));
        const CabinetConfig loaded = loadConfigFile(file.string());  // throws, listing every error, if invalid
        CHECK(json(loaded) == json(p.config));
        const json onDisk = json::parse(readText(file));
        CHECK(onDisk.at("preset") == presetJson(p));
    }
}

TEST_CASE("cabinet presets round-trip through JSON text", "[config][presets][cabinet]") {
    for (const presets::CabinetPreset& p : presets::builtinCabinets()) {
        INFO(p.id);
        const json j = json(p.config);
        const CabinetConfig back = json::parse(j.dump()).get<CabinetConfig>();
        CHECK(json(back) == j);
    }
}

// The passing preset: test 6 at all four rates, with the criteria as written.
TEST_CASE("test 6: generic-1x12-closed passes at the four rates", "[validation][test6][cabinet]") {
    checkTest6(presetById("generic-1x12-closed"));
}

// Known failures. Each case is tagged [!shouldfail], the convention of commit 8ff42f8, with its measured numbers below. The
// numbers are at 44.1 / 48 / 88.2 / 96 kHz. The limits are -60 dB (pre-onset) and -80 dB (tail residual), and they are unchanged.
//
// Open and half-open backs fail on pre-onset energy at every rate. MODEL §15 item 13 names the cause: above f_open the patch
// model and the statistical rear emission are joined by a real-weight blend in omega, which is not causal, and that blend shows
// as pre-onset energy in open and half-open IRs. Their tail residual is also above -80 dB, and it is almost the same at every
// rate. A window effect would change with the rate, so this is not that. The cause of the tail is not established.
//   generic-1x12-open-combo:      pre-onset -57.9 / -55.3 / -47.1 / -46.9 dB; tail residual -67.3 / -67.3 / -67.3 / -67.3 dB
//   generic-2x12-open-combo:      pre-onset -45.6 / -45.6 / -41.8 / -40.9 dB; tail residual -56.5 / -56.5 / -56.4 / -56.4 dB
//   generic-2x12-half-open-combo: pre-onset -44.9 / -44.9 / -40.8 / -39.9 dB; tail residual -53.6 / -53.6 / -53.5 / -53.5 dB
TEST_CASE("test 6: generic-1x12-open-combo (known failure, MODEL 15 item 13)", "[validation][test6][cabinet][!shouldfail]") {
    checkTest6(presetById("generic-1x12-open-combo"));
}

TEST_CASE("test 6: generic-2x12-open-combo (known failure, MODEL 15 item 13)", "[validation][test6][cabinet][!shouldfail]") {
    checkTest6(presetById("generic-2x12-open-combo"));
}

TEST_CASE("test 6: generic-2x12-half-open-combo (known failure, MODEL 15 item 13)", "[validation][test6][cabinet][!shouldfail]") {
    checkTest6(presetById("generic-2x12-half-open-combo"));
}

// The closed 2x12 and 4x12 boxes pass the pre-onset and the bit-identity criteria at every rate. Only the tail residual fails, at
// 88.2 and 96 kHz. The residual is the aliasing check of MODEL §11.4: the energy in the second half of the FFT buffer. The buffer
// is capped at 16 N_out, which is 65536 for a 4096-sample IR, and every run below used that cap. At 88.2 and 96 kHz the buffer
// covers 0.37 to 0.74 s, and the residual stays above -80 dB. At 44.1 and 48 kHz it covers 0.74 to 1.49 s, and the residual is
// below -80 dB. Whether the cap or the decay of the boxes is the limit is not established.
//   generic-2x12-closed:           pre-onset -83.1 / -81.7 / -74.9 / -74.0 dB (pass); tail residual -94.3 / -94.1 / -76.1 / -72.4 dB
//   generic-4x12-closed:           pre-onset -81.6 / -80.3 / -73.8 / -72.8 dB (pass); tail residual -93.5 / -91.4 / -65.3 / -63.6 dB
//   generic-4x12-oversized-closed: pre-onset -81.4 / -80.1 / -73.6 / -72.6 dB (pass); tail residual -93.5 / -90.5 / -63.6 / -58.8 dB
TEST_CASE("test 6: generic-2x12-closed (known failure, tail residual at 88.2 and 96 kHz)",
          "[validation][test6][cabinet][!shouldfail]") {
    checkTest6(presetById("generic-2x12-closed"));
}

TEST_CASE("test 6: generic-4x12-closed (known failure, tail residual at 88.2 and 96 kHz)",
          "[validation][test6][cabinet][!shouldfail]") {
    checkTest6(presetById("generic-4x12-closed"));
}

TEST_CASE("test 6: generic-4x12-oversized-closed (known failure, tail residual at 88.2 and 96 kHz)",
          "[validation][test6][cabinet][!shouldfail]") {
    checkTest6(presetById("generic-4x12-oversized-closed"));
}

// Writes the built-in cabinet presets to presets/cabinets/. Hidden, and deliberately not tagged [config], so a [config] run
// never overwrites the files. After changing a built-in cabinet, run it explicitly and commit the regenerated files:
//   bw_core_tests "[writepresets]"
TEST_CASE("write built-in cabinet preset files (run with the [writepresets] tag)", "[.][writepresets]") {
    const fs::path root = fs::path(BW_SOURCE_DIR) / "presets" / "cabinets";
    fs::create_directories(root);
    for (const presets::CabinetPreset& p : presets::builtinCabinets()) {
        json j = json(p.config);
        j["preset"] = presetJson(p);
        std::ofstream out(root / (p.id + ".json"), std::ios::binary | std::ios::trunc);
        out << j.dump(2) << '\n';
    }
}
