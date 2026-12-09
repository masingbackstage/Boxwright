// The V30-style speaker preset (presets/speakers/v30-style-fitted.json): the breakup fit to Celestion's published 8 ohm
// chart (MODEL §3.5). The preset is built in, its file equals it and its cabinet validates; it renders a finite IR; the
// digitized curve reads as committed; and a short fit is bit-for-bit deterministic. The full fit is a hidden test (see below).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <numbers>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/json.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"
#include "boxwright/fit/fit.hpp"

using namespace bw;
using nlohmann::json;
using Catch::Matchers::WithinRel;
namespace fs = std::filesystem;

namespace {

// The provenance passed to `cabgen fit-breakup --source`. The fit writes it into the preset, so the built-in carries it too.
const char* kFitSource = "Celestion Vintage 30 8 ohm response chart T3903 (visual digitization, see presets/speakers/data/README.md)";

fs::path repoFile(const char* relative) { return fs::path(BW_SOURCE_DIR) / relative; }

// The fit's starting preset: the generic ceramic defaults with the V30 values that are printed or assumed
// (presets/speakers/data/README.md). Fs 75 Hz is printed; Re 7.3 ohm is printed beside the 8 ohm rating, and that pairing is an
// assumption. Le, L2 and R2 are a fit to Celestion's G12H impedance (Le 0.571 mH, L2 1.355 mH, R2 22.42 ohm at Re 12.17 ohm),
// scaled by 7.3 / 12.17, which is an assumption. Bl, Mms, Rms and Sd are the generic values. The fit changes none of Re, Le, L2,
// R2, Bl, Mms, Cms, Rms or Sd; only the material and breakup parameters.
SpeakerPreset v30Start() {
    SpeakerPreset s;
    const double ratio = 7.3 / 12.17;
    s.Re = 7.3;
    s.Le = 0.571e-3 * ratio;
    s.L2 = 1.355e-3 * ratio;
    s.R2 = 22.42 * ratio;
    s.Mms = 0.0285;
    const double w = 2.0 * std::numbers::pi * 75.0;  // Cms from fs = 75 Hz (MODEL §2.1)
    s.Cms = 1.0 / (w * w * s.Mms);
    s.datasheetFs = 75.0;
    return s;
}

// The digitized on-axis curve, read the way the fit reads it (readMeasurementCsv).
fit::Measurement v30Curve() {
    return fit::readMeasurementCsv(repoFile("presets/speakers/data/v30-8ohm-onaxis-digitized.csv").string());
}

// The fit's conditions: IEC baffle, 1 m on axis, 2.83 V. These are assumptions (presets/speakers/data/README.md).
fit::Condition v30Condition() {
    fit::Condition c;
    c.baffle = fit::Baffle::IEC;
    c.distance = 1.0;
    c.volts = 2.83;
    return c;
}

} // namespace

TEST_CASE("V30-style preset is built in, its file equals it, and its cabinet validates", "[presets][v30]") {
    const std::vector<SpeakerPreset> speakers = presets::builtinSpeakers();
    REQUIRE(speakers.size() == 4);
    const SpeakerPreset& v30 = speakers[3];
    CHECK(v30.id == "v30-style-fitted");
    CHECK(v30.name == "V30-style 12\" ceramic (fitted to Celestion published response)");
    CHECK_FALSE(v30.generic);  // a cited source is attached: the fit sets generic = false (fit.hpp)
    CHECK(v30.provenance.find("T3903") != std::string::npos);

    const fs::path file = repoFile("presets/speakers/v30-style-fitted.json");
    REQUIRE(fs::exists(file));
    std::ifstream in(file, std::ios::binary);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const json onDisk = json::parse(text);
    CHECK(onDisk == json(v30));
    CHECK(json(onDisk.get<SpeakerPreset>()) == json(v30));

    CabinetConfig c = presets::defaultConfig();
    c.speaker = v30;
    const std::vector<std::string> errors = validate(c);
    INFO("validation errors: " << errors.size());
    CHECK(errors.empty());
}

TEST_CASE("V30-style preset renders a finite, non-silent IR", "[presets][v30]") {
    CabinetConfig c = presets::defaultConfig();
    c.speaker = presets::builtinSpeakers()[3];
    IrEngine engine;
    const RenderSpec spec{};
    const auto result = engine.generate(c, spec);
    REQUIRE(result.ir.size() == static_cast<std::size_t>(spec.irLength));
    bool finite = true;
    double peak = 0.0;
    for (const float x : result.ir) {
        finite = finite && std::isfinite(static_cast<double>(x));
        peak = std::max(peak, std::fabs(static_cast<double>(x)));
    }
    CHECK(finite);
    CHECK(peak > 0.0);
}

TEST_CASE("the digitized V30 curve reads as committed: 39 points, 20 Hz to 20 kHz, peak at 2.3 kHz", "[presets][v30]") {
    const fit::Measurement m = v30Curve();
    CHECK(m.rowsRead == 39);
    CHECK(m.frequency.size() == 39);
    REQUIRE_FALSE(m.frequency.empty());
    CHECK(m.frequency.front() == 20.0);
    CHECK(m.frequency.back() == 20000.0);
    const auto peak = std::max_element(m.levelDb.begin(), m.levelDb.end());
    CHECK(m.frequency[static_cast<std::size_t>(peak - m.levelDb.begin())] == 2300.0);
}

TEST_CASE("a short breakup fit is bit-for-bit deterministic", "[presets][v30][fit]") {
    // One start and two iterations: about a dozen forward evaluations per iteration, so this stays well under a minute.
    fit::FitOptions o;
    o.starts = 1;
    o.maxIterations = 2;
    o.source = kFitSource;
    const fit::FitResult a = fit::fitBreakup(v30Start(), v30Curve(), v30Condition(), o);
    const fit::FitResult b = fit::fitBreakup(v30Start(), v30Curve(), v30Condition(), o);
    REQUIRE(a.values.size() == b.values.size());
    for (std::size_t i = 0; i < a.values.size(); ++i) CHECK(a.values[i] == b.values[i]);
    CHECK(a.rmsDb == b.rmsDb);
    CHECK(std::isfinite(a.rmsDb));
}

// The full fit, run as `cabgen fit-breakup` runs it with its defaults: 3 starts of 40 iterations each, 1435 forward evaluations,
// roughly 8 minutes on the release build. It is hidden, so run it by name: bw_core_tests "[reproduce]". It checks that the
// committed preset is what the fit gives from the committed curve. The RMS is compared at the 3 decimals the fit log prints.
// The fitted values are compared at a relative 1e-6, which leaves room for libm differences between platforms.
TEST_CASE("the V30 breakup fit reproduces the committed preset", "[.][presets][v30][reproduce]") {
    fit::FitOptions o;  // the defaults are the CLI defaults (fit.hpp): 3 starts, 40 iterations, 200 Hz waveguide anchors
    o.source = kFitSource;
    o.date = "2026-12-09";
    const fit::FitResult r = fit::fitBreakup(v30Start(), v30Curve(), v30Condition(), o);
    const SpeakerPreset committed = presets::builtinSpeakers()[3];
    CHECK(std::fabs(r.rmsDb - 1.383) < 5e-4);  // the winning start (3 of 3), as the fit log prints it
    CHECK(r.preset.provenance == committed.provenance);
    CHECK_THAT(r.preset.cone.youngsModulus, WithinRel(committed.cone.youngsModulus, 1e-6));
    CHECK_THAT(r.preset.cone.density, WithinRel(committed.cone.density, 1e-6));
    CHECK_THAT(r.preset.cone.thickness, WithinRel(committed.cone.thickness, 1e-6));
    CHECK_THAT(r.preset.cone.lossFactor, WithinRel(committed.cone.lossFactor, 1e-6));
    CHECK_THAT(r.preset.dustCap.youngsModulus, WithinRel(committed.dustCap.youngsModulus, 1e-6));
    CHECK_THAT(r.preset.dustCap.lossFactor, WithinRel(committed.dustCap.lossFactor, 1e-6));
    CHECK_THAT(r.preset.surround.youngsModulus, WithinRel(committed.surround.youngsModulus, 1e-6));
    CHECK_THAT(r.preset.surround.lossFactor, WithinRel(committed.surround.lossFactor, 1e-6));
    CHECK(std::fabs(r.preset.geometry.flare - committed.geometry.flare) < 1e-9);  // zero within rounding: no relative test
    CHECK_THAT(r.preset.surroundStiffnessFraction, WithinRel(committed.surroundStiffnessFraction, 1e-6));
}
