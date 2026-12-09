// Built-in speaker and mic presets, the default config, and the JSON preset files under presets/ (MODEL §2.1, §10).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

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

using namespace bw;
using nlohmann::json;
using Catch::Matchers::WithinRel;
namespace fs = std::filesystem;

namespace {

// Free-air resonance fs = 1/(2π √(Mms·Cms)) (MODEL §2.1).
double resonanceHz(const SpeakerPreset& s) {
    return 1.0 / (2.0 * std::numbers::pi * std::sqrt(s.Mms * s.Cms));
}

struct QFactors {
    double ms;
    double es;
    double ts;
};

// MODEL §2.1: Qms = ωs·Mms/Rms, Qes = ωs·Mms·Re/Bl², Qts = Qms·Qes/(Qms + Qes).
QFactors qFactors(const SpeakerPreset& s) {
    const double ws = 2.0 * std::numbers::pi * resonanceHz(s);
    const double qms = ws * s.Mms / s.Rms;
    const double qes = ws * s.Mms * s.Re / (s.Bl * s.Bl);
    return {qms, qes, qms * qes / (qms + qes)};
}

std::string joined(const std::vector<std::string>& lines) {
    std::string out;
    for (const std::string& line : lines) {
        out += line;
        out += '\n';
    }
    return out;
}

std::string readPresetText(const fs::path& file) {
    std::ifstream in(file);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return text;
}

} // namespace

TEST_CASE("built-in speakers are the three generic 12-inch presets and the fitted V30-style one", "[config][presets]") {
    const std::vector<SpeakerPreset> speakers = presets::builtinSpeakers();
    REQUIRE(speakers.size() == std::size_t{4});
    CHECK(speakers[0].id == "generic-12-ceramic");
    CHECK(speakers[1].id == "generic-12-alnico");
    CHECK(speakers[2].id == "generic-12-highpower");
    CHECK(speakers[3].id == "v30-style-fitted");  // appended last: the indices of the first three do not change
    for (std::size_t i = 0; i < 3; ++i) {
        const SpeakerPreset& s = speakers[i];
        INFO(s.id);
        CHECK(s.provenance == "generic / approximated");
        CHECK(s.generic);
        CHECK(s.id.find("generic") != std::string::npos);
        CHECK(s.name.find("eneric") != std::string::npos);  // "Generic" in the display name
    }
}

TEST_CASE("the ceramic preset equals the SpeakerPreset defaults", "[config][presets]") {
    CHECK(json(presets::builtinSpeakers()[0]) == json(SpeakerPreset{}));
}

TEST_CASE("alnico and high-power presets carry the specified values", "[config][presets]") {
    const std::vector<SpeakerPreset> speakers = presets::builtinSpeakers();

    const SpeakerPreset& alnico = speakers[1];
    CHECK(alnico.Mms == 0.026);
    CHECK(alnico.Re == 6.4);
    CHECK(alnico.Bl == 11.0);
    CHECK(alnico.Rms == 1.6);
    CHECK(alnico.Sd == 0.0531);
    CHECK(alnico.Le == 0.2e-3);
    CHECK(alnico.R2 == 10.0);
    CHECK(alnico.L2 == 1.0e-3);
    CHECK(alnico.cone.thickness == 0.33e-3);
    CHECK(alnico.cone.youngsModulus == 2.2e9);
    CHECK(alnico.cone.lossFactor == 0.06);

    const SpeakerPreset& highPower = speakers[2];
    CHECK(highPower.Mms == 0.032);
    CHECK(highPower.Re == 5.9);
    CHECK(highPower.Bl == 14.5);
    CHECK(highPower.Rms == 2.6);
    CHECK(highPower.Sd == 0.0531);
    CHECK(highPower.Le == 0.35e-3);
    CHECK(highPower.R2 == 14.0);
    CHECK(highPower.L2 == 1.5e-3);
    CHECK(highPower.cone.thickness == 0.5e-3);
    CHECK(highPower.cone.youngsModulus == 3.0e9);
    CHECK(highPower.cone.lossFactor == 0.045);
    CHECK(highPower.geometry.neckRadius == 0.0254);
}

TEST_CASE("compliance follows from the quoted resonance", "[config][presets]") {
    const std::vector<SpeakerPreset> speakers = presets::builtinSpeakers();
    CHECK_THAT(resonanceHz(speakers[0]), WithinRel(80.0, 0.01));   // default: fs ≈ 80 Hz
    CHECK_THAT(resonanceHz(speakers[1]), WithinRel(95.0, 1e-9));
    CHECK_THAT(resonanceHz(speakers[2]), WithinRel(70.0, 1e-9));
    CHECK_THAT(resonanceHz(speakers[3]), WithinRel(75.0, 1e-9));   // V30-style: fs 75 Hz as printed by Celestion
}

TEST_CASE("preset Qts values are underdamped and positive", "[config][presets]") {
    for (const SpeakerPreset& s : presets::builtinSpeakers()) {
        const QFactors q = qFactors(s);
        INFO(s.id << ": Qms " << q.ms << ", Qes " << q.es << ", Qts " << q.ts);
        CHECK(q.ts > 0.0);
        CHECK(q.ts < 1.0);
    }
}

TEST_CASE("built-in mics are the five generic presets", "[config][presets]") {
    const std::vector<MicModel> mics = presets::builtinMics();
    REQUIRE(mics.size() == std::size_t{5});
    CHECK(mics[0].id == "dynamic-cardioid-generic");
    CHECK(mics[1].id == "ribbon-fig8-generic");
    CHECK(mics[2].id == "sdc-generic");
    for (const MicModel& m : mics) {
        INFO(m.id);
        CHECK(m.generic);
        CHECK(m.id.find("generic") != std::string::npos);
        CHECK(m.name.find("eneric") != std::string::npos);
    }
    CHECK(json(mics[0]) == json(MicModel{}));  // the dynamic cardioid is the MicModel default

    CHECK(mics[1].pattern == 0.0);  // figure-8
    CHECK(mics[1].capsuleRadius == 0.012);
    CHECK(mics[1].resonanceHz == 30.0);
    CHECK(mics[1].resonanceQ == 0.7);
    CHECK(mics[1].lowCornerHz == 20.0);
    CHECK(mics[1].highCornerHz == 12000.0);

    CHECK(mics[2].pattern == 0.5);  // cardioid
    CHECK(mics[2].capsuleRadius == 0.0085);
    CHECK(mics[2].resonanceHz == 18000.0);
    CHECK(mics[2].resonanceQ == 2.0);
    CHECK(mics[2].lowCornerHz == 30.0);
    CHECK(mics[2].highCornerHz == 20000.0);

    // Appended in the plugin's order (PARAMS.md §1): large-diaphragm condenser, then the 421-style dynamic.
    CHECK(mics[3].id == "large-diaphragm-condenser-generic");
    CHECK(mics[3].pattern == 0.5);  // cardioid
    CHECK(mics[3].capsuleRadius == 0.013);
    CHECK(mics[3].resonanceHz == 12000.0);  // deliberate deviation from MODEL §10's "above the band" (see the source)
    CHECK(mics[3].highCornerHz > mics[3].lowCornerHz);
    CHECK(mics[4].id == "dynamic-421-style-generic");
    CHECK(mics[4].pattern == 0.5);  // cardioid
    CHECK(mics[4].capsuleRadius == 0.0125);
    CHECK(mics[4].highCornerHz > mics[4].lowCornerHz);
    CHECK(json(mics[4]) != json(MicModel{}));  // not the 57-style default with a new name
}

TEST_CASE("defaultConfig is the generic 1x12 closed cabinet and validates", "[config][presets]") {
    const CabinetConfig c = presets::defaultConfig();
    CHECK(c.cabinet.layout == Layout::L1x12);
    CHECK(c.cabinet.backType == BackType::Closed);
    CHECK(c.mounting.mounting == Mounting::RearLoaded);
    CHECK(c.speaker.id == "generic-12-ceramic");
    CHECK(c.mic.model.id == "dynamic-cardioid-generic");
    CHECK(c.mic.distance == 0.02);
    CHECK(c.mic.reference == MicReference::DustCap);
    REQUIRE(c.cabinet.drivers.size() == std::size_t{1});

    const std::vector<std::string> errors = validate(c);
    INFO(joined(errors));
    CHECK(errors.empty());

    // Every built-in speaker is valid in the default cabinet.
    for (const SpeakerPreset& s : presets::builtinSpeakers()) {
        CabinetConfig candidate = c;
        candidate.speaker = s;
        const std::vector<std::string> speakerErrors = validate(candidate);
        INFO(s.id << ": " << joined(speakerErrors));
        CHECK(speakerErrors.empty());
    }
}

TEST_CASE("preset JSON files on disk equal the built-in presets", "[config][presets]") {
    const fs::path root = fs::path(BW_SOURCE_DIR) / "presets";
    for (const SpeakerPreset& s : presets::builtinSpeakers()) {
        const fs::path file = root / "speakers" / (s.id + ".json");
        INFO(file.string());
        REQUIRE(fs::exists(file));
        const json onDisk = json::parse(readPresetText(file));
        CHECK(onDisk == json(s));
        CHECK(json(onDisk.get<SpeakerPreset>()) == json(s));
    }
    for (const MicModel& m : presets::builtinMics()) {
        const fs::path file = root / "mics" / (m.id + ".json");
        INFO(file.string());
        REQUIRE(fs::exists(file));
        const json onDisk = json::parse(readPresetText(file));
        CHECK(onDisk == json(m));
        CHECK(json(onDisk.get<MicModel>()) == json(m));
    }
}

// Writes the built-in presets to presets/. Hidden, and deliberately not tagged [config]: a [config] run must not
// overwrite the preset files, which are data a user may edit. After changing the built-in values, run it explicitly
// and commit the regenerated files:
//   bw_core_tests "[writepresets]"
TEST_CASE("write built-in preset files (run with the [writepresets] tag)", "[.][writepresets]") {
    const fs::path root = fs::path(BW_SOURCE_DIR) / "presets";
    fs::create_directories(root / "speakers");
    fs::create_directories(root / "mics");
    for (const SpeakerPreset& s : presets::builtinSpeakers()) {
        std::ofstream out(root / "speakers" / (s.id + ".json"), std::ios::binary | std::ios::trunc);
        out << json(s).dump(2) << '\n';
    }
    for (const MicModel& m : presets::builtinMics()) {
        std::ofstream out(root / "mics" / (m.id + ".json"), std::ios::binary | std::ios::trunc);
        out << json(m).dump(2) << '\n';
    }
}
