// JSON layer for CabinetConfig, SpeakerPreset and MicModel: exact round trip, partial input, rejected values, schema
// versions, and config files (ARCHITECTURE.md §2).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/json.hpp"
#include "boxwright/config/layouts.hpp"

using namespace bw;
using nlohmann::json;
using Catch::Matchers::ContainsSubstring;
namespace fs = std::filesystem;

namespace {

// Field-by-field comparison, written out by hand on purpose. A field that to_json drops, and that from_json therefore
// never restores, would still compare equal through the JSON text, so the JSON form alone does not prove coverage.
// CHECK rather than REQUIRE, so one run reports every field that differs.
#define CHECK_SAME(field) CHECK(a.field == b.field)

void requireSameShell(const ShellMaterial& a, const ShellMaterial& b) {
    CHECK_SAME(youngsModulus);
    CHECK_SAME(density);
    CHECK_SAME(thickness);
    CHECK_SAME(poisson);
    CHECK_SAME(lossFactor);
}

void requireSameModal(const ModalEntry& a, const ModalEntry& b) {
    CHECK_SAME(frequency);
    CHECK_SAME(lossFactor);
    CHECK_SAME(modalMass);
    CHECK_SAME(nodalCircles);
    CHECK_SAME(s);
    CHECK_SAME(axial);
    CHECK_SAME(radial);
}

void requireSameSpeaker(const SpeakerPreset& a, const SpeakerPreset& b) {
    CHECK_SAME(id);
    CHECK_SAME(name);
    CHECK_SAME(provenance);
    CHECK_SAME(generic);
    CHECK_SAME(voiceCoilModel);
    CHECK_SAME(Re);
    CHECK_SAME(Le);
    CHECK_SAME(R2);
    CHECK_SAME(L2);
    CHECK_SAME(Kr);
    CHECK_SAME(Xr);
    CHECK_SAME(Ki);
    CHECK_SAME(Xi);
    CHECK_SAME(nominalImpedance);
    CHECK_SAME(Bl);
    CHECK_SAME(Mms);
    CHECK_SAME(Cms);
    CHECK_SAME(Rms);
    CHECK_SAME(Sd);
    CHECK_SAME(datasheetFs);
    CHECK_SAME(datasheetQes);
    CHECK_SAME(datasheetQms);
    CHECK_SAME(datasheetVas);
    CHECK_SAME(geometry.neckRadius);
    CHECK_SAME(geometry.outerRadius);
    CHECK_SAME(geometry.depth);
    CHECK_SAME(geometry.flare);
    CHECK_SAME(geometry.dustCapRadius);
    CHECK_SAME(geometry.dustCapHeight);
    CHECK_SAME(geometry.surroundWidth);
    CHECK_SAME(geometry.surroundHeight);
    CHECK_SAME(geometry.gasketThickness);
    CHECK_SAME(geometry.frameOpeningRadius);
    CHECK_SAME(geometry.displacementVolume);
    CHECK_SAME(breakupModel);
    requireSameShell(a.cone, b.cone);
    requireSameShell(a.dustCap, b.dustCap);
    requireSameShell(a.surround, b.surround);
    CHECK_SAME(voiceCoilMass);
    CHECK_SAME(surroundStiffnessFraction);
    REQUIRE(a.modalTable.size() == b.modalTable.size());
    for (std::size_t i = 0; i < a.modalTable.size(); ++i) requireSameModal(a.modalTable[i], b.modalTable[i]);
}

void requireSameMicModel(const MicModel& a, const MicModel& b) {
    CHECK_SAME(id);
    CHECK_SAME(name);
    CHECK_SAME(generic);
    CHECK_SAME(pattern);
    CHECK_SAME(capsuleRadius);
    CHECK_SAME(resonanceHz);
    CHECK_SAME(resonanceQ);
    CHECK_SAME(lowCornerHz);
    CHECK_SAME(highCornerHz);
}

void requireSameCabinetConfig(const CabinetConfig& a, const CabinetConfig& b) {
    CHECK_SAME(schemaVersion);

    CHECK_SAME(cabinet.layout);
    CHECK_SAME(cabinet.width);
    CHECK_SAME(cabinet.height);
    CHECK_SAME(cabinet.depth);
    CHECK_SAME(cabinet.wallThickness);
    CHECK_SAME(cabinet.baffleThickness);
    CHECK_SAME(cabinet.backThickness);
    CHECK_SAME(cabinet.materialId);
    CHECK_SAME(cabinet.tolex);
    CHECK_SAME(cabinet.grilleCloth);
    CHECK_SAME(cabinet.grilleFlowResistance);
    CHECK_SAME(cabinet.grilleSurfaceMass);
    CHECK_SAME(cabinet.grilleOffset);
    CHECK_SAME(cabinet.backType);
    CHECK_SAME(cabinet.openingWidth);
    CHECK_SAME(cabinet.openingHeight);
    CHECK_SAME(cabinet.openingCenterY);
    CHECK_SAME(cabinet.liningThickness);
    CHECK_SAME(cabinet.liningFlowResistivity);
    CHECK_SAME(cabinet.liningCoverage);
    CHECK_SAME(cabinet.fillFraction);
    CHECK_SAME(cabinet.bracingVolume);
    CHECK_SAME(cabinet.slantAngleDeg);
    REQUIRE(a.cabinet.drivers.size() == b.cabinet.drivers.size());
    for (std::size_t i = 0; i < a.cabinet.drivers.size(); ++i) {
        CHECK(a.cabinet.drivers[i].x == b.cabinet.drivers[i].x);
        CHECK(a.cabinet.drivers[i].y == b.cabinet.drivers[i].y);
        CHECK(a.cabinet.drivers[i].mountingOverride == b.cabinet.drivers[i].mountingOverride);
    }

    CHECK_SAME(mounting.mounting);
    CHECK_SAME(mounting.cutoutRadius);
    CHECK_SAME(mounting.edgeProfile);
    CHECK_SAME(mounting.edgeSize);

    requireSameSpeaker(a.speaker, b.speaker);

    CHECK_SAME(amp.outputResistance);
    CHECK_SAME(amp.outputInductance);
    CHECK_SAME(wiring.kind);

    requireSameMicModel(a.mic.model, b.mic.model);
    CHECK_SAME(mic.speakerIndex);
    CHECK_SAME(mic.offsetX);
    CHECK_SAME(mic.offsetY);
    CHECK_SAME(mic.distance);
    CHECK_SAME(mic.reference);
    CHECK_SAME(mic.tiltDeg);
    CHECK_SAME(mic.tiltAzimuthDeg);

    CHECK_SAME(output.normalization);
    CHECK_SAME(output.trimBulkDelay);
    CHECK_SAME(environment.temperatureC);
    CHECK_SAME(environment.staticPressure);

    CHECK_SAME(model.cavitySwitchHz);
    CHECK_SAME(model.maxCavityModes);
    CHECK_SAME(model.waveguideSections);
    CHECK_SAME(model.waveguideMaxModes);
    CHECK_SAME(model.openingPatchesX);
    CHECK_SAME(model.openingPatchesY);
    CHECK_SAME(model.enableBreakup);
    CHECK_SAME(model.enableCavityModes);
    CHECK_SAME(model.enableDiffraction);
    CHECK_SAME(model.enablePanels);
}

#undef CHECK_SAME

// A config in which every field differs from its default, so a field the JSON layer drops cannot pass by accident.
// schemaVersion stays at the current version because loadConfigFile refuses other versions; the round-trip test checks
// it separately. The geometry is valid: the driver cutouts clear the baffle edges and each other, the half-open
// opening fits the back panel, and the material id is known.
CabinetConfig makeNonDefaultConfig() {
    CabinetConfig c;

    Cabinet& cab = c.cabinet;
    cab.layout = Layout::Custom;
    cab.width = 0.6;
    cab.height = 0.55;
    cab.depth = 0.31;
    cab.wallThickness = 0.02;
    cab.baffleThickness = 0.019;
    cab.backThickness = 0.011;
    cab.materialId = "mdf";
    cab.tolex = false;
    cab.grilleCloth = true;
    cab.grilleFlowResistance = 75.0;
    cab.grilleSurfaceMass = 0.2;
    cab.grilleOffset = 0.03;
    cab.backType = BackType::HalfOpen;
    cab.openingWidth = 0.2;
    cab.openingHeight = 0.15;
    cab.openingCenterY = 0.3;
    cab.liningThickness = 0.01;
    cab.liningFlowResistivity = 12000.0;
    cab.liningCoverage = 0.5;
    cab.fillFraction = 0.25;
    cab.bracingVolume = 0.001;
    // A nonzero slant is refused for the Custom layout (MODEL §5.6.7), so this fixture keeps the angle at zero. The slanted round
    // trip, with its layout and angle, is in test_cabinet_presets.cpp: each preset is written, loaded back and compared as JSON.
    cab.slantAngleDeg = 0.0;
    DriverPlacement first;
    first.x = 0.18;
    first.y = 0.3;
    DriverPlacement second;
    second.x = 0.45;
    second.y = 0.3;
    second.mountingOverride = Mounting::FrontLoaded;
    cab.drivers = {first, second};

    c.mounting.mounting = Mounting::FrontLoaded;
    c.mounting.cutoutRadius = 0.12;
    c.mounting.edgeProfile = EdgeProfile::Roundover;
    c.mounting.edgeSize = 0.005;

    SpeakerPreset& sp = c.speaker;
    sp.id = "test-speaker";
    sp.name = "Test speaker";
    sp.provenance = "cited datasheet";
    sp.generic = false;
    sp.voiceCoilModel = VoiceCoilModel::Wright;
    sp.Re = 5.5;
    sp.Le = 0.3e-3;
    sp.R2 = 9.0;
    sp.L2 = 0.8e-3;
    sp.Kr = 1.1;
    sp.Xr = 0.2;
    sp.Ki = 0.4;
    sp.Xi = 0.05;
    sp.nominalImpedance = 4.0;
    sp.Bl = 11.0;
    sp.Mms = 0.021;
    sp.Cms = 1.5e-4;
    sp.Rms = 1.9;
    sp.Sd = 0.0500;
    sp.datasheetFs = 84.0;
    sp.datasheetQes = 0.6;
    sp.datasheetQms = 4.5;
    sp.datasheetVas = 40.0;
    sp.geometry.neckRadius = 0.0240;
    sp.geometry.outerRadius = 0.125;
    sp.geometry.depth = 0.06;
    sp.geometry.flare = 0.1;
    sp.geometry.dustCapRadius = 0.04;
    sp.geometry.dustCapHeight = 0.013;
    sp.geometry.surroundWidth = 0.011;
    sp.geometry.surroundHeight = 0.006;
    sp.geometry.gasketThickness = 0.007;
    sp.geometry.frameOpeningRadius = 0.14;
    sp.geometry.displacementVolume = 0.0016;
    sp.breakupModel = BreakupModelKind::ModalTable;
    sp.cone = ShellMaterial{2.6e9, 560.0, 0.42e-3, 0.31, 0.055};
    sp.dustCap = ShellMaterial{2.1e9, 610.0, 0.31e-3, 0.32, 0.065};
    sp.surround = ShellMaterial{0.25e9, 710.0, 0.32e-3, 0.41, 0.16};
    sp.voiceCoilMass = 0.0012;
    sp.surroundStiffnessFraction = 0.35;
    ModalEntry firstMode;
    firstMode.frequency = 120.0;
    firstMode.lossFactor = 0.04;
    firstMode.modalMass = 0.0021;
    firstMode.nodalCircles = 0;
    firstMode.s = {0.0, 0.5, 1.0};
    firstMode.axial = {0.0, 0.8, 1.0};
    firstMode.radial = {0.0, 0.1, 0.0};
    ModalEntry secondMode;
    secondMode.frequency = 260.0;
    secondMode.lossFactor = 0.06;
    secondMode.modalMass = 0.0022;
    secondMode.nodalCircles = 1;
    secondMode.s = {0.0, 1.0};
    secondMode.axial = {1.0, -0.5};
    secondMode.radial = {0.2, 0.1};
    sp.modalTable = {firstMode, secondMode};

    c.amp.outputResistance = 0.25;
    c.amp.outputInductance = 2e-6;

    c.wiring.kind = WiringKind::Series;

    c.mic.model.id = "test-mic";
    c.mic.model.name = "Test mic";
    c.mic.model.generic = false;
    c.mic.model.pattern = 0.8;
    c.mic.model.capsuleRadius = 0.01;
    c.mic.model.resonanceHz = 7000.0;
    c.mic.model.resonanceQ = 1.2;
    c.mic.model.lowCornerHz = 40.0;
    c.mic.model.highCornerHz = 14000.0;
    c.mic.speakerIndex = 1;
    c.mic.offsetX = 0.01;
    c.mic.offsetY = -0.02;
    c.mic.distance = 0.03;
    c.mic.reference = MicReference::ConeRim;
    c.mic.tiltDeg = 10.0;
    c.mic.tiltAzimuthDeg = 45.0;

    c.output.normalization = Normalization::Loudness;
    c.output.trimBulkDelay = false;

    c.environment.temperatureC = 25.0;
    c.environment.staticPressure = 100000.0;

    c.model.cavitySwitchHz = 150.0;
    c.model.maxCavityModes = 500;
    c.model.waveguideSections = 30;
    c.model.waveguideMaxModes = 20;
    c.model.openingPatchesX = 6;
    c.model.openingPatchesY = 7;
    c.model.enableBreakup = false;
    c.model.enableCavityModes = false;
    c.model.enableDiffraction = false;
    c.model.enablePanels = true;
    return c;
}

// The message of the runtime_error thrown by `action`, or an empty string when nothing was thrown.
template <typename Action>
std::string errorMessageOf(Action&& action) {
    try {
        action();
    } catch (const std::runtime_error& e) {
        return e.what();
    }
    return {};
}

fs::path scratchFile(const std::string& name) {
    return fs::temp_directory_path() / ("bw_config_test_" + name + ".json");
}

void writeText(const fs::path& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out << text;
}

} // namespace

TEST_CASE("every CabinetConfig field round-trips through JSON exactly", "[config][json]") {
    const CabinetConfig original = makeNonDefaultConfig();
    const json doc = original;
    requireSameCabinetConfig(doc.get<CabinetConfig>(), original);

    // Re-serialising the restored config gives the identical document.
    const json again = doc.get<CabinetConfig>();
    REQUIRE(again == doc);

    // The text form (dump, then parse) keeps every double exact too.
    const CabinetConfig viaText = json::parse(doc.dump()).get<CabinetConfig>();
    requireSameCabinetConfig(viaText, original);

    // makeNonDefaultConfig keeps schemaVersion at its default. from_json reads the key without checking its range
    // (migrateConfigJson does that), so the round trip is also checked with a different value.
    CabinetConfig newer = original;
    newer.schemaVersion = 3;
    CHECK(json(newer).get<CabinetConfig>().schemaVersion == 3);
}

TEST_CASE("legacy waveguideDecimation is read, ignored and never written", "[config][json]") {
    // MODEL §4.2: absolute anchors replaced the decimated grid, so the key has no effect. Old files may still carry it:
    // it loads at any value (a value below 1 used to be refused), and saving no longer writes it.
    const json legacy = json::parse(R"({"model": {"waveguideDecimation": 0}})");
    const CabinetConfig c = legacy.get<CabinetConfig>();
    CHECK(c.model.waveguideDecimation == 0);
    const json saved = c;
    CHECK_FALSE(saved.at("model").contains("waveguideDecimation"));

    const fs::path path = scratchFile("legacy-decimation");
    writeText(path, R"({"schemaVersion": 1, "model": {"waveguideDecimation": 0}})");
    const CabinetConfig fromFile = loadConfigFile(path.string());
    CHECK(fromFile.model.waveguideDecimation == 0);
    fs::remove(path);
}

TEST_CASE("missing fields keep their defaults and unknown keys are ignored", "[config][json]") {
    const json doc = json::parse(R"({
        "speaker": {"Bl": 15.5, "notAField": true},
        "cabinet": {"backType": "open"},
        "somethingNew": {"x": 1}
    })");
    const CabinetConfig c = doc.get<CabinetConfig>();
    const CabinetConfig defaults;
    CHECK(c.speaker.Bl == 15.5);
    CHECK(c.speaker.Mms == defaults.speaker.Mms);
    CHECK(c.speaker.id == defaults.speaker.id);
    CHECK(c.speaker.modalTable.empty());
    CHECK(c.cabinet.backType == BackType::Open);
    CHECK(c.cabinet.width == defaults.cabinet.width);
    CHECK(c.cabinet.drivers.empty());  // an absent list keeps the default (empty) list
    CHECK(c.mic.model.id == defaults.mic.model.id);
    CHECK(c.schemaVersion == defaults.schemaVersion);
}

TEST_CASE("empty optional fields are omitted from the JSON", "[config][json]") {
    CabinetConfig c;
    applyLayout(c);
    json doc = c;
    const json& speaker = doc.at("speaker");
    CHECK_FALSE(speaker.contains("datasheetFs"));
    CHECK_FALSE(speaker.contains("datasheetQes"));
    CHECK_FALSE(speaker.contains("datasheetQms"));
    CHECK_FALSE(speaker.contains("datasheetVas"));
    CHECK_FALSE(doc.at("cabinet").at("drivers").at(std::size_t{0}).contains("mountingOverride"));

    c.speaker.datasheetFs = 79.0;
    c.cabinet.drivers[0].mountingOverride = Mounting::FrontLoaded;
    doc = c;
    CHECK(doc.at("speaker").at("datasheetFs") == 79.0);
    CHECK(doc.at("cabinet").at("drivers").at(std::size_t{0}).at("mountingOverride").get<std::string>() == "front-loaded");
}

TEST_CASE("unknown enum names are rejected and the field is named", "[config][json]") {
    struct Case {
        const char* text;
        const char* field;
    };
    const Case cases[] = {
        {R"({"cabinet": {"backType": "sealed"}})", "cabinet.backType"},
        {R"({"cabinet": {"layout": "2x10"}})", "cabinet.layout"},
        {R"({"mounting": {"mounting": "top-loaded"}})", "mounting.mounting"},
        {R"({"mounting": {"edgeProfile": "bevel"}})", "mounting.edgeProfile"},
        {R"({"speaker": {"voiceCoilModel": "lr3"}})", "speaker.voiceCoilModel"},
        {R"({"speaker": {"breakupModel": "fem"}})", "speaker.breakupModel"},
        {R"({"cabinet": {"drivers": [{"x": 0.1, "mountingOverride": "sideways"}]}})",
         "cabinet.drivers[0].mountingOverride"},
        {R"({"wiring": {"kind": "bridged"}})", "wiring.kind"},
        {R"({"mic": {"reference": "grille"}})", "mic.reference"},
        {R"({"output": {"normalization": "lufs"}})", "output.normalization"},
    };
    for (const Case& test : cases) {
        INFO(test.text);
        const json doc = json::parse(test.text);
        const std::string message = errorMessageOf([&] { (void)doc.get<CabinetConfig>(); });
        CHECK_THAT(message, ContainsSubstring(test.field));
        CHECK_THAT(message, ContainsSubstring("expected one of"));
    }
}

TEST_CASE("wrong JSON types are rejected and the field is named", "[config][json]") {
    struct Case {
        const char* text;
        const char* field;
    };
    const Case cases[] = {
        {R"({"speaker": {"Bl": "twelve"}})", "speaker.Bl"},
        {R"({"speaker": {"Bl": null}})", "speaker.Bl"},
        {R"({"speaker": 5})", "speaker"},
        {R"({"cabinet": {"drivers": 3}})", "cabinet.drivers"},
        {R"({"cabinet": {"drivers": [{"x": 0.1}, {"x": "y"}]}})", "cabinet.drivers[1].x"},
        {R"({"cabinet": {"tolex": "yes"}})", "cabinet.tolex"},
        {R"({"mic": {"speakerIndex": 1.5}})", "mic.speakerIndex"},
        {R"({"schemaVersion": "1"})", "schemaVersion"},
    };
    for (const Case& test : cases) {
        INFO(test.text);
        const json doc = json::parse(test.text);
        const std::string message = errorMessageOf([&] { (void)doc.get<CabinetConfig>(); });
        CHECK_THAT(message, ContainsSubstring(test.field));
    }
}

TEST_CASE("a document without schemaVersion is version 1", "[config][json]") {
    json doc = json::parse(R"({"cabinet": {"width": 0.5}})");
    migrateConfigJson(doc);
    CHECK(doc.at("schemaVersion").get<int>() == 1);
    const CabinetConfig c = doc.get<CabinetConfig>();
    CHECK(c.cabinet.width == 0.5);
    CHECK(c.schemaVersion == 1);
}

TEST_CASE("a newer or invalid schemaVersion is refused", "[config][json]") {
    json future = json::parse(R"({"schemaVersion": 2})");
    const std::string newer = errorMessageOf([&] { migrateConfigJson(future); });
    CHECK_THAT(newer, ContainsSubstring("newer"));
    CHECK_THAT(newer, ContainsSubstring("schemaVersion 2"));

    json zero = json::parse(R"({"schemaVersion": 0})");
    const std::string invalid = errorMessageOf([&] { migrateConfigJson(zero); });
    CHECK_THAT(invalid, ContainsSubstring("invalid"));
}

TEST_CASE("speaker and mic presets are flat JSON without schemaVersion", "[config][json]") {
    const SpeakerPreset speaker = makeNonDefaultConfig().speaker;
    const json doc = speaker;
    CHECK_FALSE(doc.contains("schemaVersion"));
    CHECK(doc.at("id").get<std::string>() == speaker.id);
    CHECK(doc.at("Bl").get<double>() == speaker.Bl);
    requireSameSpeaker(doc.get<SpeakerPreset>(), speaker);

    const MicModel mic = makeNonDefaultConfig().mic.model;
    const json micDoc = mic;
    CHECK_FALSE(micDoc.contains("schemaVersion"));
    requireSameMicModel(micDoc.get<MicModel>(), mic);
}

TEST_CASE("loadConfigFile reads a saved config back exactly", "[config][json]") {
    const fs::path path = scratchFile("roundtrip");
    const CabinetConfig original = makeNonDefaultConfig();
    saveConfigFile(original, path.string());
    {
        std::ifstream in(path);
        const json onDisk = json::parse(in);
        CHECK(onDisk.at("schemaVersion").get<int>() == 1);
    }
    const CabinetConfig loaded = loadConfigFile(path.string());
    requireSameCabinetConfig(loaded, original);
    fs::remove(path);
}

TEST_CASE("loadConfigFile accepts a partial file and fills the layout", "[config][json]") {
    const fs::path path = scratchFile("partial");
    writeText(path, R"({"cabinet": {"backType": "open"}})");
    const CabinetConfig c = loadConfigFile(path.string());
    fs::remove(path);
    CHECK(c.cabinet.backType == BackType::Open);
    REQUIRE(c.cabinet.drivers.size() == std::size_t{1});  // the default 1x12 layout places one centred driver
    CHECK(validate(c).empty());
}

TEST_CASE("loadConfigFile reports every validation error at once", "[config][json]") {
    const fs::path path = scratchFile("invalid");
    writeText(path, R"({"speaker": {"Bl": 0}, "mic": {"distance": -0.01}})");
    const std::string message = errorMessageOf([&] { (void)loadConfigFile(path.string()); });
    fs::remove(path);
    CHECK_THAT(message, ContainsSubstring("speaker.Bl must be > 0"));
    CHECK_THAT(message, ContainsSubstring("mic.distance must be >= 0"));
    CHECK_THAT(message, ContainsSubstring(path.string()));
}

TEST_CASE("loadConfigFile rejects malformed, future and missing files", "[config][json]") {
    const fs::path path = scratchFile("bad");
    writeText(path, "{ not json");
    CHECK_THAT(errorMessageOf([&] { (void)loadConfigFile(path.string()); }), ContainsSubstring("not valid JSON"));
    writeText(path, R"({"schemaVersion": 7})");
    CHECK_THAT(errorMessageOf([&] { (void)loadConfigFile(path.string()); }), ContainsSubstring("newer"));
    fs::remove(path);
    CHECK_THAT(errorMessageOf([&] { (void)loadConfigFile(path.string()); }), ContainsSubstring("cannot open"));
}

TEST_CASE("saving refuses NaN and infinity instead of writing an unreadable null", "[config][json]") {
    const fs::path path = scratchFile("nonfinite");
    CabinetConfig c;
    applyLayout(c);
    c.cabinet.grilleOffset = std::numeric_limits<double>::quiet_NaN();
    CHECK_THAT(errorMessageOf([&] { saveConfigFile(c, path.string()); }), ContainsSubstring("NaN or infinite"));
    c.cabinet.grilleOffset = std::numeric_limits<double>::infinity();
    CHECK_THAT(errorMessageOf([&] { saveConfigFile(c, path.string()); }), ContainsSubstring("NaN or infinite"));
    CHECK_FALSE(fs::exists(path));
}
