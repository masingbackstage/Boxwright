// test_parameters.cpp: the automatable parameters (PARAMS.md §1): their IDs and types, the control kinds the page declares,
// the defaults against the core default configuration, the conversions from UI units to SI (ParamMapper.hpp), and the round
// trip of every value from the parameter tree to ParamValues.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <fstream>
#include <iterator>
#include <set>
#include <string>

#include "ParamMapper.hpp"
#include "ParameterIds.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/physics/materials.hpp"
#include "test_support.hpp"

using namespace bw::plugin;
using namespace bw::plugin::testing;

namespace {

// The type the web page declares for a parameter: the `type` of its entry in plugin/web/params.js. The needle includes the
// `type:` key, so the GROUPS entry that shares the id (the speaker group) is not matched.
std::string declaredType(const std::string& id) {
    std::ifstream in(std::string(BW_PLUGIN_SOURCE_DIR) + "/web/params.js");
    REQUIRE(in.good());
    const std::string needle = "{ id: \"" + id + "\", type: \"";
    const std::string key = "type: \"";
    std::string line;
    while (std::getline(in, line)) {
        if (line.find(needle) == std::string::npos) continue;
        const auto at = line.find(key);
        if (at == std::string::npos) return {};
        const auto start = at + key.size();
        return line.substr(start, line.find('"', start) - start);
    }
    return {};
}

}  // namespace

TEST_CASE("plugin: parameter IDs are unique and there are 39 of them", "[plugin][parameters]") {
    const std::set<std::string> ids(std::begin(kParamIds), std::end(kParamIds));
    REQUIRE(ids.size() == kParamCount);
    REQUIRE(kParamCount == 39);
}

TEST_CASE("plugin: the test settings list every parameter once, in index order", "[plugin][parameters]") {
    const auto& settings = nonDefaultSettings();
    for (std::size_t i = 0; i < kParamCount; ++i) {
        INFO(kParamIds[i]);
        REQUIRE(std::string(settings[i].id) == kParamIds[i]);
    }
}

TEST_CASE("plugin: every parameter has the type its control kind needs", "[plugin][parameters]") {
    BoxwrightProcessor processor(stubFactory(std::make_shared<GeneratorLog>()));
    for (std::size_t i = 0; i < kParamCount; ++i) {
        INFO(kParamIds[i]);
        auto* parameter = processor.parameters().getParameter(kParamIds[i]);
        REQUIRE(parameter != nullptr);
        switch (controlKindFor(static_cast<ParamIndex>(i))) {
        case ControlKind::Slider:
            REQUIRE(dynamic_cast<juce::AudioParameterFloat*>(parameter) != nullptr);
            break;
        case ControlKind::ComboBox:
            REQUIRE(dynamic_cast<juce::AudioParameterChoice*>(parameter) != nullptr);
            break;
        case ControlKind::Toggle:
            REQUIRE(dynamic_cast<juce::AudioParameterBool*>(parameter) != nullptr);
            break;
        }
    }
}

TEST_CASE("plugin: the web page declares the same control kind for every parameter", "[plugin][parameters][contract]") {
    for (std::size_t i = 0; i < kParamCount; ++i) {
        const std::string id = kParamIds[i];
        INFO(id);
        const std::string type = declaredType(id);
        REQUIRE((type == "float" || type == "choice" || type == "bool"));
        const ControlKind expected = type == "float"    ? ControlKind::Slider
                                     : type == "choice" ? ControlKind::ComboBox
                                                        : ControlKind::Toggle;
        REQUIRE(controlKindFor(static_cast<ParamIndex>(i)) == expected);
    }
}

TEST_CASE("plugin: the default parameter values are the core default configuration", "[plugin][parameters]") {
    const bw::CabinetConfig core = bw::presets::defaultConfig();
    const MappedConfig mapped = mapToConfig(ParamValues{}, ParsedExtra{});
    REQUIRE(mapped.errors.empty());
    const bw::CabinetConfig& c = mapped.config;

    // The UI holds float values and the core holds doubles, so a converted value can differ by float rounding. The margins below
    // are that rounding: 1e-6 m is one micrometre, 1e-6 of a unit elsewhere. They are not physics tolerances.
    constexpr double kLengthMargin = 1e-6;
    REQUIRE(c.speaker.id == core.speaker.id);
    REQUIRE(c.cabinet.layout == core.cabinet.layout);
    REQUIRE(c.cabinet.width == Catch::Approx(core.cabinet.width).margin(kLengthMargin));
    REQUIRE(c.cabinet.height == Catch::Approx(core.cabinet.height).margin(kLengthMargin));
    REQUIRE(c.cabinet.depth == Catch::Approx(core.cabinet.depth).margin(kLengthMargin));
    REQUIRE(c.cabinet.wallThickness == Catch::Approx(core.cabinet.wallThickness).margin(kLengthMargin));
    REQUIRE(c.cabinet.baffleThickness == Catch::Approx(core.cabinet.baffleThickness).margin(kLengthMargin));
    REQUIRE(c.cabinet.backThickness == Catch::Approx(core.cabinet.backThickness).margin(kLengthMargin));
    REQUIRE(c.cabinet.backType == core.cabinet.backType);
    REQUIRE(c.cabinet.liningThickness == Catch::Approx(core.cabinet.liningThickness).margin(kLengthMargin));
    REQUIRE(c.cabinet.liningCoverage == Catch::Approx(core.cabinet.liningCoverage).margin(kLengthMargin));
    REQUIRE(c.cabinet.fillFraction == Catch::Approx(core.cabinet.fillFraction).margin(kLengthMargin));
    REQUIRE(c.cabinet.grilleCloth == core.cabinet.grilleCloth);
    REQUIRE(c.mounting.mounting == core.mounting.mounting);
    REQUIRE(c.mounting.cutoutRadius == Catch::Approx(core.mounting.cutoutRadius).margin(kLengthMargin));
    REQUIRE(c.mounting.edgeProfile == core.mounting.edgeProfile);
    REQUIRE(c.mounting.edgeSize == Catch::Approx(core.mounting.edgeSize).margin(kLengthMargin));
    REQUIRE(c.wiring.kind == core.wiring.kind);
    REQUIRE(c.amp.outputResistance == Catch::Approx(core.amp.outputResistance).margin(kLengthMargin));
    REQUIRE(c.mic.model.id == core.mic.model.id);
    REQUIRE(c.mic.speakerIndex == core.mic.speakerIndex);
    REQUIRE(c.mic.offsetX == Catch::Approx(core.mic.offsetX).margin(kLengthMargin));
    REQUIRE(c.mic.offsetY == Catch::Approx(core.mic.offsetY).margin(kLengthMargin));
    REQUIRE(c.mic.distance == Catch::Approx(core.mic.distance).margin(kLengthMargin));
    REQUIRE(c.mic.reference == core.mic.reference);
    REQUIRE(c.mic.tiltDeg == Catch::Approx(core.mic.tiltDeg).margin(kLengthMargin));
    REQUIRE(c.mic.tiltAzimuthDeg == Catch::Approx(core.mic.tiltAzimuthDeg).margin(kLengthMargin));
    REQUIRE(c.output.normalization == core.output.normalization);
    REQUIRE(c.output.trimBulkDelay == core.output.trimBulkDelay);
}

TEST_CASE("plugin: the UI units convert to SI (cm, mm, percent, degrees, ohm)", "[plugin][parameters][units]") {
    ParamValues p;
    p.width = 40.0f;               // cm -> m
    p.wallThicknessMm = 12.0f;     // mm -> m
    p.cutoutDiameterCm = 26.0f;    // a diameter in cm -> a radius in m
    p.edgeSizeMm = 5.0f;           // mm -> m
    p.liningCoveragePct = 60.0f;   // % -> fraction
    p.fillFractionPct = 30.0f;     // % -> fraction
    p.micOffsetXCm = -3.5f;        // cm -> m
    p.micOffsetYCm = 4.0f;         // cm -> m
    p.micDistanceCm = 7.0f;        // cm -> m
    p.micTiltDeg = 20.0f;          // degrees stay degrees (the core takes degrees)
    p.micTiltAzimuthDeg = -45.0f;  // degrees stay degrees
    p.ampOutputResistance = 2.5f;  // ohm stays ohm
    p.trimDelay = false;

    const MappedConfig m = mapToConfig(p, ParsedExtra{});
    const bw::CabinetConfig& c = m.config;
    REQUIRE(c.cabinet.width == Catch::Approx(0.40));
    REQUIRE(c.cabinet.wallThickness == Catch::Approx(0.012));
    REQUIRE(c.mounting.cutoutRadius == Catch::Approx(0.13));
    REQUIRE(c.mounting.edgeSize == Catch::Approx(0.005));
    REQUIRE(c.cabinet.liningCoverage == Catch::Approx(0.6));
    REQUIRE(c.cabinet.fillFraction == Catch::Approx(0.3));
    REQUIRE(c.mic.offsetX == Catch::Approx(-0.035));
    REQUIRE(c.mic.offsetY == Catch::Approx(0.04));
    REQUIRE(c.mic.distance == Catch::Approx(0.07));
    REQUIRE(c.mic.tiltDeg == Catch::Approx(20.0));
    REQUIRE(c.mic.tiltAzimuthDeg == Catch::Approx(-45.0));
    REQUIRE(c.amp.outputResistance == Catch::Approx(2.5));
    REQUIRE_FALSE(c.output.trimBulkDelay);
}

TEST_CASE("plugin: a half-open back places the opening from the internal back height", "[plugin][parameters][units]") {
    ParamValues p;  // the default 51 x 46 cm cabinet with 18 mm walls
    p.backType = 2;  // half-open
    p.openingHeightPct = 50.0f;
    const MappedConfig m = mapToConfig(p, ParsedExtra{});
    const bw::Cabinet& cab = m.config.cabinet;

    const double innerWidth = 0.51 - 2.0 * 0.018;
    const double innerHeight = 0.46 - 2.0 * 0.018;
    REQUIRE(cab.openingWidth == Catch::Approx(innerWidth));
    REQUIRE(cab.openingHeight == Catch::Approx(0.5 * innerHeight));
    // The top edge of the opening is the top of the internal back, so its centre sits half an opening below that.
    REQUIRE(cab.openingCenterY == Catch::Approx(0.46 - 0.018 - 0.5 * 0.5 * innerHeight));
}

TEST_CASE("plugin: the default request is valid and its hash identifies the rate", "[plugin][parameters]") {
    const auto a = makeRenderRequest(ParamValues{}, ParsedExtra{}, 48000.0);
    REQUIRE(a.valid());
    REQUIRE(a.hash != 0);
    const auto b = makeRenderRequest(ParamValues{}, ParsedExtra{}, 48000.0);
    REQUIRE(a.hash == b.hash);
    const auto c = makeRenderRequest(ParamValues{}, ParsedExtra{}, 44100.0);
    REQUIRE(c.hash != a.hash);
}

TEST_CASE("plugin: a stored custom speaker that fails to parse blocks only the Custom choice", "[plugin][parameters]") {
    ParsedExtra extra;
    extra.customSpeakerErrors = {"customSpeakerJson: bad"};
    ParamValues values;
    values.speaker = kCustomSpeakerChoice;
    REQUIRE_FALSE(makeRenderRequest(values, extra, 48000.0).valid());
    values.speaker = 0;
    REQUIRE(makeRenderRequest(values, extra, 48000.0).valid());
}

TEST_CASE("plugin: the speaker choices are the built-ins with Custom at index 3 and the V30-style speaker at index 4",
          "[plugin][parameters][v30]") {
    const std::vector<bw::SpeakerPreset> speakers = bw::presets::builtinSpeakers();
    REQUIRE(speakers.size() == 4);
    REQUIRE(kCustomSpeakerChoice == 3);
    CHECK(speakers[3].id == "v30-style-fitted");
    const std::vector<std::string> labels = speakerChoiceLabels();
    REQUIRE(labels.size() == speakers.size() + 1);
    CHECK(labels[0] == speakers[0].name);
    CHECK(labels[1] == speakers[1].name);
    CHECK(labels[2] == speakers[2].name);
    CHECK(labels[3] == "Custom");
    CHECK(labels[4] == speakers[3].name);
}

TEST_CASE("plugin: each speaker choice maps to its preset, and each built-in survives the round trip",
          "[plugin][parameters][v30]") {
    const ParsedExtra none;  // no stored custom speaker: Custom then means the default speaker
    const std::vector<bw::SpeakerPreset> speakers = bw::presets::builtinSpeakers();
    for (std::size_t i = 0; i < speakers.size(); ++i) {
        bw::CabinetConfig config = bw::presets::defaultConfig();
        config.speaker = speakers[i];
        const ParamValues values = paramValuesFromConfig(config);
        // The built-ins before Custom keep their index; the ones after it are one index higher.
        const int expectedChoice = i < static_cast<std::size_t>(kCustomSpeakerChoice) ? static_cast<int>(i)
                                                                                    : static_cast<int>(i) + 1;
        INFO(speakers[i].id);
        CHECK(values.speaker == expectedChoice);
        CHECK(makeRenderRequest(values, none, 48000.0).config.speaker.id == speakers[i].id);
    }
    ParamValues custom;
    custom.speaker = kCustomSpeakerChoice;
    CHECK(makeRenderRequest(custom, none, 48000.0).config.speaker.id == speakers.front().id);
}

TEST_CASE("plugin: readParamValues converts the raw atomics to UI units", "[plugin][parameters]") {
    BoxwrightProcessor processor(stubFactory(std::make_shared<GeneratorLog>()));
    auto* width = processor.parameters().getParameter("width");
    REQUIRE(width != nullptr);
    width->setValueNotifyingHost(width->convertTo0to1(40.0f));
    RawParams raw{};
    for (std::size_t i = 0; i < kParamCount; ++i) raw[i] = processor.parameters().getRawParameterValue(kParamIds[i]);
    REQUIRE(readParamValues(raw).width == Catch::Approx(40.0f));
}

TEST_CASE("plugin: every parameter value reaches ParamValues unchanged", "[plugin][parameters][roundtrip]") {
    BoxwrightProcessor processor(stubFactory(std::make_shared<GeneratorLog>()));
    for (const auto& s : nonDefaultSettings()) setParameter(processor, s.id, s.value);
    RawParams raw{};
    for (std::size_t i = 0; i < kParamCount; ++i) raw[i] = processor.parameters().getRawParameterValue(kParamIds[i]);
    const ParamValues v = readParamValues(raw);

    // Choices and toggles are exact. A float goes through the normalised range once, so it gets a small margin.
    constexpr float kMargin = 1e-4f;
    REQUIRE(v.layout == 2);
    REQUIRE(v.width == Catch::Approx(76.0f).margin(kMargin));
    REQUIRE(v.height == Catch::Approx(76.0f).margin(kMargin));
    REQUIRE(v.depth == Catch::Approx(36.0f).margin(kMargin));
    REQUIRE(v.wallThicknessMm == Catch::Approx(12.0f).margin(kMargin));
    REQUIRE(v.baffleThicknessMm == Catch::Approx(15.0f).margin(kMargin));
    REQUIRE(v.backThicknessMm == Catch::Approx(9.0f).margin(kMargin));
    REQUIRE(v.backType == 1);
    REQUIRE(v.openingHeightPct == Catch::Approx(50.0f).margin(kMargin));
    REQUIRE(v.liningThicknessMm == Catch::Approx(10.0f).margin(kMargin));
    REQUIRE(v.liningCoveragePct == Catch::Approx(60.0f).margin(kMargin));
    REQUIRE(v.fillFractionPct == Catch::Approx(30.0f).margin(kMargin));
    REQUIRE(v.grilleCloth);
    REQUIRE(v.mounting == 0);
    REQUIRE(v.cutoutDiameterCm == Catch::Approx(26.0f).margin(kMargin));
    REQUIRE(v.edgeProfile == 2);
    REQUIRE(v.edgeSizeMm == Catch::Approx(5.0f).margin(kMargin));
    REQUIRE(v.speaker == 1);
    REQUIRE(v.wiring == 3);
    REQUIRE(v.ampOutputResistance == Catch::Approx(2.5f).margin(kMargin));
    REQUIRE(v.mic == 1);
    REQUIRE(v.micSpeaker == 2);
    REQUIRE(v.micOffsetXCm == Catch::Approx(-3.5f).margin(kMargin));
    REQUIRE(v.micOffsetYCm == Catch::Approx(4.0f).margin(kMargin));
    REQUIRE(v.micDistanceCm == Catch::Approx(7.0f).margin(kMargin));
    REQUIRE(v.micReference == 1);
    REQUIRE(v.micTiltDeg == Catch::Approx(20.0f).margin(kMargin));
    REQUIRE(v.micTiltAzimuthDeg == Catch::Approx(-45.0f).margin(kMargin));
    REQUIRE(v.irLength == 3);
    REQUIRE(v.normalization == 2);
    REQUIRE_FALSE(v.trimDelay);
    REQUIRE(v.outputGainDb == Catch::Approx(-6.0f).margin(kMargin));
    REQUIRE(v.mixPct == Catch::Approx(40.0f).margin(kMargin));
    REQUIRE(v.bypass);
    REQUIRE(v.slantAngleDeg == Catch::Approx(15.0f).margin(kMargin));
    REQUIRE(v.enablePanels);
    REQUIRE(v.panelMaterial == 1);
    REQUIRE_FALSE(v.tolex);
    REQUIRE(v.panelBoundary == 1);
}

TEST_CASE("plugin: gain steps convert decibels to amplitude", "[plugin][parameters]") {
    REQUIRE(gainDbToLinear(0.0f) == Catch::Approx(1.0f));
    REQUIRE(gainDbToLinear(20.0f) == Catch::Approx(10.0f));
    REQUIRE(gainDbToLinear(-6.0f) == Catch::Approx(0.5011872f).margin(1e-6f));
}

TEST_CASE("plugin: the IR length choices are the four PARAMS.md sizes", "[plugin][parameters]") {
    REQUIRE(std::size(kIrLengthChoices) == 4);
    REQUIRE(kIrLengthChoices[0] == 1024);
    REQUIRE(kIrLengthChoices[1] == 2048);
    REQUIRE(kIrLengthChoices[2] == 4096);
    REQUIRE(kIrLengthChoices[3] == 8192);
}

TEST_CASE("plugin: the layout choices map to the core layouts in PARAMS.md order", "[plugin][parameters]") {
    REQUIRE(layoutFromIndex(0) == bw::Layout::L1x12);
    REQUIRE(layoutFromIndex(1) == bw::Layout::L2x12);
    REQUIRE(layoutFromIndex(2) == bw::Layout::L4x12);
    REQUIRE(layoutFromIndex(3) == bw::Layout::L4x12Oversized);
    REQUIRE(layoutFromIndex(4) == bw::Layout::Custom);
    REQUIRE(layoutFromIndex(5) == bw::Layout::L4x12Slant);  // appended last (PARAMS.md §1)
}

TEST_CASE("plugin: the slant angle reaches the core only for the slanted layout", "[plugin][parameters][slant]") {
    // PARAMS.md §1: the angle is a parameter whatever the layout, but the core takes it only for 4x12-slant. Any other layout gets
    // 0, so a stale angle cannot make a straight cabinet fail validation (layouts.cpp refuses a nonzero angle there).
    ParamValues p;
    p.slantAngleDeg = 15.0f;
    p.layout = 5;
    REQUIRE(mapToConfig(p, ParsedExtra{}).config.cabinet.slantAngleDeg == Catch::Approx(15.0));
    p.layout = 2;
    REQUIRE(mapToConfig(p, ParsedExtra{}).config.cabinet.slantAngleDeg == 0.0);

    // The read-back gives the angle of a slanted configuration back, so the slant preset's angle shows in the parameter.
    bw::CabinetConfig slanted = bw::presets::defaultConfig();
    slanted.cabinet.layout = bw::Layout::L4x12Slant;
    slanted.cabinet.slantAngleDeg = 15.0;
    const ParamValues back = paramValuesFromConfig(slanted);
    REQUIRE(back.layout == 5);
    REQUIRE(back.slantAngleDeg == Catch::Approx(15.0f));
}

TEST_CASE("plugin: the panel parameters map to the model and the cabinet, and read back", "[plugin][parameters][panels]") {
    ParamValues p;
    p.enablePanels = true;
    p.panelMaterial = 2;   // an index into the core's panel materials (panelMaterialChoiceLabels)
    p.tolex = false;
    p.panelBoundary = 1;   // clamped
    const MappedConfig m = mapToConfig(p, ParsedExtra{});
    REQUIRE(m.config.model.enablePanels);
    REQUIRE(m.config.cabinet.materialId == bw::panelMaterials()[2].id);
    REQUIRE_FALSE(m.config.cabinet.tolex);
    REQUIRE(m.config.cabinet.panelBoundary == bw::PanelBoundary::Clamped);

    const ParamValues back = paramValuesFromConfig(m.config);
    REQUIRE(back.enablePanels);
    REQUIRE(back.panelMaterial == 2);
    REQUIRE_FALSE(back.tolex);
    REQUIRE(back.panelBoundary == 1);
}

TEST_CASE("plugin: the panel material choices are the core's panel materials, in order", "[plugin][parameters][panels]") {
    const std::vector<std::string> labels = panelMaterialChoiceLabels();
    REQUIRE(labels.size() == bw::panelMaterials().size());
    for (std::size_t i = 0; i < labels.size(); ++i) {
        INFO(bw::panelMaterials()[i].id);
        REQUIRE(labels[i] == bw::panelMaterials()[i].name);
    }
    // The default choice is the core's default material.
    REQUIRE(mapToConfig(ParamValues{}, ParsedExtra{}).config.cabinet.materialId == bw::Cabinet{}.materialId);
}
