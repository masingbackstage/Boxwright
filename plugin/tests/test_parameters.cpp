// test_parameters.cpp: the automatable parameters (PARAMS.md §1): their IDs and types, the control kinds the page declares,
// the defaults against the core default configuration, and the mapping from UI units to SI (ParamMapper.hpp).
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
#include "test_support.hpp"

using namespace bw::plugin;
using namespace bw::plugin::testing;

namespace {

// The type the web page declares for a parameter: the `type` field on the line that names it (plugin/web/params.js).
std::string declaredType(const std::string& id) {
    std::ifstream in(std::string(BW_PLUGIN_SOURCE_DIR) + "/web/params.js");
    REQUIRE(in.good());
    const std::string needle = "id: \"" + id + "\"";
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

TEST_CASE("plugin: parameter IDs are unique and there are 34 of them", "[plugin][parameters]") {
    const std::set<std::string> ids(std::begin(kParamIds), std::end(kParamIds));
    REQUIRE(ids.size() == kParamCount);
    REQUIRE(kParamCount == 34);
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
    values.speaker = static_cast<int>(speakerChoiceLabels().size()) - 1;  // the last choice is Custom
    REQUIRE_FALSE(makeRenderRequest(values, extra, 48000.0).valid());
    values.speaker = 0;
    REQUIRE(makeRenderRequest(values, extra, 48000.0).valid());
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
}
