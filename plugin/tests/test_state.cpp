// test_state.cpp: the state XML (PARAMS.md §2): a save and a load keep every parameter and the stored settings, a version 0 state
// (no Extra node) loads with the defaults, a newer version loads what this build knows and warns, and the stored environment and
// model options reach the engine configuration (ExtraState.hpp).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "BoxwrightProcessor.hpp"
#include "ExtraState.hpp"
#include "ParameterIds.hpp"
#include "boxwright/config/presets.hpp"
#include "test_support.hpp"

using namespace bw::plugin;
using namespace bw::plugin::testing;

namespace {

// The state as a host stores it: the XML of the tree, in the binary form the host keeps.
juce::MemoryBlock toBlock(const juce::ValueTree& tree) {
    juce::MemoryBlock block;
    const std::unique_ptr<juce::XmlElement> xml(tree.createXml());
    REQUIRE(xml != nullptr);
    juce::AudioProcessor::copyXmlToBinary(*xml, block);
    return block;
}

std::unique_ptr<BoxwrightProcessor> makeProcessor() {
    return std::make_unique<BoxwrightProcessor>(stubFactory(std::make_shared<GeneratorLog>()));
}

}  // namespace

TEST_CASE("plugin: every parameter survives a save and a load", "[plugin][state]") {
    auto source = makeProcessor();
    for (const auto& s : nonDefaultSettings()) setParameter(*source, s.id, s.value);
    juce::MemoryBlock state;
    source->getStateInformation(state);

    auto loaded = makeProcessor();
    loaded->setStateInformation(state.getData(), static_cast<int>(state.getSize()));
    for (const auto& s : nonDefaultSettings()) {
        INFO(s.id);
        REQUIRE(rawValue(*loaded, s.id) == Catch::Approx(s.value).margin(1e-4f));
    }
}

TEST_CASE("plugin: an Extra node written by the plugin reads back unchanged", "[plugin][state]") {
    ExtraState state;
    state.customDriversJson = R"([{"x": 0.1, "y": 0.2, "mounting": "rear"}])";
    state.environmentJson = R"({"temperatureC": 30.0})";
    state.modelOptionsJson = R"({"maxCavityModes": 40})";

    const juce::ValueTree node = writeExtraTree(state);
    REQUIRE(node.hasType(kExtraNodeType));
    REQUIRE(node.getProperty("stateVersion").toString().getIntValue() == kStateVersion);

    std::vector<std::string> warnings;
    const ExtraState back = readExtraTree(node, warnings);
    REQUIRE(warnings.empty());
    REQUIRE(back.customSpeakerJson == state.customSpeakerJson);
    REQUIRE(back.customDriversJson == state.customDriversJson);
    REQUIRE(back.environmentJson == state.environmentJson);
    REQUIRE(back.modelOptionsJson == state.modelOptionsJson);
}

TEST_CASE("plugin: a missing Extra node reads as version 0 with the defaults and no warnings", "[plugin][state][migration]") {
    std::vector<std::string> warnings;
    const ExtraState back = readExtraTree(juce::ValueTree(), warnings);
    REQUIRE(warnings.empty());
    REQUIRE(back.customSpeakerJson.empty());
    REQUIRE(back.customDriversJson.empty());
    REQUIRE(back.environmentJson.empty());
    REQUIRE(back.modelOptionsJson.empty());
}

TEST_CASE("plugin: a newer stateVersion loads the fields this build knows and warns", "[plugin][state][migration]") {
    ExtraState state;
    state.environmentJson = R"({"temperatureC": 30.0})";
    juce::ValueTree node = writeExtraTree(state);
    node.setProperty("stateVersion", kStateVersion + 1, nullptr);

    std::vector<std::string> warnings;
    const ExtraState back = readExtraTree(node, warnings);
    REQUIRE(back.environmentJson == state.environmentJson);
    REQUIRE(warnings.size() == 1);
}

TEST_CASE("plugin: a version 0 state loads its parameters with the default settings", "[plugin][state][migration]") {
    // Version 0 is the state before the Extra node existed (PARAMS.md §2): the parameter tree alone.
    juce::ValueTree tree("PARAMETERS");
    juce::ValueTree width("PARAM");
    width.setProperty("id", "width", nullptr);
    width.setProperty("value", 40.0, nullptr);
    tree.appendChild(width, nullptr);
    const juce::MemoryBlock block = toBlock(tree);

    auto processor = makeProcessor();
    processor->setStateInformation(block.getData(), static_cast<int>(block.getSize()));
    REQUIRE(rawValue(*processor, "width") == Catch::Approx(40.0f));

    // No Extra node: the stored settings are the defaults.
    const bw::CabinetConfig defaults = bw::presets::defaultConfig();
    const bw::CabinetConfig config = processor->currentRequest().config;
    REQUIRE(config.environment.temperatureC == Catch::Approx(defaults.environment.temperatureC));
    REQUIRE(config.model.maxCavityModes == defaults.model.maxCavityModes);

    // Saving writes the current version, so the migrated state is in the current format.
    juce::MemoryBlock saved;
    processor->getStateInformation(saved);
    const std::unique_ptr<juce::XmlElement> xml(juce::AudioProcessor::getXmlFromBinary(saved.getData(), static_cast<int>(saved.getSize())));
    REQUIRE(xml != nullptr);
    const juce::XmlElement* extra = xml->getChildByName(kExtraNodeType);
    REQUIRE(extra != nullptr);
    REQUIRE(extra->getIntAttribute("stateVersion") == kStateVersion);
}

TEST_CASE("plugin: stored environment and model options reach the engine configuration", "[plugin][state]") {
    ExtraState extra;
    extra.environmentJson = R"({"temperatureC": 30.0, "staticPressure": 101000.0})";
    extra.modelOptionsJson = R"({"cavitySwitchHz": 150.0, "maxCavityModes": 40})";
    juce::ValueTree tree("PARAMETERS");
    tree.appendChild(writeExtraTree(extra), nullptr);
    const juce::MemoryBlock block = toBlock(tree);

    auto processor = makeProcessor();
    processor->setStateInformation(block.getData(), static_cast<int>(block.getSize()));
    const bw::CabinetConfig config = processor->currentRequest().config;
    REQUIRE(config.environment.temperatureC == Catch::Approx(30.0));
    REQUIRE(config.environment.staticPressure == Catch::Approx(101000.0));
    REQUIRE(config.model.cavitySwitchHz == Catch::Approx(150.0));
    REQUIRE(config.model.maxCavityModes == 40);
}
