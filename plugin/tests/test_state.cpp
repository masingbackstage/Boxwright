// test_state.cpp: the state XML (PARAMS.md §2): a save and a load keep every parameter and the stored settings, a version 0 state
// (no Extra node) loads with the defaults, a newer version loads what this build knows and warns, and the stored environment and
// model options reach the engine configuration (ExtraState.hpp). The A/B snapshots (PARAMS.md §5) are saved and loaded here too.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cstddef>
#include <memory>
#include <optional>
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

// A processor prepared as a host prepares it, so that a recall can ask for its IR.
std::unique_ptr<BoxwrightProcessor> makePrepared() {
    auto processor = makeProcessor();
    processor->prepareToPlay(48000.0, 512);
    return processor;
}

// The Snapshot node stored in `slot` of an Extra node, or an invalid node when that slot is empty.
juce::ValueTree snapshotNode(const juce::ValueTree& extra, const char* slot) {
    for (int i = 0; i < extra.getNumChildren(); ++i) {
        juce::ValueTree child = extra.getChild(i);
        if (child.hasType(kSnapshotNodeType) && child.getProperty("slot").toString() == juce::String(slot)) return child;
    }
    return {};
}

// The Param node of `id` inside a Snapshot node, or an invalid node.
juce::ValueTree paramNode(const juce::ValueTree& snapshot, const char* id) {
    for (int i = 0; i < snapshot.getNumChildren(); ++i) {
        juce::ValueTree child = snapshot.getChild(i);
        if (child.hasType(kSnapshotParamNodeType) && child.getProperty("id").toString() == juce::String(id)) return child;
    }
    return {};
}

// Where a sound parameter sits in the snapshot values (PARAMS.md §5).
std::size_t snapshotIndex(ParamIndex param) {
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        if (kSnapshotParams[k] == param) return k;
    }
    return kSnapshotParamCount;  // not a sound parameter
}

// Thirty-six values that differ from each other and lie inside 0-1. Each is k/37 for a whole k, which no binary or decimal
// fraction holds exactly, so a round trip is checked to the last bit.
SnapshotValues distinctValues() {
    SnapshotValues values{};
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) values[k] = static_cast<float>(k + 1) / 37.0f;
    return values;
}

// Moves every sound parameter to its default, as a user resetting the sound would. mix, outputGain and bypass are left alone.
void resetSound(BoxwrightProcessor& processor) {
    for (const ParamIndex i : kSnapshotParams) {
        auto* p = processor.parameters().getParameter(kParamIds[indexOf(i)]);
        REQUIRE(p != nullptr);
        p->setValueNotifyingHost(p->getDefaultValue());
    }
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

TEST_CASE("plugin: a snapshot holds the 36 sound parameters and not mix, outputGain or bypass", "[plugin][snapshot]") {
    REQUIRE(kSnapshotParamCount == 36);
    REQUIRE(kParamCount == kSnapshotParamCount + 3);
    REQUIRE_FALSE(isSnapshotParameter(ParamIndex::mix));
    REQUIRE_FALSE(isSnapshotParameter(ParamIndex::outputGain));
    REQUIRE_FALSE(isSnapshotParameter(ParamIndex::bypass));
    // A toggle and a choice are sound parameters too.
    REQUIRE(isSnapshotParameter(ParamIndex::trimDelay));
    REQUIRE(isSnapshotParameter(ParamIndex::irLength));
    REQUIRE(snapshotListIsComplete());

    // No parameter is listed twice, and each listed one is a real parameter of the processor.
    std::array<bool, kParamCount> listed{};
    auto processor = makeProcessor();
    for (const ParamIndex i : kSnapshotParams) {
        REQUIRE_FALSE(listed[indexOf(i)]);
        listed[indexOf(i)] = true;
        REQUIRE(processor->parameters().getParameter(kParamIds[indexOf(i)]) != nullptr);
    }
}

TEST_CASE("plugin: a snapshot keeps every sound value and Extra string exactly through the state node", "[plugin][snapshot][state]") {
    Snapshot stored;
    stored.values = distinctValues();
    stored.extra = withCustomSpeaker(stored.extra, bw::presets::defaultConfig().speaker);
    stored.extra.customDriversJson = R"([{"x": 0.1, "y": 0.2, "mounting": "rear"}])";
    stored.extra.environmentJson = R"({"temperatureC": 30.0, "staticPressure": 101000.0})";
    stored.extra.modelOptionsJson = R"({"cavitySwitchHz": 150.0, "maxCavityModes": 40})";

    SnapshotBank bank;
    bank.slots[slotIndex(SnapshotSlot::B)] = stored;
    bank.active = SnapshotSlot::B;
    const juce::ValueTree node = writeExtraTree(ExtraState{}, bank);

    std::vector<std::string> warnings;
    const SnapshotBank back = readSnapshotBank(node, SnapshotValues{}, warnings);
    REQUIRE(warnings.empty());
    REQUIRE(back.active == SnapshotSlot::B);
    REQUIRE_FALSE(back.slots[slotIndex(SnapshotSlot::A)].has_value());
    REQUIRE(back.slots[slotIndex(SnapshotSlot::B)].has_value());
    const Snapshot& got = *back.slots[slotIndex(SnapshotSlot::B)];
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        INFO(kParamIds[indexOf(kSnapshotParams[k])]);
        REQUIRE(got.values[k] == stored.values[k]);  // exact: a stored value reads back as the same float
    }
    REQUIRE(got.extra.customSpeakerJson == stored.extra.customSpeakerJson);
    REQUIRE(got.extra.customDriversJson == stored.extra.customDriversJson);
    REQUIRE(got.extra.environmentJson == stored.extra.environmentJson);
    REQUIRE(got.extra.modelOptionsJson == stored.extra.modelOptionsJson);
}

TEST_CASE("plugin: a save and a load keep both snapshot slots and the active one", "[plugin][snapshot][state]") {
    auto source = makePrepared();
    setParameter(*source, "width", 40.0f);
    REQUIRE(source->storeSnapshot(SnapshotSlot::A).ok);
    setParameter(*source, "width", 30.0f);
    REQUIRE(source->storeSnapshot(SnapshotSlot::B).ok);  // B is now the active slot
    juce::MemoryBlock state;
    source->getStateInformation(state);

    auto loaded = makePrepared();
    loaded->setStateInformation(state.getData(), static_cast<int>(state.getSize()));
    const SnapshotStatus status = loaded->snapshotStatus();
    REQUIRE(status.filled[slotIndex(SnapshotSlot::A)]);
    REQUIRE(status.filled[slotIndex(SnapshotSlot::B)]);
    REQUIRE(status.active == SnapshotSlot::B);
    REQUIRE_FALSE(status.differs);

    // Each slot holds its own sound.
    REQUIRE(loaded->recallSnapshot(SnapshotSlot::A).ok);
    REQUIRE(rawValue(*loaded, "width") == Catch::Approx(40.0f));
    REQUIRE(loaded->recallSnapshot(SnapshotSlot::B).ok);
    REQUIRE(rawValue(*loaded, "width") == Catch::Approx(30.0f));
}

TEST_CASE("plugin: a stored snapshot restores every sound parameter and the Extra settings after a save and a load",
          "[plugin][snapshot][state]") {
    // The stored Extra settings: a custom environment and model options, which reach the engine configuration.
    auto source = makePrepared();
    ExtraState extra;
    extra.environmentJson = R"({"temperatureC": 30.0})";
    extra.modelOptionsJson = R"({"maxCavityModes": 40})";
    juce::ValueTree start("PARAMETERS");
    start.appendChild(writeExtraTree(extra), nullptr);
    const juce::MemoryBlock startBlock = toBlock(start);
    source->setStateInformation(startBlock.getData(), static_cast<int>(startBlock.getSize()));

    for (const auto& s : nonDefaultSettings()) setParameter(*source, s.id, s.value);
    for (const ParamIndex i : kSnapshotParams) {
        const auto* p = source->parameters().getParameter(kParamIds[indexOf(i)]);
        INFO(kParamIds[indexOf(i)]);
        REQUIRE(p->getValue() != p->getDefaultValue());  // the sound is not the default, so the recall has something to restore
    }
    REQUIRE(source->storeSnapshot(SnapshotSlot::A).ok);
    juce::MemoryBlock saved;
    source->getStateInformation(saved);

    // The same state with the Extra environment changed after the snapshot was stored: the recall has to bring it back.
    const std::unique_ptr<juce::XmlElement> xml(
        juce::AudioProcessor::getXmlFromBinary(saved.getData(), static_cast<int>(saved.getSize())));
    REQUIRE(xml != nullptr);
    juce::ValueTree tree = juce::ValueTree::fromXml(*xml);
    juce::ValueTree savedExtra = tree.getChildWithName(kExtraNodeType);
    REQUIRE(savedExtra.isValid());
    savedExtra.setProperty("environmentJson", juce::String(R"({"temperatureC": 18.0})"), nullptr);
    const juce::MemoryBlock changed = toBlock(tree);

    auto loaded = makePrepared();
    loaded->setStateInformation(changed.getData(), static_cast<int>(changed.getSize()));
    REQUIRE(loaded->snapshotStatus().filled[slotIndex(SnapshotSlot::A)]);
    REQUIRE(loaded->currentRequest().config.environment.temperatureC == Catch::Approx(18.0));

    resetSound(*loaded);
    for (const ParamIndex i : kSnapshotParams) {
        INFO(kParamIds[indexOf(i)]);
        REQUIRE(loaded->parameters().getParameter(kParamIds[indexOf(i)])->getValue() !=
                source->parameters().getParameter(kParamIds[indexOf(i)])->getValue());
    }
    REQUIRE(loaded->recallSnapshot(SnapshotSlot::A).ok);

    // All the sound parameters are back where they were stored. mix, outputGain and bypass were never reset, so the recall
    // left them at the values they had when the state was loaded, which are the non-default ones checked here.
    for (const auto& s : nonDefaultSettings()) {
        INFO(s.id);
        REQUIRE(rawValue(*loaded, s.id) == Catch::Approx(s.value).margin(1e-4f));
    }
    REQUIRE(loaded->currentRequest().config.environment.temperatureC == Catch::Approx(30.0));
    REQUIRE(loaded->currentRequest().config.model.maxCavityModes == 40);
}

TEST_CASE("plugin: a state from before version 2 loads with both snapshot slots empty", "[plugin][snapshot][migration]") {
    SECTION("version 0 has no Extra node") {
        juce::ValueTree tree("PARAMETERS");
        const juce::MemoryBlock block = toBlock(tree);
        auto processor = makePrepared();
        processor->setStateInformation(block.getData(), static_cast<int>(block.getSize()));
        const SnapshotStatus status = processor->snapshotStatus();
        REQUIRE_FALSE(status.active.has_value());
        REQUIRE_FALSE(status.filled[slotIndex(SnapshotSlot::A)]);
        REQUIRE_FALSE(status.filled[slotIndex(SnapshotSlot::B)]);
    }

    SECTION("version 1 has an Extra node, and a snapshot node that version 1 never wrote is ignored") {
        SnapshotBank bank;
        Snapshot stored;
        stored.values = distinctValues();
        bank.slots[slotIndex(SnapshotSlot::A)] = stored;
        bank.active = SnapshotSlot::A;
        ExtraState extra;
        extra.environmentJson = R"({"temperatureC": 30.0})";
        juce::ValueTree node = writeExtraTree(extra, bank);
        node.setProperty("stateVersion", 1, nullptr);

        std::vector<std::string> warnings;
        const SnapshotBank back = readSnapshotBank(node, SnapshotValues{}, warnings);
        REQUIRE(warnings.empty());
        REQUIRE_FALSE(back.slots[slotIndex(SnapshotSlot::A)].has_value());
        REQUIRE_FALSE(back.slots[slotIndex(SnapshotSlot::B)].has_value());
        REQUIRE_FALSE(back.active.has_value());

        juce::ValueTree tree("PARAMETERS");
        tree.appendChild(node, nullptr);
        const juce::MemoryBlock block = toBlock(tree);
        auto processor = makePrepared();
        processor->setStateInformation(block.getData(), static_cast<int>(block.getSize()));
        const SnapshotStatus status = processor->snapshotStatus();
        REQUIRE_FALSE(status.active.has_value());
        REQUIRE_FALSE(status.filled[slotIndex(SnapshotSlot::A)]);
        REQUIRE(processor->currentRequest().config.environment.temperatureC == Catch::Approx(30.0));  // the settings still load
        REQUIRE_FALSE(processor->recallSnapshot(SnapshotSlot::A).ok);                                  // and no slot is filled
    }
}

TEST_CASE("plugin: a corrupt snapshot value keeps its default or is clamped, and the rest of the bank still loads",
          "[plugin][snapshot][state]") {
    Snapshot first;
    first.values = distinctValues();
    Snapshot second;
    second.values = distinctValues();
    SnapshotBank bank;
    bank.slots[slotIndex(SnapshotSlot::A)] = first;
    bank.slots[slotIndex(SnapshotSlot::B)] = second;
    bank.active = SnapshotSlot::B;
    juce::ValueTree extra = writeExtraTree(ExtraState{}, bank);

    // Slot A: a width that is not a number, a height above 1, and a parameter that does not exist.
    juce::ValueTree aNode = snapshotNode(extra, "A");
    juce::ValueTree width = paramNode(aNode, "width");
    juce::ValueTree height = paramNode(aNode, "height");
    REQUIRE(width.isValid());
    REQUIRE(height.isValid());
    width.setProperty("value", "oops", nullptr);
    height.setProperty("value", "1.5", nullptr);
    juce::ValueTree bogus(kSnapshotParamNodeType);
    bogus.setProperty("id", "bogus", nullptr);
    bogus.setProperty("value", "0.5", nullptr);
    aNode.appendChild(bogus, nullptr);

    // Slot B: settings JSON that does not parse.
    juce::ValueTree bNode = snapshotNode(extra, "B");
    bNode.setProperty("environmentJson", "{not json", nullptr);

    SnapshotValues defaults{};
    defaults.fill(0.5f);
    std::vector<std::string> warnings;
    const SnapshotBank back = readSnapshotBank(extra, defaults, warnings);
    REQUIRE(back.slots[slotIndex(SnapshotSlot::A)].has_value());
    REQUIRE(back.slots[slotIndex(SnapshotSlot::B)].has_value());
    REQUIRE(back.active == SnapshotSlot::B);
    const Snapshot& loadedA = *back.slots[slotIndex(SnapshotSlot::A)];
    REQUIRE(loadedA.values[snapshotIndex(ParamIndex::width)] == 0.5f);   // not a number: the default
    REQUIRE(loadedA.values[snapshotIndex(ParamIndex::height)] == 1.0f);  // above 1: clamped to 1
    REQUIRE(loadedA.values[snapshotIndex(ParamIndex::depth)] == first.values[snapshotIndex(ParamIndex::depth)]);
    const Snapshot& loadedB = *back.slots[slotIndex(SnapshotSlot::B)];
    REQUIRE(loadedB.values == second.values);
    REQUIRE(loadedB.extra.environmentJson == "{not json");  // kept as written; reported again whenever it is used
    REQUIRE(warnings.size() == 4);

    // Through a state, the same bank loads the same way, and each slot is still usable.
    juce::ValueTree tree("PARAMETERS");
    tree.appendChild(extra, nullptr);
    const juce::MemoryBlock block = toBlock(tree);
    auto loaded = makePrepared();
    loaded->setStateInformation(block.getData(), static_cast<int>(block.getSize()));
    const SnapshotStatus status = loaded->snapshotStatus();
    REQUIRE(status.filled[slotIndex(SnapshotSlot::A)]);
    REQUIRE(status.filled[slotIndex(SnapshotSlot::B)]);
    REQUIRE(status.active == SnapshotSlot::B);
    REQUIRE(loaded->recallSnapshot(SnapshotSlot::A).ok);
}

TEST_CASE("plugin: a bad slot name, a repeated slot and an active slot with nothing stored are skipped with a warning",
          "[plugin][snapshot][state]") {
    Snapshot stored;
    stored.values = distinctValues();
    SnapshotBank bank;
    bank.slots[slotIndex(SnapshotSlot::B)] = stored;
    juce::ValueTree extra = writeExtraTree(ExtraState{}, bank);

    // A snapshot in a slot called C, a second B with other settings, and an active slot that names C.
    juce::ValueTree unknown = snapshotNode(extra, "B").createCopy();
    unknown.setProperty("slot", "C", nullptr);
    extra.appendChild(unknown, nullptr);
    juce::ValueTree repeated = snapshotNode(extra, "B").createCopy();
    repeated.setProperty("environmentJson", "{\"temperatureC\": 99.0}", nullptr);
    extra.appendChild(repeated, nullptr);
    extra.setProperty("activeSnapshot", "C", nullptr);

    std::vector<std::string> warnings;
    const SnapshotBank back = readSnapshotBank(extra, SnapshotValues{}, warnings);
    REQUIRE_FALSE(back.slots[slotIndex(SnapshotSlot::A)].has_value());
    REQUIRE(back.slots[slotIndex(SnapshotSlot::B)].has_value());
    REQUIRE(back.slots[slotIndex(SnapshotSlot::B)]->extra.environmentJson.empty());  // the first B is the one kept
    REQUIRE_FALSE(back.active.has_value());
    REQUIRE(warnings.size() == 3);
}

namespace {

// The parameters that stateVersion 3 added (PARAMS.md §2): the slanted layout's angle and the panel settings.
const std::array<const char*, 5> kVersionThreeParams{{"slantAngle", "enablePanels", "panelMaterial", "tolex", "panelBoundary"}};

// Removes the entries of the parameters in `ids` from `node` and from everything below it: the PARAM children of the parameter tree
// and the Param children of the snapshots. What is left is a state as a version 2 build wrote it, which has none of them.
void dropParameterEntries(juce::ValueTree& node, const std::array<const char*, 5>& ids) {
    for (int i = node.getNumChildren() - 1; i >= 0; --i) {
        juce::ValueTree child = node.getChild(i);
        if (child.hasType("PARAM") || child.hasType(kSnapshotParamNodeType)) {
            const juce::String id = child.getProperty("id").toString();
            for (const char* name : ids) {
                if (id == juce::String(name)) {
                    node.removeChild(i, nullptr);
                    break;
                }
            }
        } else {
            dropParameterEntries(child, ids);
        }
    }
}

// Whether the processor saves a program attribute in its Extra node (PARAMS.md §2).
bool savesProgram(BoxwrightProcessor& processor) {
    juce::MemoryBlock saved;
    processor.getStateInformation(saved);
    const std::unique_ptr<juce::XmlElement> xml(
        juce::AudioProcessor::getXmlFromBinary(saved.getData(), static_cast<int>(saved.getSize())));
    REQUIRE(xml != nullptr);
    const juce::XmlElement* extra = xml->getChildByName(kExtraNodeType);
    REQUIRE(extra != nullptr);
    return extra->hasAttribute("program");
}

}  // namespace

TEST_CASE("plugin: a version 2 state loads its parameters, and the five version 3 ones take their defaults",
          "[plugin][state][migration]") {
    // Version 2 predates the slanted layout's angle and the panel settings (PARAMS.md §2), so its state and its snapshot have no
    // entries for them.
    auto source = makePrepared();
    for (const auto& s : nonDefaultSettings()) setParameter(*source, s.id, s.value);
    REQUIRE(source->storeSnapshot(SnapshotSlot::A).ok);
    juce::MemoryBlock state;
    source->getStateInformation(state);
    const std::unique_ptr<juce::XmlElement> xml(
        juce::AudioProcessor::getXmlFromBinary(state.getData(), static_cast<int>(state.getSize())));
    REQUIRE(xml != nullptr);
    juce::ValueTree tree = juce::ValueTree::fromXml(*xml);
    dropParameterEntries(tree, kVersionThreeParams);
    juce::ValueTree extraNode = tree.getChildWithName(kExtraNodeType);
    REQUIRE(extraNode.isValid());
    extraNode.setProperty("stateVersion", 2, nullptr);
    const juce::MemoryBlock old = toBlock(tree);

    // The processor the old state loads into has the five away from their defaults, so the defaults are what it shows afterwards.
    auto loaded = makePrepared();
    setParameter(*loaded, "slantAngle", 30.0f);
    setParameter(*loaded, "enablePanels", 1.0f);
    setParameter(*loaded, "panelMaterial", 2.0f);
    setParameter(*loaded, "tolex", 0.0f);
    setParameter(*loaded, "panelBoundary", 1.0f);
    loaded->setStateInformation(old.getData(), static_cast<int>(old.getSize()));

    REQUIRE(rawValue(*loaded, "layout") == Catch::Approx(2.0f));
    REQUIRE(rawValue(*loaded, "width") == Catch::Approx(76.0f));  // the parameters the state has load as stored
    REQUIRE(rawValue(*loaded, "slantAngle") == 0.0f);
    REQUIRE(rawValue(*loaded, "enablePanels") == 0.0f);
    REQUIRE(rawValue(*loaded, "panelMaterial") == 0.0f);
    REQUIRE(rawValue(*loaded, "tolex") == 1.0f);
    REQUIRE(rawValue(*loaded, "panelBoundary") == 0.0f);

    // The snapshot has no entries for them either, so recalling it sets them to their defaults and keeps the rest.
    REQUIRE(loaded->snapshotStatus().filled[slotIndex(SnapshotSlot::A)]);
    REQUIRE(loaded->recallSnapshot(SnapshotSlot::A).ok);
    REQUIRE(rawValue(*loaded, "slantAngle") == 0.0f);
    REQUIRE(rawValue(*loaded, "panelMaterial") == 0.0f);
    REQUIRE(rawValue(*loaded, "width") == Catch::Approx(76.0f));

    // A version 2 bank is not reported for them, since they are expected to be absent (readSnapshotBank).
    std::vector<std::string> warnings;
    const juce::ValueTree oldExtra = tree.getChildWithName(kExtraNodeType);
    static_cast<void>(readSnapshotBank(oldExtra, SnapshotValues{}, warnings));
    REQUIRE(warnings.empty());

    // A state with no program attribute loads with no preset loaded, and saving it again writes none.
    CHECK(loaded->getCurrentProgram() == 0);
    CHECK_FALSE(savesProgram(*loaded));
}

TEST_CASE("plugin: a snapshot without the five version 3 parameters is reported only in a version 3 state",
          "[plugin][snapshot][migration]") {
    Snapshot stored;
    stored.values = distinctValues();
    SnapshotBank bank;
    bank.slots[slotIndex(SnapshotSlot::A)] = stored;
    bank.active = SnapshotSlot::A;
    juce::ValueTree node = writeExtraTree(ExtraState{}, bank);
    juce::ValueTree aNode = snapshotNode(node, "A");
    REQUIRE(aNode.isValid());
    for (const char* id : kVersionThreeParams) {
        const juce::ValueTree param = paramNode(aNode, id);
        REQUIRE(param.isValid());
        aNode.removeChild(aNode.indexOf(param), nullptr);
    }

    node.setProperty("stateVersion", 2, nullptr);
    std::vector<std::string> older;
    const SnapshotBank olderBank = readSnapshotBank(node, SnapshotValues{}, older);
    REQUIRE(older.empty());
    REQUIRE(olderBank.slots[slotIndex(SnapshotSlot::A)].has_value());

    node.setProperty("stateVersion", kStateVersion, nullptr);
    std::vector<std::string> current;
    const SnapshotBank currentBank = readSnapshotBank(node, SnapshotValues{}, current);
    REQUIRE(current.size() == 1);  // one message for the snapshot, which counts the parameters missing
    REQUIRE(current[0].find("5 parameter(s) missing") != std::string::npos);
    REQUIRE(currentBank.slots[slotIndex(SnapshotSlot::A)].has_value());
}

TEST_CASE("plugin: a version 2 snapshot stores the layout on five choices, and it is read on the six-choice scale",
          "[plugin][snapshot][migration]") {
    // Version 2 divided the layout index by 4 (five choices). Version 3 has six choices, so the same index is divided by 5
    // (PARAMS.md §5). Each version 2 value is read as the version 3 value of the same index.
    struct Case {
        const char* stored;  // what version 2 wrote
        float expected;      // the version 3 value of the same index
    };
    const std::array<Case, 5> cases{{{"0", 0.0f}, {"0.25", 0.2f}, {"0.5", 0.4f}, {"0.75", 0.6f}, {"1", 0.8f}}};
    const std::size_t layoutK = snapshotIndex(ParamIndex::layout);
    REQUIRE(layoutK < kSnapshotParamCount);
    for (const Case& c : cases) {
        Snapshot stored;
        stored.values = distinctValues();
        SnapshotBank bank;
        bank.slots[slotIndex(SnapshotSlot::A)] = stored;
        juce::ValueTree node = writeExtraTree(ExtraState{}, bank);
        juce::ValueTree layout = paramNode(snapshotNode(node, "A"), "layout");
        REQUIRE(layout.isValid());
        layout.setProperty("value", c.stored, nullptr);
        node.setProperty("stateVersion", 2, nullptr);

        std::vector<std::string> warnings;
        const SnapshotBank read = readSnapshotBank(node, SnapshotValues{}, warnings);
        REQUIRE(read.slots[slotIndex(SnapshotSlot::A)].has_value());
        CHECK(read.slots[slotIndex(SnapshotSlot::A)]->values[layoutK] == Catch::Approx(c.expected));
        CHECK(warnings.empty());
    }

    // A version 3 value is already on the six-choice scale, so it is not converted again: 0.6 is index 3 and stays 0.6.
    Snapshot current;
    current.values = distinctValues();
    current.values[layoutK] = 0.6f;
    SnapshotBank currentBank;
    currentBank.slots[slotIndex(SnapshotSlot::A)] = current;
    const juce::ValueTree currentNode = writeExtraTree(ExtraState{}, currentBank);
    std::vector<std::string> currentWarnings;
    const SnapshotBank currentRead = readSnapshotBank(currentNode, SnapshotValues{}, currentWarnings);
    REQUIRE(currentRead.slots[slotIndex(SnapshotSlot::A)].has_value());
    CHECK(currentRead.slots[slotIndex(SnapshotSlot::A)]->values[layoutK] == Catch::Approx(0.6f));
    CHECK(currentWarnings.empty());
}

TEST_CASE("plugin: a version 3 snapshot stores the speaker on four choices, and it is read on the five-choice scale",
          "[plugin][snapshot][migration][v30]") {
    // Version 3 divided the speaker index by 3 (three built-ins and Custom). Version 4 appended the V30-style speaker after Custom,
    // so the same index is divided by 4 (PARAMS.md §5). Custom keeps index 3, so a stored Custom (1) reads as Custom (0.75).
    struct Case {
        const char* stored;  // what version 3 wrote
        float expected;      // the version 4 value of the same index
    };
    const std::array<Case, 4> cases{{{"0", 0.0f}, {"0.3333333", 0.25f}, {"0.6666667", 0.5f}, {"1", 0.75f}}};
    const std::size_t speakerK = snapshotIndex(ParamIndex::speaker);
    REQUIRE(speakerK < kSnapshotParamCount);
    for (const Case& c : cases) {
        Snapshot stored;
        stored.values = distinctValues();
        SnapshotBank bank;
        bank.slots[slotIndex(SnapshotSlot::A)] = stored;
        juce::ValueTree node = writeExtraTree(ExtraState{}, bank);
        juce::ValueTree speaker = paramNode(snapshotNode(node, "A"), "speaker");
        REQUIRE(speaker.isValid());
        speaker.setProperty("value", c.stored, nullptr);
        node.setProperty("stateVersion", 3, nullptr);

        std::vector<std::string> warnings;
        const SnapshotBank read = readSnapshotBank(node, SnapshotValues{}, warnings);
        REQUIRE(read.slots[slotIndex(SnapshotSlot::A)].has_value());
        CHECK(read.slots[slotIndex(SnapshotSlot::A)]->values[speakerK] == Catch::Approx(c.expected));
        CHECK(warnings.empty());
    }

    // A version 4 value is already on the five-choice scale, so 0.75 (Custom) and 1 (the V30-style speaker) are not converted.
    for (const float stored : {0.75f, 1.0f}) {
        Snapshot current;
        current.values = distinctValues();
        current.values[speakerK] = stored;
        SnapshotBank currentBank;
        currentBank.slots[slotIndex(SnapshotSlot::A)] = current;
        const juce::ValueTree currentNode = writeExtraTree(ExtraState{}, currentBank);
        std::vector<std::string> currentWarnings;
        const SnapshotBank currentRead = readSnapshotBank(currentNode, SnapshotValues{}, currentWarnings);
        REQUIRE(currentRead.slots[slotIndex(SnapshotSlot::A)].has_value());
        CHECK(currentRead.slots[slotIndex(SnapshotSlot::A)]->values[speakerK] == Catch::Approx(stored));
        CHECK(currentWarnings.empty());
    }
}

TEST_CASE("plugin: a version 2 snapshot recalls the layout it stored", "[plugin][snapshot][migration]") {
    // 4x12 is index 2. Version 2 wrote it as 0.5, which reads as 0.4 on the six-choice scale and recalls as index 2. Without the
    // conversion, 0.5 would recall as index 3 (4x12 oversized).
    auto source = makePrepared();
    setParameter(*source, "layout", 2.0f);
    REQUIRE(source->storeSnapshot(SnapshotSlot::A).ok);
    juce::MemoryBlock state;
    source->getStateInformation(state);
    const std::unique_ptr<juce::XmlElement> xml(
        juce::AudioProcessor::getXmlFromBinary(state.getData(), static_cast<int>(state.getSize())));
    REQUIRE(xml != nullptr);
    juce::ValueTree tree = juce::ValueTree::fromXml(*xml);
    juce::ValueTree extraNode = tree.getChildWithName(kExtraNodeType);
    REQUIRE(extraNode.isValid());
    juce::ValueTree layout = paramNode(snapshotNode(extraNode, "A"), "layout");
    REQUIRE(layout.isValid());
    layout.setProperty("value", "0.5", nullptr);
    dropParameterEntries(tree, kVersionThreeParams);
    extraNode.setProperty("stateVersion", 2, nullptr);
    const juce::MemoryBlock old = toBlock(tree);

    auto loaded = makePrepared();
    loaded->setStateInformation(old.getData(), static_cast<int>(old.getSize()));
    setParameter(*loaded, "layout", 0.0f);  // away from the stored value, so the recall is what sets it
    REQUIRE(loaded->snapshotStatus().filled[slotIndex(SnapshotSlot::A)]);
    REQUIRE(loaded->recallSnapshot(SnapshotSlot::A).ok);
    CHECK(rawValue(*loaded, "layout") == Catch::Approx(2.0f));
}

TEST_CASE("plugin: the program attribute is a preset index, and anything else is left out with a warning",
          "[plugin][state][preset]") {
    juce::ValueTree node = writeExtraTree(ExtraState{}, SnapshotBank{}, 4);
    std::vector<std::string> warnings;
    const std::optional<int> program = readProgram(node, warnings);
    REQUIRE(program.has_value());
    CHECK(*program == 4);
    CHECK(warnings.empty());

    node.setProperty(kProgramAttribute, "two", nullptr);
    std::vector<std::string> bad;
    CHECK_FALSE(readProgram(node, bad).has_value());
    CHECK(bad.size() == 1);

    // No preset was loaded, so the attribute is absent and nothing is read.
    std::vector<std::string> none;
    CHECK_FALSE(readProgram(writeExtraTree(ExtraState{}), none).has_value());
    CHECK(none.empty());
}

TEST_CASE("plugin: a state that names no preset loads with no preset shown as loaded", "[plugin][state][preset]") {
    juce::ValueTree tree("PARAMETERS");
    tree.appendChild(writeExtraTree(ExtraState{}, SnapshotBank{}, 99), nullptr);  // the program list has nine entries, not 99
    const juce::MemoryBlock block = toBlock(tree);
    auto processor = makePrepared();
    processor->setStateInformation(block.getData(), static_cast<int>(block.getSize()));
    CHECK(processor->getCurrentProgram() == 0);
    CHECK_FALSE(savesProgram(*processor));
}
