// test_presets.cpp: the factory presets (PARAMS.md §4). The built-in cabinet presets are the program list. A load sets the cabinet
// group, one gesture per parameter as a snapshot recall does, and asks the worker for one IR. The program index follows a load, a
// refused index changes nothing, the presets event lists the programs, and snapshots and state keep working around a load. The
// program index is saved with the state (PARAMS.md §2). The mapping from a preset to parameter values is pure (ParamMapper.hpp),
// so it is tested without a processor.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <thread>
#include <vector>

#include "BoxwrightProcessor.hpp"
#include "ExtraState.hpp"
#include "ParamMapper.hpp"
#include "ParameterIds.hpp"
#include "boxwright/config/presets.hpp"
#include "test_support.hpp"

using namespace bw::plugin;
using namespace bw::plugin::testing;
using Catch::Matchers::WithinAbs;

namespace {

// Parameters are floats in UI units (cm, mm, %), so a length survives the round trip to within about 1e-8 m. This tolerance is one
// micrometre: float rounding, not a physics tolerance.
constexpr double kTolerance = 1e-6;

// A processor with stub engines, prepared the way a host prepares it: 48 kHz and 512-sample blocks.
struct Harness {
    std::shared_ptr<GeneratorLog> log = std::make_shared<GeneratorLog>();
    BoxwrightProcessor processor{stubFactory(log)};
    Harness() { processor.prepareToPlay(48000.0, 512); }
};

// The processor's program list: the default configuration at 0, then the built-in cabinets (BoxwrightProcessor constructor).
std::vector<bw::presets::CabinetPreset> cabinets() {
    std::vector<bw::presets::CabinetPreset> list;
    bw::presets::CabinetPreset initial;
    initial.id = "default";
    initial.name = "Default (1x12 closed, generic / approximated)";
    initial.config = bw::presets::defaultConfig();
    list.push_back(std::move(initial));
    for (auto& preset : bw::presets::builtinCabinets()) list.push_back(std::move(preset));
    return list;
}

// Runs audio blocks and drains the builds until `done` holds. The audio side installs a queued IR only inside processBlock.
void pumpUntil(BoxwrightProcessor& processor, const std::function<bool()>& done) {
    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    REQUIRE(waitFor([&] {
        buffer.clear();
        processor.processBlock(buffer, midi);
        processor.drainOutcomes();
        return done();
    }));
}

// Submits the current parameters and waits until the audio side plays the IR built for them. The timer does not run in unit
// tests, so the submit is explicit, as in test_processor.cpp.
void buildCurrent(BoxwrightProcessor& processor) {
    processor.refreshNow();
    pumpUntil(processor, [&] { return processor.installedHash() == processor.currentRequest().hash; });
}

// Runs audio blocks and drains the outcomes for `duration` with nothing changed, so a build that was asked for has time to finish.
void settle(BoxwrightProcessor& processor, std::chrono::milliseconds duration) {
    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    const auto end = std::chrono::steady_clock::now() + duration;
    while (std::chrono::steady_clock::now() < end) {
        buffer.clear();
        processor.processBlock(buffer, midi);
        processor.drainOutcomes();
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
}

// The hash of the configuration the stub engine built last, or 0 before any build.
std::uint64_t lastBuiltHash(GeneratorLog& log) {
    std::lock_guard<std::mutex> lock(log.mutex);
    return log.hashes.empty() ? 0 : log.hashes.back();
}

// The event with this name in a batch, or null when the batch has none.
const PendingEvent* findEvent(const std::vector<PendingEvent>& events, const char* name) {
    for (const PendingEvent& event : events) {
        if (event.name == juce::Identifier(name)) return &event;
    }
    return nullptr;
}

// Whether one of the messages contains `text`.
bool mentions(const std::vector<std::string>& messages, const char* text) {
    for (const std::string& message : messages) {
        if (message.find(text) != std::string::npos) return true;
    }
    return false;
}

// The cabinet group of `actual` against `expected`, to float precision. Every field a preset sets is compared.
void requireCabinetMatches(const bw::CabinetConfig& actual, const bw::CabinetConfig& expected) {
    const bw::Cabinet& a = actual.cabinet;
    const bw::Cabinet& e = expected.cabinet;
    CHECK(a.layout == e.layout);
    CHECK(a.backType == e.backType);
    CHECK(a.grilleCloth == e.grilleCloth);
    CHECK_THAT(a.slantAngleDeg, WithinAbs(e.slantAngleDeg, kTolerance));
    CHECK(a.materialId == e.materialId);
    CHECK(a.tolex == e.tolex);
    CHECK(a.panelBoundary == e.panelBoundary);
    CHECK(actual.model.enablePanels == expected.model.enablePanels);
    CHECK_THAT(a.width, WithinAbs(e.width, kTolerance));
    CHECK_THAT(a.height, WithinAbs(e.height, kTolerance));
    CHECK_THAT(a.depth, WithinAbs(e.depth, kTolerance));
    CHECK_THAT(a.wallThickness, WithinAbs(e.wallThickness, kTolerance));
    CHECK_THAT(a.baffleThickness, WithinAbs(e.baffleThickness, kTolerance));
    CHECK_THAT(a.backThickness, WithinAbs(e.backThickness, kTolerance));
    CHECK_THAT(a.liningThickness, WithinAbs(e.liningThickness, kTolerance));
    CHECK_THAT(a.liningCoverage, WithinAbs(e.liningCoverage, kTolerance));
    CHECK_THAT(a.fillFraction, WithinAbs(e.fillFraction, kTolerance));
    // The opening is only a parameter of a half-open back (PARAMS.md §1). The other backs ignore it.
    if (e.backType == bw::BackType::HalfOpen) CHECK_THAT(a.openingHeight, WithinAbs(e.openingHeight, kTolerance));
    CHECK(actual.speaker.id == expected.speaker.id);
    CHECK(actual.mounting.mounting == expected.mounting.mounting);
    CHECK_THAT(actual.mounting.cutoutRadius, WithinAbs(expected.mounting.cutoutRadius, kTolerance));
    CHECK(actual.mounting.edgeProfile == expected.mounting.edgeProfile);
    CHECK_THAT(actual.mounting.edgeSize, WithinAbs(expected.mounting.edgeSize, kTolerance));
    CHECK(actual.wiring.kind == expected.wiring.kind);
    CHECK_THAT(actual.amp.outputResistance, WithinAbs(expected.amp.outputResistance, kTolerance));
}

// Loads a state as a host does: the parameter tree with an Extra node added (the node getStateInformation writes).
void loadStateWithExtra(BoxwrightProcessor& processor, const ExtraState& extra) {
    juce::ValueTree tree = processor.parameters().copyState();
    tree.appendChild(writeExtraTree(extra), nullptr);
    const std::unique_ptr<juce::XmlElement> xml(tree.createXml());
    REQUIRE(xml != nullptr);
    juce::MemoryBlock block;
    juce::AudioProcessor::copyXmlToBinary(*xml, block);
    processor.setStateInformation(block.getData(), static_cast<int>(block.getSize()));
}

// Counts the gestures one parameter reports to its listeners, which is what a host records of each edit.
struct GestureCounter final : juce::AudioProcessorParameter::Listener {
    int starts = 0;
    int ends = 0;
    void parameterValueChanged(int, float) override {}
    void parameterGestureChanged(int, bool starting) override {
        if (starting) {
            ++starts;
        } else {
            ++ends;
        }
    }
};

}  // namespace

TEST_CASE("plugin: the program list is the built-in cabinet presets, named as they are", "[plugin][preset]") {
    Harness h;
    const std::vector<bw::presets::CabinetPreset> presets = cabinets();
    REQUIRE(h.processor.getNumPrograms() == 9);  // the default configuration and the eight built-in cabinets
    for (std::size_t i = 0; i < presets.size(); ++i) {
        INFO(presets[i].id);
        CHECK(h.processor.getProgramName(static_cast<int>(i)) == juce::String(presets[i].name));
    }
    CHECK(h.processor.getProgramName(9).isEmpty());
    CHECK(h.processor.getProgramName(-1).isEmpty());
}

TEST_CASE("plugin: a preset maps to parameter values and back, to float precision", "[plugin][preset]") {
    for (const bw::presets::CabinetPreset& preset : cabinets()) {
        INFO(preset.id);
        const MappedConfig mapped = mapToConfig(paramValuesFromConfig(preset.config), ParsedExtra{});
        requireCabinetMatches(mapped.config, preset.config);
    }
}

TEST_CASE("plugin: every cabinet preset maps to a valid configuration", "[plugin][preset]") {
    for (const bw::presets::CabinetPreset& preset : cabinets()) {
        INFO(preset.id);
        const RenderRequest request = makeRenderRequest(paramValuesFromConfig(preset.config), ParsedExtra{}, 48000.0);
        for (const std::string& error : request.errors) UNSCOPED_INFO(error);
        CHECK(request.valid());
    }
}

TEST_CASE("plugin: the cabinet group is the first twenty parameters and the five after bypass, each once", "[plugin][preset]") {
    const std::vector<std::pair<ParamIndex, float>> changes = cabinetPresetChanges(paramValuesFromConfig(cabinets()[0].config));
    REQUIRE(changes.size() == 25);
    const std::size_t firstAppended = indexOf(ParamIndex::slantAngle);
    const std::size_t lastAppended = indexOf(ParamIndex::panelBoundary);
    std::set<std::size_t> seen;
    for (const auto& change : changes) {
        const std::size_t index = indexOf(change.first);
        seen.insert(index);
        // Layout through ampOutputResistance, then the slanted angle through the panel boundary (PARAMS.md §1). Not the mic or the output.
        CHECK((index < 20 || (index >= firstAppended && index <= lastAppended)));
    }
    CHECK(seen.size() == 25);
}

TEST_CASE("plugin: loading a preset sets its cabinet parameters to float precision", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);
    const std::vector<bw::presets::CabinetPreset> presets = cabinets();
    for (std::size_t i = 0; i < presets.size(); ++i) {
        INFO(presets[i].id);
        REQUIRE(h.processor.loadPreset(static_cast<int>(i)).ok);
        requireCabinetMatches(h.processor.currentRequest().config, presets[i].config);
        CHECK(h.processor.currentRequest().valid());
    }

    // The raw parameter values are the UI units of the mapping (PARAMS.md §1), as paramValuesFromConfig gives them.
    const ParamValues expected = paramValuesFromConfig(presets[0].config);
    REQUIRE(h.processor.loadPreset(0).ok);
    CHECK_THAT(rawValue(h.processor, "width"), WithinAbs(expected.width, 1e-3));
    CHECK_THAT(rawValue(h.processor, "height"), WithinAbs(expected.height, 1e-3));
    CHECK_THAT(rawValue(h.processor, "depth"), WithinAbs(expected.depth, 1e-3));
    CHECK(rawValue(h.processor, "layout") == static_cast<float>(expected.layout));
    CHECK(rawValue(h.processor, "backType") == static_cast<float>(expected.backType));
    CHECK(rawValue(h.processor, "grilleCloth") == (expected.grilleCloth ? 1.0f : 0.0f));
}

TEST_CASE("plugin: a preset load is one gesture per cabinet parameter, as a snapshot recall is", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);

    std::array<GestureCounter, kParamCount> counters{};  // one per parameter, in ParamIndex order
    for (std::size_t i = 0; i < kParamCount; ++i) {
        auto* parameter = h.processor.parameters().getParameter(kParamIds[i]);
        REQUIRE(parameter != nullptr);
        parameter->addListener(&counters[i]);
    }
    REQUIRE(h.processor.loadPreset(5).ok);
    for (std::size_t i = 0; i < kParamCount; ++i) {
        INFO(kParamIds[i]);
        // The cabinet group gets one gesture each (the first twenty and the five after bypass). The mic, the output and the
        // bypass get none.
        const bool cabinet = i < 20 || (i >= indexOf(ParamIndex::slantAngle) && i <= indexOf(ParamIndex::panelBoundary));
        const int expected = cabinet ? 1 : 0;
        CHECK(counters[i].starts == expected);
        CHECK(counters[i].ends == expected);
    }
    for (std::size_t i = 0; i < kParamCount; ++i) {
        h.processor.parameters().getParameter(kParamIds[i])->removeListener(&counters[i]);
    }
}

TEST_CASE("plugin: a preset load asks the worker for one IR, and no more", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);
    const std::size_t before = h.log->count();

    // Twenty parameters change in one load, and the worker is asked once.
    REQUIRE(h.processor.loadPreset(3).ok);
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == h.processor.currentRequest().hash; });
    REQUIRE(h.log->count() == before + 1);
    REQUIRE(lastBuiltHash(*h.log) == h.processor.currentRequest().hash);

    settle(h.processor, std::chrono::milliseconds(50));
    REQUIRE(h.log->count() == before + 1);
}

TEST_CASE("plugin: the mic and the output keep their values across a preset load", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);
    const std::array<ParamSetting, 9> kept{{
        {"mic", 2.0f},
        {"micDistance", 7.0f},
        {"micOffsetX", -3.5f},
        {"micTilt", 20.0f},
        {"irLength", 3.0f},
        {"normalization", 2.0f},
        {"trimDelay", 0.0f},
        {"outputGain", -6.0f},
        {"mix", 40.0f},
    }};
    for (const ParamSetting& s : kept) setParameter(h.processor, s.id, s.value);
    std::array<float, 9> before{};
    for (std::size_t i = 0; i < kept.size(); ++i) before[i] = rawValue(h.processor, kept[i].id);

    REQUIRE(h.processor.loadPreset(6).ok);
    for (std::size_t i = 0; i < kept.size(); ++i) {
        INFO(kept[i].id);
        CHECK(rawValue(h.processor, kept[i].id) == before[i]);
    }
}

TEST_CASE("plugin: the program index follows a load, and setCurrentProgram loads the program it names", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);
    CHECK(h.processor.getCurrentProgram() == 0);  // nothing is loaded yet, and 0 is reported

    h.processor.setCurrentProgram(4);  // the half-open combo
    CHECK(h.processor.getCurrentProgram() == 4);
    requireCabinetMatches(h.processor.currentRequest().config, cabinets()[4].config);
    buildCurrent(h.processor);

    // The program already reported loads nothing, so a host that sets the program it restored does not undo that sound.
    const std::size_t builds = h.log->count();
    h.processor.setCurrentProgram(4);
    settle(h.processor, std::chrono::milliseconds(50));
    CHECK(h.log->count() == builds);
}

TEST_CASE("plugin: a refused program index changes nothing", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);
    setParameter(h.processor, "depth", 30.0f);
    const float depth = rawValue(h.processor, "depth");
    const std::size_t builds = h.log->count();

    CHECK_FALSE(h.processor.loadPreset(-1).ok);
    const PresetReply high = h.processor.loadPreset(9);
    CHECK_FALSE(high.ok);
    CHECK(high.index == 9);
    CHECK_FALSE(high.error.empty());
    h.processor.setCurrentProgram(9);
    h.processor.setCurrentProgram(-1);

    CHECK(rawValue(h.processor, "depth") == depth);
    CHECK(h.processor.getCurrentProgram() == 0);
    settle(h.processor, std::chrono::milliseconds(50));
    CHECK(h.log->count() == builds);
}

TEST_CASE("plugin: snapshots store, recall and compare after a preset load", "[plugin][preset][snapshot]") {
    Harness h;
    REQUIRE(h.processor.loadPreset(1).ok);
    buildCurrent(h.processor);
    REQUIRE(h.processor.storeSnapshot(SnapshotSlot::A).ok);
    REQUIRE_FALSE(h.processor.snapshotStatus().differs);

    REQUIRE(h.processor.loadPreset(5).ok);
    buildCurrent(h.processor);
    CHECK(h.processor.snapshotStatus().differs);  // the sound has moved away from the stored snapshot

    REQUIRE(h.processor.recallSnapshot(SnapshotSlot::A).ok);
    buildCurrent(h.processor);
    requireCabinetMatches(h.processor.currentRequest().config, cabinets()[1].config);
    CHECK_FALSE(h.processor.snapshotStatus().differs);
}

TEST_CASE("plugin: a preset load resets the environment and keeps the custom speaker", "[plugin][preset]") {
    Harness h;
    buildCurrent(h.processor);

    // A stored custom speaker and a non-default environment, as a state load brings them.
    bw::SpeakerPreset custom = bw::presets::builtinSpeakers()[1];
    custom.id = "custom-test-speaker";
    custom.name = "Custom test speaker";
    ExtraState extra = withCustomSpeaker(ExtraState{}, custom);
    extra.environmentJson = R"({"temperatureC": 30.0})";
    loadStateWithExtra(h.processor, extra);
    CHECK(h.processor.currentRequest().config.environment.temperatureC == Catch::Approx(30.0));

    REQUIRE(h.processor.loadPreset(4).ok);
    CHECK(h.processor.currentRequest().config.environment.temperatureC ==
          Catch::Approx(bw::presets::defaultConfig().environment.temperatureC));

    // The custom speaker is still there: the Custom choice, the last one, reaches it after the load.
    const float customChoice = static_cast<float>(speakerChoiceLabels().size() - 1);
    setParameter(h.processor, "speaker", customChoice);
    CHECK(h.processor.currentRequest().config.speaker.id == "custom-test-speaker");
}

TEST_CASE("plugin: the presets event lists the nine programs and the loaded index", "[plugin][preset]") {
    Harness h;
    REQUIRE(h.processor.loadPreset(2).ok);
    const std::vector<PendingEvent> events = h.processor.takePendingEvents();
    const PendingEvent* presets = findEvent(events, "presets");
    REQUIRE(presets != nullptr);
    CHECK(static_cast<int>(presets->payload.getProperty(juce::Identifier("loaded"), juce::var())) == 2);

    const juce::var list = presets->payload.getProperty(juce::Identifier("presets"), juce::var());
    const juce::Array<juce::var>* items = list.getArray();
    REQUIRE(items != nullptr);
    REQUIRE(items->size() == 9);
    const std::vector<bw::presets::CabinetPreset> expected = cabinets();
    for (std::size_t i = 0; i < expected.size(); ++i) {
        INFO(expected[i].id);
        const juce::var item = items->getReference(static_cast<int>(i));
        CHECK(item.getProperty(juce::Identifier("id"), juce::var()).toString() == juce::String(expected[i].id));
        CHECK(item.getProperty(juce::Identifier("name"), juce::var()).toString() == juce::String(expected[i].name));
        CHECK(static_cast<bool>(item.getProperty(juce::Identifier("generic"), juce::var())) == expected[i].generic);
    }

    // requestAllEvents makes every event due again, the presets one included.
    h.processor.requestAllEvents();
    CHECK(findEvent(h.processor.takePendingEvents(), "presets") != nullptr);
}

TEST_CASE("plugin: a state restore keeps the restored sound and the program it was loaded from", "[plugin][preset]") {
    Harness h;
    REQUIRE(h.processor.loadPreset(5).ok);
    juce::MemoryBlock state;
    h.processor.getStateInformation(state);

    setParameter(h.processor, "depth", 33.0f);  // an edit after the save, which the restore has to undo
    h.processor.setStateInformation(state.getData(), static_cast<int>(state.getSize()));

    // The program index is saved with the state (PARAMS.md §2, §4), so the restored sound reports the program it came from.
    CHECK(h.processor.getCurrentProgram() == 5);
    requireCabinetMatches(h.processor.currentRequest().config, cabinets()[5].config);
}

TEST_CASE("plugin: the program index is saved with the state and restored by a new processor", "[plugin][preset][state]") {
    Harness source;
    REQUIRE(source.processor.loadPreset(3).ok);
    juce::MemoryBlock state;
    source.processor.getStateInformation(state);

    Harness restored;  // a new processor, as a host opens a saved project
    restored.processor.setStateInformation(state.getData(), static_cast<int>(state.getSize()));
    CHECK(restored.processor.getCurrentProgram() == 3);
    requireCabinetMatches(restored.processor.currentRequest().config, cabinets()[3].config);
}

TEST_CASE("plugin: the slanted preset loads with its angle and the slanted layout", "[plugin][preset][slant]") {
    Harness h;
    buildCurrent(h.processor);
    constexpr int kSlanted = 8;  // program 0 is the default configuration, and the slanted cabinet is the last built-in one
    REQUIRE(static_cast<std::size_t>(kSlanted) + 1 == cabinets().size());
    REQUIRE(h.processor.loadPreset(kSlanted).ok);
    CHECK(rawValue(h.processor, "layout") == 5.0f);
    CHECK(rawValue(h.processor, "slantAngle") == Catch::Approx(15.0f));
    const bw::CabinetConfig config = h.processor.currentRequest().config;
    CHECK(config.cabinet.layout == bw::Layout::L4x12Slant);
    CHECK_THAT(config.cabinet.slantAngleDeg, WithinAbs(15.0, kTolerance));
    requireCabinetMatches(config, cabinets()[kSlanted].config);
    buildCurrent(h.processor);
    CHECK(h.processor.currentRequest().valid());
    CHECK(h.processor.status().errors.empty());
}

TEST_CASE("plugin: the slanted layout with an open back is refused with a message, and the last valid IR keeps playing",
          "[plugin][preset][slant]") {
    Harness h;
    REQUIRE(h.processor.loadPreset(8).ok);
    buildCurrent(h.processor);
    const std::uint64_t playing = h.processor.installedHash();

    setParameter(h.processor, "backType", 1.0f);  // Open: the slanted cabinet is closed only (MODEL §5.6.7(i))
    const RenderRequest request = h.processor.currentRequest();
    REQUIRE_FALSE(request.valid());
    CHECK(mentions(request.errors, "needs a closed back"));

    // The refused configuration is not handed to the worker. The status says why, and nothing crashes.
    h.processor.refreshNow();
    settle(h.processor, std::chrono::milliseconds(50));
    CHECK(mentions(h.processor.status().errors, "needs a closed back"));
    CHECK(h.processor.installedHash() == playing);
    CHECK(h.processor.lastValidRequest().has_value());
}

TEST_CASE("plugin: the slanted layout with panels is refused with a message", "[plugin][preset][slant][panels]") {
    Harness h;
    REQUIRE(h.processor.loadPreset(8).ok);
    buildCurrent(h.processor);

    setParameter(h.processor, "enablePanels", 1.0f);  // MODEL §5.6.7(ii): the slanted cabinet takes no panels
    const RenderRequest request = h.processor.currentRequest();
    REQUIRE_FALSE(request.valid());
    CHECK(mentions(request.errors, "does not support panels"));
    h.processor.refreshNow();
    CHECK(mentions(h.processor.status().errors, "does not support panels"));
}
