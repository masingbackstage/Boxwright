// test_payloads.cpp: the JSON payloads of the UI events (PARAMS.md §4), the status rules, and the Extra state (PARAMS.md §2).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <vector>

#include "EventPayloads.hpp"
#include "ExtraState.hpp"
#include "ParamMapper.hpp"
#include "ParameterIds.hpp"
#include "boxwright/config/presets.hpp"

using namespace bw::plugin;

namespace {

double number(const juce::var& object, const char* name) {
    return static_cast<double>(object.getProperty(juce::Identifier(name), juce::var()));
}

std::string text(const juce::var& object, const char* name) {
    return object.getProperty(juce::Identifier(name), juce::var()).toString().toStdString();
}

}  // namespace

TEST_CASE("plugin: status is invalid when errors exist, generating while a build runs, idle otherwise", "[plugin][payloads]") {
    const bw::CabinetConfig config = bw::presets::defaultConfig();
    REQUIRE(makeStatus(config, {}, false).state == "idle");
    REQUIRE(makeStatus(config, {}, true).state == "generating");

    // Errors win over a running build: the page must show the problem, not a spinner.
    const StatusInfo bad = makeStatus(config, {"width too small"}, true);
    REQUIRE(bad.state == "invalid");
    REQUIRE(bad.errors.size() == 1);

    const StatusInfo names = makeStatus(config, {}, false);
    REQUIRE(names.speakerName == config.speaker.name);
    REQUIRE(names.micName == config.mic.model.name);
}

TEST_CASE("plugin: display decimation keeps exact samples at a constant stride, within the display limit", "[plugin][payloads]") {
    std::vector<float> samples(10000);
    for (std::size_t i = 0; i < samples.size(); ++i) samples[i] = static_cast<float>(i);
    const std::vector<float> points = decimateForDisplay(samples);

    REQUIRE(points.size() <= kMaxDisplayPoints);
    REQUIRE(points.size() > 1);
    REQUIRE(points.front() == 0.0f);
    // Each point is an exact sample of the IR (no averaging), and the stride between points is constant.
    const float stride = points[1] - points[0];
    REQUIRE(stride >= 1.0f);
    for (std::size_t k = 1; k < points.size(); ++k) REQUIRE(points[k] - points[k - 1] == stride);
}

TEST_CASE("plugin: a short IR is shown in full by the display decimation", "[plugin][payloads]") {
    const std::vector<float> small = {0.5f, -0.25f, 0.125f};
    REQUIRE(decimateForDisplay(small) == small);
}

TEST_CASE("plugin: the ir event carries the generation, the rate and at most the display limit", "[plugin][payloads]") {
    const std::vector<float> samples(5000, 0.25f);
    const juce::var payload = irPayload(samples, 48000.0, 7);
    REQUIRE(number(payload, "generation") == 7.0);
    REQUIRE(number(payload, "sampleRate") == 48000.0);
    const juce::Array<juce::var>* points = payload.getProperty(juce::Identifier("samples"), juce::var()).getArray();
    REQUIRE(points != nullptr);
    REQUIRE(points->size() <= static_cast<int>(kMaxDisplayPoints));
}

TEST_CASE("plugin: the diagnostics event names every field of PARAMS.md section 4", "[plugin][payloads]") {
    const bw::IrResult result{};
    const juce::var payload = diagnosticsPayload(result, 3);
    for (const char* name : {"generation", "generateMs", "fc", "Qtc", "frontCavityHz", "openingResonanceHz", "netVolumeL",
                             "complianceM3PerPa", "bulkDelayMs", "nfft", "tailResidualDb", "truncatedEnergyDb",
                             "appliedGainDb", "cavityModes", "coneModesHz", "response", "impedance", "warnings"}) {
        INFO(name);
        REQUIRE(payload.hasProperty(juce::Identifier(name)));
    }
    REQUIRE(number(payload, "generation") == 3.0);
}

TEST_CASE("plugin: the geometry event is in metres for the default cabinet", "[plugin][payloads]") {
    // The mapped default is what the UI shows: the driver placements come from the layout (PARAMS.md §3).
    const juce::var geometry = geometryPayload(mapToConfig(ParamValues{}, ParsedExtra{}).config);
    REQUIRE(number(geometry, "width") == Catch::Approx(0.51));
    REQUIRE(number(geometry, "height") == Catch::Approx(0.46));
    REQUIRE(number(geometry, "depth") == Catch::Approx(0.27));
    REQUIRE(text(geometry, "backType") == "closed");
    REQUIRE(text(geometry, "mounting") == "rear");
    const juce::Array<juce::var>* drivers = geometry.getProperty(juce::Identifier("drivers"), juce::var()).getArray();
    REQUIRE(drivers != nullptr);
    REQUIRE(drivers->size() == 1);
}

TEST_CASE("plugin: the geometry event of the slanted layout gives the hinge, and tilts only the drivers above it",
          "[plugin][payloads][slant]") {
    // MODEL §5.6.1: the upper baffle turns about y = H/2 by slantAngle. A driver above the hinge sits at z = -(y - H/2) tan(theta)
    // with its axis tilted by theta, and a driver below it stays on the flat front plane (z = 0, no tilt).
    const std::vector<bw::presets::CabinetPreset> cabinets = bw::presets::builtinCabinets();
    const auto slantedPreset = std::find_if(cabinets.begin(), cabinets.end(), [](const bw::presets::CabinetPreset& p) {
        return p.id == "generic-4x12-slant-closed";
    });
    REQUIRE(slantedPreset != cabinets.end());
    const bw::CabinetConfig& slanted = slantedPreset->config;

    const juce::var geometry = geometryPayload(slanted);
    const double theta = slanted.cabinet.slantAngleDeg * std::numbers::pi / 180.0;
    REQUIRE(number(geometry, "slantAngle") == Catch::Approx(slanted.cabinet.slantAngleDeg));
    const double hingeY = number(geometry, "hingeY");
    REQUIRE(hingeY == Catch::Approx(0.5 * number(geometry, "height")));

    const juce::Array<juce::var>* drivers = geometry.getProperty(juce::Identifier("drivers"), juce::var()).getArray();
    REQUIRE(drivers != nullptr);
    int above = 0;
    int below = 0;
    for (const juce::var& driver : *drivers) {
        const double y = number(driver, "y");
        if (y >= hingeY) {
            ++above;
            REQUIRE(number(driver, "tilt") == Catch::Approx(slanted.cabinet.slantAngleDeg));
            REQUIRE(number(driver, "frontZ") == Catch::Approx(-(y - hingeY) * std::tan(theta)).margin(1e-9));
        } else {
            ++below;
            REQUIRE(number(driver, "tilt") == 0.0);
            REQUIRE(number(driver, "frontZ") == 0.0);
        }
    }
    CHECK(above > 0);
    CHECK(below > 0);

    // A flat cabinet has no slant: the angle is 0 and every driver is on the flat front plane.
    const juce::var flat = geometryPayload(bw::presets::defaultConfig());
    CHECK(number(flat, "slantAngle") == 0.0);
    const juce::Array<juce::var>* flatDrivers = flat.getProperty(juce::Identifier("drivers"), juce::var()).getArray();
    REQUIRE(flatDrivers != nullptr);
    for (const juce::var& driver : *flatDrivers) {
        CHECK(number(driver, "tilt") == 0.0);
        CHECK(number(driver, "frontZ") == 0.0);
    }
}

TEST_CASE("plugin: the status event names the state, speaker and microphone", "[plugin][payloads]") {
    const bw::CabinetConfig config = bw::presets::defaultConfig();
    const juce::var payload = statusPayload(makeStatus(config, {}, false));
    REQUIRE(text(payload, "state") == "idle");
    REQUIRE(text(payload, "speakerName") == config.speaker.name);
    REQUIRE(text(payload, "micName") == config.mic.model.name);
    const juce::Array<juce::var>* errors = payload.getProperty(juce::Identifier("errors"), juce::var()).getArray();
    REQUIRE(errors != nullptr);
    REQUIRE(errors->isEmpty());
}

TEST_CASE("plugin: the extra state survives a write and a read", "[plugin][payloads][state]") {
    ExtraState state;
    state.customSpeakerJson = "{\"id\":\"custom\"}";
    state.customDriversJson = "[]";
    state.environmentJson = "{\"temperatureC\":18}";
    state.modelOptionsJson = "{}";

    const juce::ValueTree tree = writeExtraTree(state);
    REQUIRE(tree.getType().toString() == juce::String(kExtraNodeType));
    REQUIRE(static_cast<int>(tree.getProperty(juce::Identifier("stateVersion"))) == kStateVersion);

    std::vector<std::string> warnings;
    const ExtraState back = readExtraTree(tree, warnings);
    REQUIRE(back.customSpeakerJson == state.customSpeakerJson);
    REQUIRE(back.customDriversJson == state.customDriversJson);
    REQUIRE(back.environmentJson == state.environmentJson);
    REQUIRE(back.modelOptionsJson == state.modelOptionsJson);
    REQUIRE(warnings.empty());
}

TEST_CASE("plugin: a missing Extra node reads as the defaults, and a newer version warns", "[plugin][payloads][state]") {
    std::vector<std::string> warnings;
    const ExtraState empty = readExtraTree(juce::ValueTree(), warnings);
    REQUIRE(empty.customSpeakerJson.empty());
    REQUIRE(empty.environmentJson.empty());

    ExtraState newer;
    migrateExtraState(kStateVersion + 1, newer, warnings);
    REQUIRE_FALSE(warnings.empty());
}

TEST_CASE("plugin: an unparsable custom speaker is reported as an error", "[plugin][payloads][state]") {
    ExtraState state;
    state.customSpeakerJson = "{not json";
    const ParsedExtra parsed = parseExtra(state);
    REQUIRE_FALSE(parsed.customSpeakerErrors.empty());

    const ParsedExtra none = parseExtra(ExtraState{});
    REQUIRE(none.customSpeakerErrors.empty());
    REQUIRE(none.customDriverErrors.empty());
    REQUIRE_FALSE(none.hasCustomSpeaker);
}

TEST_CASE("plugin: the snapshots event names the active slot, the filled slots and whether the sound differs", "[plugin][snapshot][payloads]") {
    SnapshotStatus status;
    status.active = SnapshotSlot::B;
    status.filled = {true, true};
    status.differs = true;
    const juce::var payload = snapshotsPayload(status);
    REQUIRE(text(payload, "active") == "B");
    REQUIRE(payload.getProperty(juce::Identifier("differs"), juce::var()).isBool());
    REQUIRE(static_cast<bool>(payload.getProperty(juce::Identifier("differs"), juce::var())));
    const juce::var filled = payload.getProperty(juce::Identifier("filled"), juce::var());
    REQUIRE(filled.getProperty(juce::Identifier("A"), juce::var()).isBool());
    REQUIRE(static_cast<bool>(filled.getProperty(juce::Identifier("A"), juce::var())));
    REQUIRE(static_cast<bool>(filled.getProperty(juce::Identifier("B"), juce::var())));

    // Nothing active: "active" is JSON null, and an empty slot reads as false.
    SnapshotStatus none;
    none.filled = {false, true};
    const juce::var empty = snapshotsPayload(none);
    REQUIRE(empty.hasProperty(juce::Identifier("active")));
    REQUIRE(empty.getProperty(juce::Identifier("active"), juce::var(1)).isVoid());
    REQUIRE_FALSE(static_cast<bool>(empty.getProperty(juce::Identifier("differs"), juce::var(true))));
    REQUIRE_FALSE(static_cast<bool>(
        empty.getProperty(juce::Identifier("filled"), juce::var()).getProperty(juce::Identifier("A"), juce::var(true))));
    REQUIRE(juce::JSON::toString(empty, true).contains("null"));
    REQUIRE_FALSE(juce::JSON::toString(payload, true).contains("null"));
}
