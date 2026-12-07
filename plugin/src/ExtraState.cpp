// ExtraState.cpp: the Extra node of the state XML (PARAMS.md §2). JSON is read with nlohmann::json and the core readers,
// so a state written by the plugin reads the same in the CLI.
#include "ExtraState.hpp"

#include <cstddef>
#include <exception>
#include <string>

#include <nlohmann/json.hpp>

#include "boxwright/config/json.hpp"
#include "ParameterIds.hpp"

namespace bw::plugin {
namespace {

using Json = nlohmann::json;

juce::String toJuce(const std::string& s) {
    return juce::String::fromUTF8(s.data(), static_cast<int>(s.size()));
}

std::string fromJuce(const juce::var& v) {
    return v.toString().toStdString();
}

// Parses `text`. On failure it records the message and returns null, which the callers treat as "no value".
Json parseText(const std::string& text, const char* label, std::vector<std::string>& errors) {
    try {
        return Json::parse(text);
    } catch (const std::exception& e) {
        errors.push_back(std::string(label) + ": " + e.what());
        return Json();
    }
}

// Member readers. A missing key keeps the default; a wrong type records a message.
void readDouble(const Json& j, const char* key, double& out, std::vector<std::string>& errors) {
    const auto it = j.find(key);
    if (it == j.end()) return;
    if (!it->is_number()) {
        errors.push_back(std::string(key) + " must be a number");
        return;
    }
    out = it->get<double>();
}

void readInt(const Json& j, const char* key, int& out, std::vector<std::string>& errors) {
    const auto it = j.find(key);
    if (it == j.end()) return;
    if (!it->is_number_integer()) {
        errors.push_back(std::string(key) + " must be an integer");
        return;
    }
    out = it->get<int>();
}

void readBool(const Json& j, const char* key, bool& out, std::vector<std::string>& errors) {
    const auto it = j.find(key);
    if (it == j.end()) return;
    if (!it->is_boolean()) {
        errors.push_back(std::string(key) + " must be true or false");
        return;
    }
    out = it->get<bool>();
}

void parseCustomSpeaker(const ExtraState& state, ParsedExtra& out) {
    if (state.customSpeakerJson.empty()) return;
    const Json j = parseText(state.customSpeakerJson, "customSpeakerJson", out.customSpeakerErrors);
    if (j.is_null()) return;
    try {
        bw::SpeakerPreset preset;
        bw::from_json(j, preset);
        out.customSpeaker = std::move(preset);
        out.hasCustomSpeaker = true;
    } catch (const std::exception& e) {
        out.customSpeakerErrors.push_back(std::string("customSpeakerJson: ") + e.what());
    }
}

void parseCustomDrivers(const ExtraState& state, ParsedExtra& out) {
    if (state.customDriversJson.empty()) return;
    const Json j = parseText(state.customDriversJson, "customDriversJson", out.customDriverErrors);
    if (j.is_null()) return;
    if (!j.is_array()) {
        out.customDriverErrors.push_back("customDriversJson must be an array");
        return;
    }
    for (std::size_t i = 0; i < j.size(); ++i) {
        const Json& d = j[i];
        const std::string where = "customDriversJson[" + std::to_string(i) + "]";
        if (!d.is_object() || !d.contains("x") || !d.contains("y") || !d["x"].is_number() || !d["y"].is_number()) {
            out.customDriverErrors.push_back(where + " needs numeric x and y in metres");
            continue;
        }
        bw::DriverPlacement placement;
        placement.x = d["x"].get<double>();
        placement.y = d["y"].get<double>();
        if (d.contains("mounting")) {
            const std::string m = d["mounting"].is_string() ? d["mounting"].get<std::string>() : std::string();
            if (m == "front") {
                placement.mountingOverride = bw::Mounting::FrontLoaded;
            } else if (m == "rear") {
                placement.mountingOverride = bw::Mounting::RearLoaded;
            } else {
                out.customDriverErrors.push_back(where + ".mounting must be \"front\" or \"rear\"");
                continue;
            }
        }
        out.customDrivers.push_back(placement);
    }
}

void parseEnvironment(const ExtraState& state, ParsedExtra& out) {
    if (state.environmentJson.empty()) return;
    const Json j = parseText(state.environmentJson, "environmentJson", out.settingsErrors);
    if (j.is_null()) return;
    if (!j.is_object()) {
        out.settingsErrors.push_back("environmentJson must be an object");
        return;
    }
    readDouble(j, "temperatureC", out.environment.temperatureC, out.settingsErrors);
    readDouble(j, "staticPressure", out.environment.staticPressure, out.settingsErrors);
}

void parseModelOptions(const ExtraState& state, ParsedExtra& out) {
    if (state.modelOptionsJson.empty()) return;
    const Json j = parseText(state.modelOptionsJson, "modelOptionsJson", out.settingsErrors);
    if (j.is_null()) return;
    if (!j.is_object()) {
        out.settingsErrors.push_back("modelOptionsJson must be an object");
        return;
    }
    auto& e = out.settingsErrors;
    auto& m = out.model;
    readDouble(j, "cavitySwitchHz", m.cavitySwitchHz, e);
    readInt(j, "maxCavityModes", m.maxCavityModes, e);
    readInt(j, "waveguideDecimation", m.waveguideDecimation, e);
    readInt(j, "waveguideSections", m.waveguideSections, e);
    readInt(j, "waveguideMaxModes", m.waveguideMaxModes, e);
    readInt(j, "openingPatchesX", m.openingPatchesX, e);
    readInt(j, "openingPatchesY", m.openingPatchesY, e);
    readBool(j, "enableBreakup", m.enableBreakup, e);
    readBool(j, "enableCavityModes", m.enableCavityModes, e);
    readBool(j, "enableDiffraction", m.enableDiffraction, e);
    readBool(j, "enablePanels", m.enablePanels, e);
}

}  // namespace

ExtraState withCustomSpeaker(ExtraState state, const bw::SpeakerPreset& speaker) {
    Json j;
    bw::to_json(j, speaker);
    state.customSpeakerJson = j.dump();
    return state;
}

juce::ValueTree writeExtraTree(const ExtraState& state) {
    juce::ValueTree extra(kExtraNodeType);
    extra.setProperty("stateVersion", kStateVersion, nullptr);
    extra.setProperty("customSpeakerJson", toJuce(state.customSpeakerJson), nullptr);
    extra.setProperty("customDriversJson", toJuce(state.customDriversJson), nullptr);
    extra.setProperty("environmentJson", toJuce(state.environmentJson), nullptr);
    extra.setProperty("modelOptionsJson", toJuce(state.modelOptionsJson), nullptr);
    return extra;
}

ExtraState readExtraTree(const juce::ValueTree& extra, std::vector<std::string>& warnings) {
    ExtraState state;
    int version = 0;
    if (extra.isValid()) {
        // The XML round trip stores every property as text, so the version is read from its string form.
        version = extra.getProperty("stateVersion").toString().getIntValue();
        state.customSpeakerJson = fromJuce(extra.getProperty("customSpeakerJson"));
        state.customDriversJson = fromJuce(extra.getProperty("customDriversJson"));
        state.environmentJson = fromJuce(extra.getProperty("environmentJson"));
        state.modelOptionsJson = fromJuce(extra.getProperty("modelOptionsJson"));
    }
    migrateExtraState(version, state, warnings);
    return state;
}

void migrateExtraState(int fromVersion, ExtraState& /*state*/, std::vector<std::string>& warnings) {
    // Version 1 is the first layout, so versions 0 and 1 need no conversion. Later versions add steps here.
    if (fromVersion > kStateVersion) {
        warnings.push_back("state written by a newer Boxwright (stateVersion " + std::to_string(fromVersion) +
                           "): loading the fields this version knows");
    }
}

ParsedExtra parseExtra(const ExtraState& state) {
    ParsedExtra out;
    parseCustomSpeaker(state, out);
    parseCustomDrivers(state, out);
    parseEnvironment(state, out);
    parseModelOptions(state, out);
    return out;
}

}  // namespace bw::plugin
