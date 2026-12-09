// ExtraState.cpp: the Extra node of the state XML (PARAMS.md §2), the A/B snapshot bank inside it (PARAMS.md §5) and the program
// index. JSON is read with nlohmann::json and the core readers, so a state written by the plugin reads the same in the CLI.
#include "ExtraState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <optional>
#include <string>
#include <vector>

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
    // enablePanels is also a parameter (PARAMS.md §1), which the mapper sets after this read, so the parameter wins.
    readBool(j, "enablePanels", m.enablePanels, e);
}

// A snapshot value is written as a JSON number. A float widened to double is written in the shortest form that reads back as
// that double, so reading it gives the same float back: a stored value returns exactly (PARAMS.md §5).
std::string valueText(float value) {
    return Json(static_cast<double>(value)).dump();
}

// The index of a snapshot parameter by its ID, or nothing for an ID that is not one of the 36.
std::optional<std::size_t> snapshotIndexOf(const std::string& id) {
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        if (id == kParamIds[indexOf(kSnapshotParams[k])]) return k;
    }
    return std::nullopt;
}

// True for an ID that names a parameter which is not part of a snapshot (mix, outputGain, bypass).
bool isExcludedParamId(const std::string& id) {
    for (std::size_t i = 0; i < kParamCount; ++i) {
        if (id == kParamIds[i] && !isSnapshotParameter(static_cast<ParamIndex>(i))) return true;
    }
    return false;
}

// A stored value: a JSON number in 0–1 (PARAMS.md §5). Text that is not a number keeps the default, and a number outside
// 0–1 is clamped to the nearest end.
float readValue(const std::string& text, const std::string& where, const std::string& id, float fallback,
                std::vector<std::string>& warnings) {
    std::optional<double> number;
    try {
        const Json j = Json::parse(text);
        if (j.is_number()) number = j.get<double>();
    } catch (const std::exception&) {
        // Not JSON, so `number` stays empty and the default is used below.
    }
    if (!number || !std::isfinite(*number)) {
        warnings.push_back(where + ": " + id + " is not a number, so its default is used");
        return fallback;
    }
    if (*number < 0.0 || *number > 1.0) {
        warnings.push_back(where + ": " + id + " is outside 0-1, so it is clamped");
        *number = std::clamp(*number, 0.0, 1.0);
    }
    return static_cast<float>(*number);
}

// The layout has five choices in version 2 and six from version 3, which added the slanted layout (PARAMS.md §1). A normalised
// choice is index / (choices - 1), so a version 2 value is index / 4, and the same index is index / 5 from version 3 (PARAMS.md
// §5). The index is recovered by rounding, so every value version 2 wrote is recovered exactly.
constexpr int kLayoutChoicesVersion2 = 5;
constexpr int kLayoutChoicesVersion3 = 6;
constexpr int kLayoutChoiceVersion = 3;  // the first version whose layout has the slanted choice

// A layout value stored before kLayoutChoiceVersion, re-expressed on the current scale. A value between two choices rounds to the
// nearer one.
float layoutValueFromVersion2(float value) {
    const long index = std::lround(static_cast<double>(value) * (kLayoutChoicesVersion2 - 1));
    return static_cast<float>(index) / static_cast<float>(kLayoutChoicesVersion3 - 1);
}

// The speaker has four choices in version 3 (three built-ins and Custom) and five from version 4, which appended the V30-style
// speaker after Custom (PARAMS.md §1, §5). Custom keeps its index, so only the scale changes.
constexpr int kSpeakerChoicesVersion3 = 4;
constexpr int kSpeakerChoicesVersion4 = 5;
constexpr int kSpeakerChoiceVersion = 4;  // the first version whose speaker choice has the appended V30-style entry

// A speaker value stored before kSpeakerChoiceVersion, re-expressed on the current scale. The index is recovered by rounding.
float speakerValueFromVersion3(float value) {
    const long index = std::lround(static_cast<double>(value) * (kSpeakerChoicesVersion3 - 1));
    return static_cast<float>(index) / static_cast<float>(kSpeakerChoicesVersion4 - 1);
}

// One Snapshot node (PARAMS.md §5). Each part loads as far as it is valid, and each part that is not adds a warning. `stateVersion`
// is the version of the state holding the bank: a parameter that version predates is expected to be missing, so it is not reported.
Snapshot readSnapshot(const juce::ValueTree& node, const SnapshotValues& defaults, int stateVersion, const std::string& where,
                      std::vector<std::string>& warnings) {
    Snapshot snapshot;
    snapshot.values = defaults;
    snapshot.extra.customSpeakerJson = fromJuce(node.getProperty("customSpeakerJson"));
    snapshot.extra.customDriversJson = fromJuce(node.getProperty("customDriversJson"));
    snapshot.extra.environmentJson = fromJuce(node.getProperty("environmentJson"));
    snapshot.extra.modelOptionsJson = fromJuce(node.getProperty("modelOptionsJson"));

    // The strings are kept as they are and checked here, so a corrupt one is reported when it loads. A recall hands them to the
    // same parser as the live state, which reports them on the status again.
    const ParsedExtra parsed = parseExtra(snapshot.extra);
    for (const auto& error : parsed.customSpeakerErrors) warnings.push_back(where + ": " + error);
    for (const auto& error : parsed.customDriverErrors) warnings.push_back(where + ": " + error);
    for (const auto& error : parsed.settingsErrors) warnings.push_back(where + ": " + error);

    std::array<bool, kSnapshotParamCount> seen{};
    for (int i = 0; i < node.getNumChildren(); ++i) {
        const juce::ValueTree param = node.getChild(i);
        if (!param.hasType(kSnapshotParamNodeType)) continue;
        const std::string id = fromJuce(param.getProperty("id"));
        const std::optional<std::size_t> k = snapshotIndexOf(id);
        if (!k) {
            const std::string what = isExcludedParamId(id) ? id + " is not part of a snapshot" : "unknown parameter " + id;
            warnings.push_back(where + ": " + what + ", so it is ignored");
            continue;
        }
        if (seen[*k]) {
            warnings.push_back(where + ": " + id + " appears twice, so the first is kept");
            continue;
        }
        seen[*k] = true;
        float value = readValue(fromJuce(param.getProperty("value")), where, id, defaults[*k], warnings);
        // A layout value stored before the slanted choice is on five choices, so it is moved to the six-choice scale (PARAMS.md §5).
        if (stateVersion < kLayoutChoiceVersion && kSnapshotParams[*k] == ParamIndex::layout) {
            value = layoutValueFromVersion2(value);
        }
        // A speaker value stored before the V30-style speaker was appended is on four choices, so it is moved to the five-choice scale.
        if (stateVersion < kSpeakerChoiceVersion && kSnapshotParams[*k] == ParamIndex::speaker) {
            value = speakerValueFromVersion3(value);
        }
        snapshot.values[*k] = value;
    }
    std::size_t missing = 0;
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        if (!seen[k] && stateVersion >= addedInStateVersion(kSnapshotParams[k])) ++missing;
    }
    if (missing > 0) {
        warnings.push_back(where + ": " + std::to_string(missing) + " parameter(s) missing, so their defaults are used");
    }
    return snapshot;
}

}  // namespace

const char* snapshotSlotName(SnapshotSlot slot) noexcept {
    return slot == SnapshotSlot::B ? "B" : "A";
}

std::optional<SnapshotSlot> snapshotSlotFromName(const std::string& name) {
    if (name == "A") return SnapshotSlot::A;
    if (name == "B") return SnapshotSlot::B;
    return std::nullopt;
}

ExtraState withCustomSpeaker(ExtraState state, const bw::SpeakerPreset& speaker) {
    Json j;
    bw::to_json(j, speaker);
    state.customSpeakerJson = j.dump();
    return state;
}

juce::ValueTree writeExtraTree(const ExtraState& state) {
    return writeExtraTree(state, SnapshotBank{});
}

juce::ValueTree writeExtraTree(const ExtraState& state, const SnapshotBank& bank, std::optional<int> loadedProgram) {
    juce::ValueTree extra(kExtraNodeType);
    extra.setProperty("stateVersion", kStateVersion, nullptr);
    extra.setProperty("customSpeakerJson", toJuce(state.customSpeakerJson), nullptr);
    extra.setProperty("customDriversJson", toJuce(state.customDriversJson), nullptr);
    extra.setProperty("environmentJson", toJuce(state.environmentJson), nullptr);
    extra.setProperty("modelOptionsJson", toJuce(state.modelOptionsJson), nullptr);
    if (bank.active) extra.setProperty("activeSnapshot", juce::String(snapshotSlotName(*bank.active)), nullptr);
    if (loadedProgram) extra.setProperty(kProgramAttribute, *loadedProgram, nullptr);

    for (std::size_t s = 0; s < kSnapshotSlotCount; ++s) {
        const std::optional<Snapshot>& stored = bank.slots[s];
        if (!stored) continue;
        juce::ValueTree node(kSnapshotNodeType);
        node.setProperty("slot", juce::String(snapshotSlotName(static_cast<SnapshotSlot>(s))), nullptr);
        node.setProperty("customSpeakerJson", toJuce(stored->extra.customSpeakerJson), nullptr);
        node.setProperty("customDriversJson", toJuce(stored->extra.customDriversJson), nullptr);
        node.setProperty("environmentJson", toJuce(stored->extra.environmentJson), nullptr);
        node.setProperty("modelOptionsJson", toJuce(stored->extra.modelOptionsJson), nullptr);
        for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
            juce::ValueTree param(kSnapshotParamNodeType);
            param.setProperty("id", juce::String(kParamIds[indexOf(kSnapshotParams[k])]), nullptr);
            param.setProperty("value", toJuce(valueText(stored->values[k])), nullptr);
            node.appendChild(param, nullptr);
        }
        extra.appendChild(node, nullptr);
    }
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

std::optional<int> readProgram(const juce::ValueTree& extra, std::vector<std::string>& warnings) {
    if (!extra.isValid() || !extra.hasProperty(kProgramAttribute)) return std::nullopt;
    // The XML round trip stores the attribute as text. Only the canonical form of an integer is accepted, so "03" is refused.
    const juce::String text = extra.getProperty(kProgramAttribute).toString();
    const int index = text.getIntValue();
    if (juce::String(index) != text) {
        warnings.push_back("program \"" + text.toStdString() + "\" is not a preset index, so no preset is restored");
        return std::nullopt;
    }
    return index;
}

SnapshotBank readSnapshotBank(const juce::ValueTree& extra, const SnapshotValues& defaults, std::vector<std::string>& warnings) {
    SnapshotBank bank;
    if (!extra.isValid()) return bank;
    // Read as readExtraTree reads it: the version is stored as text.
    const int version = extra.getProperty("stateVersion").toString().getIntValue();
    if (version < kFirstSnapshotVersion) return bank;

    for (int i = 0; i < extra.getNumChildren(); ++i) {
        const juce::ValueTree node = extra.getChild(i);
        if (!node.hasType(kSnapshotNodeType)) continue;
        const std::string name = fromJuce(node.getProperty("slot"));
        const std::optional<SnapshotSlot> slot = snapshotSlotFromName(name);
        if (!slot) {
            warnings.push_back("snapshot \"" + name + "\" is not a slot (A or B), so it is ignored");
            continue;
        }
        const std::string where = std::string("snapshot ") + snapshotSlotName(*slot);
        std::optional<Snapshot>& target = bank.slots[slotIndex(*slot)];
        if (target) {
            warnings.push_back(where + " appears twice, so the first is kept");
            continue;
        }
        target = readSnapshot(node, defaults, version, where, warnings);
    }

    const std::string active = fromJuce(extra.getProperty("activeSnapshot"));
    if (!active.empty()) {
        const std::optional<SnapshotSlot> slot = snapshotSlotFromName(active);
        if (slot && bank.slots[slotIndex(*slot)]) {
            bank.active = slot;
        } else {
            warnings.push_back("activeSnapshot \"" + active + "\" names no stored snapshot, so none is active");
        }
    }
    return bank;
}

bool snapshotValuesDiffer(const SnapshotValues& current, const SnapshotValues& stored) noexcept {
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        const double distance = static_cast<double>(current[k]) - static_cast<double>(stored[k]);
        // Written this way so that NaN counts as a difference.
        if (!(std::fabs(distance) <= kSnapshotSameTolerance)) return true;
    }
    return false;
}

bool extraDiffers(const ExtraState& current, const ExtraState& stored) {
    return current.customSpeakerJson != stored.customSpeakerJson || current.customDriversJson != stored.customDriversJson ||
           current.environmentJson != stored.environmentJson || current.modelOptionsJson != stored.modelOptionsJson;
}

void migrateExtraState(int fromVersion, ExtraState& /*state*/, std::vector<std::string>& warnings) {
    // Version 1 is the first layout, so versions 0 and 1 need no conversion of the strings. Version 2 added the snapshot bank,
    // which readSnapshotBank leaves empty for them. Version 3 added the slanted layout, the panel parameters and the program
    // attribute: the parameters load at their defaults from an older state (the processor's state load), and the program is absent,
    // so no preset is restored. Later versions add steps here.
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
