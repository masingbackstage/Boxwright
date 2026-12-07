#pragma once
// Non-automatable state (PARAMS.md §2): the child node `Extra` of the state XML. JSON values use the core JSON
// readers and writers where the core has them, so the plugin and the CLI read the same bytes. An empty string means
// "default".
#include <string>
#include <vector>

#include <juce_data_structures/juce_data_structures.h>

#include "boxwright/config/cabinet_config.hpp"

namespace bw::plugin {

inline constexpr const char* kExtraNodeType = "Extra";

struct ExtraState {
    std::string customSpeakerJson;  // SpeakerPreset via bw::to_json: the "Custom" speaker. Empty: no custom preset.
    std::string customDriversJson;  // [{"x": m, "y": m, "mounting": "front" | "rear" (optional)}]. Empty: none.
    std::string environmentJson;    // {"temperatureC": degC, "staticPressure": Pa}. Empty: defaults.
    std::string modelOptionsJson;   // ModelOptions fields by name. Empty: defaults.
};

// The parsed form. A value that does not parse falls back to its default, and its message goes to the list that owns
// it. The two choice-specific lists block generation only while their choice is active (see ParamMapper.hpp).
struct ParsedExtra {
    bool hasCustomSpeaker = false;
    bw::SpeakerPreset customSpeaker;
    std::vector<bw::DriverPlacement> customDrivers;
    bw::EnvironmentConfig environment;
    bw::ModelOptions model;
    std::vector<std::string> customSpeakerErrors;  // blocks while the speaker choice is Custom
    std::vector<std::string> customDriverErrors;   // blocks while the layout choice is Custom
    std::vector<std::string> settingsErrors;       // environment and model options: always block
};

// Returns `state` with `speaker` stored as the custom speaker (through the core JSON writer).
ExtraState withCustomSpeaker(ExtraState state, const bw::SpeakerPreset& speaker);

// The Extra node as stored in the state XML, with stateVersion = kStateVersion.
juce::ValueTree writeExtraTree(const ExtraState& state);

// Reads an Extra node. An invalid node means no Extra child (version 0). Migration warnings collect in `warnings`.
ExtraState readExtraTree(const juce::ValueTree& extra, std::vector<std::string>& warnings);

// Migration hook (PARAMS.md §2). Version 0 (no Extra node) keeps the defaults. A newer version loads the fields this
// build knows and warns about the rest.
void migrateExtraState(int fromVersion, ExtraState& state, std::vector<std::string>& warnings);

ParsedExtra parseExtra(const ExtraState& state);

}  // namespace bw::plugin
