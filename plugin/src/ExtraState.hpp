#pragma once
// Non-automatable state (PARAMS.md §2): the child node `Extra` of the state XML, and inside it the A/B snapshot bank (PARAMS.md
// §5) and the program index. JSON values use the core JSON readers and writers where the core has them, so the plugin and the CLI
// read the same bytes. An empty string means "default".
#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include <juce_data_structures/juce_data_structures.h>

#include "ParameterIds.hpp"
#include "boxwright/config/cabinet_config.hpp"

namespace bw::plugin {

inline constexpr const char* kExtraNodeType = "Extra";

// The Extra attribute that holds the index of the preset last loaded (PARAMS.md §2). It is absent when no preset is loaded.
inline constexpr const char* kProgramAttribute = "program";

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

// A/B snapshots (PARAMS.md §5). A snapshot is a whole sound: the snapshot parameters, normalised 0–1 in the order of
// kSnapshotParams, and the four Extra strings. The bank is written inside the Extra node, so it saves with the state.
enum class SnapshotSlot : std::size_t { A = 0, B = 1 };
inline constexpr std::size_t kSnapshotSlotCount = 2;
constexpr std::size_t slotIndex(SnapshotSlot slot) noexcept { return static_cast<std::size_t>(slot); }

using SnapshotValues = std::array<float, kSnapshotParamCount>;

// Two values this close are the same setting (PARAMS.md §5). The values are normalised, so one tolerance serves every parameter.
inline constexpr double kSnapshotSameTolerance = 1e-5;

// The node and attribute names of the bank (PARAMS.md §2).
inline constexpr const char* kSnapshotNodeType = "Snapshot";
inline constexpr const char* kSnapshotParamNodeType = "Param";

// The first state version with snapshots (PARAMS.md §2). A state written before it has none, and loads with both slots empty.
inline constexpr int kFirstSnapshotVersion = 2;

struct Snapshot {
    SnapshotValues values{};  // normalised 0–1, one per kSnapshotParams entry
    ExtraState extra;
};

struct SnapshotBank {
    std::array<std::optional<Snapshot>, kSnapshotSlotCount> slots;  // empty: nothing is stored in that slot
    // The slot last stored or recalled. Empty until one is; when set, that slot always holds a snapshot.
    std::optional<SnapshotSlot> active;
};

const char* snapshotSlotName(SnapshotSlot slot) noexcept;                   // "A" or "B"
std::optional<SnapshotSlot> snapshotSlotFromName(const std::string& name);  // nullopt for anything but "A" or "B"

// Returns `state` with `speaker` stored as the custom speaker (through the core JSON writer).
ExtraState withCustomSpeaker(ExtraState state, const bw::SpeakerPreset& speaker);

// The Extra node as stored in the state XML, with stateVersion = kStateVersion. The bank is written as Snapshot children and an
// activeSnapshot attribute (PARAMS.md §2), and the program attribute holds `loadedProgram` when it is set. The one-argument form
// writes an empty bank and no program.
juce::ValueTree writeExtraTree(const ExtraState& state, const SnapshotBank& bank, std::optional<int> loadedProgram = std::nullopt);
juce::ValueTree writeExtraTree(const ExtraState& state);

// Reads an Extra node. An invalid node means no Extra child (version 0). Migration warnings collect in `warnings`.
ExtraState readExtraTree(const juce::ValueTree& extra, std::vector<std::string>& warnings);

// Reads the program attribute (PARAMS.md §2): the index of the preset last loaded. Nothing when the attribute is absent, which is the
// case when no preset was loaded and in every state before version 3. A value that is not an integer is left out with a warning.
std::optional<int> readProgram(const juce::ValueTree& extra, std::vector<std::string>& warnings);

// Reads the snapshot bank of an Extra node (PARAMS.md §5). No node, or a version before kFirstSnapshotVersion, gives empty slots
// without a warning. Otherwise each part that loads is kept: a value that is not a number keeps its default (`defaults`, normalised),
// a value outside 0–1 is clamped, and an unknown, excluded or repeated slot or parameter is left out. Each of these adds a message
// to `warnings`, and the rest of the bank still loads. A parameter the bank's version predates (addedInStateVersion) is not reported
// as missing: it keeps its default.
SnapshotBank readSnapshotBank(const juce::ValueTree& extra, const SnapshotValues& defaults, std::vector<std::string>& warnings);

// Whether a snapshot's values differ from the current ones (PARAMS.md §5): a value beyond kSnapshotSameTolerance apart, or NaN.
bool snapshotValuesDiffer(const SnapshotValues& current, const SnapshotValues& stored) noexcept;
// Whether two sets of Extra strings differ. The comparison is exact.
bool extraDiffers(const ExtraState& current, const ExtraState& stored);

// Migration hook (PARAMS.md §2). Version 0 (no Extra node) keeps the defaults. A newer version loads the fields this
// build knows and warns about the rest.
void migrateExtraState(int fromVersion, ExtraState& state, std::vector<std::string>& warnings);

ParsedExtra parseExtra(const ExtraState& state);

}  // namespace bw::plugin
