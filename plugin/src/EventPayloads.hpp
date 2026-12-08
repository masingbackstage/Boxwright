#pragma once
// The JSON payloads of the four events the editor sends to the web UI (PARAMS.md §4): diagnostics, ir, geometry and
// status. Pure functions over physics results and configs, so they are tested without a browser. The units leave this
// file as the web expects them: metres, litres, milliseconds and degrees.
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include <juce_core/juce_core.h>

#include "ExtraState.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"

namespace bw::plugin {

// The ir event carries at most this many points (PARAMS.md §4).
inline constexpr std::size_t kMaxDisplayPoints = 2048;

// The status event (PARAMS.md §4). state is "idle", "generating" or "invalid".
struct StatusInfo {
    std::string state = "idle";
    std::vector<std::string> errors;
    std::string speakerName;
    std::string speakerProvenance;
    std::string micName;
    bool generic = false;
};

// Stride decimation: every k-th sample from index 0, so each point is an exact sample of the IR (no averaging). At most
// maxPoints points come out.
std::vector<float> decimateForDisplay(const std::vector<float>& samples, std::size_t maxPoints = kMaxDisplayPoints);

juce::var diagnosticsPayload(const bw::IrResult& result, std::uint64_t generation);
juce::var irPayload(const std::vector<float>& samples, double sampleRate, std::uint64_t generation);

// config must be valid: the cabinet, the drivers and the mic are placed as the physics core places them (PARAMS.md §4).
juce::var geometryPayload(const bw::CabinetConfig& config);

StatusInfo makeStatus(const bw::CabinetConfig& config, const std::vector<std::string>& errors, bool generating);
juce::var statusPayload(const StatusInfo& status);

// The snapshots event (PARAMS.md §5): the active slot, which slots hold a snapshot, and whether the sound differs from the
// active snapshot. Filled and active always agree: an active slot is a filled one.
struct SnapshotStatus {
    std::optional<SnapshotSlot> active;
    std::array<bool, kSnapshotSlotCount> filled{};  // indexed by slotIndex()
    bool differs = false;
};

// { active: "A" | "B" | null, filled: { A: bool, B: bool }, differs: bool } (PARAMS.md §4).
juce::var snapshotsPayload(const SnapshotStatus& status);

// The presets event (PARAMS.md §4): the built-in cabinet presets in program order, and the index of the one loaded, or -1.
juce::var presetsPayload(const std::vector<bw::presets::CabinetPreset>& presets, std::optional<int> loaded);

}  // namespace bw::plugin
