#pragma once
// ParamMapper: the only place where UI units (cm, mm, %, dB, degrees, choice indices) become SI values
// (ARCHITECTURE.md §4.1, PARAMS.md §1, §3). The mapping is pure: it reads plain values. Only readParamValues touches the
// raw APVTS atomics, and it is safe on any thread.
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/engine.hpp"
#include "ExtraState.hpp"
#include "ParameterIds.hpp"

namespace bw::plugin {

// irLength choices in index order (PARAMS.md §1).
inline constexpr int kIrLengthChoices[] = {1024, 2048, 4096, 8192};

// Plain values of every automatable parameter in UI units. Choices hold their index (PARAMS.md §1 order).
struct ParamValues {
    int layout = 0;
    float width = 51.0f, height = 46.0f, depth = 27.0f;  // cm
    float wallThicknessMm = 18.0f, baffleThicknessMm = 18.0f, backThicknessMm = 12.0f;
    int backType = 0;
    float openingHeightPct = 20.0f;  // % of the internal back height; used by a half-open back only
    float liningThicknessMm = 0.0f, liningCoveragePct = 100.0f, fillFractionPct = 0.0f;
    bool grilleCloth = false;
    int mounting = 1;  // 0 front-loaded, 1 rear-loaded
    float cutoutDiameterCm = 28.2f;
    int edgeProfile = 0;
    float edgeSizeMm = 3.0f;
    int speaker = 0;
    int wiring = 0;
    float ampOutputResistance = 0.1f;  // ohm
    int mic = 0;
    int micSpeaker = 0;
    float micOffsetXCm = 0.0f, micOffsetYCm = 0.0f, micDistanceCm = 2.0f;
    int micReference = 0;
    float micTiltDeg = 0.0f, micTiltAzimuthDeg = 0.0f;
    int irLength = 1;  // index into kIrLengthChoices
    int normalization = 0;
    bool trimDelay = true;
    float outputGainDb = 0.0f, mixPct = 100.0f;
    bool bypass = false;
    float slantAngleDeg = 0.0f;  // degrees; used by the slanted layout only (PARAMS.md §1)
    bool enablePanels = false;   // MODEL §9 panels; overrides the modelOptionsJson value
    int panelMaterial = 0;       // index into bw::panelMaterials()
    bool tolex = true;
    int panelBoundary = 0;       // 0 simply supported, 1 clamped
};

// The APVTS raw-value atomics, indexed by ParamIndex. The processor caches them at construction.
using RawParams = std::array<const std::atomic<float>*, kParamCount>;

ParamValues readParamValues(const RawParams& raw) noexcept;

// The plain values of a cabinet configuration: the inverse of mapToConfig for the cabinet, mounting, speaker and wiring
// parameters. The mic and output fields keep their defaults. A half-open back's opening comes back as a percentage of the
// internal back height, the unit of the opening-height parameter (PARAMS.md §1). Loading a built-in preset uses it.
ParamValues paramValuesFromConfig(const bw::CabinetConfig& config);

// The cabinet group (PARAMS.md §1: layout through ampOutputResistance, then the slant and panel parameters, 25 in all) with plain
// values, one entry per parameter. A built-in preset sets exactly these; the mic and output parameters are not in the list.
std::vector<std::pair<ParamIndex, float>> cabinetPresetChanges(const ParamValues& values);

struct MappedConfig {
    bw::CabinetConfig config;
    std::vector<std::string> errors;  // blocking problems found while mapping (not physics)
};

// Builds the physics input from the parameter values and the non-automatable state. The driver placements follow the
// layout at the current size (PARAMS.md §3). This does not validate; makeRenderRequest does.
MappedConfig mapToConfig(const ParamValues& values, const ParsedExtra& extra);

bw::RenderSpec mapToRenderSpec(const ParamValues& values, double sampleRate);

// Everything one IR generation needs. It may run only when valid(): an invalid configuration keeps the last valid IR
// (PARAMS.md §3).
struct RenderRequest {
    bw::CabinetConfig config;
    bw::RenderSpec spec;
    std::vector<std::string> errors;  // mapping problems, then bw::validate messages
    std::uint64_t hash = 0;           // bw::hashConfig(config, spec): identifies the IR
    bool valid() const noexcept { return errors.empty(); }
};

RenderRequest makeRenderRequest(const ParamValues& values, const ParsedExtra& extra, double sampleRate);

bw::Layout layoutFromIndex(int index) noexcept;
float gainDbToLinear(float db) noexcept;

// The Custom speaker choice (PARAMS.md §1). The first kCustomSpeakerChoice built-in presets keep their index, Custom is at this
// index, and any later built-in follows it. So a stored Custom choice still names Custom when a built-in is appended.
inline constexpr int kCustomSpeakerChoice = 3;

// Choice labels in index order. Speakers: the built-in presets with "Custom" at kCustomSpeakerChoice. Panel materials: the core's
// panelMaterials() order.
std::vector<std::string> speakerChoiceLabels();
std::vector<std::string> micChoiceLabels();
std::vector<std::string> panelMaterialChoiceLabels();

}  // namespace bw::plugin
