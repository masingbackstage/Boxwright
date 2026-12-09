#pragma once
// Parameter IDs and index order (plugin/PARAMS.md §1). IDs are stable forever: new parameters are appended, never
// renamed. The X-macro keeps the enum, the ID strings and the count in one place.
#include <array>
#include <cstddef>

namespace bw::plugin {

// PARAMS.md §2. Version 2 adds the A/B snapshots (§5); versions 0 and 1 load with both slots empty. Version 3 adds the slanted
// layout, the panel parameters and the program index. Version 4 appends the V30-style speaker to the speaker choice, after Custom
// (PARAMS.md §1, §5). A state or snapshot from version 2 or before has none of the version 3 parameters, and they load at their
// defaults (addedInStateVersion).
inline constexpr int kStateVersion = 4;

#define BW_PLUGIN_PARAMETERS(X)                       \
    X(layout, "layout")                               \
    X(width, "width")                                 \
    X(height, "height")                               \
    X(depth, "depth")                                 \
    X(wallThickness, "wallThickness")                 \
    X(baffleThickness, "baffleThickness")             \
    X(backThickness, "backThickness")                 \
    X(backType, "backType")                           \
    X(openingHeight, "openingHeight")                 \
    X(liningThickness, "liningThickness")             \
    X(liningCoverage, "liningCoverage")               \
    X(fillFraction, "fillFraction")                   \
    X(grilleCloth, "grilleCloth")                     \
    X(mounting, "mounting")                           \
    X(cutoutDiameter, "cutoutDiameter")               \
    X(edgeProfile, "edgeProfile")                     \
    X(edgeSize, "edgeSize")                           \
    X(speaker, "speaker")                             \
    X(wiring, "wiring")                               \
    X(ampOutputResistance, "ampOutputResistance")     \
    X(mic, "mic")                                     \
    X(micSpeaker, "micSpeaker")                       \
    X(micOffsetX, "micOffsetX")                       \
    X(micOffsetY, "micOffsetY")                       \
    X(micDistance, "micDistance")                     \
    X(micReference, "micReference")                   \
    X(micTilt, "micTilt")                             \
    X(micTiltAzimuth, "micTiltAzimuth")               \
    X(irLength, "irLength")                           \
    X(normalization, "normalization")                 \
    X(trimDelay, "trimDelay")                         \
    X(outputGain, "outputGain")                       \
    X(mix, "mix")                                     \
    X(bypass, "bypass")                               \
    X(slantAngle, "slantAngle")                       \
    X(enablePanels, "enablePanels")                   \
    X(panelMaterial, "panelMaterial")                 \
    X(tolex, "tolex")                                 \
    X(panelBoundary, "panelBoundary")

enum class ParamIndex : std::size_t {
#define BW_PLUGIN_PARAM_ENUM(name, id) name,
    BW_PLUGIN_PARAMETERS(BW_PLUGIN_PARAM_ENUM)
#undef BW_PLUGIN_PARAM_ENUM
    count
};

inline constexpr const char* kParamIds[] = {
#define BW_PLUGIN_PARAM_ID(name, id) id,
    BW_PLUGIN_PARAMETERS(BW_PLUGIN_PARAM_ID)
#undef BW_PLUGIN_PARAM_ID
};

inline constexpr std::size_t kParamCount = static_cast<std::size_t>(ParamIndex::count);
static_assert(sizeof(kParamIds) / sizeof(kParamIds[0]) == kParamCount, "one ID per ParamIndex");
static_assert(kParamCount == 39, "PARAMS.md §1 lists 39 automatable parameters");

inline constexpr std::size_t indexOf(ParamIndex i) noexcept { return static_cast<std::size_t>(i); }

// The parameters an A/B snapshot holds (PARAMS.md §5): every parameter but mix, outputGain and bypass, which the page sets
// by hand and which are not part of the sound. The order is the order of the snapshot values (ExtraState.hpp).
inline constexpr std::size_t kSnapshotParamCount = 36;
inline constexpr std::array<ParamIndex, kSnapshotParamCount> kSnapshotParams{{
    ParamIndex::layout,         ParamIndex::width,         ParamIndex::height,        ParamIndex::depth,
    ParamIndex::wallThickness,  ParamIndex::baffleThickness, ParamIndex::backThickness, ParamIndex::backType,
    ParamIndex::openingHeight,  ParamIndex::liningThickness, ParamIndex::liningCoverage, ParamIndex::fillFraction,
    ParamIndex::grilleCloth,    ParamIndex::mounting,      ParamIndex::cutoutDiameter, ParamIndex::edgeProfile,
    ParamIndex::edgeSize,       ParamIndex::speaker,       ParamIndex::wiring,        ParamIndex::ampOutputResistance,
    ParamIndex::mic,            ParamIndex::micSpeaker,    ParamIndex::micOffsetX,    ParamIndex::micOffsetY,
    ParamIndex::micDistance,    ParamIndex::micReference,  ParamIndex::micTilt,       ParamIndex::micTiltAzimuth,
    ParamIndex::irLength,       ParamIndex::normalization, ParamIndex::trimDelay,
    ParamIndex::slantAngle,     ParamIndex::enablePanels,  ParamIndex::panelMaterial, ParamIndex::tolex,
    ParamIndex::panelBoundary,
}};

constexpr bool isSnapshotParameter(ParamIndex i) noexcept {
    for (const ParamIndex p : kSnapshotParams) {
        if (p == i) return true;
    }
    return false;
}

// Every parameter is in the list unless it is one of the three excluded ones, and the list has no repeats. A repeat would leave
// some parameter out and fail this check, since the list holds exactly the 36 that are left.
constexpr bool snapshotListIsComplete() noexcept {
    for (std::size_t i = 0; i < kParamCount; ++i) {
        const auto p = static_cast<ParamIndex>(i);
        const bool excluded = p == ParamIndex::mix || p == ParamIndex::outputGain || p == ParamIndex::bypass;
        if (isSnapshotParameter(p) == excluded) return false;
    }
    return true;
}
static_assert(snapshotListIsComplete(), "kSnapshotParams holds every parameter but mix, outputGain and bypass (PARAMS.md §5)");

// The state version that added a parameter (PARAMS.md §2). A state or snapshot written before that version has no entry for it, so
// the parameter loads at its default. The parameters of versions 0 and 1 are all the others.
constexpr int addedInStateVersion(ParamIndex i) noexcept {
    switch (i) {
    case ParamIndex::slantAngle:
    case ParamIndex::enablePanels:
    case ParamIndex::panelMaterial:
    case ParamIndex::tolex:
    case ParamIndex::panelBoundary:
        return 3;
    default:
        return 1;
    }
}

// The web control each parameter is bound to (PARAMS.md §4): floats are sliders, choices are combo boxes, bools are toggles.
// The editor builds its relays from this table, and the tests check it against the parameter types the layout creates.
enum class ControlKind { Slider, ComboBox, Toggle };

constexpr ControlKind controlKindFor(ParamIndex i) noexcept {
    switch (i) {
    case ParamIndex::grilleCloth:
    case ParamIndex::trimDelay:
    case ParamIndex::bypass:
    case ParamIndex::enablePanels:
    case ParamIndex::tolex:
        return ControlKind::Toggle;
    case ParamIndex::layout:
    case ParamIndex::backType:
    case ParamIndex::mounting:
    case ParamIndex::edgeProfile:
    case ParamIndex::speaker:
    case ParamIndex::wiring:
    case ParamIndex::mic:
    case ParamIndex::micSpeaker:
    case ParamIndex::micReference:
    case ParamIndex::normalization:
    case ParamIndex::irLength:
    case ParamIndex::panelMaterial:
    case ParamIndex::panelBoundary:
        return ControlKind::ComboBox;
    default:
        return ControlKind::Slider;  // every other parameter is a float
    }
}

}  // namespace bw::plugin
