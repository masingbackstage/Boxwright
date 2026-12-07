#pragma once
// Parameter IDs and index order (plugin/PARAMS.md §1). IDs are stable forever: new parameters are appended, never
// renamed. The X-macro keeps the enum, the ID strings and the count in one place.
#include <cstddef>

namespace bw::plugin {

inline constexpr int kStateVersion = 1;  // PARAMS.md §2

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
    X(bypass, "bypass")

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
static_assert(kParamCount == 34, "PARAMS.md §1 lists 34 automatable parameters");

inline constexpr std::size_t indexOf(ParamIndex i) noexcept { return static_cast<std::size_t>(i); }

// The web control each parameter is bound to (PARAMS.md §4): floats are sliders, choices are combo boxes, bools are toggles.
// The editor builds its relays from this table, and the tests check it against the parameter types the layout creates.
enum class ControlKind { Slider, ComboBox, Toggle };

constexpr ControlKind controlKindFor(ParamIndex i) noexcept {
    switch (i) {
    case ParamIndex::grilleCloth:
    case ParamIndex::trimDelay:
    case ParamIndex::bypass:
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
        return ControlKind::ComboBox;
    default:
        return ControlKind::Slider;  // every other parameter is a float
    }
}

}  // namespace bw::plugin
