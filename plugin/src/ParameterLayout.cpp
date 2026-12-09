// ParameterLayout.cpp: the parameter definitions. Ranges, defaults and choice order are the PARAMS.md §1 contract; the
// IDs are stable forever (PARAMS.md header), so only new parameters may be appended.
#include "ParameterLayout.hpp"

#include <initializer_list>
#include <memory>
#include <string>
#include <vector>

#include "ParamMapper.hpp"
#include "ParameterIds.hpp"

namespace bw::plugin {
namespace {

using Layout = juce::AudioProcessorValueTreeState::ParameterLayout;

juce::ParameterID idOf(ParamIndex p) {
    return juce::ParameterID{kParamIds[indexOf(p)], 1};
}

juce::StringArray stringArray(std::initializer_list<const char*> items) {
    juce::StringArray out;
    for (const char* item : items) out.add(item);
    return out;
}

juce::StringArray stringArray(const std::vector<std::string>& items) {
    juce::StringArray out;
    for (const auto& item : items) out.add(juce::String::fromUTF8(item.data(), static_cast<int>(item.size())));
    return out;
}

void addFloat(Layout& layout, ParamIndex p, const char* name, juce::NormalisableRange<float> range, float defaultValue,
              const char* unit) {
    layout.add(std::make_unique<juce::AudioParameterFloat>(idOf(p), name, range, defaultValue,
                                                           juce::AudioParameterFloatAttributes().withLabel(unit)));
}

void addChoice(Layout& layout, ParamIndex p, const char* name, const juce::StringArray& choices, int defaultIndex) {
    layout.add(std::make_unique<juce::AudioParameterChoice>(idOf(p), name, choices, defaultIndex));
}

void addBool(Layout& layout, ParamIndex p, const char* name, bool defaultValue) {
    layout.add(std::make_unique<juce::AudioParameterBool>(idOf(p), name, defaultValue));
}

}  // namespace

juce::AudioProcessorValueTreeState::ParameterLayout createParameterLayout() {
    Layout layout;

    // The choice "4x12 slanted" is index 5 and was appended in state version 3 (PARAMS.md §1).
    addChoice(layout, ParamIndex::layout, "Layout",
              stringArray({"1x12", "2x12", "4x12", "4x12 oversized", "Custom", "4x12 slanted"}), 0);
    addFloat(layout, ParamIndex::width, "Width", {25.0f, 120.0f}, 51.0f, "cm");
    addFloat(layout, ParamIndex::height, "Height", {25.0f, 100.0f}, 46.0f, "cm");
    addFloat(layout, ParamIndex::depth, "Depth", {15.0f, 60.0f}, 27.0f, "cm");
    addFloat(layout, ParamIndex::wallThickness, "Wall thickness", {9.0f, 30.0f}, 18.0f, "mm");
    addFloat(layout, ParamIndex::baffleThickness, "Baffle thickness", {9.0f, 30.0f}, 18.0f, "mm");
    addFloat(layout, ParamIndex::backThickness, "Back thickness", {6.0f, 25.0f}, 12.0f, "mm");
    addChoice(layout, ParamIndex::backType, "Back", stringArray({"Closed", "Open", "Half-open"}), 0);
    // The core default is 0 %, outside this range. It only matters for a half-open back, so the UI starts at 20 %.
    addFloat(layout, ParamIndex::openingHeight, "Opening height", {2.0f, 100.0f}, 20.0f, "%");
    addFloat(layout, ParamIndex::liningThickness, "Lining thickness", {0.0f, 50.0f}, 0.0f, "mm");
    addFloat(layout, ParamIndex::liningCoverage, "Lining coverage", {0.0f, 100.0f}, 100.0f, "%");
    addFloat(layout, ParamIndex::fillFraction, "Fill", {0.0f, 100.0f}, 0.0f, "%");
    addBool(layout, ParamIndex::grilleCloth, "Grille cloth", false);
    addChoice(layout, ParamIndex::mounting, "Mounting", stringArray({"Front-loaded", "Rear-loaded"}), 1);
    addFloat(layout, ParamIndex::cutoutDiameter, "Cutout diameter", {24.0f, 32.0f}, 28.2f, "cm");
    addChoice(layout, ParamIndex::edgeProfile, "Edge profile", stringArray({"Square", "Chamfer", "Roundover"}), 0);
    addFloat(layout, ParamIndex::edgeSize, "Edge size", {0.0f, 15.0f}, 3.0f, "mm");
    addChoice(layout, ParamIndex::speaker, "Speaker", stringArray(speakerChoiceLabels()), 0);
    addChoice(layout, ParamIndex::wiring, "Wiring", stringArray({"Auto", "Parallel", "Series", "Series-parallel"}), 0);

    // 2 ohm sits at mid travel (PARAMS.md §1). The skew is JUCE's own setSkewForCentre, not a hand-tuned constant.
    juce::NormalisableRange<float> resistance{0.0f, 50.0f};
    resistance.setSkewForCentre(2.0f);
    addFloat(layout, ParamIndex::ampOutputResistance, "Amp output resistance", resistance, 0.1f, "ohm");

    addChoice(layout, ParamIndex::mic, "Microphone", stringArray(micChoiceLabels()), 0);
    addChoice(layout, ParamIndex::micSpeaker, "Mic speaker", stringArray({"1", "2", "3", "4"}), 0);
    addFloat(layout, ParamIndex::micOffsetX, "Mic offset X", {-20.0f, 20.0f}, 0.0f, "cm");
    addFloat(layout, ParamIndex::micOffsetY, "Mic offset Y", {-20.0f, 20.0f}, 0.0f, "cm");
    addFloat(layout, ParamIndex::micDistance, "Mic distance", {0.0f, 100.0f}, 2.0f, "cm");
    addChoice(layout, ParamIndex::micReference, "Mic reference", stringArray({"Dust cap", "Cone rim", "Baffle plane"}), 0);
    addFloat(layout, ParamIndex::micTilt, "Mic tilt", {0.0f, 90.0f}, 0.0f, "deg");
    addFloat(layout, ParamIndex::micTiltAzimuth, "Mic tilt azimuth", {-180.0f, 180.0f}, 0.0f, "deg");
    addChoice(layout, ParamIndex::irLength, "IR length", stringArray({"1024", "2048", "4096", "8192"}), 1);
    addChoice(layout, ParamIndex::normalization, "Normalization", stringArray({"None (physical)", "Peak", "Loudness"}), 0);
    addBool(layout, ParamIndex::trimDelay, "Trim bulk delay", true);
    addFloat(layout, ParamIndex::outputGain, "Output gain", {-24.0f, 24.0f}, 0.0f, "dB");
    addFloat(layout, ParamIndex::mix, "Mix", {0.0f, 100.0f}, 100.0f, "%");
    addBool(layout, ParamIndex::bypass, "Bypass", false);

    // Version 3 (PARAMS.md §1). The slant angle is the core's [0, 90) degrees; the slider stops at 89.9 because the core rejects 90
    // itself. The core rejects a nonzero angle on any other layout, so the mapper sends it only with the slanted layout.
    addFloat(layout, ParamIndex::slantAngle, "Slant angle", {0.0f, 89.9f}, 0.0f, "deg");
    // Panels (MODEL §9): off by default, since they make each regeneration much slower (about 10 s more on a 1x12, about 90 s on a 4x12) (PARAMS.md §1).
    addBool(layout, ParamIndex::enablePanels, "Panel vibration", false);
    addChoice(layout, ParamIndex::panelMaterial, "Panel material", stringArray(panelMaterialChoiceLabels()), 0);
    addBool(layout, ParamIndex::tolex, "Tolex covering", true);
    addChoice(layout, ParamIndex::panelBoundary, "Panel boundary", stringArray({"Simply supported", "Clamped"}), 0);

    return layout;
}

}  // namespace bw::plugin
