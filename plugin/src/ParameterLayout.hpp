#pragma once
// The APVTS parameter layout (PARAMS.md §1): the 39 automatable parameters, created in ParamIndex order.
#include <juce_audio_processors/juce_audio_processors.h>

namespace bw::plugin {

juce::AudioProcessorValueTreeState::ParameterLayout createParameterLayout();

}  // namespace bw::plugin
