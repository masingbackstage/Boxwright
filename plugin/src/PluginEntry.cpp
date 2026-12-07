// PluginEntry.cpp: the entry point that every plugin format calls to create the processor. JUCE's wrappers call it once per
// plugin instance, so it lives outside the namespace, as JUCE requires.
#include <juce_audio_processors/juce_audio_processors.h>

#include "BoxwrightProcessor.hpp"

juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() {
    return new bw::plugin::BoxwrightProcessor();
}
