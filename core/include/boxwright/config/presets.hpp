#pragma once
// Built-in presets. All built-ins are "generic / approximated" unless a cited source is attached.
#include <vector>
#include "boxwright/config/cabinet_config.hpp"

namespace bw::presets {

std::vector<SpeakerPreset> builtinSpeakers();  // at least: generic-12-ceramic, generic-12-alnico, generic-12-highpower
std::vector<MicModel> builtinMics();           // dynamic-cardioid-generic, ribbon-fig8-generic, sdc-generic
CabinetConfig defaultConfig();                 // generic 1x12 closed, rear-loaded, dynamic mic 2 cm from cap

} // namespace bw::presets
