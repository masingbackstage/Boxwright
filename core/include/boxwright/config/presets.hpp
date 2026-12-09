#pragma once
// Built-in presets. All built-ins are "generic / approximated" unless a cited source is attached.
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"

namespace bw::presets {

// A built-in cabinet: a full CabinetConfig plus the text the UI shows. The file presets/cabinets/<id>.json holds the same
// config, with these fields in a "preset" object beside it. core/tests/config/test_cabinet_presets.cpp checks they agree.
struct CabinetPreset {
    std::string id;          // e.g. generic-1x12-open-combo; also the file name under presets/cabinets/
    std::string name;        // shown in the UI; always contains "generic / approximated"
    std::string provenance;  // where the size and the back come from, in one line
    std::string note;        // what is assumed or unsourced; the full list is in presets/cabinets/README.md
    bool generic = true;
    CabinetConfig config;
};

// generic-12-ceramic, generic-12-alnico, generic-12-highpower, then v30-style-fitted (MODEL §3.5), which is appended last so
// that the indices of the first three do not change.
std::vector<SpeakerPreset> builtinSpeakers();
// dynamic-cardioid-generic, ribbon-fig8-generic, sdc-generic (MODEL §10), then large-diaphragm-condenser-generic and
// dynamic-421-style-generic. The last two are appended, so the indices of the first three do not change.
std::vector<MicModel> builtinMics();
// Eight cabinets: 1x12 open and closed, 2x12 open, closed and half-open, 4x12 closed, oversized and slanted. See
// presets/cabinets/README.md for the sources and what is assumed.
std::vector<CabinetPreset> builtinCabinets();
CabinetConfig defaultConfig();  // generic 1x12 closed, rear-loaded, dynamic mic 2 cm from cap

} // namespace bw::presets
