#pragma once
// Speaker presets used by the driver tests (MODEL.md §16, test 5). bw::presets::builtinSpeakers() is declared
// in config/presets.hpp but not implemented on this branch or on main, so the driver tests define the three
// generic presets here. Values are those given in the task, except Sd for alnico and highpower, which the task
// does not give (see below). Cms follows from the resonance, Cms = 1/((2π f_s)² M_ms), so f_s is exact by
// construction.
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"

namespace bwtest::driver {

inline double complianceFromResonance(double fs, double mms) {
    const double omega = bw::kTwoPi * fs;
    return 1.0 / (omega * omega * mms);
}

// generic-12-ceramic: the SpeakerPreset defaults in cabinet_config.hpp.
inline bw::SpeakerPreset ceramicPreset() { return bw::SpeakerPreset{}; }

// generic-12-alnico. The task does not give Sd for this preset; the generic 12-inch value 0.0531 m² is used.
inline bw::SpeakerPreset alnicoPreset() {
    bw::SpeakerPreset sp;
    sp.id = "generic-12-alnico";
    sp.Mms = 0.019;
    sp.Cms = complianceFromResonance(95.0, sp.Mms);
    sp.Bl = 10.5;
    sp.Re = 6.4;
    sp.Rms = 1.6;
    sp.Sd = 0.0531;
    sp.Le = 0.2e-3;
    sp.R2 = 10.0;
    sp.L2 = 1.0e-3;
    return sp;
}

// generic-12-highpower. The task does not give Sd for this preset; the generic 12-inch value 0.0531 m² is used.
inline bw::SpeakerPreset highpowerPreset() {
    bw::SpeakerPreset sp;
    sp.id = "generic-12-highpower";
    sp.Mms = 0.032;
    sp.Cms = complianceFromResonance(70.0, sp.Mms);
    sp.Bl = 14.5;
    sp.Re = 5.9;
    sp.Rms = 2.6;
    sp.Sd = 0.0531;
    sp.Le = 0.35e-3;
    sp.R2 = 14.0;
    sp.L2 = 1.5e-3;
    return sp;
}

} // namespace bwtest::driver
