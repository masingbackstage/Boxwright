#pragma once
// INTERNAL to the structure module. The ShellFE radiator set-up of MODEL.md §3.2: element mesh, the axial
// stiffness split between spider and surround, and the voice-coil mass that makes the suspension mode's
// effective mass equal M_md (MODEL §2.1, §3.2 "Consistency with T/S"). structure.cpp uses it for the breakup
// modes; tests/structure use it to check the static and mass consistency directly.
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/structure/structure.hpp"
#include "shell_fe.hpp"
#include "speaker_mesh.hpp"

namespace bw::structure::detail {

// Relative threshold of the consistency warnings (MODEL §2.1, §3.1, §3.2: "warn > 5 %").
inline constexpr double kConsistencyWarnRelative = 0.05;

// Refusal bound on the FE suspension mode: |omega_FE0 / (1/sqrt(M_md C_ms)) - 1| above this means the lowest FE mode is
// a bending mode of the shell, not the piston, and the radiator is outside the model (MODEL §3.2, consistency with T/S).
// Set to the consistency-warning bound. Measured: 0.3 % (rigid flat disc), 0.3-0.9 % (shipped generic presets),
// 3.0 % (flat disc at bending x 1e3, accepted), 12.9 % and -58 % (flat disc at x 1e2 and x 1, refused).
inline constexpr double kSuspensionModeMaxRelative = 0.05;

struct RadiatorModel {
    SpeakerMesh speaker;               // element mesh and front-surface samples
    fe::Boundary bc;                   // surround spring k_su and spider k_sp (after the static split)
    double voiceCoilMass = 0.0;        // kg: m_vc used in the solve (the preset value if given, else derived)
    double derivedVoiceCoilMass = 0.0; // kg: the value that gives m_eff = M_md (0 if the shell alone is too heavy)
    std::vector<std::string> warnings;
};

// Static split and voice-coil mass for the ShellFE model (MODEL §3.2). Deterministic.
RadiatorModel buildRadiator(const SpeakerPreset& sp, double Mmd, const StructureOptions& opt);

} // namespace bw::structure::detail
