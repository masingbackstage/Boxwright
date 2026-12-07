// Radiator set-up (MODEL §3.2): static stiffness split and voice-coil mass. See radiator.hpp.
#include "radiator.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace bw::structure::detail {
namespace {

constexpr double kMassTolerance = 1e-4;  // relative tolerance on m_eff = M_md (MODEL §3.2)
constexpr int kMaxMassIterations = 10;   // secant iterations (MODEL §3.2)
constexpr double kStaticTolerance = 1e-6; // roundoff allowance on the static-stiffness check

std::string percentText(double relative) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.2f %%", 100.0 * relative);
    return buf;
}

// Voice-coil mass m that makes the suspension mode's effective mass equal M_md. m_eff(m) = m + (shell part),
// which is almost linear in m with slope ≈ 1, so a secant iteration converges in a few steps (MODEL §3.2).
// If the shell alone already has m_eff(0) ≥ M_md, no m ≥ 0 reaches M_md: return 0 and report the excess.
double deriveVoiceCoilMass(fe::ShellSystem& sys, double Mmd, std::vector<std::string>& warnings) {
    std::vector<double> shape;
    const double shellMass = sys.lowestModeEffectiveMass(0.0, shape);
    if (shellMass >= Mmd) {
        warnings.push_back("shell mass exceeds M_md by " + percentText(shellMass / Mmd - 1.0) +
                           ": no voice-coil mass >= 0 reproduces M_md; voice-coil mass set to 0");
        return 0.0;
    }
    // Start from m_a = 0 and the linear guess m_b = M_md − m_eff(0).
    double ma = 0.0;
    double fa = shellMass - Mmd;
    double mb = Mmd - shellMass;
    double fb = sys.lowestModeEffectiveMass(mb, shape) - Mmd;
    for (int it = 0; it < kMaxMassIterations && std::abs(fb) > kMassTolerance * Mmd; ++it) {
        const double denom = fb - fa;
        if (denom == 0.0) break;
        const double mc = std::max(0.0, mb - fb * (mb - ma) / denom);
        ma = mb;
        fa = fb;
        mb = mc;
        fb = sys.lowestModeEffectiveMass(mb, shape) - Mmd;
    }
    if (std::abs(fb) > kMassTolerance * Mmd) {
        warnings.push_back("voice-coil mass iteration did not reach the 1e-4 relative tolerance");
    }
    return mb;
}

} // namespace

RadiatorModel buildRadiator(const SpeakerPreset& sp, double Mmd, const StructureOptions& opt) {
    RadiatorModel out;
    out.speaker = buildSpeakerMesh(sp, opt);
    const double kTot = 1.0 / sp.Cms;  // total static axial stiffness at the neck, N/m
    const double f = std::clamp(sp.surroundStiffnessFraction, 0.0, 1.0);
    out.bc.outerSpring = f * kTot;     // k_su (MODEL §3.2: k_su/k_tot = surroundStiffnessFraction)
    out.bc.outerSpringEta = sp.surround.lossFactor;

    // Static split (MODEL §3.2). The spider sits at the neck and the shell is attached to the frame through k_su
    // only, so the neck-referred stiffness is k_sp + S, where S = 1/(compliance with k_sp = 0) does not depend on
    // k_sp. One linear step is therefore exact: k_sp = 1/C_ms − S. If the shell is free (k_su = 0) its compliance
    // with k_sp = 0 is infinite and S = 0, which gives k_sp = 1/C_ms directly.
    double shellStiffness = 0.0;
    {
        fe::ShellSystem alone(out.speaker.mesh, out.bc);
        const double c0 = alone.neckCompliance();
        if (std::isfinite(c0) && c0 > 0.0) shellStiffness = 1.0 / c0;
    }
    double kSp = kTot - shellStiffness;
    if (kSp < 0.0) {
        out.warnings.push_back("shell is stiffer than 1/C_ms at the neck: spider stiffness set to zero");
        kSp = 0.0;
    }
    out.bc.neckSpring = kSp;

    fe::ShellSystem sys(out.speaker.mesh, out.bc);
    const double kCheck = 1.0 / sys.neckCompliance();
    if (!(std::abs(kCheck / kTot - 1.0) <= kStaticTolerance)) {
        out.warnings.push_back("static neck stiffness differs from 1/C_ms by " + percentText(kCheck / kTot - 1.0));
    }

    // Voice-coil mass (MODEL §3.2): derived so that the suspension mode's effective mass equals M_md.
    out.derivedVoiceCoilMass = deriveVoiceCoilMass(sys, Mmd, out.warnings);
    if (sp.voiceCoilMass >= 0.0) {
        // A preset value is used as given, and checked against the derived value (5 % tolerance).
        out.voiceCoilMass = sp.voiceCoilMass;
        const double d = out.derivedVoiceCoilMass;
        if (d <= 0.0 || std::abs(sp.voiceCoilMass - d) > kConsistencyWarnRelative * d) {
            out.warnings.push_back("preset voiceCoilMass differs from the value that gives M_md by more than 5 %");
        }
    } else {
        out.voiceCoilMass = out.derivedVoiceCoilMass;
    }
    return out;
}

} // namespace bw::structure::detail
