// Unflanged circular piston / open-pipe end radiation impedance (Levine & Schwinger 1948), from the rational
// approximations of Silva, Guillemain, Kergomard, Mallaroni & Norris, J. Sound Vib. 322 (2009) 255–263
// (arXiv:0811.3625), Eqs. (21)–(22) with the unflanged column of their Table 1. The fits are non-causal (2,6)
// Padé forms in x = ka and are accurate to about 2 % for ka < 3.
//
// Convention: the paper uses e^{−jωt}; here e^{+jωt} (MODEL §0), so the reflection coefficient is conjugated:
//     R̄ = −|R| e^{−j2kL},  Z_r = (1 + R̄)/(1 − R̄),  Z = (ρc/πa²) Z_r,  L = a·(L/a).
// For R̄ = −ρ e^{−jθ} the quotient simplifies to the closed form used below:
//     Re Z_r = (1 − ρ²)/(1 + 2ρ cos θ + ρ²),   Im Z_r = 2ρ sin θ/(1 + 2ρ cos θ + ρ²).
// Checks (tested): Im Z_r / (ka) → η = 0.6133 (end correction δ/a) and Re Z_r → (ka)²/4 as ka → 0.
#include "boxwright/radiation/radiation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "boxwright/physics/constants.hpp"

namespace bw::radiation {

namespace {

// Silva et al. (2009) Table 1, unflanged column. β = ½ follows from the low-frequency limit Re Z_r → (ka)²/4
// (the flanged value is β = 1, consistent with the baffled piston's (2ka)²/8 in radiation.hpp).
constexpr double kBeta = 0.5;
constexpr double kA1 = 0.800;
constexpr double kA2 = 0.266;
constexpr double kA3 = 0.0263;
constexpr double kB1 = 0.0599;
constexpr double kB2 = 0.238;
constexpr double kB3 = -0.0153;
constexpr double kB4 = 0.00150;

// The fit is about 2 % accurate for ka < 3. Above that the reflection coefficient decays towards zero (the
// fit's |R| → 0 as ka → ∞), so the impedance is blended to the plane-wave match Z_r → 1, i.e. ρc/(πa²), over
// ka ∈ [3, 3.83] with a C¹ smoothstep, and is exactly ρc/(πa²) above 3.83 (first zero of J1). This blend is a
// documented approximation, not a fitted region: the next model up (the exact Levine–Schwinger series) is not
// implemented in this module.
constexpr double kBlendStart = 3.0;
constexpr double kBlendEnd = 3.83;

} // namespace

cplx unflangedPistonImpedance(double k, double a, const Air& air) {
    if (!(a > 0.0)) throw std::invalid_argument("unflangedPistonImpedance: radius must be positive");
    const double x = k * a;
    const double x2 = x * x;
    const double x4 = x2 * x2;
    const double x6 = x4 * x2;
    const double eta = bw::constants::kUnflangedEndCorrection;

    // |R|, Silva Eq. (21): (1 + a1 x²)/(1 + (β + a1)x² + a2 x⁴ + a3 x⁶).
    const double rho = (1.0 + kA1 * x2) / (1.0 + (kBeta + kA1) * x2 + kA2 * x4 + kA3 * x6);
    // L/a, Silva Eq. (22): η (1 + b1 x²)/(1 + b2 x² + b3 x⁴ + b4 x⁶). The end correction is δ = η a at x → 0.
    const double lengthOverA = eta * (1.0 + kB1 * x2) / (1.0 + kB2 * x2 + kB3 * x4 + kB4 * x6);
    const double theta = 2.0 * k * a * lengthOverA;  // θ = 2kL

    const double den = 1.0 + 2.0 * rho * std::cos(theta) + rho * rho;
    const cplx zFit{(1.0 - rho * rho) / den, 2.0 * rho * std::sin(theta) / den};

    // Smooth blend to the plane-wave match (see the note above the constants).
    const double t = std::clamp((x - kBlendStart) / (kBlendEnd - kBlendStart), 0.0, 1.0);
    const double w = t * t * (3.0 - 2.0 * t);
    const cplx zr = (1.0 - w) * zFit + w * cplx{1.0, 0.0};

    return (air.rhoC() / (kPi * a * a)) * zr;
}

} // namespace bw::radiation
