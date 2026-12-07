// Porous lining: Miki (1990) characteristic impedance and wavenumber (MODEL §5.3), e^{+jωt}.
#include <algorithm>
#include <cmath>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

namespace bw::cavity {

PorousProps mikiPorous(double frequency, double flowResistivity, const Air& air) {
    // X = f/σ, Miki's fit is valid for 0.01 < X < 1 (MODEL §5.3). Outside it the value is clamped and the
    // caller is told via `inRange` (the UI flags it).
    const double xRaw = frequency / flowResistivity;
    const double x = std::clamp(xRaw, 0.01, 1.0);
    const double pz = std::pow(x, -0.632);
    const double pk = std::pow(x, -0.618);
    const double omega = kTwoPi * frequency;
    // Z_c = ρc[1 + 0.070 X^-0.632 − j 0.107 X^-0.632]   (Miki 1990, e^{jωt}: Im Z_c < 0 for passive media)
    const cplx zc = air.rhoC() * cplx{1.0 + 0.070 * pz, -0.107 * pz};
    // k_c = (ω/c)[1 + 0.109 X^-0.618 − j 0.160 X^-0.618]
    const cplx kc = (omega / air.c) * cplx{1.0 + 0.109 * pk, -0.160 * pk};
    return PorousProps{zc, kc, xRaw >= 0.01 && xRaw <= 1.0};
}

cplx porousLayerSurfaceImpedance(double frequency, double flowResistivity, double thickness,
                                 const Air& air) {
    // Layer of thickness d on a rigid backing: Z_s = −j Z_c cot(k_c d) (MODEL §5.3).
    const PorousProps p = mikiPorous(frequency, flowResistivity, air);
    const cplx kd = p.kc * thickness;
    return -kJ * p.Zc * (std::cos(kd) / std::sin(kd));
}

} // namespace bw::cavity
