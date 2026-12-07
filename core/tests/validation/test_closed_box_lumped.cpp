// Validation test 1a (MODEL §16): lumped closed box. Modes n > 0 disabled, no losses, no truncation residual,
// and the external air load fixed at the free-air mass on both sides (2 M_air,free, MODEL §2.1) so the moving
// mass is exactly M_ms. Then the box adds only the compliance V_net/(ρc²) and
//   f_c = f_s √(1 + V_as/V_b),  Q_tc = Q_ts √(1 + V_as/V_b),  V_b = V_net,
// within 0.5 % for V_b ∈ {20, 40, 80, 160} L. f_c is the zero of Im Z_mech; Q_tc = ω_c M / (R_ms + (Bl)²/R_e)
// with M from an exact local mass/stiffness fit of Im Z_mech (the same definition as the engine diagnostic).
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

using namespace bw;

namespace {

// Cubic internal box of net volume ≈ V (the driver displacement is subtracted by the cavity model; V_b below is
// the model's own V_net, so the exact shape does not matter for the lumped check).
CabinetConfig boxOfVolume(double V) {
    CabinetConfig c = presets::defaultConfig();
    const double L = std::cbrt(V + c.speaker.geometry.displacementVolume);
    Cabinet& cab = c.cabinet;
    cab.layout = Layout::Custom;
    cab.backType = BackType::Closed;
    cab.liningThickness = 0.0;
    cab.fillFraction = 0.0;
    cab.bracingVolume = 0.0;
    cab.width = L + 2.0 * cab.wallThickness;
    cab.height = L + 2.0 * cab.wallThickness;
    cab.depth = L + cab.baffleThickness + cab.backThickness;
    cab.drivers = {DriverPlacement{0.5 * cab.width, 0.5 * cab.height, std::nullopt}};
    return c;
}

} // namespace

TEST_CASE("test 1a: lumped closed box, f_c and Q_tc follow sqrt(1 + Vas/Vb) within 0.5 %",
          "[validation][test1][test1a]") {
    const Air air = makeAir(20.0);
    for (const double litres : {20.0, 40.0, 80.0, 160.0}) {
        const CabinetConfig c = boxOfVolume(litres * 1e-3);
        const SpeakerPreset& sp = c.speaker;
        const driver::DerivedTS ts = driver::deriveTS(sp, air);
        cavity::CavityOptions opt;
        opt.enableModes = false;
        opt.enableLosses = false;
        opt.enableResidual = false;
        const cavity::CavityModel cav(c, air, opt);
        const double Vb = cav.geometry().Vnet;

        // Total mechanical impedance of the rigid piston: in-vacuo diaphragm + free-air mass both sides + box.
        const double S2 = sp.Sd * sp.Sd;
        std::vector<cplx> Zr;
        auto imZ = [&](double f) {
            const double w = kTwoPi * f;
            cav.rearImpedance(w, Zr);
            const cplx z = driver::rigidModeImpedance(sp, ts, w) + cplx{0.0, w * 2.0 * ts.airLoadFreePerSide} +
                           S2 * Zr[0];
            return z;
        };
        // Bisection on Im Z_mech = 0 between f_s and 4 f_s.
        double lo = ts.fs, hi = 4.0 * ts.fs;
        REQUIRE(imZ(lo).imag() < 0.0);
        REQUIRE(imZ(hi).imag() > 0.0);
        for (int it = 0; it < 200; ++it) {
            const double mid = 0.5 * (lo + hi);
            (imZ(mid).imag() < 0.0 ? lo : hi) = mid;
        }
        const double fc = 0.5 * (lo + hi);
        // Local fit Im Z = ωM − K/ω at fc(1 ± 1e-4): exact for a mass–spring, which this lumped system is.
        const double f1 = fc * (1.0 - 1e-4), f2 = fc * (1.0 + 1e-4);
        const double w1 = kTwoPi * f1, w2 = kTwoPi * f2;
        const double y1 = imZ(f1).imag(), y2 = imZ(f2).imag();
        // y = wM − K/w  →  y·w = w²M − K
        const double M = (y2 * w2 - y1 * w1) / (w2 * w2 - w1 * w1);
        const double R = imZ(fc).real() + sp.Bl * sp.Bl / sp.Re;
        const double Qtc = kTwoPi * fc * M / R;

        const double ratio = std::sqrt(1.0 + ts.Vas / Vb);
        const double fcRef = ts.fs * ratio, QtcRef = ts.Qts * ratio;
        std::printf("[test1a] Vb = %6.2f L: fc %.3f Hz (ref %.3f, %+.4f %%), Qtc %.4f (ref %.4f, %+.4f %%), M %.5f kg "
                    "(Mms %.5f)\n",
                    Vb * 1e3, fc, fcRef, 100.0 * (fc / fcRef - 1.0), Qtc, QtcRef, 100.0 * (Qtc / QtcRef - 1.0), M,
                    sp.Mms);
        CHECK(std::abs(fc / fcRef - 1.0) <= 0.005);
        CHECK(std::abs(Qtc / QtcRef - 1.0) <= 0.005);
    }
}
