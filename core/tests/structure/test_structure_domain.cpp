// Domain of the FE suspension model (MODEL §3.2) on a flat rigid disc, the rigid limit used by the piston sanity test in
// tests/fit, and the refusal of a flexible flat disc whose lowest constrained mode is a bending mode. Tagged [structure][domain].
//
// Tolerances, justified rather than fitted:
//  * q0 = pi r_s^2 within 1 %. The rigid-limit deviation is 0.25 % at bending stiffness x 1e4 and falls roughly as 1/E (3.05 % at
//    x 1e3, 0.002 % at x 1e6). 1 % is four times the value at x 1e4, and below the area change of a 1 mm error in the
//    radius of this disc (2 x 1 mm / 130 mm = 1.5 %), so a convention error of that size would still be caught.
//  * mode 0 on the suspension frequency within 1 %: 0.28 % at x 1e4; the shipped generic presets are at 0.30-0.87 %.
//  * refusal bound 5 % (detail::kSuspensionModeMaxRelative, the module's consistency-warning bound). Accepted at +3.0 %
//    (x 1e3); refused at +12.9 % (x 1e2) and at -58 % (x 1).
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <string>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/structure/structure.hpp"

namespace bws = bw::structure;

namespace {

constexpr double kTwoPi = 2.0 * std::numbers::pi;

// Diaphragm mass M_md = M_ms - 2 M_air,free (MODEL §2.1), with M_air,free = rho pi a^2 (end correction) a, a = sqrt(S_d/pi).
double diaphragmMass(const bw::SpeakerPreset& sp) {
    const double a = std::sqrt(sp.Sd / std::numbers::pi);
    const double rho = bw::makeAir().rho;
    const double airFree = rho * std::numbers::pi * a * a * bw::constants::kFreeAirLoadEndCorrection * a;
    return sp.Mms - 2.0 * airFree;
}

// The generic defaults as a flat disc of area S_d (no recess, dust-cap dome or roll; r_s = a), with the bending stiffness
// of the cone, dust cap and surround multiplied by `scale`.
bw::SpeakerPreset flatDisc(double scale) {
    bw::SpeakerPreset sp;
    sp.breakupModel = bw::BreakupModelKind::ShellFE;
    const double a = std::sqrt(sp.Sd / std::numbers::pi);
    sp.geometry.depth = 0.0;
    sp.geometry.dustCapHeight = 0.0;
    sp.geometry.surroundHeight = 0.0;
    sp.geometry.outerRadius = a - sp.geometry.surroundWidth;
    sp.cone.youngsModulus *= scale;
    sp.dustCap.youngsModulus *= scale;
    sp.surround.youngsModulus *= scale;
    return sp;
}

}  // namespace

TEST_CASE("flat rigid disc: mode 0 volume displacement equals pi r_s^2 within 1 percent", "[structure][domain]") {
    const bw::SpeakerPreset sp = flatDisc(1e4);
    const double Mmd = diaphragmMass(sp);
    const bws::StructuralModes m = bws::computeModes(sp, Mmd, bws::StructureOptions{});
    REQUIRE(!m.volumeDisp.empty());
    const double rs = sp.geometry.outerRadius + sp.geometry.surroundWidth;
    const double ratio = m.volumeDisp[0] / (std::numbers::pi * rs * rs);
    std::printf("flat rigid disc: q0 / (pi r_s^2) = %.6f (r_s = %.5f m, S_d = %.5f m^2)\n", ratio, rs, sp.Sd);
    CHECK(std::abs(ratio - 1.0) <= 0.01);
}

TEST_CASE("flat rigid disc: mode 0 is the suspension mode within 1 percent", "[structure][domain]") {
    const bw::SpeakerPreset sp = flatDisc(1e4);
    const double Mmd = diaphragmMass(sp);
    const bws::StructuralModes m = bws::computeModes(sp, Mmd, bws::StructureOptions{});
    REQUIRE(!m.omega.empty());
    const double ref = 1.0 / std::sqrt(Mmd * sp.Cms);
    const double err = m.omega[0] / ref - 1.0;
    std::printf("flat rigid disc: mode 0 = %.3f Hz, suspension %.3f Hz, error %+.3f %%\n", m.omega[0] / kTwoPi,
                ref / kTwoPi, 100.0 * err);
    CHECK(std::abs(err) <= 0.01);
}

TEST_CASE("flat floppy disc: the suspension-mode check refuses it with std::invalid_argument", "[structure][domain]") {
    for (const double scale : {1.0, 1e2}) {
        const bw::SpeakerPreset sp = flatDisc(scale);
        const double Mmd = diaphragmMass(sp);
        bool refused = false;
        try {
            (void)bws::computeModes(sp, Mmd, bws::StructureOptions{});
        } catch (const std::invalid_argument& e) {
            refused = true;
            std::printf("flat disc at bending x %g: %s\n", scale, e.what());
            CHECK(std::string(e.what()).find("suspension mode") != std::string::npos);
        }
        CHECK(refused);
    }
}

TEST_CASE("flat disc at bending x 1e3 (mode 0 +3 %) is accepted by the suspension-mode check", "[structure][domain]") {
    const bw::SpeakerPreset sp = flatDisc(1e3);
    const double Mmd = diaphragmMass(sp);
    bws::StructuralModes m;
    REQUIRE_NOTHROW(m = bws::computeModes(sp, Mmd, bws::StructureOptions{}));
    REQUIRE(!m.omega.empty());
    const double ref = 1.0 / std::sqrt(Mmd * sp.Cms);
    const double err = m.omega[0] / ref - 1.0;
    std::printf("flat disc at bending x 1e3: mode 0 error %+.3f %% (accepted, bound 5 %%)\n", 100.0 * err);
    CHECK(std::abs(err) <= 0.05);
}
