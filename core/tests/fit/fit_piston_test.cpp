// Forward-model sanity against the analytic rigid piston (MODEL §5.5 baffled-piston radiation; tolerance of §16 test 3).
//
// Asserted radiator: the generic 12-inch preset made rigid and flat. Its cone, dust cap and surround keep their density,
// thickness, loss, Poisson ratio and T/S parameters; only the bending stiffness is multiplied by kRigidScale, and the
// geometry becomes a disc of area S_d (no recess, dust-cap dome or roll; outer radius a - surroundWidth), so that
// r_s = a = pistonRadius and the projected area pi r_s^2 = S_d. Production grid and anchors, infinite baffle, 1 m, 2.83 V,
// rigid mode only (includeBreakupModes = false).
//
// Why this radiator. The reference is a rigid flat piston, so the forward model can only be compared with it where the
// radiator is rigid. Dropping the bending modes is a good approximation when they lie well above the band. The criterion
// comes from the band edge, not from any residual: the first non-suspension FE mode must be at least 3 x 400 Hz = 1200 Hz
// (a factor of three separation from the band top, the usual modal-separation rule). The criterion is sufficient, not
// sharp. FE mode 0 must sit on the suspension frequency and q0 must equal pi r_s^2; both are asserted as preconditions.
//
// Not asserted. The shipped generic cone does not meet the criterion: its first bending mode is at 359 Hz, inside the band,
// so the rigid-only model is outside its domain for that preset. It is printed by the diagnostic test at the end.
//
// Tolerance: 0.2 dB, the on-axis tolerance of MODEL §16 test 3, not widened. Test 3 states the piston at a = 0.1 m;
// the same formula is used here at a = 0.130 m.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/fit/fit.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/structure/structure.hpp"

#include "fit_support.hpp"

using namespace bw;

namespace {

constexpr double kBandLoHz = 200.0;
constexpr double kBandHiHz = 400.0;
constexpr double kPistonToleranceDb = 0.2;  // MODEL §16 test 3 (radiation module, on axis); not widened
constexpr double kRigidScale = 1e4;         // bending-stiffness multiplier of the rigid test radiator (header)

// Bending stiffness of the cone, dust cap and surround multiplied by `scale`; T/S parameters and density unchanged.
SpeakerPreset stiffened(SpeakerPreset sp, double scale) {
    sp.cone.youngsModulus *= scale;
    sp.dustCap.youngsModulus *= scale;
    sp.surround.youngsModulus *= scale;
    return sp;
}

// The generic preset as a flat rigid disc of area S_d: no recess, dust-cap dome or roll, and r_s = a.
SpeakerPreset rigidFlatDisc() {
    SpeakerPreset sp = fit::readSpeakerJson(fit::test::genericPresetPath());
    const double a = std::sqrt(sp.Sd / std::numbers::pi);
    sp.geometry.depth = 0.0;
    sp.geometry.dustCapHeight = 0.0;
    sp.geometry.surroundHeight = 0.0;
    sp.geometry.outerRadius = a - sp.geometry.surroundWidth;
    return stiffened(sp, kRigidScale);
}

// On-axis pressure of a baffled piston of radius a and area S, with the drive of the reference (MODEL §16 test 3):
//   p = 2 rho c |v| |sin(k (sqrt(d^2 + a^2) - d) / 2)|,  v = Bl V / (Ze Z_tot + Bl^2),  Z_tot = Z_0 + 2 S^2 Z_ac.
double pistonDb(const SpeakerPreset& sp, const driver::DerivedTS& ts, const Air& air, const fit::Condition& c,
                double a, double S, double fHz) {
    const double w = kTwoPi * fHz;
    const double kw = w / air.c;
    const double d = c.distance;
    const cplx zAc = radiation::baffledPistonImpedance(kw, a, air);
    const cplx zTot = driver::rigidModeImpedance(sp, ts, w) + 2.0 * S * S * zAc;
    const cplx ze = driver::voiceCoilImpedance(sp, w);
    const double v = std::abs(sp.Bl / (ze * zTot + sp.Bl * sp.Bl)) * c.volts;
    const double p = 2.0 * air.rhoC() * v * std::abs(std::sin(kw * (std::sqrt(d * d + a * a) - d) / 2.0));
    return 20.0 * std::log10(p / constants::kReferencePressurePa);
}

// Modal set-up of the forward model (fit/forward.cpp driverAloneLevelDb).
structure::StructuralModes forwardModes(const SpeakerPreset& sp, const driver::DerivedTS& ts, const fit::FitOptions& o) {
    structure::StructureOptions so;
    so.fMax = std::min(0.5 * o.sampleRate, constants::kStructureFMaxCapHz);
    so.elementsPerBendingWavelength = o.elementsPerBendingWavelength;
    return structure::computeModes(sp, ts.Mmd, so);
}

double worstAbs(const std::vector<double>& d) {
    double w = 0.0;
    for (double x : d) w = std::max(w, std::fabs(x));
    return w;
}

}  // namespace

TEST_CASE("forward model of a flat rigid disc matches the analytic rigid piston, 200-400 Hz, within 0.2 dB",
          "[fit][piston]") {
    const SpeakerPreset sp = rigidFlatDisc();
    const Air air = makeAir();
    const driver::DerivedTS ts = driver::deriveTS(sp, air);
    const fit::Condition c = fit::test::infiniteCondition();
    fit::FitOptions o;  // production grid and anchors
    o.includeBreakupModes = false;

    // Preconditions of the rigid-only comparison (see the header comment).
    const structure::StructuralModes m = forwardModes(sp, ts, o);
    REQUIRE(!m.omega.empty());
    REQUIRE(!m.volumeDisp.empty());
    const double rs = sp.geometry.outerRadius + sp.geometry.surroundWidth;
    const double omega0 = 1.0 / std::sqrt(ts.Mmd * sp.Cms);
    CHECK(std::abs(rs / ts.pistonRadius - 1.0) <= 1e-9);                             // the aperture is the reference piston
    CHECK(std::abs(m.omega[0] / omega0 - 1.0) <= 0.01);                               // mode 0 is the suspension mode (§3.2)
    if (m.omega.size() > 1) CHECK(m.omega[1] / kTwoPi >= 3.0 * kBandHiHz);           // first bending mode above 1200 Hz
    CHECK(std::abs(m.volumeDisp[0] / (std::numbers::pi * rs * rs) - 1.0) <= 0.01);  // q0 = pi r_s^2 (rigid limit)

    const double df = o.sampleRate / o.nfft;
    const auto kLo = static_cast<std::size_t>(std::ceil(kBandLoHz / df));
    const auto kHi = static_cast<std::size_t>(std::floor(kBandHiHz / df));
    const std::vector<double> level = fit::driverAloneLevelDb(sp, c, o, kLo, kHi);

    double worst = 0.0, worstHz = 0.0;
    std::printf("\n  f [Hz]   forward [dB]  piston [dB]  forward - piston\n");
    for (std::size_t i = 0; i < level.size(); ++i) {
        const double f = static_cast<double>(kLo + i) * df;
        const double ref = pistonDb(sp, ts, air, c, ts.pistonRadius, sp.Sd, f);
        const double diff = level[i] - ref;
        std::printf("%8.1f %13.3f %12.3f %+15.3f\n", f, level[i], ref, diff);
        REQUIRE(std::isfinite(level[i]));
        if (std::fabs(diff) > worst) {
            worst = std::fabs(diff);
            worstHz = f;
        }
    }
    std::printf("worst |forward - piston| = %.4f dB at %.1f Hz (tolerance %.1f dB)\n", worst, worstHz, kPistonToleranceDb);
    CHECK(worst <= kPistonToleranceDb);
}

TEST_CASE("front-loaded forward model refuses a dust cap that rises above the surround top", "[fit][domain]") {
    SpeakerPreset sp = fit::readSpeakerJson(fit::test::genericPresetPath());
    sp.geometry.depth = 0.0;  // the 12 mm dust cap then rises to z = +12 mm, above the surround top at 5 mm
    fit::FitOptions o;
    o.includeBreakupModes = false;
    REQUIRE_THROWS_AS(fit::driverAloneLevelDb(sp, fit::test::infiniteCondition(), o, 35, 68), std::invalid_argument);
}

// Diagnostic, not asserted except that every level is finite. The shipped generic cone is not a rigid piston in the band:
// its first bending mode (about 359 Hz) lies inside 200-400 Hz, so the rigid-only model is outside its domain there, and
// the full model (with that mode) is printed beside it. For the rigid conical radiator (same geometry, bending x 1e4) the
// difference from the Sd piston is split into
//   (a) conical forward minus flat-disc forward (geometry),
//   (b) conical forward minus the piston of area q0 (front load: recess, dust cap, roll, aperture),
//   (c) q0 piston minus Sd piston, with its radius part and its coupling-area part,
// and the rigid conical radiator is swept over recess depth with the dust-cap height set to 0.
TEST_CASE("diagnostic: generic conical preset against the analytic piston (printed, not asserted)",
          "[fit][piston][diagnostic]") {
    const SpeakerPreset generic = fit::readSpeakerJson(fit::test::genericPresetPath());
    const Air air = makeAir();
    const fit::Condition c = fit::test::infiniteCondition();
    const fit::FitOptions base;  // production grid and anchors
    const double df = base.sampleRate / base.nfft;
    const auto kLo = static_cast<std::size_t>(std::ceil(kBandLoHz / df));
    const auto kHi = static_cast<std::size_t>(std::floor(kBandHiHz / df));
    auto freq = [&](std::size_t i) { return static_cast<double>(kLo + i) * df; };
    auto levels = [&](const SpeakerPreset& sp, bool breakup) {
        fit::FitOptions o = base;
        o.includeBreakupModes = breakup;
        return fit::driverAloneLevelDb(sp, c, o, kLo, kHi);
    };

    // (1) As shipped: rigid-only and full forward models against the Sd piston.
    {
        const driver::DerivedTS ts = driver::deriveTS(generic, air);
        const structure::StructuralModes m = forwardModes(generic, ts, base);
        std::printf("\n  as shipped, first FE modes [Hz]:");
        for (std::size_t n = 0; n < std::min<std::size_t>(3, m.omega.size()); ++n) std::printf(" %.1f", m.omega[n] / kTwoPi);
        std::printf("\n");
        const std::vector<double> lr = levels(generic, false);
        const std::vector<double> lf = levels(generic, true);
        std::vector<double> dRigid, dFull, dBreak;
        for (std::size_t i = 0; i < lr.size(); ++i) {
            const double ref = pistonDb(generic, ts, air, c, ts.pistonRadius, generic.Sd, freq(i));
            dRigid.push_back(lr[i] - ref);
            dFull.push_back(lf[i] - ref);
            dBreak.push_back(lf[i] - lr[i]);
            CHECK(std::isfinite(lf[i]));
        }
        std::printf("  worst |rigid-only - piston| %.3f dB, |full - piston| %.3f dB, |full - rigid-only| %.3f dB\n",
                    worstAbs(dRigid), worstAbs(dFull), worstAbs(dBreak));
    }

    // (2) Rigid conical radiator: decomposition of the difference from the Sd piston.
    {
        const SpeakerPreset rc = stiffened(generic, kRigidScale);
        const driver::DerivedTS ts = driver::deriveTS(rc, air);
        const structure::StructuralModes m = forwardModes(rc, ts, base);
        const double q0 = m.volumeDisp[0];
        const double aQ = std::sqrt(q0 / std::numbers::pi);
        const double rsRc = rc.geometry.outerRadius + rc.geometry.surroundWidth;
        std::printf("\n  rigid conical (bending x 1e4): mode 0 %.2f Hz, first bending mode %.1f Hz (0 = none below fMax), "
                    "q0/S_d %.5f, q0 radius %.5f m, r_s %.5f m\n",
                    m.omega[0] / kTwoPi, m.omega.size() > 1 ? m.omega[1] / kTwoPi : 0.0, q0 / rc.Sd, aQ, rsRc);
        const std::vector<double> lc = levels(rc, false);
        const std::vector<double> lflat = levels(rigidFlatDisc(), false);
        std::vector<double> total, a, flat, b, cQ, cRadius, cArea;
        for (std::size_t i = 0; i < lc.size(); ++i) {
            const double f = freq(i);
            const double rK = pistonDb(rc, ts, air, c, ts.pistonRadius, rc.Sd, f);
            const double rQ = pistonDb(rc, ts, air, c, aQ, q0, f);
            total.push_back(lc[i] - rK);
            a.push_back(lc[i] - lflat[i]);
            flat.push_back(lflat[i] - rK);
            b.push_back(lc[i] - rQ);
            cQ.push_back(rQ - rK);
            cRadius.push_back(pistonDb(rc, ts, air, c, aQ, rc.Sd, f) - rK);
            cArea.push_back(pistonDb(rc, ts, air, c, ts.pistonRadius, q0, f) - rK);
            CHECK(std::isfinite(lc[i]));
        }
        std::printf("  worst |total| %.3f = worst |(a)| %.3f (+ flat residual %.3f); worst |(b)| %.3f; "
                    "worst |(c)| %.3f (radius %.3f, area %.3f)\n",
                    worstAbs(total), worstAbs(a), worstAbs(flat), worstAbs(b), worstAbs(cQ), worstAbs(cRadius),
                    worstAbs(cArea));
        std::printf("    f [Hz]   conical  total    (a)      flat     (b)      (c)      radius   area\n");
        for (std::size_t i = 0; i < lc.size(); i += 4)
            std::printf("  %8.1f %8.3f %+8.3f %+8.3f %+8.3f %+8.3f %+8.3f %+8.3f %+8.3f\n", freq(i), lc[i], total[i], a[i],
                        flat[i], b[i], cQ[i], cRadius[i], cArea[i]);
    }

    // (3) Recess depth of the rigid conical radiator, dust-cap height 0 (the apex must stay at or below the aperture).
    std::printf("\n  recess depth sweep (rigid, dust-cap height 0):\n");
    for (const double h : {0.0, 0.010, 0.020, 0.040, 0.058}) {
        SpeakerPreset s = stiffened(generic, kRigidScale);
        s.geometry.depth = h;
        s.geometry.dustCapHeight = 0.0;
        const driver::DerivedTS ts = driver::deriveTS(s, air);
        const structure::StructuralModes m = forwardModes(s, ts, base);
        const double q0 = m.volumeDisp[0];
        const double aQ = std::sqrt(q0 / std::numbers::pi);
        const std::vector<double> l = levels(s, false);
        std::vector<double> dSd, dQ;
        for (std::size_t i = 0; i < l.size(); ++i) {
            const double f = freq(i);
            dSd.push_back(l[i] - pistonDb(s, ts, air, c, ts.pistonRadius, s.Sd, f));
            dQ.push_back(l[i] - pistonDb(s, ts, air, c, aQ, q0, f));
            CHECK(std::isfinite(l[i]));
        }
        std::printf("    recess %4.1f mm: worst |forward - Sd piston| %.3f dB, worst |forward - q0 piston| %.3f dB\n",
                    1000.0 * h, worstAbs(dSd), worstAbs(dQ));
    }
}
