// Front-loaded driver duct two-port (MODEL §4.3, applied in the cavity model): convergence to the rear-loaded
// response as the duct length t_b goes to zero, linearity of the deviation in t_b, and reciprocity/passivity with
// front-loaded drivers present. Tagged [cavity]; the printed numbers are the measured values.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "cavity_test_support.hpp"

using namespace bw;
using bw::cavity::CavityModel;
using bw::cavity::CavityOptions;
using bw::cavity_test::makeCabinet;

namespace {

const double kLx = 0.6, kLy = 0.45, kLz = 0.3;

// Front-loaded and rear-loaded single-driver cabinets with baffle (duct) length tb.
CabinetConfig singleDriver(double tb, Mounting mounting) {
    CabinetConfig c = makeCabinet(kLx, kLy, kLz, BackType::Closed, {{0.222, 0.1845}}, tb);
    c.mounting.mounting = mounting;
    return c;
}

// Largest |Z_a − Z_b|/|Z_b| over a log-spaced 20 Hz … 20 kHz grid (driver 1 × 1 impedance).
double maxRelativeDeviation(const CavityModel& a, const CavityModel& b, double& worstHz) {
    std::vector<cplx> Za, Zb;
    double worst = 0.0;
    const int steps = 1000;
    for (int i = 0; i <= steps; ++i) {
        const double f = 20.0 * std::pow(1000.0, static_cast<double>(i) / steps);  // 20 Hz … 20 kHz
        a.rearImpedance(kTwoPi * f, Za);
        b.rearImpedance(kTwoPi * f, Zb);
        const double dev = std::abs(Za[0] - Zb[0]) / std::abs(Zb[0]);
        if (dev > worst) {
            worst = dev;
            worstHz = f;
        }
    }
    return worst;
}

} // namespace

// The front-loaded rear load is the rear-loaded cavity impedance seen through a plane-wave duct of length t_b and
// radius a_cut (MODEL §4.3): Z_in = (Z cos kL + jZ₀ sin kL)/(cos kL + j(Z/Z₀) sin kL), Z₀ = ρc/(πa_cut²).
// Checked at the real baffle thickness, below f_switch/√2 where the continuum weight is zero (§5.4); the duct
// two-port is applied to the full cavity load at all frequencies.
// (An earlier "agree to 1e-6 at t_b = 1 µm" bound was ill-posed: the first-order deviation is kL·|Z/Z₀ − Z₀/Z|,
// which reaches 5e-4 at 1 µm on cavity resonances where |Z| ≈ 13 Z₀; the linearity test below covers t_b → 0.)
TEST_CASE("rear duct: front-loaded load equals the exact duct two-port transform of the rear-loaded load",
          "[cavity][mounting]") {
    const Air air = makeAir(20.0);
    const double tb = 0.018;
    const CabinetConfig cf = singleDriver(tb, Mounting::FrontLoaded);
    const CavityModel front(cf, air, CavityOptions{});
    const CavityModel rear(singleDriver(tb, Mounting::RearLoaded), air, CavityOptions{});
    const double aCut = cf.mounting.cutoutRadius;
    const double Z0 = air.rhoC() / (kPi * aCut * aCut);
    const double fTop = front.switchFrequency() / std::sqrt(2.0) * 0.99;
    std::vector<cplx> Zf, Zr;
    double worst = 0.0, worstHz = 0.0;
    for (int i = 0; i <= 2000; ++i) {
        const double f = 20.0 * std::pow(fTop / 20.0, i / 2000.0);
        front.rearImpedance(kTwoPi * f, Zf);
        rear.rearImpedance(kTwoPi * f, Zr);
        const double kL = kTwoPi * f / air.c * tb;
        const cplx Z = Zr[0];
        const cplx Zin = (Z * std::cos(kL) + kJ * Z0 * std::sin(kL)) / (std::cos(kL) + kJ * (Z / Z0) * std::sin(kL));
        const double dev = std::abs(Zf[0] - Zin) / std::abs(Zin);
        if (dev > worst) { worst = dev; worstHz = f; }
    }
    std::printf("[duct] t_b = 18 mm: max |Z_front - T(Z_rear)|/|T(Z_rear)| = %.3e at %.1f Hz (20 Hz-%.0f Hz)\n", worst,
                worstHz, fTop);
    REQUIRE(worst <= 1e-9);
}

TEST_CASE("rear duct: the front/rear deviation is linear in t_b (0.1 um vs 1 um)", "[cavity][mounting]") {
    // The duct is a two-port with kL = ωt_b/c ≪ 1, so the deviation is first order in t_b and a 10× longer duct gives
    // a 10× larger maximum deviation. The next term of the expansion has relative size kL·|Z|/Z₀ (MODEL §4.3). At the
    // worst frequency, the top of the grid where |Z|/Z₀ ≈ 14.7 (residual and continuum mass, MODEL §5.2, §5.4), that
    // term is 0.5 % of the first-order deviation at 1 µm and 5.7 % at 10 µm, and the latter breaks the 1 % bound. The
    // arms are therefore 0.1 µm and 1 µm, where it stays below 0.6 %. The bound is unchanged.
    const Air air = makeAir(20.0);
    const CavityModel rearShort(singleDriver(1e-7, Mounting::RearLoaded), air, CavityOptions{});
    const CavityModel frontShort(singleDriver(1e-7, Mounting::FrontLoaded), air, CavityOptions{});
    const CavityModel frontLong(singleDriver(1e-6, Mounting::FrontLoaded), air, CavityOptions{});
    const CavityModel rearLong(singleDriver(1e-6, Mounting::RearLoaded), air, CavityOptions{});
    double hz1 = 0.0, hz10 = 0.0;
    const double dev1 = maxRelativeDeviation(frontShort, rearShort, hz1);
    const double dev10 = maxRelativeDeviation(frontLong, rearLong, hz10);
    const double ratio = dev10 / dev1;
    std::printf("[duct] max deviation t_b = 0.1 um: %.3e (at %.1f Hz); t_b = 1 um: %.3e (at %.1f Hz); ratio %.4f\n",
                dev1, hz1, dev10, hz10, ratio);
    REQUIRE(std::abs(ratio - 10.0) <= 0.1);  // 1 % of the expected ratio
}

TEST_CASE("front-loaded drivers keep the cavity impedance reciprocal and passive", "[cavity][mounting]") {
    const Air air = makeAir(20.0);
    const std::vector<std::pair<double, double>> twoDrivers = {{0.15, 0.12}, {0.45, 0.33}};

    // Case 1: both drivers front-loaded. Case 2: driver 0 front-loaded, driver 1 rear-loaded (mixed).
    for (const bool mixed : {false, true}) {
        CabinetConfig c = makeCabinet(kLx, kLy, kLz, BackType::Closed, twoDrivers);
        c.cabinet.liningThickness = 0.025;
        c.cabinet.liningFlowResistivity = 10000.0;
        c.cabinet.liningCoverage = 1.0;
        if (mixed) {
            c.cabinet.drivers[0].mountingOverride = Mounting::FrontLoaded;
            c.cabinet.drivers[1].mountingOverride = Mounting::RearLoaded;
        } else {
            c.mounting.mounting = Mounting::FrontLoaded;
        }
        const CavityModel m(c, air, CavityOptions{});
        std::vector<cplx> Z;
        double worstAsym = 0.0, worstRe = 0.0;
        for (double f = 20.0; f <= 4000.0; f += 3.7) {
            m.rearImpedance(kTwoPi * f, Z);
            const double scale = std::max(std::abs(Z[0]), std::abs(Z[3]));
            worstAsym = std::max(worstAsym, std::abs(Z[1] - Z[2]) / scale);
            worstRe = std::min(worstRe, std::min(Z[0].real(), Z[3].real()) / scale);
        }
        std::printf("[duct reciprocity, %s] worst |Z12 - Z21|/|Z| = %.3e, most negative Re Z_ii/|Z| = %.3e\n",
                    mixed ? "mixed mounts" : "both front-loaded", worstAsym, worstRe);
        REQUIRE(worstAsym <= 1e-12);
        REQUIRE(worstRe >= -1e-12);
    }
}
