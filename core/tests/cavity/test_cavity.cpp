// Cavity module unit tests (MODEL.md §5, §16 tests 1a, 2, 7). Tagged [cavity].
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/cavity/detail.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "cavity_test_support.hpp"

using namespace bw;
using bw::cavity::CavityModel;
using bw::cavity::CavityOptions;
using bw::cavity_test::makeCabinet;
using Catch::Matchers::WithinAbs;

namespace {

// Brute-force reference for the disk mean of cos(nx π x/Lx)·cos(ny π y/Ly): midpoint rule in r (with the
// polar Jacobian) and midpoint rule in θ on a very fine grid. Converged far below 1e-6 for the ranges used.
double bruteDiskMean(int nx, int ny, double Lx, double Ly, double x0, double y0, double a) {
    const int nr = 4000, nt = 720;
    const double kx = nx * kPi / Lx, ky = ny * kPi / Ly;
    const double dr = a / nr, dth = kTwoPi / nt;
    double acc = 0.0;
    for (int i = 0; i < nr; ++i) {
        const double r = (i + 0.5) * dr;
        for (int t = 0; t < nt; ++t) {
            const double th = (t + 0.5) * dth;
            acc += std::cos(kx * (x0 + r * std::cos(th))) * std::cos(ky * (y0 + r * std::sin(th))) * r * dr * dth;
        }
    }
    return acc / (kPi * a * a);
}

} // namespace

TEST_CASE("n=0 only, lossless: Z_00 = 1/(jwC) with C = V_net/(rhoc^2)", "[cavity][test1a]") {
    const Air air = makeAir(20.0);
    // Internal box 0.6 × 0.45 × 0.3 m, one driver at a generic position.
    const CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    CavityOptions opt;
    opt.enableModes = false;      // only (0,0,0) (lumped compliance)
    opt.enableLosses = false;     // δ = 0
    opt.enableResidual = false;   // the residual is a mode-truncation correction, not part of the lumped term
    const CavityModel m(c, air, opt);

    const double vNet = 0.6 * 0.45 * 0.3 - c.speaker.geometry.displacementVolume;
    REQUIRE_THAT(m.compliance(), WithinAbs(vNet / air.rhoC2(), 1e-15 * vNet / air.rhoC2()));
    REQUIRE(m.modes().size() == 1);
    REQUIRE(m.modes()[0].nx == 0);
    REQUIRE(m.modes()[0].ny == 0);
    REQUIRE(m.modes()[0].nz == 0);

    std::vector<cplx> Z;
    double worst = 0.0;
    for (int i = 0; i <= 400; ++i) {
        const double f = 1.0 + 199.0 * i / 400.0;  // 1 … 200 Hz
        const double omega = kTwoPi * f;
        m.rearImpedance(omega, Z);
        const cplx expected = 1.0 / (kJ * omega * m.compliance());
        worst = std::max(worst, std::abs(Z[0] - expected) / std::abs(expected));
    }
    INFO("worst relative error over 1-200 Hz: " << worst);
    REQUIRE(worst <= 1e-9);
}

TEST_CASE("disk-mean quadrature matches a brute-force fine grid to 1e-6", "[cavity]") {
    const double Lx = 0.6, Ly = 0.45;
    const double a = std::sqrt(0.0531 / kPi);  // 12-inch driver
    const double x0 = 0.222, y0 = 0.1845;
    const int modes[][2] = {{0, 0}, {1, 0}, {0, 1}, {3, 2}, {7, 5}, {12, 9}, {17, 12}};
    double worst = 0.0;
    for (const auto& m : modes) {
        const double kMaxA =
            std::hypot(m[0] * kPi / Lx, m[1] * kPi / Ly) * a;  // largest in-plane wavenumber × radius
        const int nr = cavity::detail::diskRadialNodes(kMaxA);
        const int nt = cavity::detail::diskAzimuthNodes(kMaxA);
        const double q = cavity::detail::diskMeanCosineMode(m[0], m[1], Lx, Ly, x0, y0, a, nr, nt);
        const double ref = bruteDiskMean(m[0], m[1], Lx, Ly, x0, y0, a);
        const double err = std::abs(q - ref);
        INFO("mode (" << m[0] << "," << m[1] << ") nr=" << nr << " nt=" << nt << " quad=" << q << " ref=" << ref);
        worst = std::max(worst, err);
        REQUIRE(err < 1e-6);
    }
    INFO("worst absolute error: " << worst);
}

TEST_CASE("Z is symmetric and passive with losses on (lined box, two drivers)", "[cavity]") {
    const Air air = makeAir(20.0);
    CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.15, 0.12}, {0.45, 0.33}});
    c.cabinet.liningThickness = 0.025;
    c.cabinet.liningFlowResistivity = 10000.0;
    c.cabinet.liningCoverage = 1.0;
    const CavityModel m(c, air, CavityOptions{});
    REQUIRE(m.numDrivers() == 2);

    std::vector<cplx> Z;
    double worstAsym = 0.0, worstRe = 0.0;
    for (double f = 20.0; f <= 4000.0; f += 3.7) {
        m.rearImpedance(kTwoPi * f, Z);
        const double scale = std::max(std::abs(Z[0]), std::abs(Z[3]));
        worstAsym = std::max(worstAsym, std::abs(Z[1] - Z[2]) / scale);
        // Passivity: the rear face absorbs power only, Re Z_ii ≥ 0.
        worstRe = std::min(worstRe, std::min(Z[0].real(), Z[3].real()) / scale);
    }
    INFO("worst |Z12 - Z21| / |Z| = " << worstAsym << ", most negative Re Z_ii / |Z| = " << worstRe);
    REQUIRE(worstAsym <= 1e-12);
    REQUIRE(worstRe >= -1e-12);
}

TEST_CASE("mode list: sorted, (0,0,0) first, and lowestModes agrees with modes()", "[cavity]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    const CavityModel m(c, air, CavityOptions{});
    const auto& modes = m.modes();
    REQUIRE(modes.size() > 100);
    REQUIRE(modes[0].nx == 0);
    REQUIRE(modes[0].ny == 0);
    REQUIRE(modes[0].nz == 0);
    for (std::size_t i = 1; i < modes.size(); ++i) REQUIRE(modes[i].frequency >= modes[i - 1].frequency);
    // First non-zero mode is (1,0,0) at c/(2·Lx).
    REQUIRE_THAT(modes[1].frequency, WithinAbs(air.c / (2.0 * 0.6), 1e-9));
    const auto low = m.lowestModes(10);
    REQUIRE(low.size() == 10);
    for (std::size_t i = 0; i < low.size(); ++i) {
        REQUIRE(low[i].nx == modes[i].nx);
        REQUIRE(low[i].ny == modes[i].ny);
        REQUIRE(low[i].nz == modes[i].nz);
    }
}

TEST_CASE("doubling Lx changes the mode list and the compliance scales with V_net", "[cavity][test7]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c1 = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    const CabinetConfig c2 = makeCabinet(1.2, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    const CavityModel m1(c1, air, CavityOptions{});
    const CavityModel m2(c2, air, CavityOptions{});
    REQUIRE_THAT(m2.modes()[1].frequency, WithinAbs(m1.modes()[1].frequency / 2.0, 1e-9));
    REQUIRE(m1.modes()[1].frequency != m2.modes()[1].frequency);
    const double vNet1 = m1.geometry().Vnet, vNet2 = m2.geometry().Vnet;
    REQUIRE_THAT(m2.compliance() / m1.compliance(), WithinAbs(vNet2 / vNet1, 1e-12));
    REQUIRE(std::abs(m2.compliance() / m1.compliance() - 2.0) < 0.02);
}

TEST_CASE("Miki porous layer: passive surface impedance and in-range flags", "[cavity]") {
    const Air air = makeAir(20.0);
    const double sigma = 10000.0, d = 0.025;
    bool allPassive = true;
    for (double f = 50.0; f <= 10000.0; f *= 1.1) {
        const cavity::PorousProps p = cavity::mikiPorous(f, sigma, air);
        const cplx zs = cavity::porousLayerSurfaceImpedance(f, sigma, d, air);
        // e^{jωt}: passive media have Re Z_c > 0 and Im k_c < 0 (decaying wave).
        if (!(p.Zc.real() > 0.0 && p.kc.imag() < 0.0 && zs.real() >= 0.0)) allPassive = false;
    }
    REQUIRE(allPassive);
    REQUIRE_FALSE(cavity::mikiPorous(50.0, sigma, air).inRange);   // X = 0.005 < 0.01 → flagged
    REQUIRE(cavity::mikiPorous(5000.0, sigma, air).inRange);       // X = 0.5 → inside 0.01 … 1
}

TEST_CASE("f_switch blend: |Z_11| has no step above 1 dB at the blend", "[cavity]") {
    const Air air = makeAir(20.0);
    CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    c.cabinet.liningThickness = 0.025;
    c.cabinet.liningCoverage = 1.0;
    const CavityModel m(c, air, CavityOptions{});
    const double fs = m.switchFrequency();
    const double lo = fs / std::sqrt(2.0), hi = fs * std::sqrt(2.0);
    REQUIRE(fs >= 800.0);
    REQUIRE(fs <= 5000.0);

    std::vector<double> dB;
    std::vector<cplx> Z;
    const double f0 = lo - 20.0, f1 = hi + 20.0, step = 0.25;
    for (double f = f0; f <= f1; f += step) {
        m.rearImpedance(kTwoPi * f, Z);
        dB.push_back(20.0 * std::log10(std::abs(Z[0])));
    }
    // Largest jump of the first difference relative to its neighbour (a step shows up as a spike).
    double worst = 0.0;
    for (std::size_t k = 1; k + 1 < dB.size(); ++k) {
        const double d1 = dB[k] - dB[k - 1];
        const double d2 = dB[k + 1] - dB[k];
        worst = std::max(worst, std::abs(d2 - d1));
    }
    INFO("f_switch = " << fs << " Hz, largest step change " << worst << " dB per 0.25 Hz");
    REQUIRE(worst <= 1.0);
}
