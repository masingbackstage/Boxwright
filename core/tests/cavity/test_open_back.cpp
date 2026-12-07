// Open and half-open backs (MODEL §5.5): continuity as the opening shrinks, low-frequency behaviour of a fully
// open back, and a timing report. Tagged [cavity]; the printed numbers are the measured values.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "cavity_test_support.hpp"

using namespace bw;
using bw::cavity::CavityModel;
using bw::cavity::CavityOptions;
using bw::cavity_test::makeCabinet;

namespace {

// Internal box 0.6 × 0.45 × 0.3 m with one driver at a generic position (same box as the other cavity tests).
const double kLx = 0.6, kLy = 0.45, kLz = 0.3;
const std::vector<std::pair<double, double>> kOneDriver = {{0.222, 0.1845}};

} // namespace

// A small opening in the back panel is a leak: a neck of length t_back (plus end masses) shunting the box
// compliance, so the deviation from the closed box falls with the opening area (Helmholtz frequency² ∝ S/l).
// Measured: 0.137 % / 0.013 % / 0.0015 % at 50 Hz for 1 / 0.3 / 0.1 mm squares; lumped estimate for 1 mm:
// |Z_closed|/(ωρ(t_back + 1.7a_eq)/S) ≈ 0.11 %.
TEST_CASE("open-back continuity: HalfOpen with a 1 mm opening matches Closed within 1 % at 50-500 Hz",
          "[cavity][open]") {
    const Air air = makeAir(20.0);
    const CabinetConfig closed = makeCabinet(kLx, kLy, kLz, BackType::Closed, kOneDriver);
    CabinetConfig half = makeCabinet(kLx, kLy, kLz, BackType::HalfOpen, kOneDriver);
    half.cabinet.openingWidth = 0.001;   // 1 mm × 1 mm opening, centred on the back panel
    half.cabinet.openingHeight = 0.001;
    half.cabinet.openingCenterY = half.cabinet.wallThickness + 0.5 * kLy;
    const CavityModel mc(closed, air, CavityOptions{});
    const CavityModel mh(half, air, CavityOptions{});

    // Leak scaling: the deviation should follow the radiation mass of the opening, M ∝ A^(−1/2), so it scales as
    // √A. Printed for the report (0.3 mm and 0.1 mm squares against the 1 mm square).
    {
        std::vector<cplx> Zc1, Zh1;
        for (const double side : {0.001, 0.0003, 0.0001}) {
            CabinetConfig h = makeCabinet(kLx, kLy, kLz, BackType::HalfOpen, kOneDriver);
            h.cabinet.openingWidth = side;
            h.cabinet.openingHeight = side;
            h.cabinet.openingCenterY = h.cabinet.wallThickness + 0.5 * kLy;
            const CavityModel mhs(h, air, CavityOptions{});
            mc.rearImpedance(kTwoPi * 50.0, Zc1);
            mhs.rearImpedance(kTwoPi * 50.0, Zh1);
            std::printf("    leak scaling: %.1f mm square opening, 50 Hz deviation %.4f %%\n", side * 1000.0,
                        100.0 * std::abs(Zh1[0] - Zc1[0]) / std::abs(Zc1[0]));
        }
    }

    std::vector<cplx> Zc, Zh;
    double worst = 0.0, worstF = 0.0, worstZc = 0.0, worstDz = 0.0;
    for (double f = 50.0; f <= 500.0; f += 1.0) {
        mc.rearImpedance(kTwoPi * f, Zc);
        mh.rearImpedance(kTwoPi * f, Zh);
        const double dev = std::abs(Zh[0] - Zc[0]) / std::abs(Zc[0]);
        if (dev > worst) {
            worst = dev;
            worstF = f;
            worstZc = std::abs(Zc[0]);
            worstDz = std::abs(Zh[0] - Zc[0]);
        }
    }
    std::printf("[open continuity] HalfOpen 1 mm vs Closed, |dZ|/|Z| over 50-500 Hz (1 Hz grid): max %.4f %% at %.0f Hz "
                "(|Z_closed| %.1f, |dZ| %.2f Pa s/m^3)\n",
                100.0 * worst, worstF, worstZc, worstDz);
    for (const double f : {50.0, 100.0, 200.0, 500.0}) {
        mc.rearImpedance(kTwoPi * f, Zc);
        mh.rearImpedance(kTwoPi * f, Zh);
        std::printf("    %6.0f Hz: |Z_closed| %12.2f  |Z_half| %12.2f  dev %8.4f %%\n", f, std::abs(Zc[0]),
                    std::abs(Zh[0]), 100.0 * std::abs(Zh[0] - Zc[0]) / std::abs(Zc[0]));
    }
    REQUIRE(worst <= 0.01);
}

TEST_CASE("open back at 30 Hz: the rear load is the mass of the open tube, far below the closed box", "[cavity][open]") {
    const Air air = makeAir(20.0);
    const CabinetConfig closed = makeCabinet(kLx, kLy, kLz, BackType::Closed, kOneDriver);
    const CabinetConfig open = makeCabinet(kLx, kLy, kLz, BackType::Open, kOneDriver);
    const CavityModel mc(closed, air, CavityOptions{});
    const CavityModel mo(open, air, CavityOptions{});

    std::vector<cplx> Zc, Zo;
    mc.rearImpedance(kTwoPi * 30.0, Zc);
    mo.rearImpedance(kTwoPi * 30.0, Zo);
    const double ratio = std::abs(Zo[0]) / std::abs(Zc[0]);
    std::printf("[open 30 Hz] |Z_open| %.2f, |Z_closed| %.2f Pa s/m^3, ratio %.4f\n", std::abs(Zo[0]),
                std::abs(Zc[0]), ratio);
    // Fully open back at low frequency: the box is a short wide tube of length L_z; the driver sees a mass load.
    // Physical bracket: at least the tube mass ρL_z/S_back plus the outside radiation mass of the opening; at
    // most that plus an equal inside end mass and the driver's half-space near-field mass 8ρ/(3π²a).
    const double w = kTwoPi * 30.0;
    const double Sb = kLx * kLy;
    const double mTube = air.rho * kLz / Sb;
    const double mOut = radiation::baffledRectImpedance(w / air.c, kLx, kLy, air).imag() / w;
    const double aDrv = std::sqrt(open.speaker.Sd / kPi);
    const double mDrv = 8.0 * air.rho / (3.0 * kPi * kPi * aDrv);
    const double lo = w * (mTube + mOut), hi = w * (mTube + 2.0 * mOut + mDrv);
    std::printf("    mass bracket: Im Z_open %.1f in [%.1f, %.1f], Re/Im %.3f\n", Zo[0].imag(), lo, hi,
                Zo[0].real() / Zo[0].imag());
    REQUIRE(ratio < 0.15);
    REQUIRE(Zo[0].imag() >= lo);
    REQUIRE(Zo[0].imag() <= hi);
    REQUIRE(Zo[0].real() < 0.3 * Zo[0].imag());
}

TEST_CASE("open back at 30 Hz, n = 0 only: discrete patch solve against the uniform-velocity piston formula",
          "[cavity][open]") {
    // Diagnostic, printed for the report; no tolerance is asserted. With only the (0,0,0) term the driver-to-patch
    // coupling is uniform (g0 for every patch), and the discrete solve (MODEL §5.5) gives Z_rear. The comparison
    // formula g0·Z_op/(g0 + Z_op), with Z_op the baffled impedance of the whole back, assumes a uniform patch velocity.
    // Under the box's uniform pressure the back velocity is not uniform, so the two differ by 8–10 % (the gap does not
    // close as the patch count grows from 4×4 to 16×16). The model's solve is the exact discrete problem; the formula
    // is only a reference, not a validation.
    const Air air = makeAir(20.0);
    CavityOptions opt;
    opt.enableModes = false;
    opt.enableLosses = false;
    opt.enableResidual = false;
    const CabinetConfig open = makeCabinet(kLx, kLy, kLz, BackType::Open, kOneDriver);
    const double omega = kTwoPi * 30.0;
    const cplx zop = radiation::baffledRectImpedance(omega / air.c, kLx, kLy, air);
    std::printf("[open 30 Hz, n=0 only] Z_op (whole back, baffled rectangle) = %.3f %+.3fj Pa s/m^3\n", zop.real(),
                zop.imag());
    // Patch-count convergence of the discretised back against the continuous-rectangle formula.
    for (const int n : {4, 8, 16}) {
        opt.patchesX = n;
        opt.patchesY = n;
        const CavityModel mo(open, air, opt);
        const cplx g0 = (air.rhoC2() / mo.geometry().Vnet) / (kJ * omega);
        const cplx expected = g0 * zop / (g0 + zop);
        std::vector<cplx> Z;
        mo.rearImpedance(omega, Z);
        std::printf("    %2dx%-2d patches: model Z = %.3f %+.3fj, formula Z = %.3f %+.3fj, |diff|/|formula| %.4f\n", n,
                    n, Z[0].real(), Z[0].imag(), expected.real(), expected.imag(),
                    std::abs(Z[0] - expected) / std::abs(expected));
        REQUIRE(std::isfinite(Z[0].real()));
    }
}

TEST_CASE("performance report: 4 drivers, 4x4 open-back patches, 5.86 Hz bins up to f_switch", "[cavity][perf]") {
    // Timing is printed, not asserted: it depends on the machine. Only the structure of the run is checked.
    const Air air = makeAir(20.0);
    const std::vector<std::pair<double, double>> fourDrivers = {
        {0.15, 0.12}, {0.45, 0.12}, {0.15, 0.33}, {0.45, 0.33}};
    const CabinetConfig c = makeCabinet(kLx, kLy, kLz, BackType::Open, fourDrivers);
    CavityOptions opt;
    opt.patchesX = 4;
    opt.patchesY = 4;
    const CavityModel m(c, air, opt);
    const double fSwitch = m.switchFrequency();
    const double df = 5.86;  // Hz, bin spacing

    std::vector<cplx> Z;
    std::size_t bins = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (double f = df; f <= fSwitch; f += df) {
        m.rearImpedance(kTwoPi * f, Z);
        ++bins;
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::printf("[cavity perf] 4 drivers, 4x4 patches, %zu bins of %.2f Hz up to f_switch = %.1f Hz: %.2f ms total, "
                "%.4f ms per bin (%d modes)\n",
                bins, df, fSwitch, ms, bins > 0 ? ms / static_cast<double>(bins) : 0.0,
                static_cast<int>(m.modes().size()));
    REQUIRE(bins > 0);
    REQUIRE(Z.size() == 16);
    for (const cplx& z : Z) REQUIRE(std::isfinite(z.real()));
}
