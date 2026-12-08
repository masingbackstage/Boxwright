// Plate–cavity coupling (MODEL §9.2, §9.7): zero coupling is exact, the mouth correction is symmetric (reciprocity), the
// rear impedance is passive, a stiffer heavy wall converges to the rigid box, and a lone wall resonates at the closed form
// of its lowest simply supported mode, within one bin.
#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "../cavity/cavity_test_support.hpp"
#include "boxwright/cavity/cavity.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/coupling.hpp"
#include "boxwright/panel/panel.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/materials.hpp"

namespace {

// Two drivers on a 0.6 × 0.45 × 0.3 m closed box, the same cabinet as the cavity coupling tests. The driver cutouts are
// 0.05 m: the default 0.141 m does not fit inside this small baffle next to its drivers, and the plate rejects such a
// cutout (MODEL §9.1).
bw::CabinetConfig twoDriverBox() {
    bw::CabinetConfig c = bw::cavity_test::makeCabinet(0.6, 0.45, 0.3, bw::BackType::Closed, {{0.15, 0.12}, {0.45, 0.33}});
    c.mounting.cutoutRadius = 0.05;
    return c;
}

std::size_t binOf(double f, const bw::FrequencyGrid& g) {
    return static_cast<std::size_t>(std::lround(f * g.nfft / g.sampleRate));
}

// Largest relative deviation of the rear impedance, with the mouth correction of `pc`, from the rigid box (§9.2), over the
// frequencies `freqs` (Hz).
double rigidDeviation(const bw::cavity::CavityModel& cav, const bw::panel::PanelCoupling& pc, const std::vector<double>& freqs,
                      const bw::FrequencyGrid& grid) {
    bw::panel::BinSolution s;
    double worst = 0.0;
    for (const double f : freqs) {
        const double omega = bw::kTwoPi * f;
        pc.solveBin(static_cast<int>(binOf(f, grid)), s);
        std::vector<bw::cplx> Zrigid, Zpanel;
        cav.rearImpedance(omega, Zrigid);
        cav.rearImpedanceWithMouthCorrection(omega, s.dZ, Zpanel);
        for (std::size_t k = 0; k < Zrigid.size(); ++k)
            worst = std::max(worst, std::abs(Zpanel[k] - Zrigid[k]) / std::abs(Zrigid[k]));
    }
    return worst;
}

} // namespace

TEST_CASE("panel coupling: zero coupling gives an exactly zero mouth correction", "[panel][coupling]") {
    const bw::Air air = bw::makeAir(20.0);
    const bw::CabinetConfig c = twoDriverBox();
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    bw::panel::CouplingOptions off;
    off.coupleWalls = false;
    const bw::FrequencyGrid grid;
    const bw::panel::PanelCoupling pc(c, cav, air, grid, off);
    bw::panel::BinSolution s;
    for (const double f : {40.0, 120.0, 500.0, 1000.0, 1500.0}) {
        pc.solveBin(static_cast<int>(binOf(f, grid)), s);
        REQUIRE(s.dZ.size() == 4);
        for (const bw::cplx& z : s.dZ) CHECK(z == bw::cplx{});
        for (const bw::cplx& x : s.X) CHECK(x == bw::cplx{});
    }
}

TEST_CASE("panel coupling: the mouth correction is symmetric by reciprocity", "[panel][coupling]") {
    const bw::Air air = bw::makeAir(20.0);
    const bw::CabinetConfig c = twoDriverBox();
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::FrequencyGrid grid;
    const bw::panel::PanelCoupling pc(c, cav, air, grid);
    REQUIRE(pc.numDrivers() == 2);
    REQUIRE(pc.numCoupledModes() > 0);
    bw::panel::BinSolution s;
    double asym = 0.0, scale = 0.0;
    for (const double f : {40.0, 120.0, 300.0, 800.0, 1500.0}) {
        pc.solveBin(static_cast<int>(binOf(f, grid)), s);
        for (std::size_t i = 0; i < 2; ++i)
            for (std::size_t j = 0; j < 2; ++j) {
                asym = std::max(asym, std::abs(s.dZ[i * 2 + j] - s.dZ[j * 2 + i]));
                scale = std::max(scale, std::abs(s.dZ[i * 2 + j]));
            }
    }
    INFO("max |dZ_ij - dZ_ji| / max |dZ| = " << asym / scale);
    CHECK(scale > 0.0);
    CHECK(asym <= 1e-10 * scale);
}

TEST_CASE("panel coupling: the Hermitian part of the rear impedance is positive semidefinite", "[panel][coupling]") {
    const bw::Air air = bw::makeAir(20.0);
    const bw::CabinetConfig c = twoDriverBox();
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::FrequencyGrid grid;
    const bw::panel::PanelCoupling pc(c, cav, air, grid);
    bw::panel::BinSolution s;
    double minEig = 1e300, minRigid = 1e300, scale = 0.0;
    // Eigenvalues of the Hermitian part (Z + Zᴴ)/2 of a row-major 2×2 impedance.
    auto hermitianEigenvalues = [](const std::vector<bw::cplx>& Z) {
        Eigen::MatrixXcd H(2, 2);
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                H(i, j) = 0.5 * (Z[static_cast<std::size_t>(i * 2 + j)] + std::conj(Z[static_cast<std::size_t>(j * 2 + i)]));
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> es(H);
        return es.eigenvalues().eval();
    };
    for (const double f : {30.0, 60.0, 90.0, 120.0, 200.0, 300.0, 500.0, 800.0, 1200.0, 1800.0}) {
        const double omega = bw::kTwoPi * f;
        pc.solveBin(static_cast<int>(binOf(f, grid)), s);
        std::vector<bw::cplx> Z, Z0;
        cav.rearImpedanceWithMouthCorrection(omega, s.dZ, Z);
        cav.rearImpedance(omega, Z0);
        const Eigen::VectorXd e = hermitianEigenvalues(Z);
        minEig = std::min(minEig, e.minCoeff());
        minRigid = std::min(minRigid, hermitianEigenvalues(Z0).minCoeff());
        scale = std::max(scale, std::abs(e.maxCoeff()));
    }
    INFO("smallest eigenvalue of Re(Z) relative to the largest, with the walls: " << minEig / scale
                                                                                  << "; rigid cavity alone: " << minRigid / scale);
    CHECK(minEig >= -1e-9 * scale);
}

TEST_CASE("panel coupling: a stiffer heavy wall converges to the rigid box", "[panel][coupling]") {
    const bw::Air air = bw::makeAir(20.0);
    const bw::CabinetConfig c = twoDriverBox();
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::FrequencyGrid grid;
    const bw::cavity::InternalGeometry& g = cav.geometry();
    const std::vector<bw::panel::PlateSpec> base = bw::panel::wallSpecs(c, g.Lx, g.Ly, g.Lz);
    // Stiffness ×s at fixed mass raises every plate mode by √s. Below the lowest plate mode each retained mode acts as a
    // spring of stiffness ω_k², so ΔZ = −jω Σ_k Y_kᵀY_k/ω_k² ∝ 1/s, with corrections of relative order (ω/ω_k)² (§9.2).
    // The deviation from the rigid box therefore falls as 1/s, and s·r(s) is constant.
    auto stiffened = [&base](double s) {
        std::vector<bw::panel::PlateSpec> w = base;
        for (bw::panel::PlateSpec& p : w) {
            p.youngsAlong *= s;
            p.youngsAcross *= s;
            p.shearModulus *= s;
        }
        return w;
    };
    const std::vector<double> quasiStatic{40.0};
    const bw::panel::PanelCoupling p1(stiffened(1.0), cav, air, grid);
    const bw::panel::PanelCoupling p4(stiffened(4.0), cav, air, grid);
    const bw::panel::PanelCoupling p16(stiffened(16.0), cav, air, grid);
    const bw::panel::PanelCoupling p64(stiffened(64.0), cav, air, grid);
    const double r1 = rigidDeviation(cav, p1, quasiStatic, grid);
    const double r4 = rigidDeviation(cav, p4, quasiStatic, grid);
    const double r16 = rigidDeviation(cav, p16, quasiStatic, grid);
    const double r64 = rigidDeviation(cav, p64, quasiStatic, grid);
    INFO("retained coupled plate modes at x1, x4, x16, x64: " << p1.numCoupledModes() << ", " << p4.numCoupledModes() << ", "
                                                              << p16.numCoupledModes() << ", " << p64.numCoupledModes());
    INFO("deviation at 40 Hz at x1, x4, x16, x64: " << r1 << ", " << r4 << ", " << r16 << ", " << r64);
    INFO("s * r(s) at x1, x4, x16, x64: " << r1 << ", " << 4.0 * r4 << ", " << 16.0 * r16 << ", " << 64.0 * r64);
    CHECK(r1 > 0.0);
    CHECK(r4 < r1);
    CHECK(r16 < r4);
    CHECK(r64 < r16);
    // Below the lowest plate mode the deviation falls as 1/s (§9.2): s·r(s) agrees at s = 1, 4, 16 to within 2 %.
    CHECK(std::abs(4.0 * r4 / r1 - 1.0) <= 0.02);
    CHECK(std::abs(16.0 * r16 / r1 - 1.0) <= 0.02);
    // At x64 only two plate modes remain below f_c (§9.2). The truncation removes modes that carry much of the compliance,
    // so the deviation can fall faster than 1/s there. The check is one-sided: it asserts only that it does not fall slower.
    CHECK(64.0 * r64 <= r1);
    // Above the truncation f_c no plate mode couples (§9.2), so at x1e6 the mouth correction is exactly zero.
    const bw::panel::PanelCoupling stiffest(stiffened(1e6), cav, air, grid);
    CHECK(stiffest.numCoupledModes() == 0);
    CHECK(rigidDeviation(cav, stiffest, quasiStatic, grid) == 0.0);
}

TEST_CASE("panel coupling: a lone baffle resonates within one bin of its closed-form mode", "[panel][coupling]") {
    // Independent reference: the lowest simply supported mode of an orthotropic plate in closed form (MODEL §9.1):
    // ω_11² = (π⁴/m_s)[D_x/a⁴ + 2H/(a²b²) + D_y/b⁴]. The baffle is taken without its driver cutout; the cavity coupling
    // and the exterior radiation of §9.2 are kept.
    const bw::Air air = bw::makeAir(20.0);
    const bw::CabinetConfig c = twoDriverBox();
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::FrequencyGrid grid;
    const bw::cavity::InternalGeometry& g = cav.geometry();
    std::vector<bw::panel::PlateSpec> walls = bw::panel::wallSpecs(c, g.Lx, g.Ly, g.Lz);
    bw::panel::PlateSpec baffle = walls[0];
    baffle.disks.clear();
    const double h = baffle.h, a = baffle.a, b = baffle.b;
    const double nuYX = baffle.poisson * baffle.youngsAcross / baffle.youngsAlong;
    const double den = 12.0 * (1.0 - baffle.poisson * nuYX);
    const double Dx = baffle.youngsAlong * h * h * h / den;
    const double Dy = baffle.youngsAcross * h * h * h / den;
    const double H = baffle.poisson * Dy + 2.0 * baffle.shearModulus * h * h * h / 12.0;
    const double ms = baffle.surfaceMass;
    const double pi4 = bw::kPi * bw::kPi * bw::kPi * bw::kPi;
    const double w11 = std::sqrt(pi4 / ms * (Dx / (a * a * a * a) + 2.0 * H / (a * a * b * b) + Dy / (b * b * b * b)));
    const double f11 = w11 / bw::kTwoPi;
    const double df = grid.sampleRate / grid.nfft;

    walls.assign(1, baffle);
    const bw::panel::PanelCoupling pc(walls, cav, air, grid);
    REQUIRE(pc.numCoupledModes() > 0);
    REQUIRE(pc.modes()[0].index == 0);  // the lowest mode of the baffle is the first coupled mode

    // Response of the (1,1) mode to a unit volume velocity at driver 0: |X_00(f)| across a band around f_11.
    const std::size_t lo = binOf(0.5 * f11, grid), hi = binOf(1.5 * f11, grid);
    bw::panel::BinSolution s;
    std::size_t peak = lo;
    double best = -1.0;
    for (std::size_t bin = lo; bin <= hi; ++bin) {
        pc.solveBin(static_cast<int>(bin), s);
        const double mag = std::abs(s.X[0]);
        if (mag > best) {
            best = mag;
            peak = bin;
        }
    }
    const double fPeak = static_cast<double>(peak) * df;
    INFO("closed form f_11 = " << f11 << " Hz, coupled peak = " << fPeak << " Hz, bin width = " << df << " Hz");
    CHECK(std::abs(fPeak - f11) <= df);
}
