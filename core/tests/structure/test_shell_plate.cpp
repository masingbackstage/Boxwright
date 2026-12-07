// Flat clamped circular plate: axisymmetric bending frequencies of the shell kernel against the classical
// Kirchhoff solution, mesh convergence, and mass orthonormality (MODEL §3.2 element). Tagged [structure][plate].
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "../../src/structure/shell_fe.hpp"

namespace fe = bw::structure::fe;

namespace {

// Clamped circular plate, axisymmetric modes: ω_n = (λ_n²/a²)·sqrt(D/(ρt)), λ² = 10.2158, 39.771, 89.104
// (Leissa, Vibration of Plates, clamped circular plate).
constexpr double kClampedLambda2[3] = {10.2158, 39.771, 89.104};

fe::Material steelPlate() {
    fe::Material m;
    m.E = 200e9;
    m.rho = 7850.0;
    m.t = 1e-3;
    m.nu = 0.3;
    m.eta = 0.0;
    return m;
}

// Analytic angular frequencies of the first three axisymmetric modes (rad/s).
std::vector<double> analyticClampedPlate(double a, const fe::Material& m) {
    const double D = m.E * m.t * m.t * m.t / (12.0 * (1.0 - m.nu * m.nu));
    const double scale = std::sqrt(D / (m.rho * m.t)) / (a * a);
    return {kClampedLambda2[0] * scale, kClampedLambda2[1] * scale, kClampedLambda2[2] * scale};
}

std::vector<double> clampedPlateOmega(int elements, double a, const fe::Material& m) {
    return fe::buildAndSolve(fe::makeFlatClampedPlate(a, m, elements)).omega;
}

} // namespace

TEST_CASE("plate: clamped circular plate frequencies match Kirchhoff theory within 1 %", "[structure][plate]") {
    const double a = 0.1;
    const fe::Material m = steelPlate();
    const std::vector<double> omega = clampedPlateOmega(40, a, m);
    const std::vector<double> ref = analyticClampedPlate(a, m);
    REQUIRE(omega.size() >= 3);
    for (std::size_t n = 0; n < 3; ++n) {
        const double err = omega[n] / ref[n] - 1.0;
        std::printf("clamped plate mode %zu: FE %.4f rad/s, analytic %.4f rad/s, error %+.4f %%\n", n + 1,
                    omega[n], ref[n], 100.0 * err);
        REQUIRE(std::abs(err) < 0.01);
    }
}

TEST_CASE("plate: halving the element size changes the frequencies by less than 0.5 %", "[structure][plate]") {
    const double a = 0.1;
    const fe::Material m = steelPlate();
    const std::vector<double> coarse = clampedPlateOmega(20, a, m);
    const std::vector<double> mid = clampedPlateOmega(40, a, m);
    const std::vector<double> fine = clampedPlateOmega(80, a, m);
    REQUIRE(coarse.size() >= 3);
    REQUIRE(mid.size() >= 3);
    REQUIRE(fine.size() >= 3);
    for (std::size_t n = 0; n < 3; ++n) {
        const double d1 = mid[n] / coarse[n] - 1.0;
        const double d2 = fine[n] / mid[n] - 1.0;
        std::printf("clamped plate mode %zu: 20->40 elements %+.5f %%, 40->80 elements %+.5f %%\n", n + 1,
                    100.0 * d1, 100.0 * d2);
        REQUIRE(std::abs(d1) < 0.005);
        REQUIRE(std::abs(d2) < 0.005);
    }
}

TEST_CASE("plate: modes are mass-orthonormal and the apex satisfies the symmetry conditions", "[structure][plate]") {
    const fe::MeshSpec spec = fe::makeFlatClampedPlate(0.1, steelPlate(), 30);
    fe::ShellSystem sys(spec.mesh, spec.bc);
    const fe::ModalSolution sol = sys.solve(0.0, spec.omegaMax);
    const std::size_t nModes = 8;
    REQUIRE(sol.omega.size() >= nModes);
    const std::size_t apexDr = 3 * static_cast<std::size_t>(spec.mesh.apex);
    for (std::size_t i = 0; i < nModes; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const double inner = sys.massInner(sol.dof[i], sol.dof[j], 0.0);
            REQUIRE(std::abs(inner - (i == j ? 1.0 : 0.0)) < 1e-9);
        }
        REQUIRE(sol.dof[i][apexDr] == 0.0);      // u(0) = 0 on the axis
        REQUIRE(sol.dof[i][apexDr + 2] == 0.0);  // β(0) = 0 on the axis
    }
}
