// Plate modes (MODEL §9.1, §9.7): closed-form check of the simply supported isotropic plate, Leissa's clamped square,
// mass normalisation over a plate with a cutout, input validation, and the wall list of the cabinet (§9.0).
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "boxwright/config/presets.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/panel.hpp"

namespace {

// Isotropic plate: E_x = E_y = E, G = E/(2(1+ν)), surface mass ρh (no tolex, no loss).
bw::panel::PlateSpec isotropicPlate(double a, double b, double h, double E, double nu, double rho, bw::PanelBoundary bc) {
    bw::panel::PlateSpec s;
    s.a = a;
    s.b = b;
    s.h = h;
    s.youngsAlong = E;
    s.youngsAcross = E;
    s.shearModulus = E / (2.0 * (1.0 + nu));
    s.poisson = nu;
    s.surfaceMass = rho * h;
    s.lossFactor = 0.0;
    s.boundary = bc;
    return s;
}

// D = E h³ / (12 (1 − ν²)), the isotropic flexural rigidity of MODEL §9.1.
double flexuralRigidity(double E, double h, double nu) {
    return E * h * h * h / (12.0 * (1.0 - nu * nu));
}

} // namespace

TEST_CASE("panel plate: simply supported isotropic modes match the closed form", "[panel][plate]") {
    // MODEL §9.1: the sine basis is exact, so ω_pq = π²√(D/m_s)·((p/a)² + (q/b)²). The 6×6 basis spans exactly the modes
    // p, q ≤ 6, so the 36 computed frequencies are compared with the 36 closed-form values after sorting. Tolerance 0.1 %.
    const double a = 0.5, b = 0.4, h = 0.018, E = 1e10, nu = 0.3, rho = 600.0;
    const bw::panel::PlateModes modes(isotropicPlate(a, b, h, E, nu, rho, bw::PanelBoundary::SimplySupported));
    const double D = flexuralRigidity(E, h, nu);
    const double ms = rho * h;
    std::vector<double> exact;
    for (int p = 1; p <= 6; ++p)
        for (int q = 1; q <= 6; ++q) {
            const double r = (p / a) * (p / a) + (q / b) * (q / b);
            exact.push_back(bw::kPi * bw::kPi * std::sqrt(D / ms) * r);
        }
    std::sort(exact.begin(), exact.end());
    REQUIRE(modes.numModes() == 36);
    double worst = 0.0;
    for (int k = 0; k < modes.numModes(); ++k) {
        const std::size_t i = static_cast<std::size_t>(k);
        worst = std::max(worst, std::abs(modes.omega(k) / exact[i] - 1.0));
    }
    INFO("worst relative frequency error over the 36 modes: " << worst);
    CHECK(worst <= 1e-3);
}

TEST_CASE("panel plate: clamped square fundamental matches Leissa", "[panel][plate]") {
    // Leissa (1969, NASA SP-160): CCCC square plate, λ² = ω a²√(m_s/D) = 35.99 for ν = 0.3 (MODEL §9.1). Tolerance 1 %.
    const double a = 1.0, h = 0.01, E = 1e10, nu = 0.3, rho = 1000.0;
    const bw::panel::PlateSpec s = isotropicPlate(a, a, h, E, nu, rho, bw::PanelBoundary::Clamped);
    const bw::panel::PlateModes modes(s);
    const double D = flexuralRigidity(E, h, nu);
    const double lambda2 = modes.omega(0) * a * a * std::sqrt(s.surfaceMass / D);
    INFO("fundamental frequency parameter lambda^2 = " << lambda2 << " (Leissa 35.99)");
    CHECK(std::abs(lambda2 / 35.99 - 1.0) <= 0.01);
}

TEST_CASE("panel plate: modes are mass-normalised and orthogonal over the cut plate", "[panel][plate]") {
    // MODEL §9.1: ∫_{plate∖cut} m_s w_k w_l dA = δ_kl. The check uses the signed quadrature the coupling uses, so the
    // hole is subtracted exactly as in the stiffness and mass assembly.
    bw::panel::PlateSpec s = isotropicPlate(0.474, 0.424, 0.018, 1e10, 0.3, 600.0, bw::PanelBoundary::SimplySupported);
    s.disks.push_back(bw::panel::DiskCutout{0.237, 0.212, 0.141});
    const bw::panel::PlateModes modes(s);
    const std::size_t K = 6;
    const std::vector<bw::panel::QuadPoint>& quad = modes.quadrature();
    const std::size_t Q = quad.size();
    std::vector<double> shape(K * Q);
    for (std::size_t k = 0; k < K; ++k)
        for (std::size_t q = 0; q < Q; ++q) shape[k * Q + q] = modes.shape(static_cast<int>(k), quad[q].u, quad[q].v);
    double worst = 0.0;
    for (std::size_t k = 0; k < K; ++k)
        for (std::size_t l = 0; l < K; ++l) {
            double acc = 0.0;
            for (std::size_t q = 0; q < Q; ++q) acc += quad[q].weight * s.surfaceMass * shape[k * Q + q] * shape[l * Q + q];
            worst = std::max(worst, std::abs(acc - (k == l ? 1.0 : 0.0)));
        }
    INFO("worst |M_kl - delta_kl| over the first six modes: " << worst);
    CHECK(worst <= 1e-8);
}

TEST_CASE("panel plate: a cutout outside the plate is rejected", "[panel][plate]") {
    bw::panel::PlateSpec s = isotropicPlate(0.5, 0.4, 0.018, 1e10, 0.3, 600.0, bw::PanelBoundary::SimplySupported);
    s.disks.push_back(bw::panel::DiskCutout{0.45, 0.2, 0.141});  // reaches beyond u = a
    CHECK_THROWS_AS(bw::panel::PlateModes(s), std::invalid_argument);
}

TEST_CASE("panel plate: wall specs follow the cabinet and its back type", "[panel][plate]") {
    bw::CabinetConfig c = bw::presets::defaultConfig();
    bw::DriverPlacement driver;
    driver.x = 0.255;
    driver.y = 0.23;
    c.cabinet.drivers.assign(1, driver);
    const double Lx = c.cabinet.width - 2.0 * c.cabinet.wallThickness;
    const double Ly = c.cabinet.height - 2.0 * c.cabinet.wallThickness;
    const double Lz = c.cabinet.depth - c.cabinet.baffleThickness - c.cabinet.backThickness;

    SECTION("closed back: six walls, and the baffle has one driver cutout in plate coordinates") {
        c.cabinet.backType = bw::BackType::Closed;
        const std::vector<bw::panel::PlateSpec> walls = bw::panel::wallSpecs(c, Lx, Ly, Lz);
        REQUIRE(walls.size() == 6);
        CHECK(walls[0].wall == bw::panel::WallId::Baffle);
        REQUIRE(walls[0].disks.size() == 1);
        CHECK(std::abs(walls[0].disks[0].u - (0.255 - c.cabinet.wallThickness)) <= 1e-12);
        CHECK(std::abs(walls[0].disks[0].v - (0.23 - c.cabinet.wallThickness)) <= 1e-12);
        CHECK(std::abs(walls[0].disks[0].radius - c.mounting.cutoutRadius) <= 1e-12);
        CHECK(walls[1].wall == bw::panel::WallId::Back);
        CHECK(walls[1].rects.empty());
        CHECK(walls[2].wall == bw::panel::WallId::Left);
        CHECK(std::abs(walls[2].a - Ly) <= 1e-12);  // left: (u, v) = (y, z')
        CHECK(std::abs(walls[2].b - Lz) <= 1e-12);
        CHECK(std::abs(walls[4].a - Lx) <= 1e-12);  // bottom: (u, v) = (x, z')
        CHECK(std::abs(walls[4].h - c.cabinet.wallThickness) <= 1e-12);
    }
    SECTION("fully open back: no back plate") {
        c.cabinet.backType = bw::BackType::Open;
        const std::vector<bw::panel::PlateSpec> walls = bw::panel::wallSpecs(c, Lx, Ly, Lz);
        REQUIRE(walls.size() == 5);
        CHECK(walls[1].wall == bw::panel::WallId::Left);
    }
    SECTION("half-open back: the opening is a rectangle centred at L_x/2, as the cavity places it") {
        c.cabinet.backType = bw::BackType::HalfOpen;
        c.cabinet.openingWidth = 0.2;
        c.cabinet.openingHeight = 0.1;
        c.cabinet.openingCenterY = 0.2;
        const std::vector<bw::panel::PlateSpec> walls = bw::panel::wallSpecs(c, Lx, Ly, Lz);
        REQUIRE(walls.size() == 6);
        REQUIRE(walls[1].rects.size() == 1);
        const bw::panel::RectCutout& r = walls[1].rects[0];
        CHECK(std::abs((r.u0 + r.u1) / 2.0 - 0.5 * Lx) <= 1e-12);
        CHECK(std::abs(r.u1 - r.u0 - 0.2) <= 1e-12);
        CHECK(std::abs(r.v1 - r.v0 - 0.1) <= 1e-12);
        CHECK(std::abs((r.v0 + r.v1) / 2.0 - (0.2 - c.cabinet.wallThickness)) <= 1e-12);
    }
}
