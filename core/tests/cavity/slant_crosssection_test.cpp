// Cross-section of the slanted cabinet (MODEL §5.6.1–§5.6.2, §16 rows 25, 27, 28). Tolerances are those of §16, stated before
// the run. Helpers: the default mesh of §5.6.2 (h = λ₁/5, λ₁ = c/f₁, f₁ = f_s√2), with f_s from §5.4 and V_box = L_x A_Ω.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "boxwright/cavity/crosssection.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"

namespace {

using bw::cavity::SectionMesh;
using bw::cavity::SlantSection;

// Outer size with the default walls (MODEL §5.1): t_w = 18 mm, t_b = 18 mm, t_back = 12 mm. The 4×12 outer size is
// W = 0.76, H = 0.76, D = 0.36 m (the L4x12 defaults of §5.1, so the internal box is 0.724 × 0.724 × 0.33 m).
bw::CabinetConfig slantCabinet(double W, double H, double D, double thetaDeg) {
    bw::CabinetConfig cfg;
    cfg.cabinet.width = W;
    cfg.cabinet.height = H;
    cfg.cabinet.depth = D;
    cfg.cabinet.slantAngleDeg = thetaDeg;
    return cfg;
}

bw::CabinetConfig default4x12(double thetaDeg) { return slantCabinet(0.76, 0.76, 0.36, thetaDeg); }

struct DefaultMesh {
    double fs = 0.0;        // cavity switch frequency, Hz (MODEL §5.4)
    double f1 = 0.0;        // f₁ = f_s√2, Hz
    double kappaMax = 0.0;  // 2πf₁/c, m⁻¹ (MODEL §5.6.2)
    double h = 0.0;         // element edge target λ₁/5, m (MODEL §5.6.2)
};

// Switch frequency of §5.4, f_s = (150·3c³/(4πV_box))^(1/3) clamped to [800, 5000] Hz, with V_box = L_x A_Ω (§5.6.1).
DefaultMesh defaultMesh(const bw::CabinetConfig& cfg, const SlantSection& s) {
    const double c = bw::Air{}.c;
    const double Lx = cfg.cabinet.width - 2.0 * cfg.cabinet.wallThickness;
    const double vbox = Lx * s.area;
    const double fRaw = std::cbrt(bw::constants::kCavitySwitchModeCount * 3.0 * c * c * c / (4.0 * std::numbers::pi * vbox));
    DefaultMesh d;
    d.fs = std::clamp(fRaw, bw::constants::kCavitySwitchMinHz, bw::constants::kCavitySwitchMaxHz);
    d.f1 = d.fs * std::numbers::sqrt2;
    d.kappaMax = 2.0 * std::numbers::pi * d.f1 / c;
    d.h = c / d.f1 / 5.0;
    return d;
}

// Rectangle eigenvalues κ² = (n_y π/L_y)² + (n_z π/L_z)² (MODEL §5.2 at θ = 0), sorted ascending.
std::vector<double> rectangleKappa(double Ly, double Lz) {
    std::vector<double> k;
    constexpr int kN = 40;
    for (int ny = 0; ny <= kN; ++ny)
        for (int nz = 0; nz <= kN; ++nz) {
            const double a = ny * std::numbers::pi / Ly, b = nz * std::numbers::pi / Lz;
            k.push_back(std::sqrt(a * a + b * b));
        }
    std::sort(k.begin(), k.end());
    return k;
}

// Shoelace area of the pentagon Q1…Q5 in the cabinet frame (MODEL §5.6.1), independent of the internal-frame formula.
double shoelacePentagon(const bw::CabinetConfig& cfg) {
    const auto& c = cfg.cabinet;
    const double H = c.height, D = c.depth, tw = c.wallThickness, tb = c.baffleThickness, tback = c.backThickness;
    const double th = c.slantAngleDeg * std::numbers::pi / 180.0;
    // (y, z) of Q1…Q5, §5.6.1
    const std::array<std::array<double, 2>, 5> Q = {{
        {tw, -tb},
        {0.5 * H - tb * std::tan(0.5 * th), -tb},
        {H - tw, -(0.5 * H - tw) * std::tan(th) - tb / std::cos(th)},
        {H - tw, -(D - tback)},
        {tw, -(D - tback)},
    }};
    double sum = 0.0;
    for (std::size_t i = 0; i < 5; ++i) {
        const auto& p = Q[i];
        const auto& q = Q[(i + 1) % 5];
        sum += p[0] * q[1] - q[0] * p[1];
    }
    return 0.5 * std::abs(sum);
}

} // namespace

TEST_CASE("slant section: at theta 0 the cross-section is the rectangle", "[slant]") {
    const auto cfg = default4x12(0.0);
    const SlantSection s = bw::cavity::slantSection(cfg);
    REQUIRE_THAT(s.Ly, Catch::Matchers::WithinAbs(0.724, 1e-12));
    REQUIRE_THAT(s.Lz, Catch::Matchers::WithinAbs(0.33, 1e-12));
    REQUIRE(s.h3 == 0.0);
    REQUIRE_THAT(s.Ly2, Catch::Matchers::WithinAbs(0.362, 1e-12));
    REQUIRE_THAT(s.area, Catch::Matchers::WithinAbs(s.Ly * s.Lz, 1e-14));
    REQUIRE_THAT(s.perimeter, Catch::Matchers::WithinAbs(2.0 * (s.Ly + s.Lz), 1e-12));
}

TEST_CASE("slant section: area equals the shoelace area of Q1..Q5 at theta 30", "[slant][validation][test28]") {
    // §16 row 28(a), A_Ω part: the rectangle-minus-triangle formula of §5.6.1 against the shoelace of the pentagon.
    const auto cfg = default4x12(30.0);
    const SlantSection s = bw::cavity::slantSection(cfg);
    const double shoe = shoelacePentagon(cfg);
    std::printf("[test28a] A_Omega formula = %.12e m^2, shoelace = %.12e m^2, rel diff = %.3e\n", s.area, shoe,
                std::abs(s.area - shoe) / shoe);
    REQUIRE_THAT(s.area, Catch::Matchers::WithinRel(shoe, 1e-12));
}

TEST_CASE("slant section: boundary integral of the constant field is the perimeter", "[slant]") {
    for (double th : {0.0, 30.0}) {  // admissible for D = 0.36 m; 60° is refused (see the refusal test)
        const auto cfg = default4x12(th);
        const SlantSection s = bw::cavity::slantSection(cfg);
        const DefaultMesh d = defaultMesh(cfg, s);
        const SectionMesh m = bw::cavity::buildSectionMesh(s, d.h);
        const std::vector<double> ones(m.nodes.size(), 1.0);
        const double len = bw::cavity::boundarySquaredIntegral(m, ones);
        REQUIRE_THAT(len, Catch::Matchers::WithinRel(s.perimeter, 1e-12));
    }
}

TEST_CASE("slant section: P2 interpolation reproduces a quadratic exactly", "[slant]") {
    const auto cfg = default4x12(30.0);
    const SlantSection s = bw::cavity::slantSection(cfg);
    const SectionMesh m = bw::cavity::buildSectionMesh(s, defaultMesh(cfg, s).h);
    auto f = [](double y, double z) { return 1.0 + 2.0 * y - 3.0 * z + y * y - y * z + 0.5 * z * z; };
    std::vector<double> nodal(m.nodes.size());
    for (std::size_t i = 0; i < m.nodes.size(); ++i) nodal[i] = f(m.nodes[i][0], m.nodes[i][1]);
    int located = 0;
    double worst = 0.0;
    for (int i = 0; i <= 60; ++i)
        for (int j = 0; j <= 60; ++j) {
            const double y = s.Ly * i / 60.0, z = s.Lz * j / 60.0;
            bw::cavity::SectionPoint p;
            if (!bw::cavity::locateInSection(m, y, z, p)) continue;
            ++located;
            worst = std::max(worst, std::abs(bw::cavity::sectionValue(m, nodal, p) - f(y, z)));
        }
    std::printf("[slant P2] located %d points, worst |P2 - quadratic| = %.3e\n", located, worst);
    REQUIRE(located > 1000);
    REQUIRE(worst <= 1e-11);
}

TEST_CASE("slant section: point and rear-disk containment at theta = 0", "[slant]") {
    // MODEL §5.6.3, §5.6.7(v): at θ = 0 Ω is the rectangle [0, L_y] × [0, L_z].
    const auto cfg = default4x12(0.0);
    const SlantSection s = bw::cavity::slantSection(cfg);
    REQUIRE(bw::cavity::insideSection(s, 0.3, 0.1, 0.0));
    REQUIRE_FALSE(bw::cavity::insideSection(s, 0.3, -1e-3, 0.0));
    REQUIRE_FALSE(bw::cavity::insideSection(s, 0.8, 0.1, 0.0));
    REQUIRE(bw::cavity::rearDiskInsideSection(s, 0.3, 0.1, 0.0, 1.0, 0.05));
    REQUIRE_FALSE(bw::cavity::rearDiskInsideSection(s, 0.3, 0.1, 0.0, 1.0, 0.2));   // reaches z' < 0
    REQUIRE_FALSE(bw::cavity::rearDiskInsideSection(s, 0.7, 0.1, 1.0, 0.0, 0.05));  // reaches y' > L_y
}

TEST_CASE("slant section: rear disk on the tilted face, and across the hinge", "[slant]") {
    // MODEL §5.6.3: a rear disk on the tilted inner face (direction (cosθ, sinθ) from the hinge) lies in Ω; one that is
    // centred too close to the hinge reaches the lower face on the other side of the hinge and is outside Ω.
    const double th = 30.0 * std::numbers::pi / 180.0;
    const double ct = std::cos(th), st = std::sin(th);
    const SlantSection s = bw::cavity::slantSection(default4x12(30.0));
    const double a = 0.05;
    REQUIRE(bw::cavity::rearDiskInsideSection(s, s.Ly2 + 0.2 * ct, 0.2 * st, ct, st, a));
    REQUIRE_FALSE(bw::cavity::rearDiskInsideSection(s, s.Ly2 + 0.02 * ct, 0.02 * st, ct, st, a));
}

TEST_CASE("slant section: inadmissible slants are refused", "[slant]") {
    // §5.6.7(iv): θ outside [0°, 90°), or the hinge pushed out of the baffle (L_y2 ≤ 0)
    REQUIRE_THROWS_AS(bw::cavity::slantSection(slantCabinet(0.76, 0.76, 0.36, 90.0)), std::invalid_argument);
    REQUIRE_THROWS_AS(bw::cavity::slantSection(slantCabinet(0.76, 0.76, 0.36, -1.0)), std::invalid_argument);
    bw::CabinetConfig thick = slantCabinet(0.76, 0.76, 0.36, 89.0);
    thick.cabinet.baffleThickness = 0.5;
    REQUIRE_THROWS_AS(bw::cavity::slantSection(thick), std::invalid_argument);
    // §5.6.1: L_z > h_3 fails for the 360 mm depth at 60°: the top front corner would pass behind the back panel.
    REQUIRE_THROWS_AS(bw::cavity::slantSection(default4x12(60.0)), std::invalid_argument);
    REQUIRE_NOTHROW(bw::cavity::slantSection(default4x12(30.0)));
}

TEST_CASE("slant cross-section: modes at theta 0 match the rectangle", "[slant][validation][test25]") {
    // §16 row 25: first 20 eigenvalues of §5.6.2 at the default mesh against the rectangle; κ-relative error ≤ 0.5 %,
    // κ₀ ≤ 10⁻⁶ κ₁ (round-off of the constant mode, see row 25).
    const auto cfg = default4x12(0.0);
    const SlantSection s = bw::cavity::slantSection(cfg);
    const DefaultMesh d = defaultMesh(cfg, s);
    const SectionMesh m = bw::cavity::buildSectionMesh(s, d.h);
    const auto out = bw::cavity::solveCrossSection(m, s.area, d.kappaMax);
    const auto ref = rectangleKappa(s.Ly, s.Lz);
    std::printf("[test25] fs = %.1f Hz, kappaMax = %.3f 1/m, nodes = %zu, modes below kappaMax = %zu, maxResidual = %.3e\n",
                d.fs, d.kappaMax, m.nodes.size(), out.kappa.size(), out.maxResidual);
    REQUIRE(out.kappa.size() >= 20);
    double worst = 0.0;
    for (std::size_t i = 1; i < 20; ++i) {
        const double rel = std::abs(out.kappa[i] - ref[i]) / ref[i];
        worst = std::max(worst, rel);
    }
    const double k0ratio = out.kappa[0] / ref[1];
    std::printf("[test25] worst relative kappa error (i=1..19) = %.3e, kappa0/kappa1 = %.3e\n", worst, k0ratio);
    REQUIRE(worst <= 0.005);
    REQUIRE(k0ratio <= 1e-6);
}

TEST_CASE("slant cross-section: square cross-section returns every repeated mode", "[slant]") {
    // Ly = Lz makes (n_y, n_z) and (n_z, n_y) degenerate. A single Krylov run reaches one copy only; the deflated restart
    // must return both. The Sylvester count is checked against the number of rectangle modes below κ_max.
    const auto cfg = slantCabinet(0.76, 0.76, 0.754, 0.0);  // L_y = 0.724 = L_z
    const SlantSection s = bw::cavity::slantSection(cfg);
    REQUIRE_THAT(s.Ly, Catch::Matchers::WithinAbs(s.Lz, 1e-12));
    const DefaultMesh d = defaultMesh(cfg, s);
    const SectionMesh m = bw::cavity::buildSectionMesh(s, d.h);
    const auto out = bw::cavity::solveCrossSection(m, s.area, d.kappaMax);
    const auto ref = rectangleKappa(s.Ly, s.Lz);
    std::size_t below = 0;
    for (double k : ref)
        if (k < d.kappaMax) ++below;
    std::printf("[square] modes returned = %zu, Sylvester count = %d, rectangle modes below kappaMax = %zu\n",
                out.kappa.size(), out.inertiaCount, below);
    REQUIRE(out.kappa.size() == below);
    REQUIRE(static_cast<std::size_t>(out.inertiaCount) == below);
    double worst = 0.0;
    for (std::size_t i = 1; i < 20; ++i) worst = std::max(worst, std::abs(out.kappa[i] - ref[i]) / ref[i]);
    std::printf("[square] worst relative kappa error (i=1..19) = %.3e\n", worst);
    REQUIRE(worst <= 0.005);
}

TEST_CASE("slant cross-section: mesh halving changes the lowest modes by < 0.1 %", "[slant][validation][test27]") {
    // §16 row 27: element edge h halved (P2 at h/2). Lowest 10 non-zero modes at θ = 0 and θ = 30°, relative change < 0.1 %.
    for (double th : {0.0, 30.0}) {
        const auto cfg = default4x12(th);
        const SlantSection s = bw::cavity::slantSection(cfg);
        const DefaultMesh d = defaultMesh(cfg, s);
        const auto coarse = bw::cavity::solveCrossSection(bw::cavity::buildSectionMesh(s, d.h), s.area, d.kappaMax);
        const SectionMesh fine = bw::cavity::buildSectionMesh(s, 0.5 * d.h);
        const auto finer = bw::cavity::solveCrossSection(fine, s.area, d.kappaMax);
        double worst = 0.0;
        for (std::size_t i = 1; i <= 10; ++i) worst = std::max(worst, std::abs(finer.kappa[i] - coarse.kappa[i]) / coarse.kappa[i]);
        std::printf("[test27] theta = %4.1f deg: worst relative change of kappa_1..10 (h -> h/2) = %.3e, nodes %zu -> %zu\n", th,
                    worst, bw::cavity::buildSectionMesh(s, d.h).nodes.size(), fine.nodes.size());
        REQUIRE(worst < 1e-3);
    }
}

TEST_CASE("slant cross-section: first non-zero mode at theta 30 converged to h/4", "[slant][validation][test28]") {
    // §16 row 28(b): the first non-zero cross-section mode at the default mesh agrees with the mesh halved twice within 0.05 %.
    const auto cfg = default4x12(30.0);
    const SlantSection s = bw::cavity::slantSection(cfg);
    const DefaultMesh d = defaultMesh(cfg, s);
    const auto def = bw::cavity::solveCrossSection(bw::cavity::buildSectionMesh(s, d.h), s.area, d.kappaMax);
    const auto quarter = bw::cavity::solveCrossSection(bw::cavity::buildSectionMesh(s, 0.25 * d.h), s.area, d.kappaMax);
    const double rel = std::abs(def.kappa[1] - quarter.kappa[1]) / quarter.kappa[1];
    std::printf("[test28b] kappa_1 default = %.9f 1/m, h/4 = %.9f 1/m, rel diff = %.3e\n", def.kappa[1], quarter.kappa[1], rel);
    REQUIRE(rel <= 5e-4);
}
