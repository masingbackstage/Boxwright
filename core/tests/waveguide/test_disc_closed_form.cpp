// Closed form of the axis-normal capsule disc (MODEL §10, Graf addition theorem). interiorDiscAnchors replaces the diaphragm
// quadrature of the same disc by one centre evaluation per mode, times the disc factor 2J1(x)/x. The reference is the diaphragm
// product rule at 48 × 64 nodes, which agrees with the closed form to round-off (test 1). The default 12 × 16 rule is checked
// against the closed form at the capsule radius (test 2); the diagnostic test at the end prints the MODEL §10 tables over
// several radii and is hidden from the default run.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "boxwright/mic/mic.hpp"
#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

constexpr double kCapsuleRadius = 0.009;  // MODEL §10 default capsule radius (m)
constexpr double kDegrees = 180.0 / kPi;
// First zeros of J1 (Abramowitz and Stegun, Table 9.5): α_m of duct modes m = 1 … 5 (α_0 = 0 is the plane mode).
constexpr double kAlpha1 = 3.8317059702, kAlpha5 = 16.4706300509;

// Largest entry of got − ref, relative to the largest entry of ref.
template <typename T>
double relDiff(const std::vector<T>& got, const std::vector<T>& ref) {
    double scale = 0.0, err = 0.0;
    for (std::size_t i = 0; i < ref.size(); ++i) {
        scale = std::max(scale, std::abs(ref[i]));
        err = std::max(err, std::abs(got[i] - ref[i]));
    }
    return scale > 0.0 ? err / scale : err;
}

// Anchors of the disc by the diaphragm product rule of the given orders: the rule the closed form replaces.
waveguide::FrontPath::InteriorAnchors quadratureAnchors(const waveguide::FrontPath& fp, const Vec3& centre, double a,
                                                        const Vec3& axis, double alpha, int nr, int nphi) {
    const std::vector<mic::QuadPoint> q = mic::diaphragmQuadrature(mic::Pose{centre, axis}, a, nr, nphi);
    std::vector<Vec3> pts;
    std::vector<double> w;
    for (const mic::QuadPoint& p : q) {
        pts.push_back(p.position);
        w.push_back(p.weight);
    }
    return fp.interiorMicAnchors(pts, w, axis, alpha);
}

// The section of widest radius and its mid-height point on the axis: a small axis-normal disc about it lies inside the section,
// clear of both faces, and a disc about the same height off the axis stays inside as well.
Vec3 widestSectionCentre(const waveguide::FrontPathGeometry& g, double& radius) {
    std::size_t best = 0;
    for (std::size_t i = 1; i < g.sectionRadius.size(); ++i)
        if (g.sectionRadius[i] > g.sectionRadius[best]) best = i;
    radius = g.sectionRadius[best];
    return Vec3{0.0, 0.0, 0.5 * (g.sectionZ0[best] + g.sectionZ1[best])};
}

}  // namespace

TEST_CASE("closed-form disc anchors equal the fine quadrature to round-off", "[waveguide][closed-form]") {
    // MODEL §10: the closed form is exact for every mode, so against a converged quadrature the difference is round-off.
    // Both signs of the capsule axis and the pressure, gradient and mixed pattern are covered; the operator bound to a grid
    // must agree as well, since it is linear in the anchors.
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);
    double R = 0.0;
    const Vec3 onAxis = widestSectionCentre(waveguide::frontPathGeometry(c, 0), R);
    const Vec3 offAxis{0.03, -0.02, onAxis.z};
    const double a = kCapsuleRadius;
    for (const Vec3& centre : {onAxis, offAxis}) {
        for (const double sign : {1.0, -1.0}) {
            const Vec3 axis{0.0, 0.0, sign};
            CHECK(fp.discClosedFormApplies(centre, a, axis));
            for (const double alpha : {0.0, 0.5, 1.0}) {
                const waveguide::FrontPath::InteriorAnchors closed = fp.interiorDiscAnchors(centre, a, axis, alpha);
                const waveguide::FrontPath::InteriorAnchors fine = quadratureAnchors(fp, centre, a, axis, alpha, 48, 64);
                CHECK(closed.outside.empty());
                CHECK(fine.outside.empty());
                std::vector<cplx> opClosed, opFine;
                fp.interiorMicOperator(closed, opClosed);
                fp.interiorMicOperator(fine, opFine);
                CHECK(relDiff(closed.c, fine.c) < 1e-9);
                CHECK(relDiff(opClosed, opFine) < 1e-9);
            }
        }
    }
}

TEST_CASE("default 12 x 16 quadrature against the closed form at the capsule radius", "[waveguide][closed-form]") {
    // MODEL §10 regime. On the axis the disc integrand is radially symmetric, and the 12-point radial Gauss rule integrates
    // ρ^(2k) exactly for k ≤ 11, so the 12 × 16 rule matches the closed form to round-off there. Off the axis the error grows
    // with the disc radius; at the engine's 9 mm capsule it stays below 1e-8 at the offsets tested. The full table over
    // several radii is printed by the diagnostic test at the end of this file.
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);
    double R = 0.0;
    const Vec3 onAxis = widestSectionCentre(waveguide::frontPathGeometry(c, 0), R);
    const Vec3 axis{0.0, 0.0, -1.0};
    const double alpha = 0.5;
    for (const double offset : {0.0, 0.036, 0.090}) {
        const Vec3 centre{offset, 0.0, onAxis.z};
        const waveguide::FrontPath::InteriorAnchors closed = fp.interiorDiscAnchors(centre, kCapsuleRadius, axis, alpha);
        const waveguide::FrontPath::InteriorAnchors rule12 = quadratureAnchors(fp, centre, kCapsuleRadius, axis, alpha, 12, 16);
        CHECK(relDiff(rule12.c, closed.c) < 1e-8);
    }
}

TEST_CASE("discs that do not qualify keep the quadrature", "[waveguide][closed-form]") {
    // MODEL §10: the closed form needs an axis-normal disc inside one section, not crossing a wall and not on an interior
    // junction plane (where findSection would assign the disc's other points to the first section in order).
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);
    const waveguide::FrontPathGeometry g = waveguide::frontPathGeometry(c, 0);
    double R = 0.0;
    const Vec3 centre = widestSectionCentre(g, R);
    const double a = kCapsuleRadius;
    const Vec3 axis{0.0, 0.0, -1.0};

    SECTION("a tilted capsule axis") {
        const double t = 20.0 / kDegrees;
        const Vec3 tilted{std::sin(t), 0.0, -std::cos(t)};
        CHECK_FALSE(fp.discClosedFormApplies(centre, a, tilted));
        CHECK_THROWS_AS(fp.interiorDiscAnchors(centre, a, tilted, 0.5), std::invalid_argument);
    }
    SECTION("a disc that crosses the section wall") {
        const Vec3 edge{R - 0.5 * a, 0.0, centre.z};  // rho + a = R + a/2 > R
        CHECK_FALSE(fp.discClosedFormApplies(edge, a, axis));
        CHECK_THROWS_AS(fp.interiorDiscAnchors(edge, a, axis, 0.5), std::invalid_argument);
    }
    SECTION("a centre on an interior junction plane") {
        // Two adjacent sections of positive length, both with radius at least the disc radius: the face is claimed by both.
        // A zero-length section (the aperture face of the stair) is ignored by findSection and does not make a junction.
        std::size_t junctions = 0;
        for (std::size_t i = 0; i + 1 < g.sectionRadius.size(); ++i) {
            if (!(g.sectionZ1[i + 1] > g.sectionZ0[i + 1]) || !(g.sectionZ1[i] > g.sectionZ0[i])) continue;
            if (std::min(g.sectionRadius[i], g.sectionRadius[i + 1]) < a) continue;
            const Vec3 face{0.0, 0.0, g.sectionZ1[i]};
            CHECK_FALSE(fp.discClosedFormApplies(face, a, axis));
            ++junctions;
        }
        CHECK(junctions > 0);
    }
    SECTION("the qualifying centre itself does qualify") {
        CHECK(fp.discClosedFormApplies(centre, a, axis));
    }
}

TEST_CASE("diagnostic: MODEL 10 tables, closed form against the diaphragm quadratures", "[.][closed-form][diagnostic]") {
    // Hidden from the default run; select it with "[.][closed-form][diagnostic]". It prints the two MODEL §10 tables: the
    // 48 × 64 agreement of test 1 and the 12 × 16 regime table of test 2 over several radii and offsets.
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);
    double R = 0.0;
    const Vec3 onAxis = widestSectionCentre(waveguide::frontPathGeometry(c, 0), R);
    const Vec3 offAxis{0.03, -0.02, onAxis.z};
    for (const Vec3& centre : {onAxis, offAxis}) {
        for (const double sign : {1.0, -1.0}) {
            const Vec3 axis{0.0, 0.0, sign};
            for (const double alpha : {0.0, 0.5, 1.0}) {
                const waveguide::FrontPath::InteriorAnchors closed = fp.interiorDiscAnchors(centre, kCapsuleRadius, axis, alpha);
                const waveguide::FrontPath::InteriorAnchors fine = quadratureAnchors(fp, centre, kCapsuleRadius, axis, alpha, 48, 64);
                std::vector<cplx> opClosed, opFine;
                fp.interiorMicOperator(closed, opClosed);
                fp.interiorMicOperator(fine, opFine);
                std::printf("[closed-form vs 48x64] centre z=%.4f off-axis=%.3f sign=%+.0f alpha=%.1f: anchors %.2e, bound operator %.2e\n",
                            centre.z, std::hypot(centre.x, centre.y), sign, alpha, relDiff(closed.c, fine.c), relDiff(opClosed, opFine));
            }
        }
    }
    const Vec3 axis{0.0, 0.0, -1.0};
    const double alpha = 0.5;
    for (const double offset : {0.0, 0.036, 0.090}) {
        const Vec3 centre{offset, 0.0, onAxis.z};
        for (const double a : {0.002, 0.005, kCapsuleRadius, 0.015, 0.020}) {
            const waveguide::FrontPath::InteriorAnchors closed = fp.interiorDiscAnchors(centre, a, axis, alpha);
            const waveguide::FrontPath::InteriorAnchors rule12 = quadratureAnchors(fp, centre, a, axis, alpha, 12, 16);
            std::printf("[12x16 vs closed] offset %5.1f mm, a %5.1f mm, kappa*a mode1 %.3f mode5 %.3f: relative error %.2e\n",
                        offset * 1e3, a * 1e3, kAlpha1 * a / R, kAlpha5 * a / R, relDiff(rule12.c, closed.c));
        }
    }
}
