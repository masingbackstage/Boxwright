// D1 (MODEL §8.1, §4.2): a capsule on the aperture plane of its driver has diaphragm points on the stair-case
// face. The face test must accept the rounding of the frame transforms (a few ulp), and a capsule where no point
// contributes must be refused instead of returning a silent operator.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

const Vec3 kAxis{0.0, 0.0, 1.0};
constexpr double kAlpha = 0.5;  // pressure / gradient mix of the operator

}  // namespace

TEST_CASE("point a few ulp past the aperture plane is inside the waveguide (MODEL 8.1)",
          "[waveguide][interior][cone-rim]") {
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);
    const double zFace = c.cabinet.baffleThickness;  // aperture plane (z = 18 mm in test_interior.cpp)
    // Four ulp of relative rounding, as produced by the frame transforms of the engine (engine.cpp, micPoseNow).
    const double zRound = zFace * (1.0 + 4.0 * std::numeric_limits<double>::epsilon());
    std::vector<cplx> pr, gr;
    CHECK(fp.interiorField(100, Vec3{0.0, 0.0, zFace}, kAxis, pr, gr));
    CHECK(fp.interiorField(100, Vec3{0.0, 0.0, zRound}, kAxis, pr, gr));
    CHECK_FALSE(fp.interiorField(100, Vec3{0.0, 0.0, zFace + 1.0e-3}, kAxis, pr, gr));  // 1 mm in front of the baffle
}

TEST_CASE("interiorMicAnchors refuses a capsule where no point contributes (MODEL 8.1)",
          "[waveguide][interior][cone-rim]") {
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);

    // Every point outside the stair-case (beyond the cutout radius): refused.
    const std::vector<Vec3> outsideOnly = {Vec3{0.30, 0.0, 0.010}, Vec3{0.31, 0.0, 0.012}};
    REQUIRE_THROWS_AS(fp.interiorMicAnchors(outsideOnly, {1.0, 1.0}, kAxis, kAlpha), std::invalid_argument);

    // Every point inside, but all with zero weight: the operator would be zero, so refused too.
    const std::vector<Vec3> insideOnly = {Vec3{0.0, 0.0, 0.010}, Vec3{0.03, 0.0, 0.012}};
    REQUIRE_THROWS_AS(fp.interiorMicAnchors(insideOnly, {0.0, 0.0}, kAxis, kAlpha), std::invalid_argument);

    // One point inside with a weight is enough: the outside point is reported by index and does not throw.
    const std::vector<Vec3> mixed = {Vec3{0.0, 0.0, 0.010}, Vec3{0.30, 0.0, 0.010}};
    const waveguide::FrontPath::InteriorAnchors A = fp.interiorMicAnchors(mixed, {1.0, 1.0}, kAxis, kAlpha);
    CHECK(A.outside == std::vector<std::size_t>{1});
}
