#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "boxwright/radiation/radiation.hpp"

using namespace bw;
using Catch::Matchers::WithinAbs;

TEST_CASE("Bessel J0/J1 reference values", "[radiation]") {
    // Abramowitz & Stegun Table 9.1
    REQUIRE_THAT(radiation::besselJ0(1.0), WithinAbs(0.7651976866, 1e-9));
    REQUIRE_THAT(radiation::besselJ1(1.0), WithinAbs(0.4400505857, 1e-9));
    REQUIRE_THAT(radiation::besselJ0(10.0), WithinAbs(-0.2459357645, 1e-9));
    REQUIRE_THAT(radiation::besselJ1(10.0), WithinAbs(0.0434727462, 1e-9));
    REQUIRE_THAT(radiation::besselJ1(100.0), WithinAbs(-0.0771453520, 1e-9));
}

TEST_CASE("Struve H1 reference values", "[radiation]") {
    // A&S Table 12.1 / DLMF 11.2: H1(1)=0.1984573, H1(5)=0.8078119 (series), large-x asymptote.
    REQUIRE_THAT(radiation::struveH1(1.0), WithinAbs(0.19845733620, 1e-8));
    REQUIRE_THAT(radiation::struveH1(5.0), WithinAbs(0.80781195, 1e-7));
    // For large x: H1(x) ≈ Y1(x) + (2/π)(1 + 1/x² − 3/x⁴); Y1(50) = -0.0567956685
    const double x = 50.0;
    const double asym = -0.0567956685 + (2.0 / kPi) * (1.0 + 1.0 / (x * x) - 3.0 / (x * x * x * x));
    REQUIRE_THAT(radiation::struveH1(x), WithinAbs(asym, 1e-7));
}

TEST_CASE("Baffled piston impedance limits", "[radiation]") {
    const Air air = makeAir(20.0);
    const double a = 0.1, S = kPi * a * a;
    // High ka: Z → ρc/S
    const double kHi = 200.0 / a;
    const cplx zHi = radiation::baffledPistonImpedance(kHi, a, air);
    REQUIRE(std::abs(zHi.real() / (air.rhoC() / S) - 1.0) < 0.01);
    // Low ka: mass 8ρ/(3π²a) per acoustic convention: X = ω·8ρ/(3π² a)
    const double kLo = 0.01 / a;
    const cplx zLo = radiation::baffledPistonImpedance(kLo, a, air);
    const double M = 8.0 * air.rho / (3.0 * kPi * kPi * a);
    REQUIRE(std::abs(zLo.imag() / (kLo * air.c * M) - 1.0) < 1e-3);
}
