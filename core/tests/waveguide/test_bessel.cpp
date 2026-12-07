#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <vector>

#include "boxwright/radiation/radiation.hpp"
#include "../../src/waveguide/detail.hpp"

using namespace bw;

// Bessel functions and J1 zeros used by the duct modes ψ_m = J0(α_m r/R)/J0(α_m) (MODEL §4.2).

TEST_CASE("Bessel J0/J1 match the repository reference", "[waveguide][bessel]") {
    // Covers the power-series branch (x < 12) and the Hankel asymptotic branch (x ≥ 12).
    for (double x : {0.0, 0.3, 1.0, 2.4048255577, 3.8317059702, 5.0, 8.7, 11.99, 12.0, 12.01, 20.0, 37.5, 80.0}) {
        double j0 = 0.0, j1 = 0.0;
        waveguide::detail::besselJ0J1(x, j0, j1);
        CHECK_THAT(j0, Catch::Matchers::WithinAbs(radiation::besselJ0(x), 1e-9));
        CHECK_THAT(j1, Catch::Matchers::WithinAbs(radiation::besselJ1(x), 1e-9));
    }
}

TEST_CASE("J1 zeros are roots and match tabulated values", "[waveguide][bessel]") {
    // α_0 = 0 (rigid-duct plane mode); α_1..α_4 are the first zeros of J1 (tabulated to 10 digits).
    const double tabulated[] = {0.0, 3.8317059702, 7.0155866698, 10.1734681351, 13.3236919363};
    double prev = -1.0;
    for (int m = 0; m <= 4; ++m) {
        const double a = waveguide::detail::besselJ1Zero(m);
        CHECK_THAT(a, Catch::Matchers::WithinAbs(tabulated[m], 1e-8));
        CHECK(a > prev);
        prev = a;
        if (m > 0) {
            double j0 = 0.0, j1 = 0.0;
            waveguide::detail::besselJ0J1(a, j0, j1);
            CHECK(std::abs(j1) < 1e-10);
        }
    }
}

TEST_CASE("Gauss-Legendre rule is exact to degree 2n-1", "[waveguide][quadrature]") {
    for (int n : {1, 2, 5, 16}) {
        std::vector<double> x, w;
        waveguide::detail::gaussLegendre(n, x, w);
        REQUIRE(x.size() == static_cast<std::size_t>(n));
        REQUIRE(w.size() == static_cast<std::size_t>(n));
        for (int d = 0; d <= 2 * n - 1; ++d) {
            double s = 0.0;
            for (std::size_t i = 0; i < x.size(); ++i) s += w[i] * std::pow(x[i], d);
            const double exact = (d % 2 == 1) ? 0.0 : 2.0 / (d + 1);
            CHECK_THAT(s, Catch::Matchers::WithinAbs(exact, 1e-12));
        }
    }
}
