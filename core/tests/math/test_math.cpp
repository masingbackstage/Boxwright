#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "boxwright/math/fft.hpp"
#include "boxwright/math/linalg.hpp"

using namespace bw;

TEST_CASE("rfft/irfft round trip", "[math]") {
    std::vector<double> x(64);
    for (std::size_t i = 0; i < x.size(); ++i) x[i] = std::sin(0.3 * i) + 0.1 * i;
    std::vector<cplx> X;
    fft::rfft(x, X);
    std::vector<double> y;
    fft::irfft(X, 64, y);
    for (std::size_t i = 0; i < x.size(); ++i) REQUIRE_THAT(y[i], Catch::Matchers::WithinAbs(x[i], 1e-12));
}

TEST_CASE("complex LU solve", "[math]") {
    std::vector<cplx> A{{2, 1}, {1, 0}, {0, 1}, {3, -1}};
    std::vector<cplx> b{{1, 0}, {0, 1}};
    auto A0 = A;
    auto x = b;
    REQUIRE(linalg::solve(A, 2, x, 1));
    for (int i = 0; i < 2; ++i) {
        cplx r = A0[i * 2] * x[0] + A0[i * 2 + 1] * x[1] - b[i];
        REQUIRE(std::abs(r) < 1e-12);
    }
}
