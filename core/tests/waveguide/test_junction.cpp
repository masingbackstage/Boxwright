#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <vector>

#include "boxwright/radiation/radiation.hpp"
#include "../../src/waveguide/detail.hpp"
#include "../../src/waveguide/impl.hpp"

using namespace bw;

namespace {

// G(n,m) = (1/S_n)∫_{disk R_n} ψ^{R_n}_n ψ^{R_w}_m dS by 96-point Gauss–Legendre in r (MODEL §4.2 junction
// Galerkin projection). Independent of the closed form in junction.cpp: uses radiation::besselJ0 directly.
double quadratureProjection(double Rn, double Rw, int n, int m) {
    std::vector<double> x, w;
    waveguide::detail::gaussLegendre(96, x, w);
    const double an = waveguide::detail::besselJ1Zero(n), am = waveguide::detail::besselJ1Zero(m);
    const double J0n = radiation::besselJ0(an), J0m = radiation::besselJ0(am);
    double sum = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double r = 0.5 * Rn * (1.0 + x[i]);
        const double psiN = n == 0 ? 1.0 : radiation::besselJ0(an * r / Rn) / J0n;
        const double psiM = m == 0 ? 1.0 : radiation::besselJ0(am * r / Rw) / J0m;
        sum += 0.5 * Rn * w[i] * r * psiN * psiM;  // dS = 2π r dr, divided by S_n = π Rn²
    }
    return 2.0 * sum / (Rn * Rn);
}

}  // namespace

TEST_CASE("Junction projection matches Gauss-Legendre quadrature", "[waveguide][junction]") {
    // Expanding and contracting pairs, and a pair with the MODEL §3.1 duct scale (mm-scale radii).
    const double radii[][2] = {{0.5, 1.0}, {1.0, 0.5}, {0.02, 0.045}, {0.045, 0.02}};
    for (const auto& pr : radii) {
        for (int n = 0; n < 4; ++n) {
            for (int m = 0; m < 4; ++m) {
                const double closed = waveguide::junctionProjection(pr[0], pr[1], n, m);
                CHECK_THAT(closed, Catch::Matchers::WithinAbs(quadratureProjection(pr[0], pr[1], n, m), 1e-8));
            }
        }
    }
}

TEST_CASE("Equal radii give the identity projection", "[waveguide][junction]") {
    // Orthonormality of ψ_m on the common disk (MODEL §4.2): G(n,m) = δ_nm, including the removable
    // singularity at β = α_n (n = m ≥ 1) and the α_0 = 0 entries.
    for (int n = 0; n < 6; ++n) {
        for (int m = 0; m < 6; ++m) {
            const double g = waveguide::junctionProjection(0.03, 0.03, n, m);
            CHECK_THAT(g, Catch::Matchers::WithinAbs(n == m ? 1.0 : 0.0, 1e-10));
        }
    }
}
