#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/math/types.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/waveguide/waveguide.hpp"
#include "../../src/waveguide/detail.hpp"

using namespace bw;

namespace {

// Direct evaluation of the Rayleigh integral for a unit-radius baffled aperture (a = 1, S = π) with the
// orthonormal modes ψ_m = J0(α_m r)/J0(α_m) (MODEL §4.2, Zorumski 1973):
//   Ẑ_mn = (ka/S) ∫∫ r r' ψ_m(r) ψ_n(r') G(r,r') dr dr',   G = ∫_0^{2π} (sin kR + j cos kR)/R dφ,
// with R² = r² + r'² − 2rr' cos φ. Re G is a smooth trapezoid in φ. Im G uses the closed form
// ∫_0^{2π} dφ/R = 4K(κ)/(r+r'), κ = 2√(rr')/(r+r'), plus the smooth remainder ∫(cos kR − 1)/R dφ.
// Radial rule: nr-point Gauss–Legendre on [0,1]. The log-singular diagonal of Im G converges as O(1/nr).
void rayleighQuadrature(double ka, int n, int nr, int nphi, std::vector<double>& re, std::vector<double>& im) {
    std::vector<double> x, w;
    waveguide::detail::gaussLegendre(nr, x, w);
    std::vector<double> r(static_cast<std::size_t>(nr)), wr(static_cast<std::size_t>(nr));
    for (int i = 0; i < nr; ++i) {
        r[static_cast<std::size_t>(i)] = 0.5 * (1.0 + x[static_cast<std::size_t>(i)]);
        wr[static_cast<std::size_t>(i)] = 0.5 * w[static_cast<std::size_t>(i)];
    }
    std::vector<double> alpha(static_cast<std::size_t>(n)), J0a(static_cast<std::size_t>(n));
    for (int m = 0; m < n; ++m) {
        alpha[static_cast<std::size_t>(m)] = waveguide::detail::besselJ1Zero(m);
        J0a[static_cast<std::size_t>(m)] = radiation::besselJ0(alpha[static_cast<std::size_t>(m)]);
    }
    std::vector<std::vector<double>> psi(static_cast<std::size_t>(n), std::vector<double>(static_cast<std::size_t>(nr)));
    for (int m = 0; m < n; ++m)
        for (int i = 0; i < nr; ++i) {
            const std::size_t mm = static_cast<std::size_t>(m), ii = static_cast<std::size_t>(i);
            psi[mm][ii] = m == 0 ? 1.0 : radiation::besselJ0(alpha[mm] * r[ii]) / J0a[mm];
        }

    const std::size_t N = static_cast<std::size_t>(n);
    re.assign(N * N, 0.0);
    im.assign(N * N, 0.0);
    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nr; ++j) {
            const double ri = r[static_cast<std::size_t>(i)], rj = r[static_cast<std::size_t>(j)];
            double sinSum = 0.0, cosSum = 0.0;
            for (int p = 0; p < nphi; ++p) {
                const double phi = kTwoPi * p / nphi;
                const double R = std::sqrt(std::max(0.0, ri * ri + rj * rj - 2.0 * ri * rj * std::cos(phi)));
                sinSum += R < 1e-12 ? ka : std::sin(ka * R) / R;
                cosSum += R < 1e-12 ? 0.0 : (std::cos(ka * R) - 1.0) / R;
            }
            const double kmod = std::min(2.0 * std::sqrt(ri * rj) / (ri + rj), 1.0 - 1e-15);
            const double gRe = sinSum * kTwoPi / nphi;
            const double gIm = 4.0 / (ri + rj) * std::comp_ellint_1(kmod) + cosSum * kTwoPi / nphi;
            const double wij = wr[static_cast<std::size_t>(i)] * wr[static_cast<std::size_t>(j)] * ri * rj;
            for (int m = 0; m < n; ++m) {
                for (int q = 0; q < n; ++q) {
                    const double f = wij * psi[static_cast<std::size_t>(m)][static_cast<std::size_t>(i)] *
                                     psi[static_cast<std::size_t>(q)][static_cast<std::size_t>(j)];
                    const std::size_t idx = static_cast<std::size_t>(m) * N + static_cast<std::size_t>(q);
                    re[idx] += f * gRe;
                    im[idx] += f * gIm;
                }
            }
        }
    }
    for (std::size_t idx = 0; idx < N * N; ++idx) {
        re[idx] *= ka / kPi;
        im[idx] *= ka / kPi;
    }
}

}  // namespace

TEST_CASE("Zorumski real part matches direct Rayleigh quadrature", "[waveguide][zorumski]") {
    // Validates the off-diagonal radiation resistances (MODEL §4.2), not only the N = 1 piston.
    const int n = 4;
    for (double ka : {0.44, 1.0, 2.0}) {
        std::vector<double> re, im;
        rayleighQuadrature(ka, n, 48, 128, re, im);
        std::vector<cplx> Z;
        waveguide::zorumskiImpedance(ka, n, Z);
        double scale = 0.0;
        for (double v : re) scale = std::max(scale, std::abs(v));
        for (std::size_t idx = 0; idx < re.size(); ++idx) {
            CHECK_THAT(Z[idx].real(), Catch::Matchers::WithinAbs(re[idx], 1e-9 * scale));
        }
    }
}

TEST_CASE("Zorumski imaginary part matches extrapolated Rayleigh quadrature", "[waveguide][zorumski]") {
    // The reactive off-diagonal terms are checked against a Richardson extrapolation 2·f(256) − f(128) of the
    // quadrature, whose error is O(1/nr) from the log-singular diagonal. Measured residual of the extrapolation
    // at ka = 1: 0.3–0.8 % of each entry; the tolerance below is 2 % of the largest entry.
    const int n = 4;
    const double ka = 1.0;
    std::vector<double> re, im128, im256;
    rayleighQuadrature(ka, n, 128, 512, re, im128);
    rayleighQuadrature(ka, n, 256, 512, re, im256);
    std::vector<cplx> Z;
    waveguide::zorumskiImpedance(ka, n, Z);
    double scale = 0.0;
    for (double v : im256) scale = std::max(scale, std::abs(v));
    for (std::size_t idx = 0; idx < im256.size(); ++idx) {
        const double extrapolated = 2.0 * im256[idx] - im128[idx];
        CHECK_THAT(Z[idx].imag(), Catch::Matchers::WithinAbs(extrapolated, 0.02 * scale));
    }
}
