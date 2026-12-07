// Fast Bessel J0/J1 (x ≥ 0), zeros of J1 and Gauss–Legendre nodes for the waveguide module (MODEL §4.2).
// radiation::besselJ0/J1 are exact but cost O(x) trigonometric calls; the mode-matching inner loops need
// thousands of evaluations per frequency, so the waveguide uses these equivalent expansions instead.
#include "detail.hpp"

#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <mutex>

namespace bw::waveguide::detail {

void besselJ0J1(double x, double& j0, double& j1) {
    if (x < 12.0) {
        // Power series: J0 = Σ (−x²/4)^k/(k!)², J1 = (x/2) Σ (−x²/4)^k/(k!(k+1)!). The largest term is
        // ≈ I_0(12) ≈ 2e4, so the rounding error is ≈ 2e4·1e-16 — negligible for the 1e-8 tests.
        const double q = -0.25 * x * x;
        double t0 = 1.0, s0 = 1.0;
        double t1 = 1.0, s1 = 1.0;
        for (int k = 1; k < 200; ++k) {
            t0 *= q / (static_cast<double>(k) * k);
            t1 *= q / (static_cast<double>(k) * (k + 1));
            s0 += t0;
            s1 += t1;
            if (std::abs(t0) < 1e-17 * std::abs(s0) && std::abs(t1) < 1e-17 * std::abs(s1)) break;
        }
        j0 = s0;
        j1 = 0.5 * x * s1;
        return;
    }
    // Hankel asymptotic form (A&S 9.2.5–9.2.10): J_ν = sqrt(2/(πx)) [P cosχ − Q sinχ], χ = x − (ν/2+1/4)π.
    // a_k(ν) = Π_{j≤k}(4ν² − (2j−1)²)/(k! 8^k); terms shrink until k ≈ 2x, so the truncation error is
    // ≈ e^{−2x} ≈ 4e-11 at x = 12 (optimal truncation, stop when terms start to grow).
    auto eval = [x](double nu, double& out) {
        const double mu = 4.0 * nu * nu;
        double a = 1.0;               // a_k(ν)
        double p = 1.0, q = 0.0;      // P, Q partial sums
        double prevMag = 1e300;
        const double invX = 1.0 / x;  // x^{−k} is accumulated, not taken with std::pow for every term (speed only)
        double invXk = 1.0;
        for (int k = 1; k < 200; ++k) {
            const double odd = 2.0 * k - 1.0;
            a *= (mu - odd * odd) / (k * 8.0);
            invXk *= invX;
            const double term = a * invXk;
            if (std::abs(term) > prevMag) break;  // asymptotic series started diverging
            prevMag = std::abs(term);
            // P uses even k with sign (−1)^{k/2}; Q uses odd k with sign (−1)^{(k−1)/2}.
            if (k % 2 == 0) {
                p += ((k / 2) % 2 == 0 ? 1.0 : -1.0) * term;
            } else {
                q += (((k - 1) / 2) % 2 == 0 ? 1.0 : -1.0) * term;
            }
            if (std::abs(term) < 1e-18) break;
        }
        const double chi = x - (0.5 * nu + 0.25) * kPi;
        out = std::sqrt(2.0 / (kPi * x)) * (p * std::cos(chi) - q * std::sin(chi));
    };
    eval(0.0, j0);
    eval(1.0, j1);
}

double besselJ1Zero(int m) {
    static const std::array<double, kMaxZeroIndex + 1> table = [] {
        std::array<double, kMaxZeroIndex + 1> z{};
        z[0] = 0.0;
        for (int i = 1; i <= kMaxZeroIndex; ++i) {
            // McMahon's expansion for the i-th zero of J1 (μ = 4): β = (i + 1/4)π, j ≈ β − 3/(8β) − …
            const double beta = (i + 0.25) * kPi;
            double x = beta - 3.0 / (8.0 * beta);  // Newton below converges from here for all i ≥ 1
            // Newton on J1 with J1' = J0 − J1/x.
            for (int it = 0; it < 60; ++it) {
                double j0 = 0, j1 = 0;
                besselJ0J1(x, j0, j1);
                const double dj1 = j0 - j1 / x;
                const double step = j1 / dj1;
                x -= step;
                if (std::abs(step) < 1e-15 * x) break;
            }
            z[i] = x;
        }
        return z;
    }();
    return table[static_cast<std::size_t>(m)];
}

void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<std::size_t>(n), 0.0);
    w.assign(static_cast<std::size_t>(n), 0.0);
    const int half = (n + 1) / 2;
    for (int i = 1; i <= half; ++i) {
        // Initial guess (Tricomi) then Newton on the Legendre polynomial P_n.
        double z = std::cos(kPi * (i - 0.25) / (n + 0.5));
        double dp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            dp = n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / dp;
            z -= dz;
            if (std::abs(dz) < 1e-16) break;
        }
        // Recompute the derivative at the converged node for the weight.
        double p1 = 1.0, p2 = 0.0;
        for (int j = 1; j <= n; ++j) {
            const double p3 = p2;
            p2 = p1;
            p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
        }
        dp = n * (z * p1 - p2) / (z * z - 1.0);
        const double wi = 2.0 / ((1.0 - z * z) * dp * dp);
        const std::size_t lo = static_cast<std::size_t>(i - 1);
        const std::size_t hi = static_cast<std::size_t>(n - i);
        x[lo] = -z;
        w[lo] = wi;
        x[hi] = z;
        w[hi] = wi;
    }
}

// Cached rule: the nodes depend only on n, so each order is computed once and shared. The Zorumski quadrature asks for
// a few orders per anchor, and recomputing them by Newton iteration dominated its cost. The mutex guards the map only;
// rules are never erased, so the returned references stay valid.
const GaussRule& gaussLegendreRule(int n) {
    static std::mutex guard;
    static std::map<int, std::unique_ptr<GaussRule>> rules;
    std::lock_guard<std::mutex> lock(guard);
    auto it = rules.find(n);
    if (it == rules.end()) {
        auto rule = std::make_unique<GaussRule>();
        gaussLegendre(n, rule->x, rule->w);
        it = rules.emplace(n, std::move(rule)).first;
    }
    return *it->second;
}

} // namespace bw::waveguide::detail
