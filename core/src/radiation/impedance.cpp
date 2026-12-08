// Radiation impedances and special functions (MODEL.md §5.4, §5.5, §6.2).
// Special functions are computed from their integral representations with the trapezoidal rule on
// periodic integrands, which converges exponentially once the number of nodes exceeds ~|x| + 30.
// This avoids std::cyl_bessel_j (absent from libc++/macOS) and gives ~1e-13 accuracy for all x used
// here (x ≤ ~ 600).
#include "boxwright/radiation/radiation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <vector>

namespace bw::radiation {

namespace {
int nodesFor(double x) { return static_cast<int>(std::ceil(std::abs(x))) + 40; }
} // namespace

// J_n(x) = (1/π) ∫_0^π cos(nθ − x sinθ) dθ. The integrand extended to [0, 2π] is periodic, so a
// trapezoid over the full period (halved) is spectrally accurate.
static double besselJn(int n, double x) {
    const int N = 2 * nodesFor(x);
    double s = 0.0;
    for (int i = 0; i < N; ++i) {
        const double th = kTwoPi * i / N;
        s += std::cos(n * th - x * std::sin(th));
    }
    return s / N;
}

double besselJ0(double x) { return besselJn(0, x); }
double besselJ1(double x) { return besselJn(1, x); }

namespace {

// Gauss–Legendre nodes and weights on [−1, 1] for order n: the non-negative half (z_i, w_i), i = 1 … ⌈n/2⌉,
// by Newton iteration on P_n. Deterministic: the same n always gives the same bits.
struct GaussLegendreHalf {
    std::vector<double> z, w;
};

GaussLegendreHalf gaussLegendreHalf(int n) {
    GaussLegendreHalf g;
    const int m = (n + 1) / 2;
    g.z.resize(static_cast<std::size_t>(m));
    g.w.resize(static_cast<std::size_t>(m));
    for (int i = 1; i <= m; ++i) {
        double z = std::cos(kPi * (i - 0.25) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        g.z[static_cast<std::size_t>(i - 1)] = z;
        g.w[static_cast<std::size_t>(i - 1)] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    return g;
}

// Cached per order. The cache is per thread (the engine evaluates bins on a small worker pool), so no locking is
// needed and every thread computes bit-identical nodes for a given n. An ordered map keeps iteration deterministic.
const GaussLegendreHalf& cachedGaussLegendreHalf(int n) {
    thread_local std::map<int, GaussLegendreHalf> cache;
    auto it = cache.find(n);
    if (it == cache.end()) it = cache.emplace(n, gaussLegendreHalf(n)).first;
    return it->second;
}

} // namespace

// H_1(x) = (2x/π) ∫_0^{π/2} cos²θ sin(x sinθ) dθ  (A&S 12.1.7 with t = sinθ).
// Analytic but non-periodic integrand → Gauss–Legendre with ≥ 1.2|x| + 48 nodes.
double struveH1(double x) {
    if (x == 0.0) return 0.0;
    const int n = std::max(48, static_cast<int>(1.2 * std::abs(x)) + 48);
    const GaussLegendreHalf& g = cachedGaussLegendreHalf(n);
    double s = 0.0;
    const double a = 0.0, b = kPi / 2.0;
    const double half = 0.5 * (b - a), mid = 0.5 * (b + a);
    const int m = (n + 1) / 2;
    for (int i = 1; i <= m; ++i) {
        const double z = g.z[static_cast<std::size_t>(i - 1)];
        const double w = g.w[static_cast<std::size_t>(i - 1)];
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            if (sgn == 1 && 2 * i - 1 == n) break;  // middle node counted once
            const double th = mid + sgn * half * z;
            const double c = std::cos(th);
            s += w * c * c * std::sin(x * std::sin(th));
        }
    }
    return (2.0 * x / kPi) * half * s;
}

cplx baffledPistonImpedance(double k, double a, const Air& air) {
    const double S = kPi * a * a;
    const double x = 2.0 * k * a;
    if (x < 1e-6) {
        // Low-ka limits: R1 → x²/8, X1 → 4x/(3π). Avoid 0/0.
        return (air.rhoC() / S) * cplx{x * x / 8.0, 4.0 * x / (3.0 * kPi)};
    }
    const double R1 = 1.0 - 2.0 * besselJ1(x) / x;
    const double X1 = 2.0 * struveH1(x) / x;
    return (air.rhoC() / S) * cplx{R1, X1};
}

namespace {
// Grazing directivity 2J1(ka)/(ka) of a baffled piston (MODEL §6.2), with the ka → 0 limit 1.
double pistonDirectivity(double ka) { return ka < 1e-8 ? 1.0 : 2.0 * besselJ1(ka) / ka; }
} // namespace

cplx mutualPistonImpedance(double k, double ai, double aj, double d, const Air& air) {
    const double omega = k * air.c;
    const cplx g = kJ * omega * air.rho * std::exp(-kJ * (k * d)) / (kTwoPi * d);
    return g * pistonDirectivity(k * ai) * pistonDirectivity(k * aj);
}

cplx crossPlaneMutualImpedance(double k, double ai, double aj, double ci, double cj, double d, const Air& air) {
    // Coplanar apertures (c = 0): exactly the §6.2 expression, with s = 1 in the directivity argument.
    if (ci == 0.0 && cj == 0.0) return mutualPistonImpedance(k, ai, aj, d, air);
    // MODEL §5.6.6(c): D_k = 2J1(k a_k s_k)/(k a_k s_k) when c_k ≥ 0 (the other aperture lies in front of k's plane), and 0
    // when c_k < 0. s_k = √(1 − c_k²) projects the aperture's radius onto the plane seen from the other aperture.
    auto factor = [k](double a, double c) {
        if (c < 0.0) return 0.0;
        const double s = std::sqrt(std::max(0.0, 1.0 - c * c));
        return pistonDirectivity(k * a * s);
    };
    const double omega = k * air.c;
    const cplx g = kJ * omega * air.rho * std::exp(-kJ * (k * d)) / (kTwoPi * d);
    return g * factor(ai, ci) * factor(aj, cj);
}

cplx baffledRectImpedance(double k, double w, double h, const Air& air) {
    // Equal-area circular piston (MODEL §5.5). Adequate for patch aspect ratios ≲ 3.
    const double aEq = std::sqrt(w * h / kPi);
    return baffledPistonImpedance(k, aEq, air);
}

} // namespace bw::radiation
