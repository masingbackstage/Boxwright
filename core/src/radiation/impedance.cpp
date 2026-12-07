// Radiation impedances and special functions (MODEL.md §5.4, §5.5, §6.2).
// Special functions are computed from their integral representations with the trapezoidal rule on
// periodic integrands, which converges exponentially once the number of nodes exceeds ~|x| + 30.
// This avoids std::cyl_bessel_j (absent from libc++/macOS) and gives ~1e-13 accuracy for all x used
// here (x ≤ ~ 600).
#include "boxwright/radiation/radiation.hpp"

#include <algorithm>
#include <cmath>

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

// H_1(x) = (2x/π) ∫_0^{π/2} cos²θ sin(x sinθ) dθ  (A&S 12.1.7 with t = sinθ).
// Analytic but non-periodic integrand → Gauss–Legendre with ≥ 1.2|x| + 48 nodes.
double struveH1(double x) {
    if (x == 0.0) return 0.0;
    // Gauss–Legendre nodes computed by Newton iteration (deterministic, cached per order).
    const int n = std::max(48, static_cast<int>(1.2 * std::abs(x)) + 48);
    double s = 0.0;
    const double a = 0.0, b = kPi / 2.0;
    const double half = 0.5 * (b - a), mid = 0.5 * (b + a);
    const int m = (n + 1) / 2;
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
        const double w = 2.0 / ((1.0 - z * z) * pp * pp);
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

cplx mutualPistonImpedance(double k, double ai, double aj, double d, const Air& air) {
    auto dir = [](double ka) { return ka < 1e-8 ? 1.0 : 2.0 * besselJ1(ka) / ka; };
    const double omega = k * air.c;
    const cplx g = kJ * omega * air.rho * std::exp(-kJ * (k * d)) / (kTwoPi * d);
    return g * dir(k * ai) * dir(k * aj);
}

cplx baffledRectImpedance(double k, double w, double h, const Air& air) {
    // Equal-area circular piston (MODEL §5.5). Adequate for patch aspect ratios ≲ 3.
    const double aEq = std::sqrt(w * h / kPi);
    return baffledPistonImpedance(k, aEq, air);
}

} // namespace bw::radiation
