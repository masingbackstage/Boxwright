// Quadrature for disk-averaged mode shapes and patch means (MODEL §5.2 item 3, §5.5).
#include "boxwright/cavity/detail.hpp"

#include <algorithm>
#include <cmath>

#include "boxwright/math/types.hpp"

namespace bw::cavity::detail {

void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<std::size_t>(n), 0.0);
    w.assign(static_cast<std::size_t>(n), 0.0);
    const int half = (n + 1) / 2;
    for (int i = 0; i < half; ++i) {
        // Standard initial guess for the i-th root (0-based) of P_n.
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        for (int it = 0; it < 100; ++it) {
            double p0 = 1.0, p1 = z;  // P_0, P_1 at z; recurrence yields P_n in p1, P_{n-1} in p0
            for (int k = 2; k <= n; ++k) {
                const double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            if (n == 1) { p0 = 1.0; p1 = z; }
            const double dp = n * (z * p1 - p0) / (z * z - 1.0);
            const double dz = p1 / dp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        // Weight from the converged root.
        double p0 = 1.0, p1 = z;
        for (int k = 2; k <= n; ++k) {
            const double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
            p0 = p1;
            p1 = p2;
        }
        if (n == 1) { p0 = 1.0; p1 = z; }
        const double dp = n * (z * p1 - p0) / (z * z - 1.0);
        const double wi = 2.0 / ((1.0 - z * z) * dp * dp);
        const int hi = n - 1 - i;
        x[i] = z;
        w[i] = wi;
        x[hi] = -z;
        w[hi] = wi;
    }
    if (n % 2 == 1) x[(n - 1) / 2] = 0.0;  // middle node of an odd rule is exactly zero
}

double diskMeanCosineMode(int nx, int ny, double Lx, double Ly, double x0, double y0, double a,
                          int nr, int nt) {
    const double kx = nx * kPi / Lx;
    const double ky = ny * kPi / Ly;
    if (a <= 0.0) return std::cos(kx * x0) * std::cos(ky * y0);
    std::vector<double> s, w;
    gaussLegendre(nr, s, w);
    double acc = 0.0;
    for (int q = 0; q < nr; ++q) {
        // r ∈ [0, a] mapped from [-1, 1]; the Jacobian of the polar measure contributes r.
        const double r = 0.5 * a * (s[q] + 1.0);
        const double wr = 0.5 * a * w[q] * r;
        double ang = 0.0;
        for (int t = 0; t < nt; ++t) {
            const double th = kTwoPi * t / nt;
            ang += std::cos(kx * (x0 + r * std::cos(th))) * std::cos(ky * (y0 + r * std::sin(th)));
        }
        acc += wr * ang;
    }
    // ∫dθ ≈ (2π/nt)Σ; divide by the disk area πa².
    return acc * (kTwoPi / nt) / (kPi * a * a);
}

int diskRadialNodes(double kMaxA) {
    return std::max(12, static_cast<int>(std::ceil(0.5 * kMaxA)) + 16);
}

int diskAzimuthNodes(double kMaxA) {
    return std::max(24, static_cast<int>(std::ceil(kMaxA)) + 24);
}

double meanCos1D(int n, double L, double x1, double x2) {
    if (n == 0) return 1.0;
    const double k = n * kPi / L;
    const double len = x2 - x1;
    if (len <= 0.0) return std::cos(k * x1);
    return (std::sin(k * x2) - std::sin(k * x1)) / (k * len);
}

} // namespace bw::cavity::detail
