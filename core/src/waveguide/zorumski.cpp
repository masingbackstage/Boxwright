// Modal radiation impedance of a baffled circular aperture (Zorumski 1973), MODEL §4.2.
//
// Derivation (normalisation: ψ_m = J0(α_m r/a)/J0(α_m), (1/S)∫ψ_mψ_n dS = δ_mn, S = πa², J1(α_m) = 0):
//  1. Rayleigh integral for a baffled plane (half-space, e^{+jωt}):  p(x) = (jωρ/2π)∫_S u(x') e^{−jkR}/R dS'.
//  2. Modal projections P_m = (1/S)∫ p ψ_m dS and flows U_m = ∫ u ψ_m dS (u = Σ V_n ψ_n, U_n = S V_n). Then
//        P_m = Σ_n Z_mn U_n,  Z_mn = jωρ I_mn/(2π S²),  I_mn = ∫∫ ψ_m ψ_n e^{−jkR}/R dS dS'.
//     Normalised by ρc/S:  Ẑ_mn = Z_mn S/(ρc) = jk I_mn/(2πS).  (For m = n = 0 this is the baffled piston.)
//  3. Sommerfeld identity at z = 0:  e^{−jkR}/R = ∫_0^∞ J0(τR) τ/(jγ) dτ, γ = sqrt(k² − τ²), Im γ ≤ 0
//     (γ = −j sqrt(τ²−k²) for τ > k). The Graf addition theorem, J0(τ|x−x'|) = (1/2π)∮ e^{jτ n̂·(x−x')} dφ,
//     gives ∫∫ f g J0(τ|x−x'|) dS dS' = (2π)² F(τ)G(τ) with F(τ) = ∫_0^a f(r) J0(τr) r dr. Hence
//        Ẑ_mn = (2k/a²) ∫_0^∞ τ Ψ_m(τ) Ψ_n(τ) / γ dτ,   Ψ_m(τ) = ∫_0^a ψ_m(r) J0(τr) r dr.
//  4. Closed form (Lommel's integral ∫_0^1 x J0(αx)J0(βx)dx = β J0(α)J1(β)/(β²−α²) when J1(α) = 0):
//        Ψ_m(τ) = a² β J1(β)/(β² − α_m²),   β = τa        (for α_0 = 0: a² J1(β)/β).
//  5. With κ = ka and β = τa, and 1/γ = a/sqrt(κ²−β²):
//        Ẑ_mn = 2κ ∫_0^∞ β g_m(β) g_n(β) / sqrt(κ² − β²) dβ,   g_m(β) = β J1(β)/(β² − α_m²).
//     Substitutions remove the inverse-square-root singularity at β = κ:
//        β < κ:  β = κ sinθ  →  ∫_0^{π/2} β g_m g_n dθ                         (real: radiation)
//        β > κ:  1/sqrt(κ²−β²) = j/sqrt(β²−κ²), β = κ cosh t  →  j∫_0^∞ β g_m g_n dt  (imaginary: mass)
//     Checks: Ẑ_00 → κ²/2 + j 8κ/(3π) as κ → 0 (baffled piston R1, X1 low-ka limits).
//     g_m is entire (the removable singularities at β = α_m are cancelled by J1(α_m) = 0), so no
//     principal-value treatment is needed; at |β² − α_m²| ≈ 0 the limit g_m = J0(α_m)/2 is used.
//  6. Convergence: the integrand decays as β^{-3} with oscillation (J1² ~ cos²(β−3π/4)/(πβ)). The
//     upper limit B = max(κ, α_max) + 60 truncates the oscillatory part; its remainder is ≈ κ/(πB³)
//     (≈ 1e-5 for κ = 50), and the non-oscillating mean part (J1² → 1/(πβ)) beyond B is added in
//     closed form via the substitution β = B/u and 16-point Gauss on u ∈ (0,1]. Real and imaginary
//     quadratures use Gauss–Legendre nodes (θ-panel and t-panels with 8 nodes per panel).
#include "detail.hpp"

#include <algorithm>
#include <cmath>

namespace bw::waveguide::detail {

void zorumskiMatrix(double kappa, int n, std::vector<cplx>& Z) {
    Z.assign(static_cast<std::size_t>(n) * n, cplx{0.0, 0.0});
    if (n <= 0 || !(kappa > 0.0)) return;
    const std::size_t N = static_cast<std::size_t>(n);

    std::vector<double> alpha(N), J0atAlpha(N);
    for (std::size_t m = 0; m < N; ++m) {
        alpha[m] = besselJ1Zero(static_cast<int>(m));
        double j0 = 0, j1 = 0;
        besselJ0J1(alpha[m], j0, j1);
        J0atAlpha[m] = j0;
    }
    const double alphaMax = alpha[N - 1];

    // Accumulators: IR = ∫ β g_m g_n (real part quadrature), II = ∫ β g_m g_n (imag part quadrature).
    std::vector<double> IR(N * N, 0.0), II(N * N, 0.0);
    std::vector<double> g(N);

    auto accumulate = [&](double beta, double weight, std::vector<double>& acc) {
        double j0 = 0, j1 = 0;
        besselJ0J1(beta, j0, j1);
        const double b2 = beta * beta;
        for (std::size_t m = 0; m < N; ++m) {
            const double d = b2 - alpha[m] * alpha[m];
            if (std::abs(d) < 1e-10 * (b2 + alpha[m] * alpha[m] + 1.0)) {
                g[m] = 0.5 * J0atAlpha[m];       // removable singularity: limit of β J1/(β²−α²)
            } else {
                g[m] = beta * j1 / d;
            }
        }
        const double wb = weight * beta;
        for (std::size_t m = 0; m < N; ++m) {
            const double wm = wb * g[m];
            for (std::size_t q = m; q < N; ++q) acc[m * N + q] += wm * g[q];
        }
    };

    // Real part: θ ∈ (0, π/2), β = κ sinθ. Nodes scale with the number of oscillations ≈ κ/π.
    {
        std::vector<double> x, w;
        const int nR = 40 + static_cast<int>(2.0 * kappa);
        gaussLegendre(nR, x, w);
        for (int i = 0; i < nR; ++i) {
            const double theta = 0.25 * kPi * (1.0 + x[static_cast<std::size_t>(i)]);
            const double beta = kappa * std::sin(theta);
            accumulate(beta, 0.25 * kPi * w[static_cast<std::size_t>(i)], IR);
        }
    }

    // Imaginary part: t ∈ (0, T), β = κ cosh t, β ∈ (κ, B). Composite 8-point Gauss, panels ≈ π/2 in β.
    const double B = std::max(kappa, alphaMax) + 60.0;
    if (B > kappa) {
        const double T = std::acosh(B / kappa);
        const int panels = static_cast<int>(std::ceil((B - kappa) / (0.5 * kPi))) + 2;
        std::vector<double> x, w;
        gaussLegendre(8, x, w);
        const double dt = T / panels;
        for (int p = 0; p < panels; ++p) {
            const double t0 = p * dt;
            for (int i = 0; i < 8; ++i) {
                const double t = t0 + 0.5 * dt * (1.0 + x[static_cast<std::size_t>(i)]);
                const double beta = kappa * std::cosh(t);
                // dβ/sqrt(β²−κ²) = dt, so the integrand is β g_m g_n in t.
                accumulate(beta, 0.5 * dt * w[static_cast<std::size_t>(i)], II);
            }
        }
        // Non-oscillating tail beyond B: ∫_B^∞ β² /(π D(β) sqrt(β²−κ²)) dβ, D = (β²−α_m²)(β²−α_n²),
        // with β = B/u: dβ = B du/u², 16-point Gauss on u ∈ (0,1].
        std::vector<double> xu, wu;
        gaussLegendre(16, xu, wu);
        for (int i = 0; i < 16; ++i) {
            const double u = 0.5 * (1.0 + xu[static_cast<std::size_t>(i)]);
            const double wu_i = 0.5 * wu[static_cast<std::size_t>(i)] * B / (u * u);
            const double beta = B / u;
            const double b2 = beta * beta;
            const double sq = std::sqrt(b2 - kappa * kappa);
            for (std::size_t m = 0; m < N; ++m) {
                const double dm = b2 - alpha[m] * alpha[m];
                for (std::size_t q = m; q < N; ++q) {
                    const double dq = b2 - alpha[q] * alpha[q];
                    II[m * N + q] += wu_i * b2 / (kPi * dm * dq * sq);
                }
            }
        }
    }

    for (std::size_t m = 0; m < N; ++m) {
        for (std::size_t q = m; q < N; ++q) {
            const cplx v = 2.0 * kappa * cplx{IR[m * N + q], II[m * N + q]};
            Z[m * N + q] = v;
            Z[q * N + m] = v;  // reciprocity: Ẑ is symmetric
        }
    }
}

} // namespace bw::waveguide::detail

namespace bw::waveguide {

void zorumskiImpedance(double ka, int n, std::vector<cplx>& Z) { detail::zorumskiMatrix(ka, n, Z); }

} // namespace bw::waveguide
