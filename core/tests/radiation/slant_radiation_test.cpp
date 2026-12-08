// Slanted box at θ = 30°: reciprocity and passivity of the rear impedance and of the front mutual impedance (MODEL §5.6.6(c),
// §16 row 29), and the junction wedge against the GTD (Keller) coefficient (MODEL §8.4, §16 row 30). Tolerances are those of
// §16, stated before the run.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace {

using bw::cplx;

bw::CabinetConfig layoutConfig(bw::Layout layout, double slantDeg) {
    bw::CabinetConfig c = bw::presets::defaultConfig();
    const bw::ExternalSize s = bw::defaultCabinetSize(layout);
    c.cabinet.layout = layout;
    c.cabinet.width = s.width;
    c.cabinet.height = s.height;
    c.cabinet.depth = s.depth;
    c.cabinet.drivers.clear();
    c.cabinet.slantAngleDeg = slantDeg;
    bw::applyLayout(c);
    return c;
}

// Eigenvalues (ascending) of a real symmetric n×n matrix (row-major) by cyclic Jacobi rotations. n is 2 or 8 here.
std::vector<double> symmetricEigenvalues(std::vector<double> a, std::size_t n) {
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0, diag = 0.0;
        for (std::size_t p = 0; p < n; ++p) {
            diag += a[p * n + p] * a[p * n + p];
            for (std::size_t q = p + 1; q < n; ++q) off += a[p * n + q] * a[p * n + q];
        }
        if (off <= 1e-28 * (diag + 1e-300)) break;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double apq = a[p * n + q];
                if (apq == 0.0) continue;
                const double theta = 0.5 * (a[q * n + q] - a[p * n + p]) / apq;
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < n; ++k) {  // A ← A J (columns p, q)
                    const double akp = a[k * n + p], akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {  // A ← Jᵀ A (rows p, q)
                    const double apk = a[p * n + k], aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
            }
        }
    }
    std::vector<double> ev(n);
    for (std::size_t i = 0; i < n; ++i) ev[i] = a[i * n + i];
    std::sort(ev.begin(), ev.end());
    return ev;
}

struct V3 {
    double x = 0.0, y = 0.0, z = 0.0;
};
V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V3 operator*(double s, V3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double norm(V3 a) { return std::sqrt(dot(a, a)); }

// Driver frames of the slanted box (MODEL §5.6.1, §5.6.6(a)): the lower drivers on z = 0 with n̂ = ẑ, the upper drivers on the
// tilted plane through the hinge y = H/2 with n̂ = (0, sinθ, cosθ). The aperture centre is on the baffle surface.
struct Frame {
    V3 C;  // aperture centre
    V3 n;  // outward axis
};
std::vector<Frame> slantFrames(const bw::CabinetConfig& c, double thetaRad) {
    std::vector<Frame> out;
    const double H = c.cabinet.height;
    for (const bw::DriverPlacement& d : c.cabinet.drivers) {
        if (d.y >= 0.5 * H) {
            out.push_back({V3{d.x, d.y, -(d.y - 0.5 * H) * std::tan(thetaRad)},
                           V3{0.0, std::sin(thetaRad), std::cos(thetaRad)}});
        } else {
            out.push_back({V3{d.x, d.y, 0.0}, V3{0.0, 0.0, 1.0}});
        }
    }
    return out;
}

// Front mutual impedance of the ordered pair (p, q): the cosines are taken from this pair's own direction û_p = d̂_pq
// (c_p = n̂_p·û_p, c_q = n̂_q·(−û_p)), as in MODEL §5.6.6(c).
cplx ordered(const Frame& p, const Frame& q, double ap, double aq, double k, const bw::Air& air) {
    const V3 sep = q.C - p.C;
    const double d = norm(sep);
    const V3 u = (1.0 / d) * sep;
    return bw::radiation::crossPlaneMutualImpedance(k, ap, aq, dot(p.n, u), dot(q.n, -1.0 * u), d, air);
}

// GTD (Keller) Neumann coefficient of a wedge with exterior angle θ_W = nπ, for incidence angle φ' and observation angle φ
// measured from one face, in the e^{+jωt} convention with outgoing e^{−jkR} (the convention of MODEL §8.4):
//   D_N = e^{−jπ/4} sin(π/n) / (n√(2πk)) · [1/(cos(π/n) − cos((φ−φ')/n)) + 1/(cos(π/n) − cos((φ+φ')/n))].
cplx kellerNeumann(double n, double k, double phi, double phiPrime) {
    const double u = std::numbers::pi / n;
    const double den1 = std::cos(u) - std::cos((phi - phiPrime) / n);
    const double den2 = std::cos(u) - std::cos((phi + phiPrime) / n);
    const cplx pref = std::exp(cplx(0.0, -0.25 * std::numbers::pi)) * std::sin(u) / (n * std::sqrt(2.0 * std::numbers::pi * k));
    return pref * (1.0 / den1 + 1.0 / den2);
}

} // namespace

TEST_CASE("symmetric eigenvalues: the Jacobi helper reproduces a known 2x2 and 8x8 spectrum", "[slant][radiation]") {
    const std::vector<double> ev2 = symmetricEigenvalues({2.0, 1.0, 1.0, 2.0}, 2);
    REQUIRE_THAT(ev2[0], Catch::Matchers::WithinAbs(1.0, 1e-12));
    REQUIRE_THAT(ev2[1], Catch::Matchers::WithinAbs(3.0, 1e-12));
    // Tridiagonal (2, −1) matrix of size 8: eigenvalues 2 − 2cos(jπ/9), j = 1…8.
    std::vector<double> t(64, 0.0);
    for (std::size_t i = 0; i < 8; ++i) {
        t[i * 8 + i] = 2.0;
        if (i + 1 < 8) t[i * 8 + i + 1] = t[(i + 1) * 8 + i] = -1.0;
    }
    const std::vector<double> ev8 = symmetricEigenvalues(t, 8);
    for (std::size_t j = 1; j <= 8; ++j) {
        const double exact = 2.0 - 2.0 * std::cos(static_cast<double>(j) * std::numbers::pi / 9.0);
        REQUIRE_THAT(ev8[j - 1], Catch::Matchers::WithinAbs(exact, 1e-12));
    }
}

// MODEL §16 row 29. The rear impedance of the four drivers at θ = 30°, 1 Hz to f_s√2 on 1001 log-spaced points, is reciprocal
// (max|Z_ij − Z_ji| / max|Z| ≤ 1e-9, the maxima over all points and pairs) and passive (the smallest eigenvalue of the
// Hermitian part is ≥ −1e-9 · tr at each point). The front mutual impedances of every ordered pair of apertures on the
// tilted plane are reciprocal to 1e-12 relative. The Hermitian eigenvalues come from the real 2N×2N embedding of H = A + iB.
TEST_CASE("test 29: slanted box at theta = 30 degrees: rear impedance reciprocal and passive, front mutual reciprocal",
          "[slant][validation][test29][radiation]") {
    const bw::Air air;
    constexpr double thetaDeg = 30.0;
    const double theta = thetaDeg * std::numbers::pi / 180.0;
    const bw::CabinetConfig c = layoutConfig(bw::Layout::L4x12Slant, thetaDeg);
    const bw::cavity::CavityModel model(c, air, bw::cavity::CavityOptions{});
    const std::size_t N = static_cast<std::size_t>(model.numDrivers());
    REQUIRE(N == 4);
    const double fTop = model.switchFrequency() * std::numbers::sqrt2;
    constexpr std::size_t kPoints = 1001;

    double maxAsym = 0.0, maxZ = 0.0;
    double worstPassivity = std::numeric_limits<double>::infinity();  // min over points of λ_min(H)/tr(H)
    std::vector<cplx> Z;
    for (std::size_t p = 0; p < kPoints; ++p) {
        const double f = std::pow(fTop, static_cast<double>(p) / static_cast<double>(kPoints - 1));  // 1 Hz to fTop
        model.rearImpedance(2.0 * std::numbers::pi * f, Z);
        REQUIRE(Z.size() == N * N);
        double tr = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            tr += Z[i * N + i].real();
            for (std::size_t j = 0; j < N; ++j) {
                maxAsym = std::max(maxAsym, std::abs(Z[i * N + j] - Z[j * N + i]));
                maxZ = std::max(maxZ, std::abs(Z[i * N + j]));
            }
        }
        // H = (Z + Zᴴ)/2 = A + iB with A symmetric and B antisymmetric; the real embedding [[A, −B], [B, A]] has the
        // eigenvalues of H, each twice.
        std::vector<double> emb(4 * N * N, 0.0);
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = 0; j < N; ++j) {
                const cplx h = 0.5 * (Z[i * N + j] + std::conj(Z[j * N + i]));
                const double A = h.real(), B = h.imag();
                emb[i * 2 * N + j] = A;
                emb[i * 2 * N + (j + N)] = -B;
                emb[(i + N) * 2 * N + j] = B;
                emb[(i + N) * 2 * N + (j + N)] = A;
            }
        }
        const std::vector<double> ev = symmetricEigenvalues(emb, 2 * N);
        worstPassivity = std::min(worstPassivity, ev.front() / tr);
    }
    std::printf("[test29] rear: max|Z_ij - Z_ji| / max|Z| = %.3e (bound 1e-9); min lambda_min(H)/tr(H) = %.3e (bound -1e-9)\n",
                maxAsym / maxZ, worstPassivity);
    CHECK(maxAsym <= 1e-9 * maxZ);
    CHECK(worstPassivity >= -1e-9);

    // Front mutual impedance on the tilted plane (MODEL §5.6.6(c)), a = √(S_d/π) of the speaker, every ordered pair.
    const std::vector<Frame> frames = slantFrames(c, theta);
    REQUIRE(frames.size() == N);
    const double aDrv = std::sqrt(c.speaker.Sd / std::numbers::pi);
    double worstFront = 0.0;
    const std::size_t pairs = N * (N - 1) / 2;
    for (std::size_t p = 0; p < kPoints; ++p) {
        const double f = std::pow(fTop, static_cast<double>(p) / static_cast<double>(kPoints - 1));
        const double k = 2.0 * std::numbers::pi * f / air.c;
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = 0; j < N; ++j) {
                if (i == j) continue;
                const cplx zij = ordered(frames[i], frames[j], aDrv, aDrv, k, air);
                const cplx zji = ordered(frames[j], frames[i], aDrv, aDrv, k, air);
                const double scale = std::abs(zij);
                if (scale > 0.0) worstFront = std::max(worstFront, std::abs(zij - zji) / scale);
            }
        }
    }
    std::printf("[test29] front: %zu unordered pairs at %zu frequencies, worst |Z_ij - Z_ji| / |Z_ij| = %.3e (bound 1e-12)\n",
                pairs, kPoints, worstFront);
    CHECK(worstFront <= 1e-12);
}

// MODEL §16 row 30(a). At θ = 0 the hinge is a flat baffle, ν = π/θ_W = 1, and its BTM coefficient vanishes identically: the
// four terms of β cancel in pairs. Checked on a 36 × 36 grid of source and observer angles over (0, π), at three η > 0.
TEST_CASE("test 30a: junction wedge at theta = 0: the BTM coefficient vanishes on a 36 x 36 grid",
          "[slant][validation][test30][radiation]") {
    double worst = 0.0;
    for (const double eta : {0.1, 1.0, 3.0}) {
        for (int i = 0; i < 36; ++i) {
            for (int j = 0; j < 36; ++j) {
                const double thetaS = (i + 0.5) * std::numbers::pi / 36.0;
                const double thetaR = (j + 0.5) * std::numbers::pi / 36.0;
                worst = std::max(worst, std::abs(bw::radiation::btmCoefficient(1.0, thetaS, thetaR, eta)));
            }
        }
    }
    std::printf("[test30a] max |beta| over the 36 x 36 grid at eta = 0.1, 1, 3: %.3e (bound 1e-12)\n", worst);
    CHECK(worst <= 1e-12);
}

// MODEL §16 row 30(b). Normalisation, derived here (MODEL §8.4). The edge integral of §8.4 with the source and observer at
// distances r_S, r_R from the edge, z_S = z_R = 0, is
//   p_d(ω) = −(ν/(4π)) ∫ e^{−jk(m+l)} β(η(z)) / (m l) dz,   m = √(r_S² + z²), l = √(r_R² + z²).
// Far field: the phase is stationary at z = 0, where η = 0 and m + l ≈ r_S + r_R + z²A/2 with A = (r_S + r_R)/(r_S r_R). Then
// ∫ e^{−jkAz²/2} dz = √(2π/(kA)) e^{−jπ/4}, and
//   p_d ≈ D_BTM e^{−jk(r_S+r_R)} / √(r_S r_R (r_S + r_R)),   D_BTM = −ν β(0) e^{−jπ/4} / (2√(2πk)).
// For the wedge of exterior angle θ_W = nπ, ν = 1/n, the four cotangent terms of β(0) combine with the identity
// sin u/(cos u − cos v) = ½[cot((v−u)/2) − cot((v+u)/2)] into β(0) = −2 sin(π/n)[1/(cos(π/n) − cos((φ−φ')/n)) +
// 1/(cos(π/n) − cos((φ+φ')/n))], which gives D_BTM = D_N, the Keller Neumann coefficient above. So the §8.4 prefactor −ν/(4π)
// fixes the normalisation of the far-field coefficient. The sign is the one this derivation gives in the e^{+jωt} convention.
// Checked at θ = 30° (θ_W = π + θ, n = θ_W/π) at 60 observer angles, with the source at 0.4 θ_W. Observer angles within
// 0.05 of a shadow boundary (a zero of either bracket term) are skipped; the 60 are taken evenly from the rest.
TEST_CASE("test 30b: junction wedge at theta = 30 degrees: far-field BTM coefficient against the Keller coefficient",
          "[slant][validation][test30][radiation]") {
    const bw::Air air;
    const double theta = 30.0 * std::numbers::pi / 180.0;
    const double thetaW = std::numbers::pi + theta;  // exterior angle of the hinge (MODEL §8.4 table)
    const double n = thetaW / std::numbers::pi;
    const double nu = std::numbers::pi / thetaW;
    const double k = 2.0 * std::numbers::pi * 1000.0 / air.c;  // 1 kHz
    const double thetaS = 0.4 * thetaW;

    std::vector<double> kept;
    for (std::size_t j = 0; j < 2000; ++j) {
        const double thetaR = thetaW * (static_cast<double>(j) + 0.5) / 2000.0;
        const double den1 = std::cos(std::numbers::pi / n) - std::cos((thetaS - thetaR) / n);
        const double den2 = std::cos(std::numbers::pi / n) - std::cos((thetaS + thetaR) / n);
        if (std::abs(den1) >= 0.05 && std::abs(den2) >= 0.05) kept.push_back(thetaR);
    }
    REQUIRE(kept.size() >= 60);

    const cplx phase = std::exp(cplx(0.0, -0.25 * std::numbers::pi));
    double worst = 0.0;
    for (std::size_t i = 0; i < 60; ++i) {
        const double thetaR = kept[i * kept.size() / 60];
        const double beta0 = bw::radiation::btmCoefficient(nu, thetaS, thetaR, 0.0);
        const cplx dBtm = -nu * beta0 * phase / (2.0 * std::sqrt(2.0 * std::numbers::pi * k));
        const cplx dKeller = kellerNeumann(n, k, thetaR, thetaS);
        const double rel = std::abs(dBtm - dKeller) / std::abs(dKeller);
        worst = std::max(worst, rel);
        if (i % 10 == 0) {
            std::printf("[test30b] theta_R %.4f rad: |D_BTM| %.6e, |D_N| %.6e, rel diff %.3e\n", thetaR, std::abs(dBtm),
                        std::abs(dKeller), rel);
        }
    }
    std::printf("[test30b] worst relative difference over 60 observer angles: %.3e (bound 1e-2)\n", worst);
    CHECK(worst <= 1e-2);
}
