// Microphone model (MODEL.md §10): placement relative to the cone, diaphragm averaging over a product rule on the disk
// (Gauss–Legendre in the radius, uniform in the azimuth), and the capsule transducer response. The first-order
// combination alpha*p + (1-alpha)*g is inline in mic.hpp; the gradient g itself is produced by the radiation module
// (MODEL §8.2).
#include "boxwright/mic/mic.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include "boxwright/physics/constants.hpp"

namespace bw::mic {

namespace {

constexpr double kDegToRad = std::numbers::pi / 180.0;

// Gauss–Legendre nodes s_i in (0, 1), ascending, with weights w_i summing to 1 (MODEL §10). Newton iteration on P_n from
// the Tricomi starting guess; the iteration is run to the last bits so the nodes do not depend on the call history.
// Module-local: the other modules keep their own copies internal.
void gaussLegendre01(int n, std::vector<double>& s, std::vector<double>& w) {
    const std::size_t N = static_cast<std::size_t>(n);
    s.assign(N, 0.0);
    w.assign(N, 0.0);
    for (int i = 0; i < n; ++i) {
        double x = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5));  // i-th largest root of P_n
        double dp = 1.0;
        for (int it = 0; it < 100; ++it) {
            double p0 = 1.0, p1 = x;  // P_0, P_1
            for (int k = 2; k <= n; ++k) {
                const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            // p1 = P_n(x), p0 = P_{n-1}(x): P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1).
            dp = n * (x * p1 - p0) / (x * x - 1.0);
            const double dx = p1 / dp;
            x -= dx;
            if (std::abs(dx) <= 1e-15) break;
        }
        // [-1, 1] weight 2 / ((1 - x^2) P_n'^2), halved for [0, 1]; node s = (1 + x) / 2. Index n-1-i ascends in s.
        const std::size_t idx = static_cast<std::size_t>(n - 1 - i);
        s[idx] = 0.5 * (1.0 + x);
        w[idx] = 1.0 / ((1.0 - x * x) * dp * dp);
    }
}

// Q = 1/sqrt(2) for the HP2 and LP2 sections (MODEL §10): the maximally flat (Butterworth) alignment, so each
// corner sits exactly at -3 dB. It is a filter-design choice, not a physical constant, so it stays local.
constexpr double kButterworthQ = 1.0 / std::numbers::sqrt2;

// Orthonormal in-plane basis (e1, e2) for the unit normal n. The helper vector is the coordinate axis least
// aligned with n. Then |h.n| <= 1/sqrt(3), so the Gram-Schmidt step |h - (h.n)n| >= sqrt(2/3) never degenerates.
// Ties resolve to the lowest index, which keeps the quadrature point order deterministic.
void diskBasis(const Vec3& n, Vec3& e1, Vec3& e2) {
    const double ax = std::abs(n.x), ay = std::abs(n.y), az = std::abs(n.z);
    Vec3 h;
    if (ax <= ay && ax <= az) h.x = 1.0;
    else if (ay <= az)        h.y = 1.0;
    else                      h.z = 1.0;
    e1 = (h - n * h.dot(n)).normalized();
    e2 = n.cross(e1);
}

} // namespace

Pose computePose(const MicConfig& m, const Vec3& driverCentre, double referencePlaneZ) {
    Pose pose;
    // MODEL §10: x/y offset from the cone centre in the baffle plane; distance measured along the baffle normal
    // from the chosen reference plane (dust-cap apex, cone rim or baffle front; the engine supplies its z).
    pose.position = {driverCentre.x + m.offsetX, driverCentre.y + m.offsetY,
                     driverCentre.z + referencePlaneZ + m.distance};

    // Horizontal direction the mic leans toward at azimuth 0: from the mic toward the cone centre, so its front
    // faces the cone (MODEL §10, "tilted toward cone centre"). With no offset there is no such direction, and the
    // header fixes it to -x.
    Vec3 toCentre{-1.0, 0.0, 0.0};
    const double offsetLen = std::hypot(m.offsetX, m.offsetY);
    if (offsetLen > 0.0) toCentre = {-m.offsetX / offsetLen, -m.offsetY / offsetLen, 0.0};

    // Azimuth turns that direction counter-clockwise about +z (right-handed rotation R_z(phi)).
    const double phi = m.tiltAzimuthDeg * kDegToRad;
    const double cp = std::cos(phi), sp = std::sin(phi);
    const Vec3 lean{toCentre.x * cp - toCentre.y * sp, toCentre.x * sp + toCentre.y * cp, 0.0};

    // Tilt: swing the look direction away from -z by theta toward `lean`. Unit length by construction,
    // since sin^2 + cos^2 = 1 and `lean` is a unit horizontal vector.
    const double theta = m.tiltDeg * kDegToRad;
    pose.axis = {std::sin(theta) * lean.x, std::sin(theta) * lean.y, -std::cos(theta)};
    return pose;
}

std::vector<QuadPoint> diaphragmQuadrature(const Pose& pose, double capsuleRadius, int radialNodes, int azimuthNodes) {
    // No diaphragm (or a non-positive radius, NaN included): the field at the capsule centre alone.
    if (!(capsuleRadius > 0.0)) return {QuadPoint{pose.position, 1.0}};
    const int nr = std::max(1, radialNodes);
    const int nphi = std::max(1, azimuthNodes);

    Vec3 e1, e2;
    diskBasis(pose.axis.normalized(), e1, e2);

    // Product rule (MODEL §10). The disk average is (1/(pi a^2)) ∫∫ f dA = 2 ∫_0^1 s F(s) ds, with F(s) the azimuthal
    // mean of f at radius s·a. Gauss–Legendre in s integrates the smooth F with the measure 2s (weights 2 s_i w_i, which
    // sum to 1 on [0, 1]); the uniform azimuths share each radial weight equally. The exactness degree is in mic.hpp.
    std::vector<double> s, w;
    gaussLegendre01(nr, s, w);
    std::vector<QuadPoint> points;
    points.reserve(static_cast<std::size_t>(nr) * static_cast<std::size_t>(nphi));
    for (int i = 0; i < nr; ++i) {
        const std::size_t si = static_cast<std::size_t>(i);
        const double rho = capsuleRadius * s[si];
        const double weight = 2.0 * s[si] * w[si] / static_cast<double>(nphi);
        for (int l = 0; l < nphi; ++l) {
            const double phi = 2.0 * std::numbers::pi * static_cast<double>(l) / static_cast<double>(nphi);
            const Vec3 offset = e1 * (rho * std::cos(phi)) + e2 * (rho * std::sin(phi));
            points.push_back({pose.position + offset, weight});
        }
    }
    return points;
}

std::vector<QuadPoint> diaphragmQuadrature(const Pose& pose, double capsuleRadius) {
    return diaphragmQuadrature(pose, capsuleRadius, constants::kCapsuleRadialNodes, constants::kCapsuleAzimuthNodes);
}

cplx capsuleResponse(const MicModel& m, double f) {
    // The capsule has no DC response, so S(0) = 0 whether or not the LF section is enabled (the header's rule).
    if (f == 0.0) return {0.0, 0.0};

    // Analytic prototypes evaluated at s = j*omega with the e^{+j omega t} convention (MODEL §0).
    const double omega = kTwoPi * f;
    const cplx s{0.0, omega};
    const cplx s2 = s * s;
    cplx response{1.0, 0.0};

    // LF corner of the gradient path: 2nd-order high-pass, Q = 1/sqrt(2) (MODEL §10).
    if (m.lowCornerHz > 0.0) {
        const double w0 = kTwoPi * m.lowCornerHz;
        response *= s2 / (s2 + (w0 / kButterworthQ) * s + w0 * w0);
    }

    // Diaphragm resonance: RBJ analog peaking-EQ prototype, s = j*omega (MODEL §10). It is unity at DC and at HF,
    // and at f_d it equals A^2 = 10^(gainDb/20) exactly. A 0 dB gain or a non-positive frequency or Q leaves it out.
    if (m.resonanceHz > 0.0 && m.resonanceQ > 0.0 && m.resonanceGainDb != 0.0) {
        const double A = std::pow(10.0, m.resonanceGainDb / 40.0);
        const double w0 = kTwoPi * m.resonanceHz;
        response *= (s2 + (A * w0 / m.resonanceQ) * s + w0 * w0) /
                    (s2 + (w0 / (A * m.resonanceQ)) * s + w0 * w0);
    }

    // Upper rolloff: 2nd-order low-pass, Q = 1/sqrt(2) (MODEL §10). Unity at DC.
    if (m.highCornerHz > 0.0) {
        const double w0 = kTwoPi * m.highCornerHz;
        response *= (w0 * w0) / (s2 + (w0 / kButterworthQ) * s + w0 * w0);
    }
    return response;
}

} // namespace bw::mic
