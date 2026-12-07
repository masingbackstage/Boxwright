// Microphone model (MODEL.md §10): placement relative to the cone, diaphragm averaging over a 7-point disk
// rule, and the capsule transducer response. The first-order combination alpha*p + (1-alpha)*g is inline in
// mic.hpp; the gradient g itself is produced by the radiation module (MODEL §8.2).
#include "boxwright/mic/mic.hpp"

#include <cmath>
#include <numbers>

namespace bw::mic {

namespace {

constexpr double kDegToRad = std::numbers::pi / 180.0;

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

std::vector<QuadPoint> diaphragmQuadrature(const Pose& pose, double capsuleRadius) {
    // No diaphragm (or a non-positive radius, NaN included): the field at the capsule centre alone.
    if (!(capsuleRadius > 0.0)) return {QuadPoint{pose.position, 1.0}};

    Vec3 e1, e2;
    diskBasis(pose.axis.normalized(), e1, e2);

    // 7-point disk rule (Abramowitz & Stegun 25.4.61, MODEL §10): the centre with weight 1/4, and six points on the
    // circle of radius sqrt(2/3)·a at 60° spacing with weight 1/8 each; the weights sum to 1. Exactness for degree
    // <= 5: the ring sums of e^{i m phi} vanish for m = 1..5 (the six points are 60° apart), so only the radial
    // moments survive, and those match the disk through degree 4 (<rho^2> = a^2/2, <rho^4> = a^4/3).
    const double ringRadius = std::sqrt(2.0 / 3.0) * capsuleRadius;
    std::vector<QuadPoint> points;
    points.reserve(7);
    points.push_back({pose.position, 0.25});
    for (int k = 0; k < 6; ++k) {
        const double phi = static_cast<double>(k) * (std::numbers::pi / 3.0);
        const Vec3 offset = e1 * (ringRadius * std::cos(phi)) + e2 * (ringRadius * std::sin(phi));
        points.push_back({pose.position + offset, 0.125});
    }
    return points;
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
