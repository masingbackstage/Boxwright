#pragma once
// Microphone (MODEL.md §10): placement, diaphragm averaging, first-order pattern, capsule response.
#include <vector>
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"

namespace bw::mic {

struct Pose {
    Vec3 position;     // capsule centre, cabinet frame (MODEL §0)
    Vec3 axis;         // unit vector the mic LOOKS along (toward the cabinet when tilt = 0: (0,0,−1))
};

// driverCentre: cone centre on the baffle front plane (z = 0). referencePlaneZ: cabinet-frame z of the
// chosen reference plane (dust-cap apex / aperture-rim plane / baffle front plane — the engine knows the
// mounting geometry and supplies it). Position = driverCentre + (offsetX, offsetY, referencePlaneZ + distance).
// Tilt: rotate the axis away from −z by tiltDeg. tiltAzimuthDeg = 0 tilts the FRONT of the mic toward the cone
// centre (i.e. axis gains a component along −(offset direction)); if the offset is zero, azimuth 0 means toward −x.
// The azimuth rotates that direction counter-clockwise about +z.
Pose computePose(const MicConfig& m, const Vec3& driverCentre, double referencePlaneZ);

struct QuadPoint { Vec3 position; double weight; };
// Diaphragm average (MODEL §10): a product rule on the disk of radius capsuleRadius in the plane perpendicular to the
// axis. radialNodes Gauss–Legendre nodes in ρ/a, each repeated over azimuthNodes equally spaced azimuths; the weights
// sum to 1. The rule is exact for every monomial x^i y^j with i + j ≤ min(2·radialNodes − 2, azimuthNodes − 1), so the
// disk moments of that degree are exact. capsuleRadius ≤ 0 (or NaN) → one point of weight 1 at the centre.
std::vector<QuadPoint> diaphragmQuadrature(const Pose& pose, double capsuleRadius, int radialNodes, int azimuthNodes);
// The same rule with the default orders (constants::kCapsuleRadialNodes, kCapsuleAzimuthNodes).
std::vector<QuadPoint> diaphragmQuadrature(const Pose& pose, double capsuleRadius);

// Capsule transducer response S_cap(f) (MODEL §10): HP2(lowCornerHz, Q=0.707) · peaking resonance at
// resonanceHz with resonanceQ and resonanceGainDb (RBJ peaking-EQ analog prototype) · LP2(highCornerHz, Q=0.707).
// This is the microphone's own response, independent of the cabinet. Returns complex gain at f (Hz).
cplx capsuleResponse(const MicModel& m, double f);

// Pattern combination (MODEL §10): α p + (1 − α) g.
inline cplx combine(const MicModel& m, cplx p, cplx g) { return m.pattern * p + (1.0 - m.pattern) * g; }

} // namespace bw::mic
