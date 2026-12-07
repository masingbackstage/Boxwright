// Stair-case geometry of the front path (MODEL §4.1) and radiator samples for the junction builder.
//
// Local frame (structure.hpp): z = 0 at the cone rim plane, +z toward the listener. The cone wall radius is
// the inverse of z_cone(r) = −h_c u^(1+κ), u = (r_o−r)/(r_o−r_vc) (MODEL §3.1); the surround roll rises
// linearly from (r_o, 0) to (r_s, h_sur). Geometry is recomputed here from ConeGeometry rather than read from
// StructuralModes, because the derived fields of StructuralModes (dustCapApexZ, outerRadius) are not
// guaranteed to be filled by every producer (tests construct them by hand).
#include "impl.hpp"

#include <algorithm>
#include <cmath>

namespace bw::waveguide {

namespace {

// z_cone(r) for r ∈ [r_vc, r_o] (MODEL §3.1; same formula as structure::coneSurfaceZ, kept private).
double coneZ(const ConeGeometry& g, double r) {
    const double span = g.outerRadius - g.neckRadius;
    if (span <= 0.0) return 0.0;
    const double u = std::clamp((g.outerRadius - r) / span, 0.0, 1.0);
    return -g.depth * std::pow(u, 1.0 + g.flare);
}

// Inverse of coneZ: wall radius of the recess at axial station z ∈ [−h_c, 0] (MODEL §4.1 "radius growing").
double coneRadius(const ConeGeometry& g, double z) {
    if (g.depth <= 0.0) return g.outerRadius;
    const double zc = std::clamp(z, -g.depth, 0.0);
    const double u = std::pow(-zc / g.depth, 1.0 / (1.0 + g.flare));
    return g.outerRadius - (g.outerRadius - g.neckRadius) * u;
}

// Radiator wall (cone recess, then the surround roll): radius at axial station z ∈ [flatZ, h_sur].
double radiatorRadius(const ConeGeometry& g, double z) {
    if (z <= 0.0) return coneRadius(g, z);
    if (g.surroundHeight <= 0.0) return g.outerRadius;
    const double s = std::min(z, g.surroundHeight) / g.surroundHeight;
    return g.outerRadius + g.surroundWidth * s;
}

// Cutout duct wall with the edge profile at the front of the baffle (MODEL §4.1). The flare occupies the last
// `flare` metres before the baffle front plane z_b and widens the duct from a_cut to a_cut + flare:
// chamfer = straight 45° cone; roundover = quarter circle tangent to the duct wall and to the baffle face.
double cutoutRadius(const MountingConfig& m, double zb, double flare, double z) {
    if (flare <= 0.0) return m.cutoutRadius;
    const double u = std::clamp(z - (zb - flare), 0.0, flare);
    if (m.edgeProfile == EdgeProfile::Chamfer) return m.cutoutRadius + u;
    return m.cutoutRadius + flare - std::sqrt(std::max(0.0, flare * flare - u * u));
}

}  // namespace

double capApexZ(const ConeGeometry& g) { return coneZ(g, g.dustCapRadius) + g.dustCapHeight; }

double radiatorRadiusAt(const ConeGeometry& g, double z) { return radiatorRadius(g, z); }

Mounting mountingOf(const CabinetConfig& c, int driverIndex) {
    const auto& drivers = c.cabinet.drivers;
    if (driverIndex >= 0 && static_cast<std::size_t>(driverIndex) < drivers.size() &&
        drivers[static_cast<std::size_t>(driverIndex)].mountingOverride) {
        return *drivers[static_cast<std::size_t>(driverIndex)].mountingOverride;
    }
    return c.mounting.mounting;
}

// Sections, back (cap) → front (aperture). Let h = h_sur, z_b = baffle front plane, t_g = gasket thickness.
//  * radiator bands over [flatZ, h]: sectionCount − 1 − (gasket) equal-height bands, radius at each band's
//    mid-height. The count does not depend on the cutout. A cutout budget taken out of N_s would change the
//    cone's stair-case resolution whenever t_b crosses h (23 vs 27 cone bands move the front response by ~0.8 dB at 12 kHz),
//    so MODEL §16 test 8a would measure discretization instead of the duct;
//  * rear-loaded only: gasket gap over [h, t_g] at the frame opening radius, if t_g > h;
//  * rear-loaded only: kCutoutBands extra bands over [max(h, t_g), z_b] (edge flare inside the last `edgeSize`);
//  * one zero-length section at the aperture plane z_ap = max(z_b, h) with the aperture radius. It carries
//    the rigid annulus between the last wall and the aperture (rear-loaded aperture a_cut+flare ≥ r_s).
// Approximations (documented in the report): with t_g < h the surround roll lies above the gasket, which
// cannot be represented by disk modes; the cutout then starts at z = h (rigid step at the roll top).
Wall buildWall(const CabinetConfig& c, Mounting mounting, int sectionCount) {
    const ConeGeometry& g = c.speaker.geometry;
    const bool rear = mounting == Mounting::RearLoaded;
    const double hSur = g.surroundHeight;
    const double rS = g.outerRadius + g.surroundWidth;
    const double flatZ = capApexZ(g);  // apex of the flattened dust cap (back of the front cavity)
    const double tg = rear ? g.gasketThickness : 0.0;
    const double zb = rear ? tg + c.cabinet.baffleThickness : -tg;   // baffle front plane (MODEL §4.1)
    const double flare = (rear && c.mounting.edgeProfile != EdgeProfile::Square) ? c.mounting.edgeSize : 0.0;
    const bool gasket = rear && tg > hSur;
    const double zStart = rear ? std::max(hSur, tg) : hSur;
    const bool cutout = rear && zb > zStart;
    constexpr int kCutoutBands = 4;  // square edge: uniform radius, so the band count does not change the solution (MODEL §4.1)
    const int nCut = cutout ? kCutoutBands : 0;
    const int nRad = std::max(4, sectionCount - 1 - (gasket ? 1 : 0));  // independent of the cutout (see above)

    Wall w;
    w.flatZ = flatZ;
    w.radiatorTopZ = hSur;
    w.baffleFrontZ = zb;
    w.apertureZ = rear ? std::max(zb, hSur) : hSur;
    w.apertureR = rear ? c.mounting.cutoutRadius + flare : rS;

    const double dz = std::max(hSur - flatZ, 1e-9) / nRad;
    for (int p = 0; p < nRad; ++p) {
        Section s;
        s.z0 = flatZ + p * dz;
        s.z1 = s.z0 + dz;
        s.R = radiatorRadius(g, 0.5 * (s.z0 + s.z1));
        w.sections.push_back(s);
    }
    if (gasket) {
        w.sections.push_back(Section{g.frameOpeningRadius, hSur, tg});
    }
    if (cutout) {
        const double dc = (zb - zStart) / nCut;
        for (int p = 0; p < nCut; ++p) {
            Section s;
            s.z0 = zStart + p * dc;
            s.z1 = s.z0 + dc;
            s.R = cutoutRadius(c.mounting, zb, flare, 0.5 * (s.z0 + s.z1));
            w.sections.push_back(s);
        }
    }
    w.sections.push_back(Section{w.apertureR, w.apertureZ, w.apertureZ});
    return w;
}

FrontPathGeometry frontPathGeometry(const CabinetConfig& c, int driverIndex) {
    const WaveguideOptions defaults;
    const Mounting mounting = mountingOf(c, driverIndex);
    const Wall w = buildWall(c, mounting, defaults.sections);
    FrontPathGeometry out;
    out.mounting = mounting;
    out.apertureZ = w.apertureZ;
    out.apertureRadius = w.apertureR;
    out.baffleFrontZ = w.baffleFrontZ;
    for (const Section& s : w.sections) {
        out.sectionZ0.push_back(s.z0);
        out.sectionZ1.push_back(s.z1);
        out.sectionRadius.push_back(s.R);
    }
    return out;
}

// Radiator samples in the duct's local frame. Q[j] = normalDisp_j(i)·dS_i is the volume rate per unit modal
// velocity of structural mode j (MODEL §4.2: v_ax dA = v_⊥ dS). Missing mode rows are treated as zero.
std::vector<RadiatorSample> makeSamples(const structure::StructuralModes& modes) {
    const std::size_t M = modes.omega.size();
    const std::size_t N = modes.r.size();
    std::vector<RadiatorSample> out(N);
    for (std::size_t i = 0; i < N; ++i) {
        RadiatorSample& s = out[i];
        s.r = modes.r[i];
        s.z = i < modes.z.size() ? modes.z[i] : 0.0;
        s.Q.assign(M, 0.0);
        const double dS = i < modes.dS.size() ? modes.dS[i] : 0.0;
        for (std::size_t j = 0; j < M && j < modes.normalDisp.size(); ++j) {
            const auto& row = modes.normalDisp[j];
            if (i < row.size()) s.Q[j] = row[i] * dS;
        }
    }
    return out;
}

}  // namespace bw::waveguide
