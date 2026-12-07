#pragma once
// Shared fixtures for the waveguide tests: configurations, frequency grids and structural modes built by hand
// (the structure module's ShellFE solve is not needed here). Geometry follows MODEL §3.1 and §4.1.
#include <cmath>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/waveguide/waveguide.hpp"

namespace wgtest {

using namespace bw;

inline FrequencyGrid makeGrid(int nfft) {
    FrequencyGrid g;
    g.sampleRate = 48000.0;
    g.nfft = nfft;
    return g;
}

// Meridian axial position of the radiating surface at radius r (MODEL §3.1): dust cap plane for r ≤ r_dc, cone
// z_cone(r) = −h_c·u^(1+κ) for r ∈ [r_dc, r_o], surround roll linear from (r_o, 0) to (r_s, h_sur).
inline double meridianZ(const ConeGeometry& g, double r) {
    const double span = g.outerRadius - g.neckRadius;
    auto cone = [&](double rr) {
        const double u = (g.outerRadius - rr) / span;
        return -g.depth * std::pow(u, 1.0 + g.flare);
    };
    if (r <= g.dustCapRadius) return cone(g.dustCapRadius) + g.dustCapHeight;
    if (r <= g.outerRadius) return cone(r);
    if (g.surroundWidth <= 0.0) return 0.0;
    return g.surroundHeight * (r - g.outerRadius) / g.surroundWidth;
}

// Structural modes for the front path: mode 0 is the rigid piston (normal displacement 1), modes j ≥ 1 are
// cos-family breakup shapes φ_j(r) = cos(jπr/r_s). Samples are annuli of equal radial width on the radiating
// surface; the normal of the meridian gives n_z, the projected area of each annulus is exact (MODEL §4.2:
// v_ax dA = v_⊥ dS), so Σ_i normalDisp·dS = π r_s² for the piston.
inline structure::StructuralModes syntheticModes(const CabinetConfig& c, int M, int nRadial) {
    const ConeGeometry& g = c.speaker.geometry;
    const double rs = g.outerRadius + g.surroundWidth;
    structure::StructuralModes m;
    for (int j = 0; j < M; ++j) {
        m.omega.push_back(kTwoPi * (j == 0 ? 60.0 : 300.0 * j));
        m.lossFactor.push_back(0.05);
        m.modalMass.push_back(0.02);
        m.neckDisp.push_back(j == 0 ? 1.0 : 0.0);
        m.volumeDisp.push_back(0.0);
    }
    m.normalDisp.assign(static_cast<std::size_t>(M), {});
    m.axialDisp.assign(static_cast<std::size_t>(M), {});
    for (int i = 0; i < nRadial; ++i) {
        const double r0 = rs * i / nRadial, r1 = rs * (i + 1) / nRadial;
        const double r = 0.5 * (r0 + r1);
        const double h = 1e-7;
        const double slope = (meridianZ(g, r + h) - meridianZ(g, r - h)) / (2.0 * h);
        const double nz = 1.0 / std::sqrt(1.0 + slope * slope);
        const double area = kPi * (r1 * r1 - r0 * r0);
        m.r.push_back(r);
        m.z.push_back(meridianZ(g, r));
        m.dS.push_back(area / nz);
        m.normalZ.push_back(nz);
        for (int j = 0; j < M; ++j) {
            const double phi = j == 0 ? 1.0 : std::cos(j * kPi * r / rs);
            m.normalDisp[static_cast<std::size_t>(j)].push_back(nz * phi);
            m.axialDisp[static_cast<std::size_t>(j)].push_back(phi);
        }
    }
    m.rimRadius = g.outerRadius;
    m.outerRadius = rs;
    m.dustCapApexZ = meridianZ(g, 0.0);
    m.neckZ = -g.depth;
    return m;
}

// Straight cylindrical duct of radius a and length L behind a flat rigid piston (MODEL §4.1 with depth 0, no
// surround width, no gasket, no edge profile). The piston is the cap at z = 0; the aperture is the cutout exit.
inline CabinetConfig cylinderConfig(double a, double L) {
    CabinetConfig c{};  // struct defaults: generic 12" geometry; presets are not linked in this build
    ConeGeometry& g = c.speaker.geometry;
    g.neckRadius = 0.5 * a;
    g.outerRadius = a;
    g.depth = 0.0;
    g.flare = 0.0;
    g.dustCapRadius = 0.5 * a;
    g.dustCapHeight = 0.0;
    g.surroundWidth = 0.0;
    g.surroundHeight = 1e-4;
    g.gasketThickness = 0.0;
    g.frameOpeningRadius = a;
    c.mounting.mounting = Mounting::RearLoaded;
    c.mounting.cutoutRadius = a;
    c.mounting.edgeProfile = EdgeProfile::Square;
    c.cabinet.baffleThickness = L;
    return c;
}

// Plane-wave (transmission-line) front load of the rigid piston in the cylinder of cylinderConfig(a, L): the
// solver's Zf = S²·Z_in, with the Kirchhoff-corrected plane mode (MODEL §4.2). The aperture is terminated by the
// Zorumski resistance of the plane mode and the flanged end correction 0.8216·a as reactance (Levine–Schwinger;
// the same constant as MODEL §4.4). The single-piston mass 8a/(3π) = 0.8488a would be the uniform-piston value
// without the modal coupling at the pipe end, which the converged multimodal solution includes.
inline cplx transmissionLineFrontLoad(double a, double L, double omega, const Air& air) {
    const double S = kPi * a * a;
    const double k = omega / air.c;
    const double deltaV = std::sqrt(2.0 * air.mu / (air.rho * omega));
    const double eps = deltaV * (1.0 + (air.gamma - 1.0) / std::sqrt(air.prandtl)) / (2.0 * a);
    const cplx k0 = k * cplx{1.0 + eps, -eps};  // k(1 + (1 − j)ε), MODEL §4.2 Kirchhoff plane-mode correction
    const cplx Zc = air.rho * omega / (k0 * S);
    std::vector<cplx> Zn;
    waveguide::zorumskiImpedance(k * a, 1, Zn);
    const cplx ZL = (air.rhoC() / S) * cplx{Zn[0].real(), constants::kFlangedPipeEndCorrection * k * a};
    const cplx t = std::tan(k0 * L);
    const cplx Zin = Zc * (ZL + kJ * Zc * t) / (Zc + kJ * ZL * t);
    return S * S * Zin;
}


// 12-inch-class driver (MODEL §3.1 geometry), rear- or front-loaded. The rear cutout radius equals the outer
// surround radius, so the rear aperture has no rigid annulus. `tb` is the baffle thickness, `hSur` the roll height.
inline CabinetConfig driver12(Mounting mounting, double tb, double hSur) {
    CabinetConfig c{};
    ConeGeometry& g = c.speaker.geometry;
    g.neckRadius = 0.02;
    g.outerRadius = 0.1;
    g.depth = 0.06;
    g.flare = 0.0;
    g.dustCapRadius = 0.03;
    g.dustCapHeight = 0.01;
    g.surroundWidth = 0.02;
    g.surroundHeight = hSur;
    g.gasketThickness = 0.0;
    g.frameOpeningRadius = 0.13;
    c.mounting.mounting = mounting;
    c.mounting.cutoutRadius = g.outerRadius + g.surroundWidth;
    c.mounting.edgeProfile = EdgeProfile::Square;
    c.cabinet.baffleThickness = tb;
    return c;
}

// Small deep-cone driver, rear-loaded, chosen by the MODEL §4.4 validity condition k·a_cut < 1 at the resonance
// (estimated f ≈ 1.1 kHz, ka ≈ 0.6). Radii in m: cone depth 30 mm; cutout 30 mm, narrower than the roll's outer
// radius 45 mm (rigid step at the baffle); gasket 4 mm above a 3 mm roll; baffle 20 mm.
inline CabinetConfig smallDeepRear() {
    CabinetConfig c{};
    ConeGeometry& g = c.speaker.geometry;
    g.neckRadius = 0.008;
    g.outerRadius = 0.04;
    g.depth = 0.03;
    g.flare = 0.0;
    g.dustCapRadius = 0.012;
    g.dustCapHeight = 0.003;
    g.surroundWidth = 0.005;
    g.surroundHeight = 0.003;
    g.gasketThickness = 0.004;
    g.frameOpeningRadius = 0.047;
    c.mounting.mounting = Mounting::RearLoaded;
    c.mounting.cutoutRadius = 0.03;
    c.mounting.edgeProfile = EdgeProfile::Square;
    c.cabinet.baffleThickness = 0.02;
    return c;
}

}  // namespace wgtest
