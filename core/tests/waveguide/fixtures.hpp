#pragma once
// Shared fixtures for the waveguide tests: configurations, frequency grids and structural modes built by hand
// (the structure module's ShellFE solve is not needed here). Geometry follows MODEL §3.1 and §4.1.
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstddef>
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

// Plane-wave transmission line of the rigid piston at the end of the straight tube of cylinderConfig(a, L): the
// solver's Zf = S²·Z_in with the Kirchhoff-corrected plane mode (MODEL §4.2). The aperture termination is the modal
// impedance zNorm, normalised by ρc/S exactly as the solver's aperture matrix (MODEL §4.2).
inline cplx transmissionLineWith(double a, double L, double omega, const Air& air, cplx zNorm) {
    const double S = kPi * a * a;
    const double k = omega / air.c;
    const double deltaV = std::sqrt(2.0 * air.mu / (air.rho * omega));
    const double eps = deltaV * (1.0 + (air.gamma - 1.0) / std::sqrt(air.prandtl)) / (2.0 * a);
    const cplx k0 = k * cplx{1.0 + eps, -eps};  // k(1 + (1 − j)ε), MODEL §4.2 Kirchhoff plane-mode correction
    const cplx Zc = air.rho * omega / (k0 * S);
    const cplx ZL = (air.rhoC() / S) * zNorm;
    const cplx t = std::tan(k0 * L);
    const cplx Zin = Zc * (ZL + kJ * Zc * t) / (Zc + kJ * ZL * t);
    return S * S * Zin;
}

// One duct mode (N_b = 1 of the solver): the termination is the plane mode's own Zorumski radiation impedance R1 + jX1.
// The one-mode solver is this same model, so the two must agree to round-off (cylinder test (a)).
inline cplx transmissionLineFrontLoad(double a, double L, double omega, const Air& air) {
    std::vector<cplx> Zn;
    waveguide::zorumskiImpedance(omega * a / air.c, 1, Zn);
    return transmissionLineWith(a, L, omega, air, Zn[0]);
}

// Termination reduced to the plane mode by the Schur complement of the N-mode Zorumski matrix Ẑ:
//   Ẑ_red = Ẑ_00 − Ẑ_0h (Ẑ_hh)⁻¹ Ẑ_h0,   h = 1 … N−1,
// i.e. the higher aperture modes are eliminated with zero pressure at the aperture plane (cylinder test (b)).
inline cplx transmissionLineFrontLoadSchur(double a, double L, double omega, const Air& air, int N) {
    std::vector<cplx> Z;
    waveguide::zorumskiImpedance(omega * a / air.c, N, Z);
    const std::size_t n = static_cast<std::size_t>(N);
    cplx red = Z[0];
    if (N > 1) {
        Eigen::Matrix<cplx, Eigen::Dynamic, Eigen::Dynamic> Zhh(N - 1, N - 1), Zh0(N - 1, 1), Z0h(1, N - 1);
        for (std::size_t p = 1; p < n; ++p) {
            Zh0(static_cast<Eigen::Index>(p - 1), 0) = Z[p * n];
            Z0h(0, static_cast<Eigen::Index>(p - 1)) = Z[p];
            for (std::size_t q = 1; q < n; ++q) {
                Zhh(static_cast<Eigen::Index>(p - 1), static_cast<Eigen::Index>(q - 1)) = Z[p * n + q];
            }
        }
        red -= (Z0h * Zhh.partialPivLu().solve(Zh0))(0, 0);
    }
    return transmissionLineWith(a, L, omega, air, red);
}

// Termination reduced to the plane mode with the higher modes matched to the duct, not short-circuited. A mode that
// decays from the aperture into the duct is a backward wave, P_h = −(jρω/γ_h S)·U_h, so with the normalised impedance
// Ẑ_c,h = −j·ka/γ̃_h (γ̃_h = sqrt(α_h² − (ka)²), ka < α_h, h = 1 … N−1):
//   Ẑ_red = Ẑ_00 + Ẑ_0h (Ẑ_c − Ẑ_hh)⁻¹ Ẑ_h0.
// The duct is long (L/a = 2.5 with e^{−γ̃L/a} ≈ 1e-4), so the decaying solution is the one the aperture excites.
// α_h are the first zeros of J1 (Abramowitz and Stegun, Table 9.5), for h ≤ 5.
inline cplx transmissionLineFrontLoadDuctMatched(double a, double L, double omega, const Air& air, int N) {
    static const double kJ1Zero[] = {0.0, 3.8317059702, 7.0155866698, 10.1734681351, 13.3236919363, 16.4706300509};
    const double ka = omega * a / air.c;
    std::vector<cplx> Z;
    waveguide::zorumskiImpedance(ka, N, Z);
    const std::size_t n = static_cast<std::size_t>(N);
    cplx red = Z[0];
    if (N > 1) {
        const Eigen::Index m = N - 1;
        Eigen::Matrix<cplx, Eigen::Dynamic, Eigen::Dynamic> Mat(m, m), col(m, 1), row(1, m);
        for (std::size_t p = 1; p < n; ++p) {
            const Eigen::Index i = static_cast<Eigen::Index>(p - 1);
            const double gam = std::sqrt(kJ1Zero[p] * kJ1Zero[p] - ka * ka);
            for (std::size_t q = 1; q < n; ++q) {
                Mat(i, static_cast<Eigen::Index>(q - 1)) = -Z[p * n + q];
            }
            Mat(i, i) += cplx{0.0, -ka / gam};
            col(i, 0) = Z[p * n];
            row(0, i) = Z[p];
        }
        red += (row * Mat.partialPivLu().solve(col))(0, 0);
    }
    return transmissionLineWith(a, L, omega, air, red);
}

// Worst level (dB) and phase (deg) difference of two spectra over the bins whose frequency lies in [fLo, fHi].
struct LevelPhase {
    double dB = 0.0;
    double deg = 0.0;
};

inline LevelPhase levelPhaseWorst(const FrequencyGrid& grid, const std::vector<cplx>& a, const std::vector<cplx>& ref,
                                  double fLo, double fHi) {
    LevelPhase w;
    for (std::size_t k = 1; k < ref.size(); ++k) {
        const double f = grid.frequency(k);
        if (f < fLo || f > fHi) continue;
        w.dB = std::max(w.dB, std::fabs(20.0 * std::log10(std::abs(a[k]) / std::abs(ref[k]))));
        w.deg = std::max(w.deg, std::fabs(std::arg(a[k] / ref[k])) * 180.0 / kPi);
    }
    return w;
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
