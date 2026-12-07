// 1-D plane-wave (Webster) reference for the front-cavity resonance (MODEL §4.4, test 8b).
//
// The reference is the front cavity of the stair-case solver collapsed to one dimension, on the same planes as
// buildWall (MODEL §4.1):
//  * recess: conical frustum from the dust-cap plane (z = flatZ, radius = cone wall there) to the cone rim
//    (z = 0, radius r_o);
//  * surround roll: frustum from the rim to the top of the roll (z = h_sur, radius r_s);
//  * rear-loaded: gasket gap (cylinder at the frame opening radius, when t_g > h_sur) and cutout duct (cylinder
//    a_cut from max(h_sur, t_g) to t_g + t_b); the aperture is the cutout exit (radius a_cut);
//  * front-loaded: the aperture is the roll top (radius r_s).
// The aperture is terminated by the flanged end correction P = jωρ·0.8216·a·U/S_ap (MODEL §4.4). The edge flare of
// a chamfer or roundover is not included: the reference is the square-edge duct.
//
// Back boundary. MODEL §4.4 says "rigid at the neck section". The front cavity is closed at the back by the moving
// dust cap (§4.1: the recess is "bounded below by the moving cap/cone/surround"). The voice-coil neck at z = −h_c
// (§3.1) lies behind the cap and is not part of the front path, so the rigid end is taken at the cap plane, the
// same plane where the solver's duct starts.
//
// Eigenfrequency. With the rigid back (U = 0, p = 1) the residual R(f) = Im(p_ap/U_ap) − ωρδ/S_ap has a continuous
// zero at the eigenfrequency; its poles (cot-like, from the closed-back quarter-wave) also change sign, so the
// root search accepts a sign change only if the residual is small at the bisected point.
//
// Integration: dp/dz = −jωρU/S(z), dU/dz = −jωS(z)p/(ρc²) with RK4 on fixed steps (deterministic).
#include "impl.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "boxwright/physics/constants.hpp"

namespace bw::waveguide {

namespace {

// Duct piece with radius linear in z (a frustum; R0 == R1 is a cylinder). Pieces are consecutive, back → front.
struct Segment {
    double z0 = 0.0, z1 = 0.0, R0 = 0.0, R1 = 0.0;
};

struct State {
    cplx p{0.0, 0.0}, U{0.0, 0.0};
};

State operator+(State a, State b) { return {a.p + b.p, a.U + b.U}; }
State operator*(double s, State a) { return {s * a.p, s * a.U}; }

// Integrates the Webster equation across one piece with 200 RK4 steps (MODEL §4.4).
State integrate(const Segment& seg, double omega, const Air& air, State y) {
    if (!(seg.z1 > seg.z0)) return y;
    constexpr int kSteps = 200;
    const double h = (seg.z1 - seg.z0) / kSteps;
    auto area = [&](double z) {
        const double R = seg.R0 + (seg.R1 - seg.R0) * (z - seg.z0) / (seg.z1 - seg.z0);
        return kPi * R * R;
    };
    const cplx minusJ{0.0, -1.0};
    auto f = [&](double z, State u) {
        const double S = area(z);
        return State{minusJ * (omega * air.rho / S) * u.U, minusJ * (omega * S / air.rhoC2()) * u.p};
    };
    double z = seg.z0;
    for (int i = 0; i < kSteps; ++i) {
        const State k1 = f(z, y);
        const State k2 = f(z + 0.5 * h, y + (0.5 * h) * k1);
        const State k3 = f(z + 0.5 * h, y + (0.5 * h) * k2);
        const State k4 = f(z + h, y + h * k3);
        y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        z += h;
    }
    return y;
}

// The reference duct on the planes of buildWall (MODEL §4.1), with continuous walls. Writes the aperture radius.
std::vector<Segment> reference(const CabinetConfig& c, Mounting mounting, double& apertureRadius) {
    const ConeGeometry& g = c.speaker.geometry;
    const double zCap = capApexZ(g);
    const double hSur = g.surroundHeight;
    const double rS = g.outerRadius + g.surroundWidth;
    std::vector<Segment> segs;
    segs.push_back({zCap, 0.0, radiatorRadiusAt(g, zCap), g.outerRadius});  // recess frustum, cap → rim
    if (hSur > 0.0) segs.push_back({0.0, hSur, g.outerRadius, rS});         // surround roll, rim → roll top
    if (mounting == Mounting::RearLoaded) {
        const double tg = g.gasketThickness, tb = c.cabinet.baffleThickness, aCut = c.mounting.cutoutRadius;
        if (tg > hSur) segs.push_back({hSur, tg, g.frameOpeningRadius, g.frameOpeningRadius});  // gasket gap
        segs.push_back({std::max(hSur, tg), tg + tb, aCut, aCut});                              // cutout duct
        apertureRadius = aCut;
    } else {
        apertureRadius = rS;
    }
    return segs;
}

// Residual Im(p_ap/U_ap) − ωρδ/S_ap with the rigid back (U = 0, p = 1), δ = 0.8216·a (MODEL §4.4).
double residual(const std::vector<Segment>& segs, double apertureRadius, double omega, const Air& air) {
    State y{cplx{1.0, 0.0}, cplx{0.0, 0.0}};
    for (const Segment& s : segs) y = integrate(s, omega, air, y);
    const cplx Z = y.p / y.U;
    const double S = kPi * apertureRadius * apertureRadius;
    const double delta = constants::kFlangedPipeEndCorrection * apertureRadius;
    return Z.imag() - omega * air.rho * delta / S;
}

}  // namespace

double websterFrontCavityHz(const CabinetConfig& c, int driverIndex, const Air& air) {
    double aperture = 0.0;
    const std::vector<Segment> segs = reference(c, mountingOf(c, driverIndex), aperture);

    // Log-spaced scan over 20 Hz – 20 kHz (ratio 1.0035 per step), so that the lowest sign change is not skipped.
    constexpr int kScan = 2000;
    constexpr int kBisect = 80;
    const double fLo = 20.0, fHi = 20000.0;
    double prevF = fLo;
    double prevG = residual(segs, aperture, kTwoPi * prevF, air);
    for (int i = 1; i <= kScan; ++i) {
        const double f = fLo * std::pow(fHi / fLo, static_cast<double>(i) / kScan);
        const double g = residual(segs, aperture, kTwoPi * f, air);
        if (prevG * g < 0.0) {
            double a = prevF, b = f, ga = prevG;
            for (int it = 0; it < kBisect; ++it) {
                const double m = 0.5 * (a + b);
                const double gm = residual(segs, aperture, kTwoPi * m, air);
                if ((gm < 0.0) == (ga < 0.0)) {
                    a = m;
                    ga = gm;
                } else {
                    b = m;
                }
            }
            const double root = 0.5 * (a + b);
            // A zero of a continuous residual is driven to ~0 by the bisection; a pole is not (its residual stays
            // of the order of the bracket values). Only the zero is the eigenfrequency.
            const double gRoot = residual(segs, aperture, kTwoPi * root, air);
            if (std::abs(gRoot) < 1e-3 * std::max(std::abs(prevG), std::abs(g))) return root;
        }
        prevF = f;
        prevG = g;
    }
    return 0.0;  // no eigenfrequency in 20 Hz – 20 kHz
}

}  // namespace bw::waveguide
