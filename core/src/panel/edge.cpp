// Panel edge paths (MODEL §9.4, §8.4): single-edge first-order BTM term. The per-edge arithmetic mirrors the first-order
// front-edge kernel of radiation/diffraction.cpp (MODEL §8.4), which keeps it internal. The cell rule, the normalisation and
// the grazing directivity are the same, so the four front-edge terms of a front-face source sum to that module's output.
#include "boxwright/panel/edge.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "boxwright/physics/constants.hpp"

namespace bw::panel {
namespace {

// Automatic edge step (MODEL §8.4): λ_min/4 at fs/2, floored at 2 mm. The floor is the radiation module's choice.
constexpr double kMinEdgeStep = 0.002;
// Rounding guard for θ at a face (MODEL §8.4 geometry), as in the radiation module.
constexpr double kAngleEps = 1e-9;
// The free-monopole normalisation 1/(4π) that the MODEL §8.4 prefactor −ν/4π carries (MODEL §8.4 normalisation note; the
// radiation module uses the same factor and checks it against Keller's coefficient in test [analytic][gtd]).
constexpr double kFreeFieldSourceNorm = 1.0 / (4.0 * kPi);

// Local frame of one edge (MODEL §8.4). The in-face direction of face A that starts at the edge is the inward normal of face
// B, and conversely. Both are unit, perpendicular to the edge and to each other.
struct EdgeFrame {
    Vec3 origin, dir;
    Vec3 inA, inB;
    double length = 0.0;
    double nu = 0.0;  // ν = π/θ_W
};

EdgeFrame makeFrame(const radiation::Wedge& w) {
    EdgeFrame f;
    const Vec3 d = w.end - w.start;
    f.length = d.norm();
    f.dir = d * (1.0 / f.length);
    f.origin = w.start;
    f.inA = w.faceNormalB * -1.0;
    f.inB = w.faceNormalA * -1.0;
    f.nu = kPi / w.exteriorAngle;
    return f;
}

// A point relative to an edge (MODEL §8.4): z along the edge from its start, r the perpendicular distance from the edge line,
// θ the exterior angle measured from face A (0 on face A, θ_W on face B).
struct EdgeCoords {
    double z = 0.0, r = 0.0, theta = 0.0;
};

EdgeCoords locate(const EdgeFrame& f, const Vec3& q) {
    const Vec3 w = q - f.origin;
    const double X = w.dot(f.inA);
    const double Y = w.dot(f.inB);
    double th = std::atan2(-Y, X);
    if (th < 0.0) th = (th > -kAngleEps) ? 0.0 : th + kTwoPi;
    return {w.dot(f.dir), std::hypot(X, Y), th};
}

// The four sin/cos terms of β (MODEL §8.4), fixed per (edge, source, receiver).
struct AngleTerms {
    double s[4] = {0, 0, 0, 0};
    double c[4] = {0, 0, 0, 0};
};

AngleTerms makeAngleTerms(double nu, double thS, double thR) {
    const double a[4] = {kPi + thS + thR, kPi + thS - thR, kPi - thS + thR, kPi - thS - thR};
    AngleTerms t;
    for (int i = 0; i < 4; ++i) {
        t.s[i] = std::sin(nu * a[i]);
        t.c[i] = std::cos(nu * a[i]);
    }
    return t;
}

// β(z) of MODEL §8.4 at one edge point. m, l: source-to-edge and edge-to-receiver distances. dS, dR: along-edge offsets.
// rS, rR: perpendicular distances of source and receiver.
//   η = arccosh[(m l + dS dR)/(rS rR)],   β = Σ sin(ν(π±θS±θR)) / (cosh(νη) − cos(ν(π±θS±θR))).
double betaAt(double nu, const AngleTerms& t, double m, double l, double dS, double dR, double rS, double rR) {
    double A = (m * l + dS * dR) / (rS * rR);
    if (A < 1.0) A = 1.0;  // rounding guard for the arccosh domain
    const double ch = std::cosh(nu * std::acosh(A));
    double beta = 0.0;
    for (int i = 0; i < 4; ++i) beta += t.s[i] / (ch - t.c[i]);
    return beta;
}

// Grazing directivity of a baffled piston (MODEL §6.2, §8.4): 2J1(x)/x, with x = ka, and 1 as x → 0.
double grazingDirectivity(double x) { return x < 1e-8 ? 1.0 : 2.0 * radiation::besselJ1(x) / x; }

} // namespace

void singleEdgeDiffraction(const radiation::Wedge& edge, const Vec3& source, double apertureRadius,
                           const radiation::FieldPoint& fp, const FrequencyGrid& grid, const Air& air,
                           std::vector<cplx>& pressure, std::vector<cplx>& gradient, const radiation::DiffractionOptions& opt) {
    const EdgeFrame f = makeFrame(edge);
    const EdgeCoords cs = locate(f, source);
    const EdgeCoords cr = locate(f, fp.position);
    const AngleTerms t = makeAngleTerms(f.nu, cs.theta, cr.theta);

    // Midpoint cells along the edge (MODEL §8.4), with the same count rule as the radiation module, so the same discrete
    // edge is summed.
    const double step = opt.maxEdgeStep > 0.0 ? opt.maxEdgeStep
                                              : std::max(0.25 * air.c / (0.5 * grid.sampleRate), kMinEdgeStep);
    const int n = std::max(1, static_cast<int>(std::ceil(f.length / step)));
    const double dz = f.length / n;
    const double k0 = (f.nu / (4.0 * kPi)) * kFreeFieldSourceNorm;

    // Per cell: delay (m + l)/c, and weights for the pressure, the leading gradient term and the 1/(kl) gradient term. The
    // gradient uses β independent of the receiver position, so the receiver factor is m̂·l̂ with l̂ from the edge point, which is
    // exact as kl → ∞ (MODEL §8.2).
    std::vector<double> tau(static_cast<std::size_t>(n));
    std::vector<double> wp(static_cast<std::size_t>(n)), wa(static_cast<std::size_t>(n)), wb(static_cast<std::size_t>(n));
    double tMin = std::numeric_limits<double>::infinity(), tMax = 0.0;
    for (int i = 0; i < n; ++i) {
        const auto is = static_cast<std::size_t>(i);
        const double z = (i + 0.5) * dz;
        const double dS = z - cs.z;
        const double dR = z - cr.z;
        const double m = std::sqrt(cs.r * cs.r + dS * dS);
        const double l = std::sqrt(cr.r * cr.r + dR * dR);
        const double beta = betaAt(f.nu, t, m, l, dS, dR, cs.r, cr.r);
        const double wt = -k0 * beta * dz / (m * l);
        const Vec3 P = f.origin + f.dir * z;
        const double mdl = fp.axis.dot(fp.position - P) / l;
        tau[is] = (m + l) / air.c;
        wp[is] = wt;
        wa[is] = -wt * mdl;
        wb[is] = -wt * mdl / l;
        tMin = std::min(tMin, tau[is]);
        tMax = std::max(tMax, tau[is]);
    }

    // Three histograms over one delay span: P (pressure), A (gradient, leading), B (gradient, 1/(kl)). The kernel is evaluated
    // once per cell for the whole set (DelayHistogram::addToSet).
    std::vector<radiation::DelayHistogram> H;
    H.reserve(3);
    for (int h = 0; h < 3; ++h) H.emplace_back(grid, tMin, tMax);
    for (int i = 0; i < n; ++i) {
        const auto is = static_cast<std::size_t>(i);
        const std::vector<double> w3{wp[is], wa[is], wb[is]};
        radiation::DelayHistogram::addToSet(H, tau[is], w3);
    }
    std::vector<cplx> P, A, B;
    H[0].spectrum(P);
    H[1].spectrum(A);
    H[2].spectrum(B);

    // p = G jωρ P and g = G (jωρ A + ρc B), since (1/jk) c = c/(jω) turns the B term into ρc B (MODEL §8.2).
    const std::size_t nb = grid.numBins();
    pressure.assign(nb, cplx{});
    gradient.assign(nb, cplx{});
    for (std::size_t k = 0; k < nb; ++k) {
        const double w = grid.omega(k);
        const double G = apertureRadius > 0.0 ? grazingDirectivity(w * apertureRadius / air.c) : 1.0;
        const cplx jw = kJ * (w * air.rho);
        pressure[k] = G * (jw * P[k]);
        gradient[k] = G * (jw * A[k] + air.rhoC() * B[k]);
    }
}

} // namespace bw::panel
