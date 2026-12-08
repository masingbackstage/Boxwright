// Rayleigh integral from a planar circular aperture, evaluated as delay histograms (MODEL.md §8.1, §8.2).
//
// Geometry: the aperture lies in the plane z = centre.z and radiates into z > centre.z (rigid baffle). The
// field point is at height d = x_z − centre.z above it and lateral offset ρ0 from the centre. On the plane outside
// the disc (d = 0, ρ0 > a) the same integral is the limit d → 0+ (MODEL §8.1); the rings are capped at the rim there.
//
//   p(x)  = (jωρ/2π) Σ_patches (dS u / R) e^{−jkR}
//   g     = (1/jk) m̂·∇p = −(jωρ/2π) Σ (dS u (m̂·R⃗)/R²) e^{−jkR} − (ρc/2π) Σ (dS u (m̂·R⃗)/R³) e^{−jkR}
//
// with R⃗ = x − y, R = |R⃗|. The e^{−jkR} factor is the histogram's delay R/c. Using ∇(e^{−jkR}/R) and ω/k = c
// gives the second form (MODEL §8.2), which is finite at ω → 0.
//
// Discretisation (MODEL §8.1):
//   * Radial: annuli of width ≤ min(λ_min/8, R_min/4), λ_min = c/(f_s/2), R_min the smallest distance from the
//     field point to the annulus. Two Gauss–Legendre nodes per annulus (mid ± half/√3, each with weight half).
//   * Azimuth: at each node, N patches with N the smallest count that keeps the path-length change across one
//     patch below maxPatchPathError·λ_min (closed form below). N = 1 when the field point is on the axis and the
//     capsule axis has no lateral component, since the integrand is then independent of azimuth.
//   * One histogram per (profile, quantity): 3 per profile, for A (pressure), B and C (gradient).
#include "boxwright/radiation/radiation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace bw::radiation {

namespace {

// Annulus edges from the centre outwards. Each annulus is at most min(h_max, R_min/4) wide, where R_min is taken
// over the widest candidate annulus [r0, r0 + h_max] so the bound holds for every annulus actually produced.
// If that yields fewer than minRings annuli, each is split into equal parts. On the plane outside the disc (d = 0) the
// rings are graded by the radial distance to ρ0 instead, (ρ0 − r0)/4 (MODEL §8.1); see the loop below.
constexpr std::size_t kMaxAnnuli = 200000;  // a point this close to the plane would need more rings than this

std::vector<double> radialEdges(double a, double rho0, double d, double hMax, int minRings) {
    const auto gapTo = [rho0](double lo, double hi) -> double {  // radial distance from ρ0 to [lo, hi]
        if (rho0 < lo) return lo - rho0;
        if (rho0 > hi) return rho0 - hi;
        return 0.0;
    };
    std::vector<double> edges{0.0};
    while (edges.back() < a) {
        const double r0 = edges.back();
        // On the plane (d = 0) the candidate's gap can shrink to zero without reaching it, so the rings are graded by the
        // radial distance to ρ0 instead: ρ0 − r0 > 0 there, since ρ0 > a ≥ r0 (on-disc points are refused earlier).
        // Grading by ρ0 − r0 reaches the rim in a number of rings that grows only logarithmically with ρ0 − a.
        const double gap = gapTo(r0, r0 + hMax);
        const double rMin = std::sqrt(d * d + gap * gap);
        const double width = d > 0.0 ? std::min(hMax, rMin / 4.0) : std::min(hMax, (rho0 - r0) / 4.0);
        if (!(width > 0.0)) throw std::invalid_argument("radiation: field point lies on the aperture disc");
        edges.push_back(a - r0 <= width ? a : r0 + width);
        if (edges.size() > kMaxAnnuli)
            throw std::invalid_argument("radiation: field point is too close to the aperture plane for the quadrature");
    }
    const int m = static_cast<int>(edges.size()) - 1;
    if (m < minRings) {
        const int q = (minRings + m - 1) / m;  // ceil(minRings / m)
        std::vector<double> refined{0.0};
        for (int i = 0; i < m; ++i) {
            const double e0 = edges[static_cast<std::size_t>(i)];
            const double e1 = edges[static_cast<std::size_t>(i) + 1];
            for (int s = 1; s <= q; ++s) {
                refined.push_back(s == q ? e1 : e0 + (e1 - e0) * s / q);
            }
        }
        edges.swap(refined);
    }
    return edges;
}

// Patches on the ring of radius r. f_max = max over the ring of |dR/ds| (path change per unit arc length). With
// A = ρ0² + r² + d², B = 2ρ0 r, S = √(A² − B²): R² = A − B cos φ, and sin²φ/R² is maximal at cos φ* = B/(A+S),
// where it equals 2/(A+S). Hence f_max² = 2ρ0²/(A+S). The patch arc length is 2πr/N, so N = ⌈2πr f_max / tol⌉.
int patchesOnRing(double r, double rho0, double d, double tol) {
    const double A = rho0 * rho0 + r * r + d * d;
    const double S = std::sqrt(((rho0 - r) * (rho0 - r) + d * d) * ((rho0 + r) * (rho0 + r) + d * d));
    const double fMax = std::sqrt(2.0 * rho0 * rho0 / (A + S));
    const double n = std::ceil(kTwoPi * r * fMax / tol);
    return std::max(8, static_cast<int>(n));
}

void checkInputs(const PlanarAperture& ap, const RayleighOptions& opt, const char* who) {
    if (!(ap.radius > 0.0)) throw std::invalid_argument(std::string(who) + ": radius must be positive");
    if (ap.profiles.empty()) throw std::invalid_argument(std::string(who) + ": at least one profile is required");
    if (!(opt.maxPatchPathError > 0.0) || opt.minRings < 1)
        throw std::invalid_argument(std::string(who) + ": maxPatchPathError > 0 and minRings >= 1 are required");
}

// Plane tolerance (m): a field point this close to the plane of the disc counts as lying on it. Heights are built from
// differences (a capsule placed at a baffle plane), so the plane is reached only up to rounding.
constexpr double kPlaneTol = 1e-12;

// Delay span [min, max] of the disc as seen from fp: nearest point at d (or the rim when fp is outside the disc's
// shadow), farthest point on the rim opposite fp. A point on the plane outside the disc is the limit d → 0+ of the field
// in front: the rigid baffle carries no normal velocity there, so the field is continuous across it (MODEL §8.1).
// A point behind the plane is shielded by the baffle and is refused; a point on the disc is the aperture itself, which
// the waveguide solves (MODEL §4.2), and is refused here too.
void delaySpan(const PlanarAperture& ap, const FieldPoint& fp, const Air& air, double& tMin, double& tMax,
               const char* who) {
    const double d = fp.position.z - ap.centre.z;
    const double a = ap.radius;
    const double rho0 = std::hypot(fp.position.x - ap.centre.x, fp.position.y - ap.centre.y);
    const bool onPlaneOutside = std::abs(d) <= kPlaneTol && rho0 > a;
    if (!(d > kPlaneTol) && !onPlaneOutside)
        throw std::invalid_argument(std::string(who) +
                                    ": field point must lie in front of the aperture (z > centre.z), or on its plane "
                                    "outside the disc");
    if (!(fp.axis.norm() > 0.0)) throw std::invalid_argument(std::string(who) + ": field-point axis must be nonzero");
    const double rNear = rho0 <= a ? d : std::sqrt(d * d + (rho0 - a) * (rho0 - a));
    tMin = rNear / air.c;
    tMax = std::sqrt(d * d + (rho0 + a) * (rho0 + a)) / air.c;
}

// Visits every quadrature patch of the disc for field point fp and calls visit(delay, wA, wB, wC) with
// wA = dS/R, wB = dS (m̂·R⃗)/R², wC = dS (m̂·R⃗)/R³ (see the header comment); after the patches of one ring node it
// calls endRing(profileValues) with the profile values at that radius. The profiles are radial, so a ring's
// patches can be deposited once into geometric histograms and scaled into each profile at endRing: the per-patch
// cost does not grow with the number of profiles. The patch set depends only on the geometry.
template <typename Visit, typename EndRing>
void forEachPatch(const PlanarAperture& ap, const FieldPoint& fp, const FrequencyGrid& grid, const Air& air,
                  const RayleighOptions& opt, std::vector<double>& profileValues, Visit&& visit, EndRing&& endRing) {
    const Vec3 axis = fp.axis.normalized();
    const double a = ap.radius;
    const double d = fp.position.z - ap.centre.z;
    const double rho0 = std::hypot(fp.position.x - ap.centre.x, fp.position.y - ap.centre.y);
    const double lambdaMin = air.c / (0.5 * grid.sampleRate);
    const double tol = opt.maxPatchPathError * lambdaMin;
    const bool onAxisIsotropic = rho0 <= 1e-12 * a && std::hypot(axis.x, axis.y) <= 1e-12;
    const std::size_t P = ap.profiles.size();
    profileValues.assign(P, 0.0);

    const std::vector<double> edges = radialEdges(a, rho0, d, lambdaMin / 8.0, opt.minRings);
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
        const double width = edges[i + 1] - edges[i];
        const double mid = 0.5 * (edges[i] + edges[i + 1]);
        const double half = 0.5 * width;
        const double nodeOffset = half / std::sqrt(3.0);  // 2-point Gauss–Legendre nodes; each weight is `half`
        for (int node = 0; node < 2; ++node) {
            const double r = node == 0 ? mid - nodeOffset : mid + nodeOffset;
            const int N = onAxisIsotropic ? 1 : patchesOnRing(r, rho0, d, tol);
            for (std::size_t p = 0; p < P; ++p) profileValues[p] = ap.profiles[p](r);
            const double dS = half * r * kTwoPi / N;  // area per patch: radial weight × r × Δφ
            for (int j = 0; j < N; ++j) {
                const double phi = kTwoPi * static_cast<double>(j) / N;
                const Vec3 y{ap.centre.x + r * std::cos(phi), ap.centre.y + r * std::sin(phi), ap.centre.z};
                const Vec3 rv = fp.position - y;
                const double R = rv.norm();
                const double mR = axis.dot(rv);
                visit(R / air.c, dS / R, dS * mR / (R * R), dS * mR / (R * R * R));
            }
            endRing(profileValues);
        }
    }
}

} // namespace

ApertureSpectra radiateAperture(const PlanarAperture& ap, const FieldPoint& fp, const FrequencyGrid& grid,
                                const Air& air, const RayleighOptions& opt) {
    checkInputs(ap, opt, "radiateAperture");
    double minDelay = 0.0, maxDelay = 0.0;
    delaySpan(ap, fp, air, minDelay, maxDelay, "radiateAperture");

    const std::size_t P = ap.profiles.size();
    std::vector<DelayHistogram> hist;
    hist.reserve(3 * P);
    for (std::size_t i = 0; i < 3 * P; ++i) hist.emplace_back(grid, minDelay, maxDelay);

    std::vector<DelayHistogram> ring;  // geometric A, B, C histograms of the current ring node
    for (int i = 0; i < 3; ++i) ring.emplace_back(grid, minDelay, maxDelay);
    std::vector<double> w3(3, 0.0);
    std::vector<double> profileValues;
    forEachPatch(
        ap, fp, grid, air, opt, profileValues,
        [&](double delay, double wA, double wB, double wC) {
            w3[0] = wA;
            w3[1] = wB;
            w3[2] = wC;
            DelayHistogram::addToSet(ring, delay, w3);
        },
        [&](const std::vector<double>& pv) {
            for (std::size_t p = 0; p < P; ++p)
                for (std::size_t q = 0; q < 3; ++q) hist[3 * p + q].addScaled(ring[q], pv[p]);
            for (DelayHistogram& h : ring) h.clear();
        });

    ApertureSpectra out;
    out.minDelay = minDelay;
    const std::size_t nb = grid.numBins();
    out.pressure.assign(P, std::vector<cplx>(nb));
    out.gradient.assign(P, std::vector<cplx>(nb));
    std::vector<cplx> spA, spB, spC;
    const double rho = air.rho;
    const double c = air.c;
    for (std::size_t p = 0; p < P; ++p) {
        hist[3 * p].spectrum(spA);
        hist[3 * p + 1].spectrum(spB);
        hist[3 * p + 2].spectrum(spC);
        for (std::size_t k = 0; k < nb; ++k) {
            const cplx jwOver2Pi = kJ * (rho * grid.omega(k) / kTwoPi);  // jωρ/2π; exactly 0 at DC
            out.pressure[p][k] = jwOver2Pi * spA[k];
            out.gradient[p][k] = -jwOver2Pi * spB[k] - (rho * c / kTwoPi) * spC[k];
        }
    }
    return out;
}

MicApertureSpectra radiateApertureToMic(const PlanarAperture& ap, const std::vector<FieldPoint>& points,
                                        const std::vector<double>& pointWeights, double alpha,
                                        const FrequencyGrid& grid, const Air& air, const RayleighOptions& opt) {
    checkInputs(ap, opt, "radiateApertureToMic");
    if (points.empty() || points.size() != pointWeights.size())
        throw std::invalid_argument("radiateApertureToMic: points and pointWeights must be non-empty and equal size");
    double minDelay = 1e300, maxDelay = -1e300;
    for (const FieldPoint& fp : points) {
        double t0 = 0.0, t1 = 0.0;
        delaySpan(ap, fp, air, t0, t1, "radiateApertureToMic");
        minDelay = std::min(minDelay, t0);
        maxDelay = std::max(maxDelay, t1);
    }

    // s = Σ_q w_q [α p_q + (1−α) g_q] = (jωρ/2π)·Σ w_q(α A − (1−α) B) − (1−α)(ρc/2π)·Σ w_q C (MODEL §8.2, §10):
    // two histograms per profile, shared by all points (the histogram is linear in its weights).
    const std::size_t P = ap.profiles.size();
    std::vector<DelayHistogram> hist;
    hist.reserve(2 * P);
    for (std::size_t i = 0; i < 2 * P; ++i) hist.emplace_back(grid, minDelay, maxDelay);
    std::vector<DelayHistogram> ring;  // geometric histograms of the current ring node
    for (int i = 0; i < 2; ++i) ring.emplace_back(grid, minDelay, maxDelay);
    std::vector<double> w2(2, 0.0);
    std::vector<double> profileValues;
    for (std::size_t q = 0; q < points.size(); ++q) {
        const double wq = pointWeights[q];
        forEachPatch(
            ap, points[q], grid, air, opt, profileValues,
            [&](double delay, double wA, double wB, double wC) {
                w2[0] = wq * (alpha * wA - (1.0 - alpha) * wB);
                w2[1] = wq * wC;
                DelayHistogram::addToSet(ring, delay, w2);
            },
            [&](const std::vector<double>& pv) {
                for (std::size_t p = 0; p < P; ++p)
                    for (std::size_t r = 0; r < 2; ++r) hist[2 * p + r].addScaled(ring[r], pv[p]);
                for (DelayHistogram& h : ring) h.clear();
            });
    }

    MicApertureSpectra out;
    out.minDelay = minDelay;
    const std::size_t nb = grid.numBins();
    out.output.assign(P, std::vector<cplx>(nb));
    std::vector<cplx> sp1, sp2;
    const double rho = air.rho;
    const double c = air.c;
    for (std::size_t p = 0; p < P; ++p) {
        hist[2 * p].spectrum(sp1);
        hist[2 * p + 1].spectrum(sp2);
        for (std::size_t k = 0; k < nb; ++k) {
            const cplx jwOver2Pi = kJ * (rho * grid.omega(k) / kTwoPi);
            out.output[p][k] = jwOver2Pi * sp1[k] - ((1.0 - alpha) * rho * c / kTwoPi) * sp2[k];
        }
    }
    return out;
}

void pointSourceSpectra(const Vec3& source, double solidAngleFactor, const FieldPoint& fp,
                        const FrequencyGrid& grid, const Air& air,
                        std::vector<cplx>& pressure, std::vector<cplx>& gradient) {
    if (!(solidAngleFactor > 0.0)) throw std::invalid_argument("pointSourceSpectra: solidAngleFactor must be positive");
    const Vec3 rv = fp.position - source;
    const double R = rv.norm();
    if (!(R > 0.0)) throw std::invalid_argument("pointSourceSpectra: field point coincides with the source");
    if (!(fp.axis.norm() > 0.0)) throw std::invalid_argument("pointSourceSpectra: field-point axis must be nonzero");
    const double mR = fp.axis.normalized().dot(rv) / R;  // m̂·R̂
    const double s = solidAngleFactor;
    const std::size_t nb = grid.numBins();
    pressure.assign(nb, cplx{});
    gradient.assign(nb, cplx{});
    for (std::size_t k = 0; k < nb; ++k) {
        const double w = grid.omega(k);
        const double kw = w / air.c;
        const cplx phase = std::polar(1.0, -kw * R);  // e^{−jkR}
        // p = s·jωρ e^{−jkR}/(4πR), unit volume velocity.
        pressure[k] = s * kJ * (w * air.rho) * phase / (4.0 * kPi * R);
        // g = (1/jk) m̂·∇p = −(s ρc/4π)(m̂·R̂)(e^{−jkR}/R)(jk + 1/R); the form has no 1/k, so it is finite at DC.
        gradient[k] = -(s * air.rho * air.c / (4.0 * kPi)) * mR * (phase / R) * (kJ * kw + 1.0 / R);
    }
}

} // namespace bw::radiation
