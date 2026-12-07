// Rayleigh integral from a planar circular aperture, evaluated as delay histograms (MODEL.md §8.1, §8.2).
//
// Geometry: the aperture lies in the plane z = centre.z and radiates into z > centre.z (rigid baffle). The
// field point is at height d = x_z − centre.z above it and lateral offset ρ0 from the centre.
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

namespace bw::radiation {

namespace {

// Annulus edges from the centre outwards. Each annulus is at most min(h_max, R_min/4) wide, where R_min is taken
// over the widest candidate annulus [r0, r0 + h_max] so the bound holds for every annulus actually produced.
// If that yields fewer than minRings annuli, each is split into equal parts.
std::vector<double> radialEdges(double a, double rho0, double d, double hMax, int minRings) {
    std::vector<double> edges{0.0};
    while (edges.back() < a) {
        const double r0 = edges.back();
        double gap = 0.0;  // distance in the radial coordinate from ρ0 to the candidate annulus
        if (rho0 < r0) {
            gap = r0 - rho0;
        } else if (rho0 > r0 + hMax) {
            gap = rho0 - (r0 + hMax);
        }
        const double rMin = std::sqrt(d * d + gap * gap);
        const double width = std::min(hMax, rMin / 4.0);
        edges.push_back(a - r0 <= width ? a : r0 + width);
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

} // namespace

ApertureSpectra radiateAperture(const PlanarAperture& ap, const FieldPoint& fp, const FrequencyGrid& grid,
                                const Air& air, const RayleighOptions& opt) {
    if (!(ap.radius > 0.0)) throw std::invalid_argument("radiateAperture: radius must be positive");
    if (ap.profiles.empty()) throw std::invalid_argument("radiateAperture: at least one profile is required");
    if (!(opt.maxPatchPathError > 0.0) || opt.minRings < 1)
        throw std::invalid_argument("radiateAperture: maxPatchPathError > 0 and minRings >= 1 are required");
    const double d = fp.position.z - ap.centre.z;
    if (!(d > 0.0))
        throw std::invalid_argument("radiateAperture: field point must lie in front of the aperture (z > centre.z)");
    const Vec3 axis = fp.axis.normalized();
    if (!(fp.axis.norm() > 0.0)) throw std::invalid_argument("radiateAperture: field-point axis must be nonzero");

    const double a = ap.radius;
    const double rho0 = std::hypot(fp.position.x - ap.centre.x, fp.position.y - ap.centre.y);
    const double lambdaMin = air.c / (0.5 * grid.sampleRate);
    const double tol = opt.maxPatchPathError * lambdaMin;
    const bool onAxisIsotropic = rho0 <= 1e-12 * a && std::hypot(axis.x, axis.y) <= 1e-12;

    // Delay range over the disc: nearest point at d (or the rim when the point is outside the disc's shadow),
    // farthest point on the rim opposite the field point.
    const double rNear = rho0 <= a ? d : std::sqrt(d * d + (rho0 - a) * (rho0 - a));
    const double minDelay = rNear / air.c;
    const double maxDelay = std::sqrt(d * d + (rho0 + a) * (rho0 + a)) / air.c;

    const std::size_t P = ap.profiles.size();
    std::vector<DelayHistogram> hist;
    hist.reserve(3 * P);
    for (std::size_t i = 0; i < 3 * P; ++i) hist.emplace_back(grid, minDelay, maxDelay);

    const std::vector<double> edges = radialEdges(a, rho0, d, lambdaMin / 8.0, opt.minRings);
    std::vector<double> weights(3 * P, 0.0);
    std::vector<double> profileValues(P, 0.0);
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
                const double wA = dS / R;
                const double wB = dS * mR / (R * R);
                const double wC = dS * mR / (R * R * R);
                for (std::size_t p = 0; p < P; ++p) {
                    weights[3 * p] = profileValues[p] * wA;
                    weights[3 * p + 1] = profileValues[p] * wB;
                    weights[3 * p + 2] = profileValues[p] * wC;
                }
                DelayHistogram::addToSet(hist, R / air.c, weights);
            }
        }
    }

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
