#pragma once
// Radiation to field points (MODEL.md §8): radiation impedances, delay-histogram Rayleigh integral
// (pressure + pressure gradient, exact near field), edge diffraction (BTM), grille transmission.
#include <functional>
#include <vector>
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

namespace bw::radiation {

// ---------------------------------------------------------------- radiation impedances -------------
// All ACOUSTIC impedances (Pa·s/m³, referred to volume velocity), e^{jωt}.
// Baffled rigid circular piston, radius a: Z = (ρc/πa²)[R1(2ka) + j X1(2ka)],
// R1(x) = 1 - 2J1(x)/x, X1(x) = 2H1(x)/x (Struve H1). Accurate for all ka.
cplx baffledPistonImpedance(double k, double a, const Air& air);
// Unflanged circular pipe/piston radiating into full space (Levine–Schwinger), via a published
// rational approximation (Silva et al. 2009, JASA 125(6)) valid for ka < 3.8; above that use the
// baffled value / 2 + ... asymptote ρc/πa² (document the choice).
cplx unflangedPistonImpedance(double k, double a, const Air& air);
// Mutual radiation impedance between two baffled pistons i, j at centre distance d (MODEL §6.2):
// Z = jωρ e^{-jkd}/(2πd) · [2J1(ka_i)/(ka_i)]·[2J1(ka_j)/(ka_j)].
cplx mutualPistonImpedance(double k, double ai, double aj, double d, const Air& air);
// Front mutual impedance between apertures on different planes (MODEL §5.6.6(c)): the §6.2 form with the in-plane factors
// D_k = 2J1(k a_k s_k)/(k a_k s_k), s_k = √(1 − c_k²), and D_k = 0 when c_k < 0. c_i = n̂_i·û_i and c_j = n̂_j·û_j are the
// cosines of each aperture's axis with its direction toward the other (û_i = d̂_ij, û_j = −d̂_ij). Symmetric in (i, j), and
// equal to mutualPistonImpedance when c_i = c_j = 0.
cplx crossPlaneMutualImpedance(double k, double ai, double aj, double ci, double cj, double d, const Air& air);
// Baffled rectangular patch self impedance via equal-area circular piston (MODEL §5.5).
cplx baffledRectImpedance(double k, double w, double h, const Air& air);

// Special functions (exposed for tests / other modules).
double besselJ0(double x);
double besselJ1(double x);
double struveH1(double x);

// ---------------------------------------------------------------- delay histogram -----------------
// Accumulates a sum of weighted, delayed impulses  s(t) = Σ_i w_i δ(t - τ_i)  band-limited with a
// Kaiser-windowed-sinc fractional-delay kernel at an internal rate (2× grid rate), and returns its
// spectrum S(ω_k) = Σ_i w_i e^{-jω_k τ_i} on the grid bins (MODEL §8.1). Exact up to the kernel's
// passband (> 0.9 · fs_grid/2); the kernel's own passband ripple must be < 0.01 dB.
class DelayHistogram {
public:
    DelayHistogram(const FrequencyGrid& grid, double minDelay, double maxDelay);
    void add(double delaySeconds, double weight);
    void spectrum(std::vector<cplx>& out) const;  // size grid.numBins()
    // Additive to the original interface: adds one impulse at `delaySeconds` to every histogram in `set`,
    // histogram i receiving weights[i]. The fractional-delay kernel is evaluated once for the whole set,
    // which keeps many-profile Rayleigh sums affordable (MODEL §8.1). All histograms in a set must share
    // grid and delay span (checked).
    static void addToSet(std::vector<DelayHistogram>& set, double delaySeconds,
                         const std::vector<double>& weights);
    // Additive: this += w · src (same grid and delay span), and reset to zero. Used to deposit a ring of patches
    // once into geometric histograms and then scale them into every radial profile (MODEL §8.1).
    void addScaled(const DelayHistogram& src, double w);
    void clear();
private:
    FrequencyGrid grid_;
    double internalRate_ = 0, t0_ = 0;
    std::vector<double> buf_;
};

// ---------------------------------------------------------------- Rayleigh ------------------------
// A field point with a capsule axis. `axis` is the unit vector the microphone LOOKS along
// (from the capsule toward the sound source it faces), MODEL §8.2.
struct FieldPoint {
    Vec3 position;
    Vec3 axis{0, 0, -1};
};

// A planar circular aperture lying in the plane z = centre.z with outward normal +z, radiating into
// the half-space z > centre.z as if in an infinite rigid baffle. Its normal velocity is
// u_z(r) = Σ_m U_m · profile_m(r), r ∈ [0, radius]. Each profile is a dimensionless shape.
// Field points on the plane outside the disc are allowed: there the integral is the limit d → 0+
// (MODEL §8.1), which the cross path from one driver to another's mouth uses. Points on the disc
// itself, or behind the plane, are refused.
struct PlanarAperture {
    Vec3 centre;
    double radius = 0;
    std::vector<std::function<double(double)>> profiles;
};

struct RayleighOptions {
    double maxPatchPathError = 0.125;  // path-length spread per patch ≤ this · λ_min (λ at fs/2)
    int minRings = 24;
};

// Per-profile transfer spectra on `grid`:
//   pressure[m][k] = p at the field point per unit U_m (Pa per m/s), including the absolute delay;
//   gradient[m][k] = g = (1/jk) m̂·∇p per unit U_m (same units), MODEL §8.2, exact near field.
// DC bin: pressure = 0 (jωρ factor), gradient = finite limit (−ρc/2π · Σ w (m̂·R̂)/R²).
struct ApertureSpectra {
    std::vector<std::vector<cplx>> pressure;
    std::vector<std::vector<cplx>> gradient;
    double minDelay = 0;               // shortest path / c, s
};
ApertureSpectra radiateAperture(const PlanarAperture& ap, const FieldPoint& fp, const FrequencyGrid& grid,
                                const Air& air, const RayleighOptions& opt = {});

// Microphone-output transfer of an aperture, summed over weighted field points (the diaphragm quadrature of
// mic::diaphragmQuadrature, all sharing one capsule axis or not) and combined with the first-order pattern α:
//   output[m][k] = Σ_q w_q [α·pressure_q[m][k] + (1−α)·gradient_q[m][k]]   (MODEL §8.2, §10)
// Identical to calling radiateAperture per point and combining, but uses two histograms per profile for all
// points together (the histogram is linear), i.e. 2·N_profiles FFTs instead of 3·N_profiles·N_points.
struct MicApertureSpectra {
    std::vector<std::vector<cplx>> output;  // [profile][bin]
    double minDelay = 0;                    // over all points, s
};
MicApertureSpectra radiateApertureToMic(const PlanarAperture& ap, const std::vector<FieldPoint>& points,
                                        const std::vector<double>& pointWeights, double alpha,
                                        const FrequencyGrid& grid, const Air& air, const RayleighOptions& opt = {});

// Point source of unit volume velocity at `source`. `solidAngleFactor` = 2 for a source in a rigid
// baffle (half-space, p = jωρ e^{-jkR}/(2πR)), 1 for free space (p = jωρ e^{-jkR}/(4πR)).
// Returns pressure and gradient spectra like radiateAperture. Used for opening patches and tests.
void pointSourceSpectra(const Vec3& source, double solidAngleFactor, const FieldPoint& fp,
                        const FrequencyGrid& grid, const Air& air,
                        std::vector<cplx>& pressure, std::vector<cplx>& gradient);

} // namespace bw::radiation
