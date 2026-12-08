#pragma once
// Private implementation of FrontPath (MODEL.md §4.1, §4.2, §4.4). Shared by geometry.cpp, junction.cpp,
// solver.cpp, frontpath.cpp and webster.cpp. Not part of the public API.
//
// Conventions (MODEL §0): e^{+jωt}; forward (toward the listener) waves carry e^{−jk_m z}; z increases toward
// the listener; Im k_m ≤ 0.
//  * Duct-mode count per section (MODEL §4.2): N_s = clamp(p_s + extraEvanescent, 3, Nmax), p_s = propagating modes of
//    section s at f_max. It is frequency-independent: secN holds the counts (frontpath.cpp), so the exact solution is a
//    single smooth function of frequency and no count changes inside the band.
//  * Modal state at a plane: P (pressure amplitudes, Pa) and U (volume-flow amplitudes, m³/s), each N_s×M with
//    column j = structural mode j driven at unit modal velocity. U_m = ∫ u ψ_m dS, i.e. u = Σ_m (U_m/S) ψ_m.
//  * Section modes ψ_m(r) = J0(α_m r/R)/J0(α_m) (ψ_0 = 1), (1/S)∫ψ_m ψ_n dS = δ_mn, S = πR², α_m = zeros of J1.
//  * A radiator sample i with volume displacement Q_{i,j} = normalDisp_{j,i}·dS_i injects the flow
//    Q_{i,j}·ψ_m(r_i) per unit modal velocity of structural mode j into the WIDE side of its junction.
//  * F = −Zf·a: the fluid force on the structural modes; Zf = Σ_p Src_p^T · P_p (reciprocal, symmetric).
#include <Eigen/Dense>
#include <algorithm>
#include <cstddef>
#include <vector>
#include "boxwright/waveguide/waveguide.hpp"
#include "detail.hpp"

namespace bw::waveguide {

using CMat = Eigen::Matrix<cplx, Eigen::Dynamic, Eigen::Dynamic>;
using RMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;  // real junction and source projections

// One sample of the front radiating surface (cap, cone, surround) in the duct's local frame.
struct RadiatorSample {
    double r = 0.0, z = 0.0;
    std::vector<double> Q;  // Q[j] = normalDisp_{j}·dS, m² per unit modal velocity of structural mode j
};

// Uniform cylindrical section of the stair-case (MODEL §4.2): radius R between z0 (back) and z1 (front).
struct Section {
    double R = 0.0, z0 = 0.0, z1 = 0.0;
};

// Rest geometry of the front path (MODEL §4.1) in the local speaker frame.
struct Wall {
    std::vector<Section> sections;  // back → front, consecutive in z; sections.back().R == apertureR
    double flatZ = 0.0;             // flattened dust cap = back face of section 0
    double apertureZ = 0.0;         // front face of the last section
    double apertureR = 0.0;         // aperture radius a (the Zorumski termination is evaluated at this radius)
    double baffleFrontZ = 0.0;      // rear-loaded: t_g + t_b; front-loaded: −t_g
    double radiatorTopZ = 0.0;      // h_sur
};

// Junction at plane p (MODEL §4.2 step 3). Plane 0 = flattened cap (source only). Plane p in 1..S−1 joins section
// p−1 (back) and section p (front). Plane S = aperture (neither junction nor source).
//
// M(n,m) = (1/S_n)∫_{disk n} ψ^narrow_n ψ^wide_m dS, the Galerkin projection of the wide modes onto the narrow disk.
// Rows index the narrow section's modes, columns the wide section's modes:
//   P_narrow = M·P_wide,   U_wide = Mᵀ·U_narrow + Src   (the flow of the wide annulus is a source or rigid).
// Expanding (narrow = back section, wide = front section): M is N_{p−1}×N_p. Rectangular: the count sweep
//   (frontpath.cpp) keeps N_{p−1} ≤ N_p, so no inversion is needed.
// Contracting (narrow = front section, wide = back section): the sweep makes N_{p−1} = N_p, so M is square and
//   Minv = M⁻¹ is stored. (Unequal counts at a contracting step would make the system singular for the wide count
//   above the narrow count, which the sweep excludes.)
struct Junction {
    bool hasJunction = false;  // p in 1..S−1
    bool expanding = true;     // front section radius ≥ back section radius (the front section is the wide one)
    RMat M;                    // see above (real: the Lommel-integral projections of real Bessel modes)
    RMat Minv;                 // contracting junctions only
    RMat Src;                  // N_p×M source projection Σ_i sign·Q_{i,j} ψ^wide_m(r_i) on the wide section p (real)
    bool hasSource = false;
};

struct FrontPath::Impl {
    FrontPathGeometry geom;
    WaveguideOptions opt;
    Air air;
    FrequencyGrid grid;
    int M = 0;     // structural modes
    int Nmax = 0;  // duct-mode cap (opt.maxModes): size of the Bessel-zero tables
    Wall wall;
    // Duct-mode count per section, back → front (MODEL §4.2, frontpath.cpp). secN.back() is the aperture count N_ap.
    std::vector<int> secN;
    std::vector<Junction> planes;  // size S+1
    std::vector<double> alpha;     // α_m, m < Nmax
    std::vector<double> J0alpha;   // J0(α_m), m < Nmax
    double tauS = 0.0;             // transit delay removed before interpolation (s)
    // Absolute anchors (MODEL §4.2): one exact solve at each f_j = j·anchorHz, j = 0…anchorMax, for the whole band.
    // Stored with the transit delay removed: zf[j] = Z^f(f_j)·e^{+jω_j τ_s} (M×M), t[j] = T(f_j)·e^{+jω_j τ_s}
    // (N_ap×M). j = 0 is the DC anchor: zf = 0 and t = Re T(f_lo). Negative kernel indices use the Hermitian symmetry
    // X(−f) = X(f)* of real impulse responses.
    double anchorHz = 20.0;        // Δf_a
    int taps = 12;                 // L (even), Kaiser-windowed sinc taps per bin
    double beta = 8.0;             // Kaiser β
    double i0Beta = 1.0;           // I0(β)
    int anchorMax = 0;             // largest anchor index j
    double anchorFmax = 0.0;       // fMax covered by the anchors (Hz)
    std::vector<CMat> zf;          // per anchor j = 0…anchorMax: M×M front load (N·s/m), delay removed
    std::vector<CMat> t;           // per anchor: N_ap×M aperture transfer per unit modal velocity, delay removed
    // Bound grid (bindGrid): per bin the first tap index and L kernel weights.
    bool bound = false;
    std::vector<int> tap0;         // per bin
    std::vector<double> tapW;      // K×L, row-major
    double cavityHz = 0.0;         // MODEL §4.4 front-cavity resonance (0 if none), computed at bindGrid
};

// Full solution at one bin, exact (no decimation). `N` is the aperture count N_ap. `Pback`/`Ubk` hold the back-face
// state (N_s×M) of the sections selected at the solve, used by interiorField; the other entries stay empty.
struct BinSolution {
    int N = 0;
    CMat Zf;  // M×M
    CMat T;   // N_ap×M
    std::vector<CMat> Pback, Ubk;
};

// Mounting-dependent stair-case (MODEL §4.1); implemented in geometry.cpp.
Wall buildWall(const CabinetConfig& c, Mounting mounting, int sectionCount);
Mounting mountingOf(const CabinetConfig& c, int driverIndex);
// Recess geometry shared with the 1-D reference (webster.cpp): z of the flattened dust-cap apex and the cone
// radius at axial station z (MODEL §3.1 inverted, surround linear above the rim).
double capApexZ(const ConeGeometry& g);
double radiatorRadiusAt(const ConeGeometry& g, double z);

// Radiator samples (r, z, Q_j = normalDisp_j·dS) from the structural modes; implemented in geometry.cpp.
std::vector<RadiatorSample> makeSamples(const structure::StructuralModes& modes);

// Junction matrices, duct-mode sampling and source projections; implemented in junction.cpp.
// Galerkin projection G(n,m) = (1/S_n)∫_{disk R_n} ψ^{R_n}_n ψ^{R_w}_m dS (closed form, MODEL §4.2).
double junctionProjection(double Rn, double Rw, int n, int m);
// Requires I.secN (the per-section counts) to be set.
void buildPlanes(FrontPath::Impl& I, const std::vector<RadiatorSample>& samples);

// MODEL §4.2 duct-mode count from the number of propagating modes: clamp(propagating + extraEvanescent, 3, Nmax).
// The floor of 3 yields to the cap Nmax, so maxModes = 1 gives the single plane-mode reference (cylinder test).
inline int modeCount(int propagating, int extraEvanescent, int Nmax) {
    return std::min(Nmax, std::max(3, propagating + extraEvanescent));
}

// Exact solve at angular frequency ω with the per-section counts I.secN (solver.cpp). `keep` (nullable) selects the
// sections whose back-face state is stored in Pback/Ubk; nullptr stores none. `wantFront` also forms the front load Zf
// (the force sum over the radiator planes); the interior operator does not need it. ω = 0 leaves `out` empty (DC is the
// caller's).
void solveAtOmega(const FrontPath::Impl& I, double omega, BinSolution& out, const std::vector<unsigned char>* keep,
                  bool wantFront);
// Exact solve at a grid bin (solver.cpp); `keep` as for solveAtOmega.
void solveBin(const FrontPath::Impl& I, std::size_t bin, BinSolution& out, const std::vector<unsigned char>* keep,
              bool wantFront);
// Index of the stair-case section containing a point (−1 if outside), as the solver finds it (solver.cpp).
int sectionIndexOf(const FrontPath::Impl& I, const Vec3& pLocal);

// Interior field at a point from an already solved state (solver.cpp). Returns false outside the stair-case.
// Outputs per structural mode: pressure and g = (1/jk) m̂·∇p per unit modal velocity. `st` must hold Pback/Ubk.
// `modeWeight` (nullable; one entry per duct mode of the point's section) scales each duct mode's shape ψ_m in the axial
// terms. The disc closed form passes the Graf factors 2J1(x_m)/x_m here (MODEL §10); null leaves the evaluation unchanged.
bool evaluateInterior(const FrontPath::Impl& I, double omega, const BinSolution& st, const Vec3& pLocal,
                      const Vec3& axisLocal, std::vector<cplx>& pressure, std::vector<cplx>& gradient,
                      const std::vector<double>* modeWeight = nullptr);

// Field at a point inside the duct at bin `bin` (exact solve); implemented in solver.cpp. Returns false outside
// the stair-case. Outputs per structural mode: pressure and g = (1/jk) m̂·∇p per unit modal velocity.
bool solveInterior(const FrontPath::Impl& I, std::size_t bin, const Vec3& pLocal, const Vec3& axisLocal,
                   std::vector<cplx>& pressure, std::vector<cplx>& gradient);

}  // namespace bw::waveguide
