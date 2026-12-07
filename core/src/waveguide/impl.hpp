#pragma once
// Private implementation of FrontPath (MODEL.md §4.1, §4.2, §4.4). Shared by geometry.cpp, junction.cpp,
// solver.cpp, frontpath.cpp and webster.cpp. Not part of the public API.
//
// Conventions (MODEL §0): e^{+jωt}; forward (toward the listener) waves carry e^{−jk_m z}; z increases toward
// the listener; Im k_m ≤ 0.
//  * Modal state at a plane: P (pressure amplitudes, Pa) and U (volume-flow amplitudes, m³/s), each N×M with
//    column j = structural mode j driven at unit modal velocity. U_m = ∫ u ψ_m dS, i.e. u = Σ_m (U_m/S) ψ_m.
//  * Section modes ψ_m(r) = J0(α_m r/R)/J0(α_m) (ψ_0 = 1), (1/S)∫ψ_m ψ_n dS = δ_mn, S = πR², α_m = zeros of J1.
//  * A radiator sample i with volume displacement Q_{i,j} = normalDisp_{j,i}·dS_i injects the flow
//    Q_{i,j}·ψ_m(r_i) per unit modal velocity of structural mode j into the WIDE side of its junction.
//  * F = −Zf·a: the fluid force on the structural modes; Zf = Σ_p Src_p^T · P_wide(p) (reciprocal, symmetric).
#include <Eigen/Dense>
#include <algorithm>
#include <cstddef>
#include <vector>
#include "boxwright/waveguide/waveguide.hpp"
#include "detail.hpp"

namespace bw::waveguide {

using CMat = Eigen::Matrix<cplx, Eigen::Dynamic, Eigen::Dynamic>;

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

// Junction at plane p (MODEL §4.2 step 3). Plane 0 = flattened cap (source only). Plane p in 1..P−1 joins
// section p−1 (back) and section p (front). Plane P = aperture (neither junction nor source).
struct Junction {
    bool hasJunction = false;  // p in 1..P−1
    bool expanding = true;     // back radius ≤ front radius (the front side is the wide one)
    bool wideIsBack = false;   // contracting steps: the wide side is the back section
    // Expanding (back narrow): A_nm = (1/S_b)∫_{disk b} ψ^b_n ψ^f_m, so that P_b = A P_f and U_f = Aᵀ U_b + Src.
    // Contracting (front narrow): B_nm = (1/S_f)∫_{disk f} ψ^f_n ψ^b_m, so that P_f = B P_b and U_b = Bᵀ U_f + Src.
    // Stored Nmax×Nmax; identity when the two radii are equal.
    CMat M;
    CMat Src;                  // Nmax×M source projection Σ_i sign·Q_{i,j} ψ^wide_m(r_i) on the wide side
    bool hasSource = false;
};

// One constant-count segment of the MODEL §4.2 duct-mode rule (frontpath.cpp). Its anchors are solved with the
// segment's own count N, so the interpolant of a bin never straddles a count change: the exact solution jumps there.
struct AnchorSegment {
    double fLo = 0.0, fHi = 0.0;   // frequency span of the segment (Hz); fHi = ∞ for the last
    int N = 0;                     // duct-mode count of the segment
    int j0 = 0, j1 = -1;           // stored anchor indices j0…j1 (j0 = 0 whenever negative taps occur)
    std::vector<CMat> zf;          // per anchor (index j − j0): M×M front load (N·s/m), delay removed
    std::vector<CMat> t;           // per anchor: Nmax×M aperture transfer per unit modal velocity, delay removed
};

struct FrontPath::Impl {
    FrontPathGeometry geom;
    WaveguideOptions opt;
    Air air;
    FrequencyGrid grid;
    int M = 0;     // structural modes
    int Nmax = 0;  // duct modes, capped by opt.maxModes
    Wall wall;
    std::vector<Junction> planes;  // size P+1
    std::vector<double> alpha;     // α_m, m < Nmax
    std::vector<double> J0alpha;   // J0(α_m), m < Nmax
    double tauS = 0.0;             // transit delay removed before interpolation (s)
    // Absolute anchors (MODEL §4.2): exact solves at f_j = j·anchorHz for j = 0…anchorMax. j = 0 is the DC
    // anchor (Zf = 0, T = Re T(f_lo)). Stored with the transit delay removed, A_j = X(f_j)·e^{+jω_j τ_s}. Negative
    // indices use the Hermitian symmetry X(−f) = X(f)* of real impulse responses.
    double anchorHz = 20.0;        // Δf_a
    int taps = 12;                 // L (even), Kaiser-windowed sinc taps per bin
    double beta = 8.0;             // Kaiser β
    double i0Beta = 1.0;           // I0(β)
    int anchorMax = 0;            // largest anchor index j
    double anchorFmax = 0.0;      // fMax covered by the anchors (Hz)
    std::vector<AnchorSegment> segs;  // constant-count segments of the anchors, ascending in frequency
    // Per duct-mode count N (index N): inverse of each contracting junction block, by plane. The block depends on the
    // geometry and N only, so it is inverted once (frontpath.cpp) and reused by every anchor solve (solver.cpp).
    std::vector<std::vector<CMat>> contractingInv;
    // Bound grid (bindGrid): `grid` is the bound grid; per bin its segment, first tap index and L kernel weights.
    bool bound = false;
    std::vector<int> binSeg;       // per bin: index into segs
    std::vector<int> tap0;         // per bin
    std::vector<double> tapW;      // K×L, row-major
    double cavityHz = 0.0;         // MODEL §4.4 front-cavity resonance (0 if none), computed at bindGrid
};

// Full solution at one bin, exact (no decimation). `Pback`/`Ubk` hold the back-face state of every section
// (N×M), used by interiorField.
struct BinSolution {
    int N = 0;
    CMat Zf;  // M×M
    CMat T;   // N×M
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
void buildPlanes(FrontPath::Impl& I, const std::vector<RadiatorSample>& samples);

// MODEL §4.2 duct-mode count from the number of propagating modes: clamp(propagating + extraEvanescent, 3, Nmax).
// The floor of 3 yields to the cap Nmax, so maxModes = 1 gives the single plane-mode reference (cylinder test).
inline int modeCount(int propagating, int extraEvanescent, int Nmax) {
    return std::min(Nmax, std::max(3, propagating + extraEvanescent));
}

// Number of duct modes N_b at angular frequency ω (MODEL §4.2: propagating modes + extraEvanescent, clamped to
// [3, Nmax]). It steps at each duct cutoff (see solver.cpp). modesAtBin is the grid-bin form.
int modesAtOmega(const FrontPath::Impl& I, double omega);
int modesAtBin(const FrontPath::Impl& I, std::size_t bin);

// Exact solve at angular frequency ω with N duct modes (solver.cpp). `wantState` also fills Pback/Ubk. ω = 0 leaves
// `out` empty. The count is an argument so that anchors can be solved with their segment's count (frontpath.cpp).
void solveAtOmega(const FrontPath::Impl& I, double omega, int N, BinSolution& out, bool wantState);
// Exact solve at a grid bin, with the MODEL §4.2 count of that bin.
void solveBin(const FrontPath::Impl& I, std::size_t bin, BinSolution& out, bool wantState);

// Interior field at a point from an already solved state (solver.cpp). Returns false outside the stair-case.
// Outputs per structural mode: pressure and g = (1/jk) m̂·∇p per unit modal velocity. `st` must hold Pback/Ubk.
bool evaluateInterior(const FrontPath::Impl& I, double omega, const BinSolution& st, const Vec3& pLocal,
                      const Vec3& axisLocal, std::vector<cplx>& pressure, std::vector<cplx>& gradient);

// Field at a point inside the duct at bin `bin` (exact solve); implemented in solver.cpp. Returns false outside
// the stair-case. Outputs per structural mode: pressure and g = (1/jk) m̂·∇p per unit modal velocity.
bool solveInterior(const FrontPath::Impl& I, std::size_t bin, const Vec3& pLocal, const Vec3& axisLocal,
                   std::vector<cplx>& pressure, std::vector<cplx>& gradient);

}  // namespace bw::waveguide
