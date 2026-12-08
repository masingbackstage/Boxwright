#pragma once
// Private state of CavityModel (MODEL.md §5). Shared by the cavity .cpp files only; not installed.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/cavity/detail.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"

namespace bw::cavity {

// Empirical constants of this module. They sit here rather than in physics/constants.hpp because that
// file is owned by another module; every value cites its source.
namespace tuning {
// Model constants live in physics/constants.hpp (MODEL §5.2–§5.4); aliased here for the cavity code.
inline constexpr double kFillRelaxationHz = constants::kFillRelaxationHz;
inline constexpr double kNominalLiningHz = constants::kNominalLiningHz;
inline constexpr double kSwitchMinHz = constants::kCavitySwitchMinHz;
inline constexpr double kSwitchMaxHz = constants::kCavitySwitchMaxHz;
inline constexpr double kSwitchModeCount = constants::kCavitySwitchModeCount;
// Lowest ω used by rearImpedance (rad/s): numerical guard, the lumped compliance 1/(jωC) is singular at DC.
inline constexpr double kMinOmega = kTwoPi * 0.01;
} // namespace tuning

// Analytic rigid-wall mode index (MODEL §5.2). Frequencies are f = (c/2)·√((nx/Lx)²+(ny/Ly)²+(nz/Lz)²).
struct ModeIndex {
    int nx = 0, ny = 0, nz = 0;
    double frequency = 0.0;  // Hz
    int crossMode = -1;      // slanted box: cross-section mode index m (MODEL §5.6.2); −1 for a rectangular mode
};

// All modes with frequency < fMax, sorted by (frequency, nx, ny, nz); (0,0,0) first. Deterministic.
std::vector<ModeIndex> enumerateModes(double Lx, double Ly, double Lz, double c, double fMax);

struct CavityModel::Impl {
    Air air;
    CavityOptions opt;
    InternalGeometry geo;
    // Slanted box (MODEL §5.6): the modes are cos(n_x π x'/L_x)·Φ_m over the cross-section Ω, and the decay uses the
    // prism damping of §5.6.4. Named `slanted`, not `prism`, so that `prism::` names the helpers of prism.hpp.
    bool slanted = false;

    int nDrv = 0;        // driver rear faces
    int nPatch = 0;      // opening patches (0 for a closed box)
    int nPort = 0;       // nDrv + nPatch; drivers come first in every port-indexed array

    // Driver rear faces (MODEL §5.1): disk radius a = √(Sd/π), centres in the internal frame.
    double drvA = 0.0;
    std::vector<double> drvX, drvY;     // m
    std::vector<double> drvDist;        // nDrv×nDrv, centre distances, m
    std::vector<bool> frontLoaded;      // effective mounting is FrontLoaded (MODEL §4.3)
    double ductLength = 0.0;            // t_b, m
    double ductRadius = 0.0;            // a_cut, m

    // Switch frequency (Hz). Every back type uses one construction (MODEL §5.4, §5.5): modal weights (1 − r) and a
    // causal continuum above f_switch/√2 over every port, drivers and opening patches. There is no blend.
    double fSwitch = 0.0;

    // Losses (MODEL §5.3). Lining is uniform over every wall with fraction `coverage`.
    bool lined = false;
    double liningD = 0.0, sigma = 0.0, coverage = 0.0;
    double openArea = 0.0;              // m², clamped to the internal back face; 0 for a closed box
    double fillPhi = 0.0;               // φ_f, fraction of V_net filled with fibre (MODEL §5.3)

    // Retained modes, sorted; index 0 is (0,0,0). Arrays are indexed by mode.
    std::vector<ModeInfo> modeInfo;
    std::vector<double> omegaN;         // ω_n, rad/s
    std::vector<double> lambdaN;        // Λ_n (MODEL §5.2)
    // Modal weight of each retained mode: 1 − r(f_n) (MODEL §5.4), every back type. Index 0 is 1.
    std::vector<double> modeWeight;
    int nModes1 = 0;                    // number of non-zero retained modes

    // Per non-zero retained mode n = 1…nModes1, stored at index n−1 so that the modal sums read contiguous arrays:
    // ω_n², 2δ_n and the closed-box modal weight (MODEL §5.2–§5.4). Filled once at construction.
    std::vector<double> modeWn2, modeTwoDelta, modeWt;

    // Mode products for every port pair a ≤ b and non-zero mode n, mode-major:
    //   pairData[(n−1)·nPairs + tri(a,b)] = ψ̄_{n,a}·ψ̄_{n,b} / Λ_n,   nPairs = nPort(nPort+1)/2   (MODEL §5.2, §5.5)
    // Mode-major, so that the modal sums update all pairs of one mode contiguously (evaluate.cpp).
    std::vector<double> pairData;
    std::vector<double> psiBar;         // M×nPort mode means ψ̄_nj (index n·nPort + j), kept for the panel coupling (MODEL §9.2)

    // Truncation residual mass M_res (MODEL §5.2, §5.5), nPort×nPort, kg/m⁴ (Pa·s²/m³).
    std::vector<double> resMass;

    // Causal continuum above f_switch/√2 (MODEL §5.4) over every port pair (§5.5), with modes enabled.
    //   Z_cont,ab(s) = Σ_k [p_k,ab·I0_k(s) + q_k,ab·I1_k(s)] + s·tail_ab,  with h = r·ρ linear on panel k.
    bool hasContinuum = false;          // continuum active (modes enabled, every back type)
    double omegaMax = 0.0;              // Ω_max = 2π·sampleRateHz, rad/s
    std::vector<double> contEdge;       // P+1 panel edges, rad/s (empty when the crossover lies above Ω_max)
    std::vector<double> contDecay;      // P panel damping δ_k, 1/s, at each panel's geometric centre
    std::vector<double> contP, contQ;   // nPairs×P, index k·nPairs + tri (panel-major: the pair loop is contiguous): h(ω') = p + q·ω' on panel k
    std::vector<double> contTail;       // nPairs: tail mass h(Ω_max)/Ω_max, kg/m⁴ (constant ρ above Ω_max)
    std::vector<double> contStatic;     // nPairs: ∫₀^∞ r ρ_ij/ω'² dω' including the tail, kg/m⁴ (residual)

    // Opening patches (MODEL §5.5), internal-frame centres on the back face z' = Lz.
    std::vector<OpeningPatch> patches;  // cabinet frame, for the UI
    std::vector<double> patchX, patchY; // internal frame, m
    double patchW = 0.0, patchH = 0.0;  // patch size, m
    // Half-open back: the opening is cut through the back panel, so each patch is a short neck of length
    // t_back between the cavity and the outside (MODEL §5.5). Lumped plane-wave mass ρ·t_back/S_patch, valid
    // while k·t_back ≪ 1 (12 mm → 4.5 kHz for kL = 1, above f_open for any practical patch size). Viscous
    // losses in the neck are neglected (they matter only for sub-millimetre slots). 0 for a fully open back.
    double neckLength = 0.0;            // m
    std::vector<double> patchDist;      // nPatch×nPatch centre distances, m

    // Index of the unordered port pair {a, b} in the triangular pair arrays.
    std::size_t tri(int a, int b) const;

    // Lining-dependent wall admittance (MODEL §5.3): Re β for the modal damping and the continuum damping, at
    // frequency f_eval. Absorption does not enter the diffuse resistance (MODEL §5.4), so no α is needed here.
    double reBeta(double fEval) const;

    // Modal damping δ_n of one mode at its rigid-wall frequency (MODEL §5.3); (0,0,0) evaluates the
    // lining at the nominal frequency instead.
    double decay(int nx, int ny, int nz, double frequency) const;

    // Modal damping of a slanted-box mode (MODEL §5.6.4): δ_n = c·Reβ/(2V_box)·[2ε_nx A_Ω + L_x·∮Φ_m² ds], plus the lining
    // at the nominal frequency for the zero mode, as in decay(). `boundary` is ∮Φ_m² ds of the cross-section mode.
    double decayPrism(int nx, double boundary, bool zero, double frequency) const;

    // Port-indexed admittance-free matrix G (NP×NP, row-major): modal Green's function with the n = 0 term
    // on the net volume and the truncation residual (MODEL §5.2, §5.5). Symmetric by construction.
    void portMatrix(double omega, std::vector<cplx>& G) const;

    // Full port matrix (NP×NP): portMatrix plus the causal continuum over every port pair (MODEL §5.4, §5.5).
    void fullPortMatrix(double omega, std::vector<cplx>& G) const;

    // Patch transfer X = (G_pp + Z_rad)⁻¹ G_pd (nPatch×nDrv): outward patch volume velocity per unit
    // driver volume velocity (MODEL §5.5). `G` is the full port matrix from fullPortMatrix at the same ω.
    // Returns false if the patch system is singular.
    bool patchTransfer(double omega, const std::vector<cplx>& G, std::vector<cplx>& X) const;

    // Driver rear impedance (nDrv×nDrv) before the duct: G itself for a closed box, otherwise its Schur complement
    // over the opening patches (MODEL §5.5).
    // Xout (optional) receives the patch transfer of this port network: zero if the patch system is singular, empty for a
    // closed box. The engine caches it with Z^rear (MODEL §5.5); nullptr gives the driver impedance alone.
    void modalCavity(double omega, std::vector<cplx>& Z, std::vector<cplx>* Xout) const;

    // Transforms the cavity impedance seen at the inner baffle face into the impedance at the cone rear
    // faces through the front-loaded duct two-ports (MODEL §4.3). In place.
    void applyDucts(double omega, std::vector<cplx>& Z) const;

    // Diffuse resistances ρ_ab(f) = (2/π)·Re Z^diff_ab(f) for every port pair (tri index), Pa·s/m³ (MODEL §5.4, §5.5).
    void diffuseResistances(double f, std::vector<double>& rho) const;

    // Adds the causal continuum to the NP×NP port matrix Z (MODEL §5.4, §5.5).
    void addContinuum(double omega, std::vector<cplx>& Z) const;

    // Crossover weight r(f) = clamp(0.5 + log2(f/f_switch), 0, 1), linear in log f over one octave (MODEL §5.4).
    double crossoverWeight(double f) const { return std::clamp(0.5 + std::log2(f / fSwitch), 0.0, 1.0); }
};

} // namespace bw::cavity
