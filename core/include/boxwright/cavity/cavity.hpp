#pragma once
// Enclosure interior (MODEL.md §5): rectangular modal Green's function with mutual coupling,
// lining/fill losses, truncation residual, diffuse-field rear load above f_switch, open/half-open
// back as radiating opening patches (multiport). The slanted box (MODEL §5.6, closed back) is a prism over
// the cross-section Ω with its own modes; it shares every other part of this model.
#include <string>
#include <vector>
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

namespace bw::cavity {

struct InternalGeometry {
    double Lx = 0, Ly = 0, Lz = 0;   // internal dimensions, m (MODEL §5.1): bounding box of the cross-section
    double Vbox = 0;                 // Lx·Ly·Lz (rectangle) or Lx·A_Ω (slanted box, §5.6.1), m³
    double Vnet = 0;                 // minus drivers' displacement and bracing, m³
    double surfaceArea = 0;          // internal surface, m² (§5.1; 2A_Ω + Lx·P_Ω for the slanted box, §5.6.1)
    double crossSectionArea = 0;     // A_Ω, m² (§5.6.1); Ly·Lz for the rectangle
    // Internal frame: x' = x - t_w, y' = y - t_w, z' measured from the INNER face of the baffle going
    // into the box (z' = 0 at baffle inner face, z' = Lz at back panel inner face).
};
InternalGeometry internalGeometry(const CabinetConfig& c);

struct ModeInfo {
    int nx = 0, ny = 0, nz = 0;      // rectangle indices; for the slanted box only nx is used (ny = nz = 0)
    double frequency = 0;            // Hz (rigid-wall)
    double decay = 0;                // δ_n, 1/s (MODEL §5.3, §5.6.4)
    int crossMode = -1;              // slanted box: index m of the cross-section mode Φ_m (MODEL §5.6.2); −1 otherwise
};

struct OpeningPatch {
    Vec3 centre;                     // cabinet frame (MODEL §0), on the back face plane z = -depth
    double width = 0, height = 0;    // m
};

struct CavityOptions {
    double switchHz = 0.0;           // 0 = auto: the 150-mode rule of MODEL §5.4 clamped to 0.8–5 kHz
    int maxModes = 600;
    int patchesX = 4, patchesY = 4;  // opening discretization (MODEL §5.5 default)
    bool enableModes = true;         // false → n = 0 (lumped compliance) only, used by test 1a
    bool enableLosses = true;        // false → δ = 0 (lossless), used by test 1a
    bool enableResidual = true;      // truncation residual mass (MODEL §5.2)
    double sampleRateHz = 48000.0;   // IR sample rate; the continuum integrates to Ω_max = 2π·sampleRateHz (MODEL §5.4)
};

// Panel coupling data (MODEL §9.2, additive). The closed-box modes that couple to the walls: n = 0 first, then the
// retained modes of §5.2 in order of frequency. Weights, decay and Λ_n are the cavity's own, so the coupling is
// consistent with rearImpedance().
struct CouplingMode {
    int nx = 0, ny = 0, nz = 0;
    double frequency = 0;         // Hz (rigid-wall); 0 for n = 0
    double decay = 0;             // δ_n, 1/s (§5.3)
    double weight = 1.0;          // w_n = 1 − r(f_n) (§5.4)
    double lambda = 1.0;          // Λ_n (§5.2)
    std::vector<double> psiBar;   // Ψ̄_nj: mean over the rear face of driver j (§5.2), j = 0..N−1
};
struct CouplingData {
    InternalGeometry geometry;    // Lx, Ly, Lz, Vbox (§5.1, §5.3)
    int numDrivers = 0;
    std::vector<CouplingMode> modes;
};

class CavityModel {
public:
    CavityModel(const CabinetConfig& c, const Air& air, const CavityOptions& opt);

    int numDrivers() const;
    const InternalGeometry& geometry() const;
    const std::vector<ModeInfo>& modes() const;      // sorted by frequency, includes (0,0,0)
    double compliance() const;                       // C_ab = V_eff/(ρc²) at low frequency (real part), m³/Pa
    double switchFrequency() const;                  // Hz

    // Acoustic impedance matrix seen by the drivers' REAR faces (N×N, row-major), Pa·s/m³:
    //   p_i = Σ_j Z_ij U_j,  U_j = volume velocity pushed INTO the cavity by driver j's rear face.
    // Every back type (MODEL §5.4, §5.5): modal sum with weights (1 − r), residual mass, and a causal continuum above
    // f_switch/√2 (the diffuse load, weighted by r), over the drivers and, for open/half-open backs, the opening
    // patches. The patches are eliminated by a Schur complement; there is no blend. With enableModes = false: n = 0
    // plus the full piston residual only.
    // For drivers whose effective mounting is FrontLoaded, a plane-wave duct of length t_b and radius
    // a_cut (the cutout) sits between the cone's rear face and the cavity (MODEL §4.3); it is included
    // here, so Z_ii is the impedance at the cone's rear face.
    void rearImpedance(double omega, std::vector<cplx>& Z) const;
    // The same, and for open/half-open backs also the patch transfer X = (G_pp + Z_rad)⁻¹ G_pd at the same ω (nPatch×N,
    // row-major, MODEL §5.5), from one port-matrix evaluation. X is empty for a closed box and zero where the patch system
    // is singular (no flow through the openings, as in openingVelocities).
    void rearImpedance(double omega, std::vector<cplx>& Z, std::vector<cplx>& X) const;
    // Outward patch volume velocities U_patch = X·U_drv (MODEL §5.5) for a transfer X from rearImpedance at the same ω.
    // X points to nPatch×N values and U holds the N driver volume velocities. Upatch is empty for a closed box.
    void patchVelocities(const cplx* X, const std::vector<cplx>& U, std::vector<cplx>& Upatch) const;

    // Open/half-open only: outward volume velocities of the opening patches for given driver rear
    // volume velocities U (N), at ω. Empty for closed boxes.
    const std::vector<OpeningPatch>& openingPatches() const;
    void openingVelocities(double omega, const std::vector<cplx>& U, std::vector<cplx>& Upatch) const;

    // For the UI and test 2: rigid-wall analytic mode frequency list (Hz), lowest n.
    std::vector<ModeInfo> lowestModes(int n) const;

    // Panel coupling (MODEL §9.2, additive). couplingData(f) holds the modes with f_n ≤ fMaxHz (n = 0 always).
    CouplingData couplingData(double fMaxHz) const;
    // Modal Green's functions G_n(ω) of §9.2 for that same set, in the same order. G_0 uses the complex V_eff of §5.3;
    // G_n = (ρc²/V_box)·w_n/Λ_n with w_n = jω·w_mode/(ω_n² − ω² + 2jδ_nω) (MODEL §5.2–§5.4).
    void modalGreen(double omega, double fMaxHz, std::vector<cplx>& G) const;
    // Rear impedance with the wall mouth correction ΔZ (N×N row-major; empty means none) added at the mouth: after the
    // continuum and the Schur elimination of the opening patches, before the duct two-port (MODEL §9.2, §5.5). With ΔZ
    // empty or zero the result is exactly rearImpedance(). Throws std::invalid_argument if ΔZ is non-empty and not N×N.
    void rearImpedanceWithMouthCorrection(double omega, const std::vector<cplx>& dZ, std::vector<cplx>& Z) const;
    // The same, and the patch transfer X of the same evaluation, as rearImpedance(ω, Z, X) gives it (additive, MODEL §5.5).
    void rearImpedanceWithMouthCorrection(double omega, const std::vector<cplx>& dZ, std::vector<cplx>& Z,
                                          std::vector<cplx>& X) const;
    // Mouth volume velocities U (N) driven by the cone back volume velocities Q (N): U = (C_d Z_mouth + D_d)⁻¹(−Q) with
    // the duct coefficients of §4.3 and Z_mouth as above (MODEL §9.2). Rear-loaded drivers give U = −Q.
    void mouthVolumeVelocities(double omega, const std::vector<cplx>& dZ, const std::vector<cplx>& Q,
                               std::vector<cplx>& U) const;

    struct Impl;
    ~CavityModel();
    CavityModel(CavityModel&&) noexcept;
    CavityModel& operator=(CavityModel&&) noexcept;
private:
    Impl* impl_;
};

// Miki (1990) porous layer model (MODEL §5.3), e^{jωt}. Returns characteristic impedance (Pa·s/m)
// and complex wavenumber (1/m). `inRange` false if f/σ outside [0.01, 1] (value is then clamped).
struct PorousProps { cplx Zc; cplx kc; bool inRange; };
PorousProps mikiPorous(double frequency, double flowResistivity, const Air& air);
// Surface impedance of a porous layer of thickness d on a rigid backing: Z_s = -j Z_c cot(k_c d).
cplx porousLayerSurfaceImpedance(double frequency, double flowResistivity, double thickness, const Air& air);

} // namespace bw::cavity
