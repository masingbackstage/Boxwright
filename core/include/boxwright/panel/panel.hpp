#pragma once
// Panels (phase 4, MODEL.md §9): the six walls of the box as orthotropic Kirchhoff plates coupled to the cavity (§9.2),
// radiating to the microphone (§9.4). Active only with ModelOptions::enablePanels.
#include <vector>

#include "boxwright/config/cabinet_config.hpp"

namespace bw::panel {

enum class WallId : int { Baffle = 0, Back, Left, Right, Bottom, Top };
inline constexpr int kWallCount = 6;

// A circular cutout (a driver opening, MODEL §9.1), in plate coordinates (u, v) of its wall.
struct DiskCutout {
    double u = 0, v = 0;   // centre, m
    double radius = 0;     // m
};
// A rectangular opening (half-open back, MODEL §9.1), in plate coordinates.
struct RectCutout {
    double u0 = 0, u1 = 0, v0 = 0, v1 = 0;  // m
};

// Everything the Ritz analysis of one wall needs (MODEL §9.0–§9.3). The surface mass and loss already include the
// tolex term (§9.3) when the cabinet is covered.
struct PlateSpec {
    WallId wall = WallId::Baffle;         // which wall of the cabinet this plate is (§9.0)
    double a = 0, b = 0;                  // plate size along u and v, m (the cavity face of the wall, §9.0)
    double h = 0;                         // thickness, m
    double youngsAlong = 0;               // E_x, Pa (face grain)
    double youngsAcross = 0;              // E_y, Pa
    double shearModulus = 0;              // G_xy, Pa
    double poisson = 0;                   // ν_xy
    double surfaceMass = 0;               // m_s = ρh + m_tolex, kg/m² (§9.3)
    double lossFactor = 0;                // η_k = η_mat + Δη_tolex (§9.3)
    PanelBoundary boundary = PanelBoundary::SimplySupported;
    std::vector<DiskCutout> disks;
    std::vector<RectCutout> rects;
};

// A point of a signed quadrature: Σ_q weight_q·f(u_q, v_q) approximates ∫_{plate∖cut} f dA (MODEL §9.1). The weights
// are positive over the plate and negative over the cutouts, which are subtracted.
struct QuadPoint {
    double u = 0, v = 0, weight = 0;
};

// One-dimensional basis of the Ritz product (MODEL §9.1): sin(pπs/L) when simply supported, or the clamped beam
// function X_p(s) of Blevins (1979) when clamped. The clamped set uses the six roots of constants.hpp.
class BeamBasis {
public:
    BeamBasis(PanelBoundary bc, double length, int count);
    int count() const { return count_; }
    // Value and first and second derivatives of function p at s ∈ [0, L].
    void eval(int p, double s, double& value, double& d1, double& d2) const;
private:
    PanelBoundary bc_;
    double length_;
    int count_;
    std::vector<double> k_;      // SS: (p+1)π/L; clamped: β_p
    std::vector<double> sigma_;  // clamped: σ_p (MODEL §9.1), 0 for SS
};

// Ritz modes of one plate (MODEL §9.1): frequencies ω_k (ascending) and mass-normalised shapes w_k(u, v) with
// ∫_{plate∖cut} m_s w_k² dA = 1. Cutouts enter the integrals exactly over the rectangle and by polar quadrature over each
// circular cutout, which is subtracted (MODEL §9.1). The result is a Rayleigh–Ritz upper bound for the perforated plate.
class PlateModes {
public:
    // Throws std::invalid_argument for a non-positive size, thickness, modulus or mass, or a cutout not inside the plate.
    explicit PlateModes(const PlateSpec& spec);

    const PlateSpec& spec() const { return spec_; }
    int numModes() const { return static_cast<int>(omega_.size()); }
    double omega(int k) const { return omega_[static_cast<std::size_t>(k)]; }     // rad/s
    double frequency(int k) const;                                                   // Hz
    double eta(int k) const { return spec_.lossFactor; }
    // Mass-normalised mode k at (u, v), with u ∈ [0, a] and v ∈ [0, b].
    double shape(int k, double u, double v) const;
    // Signed quadrature over the plate minus cutouts (MODEL §9.1), used by the coupling integrals of §9.2.
    const std::vector<QuadPoint>& quadrature() const { return quad_; }

private:
    PlateSpec spec_;
    int nb_ = 0;                          // N_b beam functions per direction
    BeamBasis bu_, bv_;
    std::vector<double> omega_;           // rad/s, ascending
    std::vector<double> coeff_;           // (N_b²)×(N_b²) row-major: coeff_[index·N + k], index = p·N_b + q
    std::vector<QuadPoint> quad_;
};

// The walls of a cabinet as plates (MODEL §9.0), in WallId order. A fully open back has no back plate and is omitted.
// Lx, Ly, Lz are the internal cavity dimensions (§5.1). Each plate carries its cavity-face size, thickness, material with
// the tolex term (§9.3), boundary condition and cutouts (§9.1). Throws std::invalid_argument for an unknown material.
std::vector<PlateSpec> wallSpecs(const CabinetConfig& c, double Lx, double Ly, double Lz);

} // namespace bw::panel
