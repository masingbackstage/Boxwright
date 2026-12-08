#pragma once
// Slanted box (MODEL §5.6): the cross-section modes of Ω, the rear faces of the drivers on the finite-element interpolant, and
// the prism mode list. Internal to the cavity module. CavityModel uses these helpers when the layout is L4x12Slant.
#include <vector>

#include "boxwright/cavity/crosssection.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "impl.hpp"

namespace bw::cavity::prism {

// Rear face of one driver in the internal frame (MODEL §5.1, §5.6.3): centre C_in = C − t_b·n̂ and the unit tangent t̂ of the
// baffle in (y', z'). The rear disk spans x̂ and t̂.
struct RearFrame {
    double x = 0.0, y = 0.0, z = 0.0;  // coordinates of C_in in the internal frame, m
    double ty = 1.0, tz = 0.0;         // t̂ in the (y', z') plane
};
// Frame of a driver placed at (d.x, d.y) on the front face. The upper half (y ≥ H/2) is the tilted plane of §5.6.1 with
// n̂ = (0, sinθ, cosθ) and t̂ = (0, cosθ, −sinθ); the lower half is the vertical plane with n̂ = ẑ and t̂ = ŷ (§5.6.3).
RearFrame rearFrame(const CabinetConfig& c, const DriverPlacement& d);

// Cross-section modes of Ω (MODEL §5.6.2), with the mesh that carries them.
struct CrossModes {
    SlantSection section;                  // Ω and its geometry
    SectionMesh mesh;                      // P2 mesh of Ω, element edge at most λ₁/5
    std::vector<double> kappa;             // κ_m, m⁻¹, ascending; κ_0 = 0
    std::vector<std::vector<double>> phi;  // Φ_m at every P2 node, normalised so that ∫Φ_m² dA = A_Ω
    std::vector<double> boundary;          // ∮_∂Ω Φ_m² ds (MODEL §5.6.4)
};
// Meshes Ω with the target edge λ₁/5, λ₁ = c/f₁ (§5.6.2), and, if `solve`, computes every mode with κ < κ_max = 2πf₁/c. Without
// `solve` only the constant mode is returned, which is all that the lumped compliance (enableModes = false) needs.
CrossModes buildCrossModes(const CabinetConfig& c, double c0, double fTrunc, bool solve);

// Retained slanted-box modes (MODEL §5.6.2): every (n_x, m) with f_nm < fMax, plus (0, 0), sorted by (frequency, n_x, m), with
// f = (c/2π)·√(κ_m² + (n_xπ/L_x)²).
std::vector<ModeIndex> enumeratePrismModes(const CrossModes& cm, double Lx, double c0, double fMax);

// Disk quadrature of a rear face (MODEL §5.2 quadrature, §5.6.3): the points of the disk with their x' and weights, the weights
// summing to 1, so that a disk mean is Σ w·f.
struct DiskSamples {
    std::vector<double> x;          // x' of each point, m
    std::vector<double> w;          // weights, Σ w = 1
    std::vector<SectionPoint> at;   // the located point of Ω (triangle and barycentric coordinates)
};
// nr Gauss–Legendre nodes in r and nt trapezoid nodes in the azimuth, as in MODEL §5.2. Throws std::invalid_argument if a point
// lies outside Ω, which the admissibility check of §5.6.7(v) excludes.
DiskSamples sampleRearDisk(const CrossModes& cm, const RearFrame& f, double a, int nr, int nt);

// Values of a P2 nodal field at each disk point.
std::vector<double> sampleNodal(const CrossModes& cm, const std::vector<double>& nodal, const DiskSamples& ds);

// Disk mean of cos(n_x π x'/L_x)·Φ, from the sampled values of Φ: the slanted-box Ψ̄ of §5.6.3.
double diskMeanMode(const DiskSamples& ds, const std::vector<double>& values, int nx, double Lx);

} // namespace bw::cavity::prism
