#pragma once
// INTERNAL to the structure module (not public API). Axisymmetric thin-shell finite-element kernel for
// the cone / dust cap / surround (MODEL.md §3.2). Also used by tests/structure through the test hook
// buildAndSolve(), which builds degenerate geometries (flat annulus) without any speaker preset.
//
// Kinematics (Kirchhoff–Love thin shell, no transverse shear, straight generator in each element):
//   Meridian unit tangent t = (cosψ, sinψ) and FORWARD unit normal n = (−sinψ, cosψ) in the (r, z) plane.
//   ψ is measured from the RADIAL direction toward +z: ψ = 0 for a flat disc, ψ = 90° for a cylinder.
//   Mid-surface displacement D = u·t + w·n (u meridional, w forward normal); hoop displacement is zero.
//   Strains (Grafton & Strome 1963, in the convention of Zienkiewicz & Taylor vol. 2, axisymmetric shells,
//   written here for ψ and the forward normal):
//     ε_s = du/ds,            ε_θ = (u·cosψ − w·sinψ)/r,
//     κ_s = −d²w/ds²,         κ_θ = −(cosψ/r)·dw/ds,
//   with fibre coordinate ζ along +n: ε(ζ) = ε⁰ + ζ·κ. Flipping the sign of all κ leaves K unchanged,
//   but the SAME ζ must be used for κ_s and κ_θ (they are derived from one rotation of the normal).
//   For ψ = 0 these reduce to the classical axisymmetric plate relations κ_r = −w'', κ_θ = −w'/r.
// Element DOFs: u linear in ξ = s/L, w cubic Hermite with nodal slopes β = dw/ds (the rotation DOF).
// Global nodal DOFs are (d_r, d_z, β): radial, axial displacement and the rotation of the meridian.
// Using one rotation per NODE (not per element) lets elements meet at kinked junctions (dust-cap base,
// rim) without extra constraints.
// Constitutive (plane stress, isotropic, MODEL §3.2):
//   D_m = Et/(1−ν²)·[[1,ν],[ν,1]]   on (ε_s, ε_θ),
//   D_b = Et³/(12(1−ν²))·[[1,ν],[ν,1]] on (κ_s, κ_θ),   no membrane–bending coupling (midplane symmetry).
// Hysteretic loss: complex stiffness K(1 + jη) ⇒ K_I,e = η_region·K_e (the same operator, scaled).
// Mass: consistent, ρt∫(Nᵀ N)·2πr ds over u and the Hermite w-field (rotary inertia neglected, but the
// slope DOFs still carry translational inertia through the Hermite functions).
// Quadrature: 4-point Gauss on each element (MODEL §3.2). The hoop terms contain 1/r; at the apex element
// the integrands are polynomial after the u(0)=0 and β(0)=0 symmetry conditions, so Gauss is exact there.
#include <cstddef>
#include <memory>
#include <vector>

namespace bw::structure::fe {

struct Material {
    double E = 0;        // Young's modulus, Pa
    double rho = 0;      // density, kg/m³
    double t = 0;        // thickness, m
    double nu = 0.3;     // Poisson ratio
    double eta = 0;      // hysteretic loss factor η (complex modulus E(1+jη))
};

// Meridian mesh in the local speaker frame (r = radial, z = axial). Element e runs from node a[e] to node b[e];
// the orientation fixes the local (t, n) frame, and is the outward (apex → rim) direction for front elements.
struct Mesh {
    std::vector<double> r, z;   // node coordinates, m
    std::vector<int> a, b;      // element end nodes
    std::vector<int> region;    // index into materials
    std::vector<char> front;    // 1: front-radiating (sampled for the radiation model), 0: structure only
    std::vector<Material> materials;
    int apex = -1;              // node on the axis: d_r = 0 and β = 0 (symmetry)
    int outer = -1;             // surround outer edge: d_r = 0 and β = 0 (frame clamps it radially/rotationally)
    int neck = -1;              // voice-coil node: lumped mass m_vc and spider spring k_sp act on d_z
};

struct Boundary {
    bool clampOuterAxial = false;  // test hook only: also clamp d_z at the outer node (flat plate test)
    double outerSpring = 0.0;      // k_su, N/m: axial spring to the frame at the outer node (MODEL §3.2)
    double outerSpringEta = 0.0;   // loss factor of the surround spring (surround material η)
    double neckSpring = 0.0;       // k_sp, N/m: axial spider spring at the neck (lossless in K_I)
};

struct ModalSolution {
    std::vector<double> omega;              // rad/s, ascending, every constrained eigenpair below omegaMax
    std::vector<std::vector<double>> dof;   // [mode][3·node + k], k = 0: d_r, 1: d_z, 2: β; φᵀMφ = 1
    std::vector<double> lossFactor;         // η_n = φᵀK_Iφ / φᵀKφ
};

// 4-point Gauss–Legendre rule on [0,1] (ξ nodes and weights summing to 1). Shared by assembly and sampling.
inline constexpr int kGaussPoints = 4;
inline constexpr double kGaussXi[kGaussPoints] = {0.0694318442029737, 0.3300094782075719,
                                                  0.6699905217924281, 0.9305681557970263};
inline constexpr double kGaussWeight[kGaussPoints] = {0.1739274225687269, 0.3260725774312731,
                                                      0.3260725774312731, 0.1739274225687269};

// Element geometry shared by the assembly and the sampling code.
struct ElementGeometry {
    double L = 0;   // length, m
    double c = 1;   // cosψ = dr/L  (also the forward normal's z-component)
    double s = 0;   // sinψ = dz/L
};
ElementGeometry elementGeometry(const Mesh& mesh, int e);

// Element displacement at local coordinate ξ ∈ [0,1] from a global DOF vector (layout as ModalSolution::dof):
//   u = meridional, w = forward-normal displacement (normalDisp of MODEL §3.4).
void elementDisplacement(const Mesh& mesh, int e, double xi, const std::vector<double>& dof,
                         double& u, double& w);

// Assembled, partitioned system: K (with springs), K_I (hysteretic part), M (shell mass, no neck mass),
// with constrained DOFs removed. Factorisation is lazy and reused by the inverse-iteration helpers.
class ShellSystem {
public:
    ShellSystem(const Mesh& mesh, const Boundary& bc);
    ~ShellSystem();
    ShellSystem(ShellSystem&&) noexcept;
    ShellSystem& operator=(ShellSystem&&) noexcept;
    ShellSystem(const ShellSystem&) = delete;
    ShellSystem& operator=(const ShellSystem&) = delete;

    // Static axial compliance at the neck under a unit axial force (m/N). Infinite if the structure can
    // translate freely (returns +inf). Uses the factorisation of K.
    double neckCompliance() const;

    // Effective mass of the lowest mode, φᵀ(M + m_vc·e_neck e_neckᵀ)φ with φ_neck = 1, by inverse iteration
    // on K (factor reused across calls). Returns the effective mass and writes the normalised mode into
    // `shapeOut` (full DOF layout, φ_neck = 1).
    double lowestModeEffectiveMass(double neckMass, std::vector<double>& shapeOut);

    // All eigenpairs of K φ = ω² M φ with ω < omegaMax, M including neckMass. Dense generalized solver.
    ModalSolution solve(double neckMass, double omegaMax) const;

    // Mass inner product aᵀ(M + neckMass·e_neck e_neckᵀ)b over full DOF vectors (layout of ModalSolution::dof).
    // Lets tests verify M-orthogonality of computed modes without exposing the matrices.
    double massInner(const std::vector<double>& a, const std::vector<double>& b, double neckMass) const;

    int numDofs() const;            // full DOF count 3·nodes
    const Mesh& mesh() const;

    struct Impl;                    // defined in shell_fe.cpp (public only so file-local helpers can use it)
private:
    std::unique_ptr<Impl> impl_;
};

// Test hook (tests/structure): build a mesh + boundary and solve it up to omegaMax.
struct MeshSpec {
    Mesh mesh;
    Boundary bc;
    double omegaMax = 0;
};
ModalSolution buildAndSolve(const MeshSpec& spec);

// Test geometry: a flat circular plate of radius `radius` meshed with `elements` uniform elements from the
// axis (apex node) to the clamped rim. Single homogeneous material, no springs, no neck mass.
MeshSpec makeFlatClampedPlate(double radius, const Material& mat, int elements);

} // namespace bw::structure::fe
