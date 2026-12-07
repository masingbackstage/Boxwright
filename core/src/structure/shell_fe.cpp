// Axisymmetric conical-frustum thin-shell kernel (MODEL §3.2). See shell_fe.hpp for the kinematic convention.
#include "shell_fe.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <limits>
#include <numbers>

namespace bw::structure::fe {
namespace {

using Row6 = Eigen::Matrix<double, 1, 6>;
using Col6 = Eigen::Matrix<double, 6, 1>;
using Mat6 = Eigen::Matrix<double, 6, 6>;
using Strain4x6 = Eigen::Matrix<double, 4, 6>;
using Mat4 = Eigen::Matrix<double, 4, 4>;

// Shape information at local coordinate ξ for the element DOF order [u_i, w_i, β_i, u_j, w_j, β_j]:
//   u(ξ) = Nu·q,  w(ξ) = Hw·q,  dw/dξ = Hw1·q,  d²w/dξ² = Hw2·q.
// Cubic Hermite functions with nodal slopes in physical units (the L factors make β = dw/ds).
struct ShapeRows {
    Row6 Nu, Hw, Hw1, Hw2;
};

ShapeRows shapeRows(double xi, double L) {
    const double x = xi, x2 = x * x, x3 = x2 * x;
    const double H1 = 1.0 - 3.0 * x2 + 2.0 * x3, H2 = x - 2.0 * x2 + x3;
    const double H3 = 3.0 * x2 - 2.0 * x3, H4 = -x2 + x3;
    const double d1 = -6.0 * x + 6.0 * x2, d2 = 1.0 - 4.0 * x + 3.0 * x2;
    const double d3 = 6.0 * x - 6.0 * x2, d4 = -2.0 * x + 3.0 * x2;
    const double e1 = -6.0 + 12.0 * x, e2 = -4.0 + 6.0 * x;
    const double e3 = 6.0 - 12.0 * x, e4 = -2.0 + 6.0 * x;
    ShapeRows R;
    R.Nu << 1.0 - x, 0.0, 0.0, x, 0.0, 0.0;
    R.Hw << 0.0, H1, L * H2, 0.0, H3, L * H4;
    R.Hw1 << 0.0, d1, L * d2, 0.0, d3, L * d4;
    R.Hw2 << 0.0, e1, L * e2, 0.0, e3, L * e4;
    return R;
}

// Strain–displacement rows (ε_s, ε_θ, κ_s, κ_θ) at a Gauss point, MODEL §3.2 kinematics:
//   ε_s = du/ds = (u_j − u_i)/L            (straight generator: no meridional curvature term)
//   ε_θ = (u·cosψ − w·sinψ)/r              (hoop strain from the radial displacement)
//   κ_s = −d²w/ds²                          (bending, fibre coordinate ζ along the forward normal)
//   κ_θ = −(cosψ/r)·dw/ds                   (hoop curvature change of the surface of revolution)
Strain4x6 strainRows(const ShapeRows& R, double L, double c, double s, double r) {
    Strain4x6 B;
    Row6 ds;
    ds << -1.0 / L, 0.0, 0.0, 1.0 / L, 0.0, 0.0;
    B.row(0) = ds;
    B.row(1) = (c / r) * R.Nu - (s / r) * R.Hw;
    B.row(2) = -(1.0 / (L * L)) * R.Hw2;
    B.row(3) = -(c / (r * L)) * R.Hw1;
    return B;
}

// Plane-stress constitutive matrix in the order (ε_s, ε_θ, κ_s, κ_θ). Membrane and bending blocks are
// uncoupled for a midplane-symmetric homogeneous shell.
Mat4 constitutive(const Material& m) {
    const double nu = m.nu;
    const double f = 1.0 / (1.0 - nu * nu);
    const double Am = m.E * m.t * f;                        // Et/(1−ν²)
    const double Ab = m.E * m.t * m.t * m.t * f / 12.0;     // Et³/(12(1−ν²))
    Mat4 D = Mat4::Zero();
    D(0, 0) = Am; D(0, 1) = nu * Am; D(1, 0) = nu * Am; D(1, 1) = Am;
    D(2, 2) = Ab; D(2, 3) = nu * Ab; D(3, 2) = nu * Ab; D(3, 3) = Ab;
    return D;
}

// Element stiffness and consistent mass in the local DOF order [u_i, w_i, β_i, u_j, w_j, β_j].
void elementMatrices(const Mesh& mesh, int e, const ElementGeometry& g, Mat6& Kl, Mat6& Ml) {
    const Material& mat = mesh.materials[static_cast<std::size_t>(mesh.region[e])];
    const double ra = mesh.r[static_cast<std::size_t>(mesh.a[e])];
    const double rb = mesh.r[static_cast<std::size_t>(mesh.b[e])];
    const Mat4 D = constitutive(mat);
    Kl.setZero();
    Ml.setZero();
    for (int q = 0; q < kGaussPoints; ++q) {
        const double xi = kGaussXi[q];
        const double r = ra + (rb - ra) * xi;
        // ∫(·) 2πr ds = ∫_0^1 (·) 2πr·L dξ ; Gauss weights already sum to 1 on [0,1].
        const double wgt = kGaussWeight[q] * g.L * 2.0 * std::numbers::pi * r;
        const ShapeRows R = shapeRows(xi, g.L);
        const Strain4x6 B = strainRows(R, g.L, g.c, g.s, r);
        Kl.noalias() += wgt * (B.transpose() * D * B);
        Ml.noalias() += (wgt * mat.rho * mat.t) * (R.Nu.transpose() * R.Nu + R.Hw.transpose() * R.Hw);
    }
}

// Local = T · global. Global per node: (d_r, d_z, β). Local per node: u = cosψ·d_r + sinψ·d_z (meridional),
// w = −sinψ·d_r + cosψ·d_z (forward normal), β unchanged (the meridian rotation is common to all elements).
Mat6 localFromGlobal(double c, double s) {
    Mat6 T = Mat6::Zero();
    T(0, 0) = c;   T(0, 1) = s;   T(1, 0) = -s;  T(1, 1) = c;  T(2, 2) = 1.0;
    T(3, 3) = c;   T(3, 4) = s;   T(4, 3) = -s;  T(4, 4) = c;  T(5, 5) = 1.0;
    return T;
}

constexpr double kInf = std::numeric_limits<double>::infinity();

} // namespace

ElementGeometry elementGeometry(const Mesh& mesh, int e) {
    const std::size_t a = static_cast<std::size_t>(mesh.a[e]);
    const std::size_t b = static_cast<std::size_t>(mesh.b[e]);
    const double dr = mesh.r[b] - mesh.r[a];
    const double dz = mesh.z[b] - mesh.z[a];
    ElementGeometry g;
    g.L = std::hypot(dr, dz);
    g.c = dr / g.L;
    g.s = dz / g.L;
    return g;
}

void elementDisplacement(const Mesh& mesh, int e, double xi, const std::vector<double>& dof,
                         double& u, double& w) {
    const std::size_t a = static_cast<std::size_t>(mesh.a[e]);
    const std::size_t b = static_cast<std::size_t>(mesh.b[e]);
    const ElementGeometry g = elementGeometry(mesh, e);
    const Mat6 T = localFromGlobal(g.c, g.s);
    Col6 Q;
    Q << dof[3 * a], dof[3 * a + 1], dof[3 * a + 2], dof[3 * b], dof[3 * b + 1], dof[3 * b + 2];
    const Col6 q = T * Q;
    const ShapeRows R = shapeRows(xi, g.L);
    u = (R.Nu * q)(0, 0);
    w = (R.Hw * q)(0, 0);
}

// ------------------------------------------------------------------------------------------------ system
struct ShellSystem::Impl {
    Mesh mesh;
    Boundary bc;
    int nFull = 0;
    Eigen::MatrixXd K, KI, M0;          // full (3N × 3N), shell mass without the neck mass
    std::vector<int> freeDofs;          // full index of every unconstrained DOF
    int neckFree = -1;                  // position of the neck d_z DOF in freeDofs (−1 if no neck)
    Eigen::MatrixXd KF, KIF, M0F;       // partitioned matrices
    std::unique_ptr<Eigen::LDLT<Eigen::MatrixXd>> ldlt;  // factor of KF (lazy)
    bool factorTried = false;
    bool factorOk = false;
};

namespace {

void ensureFactor(ShellSystem::Impl& I) {
    if (I.factorTried) return;
    I.factorTried = true;
    I.ldlt = std::make_unique<Eigen::LDLT<Eigen::MatrixXd>>(I.KF);
    I.factorOk = I.ldlt->info() == Eigen::Success && I.ldlt->isPositive();
}

} // namespace

ShellSystem::ShellSystem(const Mesh& mesh, const Boundary& bc) : impl_(std::make_unique<Impl>()) {
    Impl& I = *impl_;
    I.mesh = mesh;
    I.bc = bc;
    const std::size_t N = mesh.r.size();
    I.nFull = static_cast<int>(3 * N);
    I.K = Eigen::MatrixXd::Zero(I.nFull, I.nFull);
    I.KI = Eigen::MatrixXd::Zero(I.nFull, I.nFull);
    I.M0 = Eigen::MatrixXd::Zero(I.nFull, I.nFull);

    // Element loop: local matrices → global (Tᵀ·(·)·T) → scatter. K_I,e = η_region·K_e (MODEL §3.2).
    const std::size_t E = mesh.a.size();
    for (std::size_t e = 0; e < E; ++e) {
        const int ei = static_cast<int>(e);
        const ElementGeometry g = elementGeometry(mesh, ei);
        Mat6 Kl, Ml;
        elementMatrices(mesh, ei, g, Kl, Ml);
        const Mat6 T = localFromGlobal(g.c, g.s);
        const Mat6 Kg = T.transpose() * Kl * T;
        const Mat6 Mg = T.transpose() * Ml * T;
        const double eta = mesh.materials[static_cast<std::size_t>(mesh.region[ei])].eta;
        const int a = mesh.a[ei], b = mesh.b[ei];
        const int idx[6] = {3 * a, 3 * a + 1, 3 * a + 2, 3 * b, 3 * b + 1, 3 * b + 2};
        for (int p = 0; p < 6; ++p) {
            for (int q = 0; q < 6; ++q) {
                I.K(idx[p], idx[q]) += Kg(p, q);
                I.KI(idx[p], idx[q]) += eta * Kg(p, q);
                I.M0(idx[p], idx[q]) += Mg(p, q);
            }
        }
    }

    // Lumped springs (MODEL §3.2). Spider k_sp at the neck is lossless; surround k_su carries η_surround.
    if (mesh.neck >= 0) {
        const int dz = 3 * mesh.neck + 1;
        I.K(dz, dz) += bc.neckSpring;
    }
    if (mesh.outer >= 0) {
        const int dz = 3 * mesh.outer + 1;
        I.K(dz, dz) += bc.outerSpring;
        I.KI(dz, dz) += bc.outerSpringEta * bc.outerSpring;
    }

    // Constraints: apex and outer node have d_r = 0 and β = 0 (symmetry; frame clamp); the test hook may also
    // clamp d_z at the outer node. The neck keeps d_z (spider and voice coil) but has d_r = 0: the voice coil is
    // guided radially by the magnetic gap and the spider, so for an axisymmetric mode only axial motion is physical
    // there. MODEL §3.2 names the spider as an axial spring at the neck and is silent on radial neck motion. With the
    // neck radially free, the lowest mode slides the neck sideways to avoid stretching the inner cone, a non-physical
    // suspension shape. The β DOF of the neck stays free.
    std::vector<char> fixed(static_cast<std::size_t>(I.nFull), 0);
    if (mesh.apex >= 0) {
        fixed[static_cast<std::size_t>(3 * mesh.apex)] = 1;
        fixed[static_cast<std::size_t>(3 * mesh.apex + 2)] = 1;
    }
    if (mesh.outer >= 0) {
        fixed[static_cast<std::size_t>(3 * mesh.outer)] = 1;
        fixed[static_cast<std::size_t>(3 * mesh.outer + 2)] = 1;
        if (bc.clampOuterAxial) fixed[static_cast<std::size_t>(3 * mesh.outer + 1)] = 1;
    }
    if (mesh.neck >= 0) fixed[static_cast<std::size_t>(3 * mesh.neck)] = 1;
    for (int i = 0; i < I.nFull; ++i) {
        if (!fixed[static_cast<std::size_t>(i)]) I.freeDofs.push_back(i);
    }
    const int nf = static_cast<int>(I.freeDofs.size());
    I.KF.resize(nf, nf);
    I.KIF.resize(nf, nf);
    I.M0F.resize(nf, nf);
    for (int i = 0; i < nf; ++i) {
        for (int j = 0; j < nf; ++j) {
            const int gi = I.freeDofs[static_cast<std::size_t>(i)];
            const int gj = I.freeDofs[static_cast<std::size_t>(j)];
            I.KF(i, j) = I.K(gi, gj);
            I.KIF(i, j) = I.KI(gi, gj);
            I.M0F(i, j) = I.M0(gi, gj);
        }
    }
    if (mesh.neck >= 0) {
        const int dz = 3 * mesh.neck + 1;
        for (int i = 0; i < nf; ++i) {
            if (I.freeDofs[static_cast<std::size_t>(i)] == dz) I.neckFree = i;
        }
    }
}

ShellSystem::~ShellSystem() = default;
ShellSystem::ShellSystem(ShellSystem&&) noexcept = default;
ShellSystem& ShellSystem::operator=(ShellSystem&&) noexcept = default;

int ShellSystem::numDofs() const { return impl_->nFull; }
const Mesh& ShellSystem::mesh() const { return impl_->mesh; }

double ShellSystem::neckCompliance() const {
    Impl& I = *impl_;
    if (I.neckFree < 0) return kInf;
    ensureFactor(I);
    if (!I.factorOk) return kInf;
    Eigen::VectorXd f = Eigen::VectorXd::Zero(I.KF.rows());
    f(I.neckFree) = 1.0;
    const Eigen::VectorXd x = I.ldlt->solve(f);
    return x(I.neckFree);
}

double ShellSystem::lowestModeEffectiveMass(double neckMass, std::vector<double>& shapeOut) {
    Impl& I = *impl_;
    ensureFactor(I);
    const int nf = static_cast<int>(I.KF.rows());
    Eigen::MatrixXd MF = I.M0F;
    if (I.neckFree >= 0) MF(I.neckFree, I.neckFree) += neckMass;
    // Inverse iteration x ← K⁻¹·M·x. The suspension mode is the lowest, so K⁻¹M converges geometrically
    // with ratio (ω_0/ω_1)² ≈ 1e-3 per step. Start from the static shape of a unit neck force.
    Eigen::VectorXd f = Eigen::VectorXd::Zero(nf);
    if (I.neckFree >= 0) f(I.neckFree) = 1.0;
    Eigen::VectorXd x = f;
    if (I.factorOk) x = I.ldlt->solve(f);
    double lamPrev = 0.0;
    for (int it = 0; it < 100 && I.factorOk && I.neckFree >= 0; ++it) {
        x = I.ldlt->solve(MF * x);
        const double xn = x(I.neckFree);          // copy first: x is rescaled in place
        x /= xn;                                  // neckDisp = 1
        const double lam = x.dot(I.KF * x) / x.dot(MF * x);
        if (it > 0 && std::abs(lam - lamPrev) <= 1e-13 * std::abs(lam)) break;
        lamPrev = lam;
    }
    const double meff = I.neckFree >= 0 ? x.dot(MF * x) : 0.0;
    shapeOut.assign(static_cast<std::size_t>(I.nFull), 0.0);
    for (int i = 0; i < nf; ++i) {
        shapeOut[static_cast<std::size_t>(I.freeDofs[static_cast<std::size_t>(i)])] = x(i);
    }
    return meff;
}

ModalSolution ShellSystem::solve(double neckMass, double omegaMax) const {
    const Impl& I = *impl_;
    const int nf = static_cast<int>(I.KF.rows());
    Eigen::MatrixXd MF = I.M0F;
    if (I.neckFree >= 0) MF(I.neckFree, I.neckFree) += neckMass;
    // Dense generalized symmetric eigen-solver: Vᵀ·MF·V = I (mass-normalised).
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> es(I.KF, MF);
    ModalSolution out;
    if (es.info() != Eigen::Success) return out;
    const double lim = omegaMax * omegaMax;
    for (int k = 0; k < nf; ++k) {
        const double lam = es.eigenvalues()(k);
        if (lam > lim) break;
        if (lam <= 0.0) continue;
        const Eigen::VectorXd x = es.eigenvectors().col(k);
        const double den = x.dot(I.KF * x);
        out.omega.push_back(std::sqrt(lam));
        out.lossFactor.push_back(den > 0.0 ? x.dot(I.KIF * x) / den : 0.0);
        std::vector<double> full(static_cast<std::size_t>(I.nFull), 0.0);
        for (int i = 0; i < nf; ++i) {
            full[static_cast<std::size_t>(I.freeDofs[static_cast<std::size_t>(i)])] = x(i);
        }
        out.dof.push_back(std::move(full));
    }
    return out;
}

double ShellSystem::massInner(const std::vector<double>& a, const std::vector<double>& b, double neckMass) const {
    const Impl& I = *impl_;
    const Eigen::Index n = static_cast<Eigen::Index>(I.nFull);
    const Eigen::VectorXd va = Eigen::Map<const Eigen::VectorXd>(a.data(), n);
    const Eigen::VectorXd vb = Eigen::Map<const Eigen::VectorXd>(b.data(), n);
    double s = va.dot(I.M0 * vb);
    if (I.mesh.neck >= 0) {
        const std::size_t dz = 3 * static_cast<std::size_t>(I.mesh.neck) + 1;
        s += neckMass * a[dz] * b[dz];
    }
    return s;
}

ModalSolution buildAndSolve(const MeshSpec& spec) {
    ShellSystem sys(spec.mesh, spec.bc);
    return sys.solve(0.0, spec.omegaMax);
}

MeshSpec makeFlatClampedPlate(double radius, const Material& mat, int elements) {
    MeshSpec sp;
    Mesh& m = sp.mesh;
    m.materials.push_back(mat);
    for (int i = 0; i <= elements; ++i) {
        m.r.push_back(radius * static_cast<double>(i) / static_cast<double>(elements));
        m.z.push_back(0.0);
    }
    for (int e = 0; e < elements; ++e) {
        m.a.push_back(e);
        m.b.push_back(e + 1);
        m.region.push_back(0);
        m.front.push_back(0);
    }
    m.apex = 0;
    m.outer = elements;
    sp.bc.clampOuterAxial = true;
    sp.omegaMax = kInf;
    return sp;
}

} // namespace bw::structure::fe
