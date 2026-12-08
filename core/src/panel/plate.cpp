// Ritz–Galerkin modes of one wall (MODEL §9.1): an orthotropic Kirchhoff plate with a product basis of one-dimensional
// simply supported or clamped beam functions. The rectangle integrals are exact; each circular or rectangular cutout is
// subtracted with its own quadrature, so the holes are not approximated by a mask on the plate grid.
#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "boxwright/math/types.hpp"
#include "boxwright/panel/panel.hpp"
#include "boxwright/physics/constants.hpp"

namespace bw::panel {

namespace {

// Numerical choices of the plate quadrature (MODEL §9.1). They control accuracy only, not the physics.
constexpr int kTensorNodes = 64;    // Gauss nodes per direction over the plate rectangle (signed quadrature of §9.2)
constexpr int kRectHoleNodes = 32;  // Gauss nodes per direction over a rectangular opening
constexpr int kRadialNodes = 24;    // Gauss nodes along the radius of a circular cutout
constexpr int kAzimuthNodes = 96;   // uniform azimuthal nodes of a circular cutout (periodic, so spectrally accurate)
constexpr int kMaxBasis = 16;       // stack-array limit on N_b (the model uses kPanelBasisCount = 6)

// Gauss–Legendre nodes and weights on [−1, 1]: Newton iteration on P_n from the Chebyshev initial guess. The nodes are a
// pure function of n, so the result is deterministic.
void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<std::size_t>(n), 0.0);
    w.assign(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        double xi = std::cos(kPi * (i + 0.75) / (n + 0.5));
        for (int it = 0; it < 100; ++it) {
            double p0 = 1.0, p1 = xi;
            for (int k = 2; k <= n; ++k) {
                const double p2 = ((2.0 * k - 1.0) * xi * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            const double dp = n * (xi * p1 - p0) / (xi * xi - 1.0);
            const double dx = p1 / dp;
            xi -= dx;
            if (std::abs(dx) < 1e-16) break;
        }
        double p0 = 1.0, p1 = xi;
        for (int k = 2; k <= n; ++k) {
            const double p2 = ((2.0 * k - 1.0) * xi * p1 - (k - 1.0) * p0) / k;
            p0 = p1;
            p1 = p2;
        }
        const double dp = n * (xi * p1 - p0) / (xi * xi - 1.0);
        x[static_cast<std::size_t>(i)] = xi;
        w[static_cast<std::size_t>(i)] = 2.0 / ((1.0 - xi * xi) * dp * dp);
    }
}

struct Rule1D {
    std::vector<double> s, w;  // nodes in [lo, hi] and weights
};

Rule1D gaussRule(double lo, double hi, int n) {
    std::vector<double> x, wx;
    gaussLegendre(n, x, wx);
    Rule1D r;
    r.s.resize(static_cast<std::size_t>(n));
    r.w.resize(static_cast<std::size_t>(n));
    for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i) {
        r.s[i] = lo + (hi - lo) * (x[i] + 1.0) / 2.0;
        r.w[i] = wx[i] * (hi - lo) / 2.0;
    }
    return r;
}

// One-dimensional Gram matrices (row-major n×n): m0 = ∫XX, m1 = ∫X'X', m2 = ∫X''X'' over [0, L] (MODEL §9.1).
struct Gram1D {
    std::vector<double> m0, m1, m2;
};

Gram1D gram1D(const BeamBasis& basis, double length) {
    const int n = basis.count();
    const std::size_t N = static_cast<std::size_t>(n);
    const Rule1D r = gaussRule(0.0, length, constants::kPanelGaussPoints);
    Gram1D g;
    g.m0.assign(N * N, 0.0);
    g.m1.assign(N * N, 0.0);
    g.m2.assign(N * N, 0.0);
    std::vector<double> v0(N), v1(N), v2(N);
    for (std::size_t q = 0; q < r.s.size(); ++q) {
        for (std::size_t p = 0; p < N; ++p) basis.eval(static_cast<int>(p), r.s[q], v0[p], v1[p], v2[p]);
        for (std::size_t p = 0; p < N; ++p)
            for (std::size_t p2 = 0; p2 < N; ++p2) {
                g.m0[p * N + p2] += r.w[q] * v0[p] * v0[p2];
                g.m1[p * N + p2] += r.w[q] * v1[p] * v1[p2];
                g.m2[p * N + p2] += r.w[q] * v2[p] * v2[p2];
            }
    }
    return g;
}

// Positive-weight quadrature of every cutout: polar Gauss–Legendre in the radius and uniform in the angle for a disk
// (the Jacobian r is in the weight), tensor Gauss for a rectangle.
std::vector<QuadPoint> cutoutPoints(const PlateSpec& s) {
    std::vector<QuadPoint> out;
    std::vector<double> x, wx;
    gaussLegendre(kRadialNodes, x, wx);
    for (const DiskCutout& d : s.disks) {
        for (std::size_t i = 0; i < static_cast<std::size_t>(kRadialNodes); ++i) {
            const double r = d.radius * (x[i] + 1.0) / 2.0;
            const double wr = d.radius / 2.0 * wx[i] * r;
            for (int j = 0; j < kAzimuthNodes; ++j) {
                const double th = kTwoPi * j / kAzimuthNodes;
                out.push_back(QuadPoint{d.u + r * std::cos(th), d.v + r * std::sin(th),
                                        wr * kTwoPi / kAzimuthNodes});
            }
        }
    }
    for (const RectCutout& rc : s.rects) {
        const Rule1D ru = gaussRule(rc.u0, rc.u1, kRectHoleNodes);
        const Rule1D rv = gaussRule(rc.v0, rc.v1, kRectHoleNodes);
        for (std::size_t i = 0; i < ru.s.size(); ++i)
            for (std::size_t j = 0; j < rv.s.size(); ++j)
                out.push_back(QuadPoint{ru.s[i], rv.s[j], ru.w[i] * rv.w[j]});
    }
    return out;
}

void validate(const PlateSpec& s) {
    auto positive = [](double v) { return std::isfinite(v) && v > 0.0; };
    if (!positive(s.a) || !positive(s.b) || !positive(s.h)) throw std::invalid_argument("panel plate: size and thickness must be positive");
    if (!positive(s.youngsAlong) || !positive(s.youngsAcross) || !positive(s.shearModulus))
        throw std::invalid_argument("panel plate: moduli must be positive");
    if (!(s.poisson >= 0.0 && s.poisson < 0.5)) throw std::invalid_argument("panel plate: Poisson ratio out of range");
    if (!positive(s.surfaceMass)) throw std::invalid_argument("panel plate: surface mass must be positive");
    if (!(s.lossFactor >= 0.0)) throw std::invalid_argument("panel plate: loss factor must be non-negative");
    // Cutouts must lie inside the plate, or their subtraction would remove area that is not there.
    const double eps = 1e-12;
    for (const DiskCutout& d : s.disks) {
        if (!positive(d.radius) || d.u - d.radius < -eps || d.u + d.radius > s.a + eps || d.v - d.radius < -eps ||
            d.v + d.radius > s.b + eps)
            throw std::invalid_argument("panel plate: a circular cutout is not inside its wall");
    }
    for (const RectCutout& r : s.rects) {
        if (!(r.u0 < r.u1) || !(r.v0 < r.v1) || r.u0 < -eps || r.u1 > s.a + eps || r.v0 < -eps || r.v1 > s.b + eps)
            throw std::invalid_argument("panel plate: a rectangular opening is not inside its wall");
    }
}

} // namespace

// ------------------------------------------------------------------------------------------------ basis

BeamBasis::BeamBasis(PanelBoundary bc, double length, int count) : bc_(bc), length_(length), count_(count) {
    if (!(length > 0.0) || count < 1 || count > kMaxBasis) throw std::invalid_argument("panel basis: bad length or count");
    const std::size_t N = static_cast<std::size_t>(count);
    k_.assign(N, 0.0);
    sigma_.assign(N, 0.0);
    if (bc == PanelBoundary::SimplySupported) {
        for (std::size_t p = 0; p < N; ++p) k_[p] = static_cast<double>(p + 1) * kPi / length;  // X_p = sin(pπs/L)
        return;
    }
    // Clamped–clamped beam function X(s) = cosh βs − cos βs − σ(sinh βs − sin βs), β a = root of cos·cosh = 1 (MODEL §9.1).
    constexpr std::size_t kRoots = sizeof(constants::kClampedBeamRoots) / sizeof(double);
    if (N > kRoots) throw std::invalid_argument("panel basis: clamped beam roots exist for six functions only");
    for (std::size_t p = 0; p < N; ++p) {
        const double root = constants::kClampedBeamRoots[p];
        k_[p] = root / length;
        sigma_[p] = (std::cosh(root) - std::cos(root)) / (std::sinh(root) - std::sin(root));
    }
}

void BeamBasis::eval(int p, double s, double& value, double& d1, double& d2) const {
    const std::size_t i = static_cast<std::size_t>(p);
    if (bc_ == PanelBoundary::SimplySupported) {
        const double k = k_[i];
        value = std::sin(k * s);
        d1 = k * std::cos(k * s);
        d2 = -k * k * std::sin(k * s);
        return;
    }
    const double b = k_[i], sg = sigma_[i];
    const double bs = b * s;
    const double ch = std::cosh(bs), sh = std::sinh(bs), cc = std::cos(bs), ss = std::sin(bs);
    value = ch - cc - sg * (sh - ss);
    d1 = b * ((sh + ss) - sg * (ch - cc));
    d2 = b * b * ((ch + cc) - sg * (sh + ss));
}

// ------------------------------------------------------------------------------------------------ modes

PlateModes::PlateModes(const PlateSpec& spec)
    : spec_(spec),
      nb_(constants::kPanelBasisCount),
      bu_(spec.boundary, spec.a, constants::kPanelBasisCount),
      bv_(spec.boundary, spec.b, constants::kPanelBasisCount) {
    validate(spec);
    const std::size_t n = static_cast<std::size_t>(nb_);
    const std::size_t N = n * n;

    // Orthotropic bending stiffnesses (MODEL §9.1): D_x, D_y with ν_yx = ν_xy E_y/E_x, D_1 = ν_xy D_y, D_k = G_xy h³/12.
    const double h3 = spec.h * spec.h * spec.h;
    const double nuYX = spec.poisson * spec.youngsAcross / spec.youngsAlong;
    const double den = 12.0 * (1.0 - spec.poisson * nuYX);
    const double Dx = spec.youngsAlong * h3 / den;
    const double Dy = spec.youngsAcross * h3 / den;
    const double D1 = spec.poisson * Dy;
    const double Dk = spec.shearModulus * h3 / 12.0;
    const double H = D1 + 2.0 * Dk;

    // Rectangle part, exact by separability (MODEL §9.1):
    //   K = D_x Ξ_u⊗M_v + D_y M_u⊗Ξ_v + 2H G_u⊗G_v,   M = m_s M_u⊗M_v.
    // The twisting identity ∫w_uu w_vv = ∫w_uv² holds on the rectangle because w = 0 on its edges.
    const Gram1D gu = gram1D(bu_, spec.a);
    const Gram1D gv = gram1D(bv_, spec.b);
    std::vector<double> K(N * N, 0.0), Mm(N * N, 0.0);
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q)
            for (std::size_t p2 = 0; p2 < n; ++p2)
                for (std::size_t q2 = 0; q2 < n; ++q2) {
                    const std::size_t i = p * n + q, j = p2 * n + q2;
                    K[i * N + j] = Dx * gu.m2[p * n + p2] * gv.m0[q * n + q2] +
                                   Dy * gu.m0[p * n + p2] * gv.m2[q * n + q2] +
                                   2.0 * H * gu.m1[p * n + p2] * gv.m1[q * n + q2];
                    Mm[i * N + j] = gu.m0[p * n + p2] * gv.m0[q * n + q2];
                }

    // Cutouts: subtract the full energy density and the mass of each hole. Its twisting term is not the identity, so the
    // density is integrated as written: D_x w_uu² + D_y w_vv² + 2D_1 w_uu w_vv + 4D_k w_uv² (MODEL §9.1).
    const std::vector<QuadPoint> holes = cutoutPoints(spec);
    for (const QuadPoint& qp : holes) {
        std::array<double, kMaxBasis> X0{}, X1{}, X2{}, Y0{}, Y1{}, Y2{};
        for (std::size_t p = 0; p < n; ++p) bu_.eval(static_cast<int>(p), qp.u, X0[p], X1[p], X2[p]);
        for (std::size_t q = 0; q < n; ++q) bv_.eval(static_cast<int>(q), qp.v, Y0[q], Y1[q], Y2[q]);
        std::vector<double> phi(N), phiUU(N), phiVV(N), phiUV(N);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) {
                const std::size_t i = p * n + q;
                phi[i] = X0[p] * Y0[q];
                phiUU[i] = X2[p] * Y0[q];
                phiVV[i] = X0[p] * Y2[q];
                phiUV[i] = X1[p] * Y1[q];
            }
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j) {
                K[i * N + j] -= qp.weight * (Dx * phiUU[i] * phiUU[j] + Dy * phiVV[i] * phiVV[j] +
                                             D1 * (phiUU[i] * phiVV[j] + phiVV[i] * phiUU[j]) +
                                             4.0 * Dk * phiUV[i] * phiUV[j]);
                Mm[i * N + j] -= qp.weight * phi[i] * phi[j];
            }
    }

    Eigen::MatrixXd Km(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(N));
    Eigen::MatrixXd Mx(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(N));
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j) {
            Km(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = K[i * N + j];
            Mx(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = spec.surfaceMass * Mm[i * N + j];
        }
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> es(Km, Mx);
    if (es.info() != Eigen::Success) throw std::runtime_error("panel plate: Ritz eigenproblem did not converge");

    omega_.resize(N);
    coeff_.assign(N * N, 0.0);
    for (std::size_t k = 0; k < N; ++k) {
        omega_[k] = std::sqrt(std::max(es.eigenvalues()(static_cast<Eigen::Index>(k)), 0.0));
        for (std::size_t i = 0; i < N; ++i)
            coeff_[i * N + k] = es.eigenvectors()(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(k));
    }

    // Signed quadrature over the plate minus cutouts (MODEL §9.1, §9.2): tensor Gauss over the rectangle, minus the
    // cutout points.
    const Rule1D ru = gaussRule(0.0, spec.a, kTensorNodes);
    const Rule1D rv = gaussRule(0.0, spec.b, kTensorNodes);
    quad_.clear();
    quad_.reserve(static_cast<std::size_t>(kTensorNodes) * kTensorNodes + holes.size());
    for (std::size_t i = 0; i < ru.s.size(); ++i)
        for (std::size_t j = 0; j < rv.s.size(); ++j) quad_.push_back(QuadPoint{ru.s[i], rv.s[j], ru.w[i] * rv.w[j]});
    for (const QuadPoint& qp : holes) quad_.push_back(QuadPoint{qp.u, qp.v, -qp.weight});
}

double PlateModes::frequency(int k) const { return omega(k) / kTwoPi; }

double PlateModes::shape(int k, double u, double v) const {
    const std::size_t n = static_cast<std::size_t>(nb_);
    const std::size_t N = n * n;
    std::array<double, kMaxBasis> X{}, Y{};
    double d1 = 0.0, d2 = 0.0;
    for (std::size_t p = 0; p < n; ++p) bu_.eval(static_cast<int>(p), u, X[p], d1, d2);
    for (std::size_t q = 0; q < n; ++q) bv_.eval(static_cast<int>(q), v, Y[q], d1, d2);
    double s = 0.0;
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q)
            s += coeff_[(p * n + q) * N + static_cast<std::size_t>(k)] * X[p] * Y[q];
    return s;
}

} // namespace bw::panel
