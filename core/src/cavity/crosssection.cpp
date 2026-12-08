// Cross-section of the slanted cabinet (MODEL §5.6.1, §5.6.2, §5.6.4): geometry of Ω, its P2 mesh, the Neumann eigenproblem
// and the boundary integral of the lateral losses. Internal frame: y' = y − t_w, z' = −(z + t_b) (MODEL §5.1, §5.6.1).
#include "boxwright/cavity/crosssection.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace bw::cavity {
namespace {

using Vec = Eigen::VectorXd;
using SpMat = Eigen::SparseMatrix<double>;
using Ldlt = Eigen::SimplicialLDLT<SpMat>;
using Pt = std::array<double, 2>;

struct QuadPoint {
    std::array<double, 3> lam;  // barycentric coordinates
    double w;                   // weight; the rule's weights sum to 1, the caller multiplies by the element area
};

// Stiffness: the three edge midpoints with equal weights. ∇N_p·∇N_q is quadratic in λ, so the rule is exact (MODEL §5.6.2).
constexpr std::array<QuadPoint, 3> kStiffnessRule = {{
    {{0.5, 0.5, 0.0}, 1.0 / 3.0},
    {{0.0, 0.5, 0.5}, 1.0 / 3.0},
    {{0.5, 0.0, 0.5}, 1.0 / 3.0},
}};

// Mass: Dunavant's six-point rule, degree 4, two orbits of three points. N_p N_q is quartic, so the rule is exact (MODEL
// §5.6.2). The tests check it through 1ᵀM1 = A_Ω, which is exact only if the constants and the rule are.
constexpr double kDunA = 0.445948490915965, kDunWA = 0.223381589678011;
constexpr double kDunB = 0.091576213509771, kDunWB = 0.109951743655322;
constexpr double kDunAc = 1.0 - 2.0 * kDunA, kDunBc = 1.0 - 2.0 * kDunB;
constexpr std::array<QuadPoint, 6> kMassRule = {{
    {{kDunA, kDunA, kDunAc}, kDunWA}, {{kDunA, kDunAc, kDunA}, kDunWA}, {{kDunAc, kDunA, kDunA}, kDunWA},
    {{kDunB, kDunB, kDunBc}, kDunWB}, {{kDunB, kDunBc, kDunB}, kDunWB}, {{kDunBc, kDunB, kDunB}, kDunWB},
}};

// P2 shape functions N_p and their derivatives dN_p/dλ_q (MODEL §5.6.2). Node order: corners 0, 1, 2, then the midpoints of
// the edges 01, 12, 20.
void p2Shape(const std::array<double, 3>& l, std::array<double, 6>& N, std::array<std::array<double, 3>, 6>& dN) {
    N[0] = l[0] * (2.0 * l[0] - 1.0);
    N[1] = l[1] * (2.0 * l[1] - 1.0);
    N[2] = l[2] * (2.0 * l[2] - 1.0);
    N[3] = 4.0 * l[0] * l[1];
    N[4] = 4.0 * l[1] * l[2];
    N[5] = 4.0 * l[2] * l[0];
    dN[0] = {4.0 * l[0] - 1.0, 0.0, 0.0};
    dN[1] = {0.0, 4.0 * l[1] - 1.0, 0.0};
    dN[2] = {0.0, 0.0, 4.0 * l[2] - 1.0};
    dN[3] = {4.0 * l[1], 4.0 * l[0], 0.0};
    dN[4] = {0.0, 4.0 * l[2], 4.0 * l[1]};
    dN[5] = {4.0 * l[2], 0.0, 4.0 * l[0]};
}

// Twice the signed area of the triangle with corners X; positive for counter-clockwise order.
double twiceArea(const std::array<Pt, 3>& X) {
    return (X[1][0] - X[0][0]) * (X[2][1] - X[0][1]) - (X[2][0] - X[0][0]) * (X[1][1] - X[0][1]);
}

// Barycentric coordinates of (y, z) in the triangle with corners X and twice-area twoA.
std::array<double, 3> barycentric(const std::array<Pt, 3>& X, double twoA, double y, double z) {
    const double l1 = ((y - X[0][0]) * (X[2][1] - X[0][1]) - (X[2][0] - X[0][0]) * (z - X[0][1])) / twoA;
    const double l2 = ((X[1][0] - X[0][0]) * (z - X[0][1]) - (y - X[0][0]) * (X[1][1] - X[0][1])) / twoA;
    return {1.0 - l1 - l2, l1, l2};
}

std::array<Pt, 3> triangleCorners(const SectionMesh& m, const std::array<int, 6>& t) {
    return {m.nodes[t[0]], m.nodes[t[1]], m.nodes[t[2]]};
}

struct ElementMatrices {
    std::array<std::array<double, 6>, 6> K{};  // ∫∇N_p·∇N_q dA
    std::array<std::array<double, 6>, 6> M{};  // ∫N_p N_q dA
};

// Element stiffness and consistent mass over a counter-clockwise triangle (MODEL §5.6.2).
ElementMatrices elementMatrices(const std::array<Pt, 3>& X) {
    const double twoA = twiceArea(X);
    if (!(twoA > 0.0)) throw std::runtime_error("cross-section mesh: element is not counter-clockwise or is degenerate");
    // Barycentric gradients ∇λ_i = (y_{i+1} − y_{i+2}, x_{i+2} − x_{i+1}) / (2A), with (x, y) = (y', z').
    std::array<Pt, 3> g{};
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t ip = (i + 1) % 3, im = (i + 2) % 3;
        g[i] = {(X[ip][1] - X[im][1]) / twoA, (X[im][0] - X[ip][0]) / twoA};
    }
    const double area = 0.5 * twoA;
    ElementMatrices e;
    std::array<double, 6> N{};
    std::array<std::array<double, 3>, 6> dN{};
    for (const QuadPoint& qp : kStiffnessRule) {
        p2Shape(qp.lam, N, dN);
        std::array<Pt, 6> grad{};
        for (std::size_t p = 0; p < 6; ++p)
            for (std::size_t i = 0; i < 3; ++i) {
                grad[p][0] += dN[p][i] * g[i][0];
                grad[p][1] += dN[p][i] * g[i][1];
            }
        for (std::size_t p = 0; p < 6; ++p)
            for (std::size_t q = 0; q < 6; ++q)
                e.K[p][q] += area * qp.w * (grad[p][0] * grad[q][0] + grad[p][1] * grad[q][1]);
    }
    for (const QuadPoint& qp : kMassRule) {
        p2Shape(qp.lam, N, dN);
        for (std::size_t p = 0; p < 6; ++p)
            for (std::size_t q = 0; q < 6; ++q) e.M[p][q] += area * qp.w * N[p] * N[q];
    }
    return e;
}

// Global K and M by direct assembly of the element matrices (MODEL §5.6.2). Neumann walls: no boundary terms.
void assemble(const SectionMesh& m, SpMat& K, SpMat& M) {
    const int n = static_cast<int>(m.nodes.size());
    std::vector<Eigen::Triplet<double>> tk, tm;
    tk.reserve(m.tris.size() * 36);
    tm.reserve(m.tris.size() * 36);
    for (const auto& t : m.tris) {
        const ElementMatrices e = elementMatrices(triangleCorners(m, t));
        for (std::size_t p = 0; p < 6; ++p)
            for (std::size_t q = 0; q < 6; ++q) {
                tk.emplace_back(t[p], t[q], e.K[p][q]);
                tm.emplace_back(t[p], t[q], e.M[p][q]);
            }
    }
    K.resize(n, n);
    M.resize(n, n);
    K.setFromTriplets(tk.begin(), tk.end());
    M.setFromTriplets(tm.begin(), tm.end());
    K.makeCompressed();
    M.makeCompressed();
}

// The P2 grid with n1 columns on [0, L_y2], n2 columns on [L_y2, L_y] and nz rows (MODEL §5.6.2). Column stations are exact at
// L_y2 and L_y, so the hinge is a mesh line. Each cell is a convex trapezoid with straight sides, split along one diagonal.
SectionMesh buildGrid(const SlantSection& s, int n1, int n2, int nz) {
    const int nc = n1 + n2;  // cells across y'
    const int ns = nc + 1;   // column stations
    std::vector<double> ys(static_cast<std::size_t>(ns));
    for (int k = 0; k <= n1; ++k) ys[k] = s.Ly2 * static_cast<double>(k) / static_cast<double>(n1);
    for (int k = n1 + 1; k <= nc; ++k)
        ys[k] = s.Ly2 + (s.Ly - s.Ly2) * static_cast<double>(k - n1) / static_cast<double>(n2);
    ys[n1] = s.Ly2;
    ys[nc] = s.Ly;
    // Lower boundary z_low(y'): zero up to the hinge, then linear to h_3 at y' = L_y (MODEL §5.6.2).
    auto zlow = [&](double y) { return y <= s.Ly2 ? 0.0 : s.h3 * (y - s.Ly2) / (s.Ly - s.Ly2); };

    SectionMesh m;
    m.nodes.resize(static_cast<std::size_t>(ns) * static_cast<std::size_t>(nz + 1));
    for (int k = 0; k < ns; ++k) {
        const double zl = zlow(ys[k]);
        for (int j = 0; j <= nz; ++j) {
            double z = zl + (s.Lz - zl) * static_cast<double>(j) / static_cast<double>(nz);
            if (j == 0) z = zl;
            if (j == nz) z = s.Lz;
            m.nodes[static_cast<std::size_t>(k * (nz + 1) + j)] = {ys[k], z};
        }
    }
    auto vid = [&](int k, int j) { return k * (nz + 1) + j; };

    // Midpoint nodes, one per distinct edge, created on first use (deterministic order).
    std::map<std::pair<int, int>, int> midIndex;
    auto midNode = [&](int a, int b) -> int {
        const std::pair<int, int> key{std::min(a, b), std::max(a, b)};
        const auto it = midIndex.find(key);
        if (it != midIndex.end()) return it->second;
        const Pt pa = m.nodes[static_cast<std::size_t>(a)];
        const Pt pb = m.nodes[static_cast<std::size_t>(b)];
        m.nodes.push_back({0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])});
        const int idx = static_cast<int>(m.nodes.size()) - 1;
        midIndex.emplace(key, idx);
        return idx;
    };
    auto addTri = [&](int c0, int c1, int c2) {
        std::array<int, 6> t{c0, c1, c2, 0, 0, 0};
        t[3] = midNode(c0, c1);
        t[4] = midNode(c1, c2);
        t[5] = midNode(c2, c0);
        m.tris.push_back(t);
    };
    for (int k = 0; k < nc; ++k)
        for (int j = 0; j < nz; ++j) {
            const int A = vid(k, j), B = vid(k + 1, j), C = vid(k + 1, j + 1), D = vid(k, j + 1);
            addTri(A, B, C);  // counter-clockwise
            addTri(A, C, D);
        }
    // Boundary edges: the lower wall (sheared), the back wall, and the two side walls y' = 0 and y' = L_y.
    for (int k = 0; k < nc; ++k) {
        const int a = vid(k, 0), b = vid(k + 1, 0);
        m.boundary.push_back({a, b, midNode(a, b)});
        const int c = vid(k, nz), d = vid(k + 1, nz);
        m.boundary.push_back({c, d, midNode(c, d)});
    }
    for (int j = 0; j < nz; ++j) {
        const int a = vid(0, j), b = vid(0, j + 1);
        m.boundary.push_back({a, b, midNode(a, b)});
        const int c = vid(nc, j), d = vid(nc, j + 1);
        m.boundary.push_back({c, d, midNode(c, d)});
    }
    double maxE = 0.0;
    for (const auto& t : m.tris)
        for (std::size_t e = 0; e < 3; ++e) {
            const Pt p = m.nodes[static_cast<std::size_t>(t[e])];
            const Pt q = m.nodes[static_cast<std::size_t>(t[(e + 1) % 3])];
            maxE = std::max(maxE, std::hypot(p[0] - q[0], p[1] - q[1]));
        }
    m.maxEdge = maxE;
    return m;
}

// Deterministic start vector from a fixed-seed splitmix64 stream: reproducible on every platform, no rand() (AGENTS.md).
Vec startVector(int n, int attempt) {
    Vec v(n);
    std::uint64_t state = 0x9E3779B97F4A7C15ULL * static_cast<std::uint64_t>(attempt + 1);
    for (int i = 0; i < n; ++i) {
        state += 0x9E3779B97F4A7C15ULL;
        std::uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        z ^= z >> 31;
        v(i) = 0.5 + static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0);  // [0.5, 1.5)
    }
    return v;
}

} // namespace

SlantSection slantSection(const CabinetConfig& cfg) {
    const Cabinet& c = cfg.cabinet;
    if (!(c.slantAngleDeg >= 0.0 && c.slantAngleDeg < 90.0))
        throw std::invalid_argument("slantSection: slant angle must lie in [0, 90) degrees (MODEL §5.6.7)");
    const double H = c.height, D = c.depth, tw = c.wallThickness, tb = c.baffleThickness, tback = c.backThickness;
    const double theta = c.slantAngleDeg * std::numbers::pi / 180.0;
    SlantSection s;
    s.Ly = H - 2.0 * tw;                                                              // §5.1
    s.Lz = D - tb - tback;                                                            // §5.1
    s.Ly2 = 0.5 * H - tw - tb * std::tan(0.5 * theta);                                // §5.6.1
    s.h3 = (0.5 * H - tw) * std::tan(theta) + tb * (1.0 / std::cos(theta) - 1.0);    // §5.6.1
    // Admissibility (MODEL §5.6.1): the hinge lies inside the baffle (L_y2 > 0), the far vertex lies below the top inner
    // corner (L_z > h_3), and the bounding box is positive.
    if (!(s.Ly > 0.0 && s.Lz > 0.0 && s.Ly2 > 0.0 && s.Ly2 < s.Ly && s.Lz - s.h3 > 0.0))
        throw std::invalid_argument("slantSection: the internal cross-section is not admissible for this slant (MODEL §5.6.1)");
    s.area = s.Ly * s.Lz - 0.5 * (s.Ly - s.Ly2) * s.h3;                               // §5.6.1
    s.perimeter = s.Ly2 + std::hypot(s.Ly - s.Ly2, s.h3) + (s.Lz - s.h3) + s.Ly + s.Lz;
    s.vertices = {{{0.0, 0.0}, {s.Ly2, 0.0}, {s.Ly, s.h3}, {s.Ly, s.Lz}, {0.0, s.Lz}}};
    return s;
}

bool insideSection(const SlantSection& s, double y, double z, double tol) {
    for (std::size_t i = 0; i < s.vertices.size(); ++i) {
        const Pt a = s.vertices[i];
        const Pt b = s.vertices[(i + 1) % s.vertices.size()];
        const double ex = b[0] - a[0], ez = b[1] - a[1];
        const double len = std::hypot(ex, ez);
        // Signed distance from the side's supporting line, positive on the interior side of a counter-clockwise polygon.
        const double d = (ex * (z - a[1]) - ez * (y - a[0])) / len;
        if (d < -tol) return false;
    }
    return true;
}

bool rearDiskInsideSection(const SlantSection& s, double y, double z, double ty, double tz, double a) {
    // Ω is convex, so the segment lies in Ω iff its two ends do (MODEL §5.6.3). The tolerance only absorbs round-off of
    // the centre (a disk on the baffle lies on the boundary of Ω, which is closed).
    constexpr double kTol = 1e-12;
    return insideSection(s, y - a * ty, z - a * tz, kTol) && insideSection(s, y + a * ty, z + a * tz, kTol);
}

SectionMesh buildSectionMesh(const SlantSection& s, double hTarget) {
    if (!(hTarget > 0.0)) throw std::invalid_argument("buildSectionMesh: hTarget must be positive");
    // Start just below h/√2, so that a unit cell's diagonal is about h, then shrink until every realised corner-to-corner
    // edge (diagonals included, which are longer where the hinge slopes the lower wall) is at most h.
    double spacing = 0.7 * hTarget;
    for (int iter = 0; iter < 400; ++iter) {
        const int n1 = std::max(1, static_cast<int>(std::ceil(s.Ly2 / spacing)));
        const int n2 = std::max(1, static_cast<int>(std::ceil((s.Ly - s.Ly2) / spacing)));
        const int nz = std::max(1, static_cast<int>(std::ceil(s.Lz / spacing)));
        SectionMesh m = buildGrid(s, n1, n2, nz);
        if (m.maxEdge <= hTarget) return m;
        spacing *= 0.97;
    }
    throw std::runtime_error("buildSectionMesh: could not reach the target edge length");
}

bool locateInSection(const SectionMesh& m, double y, double z, SectionPoint& p) {
    constexpr double kTol = 1e-12;  // barycentric tolerance: a point on a shared edge is taken from the first triangle
    for (std::size_t t = 0; t < m.tris.size(); ++t) {
        const std::array<Pt, 3> X = triangleCorners(m, m.tris[t]);
        const std::array<double, 3> l = barycentric(X, twiceArea(X), y, z);
        if (l[0] >= -kTol && l[1] >= -kTol && l[2] >= -kTol) {
            p.tri = static_cast<int>(t);
            p.bary = l;
            return true;
        }
    }
    p.tri = -1;
    return false;
}

double sectionValue(const SectionMesh& m, const std::vector<double>& nodal, const SectionPoint& p) {
    if (p.tri < 0) throw std::invalid_argument("sectionValue: the point has not been located in the mesh");
    std::array<double, 6> N{};
    std::array<std::array<double, 3>, 6> dN{};
    p2Shape(p.bary, N, dN);
    const auto& t = m.tris[static_cast<std::size_t>(p.tri)];
    double v = 0.0;
    for (std::size_t i = 0; i < 6; ++i) v += N[i] * nodal[static_cast<std::size_t>(t[i])];
    return v;
}

CrossSectionModes solveCrossSection(const SectionMesh& m, double area, double kappaMax) {
    if (!(area > 0.0) || !(kappaMax > 0.0) || m.tris.empty())
        throw std::invalid_argument("solveCrossSection: needs a non-empty mesh, area > 0 and kappaMax > 0");
    const int n = static_cast<int>(m.nodes.size());
    SpMat K, M;
    assemble(m, K, M);

    const double sigma = kappaMax * kappaMax;      // σ = κ_max² = (2π f_1 / c)² (MODEL §5.6.2)
    const double delta = 1e-3 * sigma;             // shift: K + δM is positive definite, so shift-invert is well posed
    const double muThr = 1.0 / (sigma + delta);    // eigenvalue μ = 1/(κ² + δ) of B = (K + δM)⁻¹M at κ² = σ
    constexpr double kRelTol = 1e-9;               // Ritz residual bound, relative to μ
    constexpr int kMaxAttempts = 50;
    const int kMaxKrylov = std::min(n, 1500);

    // Sylvester's law (MODEL §5.6.2): the number of negative pivots of K − σM is the number of κ_m² < σ.
    const SpMat KminusSM = K - sigma * M;
    Ldlt inertia(KminusSM);
    if (inertia.info() != Eigen::Success)
        throw std::runtime_error("solveCrossSection: K - kappa_max^2 M could not be factorised");
    const Vec pivots = inertia.vectorD();
    int nTarget = 0;
    for (Eigen::Index i = 0; i < pivots.size(); ++i) {
        if (pivots(i) == 0.0) throw std::runtime_error("solveCrossSection: kappa_max^2 coincides with an eigenvalue");
        if (pivots(i) < 0.0) ++nTarget;
    }
    const SpMat KplusDM = K + delta * M;
    Ldlt shift(KplusDM);
    if (shift.info() != Eigen::Success) throw std::runtime_error("solveCrossSection: K + delta M could not be factorised");

    // Shift-invert Lanczos on B with full M-reorthogonalisation. Eigenpairs are accepted when every Ritz value above μ_thr is
    // converged and their number equals the Sylvester count. Degenerate copies, which one Krylov space cannot reach, are found
    // by restarting from a start vector deflated against the eigenvectors already accepted.
    std::vector<Vec> phi;    // accepted eigenvectors, normalised to xᵀMx = 1
    std::vector<Vec> Mphi;   // M times each of them
    std::vector<double> kappa2;
    for (int attempt = 0; static_cast<int>(phi.size()) < nTarget; ++attempt) {
        if (attempt >= kMaxAttempts) throw std::runtime_error("solveCrossSection: could not complete the eigenpair set");
        Vec v0 = startVector(n, attempt);
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t i = 0; i < phi.size(); ++i) v0 -= Mphi[i].dot(v0) * phi[i];
        const Vec Mv0 = M * v0;
        const double nv = std::sqrt(v0.dot(Mv0));
        if (!(nv > 0.0)) throw std::runtime_error("solveCrossSection: start vector lies in the accepted subspace");

        std::vector<Vec> Q{v0 / nv};
        std::vector<Vec> MQ{Mv0 / nv};
        std::vector<double> alpha, beta;
        const int need = nTarget - static_cast<int>(phi.size());
        bool done = false;
        for (int j = 0; j < kMaxKrylov && !done; ++j) {
            Vec w = shift.solve(MQ[static_cast<std::size_t>(j)]);
            alpha.push_back(MQ[static_cast<std::size_t>(j)].dot(w));
            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t k = 0; k < Q.size(); ++k) w -= MQ[k].dot(w) * Q[k];
                for (std::size_t i = 0; i < phi.size(); ++i) w -= Mphi[i].dot(w) * phi[i];
            }
            const Vec Mw = M * w;
            const double b = std::sqrt(std::max(0.0, w.dot(Mw)));
            beta.push_back(b);
            // Ritz pairs of the tridiagonal T_{j+1}; the residual of pair i is |b·y_{last,i}| (exact Krylov relation).
            const int mDim = j + 1;
            Eigen::MatrixXd T = Eigen::MatrixXd::Zero(mDim, mDim);
            for (int k = 0; k < mDim; ++k) T(k, k) = alpha[static_cast<std::size_t>(k)];
            for (int k = 0; k + 1 < mDim; ++k) {
                T(k, k + 1) = beta[static_cast<std::size_t>(k)];
                T(k + 1, k) = beta[static_cast<std::size_t>(k)];
            }
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(T);
            const Vec& theta = es.eigenvalues();
            const Eigen::MatrixXd& Y = es.eigenvectors();
            std::vector<int> above;
            bool allConverged = true;
            for (int i = 0; i < mDim; ++i) {
                if (theta(i) <= muThr) continue;
                above.push_back(i);
                const double resid = std::abs(b * Y(mDim - 1, i));
                if (!(resid <= kRelTol * theta(i))) allConverged = false;
            }
            const int nAbove = static_cast<int>(above.size());
            const bool exhausted = b <= 1e-12 / delta;  // invariant subspace: the Ritz pairs are exact
            if (allConverged && nAbove > need)
                throw std::runtime_error("solveCrossSection: more converged eigenvalues than the Sylvester count");
            if (allConverged && (nAbove == need || exhausted)) {
                for (int i : above) {
                    Vec x = Vec::Zero(n);
                    for (int k = 0; k < mDim; ++k) x += Y(k, i) * Q[static_cast<std::size_t>(k)];
                    const Vec Mx = M * x;
                    const double nx = std::sqrt(x.dot(Mx));
                    x /= nx;
                    phi.push_back(x);
                    Mphi.push_back(Mx / nx);
                    kappa2.push_back(x.dot(K * x));  // Rayleigh quotient κ² = xᵀKx / xᵀMx with xᵀMx = 1
                }
                done = true;
            } else if (exhausted) {
                done = true;  // nothing above the threshold in this invariant subspace; restart deflated
            } else {
                Q.push_back(w / b);
                MQ.push_back(Mw / b);
            }
        }
        if (!done) throw std::runtime_error("solveCrossSection: Lanczos did not converge within the Krylov limit");
    }

    // Completeness and orthogonality (MODEL §5.6.2): the count matches Sylvester's law and the accepted vectors are
    // M-orthogonal, so no eigenpair was returned twice.
    std::vector<std::size_t> order(phi.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t c) { return kappa2[a] < kappa2[c]; });
    const double sa = std::sqrt(area);
    const int nm = static_cast<int>(phi.size());
    Eigen::MatrixXd Phi(n, nm), MPhi(n, nm);
    for (int c = 0; c < nm; ++c) {
        Phi.col(c) = sa * phi[order[static_cast<std::size_t>(c)]];
        MPhi.col(c) = sa * Mphi[order[static_cast<std::size_t>(c)]];
    }
    const Eigen::MatrixXd G = Phi.transpose() * MPhi;
    double gramErr = 0.0;
    for (int r = 0; r < nm; ++r)
        for (int c = 0; c < nm; ++c) gramErr = std::max(gramErr, std::abs(G(r, c) - (r == c ? area : 0.0)));
    if (!(gramErr <= 1e-7 * area))
        throw std::runtime_error("solveCrossSection: accepted eigenvectors are not M-orthonormal (duplicate eigenpair)");

    CrossSectionModes out;
    out.inertiaCount = nTarget;
    double maxRes = 0.0;
    for (std::size_t c = 0; c < order.size(); ++c) {
        const std::size_t idx = order[c];
        const double k2 = kappa2[idx];
        const Vec f = sa * phi[idx];
        const Vec Mf = sa * Mphi[idx];
        out.kappa.push_back(std::sqrt(std::max(0.0, k2)));
        out.phi.emplace_back(f.data(), f.data() + n);
        const Vec r = K * f - k2 * Mf;
        maxRes = std::max(maxRes, r.norm() / (sigma * Mf.norm()));
    }
    out.maxResidual = maxRes;
    return out;
}

double boundarySquaredIntegral(const SectionMesh& m, const std::vector<double>& nodal) {
    // 3-point Gauss rule on [0, 1]: exact for a quartic, so for Φ² on a P2 edge (MODEL §5.6.4).
    const double h = 0.5 * std::sqrt(0.6);
    const std::array<double, 3> s{0.5 - h, 0.5, 0.5 + h};
    const std::array<double, 3> w{5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    double total = 0.0;
    for (const auto& edge : m.boundary) {
        const std::size_t a = static_cast<std::size_t>(edge[0]), b = static_cast<std::size_t>(edge[1]);
        const std::size_t mid = static_cast<std::size_t>(edge[2]);
        const Pt pa = m.nodes[a], pb = m.nodes[b];
        const double len = std::hypot(pb[0] - pa[0], pb[1] - pa[1]);
        double acc = 0.0;
        for (std::size_t g = 0; g < 3; ++g) {
            const double t = s[g];
            // Quadratic edge interpolant through the two corners and the midpoint.
            const double phiS = nodal[a] * (1.0 - t) * (1.0 - 2.0 * t) + nodal[b] * t * (2.0 * t - 1.0) +
                                nodal[mid] * 4.0 * t * (1.0 - t);
            acc += w[g] * phiS * phiS;
        }
        total += len * acc;
    }
    return total;
}

} // namespace bw::cavity
