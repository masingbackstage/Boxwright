// Plate–cavity coupling (MODEL §9.2). Geometry-dependent integrals are computed once; each bin is one complex solve of
// the wall system A ξ = Y U, which gives both the mouth correction ΔZ and the wall velocities.
#include "boxwright/panel/coupling.hpp"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include "boxwright/panel/panel.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace bw::panel {

namespace {

// Cavity mode n restricted to wall w at plate point (u, v) (MODEL §9.2): Ψ_n = σ·cos·cos in the wall's own coordinates
// (§9.0 table). The sign σ is +1 at the near face (z' = 0, x = 0, y = 0) and (−1)^{n⊥} at the far face.
double cavityModeOnWall(WallId wall, const cavity::CouplingMode& m, const cavity::InternalGeometry& g, double u, double v) {
    auto cosMode = [](int n, double s, double L) { return std::cos(n * kPi * s / L); };
    auto farSign = [](int n) { return (n % 2 == 0) ? 1.0 : -1.0; };
    switch (wall) {
        case WallId::Baffle: return cosMode(m.nx, u, g.Lx) * cosMode(m.ny, v, g.Ly);
        case WallId::Back:   return farSign(m.nz) * cosMode(m.nx, u, g.Lx) * cosMode(m.ny, v, g.Ly);
        case WallId::Left:   return cosMode(m.ny, u, g.Ly) * cosMode(m.nz, v, g.Lz);
        case WallId::Right:  return farSign(m.nx) * cosMode(m.ny, u, g.Ly) * cosMode(m.nz, v, g.Lz);
        case WallId::Bottom: return cosMode(m.nx, u, g.Lx) * cosMode(m.nz, v, g.Lz);
        case WallId::Top:    return farSign(m.ny) * cosMode(m.nx, u, g.Lx) * cosMode(m.nz, v, g.Lz);
    }
    return 0.0;
}

} // namespace

PanelCoupling::PanelCoupling(const CabinetConfig& c, const cavity::CavityModel& cavity, const Air& air,
                             const FrequencyGrid& grid, const CouplingOptions& opt)
    : PanelCoupling(wallSpecs(c, cavity.geometry().Lx, cavity.geometry().Ly, cavity.geometry().Lz), cavity, air, grid,
                    opt) {}

PanelCoupling::PanelCoupling(std::vector<PlateSpec> walls, const cavity::CavityModel& cavity, const Air& air,
                             const FrequencyGrid& grid, const CouplingOptions& opt)
    : grid_(grid), opt_(opt), walls_(std::move(walls)) {
    const double fc = opt.maxHz;  // f_c of §9.2 (the engine's default is kPanelCouplingMaxHz)
    cavityData_ = cavity.couplingData(fc);
    nd_ = cavityData_.numDrivers;
    nc_ = static_cast<int>(cavityData_.modes.size());
    const cavity::InternalGeometry& g = cavityData_.geometry;
    const int nb = grid_.numBins();
    const std::size_t Nc = static_cast<std::size_t>(nc_);

    // Plate modes with f_k ≤ f_c, in wall order then frequency order (§9.2). Plates keep their full mode sets.
    plates_.reserve(walls_.size());
    for (const PlateSpec& s : walls_) plates_.emplace_back(s);
    std::vector<std::size_t> offset(walls_.size(), 0);
    std::vector<std::vector<int>> retained(walls_.size());
    for (std::size_t w = 0; w < walls_.size(); ++w) {
        offset[w] = modes_.size();
        for (int k = 0; k < plates_[w].numModes(); ++k) {
            if (plates_[w].frequency(k) > fc) continue;
            retained[w].push_back(k);
            CoupledMode m;
            m.wall = static_cast<int>(w);
            m.index = k;
            m.omega = plates_[w].omega(k);
            m.eta = plates_[w].eta(k);
            modes_.push_back(m);
        }
    }
    const std::size_t M = modes_.size();

    // Wall integrals S_nk = ∫_{wall∖cut} w_k Ψ_n dA over the signed quadrature of the wall (§9.1, §9.2).
    S_.assign(Nc * M, 0.0);
    for (std::size_t w = 0; w < walls_.size(); ++w) {
        const PlateModes& pm = plates_[w];
        const std::vector<QuadPoint>& quad = pm.quadrature();
        const std::size_t Q = quad.size();
        const std::size_t Mw = retained[w].size();
        std::vector<double> shape(Mw * Q);
        for (std::size_t i = 0; i < Mw; ++i)
            for (std::size_t q = 0; q < Q; ++q) shape[i * Q + q] = pm.shape(retained[w][i], quad[q].u, quad[q].v);
        std::vector<double> psi(Q);
        for (std::size_t n = 0; n < Nc; ++n) {
            const cavity::CouplingMode& cm = cavityData_.modes[n];
            for (std::size_t q = 0; q < Q; ++q) psi[q] = cavityModeOnWall(walls_[w].wall, cm, g, quad[q].u, quad[q].v);
            for (std::size_t i = 0; i < Mw; ++i) {
                double acc = 0.0;
                for (std::size_t q = 0; q < Q; ++q) acc += quad[q].weight * psi[q] * shape[i * Q + q];
                S_[n * M + offset[w] + i] = acc;
            }
        }
    }

    // I_k = S_0k, the net-volume weight (§9.2). The n = 0 row is the cavity's zero mode.
    std::size_t n0 = Nc;
    for (std::size_t n = 0; n < Nc; ++n) {
        const cavity::CouplingMode& cm = cavityData_.modes[n];
        if (cm.nx == 0 && cm.ny == 0 && cm.nz == 0) {
            n0 = n;
            break;
        }
    }
    if (n0 == Nc) throw std::logic_error("panel coupling: the cavity coupling set has no n = 0 mode");
    for (std::size_t k = 0; k < M; ++k) modes_[k].I = S_[n0 * M + k];

    // Exterior impedance of each wall at every bin (§9.2, §9.6 geometry layer). Zero at the DC bin.
    // The impedance depends only on the wall's size and the bin, so walls of identical size (baffle and back, the two sides,
    // top and bottom) get bit-identical rows. Each size is evaluated once; a later wall of that size copies the row.
    const std::size_t NB = static_cast<std::size_t>(nb);
    za_.assign(walls_.size() * NB, cplx{});
    for (std::size_t w = 0; w < walls_.size(); ++w) {
        std::size_t src = w;  // the first earlier wall of the same size
        for (std::size_t v = 0; v < w; ++v)
            if (walls_[v].a == walls_[w].a && walls_[v].b == walls_[w].b) {
                src = v;
                break;
            }
        if (src != w) {  // src < w, so its row is already filled
            for (std::size_t b = 0; b < NB; ++b) za_[w * NB + b] = za_[src * NB + b];
            continue;
        }
        for (int b = 1; b < nb; ++b) {
            const double k = kTwoPi * (b * grid_.sampleRate / grid_.nfft) / air.c;
            za_[w * NB + static_cast<std::size_t>(b)] = radiation::baffledRectImpedance(k, walls_[w].a, walls_[w].b, air);
        }
    }

    // Modal Green's functions of the coupling set at every bin (§9.2). The cavity's own function of fMaxHz gives the
    // same set and order as couplingData.
    G_.assign(static_cast<std::size_t>(nb) * Nc, cplx{});
    std::vector<cplx> Gb;
    for (int b = 0; b < nb; ++b) {
        const double omega = kTwoPi * (b * grid_.sampleRate / grid_.nfft);
        cavity.modalGreen(omega, fc, Gb);
        if (Gb.size() != Nc) throw std::logic_error("panel coupling: modal Green's function set differs from couplingData");
        for (std::size_t n = 0; n < Nc; ++n) G_[static_cast<std::size_t>(b) * Nc + n] = Gb[n];
    }
}

cplx PanelCoupling::wallImpedance(int wall, int bin) const {
    return za_[static_cast<std::size_t>(wall) * static_cast<std::size_t>(grid_.numBins()) + static_cast<std::size_t>(bin)];
}

void PanelCoupling::solveBin(int bin, BinSolution& out) const {
    const std::size_t M = modes_.size();
    const std::size_t Nd = static_cast<std::size_t>(nd_);
    const std::size_t Nc = static_cast<std::size_t>(nc_);
    out.dZ.assign(Nd * Nd, cplx{});
    out.X.assign(M * Nd, cplx{});
    if (!opt_.coupleWalls || M == 0 || Nd == 0) return;

    const double omega = kTwoPi * (bin * grid_.sampleRate / grid_.nfft);
    const std::size_t b = static_cast<std::size_t>(bin);
    const cplx* G = &G_[b * Nc];
    const cplx jw = kJ * omega;

    // Wall-cavity sums (§9.2): B_kl = Σ_n S_nk G_n S_nl and Y_kj = Σ_n S_nk G_n Ψ̄_nj. S is real, so each cavity mode
    // contributes a rank-one update.
    Eigen::MatrixXcd A = Eigen::MatrixXcd::Zero(static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(M));
    Eigen::MatrixXcd Y = Eigen::MatrixXcd::Zero(static_cast<Eigen::Index>(M), static_cast<Eigen::Index>(Nd));
    Eigen::VectorXcd s(static_cast<Eigen::Index>(M));
    for (std::size_t n = 0; n < Nc; ++n) {
        for (std::size_t k = 0; k < M; ++k) s(static_cast<Eigen::Index>(k)) = S_[n * M + k];
        const Eigen::VectorXcd Gs = G[n] * s;
        A.noalias() += Gs * s.transpose();
        const std::vector<double>& psiBar = cavityData_.modes[n].psiBar;
        for (std::size_t j = 0; j < Nd; ++j)
            Y.col(static_cast<Eigen::Index>(j)).noalias() += (G[n] * psiBar[j]) * s;
    }

    // A = diag(ω_k²(1 + jη_k) − ω²) + jω(Z^ext + B), with Z^ext_kl = Z_a(wall) I_k I_l inside a wall and zero across walls
    // (§9.2). The diagonal carries the plate stiffness, the loss, and the Ritz mass of §9.1.
    for (std::size_t k = 0; k < M; ++k) {
        const CoupledMode& mk = modes_[k];
        const cplx za = wallImpedance(mk.wall, bin);
        for (std::size_t l = 0; l < M; ++l) {
            const CoupledMode& ml = modes_[l];
            cplx zext{};
            if (ml.wall == mk.wall) zext = za * (mk.I * ml.I);
            const Eigen::Index r = static_cast<Eigen::Index>(k), c = static_cast<Eigen::Index>(l);
            A(r, c) = jw * (A(r, c) + zext);
        }
        const double wk2 = mk.omega * mk.omega;
        A(static_cast<Eigen::Index>(k), static_cast<Eigen::Index>(k)) += cplx(wk2 - omega * omega, mk.eta * wk2);
    }

    // ξ = X U and ΔZ = −jω Yᵀ X (MODEL §9.2). A is complex symmetric, so ΔZ is symmetric by reciprocity.
    Eigen::PartialPivLU<Eigen::MatrixXcd> lu(A);
    const Eigen::MatrixXcd X = lu.solve(Y);
    const Eigen::MatrixXcd dZ = (-jw) * (Y.transpose() * X);
    for (std::size_t i = 0; i < Nd; ++i)
        for (std::size_t j = 0; j < Nd; ++j)
            out.dZ[i * Nd + j] = dZ(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
    for (std::size_t k = 0; k < M; ++k)
        for (std::size_t j = 0; j < Nd; ++j)
            out.X[k * Nd + j] = X(static_cast<Eigen::Index>(k), static_cast<Eigen::Index>(j));
}

} // namespace bw::panel
