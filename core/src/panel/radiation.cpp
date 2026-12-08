// Panel radiation to the microphone (MODEL §9.4) and the monopole power diagnostics (MODEL §9.5).
//
// Paths (MODEL §9.4):
//   baffle, direct  : Rayleigh integral over the plate minus cutouts with each mode shape, as a delay histogram per mode
//   baffle, edges   : the net volume I_k at the baffle centre, first-order BTM over the four front edges (radiation module)
//   side/top/bottom : the net volume at the wall centre, monopole into the wall's half-space, plus the single front edge
//   back            : second-order rear-to-front diffraction from the back centre (the direct path fails the half-space test)
// The field point of each path is combined through the first-order microphone α·p + (1−α)·g (MODEL §8.2, §10).
#include "boxwright/panel/radiation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/panel/edge.hpp"
#include "boxwright/panel/panel.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace bw::panel {
namespace {

// A wall's plate coordinates in the cabinet frame (MODEL §9.0): a plate point (a, b) of the wall is origin + u·a + v·b.
// `normal` is the outward normal. The frames follow the cavity's internal coordinates: the baffle and back use
// (u, v) = (x − t_w, y − t_w); the sides use (y − t_w, z′) and top/bottom use (x − t_w, z′), where z′ = 0 at the inside of the
// baffle, so z = −t_b − z′.
struct WallFrame {
    Vec3 origin, u, v, normal;
};

WallFrame wallFrame(WallId w, const Cabinet& cab) {
    const double W = cab.width, H = cab.height, D = cab.depth;
    const double tw = cab.wallThickness, tb = cab.baffleThickness;
    switch (w) {
        case WallId::Baffle: return {{tw, tw, 0.0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        case WallId::Back:   return {{tw, tw, -D}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}};
        case WallId::Left:   return {{0.0, tw, -tb}, {0, 1, 0}, {0, 0, -1}, {-1, 0, 0}};
        case WallId::Right:  return {{W, tw, -tb}, {0, 1, 0}, {0, 0, -1}, {1, 0, 0}};
        case WallId::Bottom: return {{tw, 0.0, -tb}, {1, 0, 0}, {0, 0, -1}, {0, -1, 0}};
        case WallId::Top:    return {{tw, H, -tb}, {1, 0, 0}, {0, 0, -1}, {0, 1, 0}};
    }
    return {};
}

Vec3 pointOf(const WallFrame& f, double a, double b) { return f.origin + f.u * a + f.v * b; }

// Equal-area radius of a plate, the directivity radius of its edge paths (MODEL §8.4, §9.4).
double equalAreaRadius(const PlateSpec& s) { return std::sqrt(s.a * s.b / kPi); }

// The single front edge that a side, top or bottom wall meets (MODEL §9.4): the edge on the front face (z = 0) at the wall's
// outer plane. The box edges are exact, so the comparisons use a small tolerance on the box dimensions.
radiation::Wedge frontEdgeOf(WallId w, const radiation::BoxShape& box) {
    const double eps = 1e-12;
    for (const radiation::Wedge& e : radiation::boxEdges(box)) {
        if (std::abs(e.start.z) > eps || std::abs(e.end.z) > eps) continue;
        bool match = false;
        switch (w) {
            case WallId::Left:   match = std::abs(e.start.x) < eps && std::abs(e.end.x) < eps; break;
            case WallId::Right:  match = std::abs(e.start.x - box.width) < eps && std::abs(e.end.x - box.width) < eps; break;
            case WallId::Bottom: match = std::abs(e.start.y) < eps && std::abs(e.end.y) < eps; break;
            case WallId::Top:    match = std::abs(e.start.y - box.height) < eps && std::abs(e.end.y - box.height) < eps; break;
            default: break;
        }
        if (match) return e;
    }
    throw std::logic_error("panel radiation: a side, top or bottom wall has no front edge on this box");
}

} // namespace

PanelTransfer computePanelTransfer(const PanelCoupling& pc, const CabinetConfig& c, const MicPose& mic, const Air& air) {
    const Cabinet& cab = c.cabinet;
    const FrequencyGrid& grid = pc.grid();
    const std::size_t nb = grid.numBins();
    const std::size_t M = static_cast<std::size_t>(pc.numCoupledModes());
    const std::vector<CoupledMode>& modes = pc.modes();
    const std::vector<PlateSpec>& walls = pc.walls();
    const std::size_t nm = mic.points.size();

    PanelTransfer out;
    out.numModes = M;
    out.numBins = nb;
    out.baffle.assign(M * nb, cplx{});
    out.free.assign(M * nb, cplx{});
    if (M == 0 || nm == 0) return out;

    const double alpha = mic.alpha;
    const radiation::BoxShape box{cab.width, cab.height, cab.depth};
    // Combines a field point's pressure and gradient with the microphone pattern: α·p + (1−α)·g (MODEL §8.2).
    auto combine = [alpha](const cplx& p, const cplx& g) { return alpha * p + (1.0 - alpha) * g; };

    // ---- baffle, direct and edges (MODEL §9.4, §8.1, §8.4)
    for (std::size_t w = 0; w < walls.size(); ++w) {
        if (walls[w].wall != WallId::Baffle) continue;
        const PlateModes& plate = pc.plates()[w];
        const WallFrame bf = wallFrame(WallId::Baffle, cab);
        std::vector<std::size_t> bm;  // coupled modes of the baffle
        for (std::size_t k = 0; k < M; ++k)
            if (modes[k].wall == static_cast<int>(w)) bm.push_back(k);
        const std::size_t Mb = bm.size();
        const std::vector<QuadPoint>& quad = plate.quadrature();
        const std::size_t Q = quad.size();

        // Plate points and mode shapes, once per baffle (the quadrature of §8.1 is the mode quadrature of §9.1).
        std::vector<Vec3> y(Q);
        std::vector<double> shapes(Q * Mb);
        for (std::size_t j = 0; j < Q; ++j) {
            y[j] = pointOf(bf, quad[j].u, quad[j].v);
            for (std::size_t i = 0; i < Mb; ++i) shapes[j * Mb + i] = plate.shape(modes[bm[i]].index, quad[j].u, quad[j].v);
        }

        if (Mb > 0) {
            // Delay span of all (mic point, plate point) pairs.
            double tMin = std::numeric_limits<double>::infinity(), tMax = 0.0;
            for (std::size_t m = 0; m < nm; ++m)
                for (std::size_t j = 0; j < Q; ++j) {
                    const double r = (mic.points[m].position - y[j]).norm();
                    tMin = std::min(tMin, r / air.c);
                    tMax = std::max(tMax, r / air.c);
                }
            // Two histogram sets: H1 carries the jωρ term, H2 the ρc term (MODEL §9.4). With α = 1 the H2 weights vanish.
            std::vector<radiation::DelayHistogram> H1, H2;
            H1.reserve(Mb);
            for (std::size_t i = 0; i < Mb; ++i) H1.emplace_back(grid, tMin, tMax);
            if (alpha < 1.0) {
                H2.reserve(Mb);
                for (std::size_t i = 0; i < Mb; ++i) H2.emplace_back(grid, tMin, tMax);
            }
            std::vector<double> w1(Mb), w2(Mb);
            for (std::size_t m = 0; m < nm; ++m) {
                const radiation::FieldPoint& fp = mic.points[m];
                for (std::size_t j = 0; j < Q; ++j) {
                    // Half-space test (MODEL §9.4): the baffle radiates only into n̂·(R − y) > 0.
                    const Vec3 d = fp.position - y[j];
                    if (bf.normal.dot(d) <= 0.0) continue;
                    const double r = d.norm();
                    const double cosm = fp.axis.dot(d) / r;  // m̂·r̂, with m̂ the microphone axis (MODEL §8.2)
                    const double q = mic.weights[m] * quad[j].weight;
                    for (std::size_t i = 0; i < Mb; ++i) {
                        const double s = q * shapes[j * Mb + i];
                        w1[i] = s * (alpha - (1.0 - alpha) * cosm) / (2.0 * kPi * r);
                        w2[i] = alpha < 1.0 ? s * (1.0 - alpha) * cosm / (2.0 * kPi * r * r) : 0.0;
                    }
                    const double tau = r / air.c;
                    radiation::DelayHistogram::addToSet(H1, tau, w1);
                    if (alpha < 1.0) radiation::DelayHistogram::addToSet(H2, tau, w2);
                }
            }
            // Per unit normal velocity the output is jωρ·S1 − ρc·S2 (MODEL §9.4); the mode's unit is jω ξ_k w_k.
            std::vector<cplx> S1, S2;
            for (std::size_t i = 0; i < Mb; ++i) {
                H1[i].spectrum(S1);
                if (alpha < 1.0) H2[i].spectrum(S2);
                for (std::size_t b = 0; b < nb; ++b) {
                    const double om = grid.omega(b);
                    const cplx t2 = alpha < 1.0 ? S2[b] : cplx{};
                    out.baffle[bm[i] * nb + b] += kJ * (om * air.rho) * S1[b] - air.rhoC() * t2;
                }
            }
        }

        // Baffle edges (MODEL §9.4): the net volume of each mode, I_k, as a point source at the baffle centre. The source is on
        // the front face, so the radiation module's front-edge sum applies directly.
        const PlateSpec& bs = walls[w];
        const Vec3 centre = pointOf(bf, 0.5 * bs.a, 0.5 * bs.b);
        const double aR = equalAreaRadius(bs);
        std::vector<cplx> E(nb, cplx{});
        for (std::size_t m = 0; m < nm; ++m) {
            std::vector<cplx> p, g;
            radiation::frontEdgeDiffraction(box, centre, aR, mic.points[m], grid, air, p, g);
            for (std::size_t b = 0; b < nb; ++b) E[b] += mic.weights[m] * combine(p[b], g[b]);
        }
        for (const std::size_t k : bm)
            for (std::size_t b = 0; b < nb; ++b) out.baffle[k * nb + b] += modes[k].I * E[b];
    }

    // ---- side, top, bottom and back walls (MODEL §9.4): net volume per wall, unit U_w, times I_k
    for (std::size_t w = 0; w < walls.size(); ++w) {
        const WallId id = walls[w].wall;
        if (id == WallId::Baffle) continue;
        const WallFrame f = wallFrame(id, cab);
        const PlateSpec& s = walls[w];
        const Vec3 centre = pointOf(f, 0.5 * s.a, 0.5 * s.b);
        std::vector<cplx> T(nb, cplx{});
        if (id == WallId::Back) {
            // Only the second-order rear-to-front path reaches the front; the direct path fails the half-space test.
            for (std::size_t m = 0; m < nm; ++m) {
                std::vector<cplx> p, g;
                radiation::rearToFrontDiffraction(box, centre, mic.points[m], grid, air, p, g);
                for (std::size_t b = 0; b < nb; ++b) T[b] += mic.weights[m] * combine(p[b], g[b]);
            }
        } else {
            // Monopole into the half-space of the outward normal (factor 2: a source in a rigid face), plus the single front
            // edge the wall meets (MODEL §9.4). Both obey the half-space test for the direct term.
            const radiation::Wedge edge = frontEdgeOf(id, box);
            const double aR = equalAreaRadius(s);
            for (std::size_t m = 0; m < nm; ++m) {
                const radiation::FieldPoint& fp = mic.points[m];
                std::vector<cplx> p, g;
                if (f.normal.dot(fp.position - centre) > 0.0) {
                    radiation::pointSourceSpectra(centre, 2.0, fp, grid, air, p, g);
                    for (std::size_t b = 0; b < nb; ++b) T[b] += mic.weights[m] * combine(p[b], g[b]);
                }
                singleEdgeDiffraction(edge, centre, aR, fp, grid, air, p, g);
                for (std::size_t b = 0; b < nb; ++b) T[b] += mic.weights[m] * combine(p[b], g[b]);
            }
        }
        for (std::size_t k = 0; k < M; ++k) {
            if (modes[k].wall != static_cast<int>(w)) continue;
            for (std::size_t b = 0; b < nb; ++b) out.free[k * nb + b] += modes[k].I * T[b];
        }
    }
    return out;
}

cplx panelPressureAtBin(const PanelTransfer& t, int bin, double omega, const std::vector<cplx>& xi, cplx grille) {
    const std::size_t b = static_cast<std::size_t>(bin);
    cplx p{};
    for (std::size_t k = 0; k < t.numModes; ++k)
        p += kJ * (omega * xi[k]) * (grille * t.baffle[k * t.numBins + b] + t.free[k * t.numBins + b]);
    return p;
}

std::vector<double> wallRadiatedPower(const PanelCoupling& pc, int bin, const std::vector<cplx>& xi) {
    const double omega = kTwoPi * pc.grid().frequency(static_cast<std::size_t>(bin));
    const std::size_t nw = pc.walls().size();
    std::vector<cplx> U(nw, cplx{});
    for (std::size_t k = 0; k < pc.modes().size(); ++k) {
        const CoupledMode& m = pc.modes()[k];
        U[static_cast<std::size_t>(m.wall)] += kJ * (omega * xi[k]) * m.I;  // U_ext = Σ jω ξ_k I_k (MODEL §9.5)
    }
    std::vector<double> P(nw, 0.0);
    for (std::size_t w = 0; w < nw; ++w) P[w] = 0.5 * pc.wallImpedance(static_cast<int>(w), bin).real() * std::norm(U[w]);
    return P;
}

} // namespace bw::panel
