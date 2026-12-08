// Internal geometry, rigid-wall mode enumeration, wall losses (MODEL §5.1–§5.4).
#include <algorithm>
#include <cmath>
#include <cstddef>

#include "boxwright/cavity/crosssection.hpp"
#include "boxwright/physics/constants.hpp"
#include "impl.hpp"

namespace bw::cavity {

InternalGeometry internalGeometry(const CabinetConfig& c) {
    const Cabinet& cab = c.cabinet;
    const bool open = cab.backType == BackType::Open;   // fully open back: no back panel (MODEL §5.1)
    InternalGeometry g;
    g.Lx = cab.width - 2.0 * cab.wallThickness;
    g.Ly = cab.height - 2.0 * cab.wallThickness;
    g.Lz = cab.depth - cab.baffleThickness - (open ? 0.0 : cab.backThickness);
    g.crossSectionArea = g.Ly * g.Lz;
    if (cab.layout == Layout::L4x12Slant) {
        // Slanted box (MODEL §5.6.1): a prism over Ω with V_box = L_x·A_Ω and S_int = 2A_Ω + L_x·P_Ω. slantSection
        // throws for an inadmissible slant (§5.6.7(iv)).
        const SlantSection s = slantSection(c);
        g.crossSectionArea = s.area;
        g.Vbox = g.Lx * s.area;
        g.surfaceArea = 2.0 * s.area + g.Lx * s.perimeter;
    } else {
        g.Vbox = g.Lx * g.Ly * g.Lz;
        g.surfaceArea = 2.0 * (g.Lx * g.Ly + g.Ly * g.Lz + g.Lx * g.Lz);
    }
    // Drivers' magnet/basket and bracing are removed from the compliance only (MODEL §5.1).
    const double nDrv = static_cast<double>(cab.drivers.size());
    g.Vnet = g.Vbox - nDrv * c.speaker.geometry.displacementVolume - cab.bracingVolume;
    return g;
}

std::vector<ModeIndex> enumerateModes(double Lx, double Ly, double Lz, double c, double fMax) {
    // f = (c/2)√(ax²+ay²+az²) with a = n/L. Index bounds from f ≥ (c/2)·n/L.
    const int mx = static_cast<int>(std::floor(2.0 * fMax * Lx / c)) + 1;
    const int my = static_cast<int>(std::floor(2.0 * fMax * Ly / c)) + 1;
    const int mz = static_cast<int>(std::floor(2.0 * fMax * Lz / c)) + 1;
    std::vector<ModeIndex> out;
    for (int nx = 0; nx <= mx; ++nx) {
        for (int ny = 0; ny <= my; ++ny) {
            for (int nz = 0; nz <= mz; ++nz) {
                const double ax = nx / Lx, ay = ny / Ly, az = nz / Lz;
                const double f = 0.5 * c * std::sqrt(ax * ax + ay * ay + az * az);
                const bool zero = nx == 0 && ny == 0 && nz == 0;
                if (f < fMax || zero) out.push_back(ModeIndex{nx, ny, nz, f});
            }
        }
    }
    std::sort(out.begin(), out.end(), [](const ModeIndex& p, const ModeIndex& q) {
        if (p.frequency != q.frequency) return p.frequency < q.frequency;
        if (p.nx != q.nx) return p.nx < q.nx;
        if (p.ny != q.ny) return p.ny < q.ny;
        return p.nz < q.nz;
    });
    return out;
}

// e-factor of a cosine index: ε_0 = 1, ε_{n>0} = 2 → Λ_n = Π 1/ε (MODEL §5.2). The wall integral of
// cos² over one tangential index gives L·e with e = 1/ε.
static double eFactor(int n) { return n == 0 ? 1.0 : 0.5; }

std::size_t CavityModel::Impl::tri(int a, int b) const {
    if (a > b) std::swap(a, b);
    const long long A = a, N = nPort;
    return static_cast<std::size_t>(A * N - A * (A - 1) / 2 + (b - a));
}

double CavityModel::Impl::reBeta(double f) const {
    // Bare walls: Re β = α/8 (Paris relation for a small locally-reacting admittance, London 1950;
    // Kuttruff, Room Acoustics). Lined fraction: β = ρc/Z_s with the Miki layer (MODEL §5.3).
    const double bare = constants::kBareWoodAbsorption / 8.0;
    if (!lined) return bare;
    const cplx zs = porousLayerSurfaceImpedance(f, sigma, liningD, air);
    const double lin = std::real(air.rhoC() / zs);
    return (1.0 - coverage) * bare + coverage * lin;
}

double CavityModel::Impl::decay(int nx, int ny, int nz, double frequency) const {
    if (!opt.enableLosses) return 0.0;
    const bool zero = nx == 0 && ny == 0 && nz == 0;
    const double beta = reBeta(zero ? tuning::kNominalLiningHz : frequency);
    const double ex = eFactor(nx), ey = eFactor(ny), ez = eFactor(nz);
    // ∮ Ψ² dS over the walls (MODEL §5.3): two walls ⊥ x, two ⊥ y, and the baffle and back ⊥ z. The
    // opening removes its area from the back wall; openings are ports, not absorbing walls.
    const double areaX = 2.0 * geo.Ly * geo.Lz * ey * ez;
    const double areaY = 2.0 * geo.Lx * geo.Lz * ex * ez;
    const double areaZ = (2.0 * geo.Lx * geo.Ly - openArea) * ex * ey;
    const double lambda = ex * ey * ez;
    // δ_n = c/(2Λ_n V) · Σ_w Re β_w ∫_w Ψ² dS. Lining is uniform over the walls, so β is common.
    // The modal volume is the full box (V_net is used only for the n = 0 compliance; MODEL §5.1, §5.3).
    return air.c / (2.0 * lambda * geo.Vbox) * beta * (areaX + areaY + areaZ);
}

double CavityModel::Impl::decayPrism(int nx, double boundary, bool zero, double frequency) const {
    if (!opt.enableLosses) return 0.0;
    const double beta = reBeta(zero ? tuning::kNominalLiningHz : frequency);
    // MODEL §5.6.4. The end walls x' = 0 and x' = L_x (cos² = 1) give 2A_Ω; the lateral walls give (L_x/ε_nx)∮Φ_m² ds.
    // Multiplying the wall integral by 1/Λ_n = ε_nx gives the bracket below; the modal volume is V_box = L_x·A_Ω.
    const double eps = nx == 0 ? 1.0 : 2.0;  // ε_nx (MODEL §5.2)
    return air.c * beta / (2.0 * geo.Vbox) * (2.0 * eps * geo.crossSectionArea + geo.Lx * boundary);
}

} // namespace bw::cavity
