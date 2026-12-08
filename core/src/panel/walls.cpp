// The walls of a cabinet as plates (MODEL §9.0): cavity-face sizes, thicknesses, material with the tolex term (§9.3),
// boundary condition and cutouts (§9.1). The plate coordinates (u, v) of each wall follow the table of §9.0.
#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/panel/panel.hpp"
#include "boxwright/physics/materials.hpp"

namespace bw::panel {

std::vector<PlateSpec> wallSpecs(const CabinetConfig& c, double Lx, double Ly, double Lz) {
    const Cabinet& cab = c.cabinet;
    const PanelMaterial* mat = findPanelMaterial(cab.materialId);
    if (mat == nullptr) throw std::invalid_argument("panel: unknown panel material '" + cab.materialId + "'");

    // Tolex (§9.3): the surface mass adds to every wall, and its loss increment adds to the loss factor.
    double tolexMass = 0.0, tolexLoss = 0.0;
    if (cab.tolex) {
        const TolexProperties tx = tolexProperties();
        tolexMass = tx.surfaceMass;
        tolexLoss = tx.addedLossFactor;
    }

    auto plate = [&](WallId id, double a, double b, double h) {
        PlateSpec s;
        s.wall = id;
        s.a = a;
        s.b = b;
        s.h = h;
        s.youngsAlong = mat->youngsAlong;
        s.youngsAcross = mat->youngsAcross;
        s.shearModulus = mat->shearModulus;
        s.poisson = mat->poisson;
        s.surfaceMass = mat->density * h + tolexMass;  // m_s = ρh + m_tolex (§9.1, §9.3)
        s.lossFactor = mat->lossFactor + tolexLoss;     // η_k = η_mat + Δη_tolex (§9.3)
        s.boundary = cab.panelBoundary;
        return s;
    };

    std::vector<PlateSpec> out;
    out.reserve(static_cast<std::size_t>(kWallCount));

    // Baffle (§9.0, §9.1): a circular cutout of radius a_cut at each driver centre. The cone centres are in the cabinet
    // frame, and the plate coordinates are internal, x' = x − t_w and y' = y − t_w (§5.1).
    PlateSpec baffle = plate(WallId::Baffle, Lx, Ly, cab.baffleThickness);
    for (const DriverPlacement& d : cab.drivers)
        baffle.disks.push_back(DiskCutout{d.x - cab.wallThickness, d.y - cab.wallThickness, c.mounting.cutoutRadius});
    out.push_back(baffle);

    // Back (§9.0): a half-open back has its openings as rectangular cutouts, placed exactly as the cavity places its
    // opening patches (§5.5): centred at x' = L_x/2 and at openingCenterY in the internal frame, clamped to the wall. A
    // fully open back has no back plate.
    if (cab.backType != BackType::Open) {
        PlateSpec back = plate(WallId::Back, Lx, Ly, cab.backThickness);
        if (cab.backType == BackType::HalfOpen) {
            const double xc = 0.5 * Lx;
            const double yc = cab.openingCenterY - cab.wallThickness;
            RectCutout r;
            r.u0 = std::clamp(xc - 0.5 * cab.openingWidth, 0.0, Lx);
            r.u1 = std::clamp(xc + 0.5 * cab.openingWidth, 0.0, Lx);
            r.v0 = std::clamp(yc - 0.5 * cab.openingHeight, 0.0, Ly);
            r.v1 = std::clamp(yc + 0.5 * cab.openingHeight, 0.0, Ly);
            if (r.u1 > r.u0 && r.v1 > r.v0) back.rects.push_back(r);
        }
        out.push_back(back);
    }

    // Sides, bottom and top (§9.0): thickness t_w and no cutouts.
    out.push_back(plate(WallId::Left, Ly, Lz, cab.wallThickness));    // x = 0,  (u, v) = (y, z')
    out.push_back(plate(WallId::Right, Ly, Lz, cab.wallThickness));   // x = L_x
    out.push_back(plate(WallId::Bottom, Lx, Lz, cab.wallThickness));  // y = 0,  (u, v) = (x, z')
    out.push_back(plate(WallId::Top, Lx, Lz, cab.wallThickness));     // y = L_y
    return out;
}

} // namespace bw::panel
