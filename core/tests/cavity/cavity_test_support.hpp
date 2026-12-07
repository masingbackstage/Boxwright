#pragma once
// Shared helpers for the cavity test translation units (not a test itself).
#include <optional>
#include <utility>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"

namespace bw::cavity_test {

// Cabinet whose INTERNAL box is Lx × Ly × Lz (MODEL §5.1). Walls 18 mm, baffle `baffleThickness` (default 18 mm),
// back 12 mm (none for an open back). Driver centres are given in the internal frame and converted to the
// cabinet frame by adding the wall thickness t_w.
inline CabinetConfig makeCabinet(double Lx, double Ly, double Lz, BackType back,
                                 const std::vector<std::pair<double, double>>& driversInternalXY,
                                 double baffleThickness = 0.018) {
    CabinetConfig c;
    Cabinet& cab = c.cabinet;
    cab.wallThickness = 0.018;
    cab.baffleThickness = baffleThickness;
    cab.backThickness = 0.012;
    cab.backType = back;
    const double tBack = back == BackType::Open ? 0.0 : cab.backThickness;
    cab.width = Lx + 2.0 * cab.wallThickness;
    cab.height = Ly + 2.0 * cab.wallThickness;
    cab.depth = Lz + cab.baffleThickness + tBack;
    cab.drivers.clear();
    for (const auto& [x, y] : driversInternalXY)
        cab.drivers.push_back(DriverPlacement{x + cab.wallThickness, y + cab.wallThickness, std::nullopt});
    return c;
}

} // namespace bw::cavity_test
