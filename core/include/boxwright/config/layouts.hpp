#pragma once
// Standard layouts → driver placements, auto wiring, and config validation.
#include <string>
#include <vector>
#include "boxwright/config/cabinet_config.hpp"

namespace bw {

// Default driver centres for a layout on a baffle of the given external size (cabinet frame, m).
// 1x12: centred. 2x12: side by side at mid height. 4x12 / oversized: 2x2 grid.
// Spacing follows typical builds: 2x12 centres 0.31 m apart; 4x12 centres 0.31 m apart in x and y.
std::vector<DriverPlacement> defaultDriverPlacements(Layout layout, double width, double height);

// Typical external dimensions per layout (W, H, D in m), used by the UI when switching layout.
struct ExternalSize { double width, height, depth; };
ExternalSize defaultCabinetSize(Layout layout);

// Fill cabinet.drivers from the layout when layout != Custom (or when the list is empty).
void applyLayout(CabinetConfig& c);

// Resolve WiringKind::Auto: 1 driver → Parallel (trivial), 2 → Parallel, 4 → SeriesParallel, other N → Parallel.
WiringKind resolveWiring(const CabinetConfig& c);

// Effective mounting for driver i (override or cabinet-wide).
Mounting effectiveMounting(const CabinetConfig& c, int driverIndex);

// Physical validity checks (positive sizes, drivers fit on the baffle, cutout ≥ cone needs, internal
// dimensions > 0, opening fits the back panel…). Returns human-readable errors; empty = valid.
std::vector<std::string> validate(const CabinetConfig& c);

} // namespace bw
