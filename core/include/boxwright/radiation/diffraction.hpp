#pragma once
// Edge diffraction of the cabinet (MODEL.md §8.4–§8.5): Biot–Tolstoy–Medwin edge-source model
// (Svensson, Fred & Vanderkooy 1999), evaluated as delay histograms (frequency-independent β).
#include <vector>
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace bw::radiation {

// External box in the cabinet frame: x ∈ [0, W], y ∈ [0, H], z ∈ [−D, 0] (front face at z = 0).
struct BoxShape { double width = 0, height = 0, depth = 0; };

struct Wedge {
    Vec3 start, end;            // edge endpoints
    Vec3 faceNormalA, faceNormalB;  // outward normals of the two faces meeting at the edge
    double exteriorAngle = 0;   // θ_W, rad (box edge: 3π/2)
};
std::vector<Wedge> boxEdges(const BoxShape& box);   // the 12 edges

struct DiffractionOptions {
    double maxEdgeStep = 0.0;   // ≤ 0 → auto: λ_min/4 at fs/2 (but ≥ 2 mm)
};

// First-order diffraction over the 4 FRONT edges for a point source of unit volume velocity located on the
// front face (z = 0) at `source`, radiating into the front half-space. Consistent with the direct field
// pointSourceSpectra(source, 2.0, …) (rigid-face doubling). Each edge point's contribution is weighted in
// frequency by the grazing directivity of a baffled piston of radius `apertureRadius` (2J1(ka)/(ka)).
// Outputs the DIFFRACTED pressure and gradient g = (1/jk) m̂·∇p only (add to the direct field).
void frontEdgeDiffraction(const BoxShape& box, const Vec3& source, double apertureRadius, const FieldPoint& fp,
                          const FrequencyGrid& grid, const Air& air, std::vector<cplx>& pressure,
                          std::vector<cplx>& gradient, const DiffractionOptions& opt = {});

// Second-order (back edge → front edge) diffraction for a unit-volume-velocity point source on the back
// face (z = −D), consistent with pointSourceSpectra(source, 2.0, …) on that face. Paths over the top,
// bottom, left and right sides. For a field point in front of the box (z > 0).
void rearToFrontDiffraction(const BoxShape& box, const Vec3& source, const FieldPoint& fp,
                            const FrequencyGrid& grid, const Air& air, std::vector<cplx>& pressure,
                            std::vector<cplx>& gradient, const DiffractionOptions& opt = {});

} // namespace bw::radiation
