#pragma once
// Panel edge paths (MODEL §9.4, §8.4): the single-edge first-order Biot–Tolstoy–Medwin term for a point source anywhere on
// the cabinet. It is the per-edge term of radiation::frontEdgeDiffraction generalised to any source point. The edge
// geometry (radiation::boxEdges) and the delay histogram are shared with the radiation module. The β kernel is written
// here because the radiation module keeps it internal. The four front-edge terms of a front-face source sum to
// frontEdgeDiffraction (test [panel][edge]).
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace bw::panel {

// Pressure and microphone gradient g = (1/jk) m̂·∇p (MODEL §8.2) diffracted by the single edge `edge` alone, per unit
// volume velocity of a point source at `source` (the source sits on one of the edge's faces). `apertureRadius` weights the
// edge by the grazing directivity 2J1(ka)/(ka) of a baffled piston of that radius (MODEL §8.4); ≤ 0 means weight 1.
// The outputs are the diffracted part only and are added to the direct field by the caller.
void singleEdgeDiffraction(const radiation::Wedge& edge, const Vec3& source, double apertureRadius,
                           const radiation::FieldPoint& fp, const FrequencyGrid& grid, const Air& air,
                           std::vector<cplx>& pressure, std::vector<cplx>& gradient,
                           const radiation::DiffractionOptions& opt = {});

} // namespace bw::panel
