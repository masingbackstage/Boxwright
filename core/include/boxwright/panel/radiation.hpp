#pragma once
// Panel radiation to the microphone (MODEL §9.4) and the monopole power diagnostics (MODEL §9.5).
//
// The panel field at a bin is p_pan = Σ_k jω ξ_k T_k, with ξ = X U from PanelCoupling::solveBin and T_k the unit-velocity
// transfer of coupled mode k to the microphone. The transfers do not depend on the drive, so they are computed once per
// microphone pose and geometry (§9.6). The grille (§8.6) multiplies the baffle paths only, so they are kept apart.
#include <cstddef>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/coupling.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace bw::panel {

// The microphone as the panel sees it (MODEL §8.2, §10): the diaphragm quadrature (field points with weights) and the
// first-order pattern α. The output of a field point is α·p + (1−α)·g, summed with the weights.
struct MicPose {
    std::vector<radiation::FieldPoint> points;
    std::vector<double> weights;
    double alpha = 1.0;
};

// Transfer of every coupled mode to one microphone pose (MODEL §9.4), per unit jω ξ_k. Stored [mode][bin], row-major.
struct PanelTransfer {
    std::size_t numModes = 0;
    std::size_t numBins = 0;
    std::vector<cplx> baffle;  // direct Rayleigh and baffle-edge paths: these pass the grille (§8.6)
    std::vector<cplx> free;    // side, top, bottom and back paths: no grille
};

// Transfers of all coupled modes of `pc` to `mic` (MODEL §9.4). The cabinet gives the walls' placement in the cabinet frame:
// front face at z = 0, baffle thickness t_b, wall thickness t_w (§9.0). Returns zero transfers for an empty set.
PanelTransfer computePanelTransfer(const PanelCoupling& pc, const CabinetConfig& c, const MicPose& mic, const Air& air);

// Panel pressure at one bin for the wall velocities ξ (M values) of that bin, with the grille transmission `grille` at that
// bin (1 without a grille): p = Σ_k jω ξ_k (grille·baffle[k][b] + free[k][b]), MODEL §9.4.
cplx panelPressureAtBin(const PanelTransfer& t, int bin, double omega, const std::vector<cplx>& xi, cplx grille);

// Monopole power radiated by each wall at one bin (MODEL §9.5): P_w = ½ Re(Z_a,w) |Σ_{k∈w} jω ξ_k I_k|². One value per wall of
// pc.walls(), in that order. `xi` holds the M wall velocities of the bin.
std::vector<double> wallRadiatedPower(const PanelCoupling& pc, int bin, const std::vector<cplx>& xi);

} // namespace bw::panel
