#pragma once
// Plate–cavity coupling (MODEL §9.2). The wall integrals S and I, the exterior impedances Z_a, and the cavity Green's
// functions G_n are fixed by the geometry, so they are computed once in the constructor (§9.6). Each bin then solves
// A ξ = Y U once for both the mouth correction ΔZ and the wall velocities ξ = X U.
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/panel.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"

namespace bw::panel {

struct CouplingOptions {
    // false: the walls do not move the mouth, so ΔZ ≡ 0 and ξ ≡ 0 exactly (the rigid-wall result of §5). This is a test
    // switch; the engine uses true whenever enablePanels is set.
    bool coupleWalls = true;
    // Limit f_c of the coupling sets (MODEL §9.2): cavity and plate modes with f ≤ maxHz couple to the walls. The engine keeps
    // the default; the convergence test (MODEL §9.7) changes it.
    double maxHz = constants::kPanelCouplingMaxHz;
};

// One coupled plate mode: a mode of wall `wall` (an index into walls()) with f_k ≤ f_c (MODEL §9.2).
struct CoupledMode {
    int wall = 0;
    int index = 0;       // mode index within its plate, ascending frequency
    double omega = 0;    // ω_k, rad/s
    double eta = 0;      // η_k (§9.1, §9.3)
    double I = 0;        // I_k = ∫_{wall∖cut} w_k dA, the net-volume weight per unit ξ_k (§9.2)
};

// Solution at one bin (MODEL §9.2).
struct BinSolution {
    std::vector<cplx> dZ;  // N×N row-major, Pa·s/m³: ΔZ = −jω Yᵀ A⁻¹ Y
    std::vector<cplx> X;   // M×N row-major: ξ = X·U for the mouth volume velocities U (N), from A⁻¹ Y
};

class PanelCoupling {
public:
    // The walls of the cabinet (wallSpecs) on the cavity's internal dimensions. The cavity must outlive nothing here:
    // everything the coupling needs is copied out of it.
    PanelCoupling(const CabinetConfig& c, const cavity::CavityModel& cavity, const Air& air, const FrequencyGrid& grid,
                  const CouplingOptions& opt = {});
    // Explicit walls, for tests and for radiation of a subset. Their sizes must be the cavity's internal faces (§9.0).
    PanelCoupling(std::vector<PlateSpec> walls, const cavity::CavityModel& cavity, const Air& air,
                  const FrequencyGrid& grid, const CouplingOptions& opt = {});

    int numDrivers() const { return nd_; }
    int numCoupledModes() const { return static_cast<int>(modes_.size()); }  // M
    int numCavityModes() const { return nc_; }                              // N_c (the cavity coupling set)
    const std::vector<PlateSpec>& walls() const { return walls_; }
    const std::vector<PlateModes>& plates() const { return plates_; }
    const std::vector<CoupledMode>& modes() const { return modes_; }
    const FrequencyGrid& grid() const { return grid_; }

    // Exterior impedance of wall w at a bin, Pa·s/m³: the p/U of a baffled rectangular piston of the wall's size
    // (radiation::baffledRectImpedance, §9.2). Zero at the DC bin.
    cplx wallImpedance(int wall, int bin) const;

    // Solution at one bin (MODEL §9.2). With coupleWalls = false the outputs are exactly zero.
    void solveBin(int bin, BinSolution& out) const;

private:
    FrequencyGrid grid_;
    CouplingOptions opt_;
    std::vector<PlateSpec> walls_;
    std::vector<PlateModes> plates_;
    std::vector<CoupledMode> modes_;
    cavity::CouplingData cavityData_;
    int nd_ = 0;
    int nc_ = 0;
    std::vector<double> S_;   // N_c×M row-major: S_nk = ∫ w_k Ψ_n dA over the cut wall (§9.2)
    std::vector<cplx> G_;     // bins×N_c row-major: G_n(ω_b) (§9.2)
    std::vector<cplx> za_;    // walls×bins row-major: Z_a of each wall (§9.2)
};

} // namespace bw::panel
