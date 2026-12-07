#pragma once
// Front path of one driver: the axisymmetric region between the moving radiator (cap/cone/surround) and
// the aperture plane where the field is released into the half-space (MODEL.md §4.1–§4.2, §4.4).
// Multimodal (Bessel J0 duct modes) stair-case waveguide, driven by the structural modes' normal velocity,
// terminated by the baffled-aperture modal radiation impedance (Zorumski).
//
// Local speaker frame as in structure.hpp: z = 0 at the cone rim plane, +z toward the listener.
// The surround roll bulges forward to z = h_sur (surroundHeight); the radiator's own region therefore
// extends to z = h_sur with radius r_s = r_o + w_s.
// Front-loaded: aperture plane at z_ap = h_sur, radius r_s (the frame front sits at the top of the roll).
//   The baffle front plane is at z = −t_g (behind the aperture; used only for diffraction geometry).
// Rear-loaded: the frame flange + gasket (thickness t_g) sit between the rim plane and the baffle's back
//   face, so the baffle front plane is at z_b = t_g + t_b. Sections: radiator region up to h_sur (radius
//   r_s) → [if z_b > h_sur] gasket gap (radius frameOpeningRadius) up to t_g → cutout duct radius a_cut up
//   to z_b, with the edge profile (chamfer: conical flare of depth edgeSize; roundover: quarter-circle flare
//   of radius edgeSize, both widening toward the front) → aperture at z_ap = max(z_b, h_sur), radius
//   a_cut + flare. Steps from a narrower to a wider section expose a RIGID annulus (frame / baffle).
// Limit (test 8a): t_b → 0 and t_g → 0 ⇒ both mountings have the aperture at z = h_sur; the rear-loaded
//   aperture is wider (a_cut ≥ r_s) but its extra annulus is rigid at that plane, so the radiated field and
//   loads must converge (up to modal-truncation error).
#include <functional>
#include <memory>
#include <vector>
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/structure/structure.hpp"

namespace bw::waveguide {

struct FrontPathGeometry {
    Mounting mounting = Mounting::RearLoaded;
    double apertureZ = 0;          // local frame
    double apertureRadius = 0;     // m
    double baffleFrontZ = 0;       // local z of the baffle front plane (rear-loaded: t_g + t_b; front: −t_g)
    std::vector<double> sectionZ0, sectionZ1, sectionRadius;  // stair-case sections (diagnostic/UI)
};
FrontPathGeometry frontPathGeometry(const CabinetConfig& c, int driverIndex);

struct WaveguideOptions {
    int sections = 28;             // N_s
    int maxModes = 24;             // N_b cap
    int extraEvanescent = 4;
    int decimation = 4;            // evaluate every D-th bin, complex-cubic interpolate (MODEL §4.2)
};

class FrontPath {
public:
    // Precomputes everything for all bins of `grid` (decimated + interpolation). Deterministic.
    FrontPath(const CabinetConfig& c, int driverIndex, const structure::StructuralModes& modes,
              const FrequencyGrid& grid, const Air& air, const WaveguideOptions& opt = {});
    ~FrontPath();
    FrontPath(FrontPath&&) noexcept;
    FrontPath& operator=(FrontPath&&) noexcept;

    const FrontPathGeometry& geometry() const;
    int numStructuralModes() const;                 // M (= modes.omega.size())
    int numApertureModes() const;                   // N_ap: aperture radial modes exported for radiation

    // Generalised front load on the structural modes at bin k (M×M, row-major), N·s/m:
    //   F_n(front) = −Σ_n' Zf[n][n'] · a_n'   (a = modal velocities). Symmetric (reciprocity).
    void frontLoad(std::size_t k, std::vector<cplx>& Zf) const;

    // Aperture normal velocity at bin k: u_z(r) = Σ_m U_m ψ_m(r), U = T · a,  T is N_ap × M (row-major).
    void apertureTransfer(std::size_t k, std::vector<cplx>& T) const;
    // ψ_m(r) for the radiation module (r in m, 0..apertureRadius).
    std::vector<std::function<double(double)>> apertureProfiles() const;

    // Field inside the waveguide (between radiator and aperture plane), MODEL §4.2 item 3.
    // `pLocal` is in the local speaker frame. Returns false if the point is not inside.
    // Outputs per structural mode: pressure and g = (1/jk) m̂·∇p per unit modal velocity.
    bool interiorField(std::size_t k, const Vec3& pLocal, const Vec3& axisLocal,
                       std::vector<cplx>& pressure, std::vector<cplx>& gradient) const;

    // MODEL §4.4 diagnostic (Hz, 0 if none in band).
    double frontCavityResonanceHz() const;

    struct Impl;
private:
    std::unique_ptr<Impl> impl_;
};

// 1-D plane-wave (Webster) reference for test 8b: lowest eigenfrequency of frustum + cylinder, rigid at the
// neck section, flanged end correction 0.8216·a at the aperture (MODEL §4.4).
double websterFrontCavityHz(const CabinetConfig& c, int driverIndex, const Air& air);

// Modal radiation impedance matrix of a baffled circular aperture (Zorumski 1973), normalised by ρc/(πa²),
// for axisymmetric modes ψ_m = J0(α_m r/a), J0'(α_m) = 0, m,m' < n. Row-major n×n. Pure function of ka.
void zorumskiImpedance(double ka, int n, std::vector<cplx>& Z);

} // namespace bw::waveguide
