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
#include <cstddef>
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
    // Stair-case sections requested from the geometry (the stair is built from the cone and frame geometry).
    int sections = 28;
    // Duct-mode count cap (MODEL §4.2); 1 = plane mode only (cylinder reference, tests).
    int maxModes = 24;
    // Evanescent modes kept above the propagating ones (MODEL §4.2). Each section s has a FIXED duct-mode count
    //   N_s = clamp(p_s + extraEvanescent, 3, maxModes),  p_s = propagating modes of section s at fMax,
    // frequency-independent so the exact solution is smooth in ω. The counts are made non-decreasing toward the
    // aperture (frontpath.cpp), and numApertureModes() returns the aperture's count.
    int extraEvanescent = 4;
    int decimation = 4;            // superseded by anchorSpacingHz (absolute anchors); ignored
    // MODEL §4.2 anchors: exact solves at f_j = j·anchorSpacingHz, absolute (independent of the grid), and
    // interpolation to the bins with a Kaiser-windowed sinc of kernelTaps taps (kernelBeta). See frontpath.cpp.
    double anchorSpacingHz = 20.0;
    int kernelTaps = 12;
    double kernelBeta = 8.0;
    // Executor for the independent anchor solves. Empty = serial. Called as parallelFor(count, body): body(i) must run
    // exactly once for every i in [0, count), on any thread and in any order. Each anchor writes only its own slot and
    // reads only the immutable setup, so the result is bit-identical for every executor. The module creates no threads.
    std::function<void(int count, const std::function<void(int)>& body)> parallelFor;
};

class FrontPath {
public:
    // Precomputes everything for all bins of `grid` (anchors + binding). Deterministic.
    FrontPath(const CabinetConfig& c, int driverIndex, const structure::StructuralModes& modes,
              const FrequencyGrid& grid, const Air& air, const WaveguideOptions& opt = {});
    // Absolute-anchor construction: solves the anchors on 0 … fMax (plus the kernel margin) without binding a
    // grid. Call bindGrid before using the per-bin accessors.
    FrontPath(const CabinetConfig& c, int driverIndex, const structure::StructuralModes& modes,
              double sampleRate, double fMax, const Air& air, const WaveguideOptions& opt = {});
    ~FrontPath();
    FrontPath(FrontPath&&) noexcept;
    FrontPath& operator=(FrontPath&&) noexcept;

    // Binds the frequency grid: precomputes the per-bin kernel taps. The grid's Nyquist must not exceed the fMax
    // of the absolute-anchor constructor (throws std::invalid_argument otherwise; construction-time only).
    void bindGrid(const FrequencyGrid& grid);

    const FrontPathGeometry& geometry() const;
    int numStructuralModes() const;                 // M (= modes.omega.size())
    int numApertureModes() const;                   // N_ap: the aperture section's duct-mode count (fixed, see WaveguideOptions)

    // Generalised front load on the structural modes at bin k (M×M, row-major), N·s/m:
    //   F_n(front) = −Σ_n' Zf[n][n'] · a_n'   (a = modal velocities). Symmetric (reciprocity).
    void frontLoad(std::size_t k, std::vector<cplx>& Zf) const;

    // Aperture normal velocity at bin k: u_z(r) = Σ_m U_m ψ_m(r), U = T · a,  T is N_ap × M (row-major).
    void apertureTransfer(std::size_t k, std::vector<cplx>& T) const;

    // Interior microphone operator on the bound grid (MODEL §4.2 item 3). For each bin k and structural mode n:
    //   op[k·M + n] = Σ_q w_q (α p_q[n] + (1 − α) g_q[n])(f_k),
    // where p_q and g_q are the interior pressure and g = (1/jk) m̂·∇p of point q per unit modal velocity.
    // One exact solve per anchor (state reused for all points), interpolated to the bins with the same kernel.
    // Bin 0 is zero. Returns the indices of points outside the waveguide (they contribute 0).
    std::vector<std::size_t> interiorMicOperator(const std::vector<Vec3>& pointsLocal, const std::vector<double>& weights,
                                                 const Vec3& axisLocal, double alpha, std::vector<cplx>& op) const;
    // The same operator split in two (additive): the anchor solves, which do not depend on the bound grid (absolute
    // anchors, MODEL §4.2), and the kernel binding to the bound grid. A caller that binds several grids for one mic
    // position (the §11.4 aliasing loop) solves the anchors once. Uses WaveguideOptions::parallelFor if set.
    struct InteriorAnchors {
        std::size_t M = 0, numAnchors = 0;
        std::vector<cplx> c;                // [j·M + n]
        std::vector<std::size_t> outside;   // indices of points outside the waveguide
    };
    // Throws std::invalid_argument when no point with a nonzero weight lies inside the waveguide: the operator would be
    // all zero, a silent IR (MODEL §8.1). Points outside are listed in `outside`, as above.
    InteriorAnchors interiorMicAnchors(const std::vector<Vec3>& pointsLocal, const std::vector<double>& weights,
                                       const Vec3& axisLocal, double alpha) const;
    void interiorMicOperator(const InteriorAnchors& anchors, std::vector<cplx>& op) const;
    // Axis-normal capsule disc inside one stair-case section (MODEL §10): true when the capsule axis is parallel to the
    // waveguide axis, the disc of radius `radius` about `centreLocal` lies in the section that holds its centre, no part of it
    // crosses a section wall, and the centre is not on a face shared by two sections. Only then does interiorDiscAnchors apply;
    // otherwise the quadrature path stays.
    bool discClosedFormApplies(const Vec3& centreLocal, double radius, const Vec3& axisLocal) const;
    // The anchors of interiorMicAnchors for that disc in closed form (Graf addition theorem, MODEL §10): one solve per
    // anchor at the centre, with the disc factor of every duct mode applied inside the modal sums. Throws
    // std::invalid_argument when the disc does not qualify (discClosedFormApplies is false).
    InteriorAnchors interiorDiscAnchors(const Vec3& centreLocal, double radius, const Vec3& axisLocal, double alpha) const;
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
