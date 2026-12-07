#pragma once
// Cone + dust cap + surround as a distributed structure (MODEL.md §3).
// Local speaker frame: axis = z (forward = toward the listener), z = 0 at the cone RIM plane (cone–surround
// joint), negative z behind it (toward the magnet). r = radial distance from the axis.
//
// Meridian geometry (MODEL §3.1):
//  * cone: r ∈ [r_vc, r_o], z_cone(r) = −h_c·u^(1+κ), u = (r_o − r)/(r_o − r_vc)  (κ = flare; 0 = straight)
//  * dust cap: spherical dome whose base circle (radius r_dc) sits on the cone at z_cone(r_dc), apex
//    h_dc in front of the base plane; covers r ∈ [0, r_dc]. The cone under the cap (r_vc..r_dc) is not
//    a front radiating surface (it is inside the cap).
//  * surround: half-roll from r_o to r_s = r_o + w_s, bulging forward by surroundHeight.
#include <string>
#include <vector>
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

namespace bw::structure {

struct StructuralModes {
    // Mode 0 is the suspension (≈ rigid-body) mode; n ≥ 1 are breakup modes.
    // Scaling: mode 0 has neckDisp[0] = 1 (unit axial voice-coil displacement) and modalMass[0] = M_md;
    // modes n ≥ 1 are mass-normalised (modalMass = 1 kg·(unit)², shapes in m per unit modal coordinate).
    // In-vacuo modal mechanical impedance (MODEL §3.4):
    //   n = 0: Z_0 = jωM_md + R_ms + 1/(jωC_ms)      (T/S values; the engine builds this)
    //   n ≥ 1: Z_n = modalMass[n]·(jω + ω_n²(1 + jη_n)/(jω))
    std::vector<double> omega;          // rad/s, in vacuo
    std::vector<double> lossFactor;     // η_n (n ≥ 1); entry 0 unused
    std::vector<double> modalMass;      // kg
    std::vector<double> neckDisp;       // axial displacement at the voice coil per unit modal coordinate
    std::vector<double> volumeDisp;     // q_n = Σ normalDisp·dS over the FRONT radiating surface, m³ per unit

    // Front radiating surface samples, ordered from the axis outward (cap → visible cone → surround).
    std::vector<double> r, z;           // sample position (local speaker frame), m
    std::vector<double> dS;             // TRUE surface area represented by the sample, m²
    std::vector<double> normalZ;        // z-component of the forward unit surface normal at the sample
    std::vector<std::vector<double>> normalDisp;  // [mode][sample] forward-normal displacement
    std::vector<std::vector<double>> axialDisp;   // [mode][sample] axial (z) displacement

    double rimRadius = 0;               // r_o
    double outerRadius = 0;             // r_s (surround outer edge)
    double dustCapApexZ = 0;            // z of the dust-cap apex (local frame, ≤ 0 usually)
    double neckZ = 0;                   // z of the neck (= −h_c)
    std::vector<std::string> warnings;  // e.g. |q_0/S_d − 1| > 5 %
};

struct StructureOptions {
    double fMax = 24000.0;              // compute modes up to 1.5·fMax
    int elementsPerBendingWavelength = 8;
    int minElements = 40;
    bool rigidOnly = false;             // force a single rigid mode (RigidOnly preset or breakup disabled)
};

// Builds the modal model per MODEL §3.2 (ShellFE), §3.3 (ModalTable) or rigid-only.
// Deterministic. Cost target < 5 ms.
StructuralModes computeModes(const SpeakerPreset& sp, double Mmd, const StructureOptions& opt);

// Geometry helpers shared with the waveguide and the UI.
double coneSurfaceZ(const ConeGeometry& g, double r);   // z_cone(r) for r ∈ [r_vc, r_o]
double dustCapApexZ(const ConeGeometry& g);
// Volume enclosed between the radiating surface and the rim plane z = 0 (the cone recess), m³.
double recessVolume(const ConeGeometry& g);

} // namespace bw::structure
