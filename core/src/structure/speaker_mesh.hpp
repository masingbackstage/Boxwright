#pragma once
// INTERNAL to the structure module. Speaker meridian → shell FE mesh, and the front-radiating surface samples
// (MODEL.md §3.1–§3.2). Geometry follows structure.hpp:
//   apex (r=0) ── dust cap (spherical dome, base r_dc) ── J (cap base on the cone) ── visible cone ── rim r_o
//                                                  │                                     └── surround ── r_s
//                                                  └── cone under the cap ── neck (r_vc)
// The cone under the cap is structure only (carries the cap); the cap, visible cone and surround are the front.
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/structure/structure.hpp"
#include "shell_fe.hpp"

namespace bw::structure::detail {

// One Gauss point of a front-radiating element, in the local speaker frame.
struct FrontSample {
    double r = 0, z = 0;     // position, m
    double dS = 0;           // represented surface area 2πr·w·L, m²
    double tr = 1, tz = 0;   // meridian unit tangent (radial, axial)
    double nr = 0, nz = 1;   // FORWARD unit normal (radial, axial) = (−tz, tr): left of the outward traversal
    double sArc = 0;         // normalised meridian arc length from the neck (0) to the outer edge (1); cap → J
    int region = 0;          // 0 cap, 1 cone, 2 surround
    int element = -1;        // FE element, and local coordinate ξ on it (for the displacement field)
    double xi = 0;
    double sigma = 0;        // surface mass ρ·t of the region, kg/m² (mass-area weight for shape families)
};

struct SpeakerMesh {
    fe::Mesh mesh;
    std::vector<FrontSample> samples;     // cap → visible cone → surround, kGaussPoints per front element
    double lengthIn = 0;                  // neck → J along the cone under the cap, m
    double lengthOut = 0;                 // J → rim, m
    double lengthSur = 0;                 // rim → outer edge along the roll, m
    double lengthCap = 0;                 // apex → J along the dome, m
    double lengthTotal = 0;               // lengthIn + lengthOut + lengthSur (the s normalisation)
    double apexZ = 0;                     // dust-cap apex
    double junctionZ = 0;                 // z of the cap base on the cone
};

// Builds the mesh with element counts from the flexural wavelength rule at ω* = 2π·1.5·fMax (MODEL §3.2):
//   λ_b = 2π (D/(ρt))^{1/4} / sqrt(ω*),  h ≤ λ_b / elementsPerBendingWavelength, per region; at least
//   minElements in total and at least 6 surround elements (half-roll resolution).
SpeakerMesh buildSpeakerMesh(const SpeakerPreset& sp, const StructureOptions& opt);

// Plate bending wavelength of a material at angular frequency ω (m), MODEL §3.2.
double flexuralWavelength(const ShellMaterial& m, double omega);

} // namespace bw::structure::detail
