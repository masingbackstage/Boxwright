// Panel materials for the plate model (MODEL §9.1) and the tolex covering (MODEL §9.3). The plate model is phase 4
// (PLAN.md), so nothing here is used by the core until then.
//
// Provenance. The project's material specification gives a range for most values. Each entry uses the midpoint of its
// range and says so in its source string. Where a value was not found in the document it is attributed to, the source
// string says "unverified". Shear moduli and Poisson ratios were not given as ranges; each source string says how its
// value was obtained. The values are generic and approximate and have not been calibrated against measurements.
//
// Units: Pa for moduli, kg/m³ for density, dimensionless loss factors.
#include "boxwright/physics/materials.hpp"

namespace bw {
namespace {

constexpr double kGPa = 1.0e9;  // Pa per GPa

// G_xy / E_x for birch plywood: 520 MPa shear against 7000 MPa Young's modulus, the EN 12369-2 pair for a 700 kg/m³
// board, as tabulated in MDPI Forests 16 (art. 1630). Applied to the ply entries because no shear value was located
// for them. See their source strings.
constexpr double kPlyShearToModulus = 520.0 / 7000.0;

} // namespace

const std::vector<PanelMaterial>& panelMaterials() {
    static const std::vector<PanelMaterial> table = {
        {
            "birch_ply",
            "Birch plywood",
            11.0 * kGPa,                       // E_x: midpoint of 10–12 GPa (along grain)
            7.0 * kGPa,                        // E_y: midpoint of 6–8 GPa (across grain)
            11.0 * kGPa * kPlyShearToModulus,  // G_xy: derived from E_x (see source)
            0.30,                              // ν_xy: assumed
            680.0,                             // kg/m³: as given (no range)
            0.015,                             // η: midpoint of 0.01–0.02
            "E_x, E_y: midpoints of the 10–12 GPa along-grain and 6–8 GPa across-grain ranges for birch plywood in the "
            "Handbook of Finnish Plywood (2002), as stated in the project's material specification. The handbook was not "
            "located, so these are unverified. Density 680 kg/m³: as stated in the same specification, unverified. "
            "G_xy = E_x × 520/7000: the birch-plywood shear-to-modulus pair in MDPI Forests 16 (art. 1630), which cites "
            "EN 12369-2; derived, not a handbook value. That MDPI table gives E = 7000 MPa for birch plywood, which "
            "conflicts with the 10–12 GPa along-grain range used here. MODEL §9.1 names EN 789 type tables or manufacturer "
            "sheets for ply values; neither was located. ν_xy = 0.3: assumed. η = 0.015: midpoint of 0.01–0.02 for "
            "wood-based plates, Cremer, Heckl & Petersson, Structure-Borne Sound (table not verified)."},
        {
            "poplar_ply",
            "Poplar plywood",
            7.0 * kGPa,                        // E_x: midpoint of 6–8 GPa
            3.5 * kGPa,                        // E_y: midpoint of 3–4 GPa
            7.0 * kGPa * kPlyShearToModulus,   // G_xy: birch ratio applied (assumption)
            0.30,                              // ν_xy: assumed
            475.0,                             // kg/m³: midpoint of 450–500
            0.015,                             // η: midpoint of 0.01–0.02
            "E_x, E_y and density: midpoints of 6–8 GPa, 3–4 GPa and 450–500 kg/m³ for poplar plywood, as stated in the "
            "project's material specification; no source for them was located, so they are unverified. G_xy = E_x × "
            "520/7000: the birch-plywood ratio (MDPI Forests 16, art. 1630) applied to poplar. No poplar shear value was "
            "located, so this is an assumption. ν_xy = 0.3: assumed. η = 0.015: midpoint of 0.01–0.02 for wood-based "
            "plates, Cremer, Heckl & Petersson, Structure-Borne Sound (table not verified)."},
        {
            "mdf",
            "Medium-density fibreboard (MDF)",
            3.25 * kGPa,                        // E: midpoint of 2.5–4 GPa; board taken as isotropic
            3.25 * kGPa,                        // E_y = E_x
            3.25 * kGPa / (2.0 * (1.0 + 0.30)), // G = E / (2(1 + ν)), isotropic relation with ν = 0.3
            0.30,                               // ν: assumed
            725.0,                              // kg/m³: midpoint of 700–750
            0.03,                               // η: midpoint of 0.02–0.04
            "E and density: midpoints of 2.5–4 GPa and 700–750 kg/m³ for MDF, as stated in the project's material "
            "specification, attributed to EN 622-5 and manufacturer data; the standard was not located, so these are "
            "unverified. G from the isotropic relation G = E/(2(1+ν)) with ν = 0.3 assumed: derived, not measured. "
            "η = 0.03: midpoint of 0.02–0.04, Cremer, Heckl & Petersson, Structure-Borne Sound (table not verified)."},
        {
            "pine",
            "Pine, solid softwood",
            8.75 * kGPa,                // E_L: midpoint of 8.5–9 GPa
            8.75 * kGPa * 0.045,        // E_T = 0.045 E_L: midpoint of the 0.03–0.06 ratio
            8.75 * kGPa * 0.060,        // G_LT = 0.060 E_L: midpoint of the 0.038–0.082 softwood ratio
            0.30,                       // ν: assumed
            425.0,                      // kg/m³: midpoint of 400–450
            0.015,                      // η: midpoint of 0.01–0.02
            "USDA Forest Products Laboratory, Wood Handbook FPL-GTR-282 (2021), softwood. E_L and the E_T/E_L ratio range "
            "(0.03–0.06) are as stated in the project's material specification; the Wood Handbook table was not located, "
            "so these are unverified. G_LT = 0.060 E_L: midpoint of the 0.038–0.082 G_LR/E_L range for softwoods, taken "
            "from a secondary copy of the handbook and not verified; G_LR is used as a stand-in for G_LT. Density "
            "425 kg/m³: midpoint of 400–450 as stated in the specification, unverified. ν = 0.3: assumed. η = 0.015: "
            "midpoint of 0.01–0.02, Cremer, Heckl & Petersson (table not verified)."},
    };
    return table;
}

const PanelMaterial* findPanelMaterial(const std::string& id) {
    for (const PanelMaterial& material : panelMaterials()) {
        if (material.id == id) return &material;
    }
    return nullptr;
}

TolexProperties tolexProperties() {
    // MODEL §9.3: surface mass ≈ 0.3–0.6 kg/m² and Δη ≈ 0.002–0.01 on the plates the tolex covers. The values below sit
    // inside those ranges; the tests check that they do.
    return {
        0.45,   // kg/m²: midpoint of 400–500 g/m²
        0.005,  // Δη: estimate, as stated in the project's material specification
        "typical vinyl-coated fabric 400–500 g/m² (manufacturer data ranges); loss increment estimated, small",
    };
}

} // namespace bw
