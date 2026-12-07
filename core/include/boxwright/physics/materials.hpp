#pragma once
// Panel material properties (phase 4 panels; MODEL §9). Each entry cites its source.
#include <string>
#include <vector>

namespace bw {

struct PanelMaterial {
    std::string id;           // "birch_ply", "poplar_ply", "mdf", "pine"
    std::string name;
    double youngsAlong = 0;   // E_x, Pa (face grain direction for ply)
    double youngsAcross = 0;  // E_y, Pa
    double shearModulus = 0;  // G_xy, Pa
    double poisson = 0.3;     // ν_xy
    double density = 0;       // kg/m³
    double lossFactor = 0;    // η
    std::string source;
};

const std::vector<PanelMaterial>& panelMaterials();
const PanelMaterial* findPanelMaterial(const std::string& id);

// Tolex covering (MODEL §9.3)
struct TolexProperties { double surfaceMass; double addedLossFactor; std::string source; };
TolexProperties tolexProperties();

} // namespace bw
