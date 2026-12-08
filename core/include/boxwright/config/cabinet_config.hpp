#pragma once
// CabinetConfig: the single typed input of the physics core (ARCHITECTURE.md §2).
// SI units throughout (m, kg, s, Ω, H, N/m, Pa). The plugin converts cm/mm only at the UI boundary.
// Coordinates (MODEL.md §0): origin at the lower-left corner of the baffle FRONT face, x right, y up,
// z out of the cabinet toward the listener. Driver positions are cone centres on the baffle front plane.
#include <optional>
#include <string>
#include <vector>

#include "boxwright/physics/constants.hpp"

namespace bw {

inline constexpr int kConfigSchemaVersion = 1;

enum class BackType { Closed, Open, HalfOpen };
enum class Mounting { FrontLoaded, RearLoaded };
enum class EdgeProfile { Square, Chamfer, Roundover };
enum class Layout { L1x12, L2x12, L4x12, L4x12Oversized, Custom, L4x12Slant };  // L4x12Slant: MODEL §5.6
enum class WiringKind { Auto, Parallel, Series, SeriesParallel };
enum class MicReference { DustCap, ConeRim, BafflePlane };
enum class Normalization { None, Peak, Loudness };
enum class VoiceCoilModel { LR2, Wright };
enum class BreakupModelKind { RigidOnly, ShellFE, ModalTable };

// ---------------------------------------------------------------- speaker -----------------------------
struct ShellMaterial {            // MODEL §3.2, per region (cone / dust cap / surround)
    double youngsModulus = 2.5e9; // Pa
    double density = 550.0;       // kg/m³
    double thickness = 0.4e-3;    // m
    double poisson = 0.3;         // –
    double lossFactor = 0.05;     // – (hysteretic η)
};

struct ConeGeometry {             // MODEL §3.1
    double neckRadius = 0.0222;       // r_vc, m (1.75" voice coil)
    double outerRadius = 0.123;       // r_o, cone–surround joint, m
    double depth = 0.058;             // h_c, axial neck→rim, m
    double flare = 0.0;               // κ_p: 0 = straight cone, >0 curved (parabolic sag fraction)
    double dustCapRadius = 0.038;     // r_dc, m
    double dustCapHeight = 0.012;     // dome height, m
    double surroundWidth = 0.010;     // w_s, m
    double surroundHeight = 0.005;    // half-roll height, m
    double gasketThickness = 0.006;   // t_g, frame flange + gasket, m
    double frameOpeningRadius = 0.135;// m
    double displacementVolume = 0.0015;// magnet + basket volume inside the box, m³
};

struct ModalEntry {               // MODEL §3.3
    double frequency = 0.0;       // Hz (in vacuo)
    double lossFactor = 0.05;     // η_n
    double modalMass = 0.0;       // kg (mass-normalisation reference)
    int nodalCircles = -1;        // parametric family index, or -1 if sampled shape given
    std::vector<double> s;        // meridian coordinate 0 (neck) .. 1 (surround outer edge)
    std::vector<double> axial;    // sampled axial displacement shape
    std::vector<double> radial;   // sampled radial displacement shape
};

struct SpeakerPreset {
    std::string id = "generic-12-ceramic";
    std::string name = "Generic 12\" ceramic guitar speaker";
    std::string provenance = "generic / approximated";  // or a cited datasheet
    bool generic = true;

    // Electrical (MODEL §2.2)
    VoiceCoilModel voiceCoilModel = VoiceCoilModel::LR2;
    double Re = 6.2;       // Ω
    double Le = 0.25e-3;   // H
    double R2 = 12.0;      // Ω (LR-2)
    double L2 = 1.2e-3;    // H (LR-2)
    double Kr = 0.0, Xr = 0.0, Ki = 0.0, Xi = 0.0;  // Wright model
    double nominalImpedance = 8.0; // Ω

    // Mechanical (MODEL §2.1) — primary set
    // Generic ceramic 12": f_s = 80 Hz, Q_ts ≈ 0.47, V_as ≈ 56 L. M_ms is chosen so that the shell FE of the
    // default cone/cap/surround (≈ 14.8 g effective) plus a ≈ 3.5 g voice coil equals M_md (MODEL §2.1, §3.2).
    double Bl = 13.3;      // T·m
    double Mms = 0.0285;   // kg (free-air, includes air load)
    double Cms = 1.38872e-4; // m/N  (= 1/((2π·80 Hz)²·M_ms))
    double Rms = 2.0;      // kg/s
    double Sd = 0.0531;    // m²

    // Optional datasheet values, only for consistency warnings
    std::optional<double> datasheetFs, datasheetQes, datasheetQms, datasheetVas;

    ConeGeometry geometry;

    // Breakup (MODEL §3)
    BreakupModelKind breakupModel = BreakupModelKind::ShellFE;
    ShellMaterial cone{2.5e9, 550.0, 0.40e-3, 0.30, 0.05};
    ShellMaterial dustCap{2.0e9, 600.0, 0.30e-3, 0.30, 0.06};
    ShellMaterial surround{0.2e9, 700.0, 0.30e-3, 0.40, 0.15};  // treated cloth/paper half-roll
    double voiceCoilMass = -1.0;          // kg; <0 → derived so total FE mass = Mmd
    double surroundStiffnessFraction = 0.3; // k_su / (k_sp + k_su)
    std::vector<ModalEntry> modalTable;   // used when breakupModel == ModalTable
};

// ---------------------------------------------------------------- cabinet -----------------------------
struct DriverPlacement {
    double x = 0.0, y = 0.0;                 // cone centre on baffle front plane, m
    std::optional<Mounting> mountingOverride; // advanced per-driver override
};

// Plate edge condition of the six walls (MODEL §9.1). Real joints lie between the two (§15).
enum class PanelBoundary { SimplySupported, Clamped };

struct Cabinet {
    Layout layout = Layout::L1x12;
    double width = 0.51, height = 0.46, depth = 0.27;  // external, m
    double wallThickness = 0.018;     // t_w, m
    double baffleThickness = 0.018;   // t_b, m
    double backThickness = 0.012;     // t_back, m (ignored for fully open back)
    std::string materialId = "birch_ply";  // physics/materials.hpp (panels: phase 4)
    bool tolex = true;                // phase 4 panel term; visual-only before
    bool grilleCloth = false;         // MODEL §8.6
    double grilleFlowResistance = 50.0;    // Pa·s/m
    double grilleSurfaceMass = 0.15;       // kg/m²
    double grilleOffset = 0.02;            // grille plane in front of baffle front face, m

    BackType backType = BackType::Closed;
    double openingWidth = 0.0, openingHeight = 0.0; // half-open opening on back panel, m
    double openingCenterY = 0.0;      // opening centre height (cabinet frame), m

    // Lining / fill (MODEL §5.3)
    double liningThickness = 0.0;     // m (0 = none)
    double liningFlowResistivity = 10000.0; // σ, Pa·s/m²
    double liningCoverage = 1.0;      // fraction of internal wall area covered when thickness > 0
    double fillFraction = 0.0;        // fraction of net volume filled
    double bracingVolume = 0.0;       // m³

    double slantAngleDeg = 0.0;       // phase 4 (slant 4x12)
    PanelBoundary panelBoundary = PanelBoundary::SimplySupported;  // phase 4 panels (MODEL §9.1), used only with enablePanels
    std::vector<DriverPlacement> drivers;  // filled from layout unless layout == Custom
};

struct MountingConfig {
    Mounting mounting = Mounting::RearLoaded;
    double cutoutRadius = 0.141;      // a_cut, m
    EdgeProfile edgeProfile = EdgeProfile::Square;
    double edgeSize = 0.003;          // chamfer depth or roundover radius, m
};

struct AmpConfig {
    double outputResistance = 0.1;    // R_s, Ω
    double outputInductance = 0.0;    // L_s, H (optional)
};

struct WiringConfig {
    WiringKind kind = WiringKind::Auto;
};

// ---------------------------------------------------------------- microphone --------------------------
struct MicModel {                     // MODEL §10; presets are generic
    std::string id = "dynamic-cardioid-generic";
    std::string name = "Dynamic cardioid (57-style), generic";
    bool generic = true;
    double pattern = 0.5;             // α: 1 omni, 0.5 cardioid, 0 figure-8
    double capsuleRadius = 0.009;     // diaphragm radius, m
    double resonanceHz = 6000.0;      // diaphragm resonance f_d
    double resonanceQ = 1.5;          // Q_d
    double resonanceGainDb = 4.0;     // height of the diaphragm-resonance peak (presence), dB
    double lowCornerHz = 50.0;        // f_lo (mechanical LF corner of the gradient path)
    double highCornerHz = 15000.0;    // upper rolloff (2nd order)
};

struct MicConfig {
    MicModel model;
    int speakerIndex = 0;             // which driver the offsets refer to
    double offsetX = 0.0, offsetY = 0.0;  // from cone centre, in baffle plane, m
    double distance = 0.02;           // along baffle normal from the reference plane, m
    MicReference reference = MicReference::DustCap;
    double tiltDeg = 0.0;             // angle between mic axis and baffle normal
    double tiltAzimuthDeg = 0.0;      // 0 = tilted toward cone centre (when offset ≠ 0)
};

// ---------------------------------------------------------------- output / model ---------------------
struct OutputConfig {
    Normalization normalization = Normalization::None;
    bool trimBulkDelay = true;
};

struct EnvironmentConfig {
    double temperatureC = 20.0;
    double staticPressure = 101325.0;
};

struct ModelOptions {
    double cavitySwitchHz = 0.0;      // f_switch; 0 = auto (MODEL §5.4)
    int maxCavityModes = 600;         // safety cap
    // Legacy, ignored (MODEL §4.2): the front path uses absolute anchors every waveguide.anchorSpacingHz, not a
    // decimated grid. Old files may still set it (it is read); it is never written and has no effect.
    int waveguideDecimation = 4;
    int waveguideSections = 28;       // N_s
    int waveguideMaxModes = 24;       // N_b cap
    // Diaphragm averaging (MODEL §10): Gauss–Legendre nodes in ρ/a × uniform azimuths over the capsule's disk. Any value
    // ≥ 1 is accepted; the defaults are the orders of the doubling criterion of MODEL §10.
    int capsuleRadialNodes = constants::kCapsuleRadialNodes;
    int capsuleAzimuthNodes = constants::kCapsuleAzimuthNodes;
    int openingPatchesX = 4, openingPatchesY = 4;  // MODEL §5.5 default
    bool enableBreakup = true;
    bool enableCavityModes = true;
    bool enableDiffraction = true;
    bool enablePanels = false;        // phase 4
};

struct CabinetConfig {
    int schemaVersion = kConfigSchemaVersion;
    Cabinet cabinet;
    MountingConfig mounting;
    SpeakerPreset speaker;
    AmpConfig amp;
    WiringConfig wiring;
    MicConfig mic;
    OutputConfig output;
    EnvironmentConfig environment;
    ModelOptions model;
};

} // namespace bw
