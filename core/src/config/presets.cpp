// Built-in presets. The generic speakers, mics and cabinets are generic and approximated: none is a measurement of a named
// product, and each speaker carries the provenance "generic / approximated" (presets.hpp). The alnico and high-power presets
// set their compliance Cms from a chosen free-air resonance fs and moving mass Mms (MODEL §2.1), so their fs is exact by
// construction. The other values are set by hand; the tests check the resulting Qts. The V30-style speaker is the exception:
// its breakup values are fitted to a cited chart (MODEL §3.5), so its provenance is that chart (see v30StyleFittedSpeaker).
// The cabinet sizes are the external sizes of listed products; their sources are in presets/cabinets/README.md.
#include "boxwright/config/presets.hpp"

#include <numbers>
#include <utility>

#include "boxwright/config/layouts.hpp"

namespace bw::presets {
namespace {

// Compliance from the free-air resonance and the moving mass, Cms = 1/((2π fs)² Mms), the inverse of
// fs = 1/(2π √(Mms·Cms)) (MODEL §2.1).
double complianceFromResonance(double fsHz, double mmsKg) {
    const double w = 2.0 * std::numbers::pi * fsHz;
    return 1.0 / (w * w * mmsKg);
}

// The default speaker is the header's ceramic preset, unchanged (fs ≈ 80 Hz).
SpeakerPreset ceramicSpeaker() { return SpeakerPreset{}; }

SpeakerPreset alnicoSpeaker() {
    SpeakerPreset s;
    s.id = "generic-12-alnico";
    s.name = "Generic 12\" alnico guitar speaker";
    s.provenance = "generic / approximated";
    s.generic = true;
    s.Re = 6.4;
    s.Le = 0.2e-3;
    s.R2 = 10.0;
    s.L2 = 1.0e-3;
    s.Bl = 11.0;
    s.Mms = 0.026;  // lighter cone than the default: M_md ≈ 15.8 g = ≈ 12.8 g shell (FE) + ≈ 3 g voice coil
    s.Rms = 1.6;
    s.Sd = 0.0531;
    s.Cms = complianceFromResonance(95.0, s.Mms);
    // Thinner cone with lower Young's modulus and more loss than the default (MODEL §3.2).
    s.cone.thickness = 0.33e-3;
    s.cone.youngsModulus = 2.2e9;
    s.cone.lossFactor = 0.06;
    return s;
}

SpeakerPreset highPowerSpeaker() {
    SpeakerPreset s;
    s.id = "generic-12-highpower";
    s.name = "Generic 12\" high-power guitar speaker";
    s.provenance = "generic / approximated";
    s.generic = true;
    s.Re = 5.9;
    s.Le = 0.35e-3;
    s.R2 = 14.0;
    s.L2 = 1.5e-3;
    s.Bl = 14.5;
    s.Mms = 0.032;  // heavier moving system than the default; fs is set to 70 Hz below
    s.Rms = 2.6;
    s.Sd = 0.0531;
    s.Cms = complianceFromResonance(70.0, s.Mms);
    s.geometry.neckRadius = 0.0254;  // r_vc (MODEL §3.1) of a 2 in diameter voice coil; the default 0.0222 m is 1.75 in
    s.cone.thickness = 0.5e-3;
    s.cone.youngsModulus = 3.0e9;
    s.cone.lossFactor = 0.045;
    return s;
}

// The V30-style speaker (MODEL §3.5): the breakup fit of `cabgen fit-breakup` to Celestion's published 8 ohm on-axis chart T3903,
// 200 Hz to 10 kHz, with 1 m and 2.83 V assumed (presets/speakers/data/README.md). Its provenance is that chart, so it is not
// "generic / approximated". Only the cone, dust-cap and surround material values, the flare and the surround stiffness split
// (surroundStiffnessFraction) are fitted. Fs 75 Hz is printed by Celestion; Re 7.3 ohm is printed without its pairing to the 8 ohm
// rating, which is an assumption. Le, L2 and R2 are a fit to the G12H impedance curve of Celestion's test-bench article (Re 12.17
// ohm), scaled by 7.3 / 12.17, which is also an assumption. Bl, Mms, Rms and Sd are the generic values. None of these is sourced for
// the V30. The fit sees magnitude only, so each fitted value is an effective value (MODEL §15 item 9), not a physical measurement,
// and several sit at or next to a search bound (constants.hpp, kFit*).
SpeakerPreset v30StyleFittedSpeaker() {
    SpeakerPreset s;
    s.id = "v30-style-fitted";
    s.name = "V30-style 12\" ceramic (fitted to Celestion published response)";
    s.provenance = "Celestion Vintage 30 8 ohm response chart T3903 (visual digitization, see presets/speakers/data/README.md), "
                   "breakup fit 2026-12-09";
    s.generic = false;
    s.datasheetFs = 75.0;          // Fs printed for the V30 (Celestion product page)
    s.Re = 7.3;                    // ohm, DC resistance printed beside the 8 ohm rating (the pairing is assumed, see above)
    s.Le = 0.000342506162695152;   // H: 0.571 mH from the G12H fit (Re 12.17 ohm), × 7.3 / 12.17
    s.L2 = 0.0008127773212818407;  // H: 1.355 mH × 7.3 / 12.17
    s.R2 = 13.448315529991785;     // Ω: 22.42 Ω × 7.3 / 12.17
    s.Mms = 0.0285;                // kg, the generic moving mass
    s.Cms = complianceFromResonance(75.0, s.Mms);  // fs = 75 Hz (MODEL §2.1)
    // Fitted values: `cabgen fit-breakup` with its defaults (3 starts, 40 iterations). Start 3 won (RMS 1.383 dB; starts 1 and 2
    // gave 1.461 and 1.452 dB). All three starts ran the full 40 iterations and were still improving slightly (start 3: 1.385,
    // 1.384, 1.383 dB over its last three), so these values are not a converged minimum. The typical paper cone is E ≈ 1.5–4 GPa,
    // ρ ≈ 400–700 kg/m³, t ≈ 0.3–0.5 mm and η ≈ 0.03–0.08 (MODEL §3.2). Against that, E is inside the range, ρ is below it
    // (217 kg/m³), t is above it (0.75 mm) and η is just below it (0.029). The dust cap fits stiff (10.4 GPa, near the 12 GPa
    // bound) with its loss at the 0.005 bound.
    s.cone.youngsModulus = 2707266323.658911;
    s.cone.density = 217.2560411350094;
    s.cone.thickness = 0.0007478358356533115;
    s.cone.lossFactor = 0.029120843960397935;
    s.dustCap.youngsModulus = 10381221940.147717;  // near the upper bound 12 GPa (kFitDustCapYoungsMaxPa)
    s.dustCap.lossFactor = 0.005000000000000002;    // at the lower bound 0.005 (kFitConeLossMin)
    s.surround.youngsModulus = 220040168.57615748;  // inside 10 MPa – 2 GPa (kFitSurroundYoungsMinPa / MaxPa)
    s.surround.lossFactor = 0.5;                    // at the upper bound 0.5 (kFitSurroundLossMax)
    s.geometry.flare = 6.938893903907228e-18;       // at the lower bound 0 (kFitFlareMin), up to rounding
    s.surroundStiffnessFraction = 0.6040937269486372;  // k_su / (k_sp + k_su), inside 0.05 – 0.95 (MODEL §3.1)
    return s;
}

// Mic presets. The pattern α is 1 omni, 0.5 cardioid, 0 figure-8 (MODEL §10). The three MODEL §10 presets come first.
MicModel dynamicCardioidMic() { return MicModel{}; }

MicModel ribbonMic() {
    MicModel m;
    m.id = "ribbon-fig8-generic";
    m.name = "Ribbon figure-8, generic";
    m.pattern = 0.0;  // figure-8
    m.capsuleRadius = 0.012;
    // Generic values, not measured on a named microphone; the UI labels the preset generic (MODEL §10).
    m.resonanceHz = 30.0;
    m.resonanceQ = 0.7;
    m.resonanceGainDb = 2.0;  // ribbon LF resonance: broad, modest
    m.lowCornerHz = 20.0;
    m.highCornerHz = 12000.0;
    return m;
}

MicModel smallDiaphragmCondenserMic() {
    MicModel m;
    m.id = "sdc-generic";
    m.name = "Small-diaphragm condenser, generic";
    m.pattern = 0.5;  // cardioid
    m.capsuleRadius = 0.0085;
    m.resonanceHz = 18000.0;
    m.resonanceQ = 2.0;
    m.resonanceGainDb = 3.0;  // condenser diaphragm resonance near the top of the band
    m.lowCornerHz = 30.0;
    m.highCornerHz = 20000.0;
    return m;
}

// The two mics below are appended after the MODEL §10 presets, so the indices of those three, and any saved state that
// stores them, keep their meaning. Every value is generic and reasoned, not measured.

MicModel largeDiaphragmCondenserMic() {
    MicModel m;
    m.id = "large-diaphragm-condenser-generic";
    m.name = "Large-diaphragm condenser, generic";
    m.pattern = 0.5;          // cardioid
    m.capsuleRadius = 0.013;  // about 13 mm: a 1 inch class capsule
    // MODEL §10: a large diaphragm has more mass for its tension than a small one, so its resonance falls in the top
    // octave of the band, where it is the presence peak. Generic value, not measured on a named microphone.
    m.resonanceHz = 12000.0;
    m.resonanceQ = 1.0;
    m.resonanceGainDb = 3.0;
    m.lowCornerHz = 20.0;
    m.highCornerHz = 20000.0;
    return m;
}

MicModel dynamic421StyleMic() {
    MicModel m;
    m.id = "dynamic-421-style-generic";
    m.name = "421-style dynamic cardioid, generic";
    m.pattern = 0.5;           // cardioid
    m.capsuleRadius = 0.0125;  // about a 25 mm diaphragm, generic
    m.resonanceHz = 5000.0;    // presence lift in the 4 to 6 kHz region, generic shape
    m.resonanceQ = 1.2;
    m.resonanceGainDb = 3.0;
    m.lowCornerHz = 40.0;      // low-frequency roll-off, generic
    m.highCornerHz = 17000.0;
    return m;
}

// The external size of a listed cabinet, in metres.
struct ExternalSize {
    double width;
    double height;
    double depth;
};

// A cabinet preset from its external size. applyLayout places the drivers, as for any cabinet of that layout. Every
// preset is front-loaded, which is an assumption (see presets/cabinets/README.md). The panel material is birch ply
// throughout: it reaches the IR only when panels are enabled (MODEL §9.1), and the presets leave them off.
CabinetPreset makeCabinet(std::string id, std::string name, std::string provenance, std::string note, Layout layout,
                          ExternalSize size, BackType back, SpeakerPreset speaker, bool grilleCloth,
                          double slantAngleDeg = 0.0) {
    CabinetPreset p;
    p.id = std::move(id);
    p.name = std::move(name);
    p.provenance = std::move(provenance);
    p.note = std::move(note);
    p.generic = true;

    CabinetConfig& c = p.config;
    c.cabinet.layout = layout;
    c.cabinet.slantAngleDeg = slantAngleDeg;  // nonzero only for the slanted layout (MODEL §5.6.7(iii))
    c.cabinet.width = size.width;
    c.cabinet.height = size.height;
    c.cabinet.depth = size.depth;
    c.cabinet.backType = back;
    c.cabinet.grilleCloth = grilleCloth;  // the combos have a cloth front (MODEL §8.6); the rest have none
    c.mounting.mounting = Mounting::FrontLoaded;
    c.speaker = std::move(speaker);
    applyLayout(c);

    if (back == BackType::HalfOpen) {
        // A top opening that runs the full internal width and 30 % of the internal height, flush with the top of the
        // back (MODEL §5.5). ParamMapper builds the same geometry, so a loaded preset reproduces it in the plugin.
        const double tw = c.cabinet.wallThickness;
        const double innerWidth = c.cabinet.width - 2.0 * tw;
        const double innerHeight = c.cabinet.height - 2.0 * tw;
        c.cabinet.openingWidth = innerWidth;
        c.cabinet.openingHeight = 0.30 * innerHeight;
        c.cabinet.openingCenterY = c.cabinet.height - tw - 0.5 * c.cabinet.openingHeight;
    }
    return p;
}

} // namespace

std::vector<SpeakerPreset> builtinSpeakers() {
    return {ceramicSpeaker(), alnicoSpeaker(), highPowerSpeaker(), v30StyleFittedSpeaker()};
}

std::vector<MicModel> builtinMics() {
    return {dynamicCardioidMic(), ribbonMic(), smallDiaphragmCondenserMic(), largeDiaphragmCondenserMic(),
            dynamic421StyleMic()};
}

std::vector<CabinetPreset> builtinCabinets() {
    const std::vector<SpeakerPreset> speakers = builtinSpeakers();
    const SpeakerPreset& ceramic = speakers[0];
    const SpeakerPreset& alnico = speakers[1];
    const SpeakerPreset& highPower = speakers[2];
    return {
        makeCabinet("generic-1x12-open-combo", "1x12 open-back combo, generic / approximated",
                    "generic / approximated: size from Fender Blues Junior 1x12 combo listings; back type assumed",
                    "Open back assumed. The listings do not state the construction, and the size includes the chassis.",
                    Layout::L1x12, {0.46, 0.41, 0.25}, BackType::Open, ceramic, true),
        makeCabinet("generic-1x12-closed", "1x12 closed cabinet, generic / approximated",
                    "generic / approximated: size from Marshall 1912 (Celestion G12B-150) cabinet listings; back type assumed",
                    "Closed back assumed. The listings do not state the construction.",
                    Layout::L1x12, {0.50, 0.47, 0.29}, BackType::Closed, ceramic, false),
        makeCabinet("generic-2x12-open-combo", "2x12 open-back combo, generic / approximated",
                    "generic / approximated: size from Vox V212C 2x12 cabinet listings",
                    "Open back as the cabinet is sold. Not checked against a second source.",
                    Layout::L2x12, {0.71, 0.56, 0.27}, BackType::Open, ceramic, true),
        makeCabinet("generic-2x12-closed", "2x12 closed cabinet, generic / approximated",
                    "generic / approximated: size from the Marshall 1936 2x12 listing",
                    "Closed back taken from a customer review, not from the spec sheet. Generic high-power speaker.",
                    Layout::L2x12, {0.74, 0.60, 0.305}, BackType::Closed, highPower, false),
        makeCabinet("generic-2x12-half-open-combo", "2x12 half-open combo, generic / approximated",
                    "generic / approximated: size from the Vox AC30 combo listing (BH Photo); back and opening assumed",
                    "Half-open back with a top opening of full internal width and 30 % of the internal height, both "
                    "assumed. Generic alnico speaker, as the AC30C2X is sold with blue alnicos.",
                    Layout::L2x12, {0.704, 0.566, 0.262}, BackType::HalfOpen, alnico, true),
        makeCabinet("generic-4x12-closed", "4x12 straight closed cabinet, generic / approximated",
                    "generic / approximated: size from the Marshall 1960A 4x12 listing (angled model)",
                    "The straight form is assumed to share the angled model's size. Generic high-power speaker.",
                    Layout::L4x12, {0.77, 0.755, 0.365}, BackType::Closed, highPower, false),
        makeCabinet("generic-4x12-oversized-closed", "4x12 oversized closed cabinet, generic / approximated",
                    "generic / approximated: the core layout default size; no listing found",
                    "Unsourced placeholder: the size is layouts.cpp's default for the oversized 4x12. Generic high-power "
                    "speaker.",
                    Layout::L4x12Oversized, {0.80, 0.82, 0.38}, BackType::Closed, highPower, false),
        // Appended last so that the earlier presets keep their indices. The size is the 1960A listing (the angled model).
        // The 15 degree slant is generic: no official drawing was found, and two unofficial sources give about 11 to 15 degrees.
        makeCabinet("generic-4x12-slant-closed", "4x12 slanted closed cabinet, generic / approximated",
                    "generic / approximated: size from the Marshall 1960A 4x12 angled listing (770 x 755 x 365 mm); "
                    "the 15 degree upper baffle is a generic angle, because no official drawing was found and unofficial "
                    "sources give 11 to 15 degrees",
                    "Closed back assumed. The listing does not state the construction. The upper half of the front baffle "
                    "leans back 15 degrees from mid-height (MODEL 5.6.1). Generic high-power speaker.",
                    Layout::L4x12Slant, {0.77, 0.755, 0.365}, BackType::Closed, highPower, false, 15.0),
    };
}

CabinetConfig defaultConfig() {
    // Header defaults give a generic 1x12 closed, rear-loaded cabinet with the ceramic speaker and a dynamic cardioid
    // mic 2 cm from the dust cap. applyLayout places the single driver at the baffle centre.
    CabinetConfig c;
    applyLayout(c);
    return c;
}

} // namespace bw::presets
