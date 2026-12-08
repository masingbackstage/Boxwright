#pragma once
// Every physical constant used by the model, with unit and source (working rule: one documented file).
// Material tables live in physics/materials.hpp. Air in physics/air.hpp.

namespace bw::constants {

// --- Radiation / end corrections ------------------------------------------------------------
// Flanged (infinite-baffle) circular piston end correction δ/a = 8/(3π) ≈ 0.8488 (low-ka limit of the
// baffled-piston radiation mass). Beranek & Mellow 2012, §13.
inline constexpr double kFlangedEndCorrection = 0.8488;
// Flanged circular pipe end correction (Norris & Sheng 1989) δ/a = 0.8216. Used for duct exits in a baffle.
inline constexpr double kFlangedPipeEndCorrection = 0.8216;
// Unflanged circular pipe end correction (Levine & Schwinger 1948) δ/a = 0.6133.
inline constexpr double kUnflangedEndCorrection = 0.6133;
// Free-air air-load per side used to strip datasheet Mms to diaphragm mass Mmd (MODEL §2.1).
// Approximation: unflanged end correction per side. Calibration knob for phase 5.
inline constexpr double kFreeAirLoadEndCorrection = 0.6133;

// --- Enclosure surfaces --------------------------------------------------------------------
// Random-incidence absorption of bare plywood or particleboard walls (MODEL §5.3). Default 0.03 is an engineering
// estimate inside the 0.02–0.05 range of MODEL §5.3, NOT a verified value. The citation once given here (Cox &
// D'Antonio, Acoustic Absorbers and Diffusers, 3rd ed., App. A, "wood panel") could not be checked, and the only
// open-source figure found is 0.01–0.02 for 3 mm plywood at an unstated frequency (Engineering ToolBox). No 125 Hz–4 kHz
// octave-band random-incidence data for bare wood were found, so the frequency dependence is unknown.
inline constexpr double kBareWoodAbsorption = 0.03;

// --- Cavity (MODEL §5) -----------------------------------------------------------------------
// Fibre-fill relaxation frequency, Hz: single-relaxation simplification of the isothermal transition
// (Bradbury 1976; Leach 1989). MODEL §5.3.
inline constexpr double kFillRelaxationHz = 150.0;
// Nominal frequency, Hz, at which the lining admittance of the (0,0,0) mode is evaluated. MODEL §5.3.
inline constexpr double kNominalLiningHz = 100.0;
// Automatic modal/diffuse switch frequency: clamp range, Hz, and modal-count criterion N(f_switch). MODEL §5.4.
inline constexpr double kCavitySwitchMinHz = 800.0;
inline constexpr double kCavitySwitchMaxHz = 5000.0;
inline constexpr double kCavitySwitchModeCount = 150.0;
// Modal truncation frequency as a multiple of f_switch. NOT USED: the truncation is √2·f_switch (MODEL §5.2,
// cavity/model.cpp), so this value 2.0 is stale. Kept unchanged here (comment-only edit); delete it in a follow-up.
inline constexpr double kCavityTruncationFactor = 2.0;
// Default impulse-response sample rate, Hz. The causal continuum integrates to Ω_max = 2π·f_sample, "twice
// Nyquist" (MODEL §5.4); matches the IR grid default (math/grid.hpp).
inline constexpr double kCavityDefaultSampleRateHz = 48000.0;
// Continuum panels per octave of ω' (MODEL §5.4: ρ and r are piecewise linear on the panels). Three per octave;
// the linear-panel error of ρ has not been measured yet (open item; the panel density is not yet justified).
inline constexpr double kContinuumPanelsPerOctave = 3.0;
// Lossless numerical floor of the continuum damping, δ ≥ rel·ω' (dimensionless). The closed-form panel integrals
// need δ > 0 for branch continuity of atan and log along ω' (MODEL §5.4). Far below any physical loss.
inline constexpr double kContinuumDampingFloorRel = 1.0e-6;

// --- IR synthesis ---------------------------------------------------------------------------
// Onset guard after bulk-delay trim, in samples at 48 kHz (scaled with sample rate). MODEL §11.3.
inline constexpr double kTrimGuardSamplesAt48k = 16.0;
// Physical-level output constant K_ref (V_out per Pa-equivalent mic output per volt drive), chosen once
// so that a generic 1x12 close-miked at 2.83 V peaks near −12 dBFS. Pure scalar (MODEL §11.6).
inline constexpr double kOutputReferenceGain = 0.01;
// Aliasing threshold: tail energy in second half of the long IR, re total (MODEL §11.4).
inline constexpr double kAliasingTailThresholdDb = -80.0;
// Reference rate of the aliasing loop's nfft cap (MODEL §11.4): the cap spans 16·N_out samples at this rate, i.e. the
// same time window at every sample rate (a box rings for a time, not a number of samples). 48 kHz: the plugin default.
inline constexpr double kAliasingCapReferenceRateHz = 48000.0;
// Fixed sampling-chain anti-alias response (MODEL §11.2): unity up to f_a = max(kAntiAliasMinPassbandHz,
// kAntiAliasPassbandFraction·f_N), raised-cosine to zero at Nyquist f_N, zero phase. Models the linear-phase
// decimation filter every measured IR passes through: delta-sigma ADC filters pass to ≈ 0.4535·fs ≈ 0.907·f_N
// (typical datasheet value). Identical for every configuration; above the audio band at all supported rates.
inline constexpr double kAntiAliasPassbandFraction = 0.9;   // of Nyquist
inline constexpr double kAntiAliasMinPassbandHz = 20000.0;  // Hz

// --- Breakup fit (MODEL §3.5, core/src/fit) -------------------------------------------------
// Search bounds of the free material parameters. They are design choices, not measured properties: they bracket the
// typical ranges of MODEL §3.2 (paper cone E ≈ 1.5–4 GPa, ρ ≈ 400–700 kg/m³, t ≈ 0.3–0.5 mm, η ≈ 0.03–0.08) with
// margin, so that stiff composite cones and soft rubber surrounds stay reachable. Every fit report states them.
inline constexpr double kFitConeYoungsMinPa = 0.5e9;      // Pa
inline constexpr double kFitConeYoungsMaxPa = 12e9;       // Pa
inline constexpr double kFitConeDensityMin = 200.0;       // kg/m³
inline constexpr double kFitConeDensityMax = 1500.0;      // kg/m³ (carbon- or aramid-loaded cones)
inline constexpr double kFitThicknessMin = 0.10e-3;       // m, all radiating regions
inline constexpr double kFitThicknessMax = 1.00e-3;       // m
inline constexpr double kFitConeLossMin = 0.005;          // – hysteretic η (cone and dust cap)
inline constexpr double kFitConeLossMax = 0.30;           // –
inline constexpr double kFitDustCapYoungsMinPa = 0.2e9;   // Pa (paper, fabric, metal domes)
inline constexpr double kFitDustCapYoungsMaxPa = 12e9;    // Pa
inline constexpr double kFitDustCapDensityMin = 200.0;    // kg/m³
inline constexpr double kFitDustCapDensityMax = 2500.0;   // kg/m³ (metal domes)
inline constexpr double kFitSurroundYoungsMinPa = 1.0e7;  // Pa (butyl rubber, foam, treated cloth)
inline constexpr double kFitSurroundYoungsMaxPa = 2.0e9;  // Pa
inline constexpr double kFitSurroundDensityMin = 200.0;   // kg/m³
inline constexpr double kFitSurroundDensityMax = 1500.0;  // kg/m³
inline constexpr double kFitSurroundLossMin = 0.02;       // –
inline constexpr double kFitSurroundLossMax = 0.50;       // –
inline constexpr double kFitFlareMin = 0.0;               // – curvature κ_p of the cone profile (MODEL §3.1)
inline constexpr double kFitFlareMax = 1.5;               // –
// The optimiser works on ln(value + shift); the shift lets κ_p = 0 (straight cone) be represented in log space.
inline constexpr double kFitFlareShift = 0.05;            // –
inline constexpr double kFitSurroundFractionMin = 0.05;   // – k_su / (k_sp + k_su) (MODEL §3.1)
inline constexpr double kFitSurroundFractionMax = 0.95;   // –

// Structure frequency cap of the forward model: f_max = min(f_s/2, 24 kHz) (MODEL §3.2), as in the engine.
inline constexpr double kStructureFMaxCapHz = 24000.0;    // Hz
// IEC measurement baffle of the breakup fit (MODEL §3.5): front face 1.65 m × 1.35 m; 18 mm thick, the default
// baffle thickness of cabinet_config.hpp. Used for the edge diffraction of §8.4 only.
inline constexpr double kIecBaffleWidth = 1.65;           // m
inline constexpr double kIecBaffleHeight = 1.35;          // m
inline constexpr double kIecBaffleThickness = 0.018;      // m
// Sound pressure level reference, 20 µPa (the standard SPL reference; a definition, not a measured value).
inline constexpr double kReferencePressurePa = 20.0e-6;  // Pa

// Panels (phase 4, MODEL §9). Numerical choices are documented where they are used; physical values cite sources.
// Coupling truncation: plate and cavity modes above f_c do not couple to the walls (MODEL §9.2, §9.7).
inline constexpr double kPanelCouplingMaxHz = 2000.0;     // Hz, f_c
// Ritz basis: N_b beam functions per direction, so N_b² plate modes per wall before the f_c cut (MODEL §9.1).
inline constexpr int kPanelBasisCount = 6;                // –
// Gauss–Legendre points for the one-dimensional Gram integrals of the Ritz matrices (MODEL §9.1). Exact for the
// simply supported basis, and better than 1e-9 relative for the clamped beam functions at N_b = 6.
inline constexpr int kPanelGaussPoints = 32;              // –
// Clamped–clamped beam eigenvalues β_p·a, p = 1..6, for X(u) of MODEL §9.1 (Blevins 1979; Leissa 1969, NASA SP-160).
inline constexpr double kClampedBeamRoots[6] = {4.730041, 7.853205, 10.995608, 14.137168, 17.278760, 20.420352};  // –

// Diaphragm averaging (MODEL §10): a product rule, Gauss–Legendre in ρ/a times uniform azimuths over the capsule's disk.
// These are the default orders of the configuration (model.capsuleRadialNodes, model.capsuleAzimuthNodes); the values
// are the ones that meet the doubling criterion of MODEL §10 on the reference cases (see the convergence test).
inline constexpr int kCapsuleRadialNodes = 12;            // –
inline constexpr int kCapsuleAzimuthNodes = 16;           // –

} // namespace bw::constants
