#pragma once
// Breakup fitting tool (MODEL.md §3.5, `cabgen fit-breakup`).
//
// The tool adjusts the material parameters of the ShellFE breakup model (§3.2) and two radiator constants (flare κ_p,
// k_su/k_sp) so that the DRIVER-ALONE forward model reproduces a digitized on-axis SPL curve. No curve, equaliser or
// level offset is applied to the forward model. Its composition is the engine's per-bin reduction (MODEL §6.1,
// solve/engine.cpp) for one driver, built only from existing module functions:
//   structure::computeModes (§3.2) → driver::rigidModeImpedance, voiceCoilImpedance, solveNetwork (§2, §6.3)
//   → waveguide::FrontPath frontLoad / apertureTransfer (§4.2)
//   → radiation::radiateApertureToMic (§8.1–§8.2) and, for the IEC baffle, radiation::frontEdgeDiffraction (§8.4).
// The rear face is an equal-area baffled piston acting on the total volume velocity (§5.5 self term).
//
// Magnitude-only data does not determine the material parameters: the results are EFFECTIVE values (MODEL §15 item 9).
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/waveguide/waveguide.hpp"

namespace bw::fit {

// IEC: 1.65 m × 1.35 m front baffle with edge diffraction (MODEL §8.4). Infinite: no diffraction.
enum class Baffle { Infinite, IEC };

struct Condition {
    Baffle baffle = Baffle::Infinite;
    double distance = 1.0;  // m, from the baffle front plane to the on-axis reference point (MicReference::BafflePlane)
    double volts = 2.83;    // V, source open-circuit voltage (the amplifier output resistance is zero here)
};

// Free parameters. Values are SI. The optimiser works on ln(value + shift) inside the bounds of constants.hpp.
enum class Param {
    ConeYoungsModulus,         // Pa      (MODEL §3.2 E)
    ConeDensity,               // kg/m³   (ρ_s)
    ConeThickness,             // m       (t)
    ConeLossFactor,            // –       (η)
    DustCapYoungsModulus,      // Pa
    DustCapDensity,            // kg/m³
    DustCapThickness,          // m
    DustCapLossFactor,         // –
    SurroundYoungsModulus,     // Pa
    SurroundDensity,           // kg/m³
    SurroundThickness,         // m
    SurroundLossFactor,        // –
    Flare,                     // –       (κ_p, MODEL §3.1)
    SurroundStiffnessFraction, // –       (k_su / (k_sp + k_su), MODEL §3.1)
};

const char* paramName(Param p);
const char* paramUnit(Param p);
// Default free set (MODEL §3.5): cone E, ρ, t, η; dust-cap E and η; surround E and η; flare; k_su/k_sp. The dust-cap
// and surround density and thickness stay at the preset values: their mass is small, so the magnitude curve hardly
// constrains them, and the remaining parameters absorb their effect.
std::vector<Param> defaultFreeParams();

// Measured on-axis curve after cleaning: strictly increasing frequencies, one level per frequency.
struct Measurement {
    std::vector<double> frequency;  // Hz
    std::vector<double> levelDb;    // dB SPL
    std::size_t rowsRead = 0;       // data rows in the input
    std::size_t duplicatesMerged = 0;  // rows merged into an earlier row with the same frequency (dB mean)
};

// Reads "frequency_Hz, level_dB_SPL" rows (io::readCsv syntax: comma/semicolon/whitespace, '#' comments, optional
// header). Throws std::runtime_error naming the file and the row for any invalid input.
Measurement readMeasurementCsv(const std::string& path);
// The cleaning of readMeasurementCsv on rows already read: sorts by frequency, merges duplicate frequencies by the
// mean of their levels, rejects non-positive or non-finite frequencies, non-finite levels and rows that do not
// have exactly two columns. `origin` names the source in error messages.
Measurement cleanMeasurement(const std::vector<std::vector<double>>& rows, const std::string& origin);

// Options of the fit and of its forward model. The defaults are the production configuration; the test suite
// documents its reduced configuration where it departs from these values.
struct FitOptions {
    std::vector<Param> free = defaultFreeParams();
    int starts = 3;                  // deterministic starts; start 0 is the input preset
    int maxIterations = 40;          // Levenberg–Marquardt iterations per start
    double priorWeight = 0.05;       // residual (dB-equivalent) per unit ln-deviation from the input preset (weak prior)
    double bandLowHz = 200.0;        // objective band, MODEL §3.5
    double bandHighHz = 10000.0;
    // Forward-model grid. As in the engine (solve/engine.cpp): the waveguide fMax is the Nyquist frequency and the
    // structure fMax is min(Nyquist, 24 kHz). The objective band must stay below 0.9 · Nyquist (MODEL §8.1).
    double sampleRate = 24000.0;     // Hz
    int nfft = 4096;                 // FFT length, bins of sampleRate / nfft
    int elementsPerBendingWavelength = 8;  // StructureOptions default (MODEL §3.2)
    waveguide::WaveguideOptions waveguide; // anchorSpacingHz, kernelTaps… (MODEL §4.2)
    // Reduced configuration, for tests and diagnostics only: false keeps the rigid mode (MODEL §3.4 n = 0) and drops
    // the breakup modes, so the forward model is the rigid-piston composition. The production fit keeps them.
    bool includeBreakupModes = true;
    bool emitModalTable = false;     // also write the fitted breakup modes in the §3.3 form
    std::string source;              // provenance: datasheet name or URL
    std::string date;                // provenance date, YYYY-MM-DD; empty = today (UTC)
    std::function<void(const std::string&)> progress;  // optional log lines (the CLI writes them to stderr)

    // Waveguide anchors every 200 Hz rather than the 20 Hz of WaveguideOptions. Measured on the generic preset (4096
    // bins): the 200 Hz and 20 Hz forward curves agree to 0.003 dB over 200 Hz–10 kHz (unsmoothed), and one full-band
    // evaluation takes 401 ms against 1322 ms. The anchors are absolute (MODEL §4.2), so the spacing does not depend on
    // the grid.
    FitOptions() { waveguide.anchorSpacingHz = 200.0; }
};

// Driver-alone on-axis response in dB SPL (re 20 µPa at the drive voltage) on the FFT bins kLo…kHi of the grid
// (sampleRate, nfft); bin k is k·sampleRate/nfft Hz. kLo ≥ 1. Returns kHi − kLo + 1 values; a bin whose linear
// system is singular or non-finite returns NaN. `warnings` (optional) receives the structure and driver warnings.
std::vector<double> driverAloneLevelDb(const SpeakerPreset& sp, const Condition& c, const FitOptions& o,
                                       std::size_t kLo, std::size_t kHi,
                                       std::vector<std::string>* warnings = nullptr);

// Residual of one 1/3-octave band: mean over the band of (model − measured) on the 1/6-octave-smoothed curves, dB.
struct BandResidual {
    double centreHz = 0.0;
    double residualDb = 0.0;
};

struct FitResult {
    SpeakerPreset preset;             // fitted: generic = false, provenance set, voiceCoilMass = −1 (derived, M_md kept)
    std::vector<Param> params;        // the free parameters
    std::vector<double> values;       // their fitted values (SI), same order
    std::vector<double> startValues;  // their values at the winning start (SI)
    double rmsDb = 0.0;               // RMS of the 1/6-octave-smoothed residual over the band (prior not included)
    double levelDifferenceDb = 0.0;   // mean (model − measured) over 500 Hz–1 kHz, reported, not fitted
    std::vector<BandResidual> bands;  // 1/3-octave residuals of the fit band
    std::vector<double> startRmsDb;   // RMS of each start's final residual
    int winningStart = 0;
    int evaluations = 0;              // forward-model evaluations, all starts
    int iterations = 0;               // Levenberg–Marquardt iterations of the winning start
    bool converged = false;           // winning start stopped on the cost-reduction criterion
    std::size_t pointsFitted = 0;     // points of the objective grid in the band
    std::size_t pointsOutsideBand = 0;  // measured points outside the objective band (not fitted)
    std::vector<ModalEntry> modalTable;  // filled when FitOptions::emitModalTable (§3.3 form)
    std::vector<std::string> warnings;
};

// Fits the free parameters of `start` to the measured curve under `c`. Deterministic for fixed inputs.
// Throws std::invalid_argument for an invalid configuration and std::runtime_error when the curve covers too little
// of the fit band.
FitResult fitBreakup(const SpeakerPreset& start, const Measurement& meas, const Condition& c, const FitOptions& o);

// The human-readable fit report: conditions, parameters with bounds, RMS, per-band residuals, starts, and the
// MODEL §15 item 9 limitation.
std::string formatReport(const FitResult& r, const Condition& c, const FitOptions& o);
// MODEL §15 item 9.
const char* limitationText();

// Speaker preset JSON (the presets/speakers format). readSpeakerJson throws std::runtime_error with the path.
SpeakerPreset readSpeakerJson(const std::string& path);
void writeSpeakerJson(const SpeakerPreset& sp, const std::string& path);

} // namespace bw::fit
