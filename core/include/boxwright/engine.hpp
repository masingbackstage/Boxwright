#pragma once
// Public entry point of the physics core (ARCHITECTURE.md §2).
#include <atomic>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
#include "boxwright/config/cabinet_config.hpp"

namespace bw {

struct RenderSpec {
    double sampleRate = 48000.0;
    int irLength = 2048;               // 1024..8192
    // Normalization / trim come from CabinetConfig::output.
};

struct CurvePoint { double frequency; double magnitudeDb; double phaseRad; };

struct Diagnostics {
    double fc = 0, Qtc = 0;            // system resonance in the box (rigid-mode poles), MODEL §13
    double movingMass = 0;             // kg: M of the local mass–stiffness fit at f_c (air loads included), test 1b
    double frontCavityHz = 0;          // MODEL §4.4 (0 if not found)
    double openingResonanceHz = 0;     // open/half-open
    struct Mode { int nx, ny, nz; double frequency; };
    std::vector<Mode> lowestCavityModes;   // up to 10
    std::vector<double> coneModesHz;       // structural modes (in vacuo)
    std::vector<CurvePoint> response;      // |H| on a log grid (≈ 1/24 oct, 20 Hz..fs/2)
    std::vector<CurvePoint> impedance;     // amp load |Z|, phase on the same grid
    double compliance = 0;             // C_ab, m³/Pa
    double netVolume = 0;              // m³
    double bulkDelaySeconds = 0;       // t_0
    int nfftUsed = 0;
    double tailResidualDb = 0;
    double truncatedEnergyDb = 0;
    double appliedGain = 1.0;
    double generateMs = 0;             // wall time of generate()
    // Wall time per stage, summed over the FFT-doubling iterations (cached stages cost ~0). Additive field.
    struct StageTime { std::string stage; double ms; };
    std::vector<StageTime> stageMs;
    // Panels (MODEL §9.5, additive). panelsActive is false when enablePanels is off or the wall geometry was rejected.
    struct PlateSummary {
        std::string wall;                // "baffle", "back", "left", "right", "bottom" or "top"
        std::vector<double> lowestHz;    // the three lowest uncoupled plate frequencies of that wall, ascending
    };
    bool panelsActive = false;
    double panelFraction = 0.0;          // f_pan: the panel-radiated share of the power, summed over the bins (MODEL §9.5)
    std::vector<PlateSummary> plates;    // one entry per wall of the coupled set
    std::vector<std::string> warnings;
};

struct IrResult {
    std::vector<float> ir;
    Diagnostics diag;
    uint64_t configHash = 0;           // hash of (config, spec)
};

// Thrown by IrEngine::generate when its cancel flag is set (IrEngine::setCancelFlag). Not an error of the configuration.
struct GenerationCancelled : std::runtime_error {
    GenerationCancelled() : std::runtime_error("IR generation cancelled") {}
};

uint64_t hashConfig(const CabinetConfig& c, const RenderSpec& spec);

class IrEngine {
public:
    IrEngine();
    ~IrEngine();
    IrEngine(const IrEngine&) = delete;
    IrEngine& operator=(const IrEngine&) = delete;

    // Deterministic: identical (config, spec) → bit-identical ir on the same build/machine.
    IrResult generate(const CabinetConfig& config, const RenderSpec& spec);
    // Optional cancellation (additive). While *flag is true, generate() throws GenerationCancelled at the next stage
    // boundary. Every cache layer stores whole results before that check, so a cancelled call leaves the caches valid
    // and a later generate() is bit-identical to a cold one (MODEL §11.5). nullptr (the default) disables it. The flag
    // must outlive every generate() that may read it.
    void setCancelFlag(const std::atomic<bool>* flag) noexcept;

    // Low-level access for tests/diagnostics: the complex mic response H(f) per volt on the final grid.
    std::vector<std::complex<double>> lastSpectrum() const;
    // Amplifier load Z_in(f) (Ω) on the same grid as lastSpectrum() (additive; validation test 5).
    std::vector<std::complex<double>> lastInputImpedance() const;
    int lastFftSize() const;

    struct Impl;
private:
    Impl* impl_;
};

} // namespace bw
