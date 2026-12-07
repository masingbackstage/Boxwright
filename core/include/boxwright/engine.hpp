#pragma once
// Public entry point of the physics core (ARCHITECTURE.md §2).
#include <complex>
#include <cstdint>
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
    std::vector<std::string> warnings;
};

struct IrResult {
    std::vector<float> ir;
    Diagnostics diag;
    uint64_t configHash = 0;           // hash of (config, spec)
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
