#pragma once
// Shared helpers of the [fit] tests. Test-only: the production configuration is the FitOptions default (fit.hpp).
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/fit/fit.hpp"

namespace bw::fit::test {

// The generic 12-inch ceramic preset of the repository: the start point of the fit tests.
inline std::string genericPresetPath() {
    return std::string(BW_SOURCE_DIR) + "/presets/speakers/generic-12-ceramic.json";
}

// Reference condition: infinite baffle, 1 m on axis, 2.83 V (the fit's defaults, MODEL §3.5).
inline Condition infiniteCondition() {
    Condition c;
    c.baffle = Baffle::Infinite;
    c.distance = 1.0;
    c.volts = 2.83;
    return c;
}

// Synthetic measured curve: the driver-alone forward model of `truth` on every bin of the fit band, noise-free. The
// frequencies are the bin frequencies, so the fit compares no interpolated values.
inline Measurement syntheticCurve(const SpeakerPreset& truth, const Condition& c, const FitOptions& o) {
    const double df = o.sampleRate / o.nfft;
    const auto kLo = static_cast<std::size_t>(std::ceil(o.bandLowHz / df));
    const auto kHi = static_cast<std::size_t>(std::floor(o.bandHighHz / df));
    const std::vector<double> level = driverAloneLevelDb(truth, c, o, kLo, kHi);
    Measurement m;
    for (std::size_t i = 0; i < level.size(); ++i) {
        m.frequency.push_back(static_cast<double>(kLo + i) * df);
        m.levelDb.push_back(level[i]);
    }
    m.rowsRead = level.size();
    return m;
}

// REDUCED test configuration (not a production setting; every departure from FitOptions is listed here):
//   nfft 1024 instead of 4096 (23.4 Hz bins instead of 5.9 Hz): about 4x fewer bins per evaluation;
//   elementsPerBendingWavelength 4 instead of 8: a coarser shell mesh, fewer structural modes;
//   2 starts of at most 10 Levenberg–Marquardt iterations instead of 3 starts of 40.
// The sample rate, the objective band (200 Hz–10 kHz) and the anchor spacing (200 Hz) are the production values.
// The reason is the test budget: one evaluation is about 0.1–0.3 s here, and the [fit] tests must finish in about 30 s.
inline FitOptions reducedOptions() {
    FitOptions o;
    o.nfft = 1024;
    o.elementsPerBendingWavelength = 4;
    o.starts = 2;
    o.maxIterations = 10;
    o.source = "test: synthetic curve";
    o.date = "2026-01-01";
    return o;
}

} // namespace bw::fit::test
