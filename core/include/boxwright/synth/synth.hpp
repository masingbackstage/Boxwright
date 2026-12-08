#pragma once
// IR synthesis from a finished spectrum (MODEL.md §11). This target sees ONLY spectra, delays and
// scalar options — never geometry (constraint test 7). Operations allowed on a finished IR:
// pure delay (trim), the fixed truncation fade, one real scalar gain (normalization), and the fixed
// sampling-chain anti-alias response (identical for every configuration, MODEL §11.2).
#include <vector>
#include "boxwright/math/types.hpp"

namespace bw::synth {

enum class NormMode { None, Peak, Loudness };

struct SynthOptions {
    double sampleRate = 48000.0;
    int irLength = 2048;            // N_out, 1024..8192
    bool trimBulkDelay = true;
    double bulkDelaySeconds = 0.0;  // t_0: shortest physical path / c
    NormMode normalization = NormMode::None;
    double referenceGain = 0.01;    // K_ref for NormMode::None
    // Onset guard G in samples at sampleRate (MODEL §11.3). Negative → 16·sampleRate/48000.
    // Added as a defaulted trailing field so existing aggregate initializers keep compiling.
    double trimGuardSamples = -1.0;
    // Fixed sampling-chain anti-alias response A(f) (MODEL §11.2), the same for every configuration. Off only for
    // tests that compare against a brick-wall band-limited reference.
    bool antiAlias = true;
};

// A(f) of MODEL §11.2: 1 for f ≤ f_a = max(20 kHz, 0.9·f_N), ½(1 + cos(π(f − f_a)/(f_N − f_a))) up to f_N.
double antiAliasResponse(double f, double sampleRate);

struct SynthResult {
    std::vector<float> ir;          // length irLength
    double tailResidualDb = -300;   // energy in h_long[nfft/2, nfft) re total, dB (MODEL §11.4)
    double truncatedEnergyDb = -300;// energy beyond irLength re total, dB
    double appliedGain = 1.0;       // the scalar actually applied
    double trimSeconds = 0.0;       // τ actually removed (negative: delay added so the onset lands at G)
    bool aliasingOk = true;         // tailResidualDb < threshold
};

// H: nfft/2+1 bins of the mic output per volt (true phase, absolute delay included).
SynthResult synthesize(const std::vector<cplx>& H, int nfft, const SynthOptions& opt);

// Smallest power-of-two nfft ≥ 4·irLength (MODEL §11.1).
int initialFftSize(int irLength);
// Max nfft allowed by the aliasing loop (16·irLength rounded to power of two).
int maxFftSize(int irLength);
// Max nfft at a sample rate: the larger of 16·irLength and the nfft that spans the same time as 16·irLength samples at
// kAliasingCapReferenceRateHz (MODEL §11.4). How long a box rings is set in seconds, so the cap is a time span.
int maxFftSize(int irLength, double sampleRate);

// ITU-R BS.1770 K-weighting magnitude² at frequency f (for loudness normalization; scalar use only).
double kWeightingPower(double f, double sampleRate);

} // namespace bw::synth
