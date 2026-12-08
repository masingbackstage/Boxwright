// IR synthesis from a finished spectrum (MODEL.md §11).
//
// Constraint (test 7): this file may include only boxwright/math/* and the standard library. The only
// operations it applies to a finished IR are a pure delay (applied to the spectrum before the inverse
// FFT), the fixed half-Hann truncation fade (§11.4), one real scalar gain (§11.6) and the fixed sampling-chain
// anti-alias response (§11.2), which is the same for every configuration.
#include "boxwright/synth/synth.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "boxwright/math/fft.hpp"
#include "boxwright/math/types.hpp"

namespace bw::synth {
namespace {

// MODEL §11.3: onset guard G = 16 samples at 48 kHz, scaled with the sample rate. This mirrors
// constants::kTrimGuardSamplesAt48k, which this target may not include (physics/ is off limits here).
// test/synth/test_synth_constants.cpp fails if the two drift apart.
constexpr double kTrimGuardAt48k = 16.0;
constexpr double kReferenceRate = 48000.0;
// MODEL §11.4: the aliasing loop's nfft cap spans 16·N_out samples at this rate. Mirrors
// constants::kAliasingCapReferenceRateHz; tests/synth/test_synth.cpp checks the two agree.
constexpr double kAliasingCapReferenceRate = 48000.0;

// MODEL §11.4: tail energy above −80 dB re total means N_fft must be doubled. Mirrors
// constants::kAliasingTailThresholdDb (checked by the same test).
constexpr double kAliasingThresholdDb = -80.0;

// MODEL §11.2: fixed anti-alias response. Mirrors constants::kAntiAliasPassbandFraction / kAntiAliasMinPassbandHz
// (checked by test_synth.cpp).
constexpr double kAntiAliasFraction = 0.9;
constexpr double kAntiAliasMinHz = 20000.0;

// MODEL §11.4: the fade spans min(N_out/8, 512) samples.
constexpr std::size_t kFadeMaxSamples = 512;

// dB value reported for an empty or zero energy. Matches the SynthResult defaults.
constexpr double kDbFloor = -300.0;

// MODEL §11.6, Peak: scale so the IR peak sits at −1 dBFS, i.e. 10^(−1/20).
constexpr double kPeakTarget = 0.8912509381337456;

// MODEL §11.6, Loudness: the reference is a flat |H| = 1 response, which is normalized to gain 0.1.
// The target is that flat response's own weighted sum on the same bin grid (see loudnessGain), so the
// reference holds for every nfft and does not depend on the spectrum being normalized.
constexpr double kLoudnessReferenceGain = 0.1;
// MODEL §11.6, Loudness band: 20 Hz up to min(20 kHz, fs/2).
constexpr double kLoudnessLowHz = 20.0;
constexpr double kLoudnessHighHz = 20000.0;

// ITU-R BS.1770 K-weighting as two cascaded biquads: a high-shelf pre-filter (head-related effect)
// and the RLB high-pass. The analog prototype parameters are BS.1770's; the bilinear transform with
// frequency pre-warping re-derives the digital coefficients for each sample rate, following the
// coefficient design in libebur128 (ebur128.c, ebur128_init_filter; jiixyj/libebur128). At 48 kHz the
// result reproduces the BS.1770 table values, which the unit tests check.
struct Biquad {
    double b0, b1, b2;
    double a1, a2;  // a0 is normalized to 1
};

struct KWeightDesign {
    Biquad pre;
    Biquad rlb;
};

KWeightDesign designKWeighting(double fs) {
    // Pre-filter (high shelf).
    constexpr double kShelfF0 = 1681.974450955533;   // Hz
    constexpr double kShelfGainDb = 3.999843853973347;
    constexpr double kShelfQ = 0.7071752369554196;
    // RLB high-pass.
    constexpr double kRlbF0 = 38.13547087602444;     // Hz
    constexpr double kRlbQ = 0.5003270373238773;

    KWeightDesign d{};

    const double kh = std::tan(kPi * kShelfF0 / fs);
    const double vh = std::pow(10.0, kShelfGainDb / 20.0);
    const double vb = std::pow(vh, 0.4996667741545416);
    const double shelfA0 = 1.0 + kh / kShelfQ + kh * kh;
    d.pre.b0 = (vh + vb * kh / kShelfQ + kh * kh) / shelfA0;
    d.pre.b1 = 2.0 * (kh * kh - vh) / shelfA0;
    d.pre.b2 = (vh - vb * kh / kShelfQ + kh * kh) / shelfA0;
    d.pre.a1 = 2.0 * (kh * kh - 1.0) / shelfA0;
    d.pre.a2 = (1.0 - kh / kShelfQ + kh * kh) / shelfA0;

    const double kr = std::tan(kPi * kRlbF0 / fs);
    const double rlbA0 = 1.0 + kr / kRlbQ + kr * kr;
    d.rlb.b0 = 1.0;
    d.rlb.b1 = -2.0;
    d.rlb.b2 = 1.0;
    d.rlb.a1 = 2.0 * (kr * kr - 1.0) / rlbA0;
    d.rlb.a2 = (1.0 - kr / kRlbQ + kr * kr) / rlbA0;
    return d;
}

// |B(e^{jω})/A(e^{jω})|² for one biquad, evaluated directly from the polynomials in z^{-1}.
double biquadPower(const Biquad& s, double w) {
    const double c1 = std::cos(w), s1 = std::sin(w);
    const double c2 = std::cos(2.0 * w), s2 = std::sin(2.0 * w);
    const double nr = s.b0 + s.b1 * c1 + s.b2 * c2;
    const double ni = -(s.b1 * s1 + s.b2 * s2);
    const double dr = 1.0 + s.a1 * c1 + s.a2 * c2;
    const double di = -(s.a1 * s1 + s.a2 * s2);
    return (nr * nr + ni * ni) / (dr * dr + di * di);
}

double weightPower(const KWeightDesign& d, double f, double fs) {
    const double w = kTwoPi * f / fs;
    return biquadPower(d.pre, w) * biquadPower(d.rlb, w);
}

// Energy ratio in dB, floored at kDbFloor for zero or empty energies.
double ratioDb(double num, double den) {
    if (!(num > 0.0) || !(den > 0.0)) return kDbFloor;
    return std::max(kDbFloor, 10.0 * std::log10(num / den));
}

// Loudness gain (MODEL §11.6). With w_k = W_K(f_k)·P(f_k), P(f) = 1/f the pink-noise power density,
// the scalar g satisfies g²·Σ w_k|H_k|² = Σ w_k·(0.1)²·1 on the same grid. The bin width cancels in
// the ratio, so the result does not depend on fs/nfft beyond the grid itself. A flat |H| = 1 gives
// g = 0.1 exactly, and scaling H by any real factor leaves the output unchanged.
double loudnessGain(const std::vector<cplx>& S, int nfft, double fs) {
    const KWeightDesign kw = designKWeighting(fs);
    const double fTop = std::min(kLoudnessHighHz, 0.5 * fs);
    double wSum = 0.0;
    double wSpectrum = 0.0;
    for (std::size_t k = 0; k < S.size(); ++k) {
        const double f = fs * static_cast<double>(k) / static_cast<double>(nfft);
        if (f < kLoudnessLowHz || f > fTop) continue;
        const double w = weightPower(kw, f, fs) / f;
        wSum += w;
        wSpectrum += w * std::norm(S[k]);
    }
    // No in-band energy: loudness matching is undefined, so the gain is left at unity.
    if (!(wSpectrum > 0.0)) return 1.0;
    return kLoudnessReferenceGain * std::sqrt(wSum / wSpectrum);
}

int powerOfTwoAtLeast(long long minimum) {
    if (minimum > (1LL << 30)) throw std::invalid_argument("synth: FFT size out of range");
    long long p = 1;
    while (p < minimum) p <<= 1;
    return static_cast<int>(p);
}

} // namespace

int initialFftSize(int irLength) {
    if (irLength < 1) throw std::invalid_argument("initialFftSize: irLength must be >= 1");
    return powerOfTwoAtLeast(4LL * irLength);  // MODEL §11.1
}

int maxFftSize(int irLength) {
    if (irLength < 1) throw std::invalid_argument("maxFftSize: irLength must be >= 1");
    return powerOfTwoAtLeast(16LL * irLength);  // MODEL §11.4
}

int maxFftSize(int irLength, double sampleRate) {
    if (irLength < 1) throw std::invalid_argument("maxFftSize: irLength must be >= 1");
    if (!(sampleRate > 0.0)) throw std::invalid_argument("maxFftSize: sampleRate must be positive");
    const double samples = 16.0 * static_cast<double>(irLength) * sampleRate / kAliasingCapReferenceRate;
    const long long atRate = static_cast<long long>(std::ceil(samples));
    return powerOfTwoAtLeast(std::max(16LL * irLength, atRate));  // MODEL §11.4
}

double kWeightingPower(double f, double sampleRate) {
    if (!(sampleRate > 0.0)) throw std::invalid_argument("kWeightingPower: sampleRate must be positive");
    return weightPower(designKWeighting(sampleRate), f, sampleRate);
}

double antiAliasResponse(double f, double sampleRate) {
    const double fN = 0.5 * sampleRate;
    const double fa = std::min(std::max(kAntiAliasMinHz, kAntiAliasFraction * fN), fN);
    if (f <= fa) return 1.0;
    if (f >= fN || fN <= fa) return f >= fN ? 0.0 : 1.0;
    return 0.5 * (1.0 + std::cos(kPi * (f - fa) / (fN - fa)));
}

SynthResult synthesize(const std::vector<cplx>& H, int nfft, const SynthOptions& opt) {
    if (nfft < 2 || nfft % 2 != 0) throw std::invalid_argument("synthesize: nfft must be even and >= 2");
    if (opt.irLength < 1 || opt.irLength > nfft)
        throw std::invalid_argument("synthesize: need 1 <= irLength <= nfft");
    if (!(opt.sampleRate > 0.0) || !std::isfinite(opt.sampleRate))
        throw std::invalid_argument("synthesize: sampleRate must be positive and finite");
    const std::size_t nBins = static_cast<std::size_t>(nfft) / 2 + 1;
    if (H.size() != nBins) throw std::invalid_argument("synthesize: H must hold nfft/2+1 bins");

    const double fs = opt.sampleRate;
    const std::size_t nyq = nBins - 1;  // index of the Nyquist bin, nfft/2
    const std::size_t L = static_cast<std::size_t>(opt.irLength);
    SynthResult res;

    // (1) MODEL §11.1: the DC and Nyquist bins of a real IR are real. The inverse FFT drops their
    // imaginary parts anyway. Doing it here makes the trim and the loudness sum see the same
    // spectrum that the transform sees.
    std::vector<cplx> S(H);
    S[0].imag(0.0);
    S[nyq].imag(0.0);

    // (1b) MODEL §11.2: the sampled IR is the physical response seen through a fixed linear-phase anti-alias
    // filter, as every measured IR is. Without it a response that is still −40 dB at Nyquist is cut by a brick
    // wall, whose sinc pre-ringing wraps to the end of the buffer and dominates the §11.4 tail check (measured:
    // −76 dB tail, −71 dB pre-onset on the default cabinet at 48 kHz; −94 / −85 dB with A(f)).
    if (opt.antiAlias)
        for (std::size_t k = 0; k <= nyq; ++k) S[k] *= antiAliasResponse(static_cast<double>(k) * fs / nfft, fs);

    // (2) MODEL §11.3: optional trim by τ = t0 − G/fs, applied in frequency as e^{+jωτ}. Fractional
    // values are fine because the phase is exact at every bin.
    if (opt.trimBulkDelay) {
        const double guard =
            opt.trimGuardSamples < 0.0 ? kTrimGuardAt48k * fs / kReferenceRate : opt.trimGuardSamples;
        // τ may be negative (t0 < G/fs): the IR is then delayed so the onset still lands G samples in, which
        // keeps the precursor guard ahead of the onset instead of wrapping it to the end (MODEL §11.3).
        const double tau = opt.bulkDelaySeconds - guard / fs;
        res.trimSeconds = tau;
        if (tau != 0.0) {
            for (std::size_t k = 1; k < nyq; ++k) {
                const double phase = kTwoPi * (static_cast<double>(k) * fs / nfft) * tau;
                S[k] *= cplx(std::cos(phase), std::sin(phase));
            }
            // The Nyquist basis function (−1)^n is real, so a real IR can only carry the real part of
            // the shifted bin. Keep Re(S_N·e^{jπfsτ}) = S_N·cos(πfsτ), which is what the inverse FFT
            // would use anyway.
            S[nyq] = cplx(S[nyq].real() * std::cos(kPi * fs * tau), 0.0);
        }
    }

    // (3) MODEL §11.2: h_long = IRFFT(H). True phase, no minimum-phase conversion.
    std::vector<double> hl;
    fft::irfft(S, nfft, hl);

    // (4) MODEL §11.4: tail energy in the second half of the long IR, and energy beyond the output
    // length, both relative to the total energy.
    double total = 0.0;
    double tail = 0.0;
    double beyond = 0.0;
    for (std::size_t n = 0; n < hl.size(); ++n) {
        const double e = hl[n] * hl[n];
        total += e;
        if (n >= nyq) tail += e;
        if (n >= L) beyond += e;
    }
    res.tailResidualDb = ratioDb(tail, total);
    res.truncatedEnergyDb = ratioDb(beyond, total);
    res.aliasingOk = res.tailResidualDb < kAliasingThresholdDb;

    // (5) MODEL §11.4: keep the first L samples and apply a half-Hann fade over the last F of them.
    // w(j) = ½(1 + cos(πj/F)) for j = 0..F−1, so the fade starts at unity and ends near zero.
    std::vector<double> h(hl.begin(), hl.begin() + static_cast<std::ptrdiff_t>(L));
    const std::size_t fadeLen = std::min(L / 8, kFadeMaxSamples);
    for (std::size_t j = 0; j < fadeLen; ++j) {
        const double w = 0.5 * (1.0 + std::cos(kPi * static_cast<double>(j) / static_cast<double>(fadeLen)));
        h[L - fadeLen + j] *= w;
    }

    // (6) MODEL §11.6: one real scalar gain, applied to the finished IR.
    double gain = 1.0;
    switch (opt.normalization) {
        case NormMode::None:
            gain = opt.referenceGain;
            break;
        case NormMode::Peak: {
            double peak = 0.0;
            for (double v : h) peak = std::max(peak, std::abs(v));
            gain = peak > 0.0 ? kPeakTarget / peak : 1.0;  // a silent IR has nothing to scale
            break;
        }
        case NormMode::Loudness:
            gain = loudnessGain(S, nfft, fs);
            break;
    }
    res.appliedGain = gain;

    // (7) Convert to float.
    res.ir.resize(L);
    for (std::size_t n = 0; n < L; ++n) res.ir[n] = static_cast<float>(gain * h[n]);
    return res;
}

} // namespace bw::synth
