// Tests for bw::synth (MODEL.md §11, §16 tests 6). The spectrum under test is an analytic resonator
// H(ω) = e^{−jωT} ω0² / (ω0² − ω² + jωω0/Q). Its continuous IR h0(t) is known in closed form, but a
// spectrum sampled on N bins represents the band-limited IR (ideal lowpass at fs/2), not h0 itself, so
// the synthesis reference is the band-limited IR, taken from a 64× IRFFT (see bandLimitedFolded).
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "boxwright/math/fft.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/synth/synth.hpp"

using namespace bw;
using namespace bw::synth;
using Catch::Matchers::WithinAbs;

namespace {

// Lowpass resonator with unit DC gain and a pure delay T (seconds).
struct Resonator {
    double f0 = 200.0;
    double Q = 5.0;
    double T = 1.0e-3;

    double w0() const { return kTwoPi * f0; }
    double zeta() const { return 0.5 / Q; }  // 2ζω0 = ω0/Q

    cplx response(double w) const {
        const double w0v = w0();
        const cplx denominator(w0v * w0v - w * w, w * w0v / Q);
        return std::exp(cplx(0.0, -w * T)) * (w0v * w0v) / denominator;
    }

    // Continuous-time IR of the undelayed resonator: h0(t) = (ω0/√(1−ζ²)) e^{−ζω0 t} sin(ω_d t), t ≥ 0.
    double h0(double t) const {
        if (t < 0.0) return 0.0;
        const double z = zeta();
        const double wd = w0() * std::sqrt(1.0 - z * z);
        return (w0() / std::sqrt(1.0 - z * z)) * std::exp(-z * w0() * t) * std::sin(wd * t);
    }
};

// Spectrum of the resonator sampled on an nfft grid (bins 0..nfft/2).
std::vector<cplx> sampleSpectrum(const Resonator& r, int nfft, double fs) {
    std::vector<cplx> H(static_cast<std::size_t>(nfft / 2 + 1));
    for (std::size_t k = 0; k < H.size(); ++k)
        H[k] = r.response(kTwoPi * static_cast<double>(k) * fs / static_cast<double>(nfft));
    return H;
}

// Band-limited reference IR folded onto nfft samples (MODEL §11.2). An nfft-point IRFFT of a sampled
// spectrum is the band-limited IR time-aliased with period nfft, so the reference must be band-limited
// too. The same H sampled on 64·nfft bins gives the band-limited IR with a period 64× longer, far beyond
// the resonator's decay; folding that onto nfft samples reproduces the nfft-grid IRFFT (measured
// difference 2e-17 at 48 kHz, i.e. double rounding). The closed form h0 is not the reference here:
// H ~ 1/ω² has a kink at t = T, and the band-limited IR rings around it (see the closed-form test).
std::vector<double> bandLimitedFolded(const Resonator& r, double fs, int nfft) {
    constexpr int kFactor = 64;
    const int big = kFactor * nfft;
    std::vector<double> x;
    bw::fft::irfft(sampleSpectrum(r, big, fs), big, x);
    const auto period = static_cast<std::size_t>(nfft);
    std::vector<double> folded(period, 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) folded[n % period] += x[n];
    return folded;
}

// The closed form h0(t)/fs sampled at n/fs and folded onto nfft samples. Four periods are ample: each
// period further multiplies the decay by e^{−ζω0·N/fs} ≈ 5e-10 for this resonator. Used only by the
// closed-form cross-check, away from the onset.
std::vector<double> closedFormFolded(const Resonator& r, double fs, int nfft) {
    std::vector<double> folded(static_cast<std::size_t>(nfft), 0.0);
    for (std::size_t n = 0; n < folded.size(); ++n)
        for (int j = 0; j < 4; ++j)
            folded[n] += r.h0((static_cast<double>(n) + static_cast<double>(j) * nfft) / fs - r.T) / fs;
    return folded;
}

// Half-Hann fade over the last F = min(L/8, 512) samples, w(j) = ½(1 + cos(πj/F)), as in MODEL §11.4.
double fadeWeight(int irLength, long long n) {
    const int F = std::min(irLength / 8, 512);
    const long long start = irLength - F;
    if (n < start) return 1.0;
    const double j = static_cast<double>(n - start);
    return 0.5 * (1.0 + std::cos(kPi * j / static_cast<double>(F)));
}

SynthOptions baseOptions(double fs, int irLength = 2048) {
    SynthOptions opt;
    opt.sampleRate = fs;
    opt.irLength = irLength;
    opt.trimBulkDelay = false;
    opt.normalization = NormMode::None;
    opt.referenceGain = 1.0;
    opt.antiAlias = false;  // the analytic references below are brick-wall band-limited
    return opt;
}

double peakOf(const std::vector<float>& v) {
    double p = 0.0;
    for (float x : v) p = std::max(p, static_cast<double>(std::abs(x)));
    return p;
}

double maxDiff(const std::vector<float>& a, const std::vector<float>& b) {
    double d = 0.0;
    for (std::size_t n = 0; n < a.size(); ++n) d = std::max(d, std::abs(static_cast<double>(a[n]) - b[n]));
    return d;
}

// Biquad magnitude² from explicit coefficients, for checking against the BS.1770 table.
struct TableBiquad {
    double b0, b1, b2, a1, a2;
    double power(double w) const {
        const std::complex<double> z1 = std::exp(cplx(0.0, -w));
        const std::complex<double> z2 = z1 * z1;
        const cplx num = b0 + b1 * z1 + b2 * z2;
        const cplx den = 1.0 + a1 * z1 + a2 * z2;
        return std::norm(num) / std::norm(den);
    }
};

// MODEL §11.4: while the tail residual is above −80 dB, the solve is repeated with nfft doubled, up to
// maxFftSize(N_out). synthesize() takes one fixed grid, so the loop belongs to the caller; the test
// repeats it so that the −80 dB requirement is checked on the converged grid.
struct Converged {
    int nfft = 0;
    SynthResult result;
};

Converged synthesizeConverged(const Resonator& r, double fs, int irLength) {
    const SynthOptions opt = baseOptions(fs, irLength);
    int nfft = initialFftSize(irLength);
    for (;;) {
        SynthResult out = synthesize(sampleSpectrum(r, nfft, fs), nfft, opt);
        if (out.aliasingOk || nfft >= maxFftSize(irLength)) return Converged{nfft, out};
        nfft *= 2;
    }
}

} // namespace

TEST_CASE("FFT size rules: initial is pow2 >= 4N, max is pow2 >= 16N (MODEL sec. 11.1, sec. 11.4)", "[synth]") {
    CHECK(initialFftSize(1024) == 4096);
    CHECK(initialFftSize(2048) == 8192);
    CHECK(initialFftSize(1500) == 8192);  // 4·1500 = 6000 rounds up to 8192
    CHECK(initialFftSize(8192) == 32768);
    CHECK(maxFftSize(1024) == 16384);
    CHECK(maxFftSize(2048) == 32768);
    CHECK(maxFftSize(1500) == 32768);  // 16·1500 = 24000 rounds up to 32768
    // The rate-aware cap keeps the time span of 16·N_out samples at 48 kHz.
    CHECK(maxFftSize(2048, 44100.0) == 32768);
    CHECK(maxFftSize(2048, 48000.0) == 32768);
    CHECK(maxFftSize(2048, 88200.0) == 65536);
    CHECK(maxFftSize(2048, 96000.0) == 65536);
    CHECK(maxFftSize(2048, 192000.0) == 131072);
    CHECK(maxFftSize(1024, 2.0 * bw::constants::kAliasingCapReferenceRateHz) == 2 * maxFftSize(1024));  // mirror agrees
    CHECK_THROWS_AS(initialFftSize(0), std::invalid_argument);
    CHECK_THROWS_AS(maxFftSize(-4), std::invalid_argument);
}

TEST_CASE("analytic resonator: IR equals the band-limited reference at every host rate", "[synth][validation][test6]") {
    // MODEL §16 test 6 requires 44.1/48/88.2/96 kHz to pass. The delay is T = 48/fs, i.e. 48 samples at
    // every rate, so e^{−jπ·fs·T} = 1 and the Nyquist bin is real without forcing. At 88.2 and 96 kHz the
    // 8192-sample grid is too short for the ring-down (τ = 2Q/ω0 ≈ 8 ms), so the §11.4 doubling applies.
    for (double fs : {44100.0, 48000.0, 88200.0, 96000.0}) {
        INFO("sample rate " << fs);
        Resonator r;
        r.T = 48.0 / fs;
        const Converged c = synthesizeConverged(r, fs, 2048);
        INFO("converged grid nfft = " << c.nfft);
        const SynthResult& out = c.result;
        REQUIRE(out.aliasingOk);

        const std::vector<double> bl = bandLimitedFolded(r, fs, c.nfft);
        std::vector<double> ref(2048);
        double refPeak = 0.0;
        for (int n = 0; n < 2048; ++n) {
            ref[n] = bl[n] * fadeWeight(2048, n);
            refPeak = std::max(refPeak, std::abs(ref[n]));
        }
        double worst = 0.0;
        for (int n = 0; n < 2048; ++n) worst = std::max(worst, std::abs(out.ir[n] - ref[n]));
        REQUIRE(worst <= 1e-6 * refPeak);
        REQUIRE(out.appliedGain == 1.0);
        REQUIRE(out.trimSeconds == 0.0);

        // Energy before T − 32/fs must be below −60 dB re total (MODEL §16 test 6). Here T − 32/fs
        // corresponds to sample 16.
        const auto preLimit = static_cast<int>(std::lround((r.T - 32.0 / fs) * fs));
        REQUIRE(preLimit == 16);
        double pre = 0.0, total = 0.0;
        for (int n = 0; n < 2048; ++n) {
            const double e = static_cast<double>(out.ir[n]) * out.ir[n];
            total += e;
            if (n < preLimit) pre += e;
        }
        REQUIRE(pre < 1e-6 * total);

        // Tail residual below −80 dB (MODEL §16 test 6).
        REQUIRE(out.tailResidualDb < constants::kAliasingTailThresholdDb);
        REQUIRE(out.aliasingOk);
    }
}

TEST_CASE("analytic resonator: the band-limited reference equals the closed-form IR away from the onset", "[synth][validation][test6]") {
    // The closed form h0 is the continuous IR of H. Sampling H on N bins represents its band-limited IR,
    // which differs from h0 only near the onset kink (H ~ 1/ω²) and decays away from it. Measured at
    // 48 kHz, N = 8192 (numpy, same spectrum), max |h_bl − h0| over the folded IR is 6.9e-5 (0.31 % of
    // peak) at n = 48, 8.1e-6 at n = 49, 5.2e-8 (2.3e-6 of peak) for n ≥ 64, 5.3e-9 (2.4e-7 of peak) for
    // n ≥ 96, and 2.2e-11 for n ≥ 512. The check starts at n = 96, where it holds below 1e-6 of peak.
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const std::vector<double> bl = bandLimitedFolded(r, fs, nfft);
    const std::vector<double> closed = closedFormFolded(r, fs, nfft);
    double peak = 0.0;
    for (int n = 0; n < 2048; ++n) peak = std::max(peak, std::abs(bl[n]));
    double worst = 0.0;
    for (int n = 96; n < 2048; ++n) worst = std::max(worst, std::abs(bl[n] - closed[n]));
    REQUIRE(worst <= 1e-6 * peak);
}

TEST_CASE("analytic resonator: 64x larger FFT gives the same truncated IR", "[synth][validation][test6]") {
    const double fs = 48000.0;
    const Resonator r;  // f0 200 Hz, Q 5, T 1 ms
    const int nfft = initialFftSize(2048);
    const int nfftBig = 64 * nfft;
    const SynthOptions opt = baseOptions(fs);
    const SynthResult small = synthesize(sampleSpectrum(r, nfft, fs), nfft, opt);
    const SynthResult big = synthesize(sampleSpectrum(r, nfftBig, fs), nfftBig, opt);
    REQUIRE(maxDiff(small.ir, big.ir) <= 1e-6 * peakOf(big.ir));
}

TEST_CASE("truncation and tail energies match the band-limited reference over one period", "[synth][validation][test6]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const SynthResult out = synthesize(sampleSpectrum(r, nfft, fs), nfft, baseOptions(fs));

    // Energies of the reference folded onto one period, as MODEL §11.4 defines them.
    const std::vector<double> v = bandLimitedFolded(r, fs, nfft);
    double total = 0.0, tail = 0.0, beyond = 0.0;
    for (std::size_t n = 0; n < v.size(); ++n) {
        total += v[n] * v[n];
        if (n >= v.size() / 2) tail += v[n] * v[n];
        if (n >= 2048) beyond += v[n] * v[n];
    }
    CHECK_THAT(out.tailResidualDb, WithinAbs(10.0 * std::log10(tail / total), 1e-6));
    CHECK_THAT(out.truncatedEnergyDb, WithinAbs(10.0 * std::log10(beyond / total), 1e-6));
    // Sanity: the resonator decays by ~−93 dB over the second half of the FFT window.
    CHECK(out.tailResidualDb < -80.0);
    CHECK(out.truncatedEnergyDb > -60.0);  // a real truncation cost, reported rather than hidden
}

TEST_CASE("trim: onset lands at G samples and the IR equals a 16-sample delayed IR", "[synth]") {
    const double fs = 48000.0;
    const Resonator r;  // 1 ms delay
    const int nfft = initialFftSize(2048);
    SynthOptions opt = baseOptions(fs);
    opt.trimBulkDelay = true;
    opt.bulkDelaySeconds = 1.0e-3;
    const SynthResult out = synthesize(sampleSpectrum(r, nfft, fs), nfft, opt);

    const double guardSeconds = 16.0 / fs;
    CHECK_THAT(out.trimSeconds, WithinAbs(1.0e-3 - guardSeconds, 1e-15));

    const double peak = peakOf(out.ir);
    int onset = -1;
    for (int n = 0; n < static_cast<int>(out.ir.size()); ++n) {
        if (std::abs(out.ir[n]) > 0.01 * peak) {
            onset = n;
            break;
        }
    }
    // G = 16 samples: accept [G−8, G+2] as in the spec.
    CHECK(onset >= 16 - 8);
    CHECK(onset <= 16 + 2);

    // After the trim the net delay is exactly 16 samples, so the IR is the band-limited 16-sample-delayed resonator.
    Resonator delayed = r;
    delayed.T = 16.0 / fs;
    const std::vector<double> bl = bandLimitedFolded(delayed, fs, nfft);
    std::vector<double> refD(2048);
    double refPeak = 0.0;
    for (int n = 0; n < 2048; ++n) {
        refD[n] = bl[n] * fadeWeight(2048, n);
        refPeak = std::max(refPeak, std::abs(refD[n]));
    }
    double worst = 0.0;
    for (int n = 0; n < 2048; ++n) worst = std::max(worst, std::abs(out.ir[n] - refD[n]));
    REQUIRE(worst <= 1e-6 * refPeak);
}

TEST_CASE("trim guard default equals constants::kTrimGuardSamplesAt48k, scaled with rate", "[synth]") {
    for (double fs : {44100.0, 48000.0, 96000.0}) {
        INFO("sample rate " << fs);
        Resonator r;
        r.T = 1.0e-3;
        const int nfft = initialFftSize(2048);
        const auto H = sampleSpectrum(r, nfft, fs);
        SynthOptions defaulted = baseOptions(fs);
        defaulted.trimBulkDelay = true;
        defaulted.bulkDelaySeconds = 1.0e-3;
        SynthOptions explicitGuard = defaulted;
        explicitGuard.trimGuardSamples = constants::kTrimGuardSamplesAt48k * fs / 48000.0;

        const SynthResult a = synthesize(H, nfft, defaulted);
        const SynthResult b = synthesize(H, nfft, explicitGuard);
        REQUIRE(a.trimSeconds == b.trimSeconds);
        REQUIRE(std::memcmp(a.ir.data(), b.ir.data(), a.ir.size() * sizeof(float)) == 0);
    }
}

TEST_CASE("aliasing: a grid too short for the ring-down is flagged, and doubling it clears the flag", "[synth][validation][test6]") {
    // At 88.2 kHz the 8192-sample period is 93 ms, but τ = 2Q/ω0 ≈ 8 ms, so the second half of the grid
    // still holds the ring-down: the residual is about −50 dB (measured −49.6 dB) and the §11.4 flag is set.
    // Doubling the grid (period 186 ms) brings the tail below −80 dB.
    const double fs = 88200.0;
    Resonator r;
    r.T = 48.0 / fs;
    const int n0 = initialFftSize(2048);
    const SynthResult first = synthesize(sampleSpectrum(r, n0, fs), n0, baseOptions(fs));
    CHECK_FALSE(first.aliasingOk);
    CHECK(first.tailResidualDb > -80.0);

    const SynthResult second = synthesize(sampleSpectrum(r, 2 * n0, fs), 2 * n0, baseOptions(fs));
    CHECK(second.aliasingOk);
    CHECK(second.tailResidualDb < -80.0);
}

TEST_CASE("aliasing: Q=2000 is flagged, Q=5 passes", "[synth][validation][test6]") {
    const double fs = 48000.0;
    const int nfft = initialFftSize(2048);

    const Resonator lightly{200.0, 5.0, 1.0e-3};
    const SynthResult ok = synthesize(sampleSpectrum(lightly, nfft, fs), nfft, baseOptions(fs));
    CHECK(ok.aliasingOk);
    CHECK(ok.tailResidualDb < -80.0);

    const Resonator undamped{200.0, 2000.0, 1.0e-3};
    const SynthResult bad = synthesize(sampleSpectrum(undamped, nfft, fs), nfft, baseOptions(fs));
    CHECK_FALSE(bad.aliasingOk);
    CHECK(bad.tailResidualDb > -80.0);

    // The flag is exactly the MODEL §11.4 threshold, mirrored in constants.hpp.
    CHECK(ok.aliasingOk == (ok.tailResidualDb < constants::kAliasingTailThresholdDb));
    CHECK(bad.aliasingOk == (bad.tailResidualDb < constants::kAliasingTailThresholdDb));
}

TEST_CASE("Peak normalization puts the IR peak at -1 dBFS", "[synth]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    SynthOptions opt = baseOptions(fs);
    opt.normalization = NormMode::Peak;
    const SynthResult out = synthesize(sampleSpectrum(r, nfft, fs), nfft, opt);
    // 10^(−1/20) = 0.8912509… ; the "0.891" in the spec is this value truncated.
    CHECK_THAT(peakOf(out.ir), WithinAbs(std::pow(10.0, -1.0 / 20.0), 1e-6));
    CHECK(out.appliedGain > 0.0);
}

TEST_CASE("Loudness normalization: a flat unit response gets gain 0.1", "[synth]") {
    const double fs = 48000.0;
    const int nfft = initialFftSize(2048);
    const std::vector<cplx> flat(static_cast<std::size_t>(nfft / 2 + 1), cplx(1.0, 0.0));
    SynthOptions opt = baseOptions(fs);
    opt.normalization = NormMode::Loudness;
    const SynthResult out = synthesize(flat, nfft, opt);
    CHECK_THAT(out.appliedGain, WithinAbs(0.1, 1e-12));
}

TEST_CASE("Loudness normalization is scale invariant", "[synth]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const auto H = sampleSpectrum(r, nfft, fs);
    std::vector<cplx> H3(H);
    for (auto& z : H3) z *= 3.0;

    SynthOptions opt = baseOptions(fs);
    opt.normalization = NormMode::Loudness;
    const SynthResult a = synthesize(H, nfft, opt);
    const SynthResult b = synthesize(H3, nfft, opt);
    REQUIRE(b.appliedGain * 3.0 == Catch::Approx(a.appliedGain).epsilon(1e-12));
    REQUIRE(maxDiff(a.ir, b.ir) <= 1e-6 * peakOf(a.ir));
}

TEST_CASE("Loudness gain follows the K-weighted pink-noise definition", "[synth]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const auto H = sampleSpectrum(r, nfft, fs);
    SynthOptions opt = baseOptions(fs);
    opt.normalization = NormMode::Loudness;
    const SynthResult out = synthesize(H, nfft, opt);

    // Independent evaluation: g = 0.1·sqrt(Σ w / Σ w|H|²) with w = W_K(f)/f over 20 Hz..min(20 kHz, fs/2).
    double wSum = 0.0, wSpec = 0.0;
    for (std::size_t k = 0; k < H.size(); ++k) {
        const double f = fs * static_cast<double>(k) / nfft;
        if (f < 20.0 || f > std::min(20000.0, fs / 2.0)) continue;
        const double w = kWeightingPower(f, fs) / f;
        wSum += w;
        wSpec += w * std::norm(H[k]);
    }
    CHECK_THAT(out.appliedGain, WithinAbs(0.1 * std::sqrt(wSum / wSpec), 1e-12));
}

TEST_CASE("None normalization applies referenceGain exactly", "[synth]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const auto H = sampleSpectrum(r, nfft, fs);

    const SynthResult unity = synthesize(H, nfft, baseOptions(fs));
    SynthOptions quarter = baseOptions(fs);
    quarter.referenceGain = 0.25;  // a power of two, so the float product is exact
    const SynthResult q = synthesize(H, nfft, quarter);
    REQUIRE(q.appliedGain == 0.25);
    for (std::size_t n = 0; n < q.ir.size(); ++n) REQUIRE(q.ir[n] == 0.25f * unity.ir[n]);

    SynthOptions deflt = baseOptions(fs);
    deflt.referenceGain = 0.01;  // the default K_ref
    const SynthResult d = synthesize(H, nfft, deflt);
    REQUIRE(d.appliedGain == 0.01);
    std::vector<float> expected(unity.ir.size());
    for (std::size_t n = 0; n < expected.size(); ++n) expected[n] = static_cast<float>(0.01 * unity.ir[n]);
    REQUIRE(maxDiff(d.ir, expected) <= 1e-7 * peakOf(unity.ir));
}

TEST_CASE("two runs with the same input are bit-identical", "[synth][validation][test6]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const auto H = sampleSpectrum(r, nfft, fs);
    for (NormMode mode : {NormMode::None, NormMode::Peak, NormMode::Loudness}) {
        SynthOptions opt = baseOptions(fs);
        opt.normalization = mode;
        opt.trimBulkDelay = true;
        opt.bulkDelaySeconds = 1.0e-3;
        const SynthResult a = synthesize(H, nfft, opt);
        const SynthResult b = synthesize(H, nfft, opt);
        REQUIRE(a.ir.size() == b.ir.size());
        REQUIRE(std::memcmp(a.ir.data(), b.ir.data(), a.ir.size() * sizeof(float)) == 0);
        REQUIRE(std::memcmp(&a.appliedGain, &b.appliedGain, sizeof(double)) == 0);
        REQUIRE(std::memcmp(&a.tailResidualDb, &b.tailResidualDb, sizeof(double)) == 0);
        REQUIRE(std::memcmp(&a.truncatedEnergyDb, &b.truncatedEnergyDb, sizeof(double)) == 0);
    }
}

TEST_CASE("K-weighting at 48 kHz reproduces the ITU-R BS.1770 table", "[synth]") {
    // BS.1770-4, Table 1 (48 kHz): stage 1 pre-filter and stage 2 RLB high-pass.
    const TableBiquad pre{1.53512485958697, -2.69169618940638, 1.19839281085285, -1.69065929318241,
                          0.73248077421585};
    const TableBiquad rlb{1.0, -2.0, 1.0, -1.99004745483398, 0.99007225036621};
    const double fs = 48000.0;
    for (double f : {20.0, 100.0, 1000.0, 4000.0, 10000.0, 20000.0}) {
        INFO("f = " << f);
        const double w = kTwoPi * f / fs;
        const double expected = pre.power(w) * rlb.power(w);
        CHECK(kWeightingPower(f, fs) == Catch::Approx(expected).epsilon(1e-9));
    }
    CHECK(kWeightingPower(0.0, fs) == 0.0);  // RLB high-pass has a zero at DC
}

TEST_CASE("K-weighting at other rates agrees with 48 kHz in the audio band", "[synth]") {
    // The bilinear design pre-warps the two corner frequencies, so the response at other rates
    // should track the 48 kHz response closely across the band. Checked at 44.1 and 96 kHz.
    for (double f : {100.0, 1000.0, 5000.0}) {
        INFO("f = " << f);
        const double ref = 10.0 * std::log10(kWeightingPower(f, 48000.0));
        CHECK_THAT(10.0 * std::log10(kWeightingPower(f, 44100.0)), WithinAbs(ref, 0.05));
        CHECK_THAT(10.0 * std::log10(kWeightingPower(f, 96000.0)), WithinAbs(ref, 0.05));
    }
}

TEST_CASE("synthesize rejects inconsistent inputs", "[synth]") {
    const int nfft = 8192;
    SynthOptions opt = baseOptions(48000.0);
    CHECK_THROWS_AS(synthesize(std::vector<cplx>(10), nfft, opt), std::invalid_argument);
    opt.irLength = nfft + 1;
    CHECK_THROWS_AS(synthesize(std::vector<cplx>(static_cast<std::size_t>(nfft / 2 + 1)), nfft, opt),
                    std::invalid_argument);
    opt = baseOptions(0.0);
    CHECK_THROWS_AS(synthesize(std::vector<cplx>(static_cast<std::size_t>(nfft / 2 + 1)), nfft, opt),
                    std::invalid_argument);
}

TEST_CASE("anti-alias response: unity to max(20 kHz, 0.9 f_N), raised cosine to zero at Nyquist (MODEL 11.2)",
          "[synth][antialias]") {
    REQUIRE(constants::kAntiAliasPassbandFraction == 0.9);
    REQUIRE(constants::kAntiAliasMinPassbandHz == 20000.0);
    for (double fs : {44100.0, 48000.0, 88200.0, 96000.0}) {
        INFO("sample rate " << fs);
        const double fN = fs / 2.0;
        const double fa = std::max(constants::kAntiAliasMinPassbandHz, constants::kAntiAliasPassbandFraction * fN);
        CHECK(antiAliasResponse(20000.0, fs) == 1.0);  // the audio band is untouched at every rate
        CHECK(antiAliasResponse(fa, fs) == 1.0);
        CHECK(antiAliasResponse(fN, fs) == 0.0);
        CHECK_THAT(antiAliasResponse(0.5 * (fa + fN), fs), WithinAbs(0.5, 1e-12));
        double prev = 1.0;
        for (int i = 0; i <= 100; ++i) {
            const double a = antiAliasResponse(fa + (fN - fa) * i / 100.0, fs);
            CHECK(a <= prev);
            prev = a;
        }
    }
}

TEST_CASE("anti-alias: synthesize applies exactly H(f) A(f) and nothing else", "[synth][antialias]") {
    const double fs = 48000.0;
    const Resonator r;
    const int nfft = initialFftSize(2048);
    const auto H = sampleSpectrum(r, nfft, fs);
    SynthOptions on = baseOptions(fs);
    on.antiAlias = true;
    std::vector<cplx> HA(H);
    for (std::size_t k = 0; k < HA.size(); ++k) HA[k] *= antiAliasResponse(static_cast<double>(k) * fs / nfft, fs);
    const SynthResult a = synthesize(H, nfft, on);
    const SynthResult b = synthesize(HA, nfft, baseOptions(fs));
    REQUIRE(std::memcmp(a.ir.data(), b.ir.data(), a.ir.size() * sizeof(float)) == 0);
}
