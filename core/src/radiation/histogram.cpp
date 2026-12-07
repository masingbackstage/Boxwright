// Delay histogram (MODEL.md §8.1). Impulses w_i·δ(t − τ_i) are written onto an internal grid at 2·f_s with a
// Kaiser-windowed-sinc fractional-delay kernel; the output spectrum is one FFT of that buffer,
//     S(ω_k) = Σ_i w_i e^{−jω_k τ_i}.
// Nothing is interpolated from data: the kernel is the analytic band-limited interpolator evaluated at each
// impulse's exact fractional position, so the only error is the kernel's own passband ripple (< 1e-4 here).
#include "boxwright/radiation/radiation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "boxwright/math/fft.hpp"

namespace bw::radiation {

namespace {

// Kernel half-length in internal samples. MODEL §8.1 says "32 taps"; §16 test 6 uses the same 32-sample
// half-length (the kernel spans −32..+32 around the impulse), so 65 taps in total.
constexpr int kHalf = 32;
constexpr int kTaps = 2 * kHalf + 1;

// Kaiser shape for ≈100 dB stopband attenuation, β = 0.1102 (A − 8.7) with A = 100 dB (Kaiser 1974).
// With 65 taps the cutoff sits at the internal Nyquist r/2 with a transition of ≈0.1 r: the passband
// (≤ 0.45 r, ripple ≈ 10^(−100/20)) covers the grid band (≤ f_s/2 = r/4), and the first image of the grid band
// (starting at 0.75 r) lies in the stopband.
constexpr double kKaiserBeta = 10.0656;

// Impulses sit kLeadSamples after t0 so the first kernel tap keeps index ≥ 1 even when rounding moves the
// impulse centre by half a sample.
constexpr double kLeadSamples = 33.0;
// Buffer slack after the latest impulse, so its last tap (index c + kHalf) is inside the buffer.
constexpr std::size_t kTailSlack = 34;

// Window table resolution in s = (x/kHalf)². The window I0(β√(1−s))/I0(β) is an entire function of s, so cubic
// interpolation of this analytically computed table has error ~1e-10 (checked in the tests). This is
// numerical evaluation of the window, not interpolation of measured data.
constexpr int kWindowSegments = 4096;

// I0(z) = Σ_k q^k/(k!)² with q = (z/2)². The power series converges for every z; ~60 terms suffice for z ≤ 11.
double besselI0FromQuarterSquare(double q) {
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; k < 400; ++k) {
        term *= q / (static_cast<double>(k) * static_cast<double>(k));
        sum += term;
        if (term <= 1e-18 * sum) break;
    }
    return sum;
}

// Table of W(s) = I0(β√(1−s)) / I0(β), s = u² = (x/kHalf)². Built once; deterministic (fixed evaluation order).
std::vector<double> buildWindowTable() {
    const double betaSq4 = kKaiserBeta * kKaiserBeta / 4.0;
    const double norm = besselI0FromQuarterSquare(betaSq4);
    std::vector<double> table(static_cast<std::size_t>(kWindowSegments) + 1);
    for (int i = 0; i <= kWindowSegments; ++i) {
        const double s = static_cast<double>(i) / kWindowSegments;
        table[static_cast<std::size_t>(i)] = besselI0FromQuarterSquare(betaSq4 * (1.0 - s)) / norm;
    }
    return table;
}

const std::vector<double>& windowTable() {
    static const std::vector<double> table = buildWindowTable();
    return table;
}

// Window value at s ∈ [0, 1] by 4-point Lagrange interpolation of the table (nodes −1, 0, 1, 2).
double kaiserWindow(const std::vector<double>& table, double s) {
    const double t = s * kWindowSegments;
    int i = static_cast<int>(t);
    if (i >= kWindowSegments) i = kWindowSegments - 1;
    const double f = t - static_cast<double>(i);
    const int iLo = std::max(i - 1, 0);
    const int iHi = std::min(i + 2, kWindowSegments);
    const double p0 = table[static_cast<std::size_t>(iLo)];
    const double p1 = table[static_cast<std::size_t>(i)];
    const double p2 = table[static_cast<std::size_t>(i + 1)];
    const double p3 = table[static_cast<std::size_t>(iHi)];
    const double l0 = -f * (f - 1.0) * (f - 2.0) / 6.0;
    const double l1 = (f + 1.0) * (f - 1.0) * (f - 2.0) / 2.0;
    const double l2 = -(f + 1.0) * f * (f - 2.0) / 2.0;
    const double l3 = (f + 1.0) * f * (f - 1.0) / 6.0;
    return l0 * p0 + l1 * p1 + l2 * p2 + l3 * p3;
}

// Kernel taps for an impulse centred at internal position `pos` (samples after t0).
// Let c = round(pos) and ε = c − pos ∈ [−½, ½]. Tap j multiplies buffer sample c − kHalf + j, whose offset from
// the impulse is x_j = j − kHalf + ε. Since sin(π x_j) = (−1)^j sin(πε), the sinc needs one sine per impulse:
//     sinc(x_j) = (−1)^j sin(πε) / (π x_j).
// Returns c.
// Normalised taps for the fractional offset ε = c − pos (tap j sits at c − kHalf + j).
void tapsForOffset(double eps, const std::vector<double>& table, std::array<double, kTaps>& taps) {
    const double sinPiEpsOverPi = std::sin(kPi * eps) / kPi;
    const double halfSq = static_cast<double>(kHalf) * static_cast<double>(kHalf);
    for (std::size_t j = 0; j < static_cast<std::size_t>(kTaps); ++j) {
        const double x = static_cast<double>(static_cast<int>(j) - kHalf) + eps;
        const double s = x * x / halfSq;
        if (s > 1.0) {  // outside the window support: the Kaiser window is truncated there
            taps[j] = 0.0;
            continue;
        }
        if (x == 0.0) {  // only when ε = 0 exactly: sinc(0) = 1
            taps[j] = 1.0;
            continue;
        }
        const double sign = (j % 2 == 0) ? 1.0 : -1.0;
        taps[j] = sign * sinPiEpsOverPi / x * kaiserWindow(table, s);
    }
    // Unit DC gain. The ideal band-limited interpolator satisfies Σ_n sinc(n − ε) = 1 exactly (Poisson summation),
    // but the truncated, windowed taps sum to 1 + δ(ε) with |δ| ≈ 6e-5 measured over ε ∈ [−½, ½]. Scaling by
    // 1/Σ taps enforces the exact DC gain at every fractional offset and leaves the kernel's shape unchanged, so the
    // histogram's DC bin equals Σ w_i as the exact operator requires (MODEL §8.1).
    double sum = 0.0;
    for (const double t : taps) sum += t;
    const double inverseSum = 1.0 / sum;
    for (double& t : taps) t *= inverseSum;
}

// Polyphase table of the normalised kernel at kPhases + 1 fractional offsets ε_i = −½ + i/kPhases, built once with
// the exact construction above. A delay's taps are the linear interpolation of the two neighbouring rows: the
// kernel is smooth in ε, so the interpolation error is ≈ |∂²h/∂ε²|·Δε²/8 ≈ 1e-6, below the kernel's own passband
// error (≈ 3e-5), while the per-impulse cost drops from 65 window evaluations + sin to 65 multiply-adds. Rows are
// unit-sum, so interpolated taps keep unit DC gain up to rounding.
constexpr int kPhases = 1024;

const std::vector<double>& polyphaseTable() {
    static const std::vector<double> table = [] {
        std::vector<double> t(static_cast<std::size_t>(kPhases + 1) * kTaps);
        std::array<double, kTaps> row{};
        for (int i = 0; i <= kPhases; ++i) {
            const double eps = -0.5 + static_cast<double>(i) / kPhases;
            tapsForOffset(eps, windowTable(), row);
            std::copy(row.begin(), row.end(), t.begin() + static_cast<std::ptrdiff_t>(i) * kTaps);
        }
        return t;
    }();
    return table;
}

int interpolatedTaps(double pos, std::array<double, kTaps>& taps) {
    const double c = std::floor(pos + 0.5);
    const double eps = c - pos;  // (−½, ½]
    const double u = (eps + 0.5) * kPhases;
    int i = static_cast<int>(u);
    if (i >= kPhases) i = kPhases - 1;
    const double f = u - static_cast<double>(i);
    const std::vector<double>& t = polyphaseTable();
    const double* r0 = t.data() + static_cast<std::ptrdiff_t>(i) * kTaps;
    const double* r1 = r0 + kTaps;
    for (std::size_t j = 0; j < static_cast<std::size_t>(kTaps); ++j) taps[j] = r0[j] + f * (r1[j] - r0[j]);
    return static_cast<int>(c);
}

} // namespace

DelayHistogram::DelayHistogram(const FrequencyGrid& grid, double minDelay, double maxDelay)
    : grid_(grid), internalRate_(2.0 * grid.sampleRate) {
    if (!(grid.sampleRate > 0.0) || grid.nfft < 2)
        throw std::invalid_argument("DelayHistogram: invalid frequency grid");
    if (!(minDelay >= 0.0) || !(maxDelay >= minDelay))
        throw std::invalid_argument("DelayHistogram: require 0 <= minDelay <= maxDelay");
    // The buffer origin is snapped to a multiple of the internal sample period, so an impulse at a given delay
    // always lands at the same fractional position whatever the span: histograms built over different spans
    // (e.g. one per field point vs. one shared by a diaphragm quadrature) agree to rounding.
    t0_ = std::floor(minDelay * internalRate_ - kLeadSamples) / internalRate_;
    const double lastPos = (maxDelay - t0_) * internalRate_;
    const std::size_t len = static_cast<std::size_t>(std::ceil(lastPos)) + kTailSlack;
    // The buffer is transformed with N_int = 2·nfft points (internal bins = grid bins). Delays spanning more
    // than N_int samples would wrap in time, so they cannot be represented on this grid.
    const std::size_t fftLen = 2 * static_cast<std::size_t>(grid.nfft);
    if (len > fftLen)
        throw std::length_error("DelayHistogram: delay span does not fit the internal FFT length");
    buf_.assign(len, 0.0);
}

void DelayHistogram::add(double delaySeconds, double weight) {
    std::array<double, kTaps> taps{};
    const int c = interpolatedTaps((delaySeconds - t0_) * internalRate_, taps);
    const int first = c - kHalf;
    if (first < 0 || static_cast<std::size_t>(first + kTaps) > buf_.size())
        throw std::out_of_range("DelayHistogram::add: delay outside [minDelay, maxDelay]");
    double* dst = buf_.data() + first;
    for (std::size_t j = 0; j < static_cast<std::size_t>(kTaps); ++j) dst[j] += weight * taps[j];
}

void DelayHistogram::addToSet(std::vector<DelayHistogram>& set, double delaySeconds,
                              const std::vector<double>& weights) {
    if (set.size() != weights.size())
        throw std::invalid_argument("DelayHistogram::addToSet: one weight per histogram is required");
    if (set.empty()) return;
    const DelayHistogram& layout = set.front();
    for (const DelayHistogram& h : set) {
        if (h.buf_.size() != layout.buf_.size() || h.t0_ != layout.t0_ || h.internalRate_ != layout.internalRate_)
            throw std::invalid_argument("DelayHistogram::addToSet: histograms must share grid and delay span");
    }
    std::array<double, kTaps> taps{};
    const int c = interpolatedTaps((delaySeconds - layout.t0_) * layout.internalRate_, taps);
    const int first = c - kHalf;
    if (first < 0 || static_cast<std::size_t>(first + kTaps) > layout.buf_.size())
        throw std::out_of_range("DelayHistogram::addToSet: delay outside [minDelay, maxDelay]");
    for (std::size_t h = 0; h < set.size(); ++h) {
        const double w = weights[h];
        if (w == 0.0) continue;
        double* dst = set[h].buf_.data() + first;
        for (std::size_t j = 0; j < static_cast<std::size_t>(kTaps); ++j) dst[j] += w * taps[j];
    }
}

void DelayHistogram::addScaled(const DelayHistogram& src, double w) {
    if (src.buf_.size() != buf_.size() || src.t0_ != t0_ || src.internalRate_ != internalRate_)
        throw std::invalid_argument("DelayHistogram::addScaled: histograms must share grid and delay span");
    if (w == 0.0) return;
    for (std::size_t i = 0; i < buf_.size(); ++i) buf_[i] += w * src.buf_[i];
}

void DelayHistogram::clear() { std::fill(buf_.begin(), buf_.end(), 0.0); }

void DelayHistogram::spectrum(std::vector<cplx>& out) const {
    const std::size_t fftLen = 2 * static_cast<std::size_t>(grid_.nfft);
    std::vector<double> padded(fftLen, 0.0);
    std::copy(buf_.begin(), buf_.end(), padded.begin());
    std::vector<cplx> X;
    bw::fft::rfft(padded, X);  // unnormalised: X_k = Σ_n x_n e^{−j2πkn/N}; internal bin k ↔ k·fs/nfft
    out.assign(grid_.numBins(), cplx{});
    for (std::size_t k = 0; k < out.size(); ++k) {
        // The buffer's time origin is t0, so multiply by e^{−jω_k t0} to reference the absolute delays.
        out[k] = X[k] * std::polar(1.0, -grid_.omega(k) * t0_);
    }
}

} // namespace bw::radiation
