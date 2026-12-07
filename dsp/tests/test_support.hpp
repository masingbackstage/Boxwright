#pragma once
// Shared helpers for the dsp tests: deterministic noise, a double-precision reference convolution, error measures and
// the expected output of a crossfade.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace bw::dsp::testing {

// Fixed-seed noise in [-1, 1). The mt19937 sequence is fixed by the standard. The float mapping is done by hand
// (24 random bits scaled by 2^-23), so the values are identical on every platform and compiler.
inline std::vector<float> noise(std::size_t count, std::uint32_t seed) {
    std::mt19937 rng(seed);
    std::vector<float> v(count);
    for (float& s : v) {
        const std::uint32_t bits = static_cast<std::uint32_t>(rng() >> 8);   // 24 random bits
        s = static_cast<float>(bits) * (1.0f / 8388608.0f) - 1.0f;
    }
    return v;
}

// Direct convolution in double precision: y[n] = sum_m h[m] x[n - m], with zero history before n = 0.
inline std::vector<double> directConvolution(const std::vector<float>& h, const std::vector<float>& x) {
    std::vector<double> y(x.size(), 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        const std::size_t taps = std::min(h.size(), n + 1);
        double acc = 0.0;
        for (std::size_t m = 0; m < taps; ++m) {
            acc += static_cast<double>(h[m]) * static_cast<double>(x[n - m]);
        }
        y[n] = acc;
    }
    return y;
}

inline double peakAbs(const std::vector<double>& v) {
    double peak = 0.0;
    for (double s : v) peak = std::max(peak, std::fabs(s));
    return peak;
}

// Largest |got - ref| over the samples [from, to); `to` is clamped to the reference length.
inline double maxAbsError(const std::vector<float>& got, const std::vector<double>& ref, std::size_t from = 0,
                          std::size_t to = std::numeric_limits<std::size_t>::max()) {
    const std::size_t end = std::min(to, ref.size());
    double err = 0.0;
    for (std::size_t i = from; i < end; ++i) {
        err = std::max(err, std::fabs(static_cast<double>(got[i]) - ref[i]));
    }
    return err;
}

// Expected output of one crossfade: `oldValue` before `start`, the linear ramp over [start, start + fade), then
// `newValue`. Sample t of the fade is (1 - t/fade)·old + (t/fade)·new (ARCHITECTURE.md §4.3).
inline double rampedSample(double oldValue, double newValue, std::size_t n, std::size_t start, std::size_t fade) {
    if (n < start) return oldValue;
    const std::size_t t = n - start;
    if (t >= fade) return newValue;
    const double g = static_cast<double>(t) / static_cast<double>(fade);
    return (1.0 - g) * oldValue + g * newValue;
}

} // namespace bw::dsp::testing
