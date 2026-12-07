#pragma once
// Frequency grid for H(ω) (MODEL.md §11.1). Bins k = 0..nfft/2, f_k = k·fs/nfft.
#include <cstddef>
#include "boxwright/math/types.hpp"

namespace bw {

struct FrequencyGrid {
    double sampleRate = 48000.0;
    int nfft = 8192;  // even, power of two

    std::size_t numBins() const { return static_cast<std::size_t>(nfft / 2 + 1); }
    double frequency(std::size_t k) const { return static_cast<double>(k) * sampleRate / nfft; }
    double omega(std::size_t k) const { return kTwoPi * frequency(k); }
};

} // namespace bw
