#pragma once
// Deterministic real FFTs (pocketfft, no multithreading). MODEL.md §11.5.
#include <vector>
#include "boxwright/math/types.hpp"

namespace bw::fft {

// Forward real FFT: x (length n, n even) -> X (n/2+1 bins), X_k = Σ x_n e^{-j2πkn/n}. Unnormalized.
void rfft(const std::vector<double>& x, std::vector<cplx>& X);

// Inverse real FFT: X (n/2+1 bins) -> x (length n), x_n = (1/n) Σ_k X_k e^{+j2πkn/n} (Hermitian extension).
// The imaginary parts of X[0] and X[n/2] are ignored.
void irfft(const std::vector<cplx>& X, int n, std::vector<double>& x);

// Complex FFT in place, forward (sign -1) or backward (+1, unnormalized).
void cfft(std::vector<cplx>& x, bool forward);

} // namespace bw::fft
