#include "boxwright/math/fft.hpp"
#include <pocketfft_hdronly.h>
#include <stdexcept>

namespace bw::fft {

void rfft(const std::vector<double>& x, std::vector<cplx>& X) {
    const std::size_t n = x.size();
    X.assign(n / 2 + 1, cplx{});
    pocketfft::shape_t shape{n};
    pocketfft::stride_t sin{static_cast<std::ptrdiff_t>(sizeof(double))};
    pocketfft::stride_t sout{static_cast<std::ptrdiff_t>(sizeof(cplx))};
    pocketfft::r2c(shape, sin, sout, 0, pocketfft::FORWARD, x.data(), X.data(), 1.0);
}

void irfft(const std::vector<cplx>& Xin, int n, std::vector<double>& x) {
    if (n <= 0 || n % 2 != 0 || Xin.size() != static_cast<std::size_t>(n / 2 + 1))
        throw std::invalid_argument("irfft: size mismatch");
    std::vector<cplx> X = Xin;
    X.front().imag(0.0);
    X.back().imag(0.0);
    x.assign(static_cast<std::size_t>(n), 0.0);
    pocketfft::shape_t shape{static_cast<std::size_t>(n)};
    pocketfft::stride_t sin{static_cast<std::ptrdiff_t>(sizeof(cplx))};
    pocketfft::stride_t sout{static_cast<std::ptrdiff_t>(sizeof(double))};
    pocketfft::c2r(shape, sin, sout, 0, pocketfft::BACKWARD, X.data(), x.data(), 1.0 / n);
}

void cfft(std::vector<cplx>& x, bool forward) {
    pocketfft::shape_t shape{x.size()};
    pocketfft::stride_t s{static_cast<std::ptrdiff_t>(sizeof(cplx))};
    pocketfft::c2c(shape, s, s, {0}, forward, x.data(), x.data(), 1.0);
}

} // namespace bw::fft
