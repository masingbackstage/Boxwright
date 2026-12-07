#include "boxwright/math/linalg.hpp"
#include <cmath>
#include <utility>

namespace bw::linalg {

bool solve(std::vector<cplx>& A, int n, std::vector<cplx>& B, int nrhs) {
    for (int k = 0; k < n; ++k) {
        int piv = k;
        double best = std::abs(A[k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            const double v = std::abs(A[i * n + k]);
            if (v > best) { best = v; piv = i; }
        }
        if (best == 0.0) return false;
        if (piv != k) {
            for (int j = 0; j < n; ++j) std::swap(A[k * n + j], A[piv * n + j]);
            for (int j = 0; j < nrhs; ++j) std::swap(B[k * nrhs + j], B[piv * nrhs + j]);
        }
        const cplx inv = 1.0 / A[k * n + k];
        for (int i = k + 1; i < n; ++i) {
            const cplx f = A[i * n + k] * inv;
            if (f == cplx{}) continue;
            for (int j = k; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
            for (int j = 0; j < nrhs; ++j) B[i * nrhs + j] -= f * B[k * nrhs + j];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        for (int j = 0; j < nrhs; ++j) {
            cplx s = B[i * nrhs + j];
            for (int c = i + 1; c < n; ++c) s -= A[i * n + c] * B[c * nrhs + j];
            B[i * nrhs + j] = s / A[i * n + i];
        }
    }
    return true;
}

bool invert(std::vector<cplx>& A, int n) {
    std::vector<cplx> I(static_cast<std::size_t>(n) * n, cplx{});
    for (int i = 0; i < n; ++i) I[i * n + i] = 1.0;
    if (!solve(A, n, I, n)) return false;
    A = std::move(I);
    return true;
}

} // namespace bw::linalg
