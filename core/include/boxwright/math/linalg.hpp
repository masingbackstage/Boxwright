#pragma once
// Small dense complex linear algebra for per-frequency solves (MODEL.md §6).
// Row-major storage. Deterministic (no threading, fixed pivot order).
#include <vector>
#include "boxwright/math/types.hpp"

namespace bw::linalg {

// Solve A X = B in place: A (n x n), B (n x nrhs). Partial pivoting LU. Returns false if singular.
bool solve(std::vector<cplx>& A, int n, std::vector<cplx>& B, int nrhs);

// Invert A (n x n) in place. Returns false if singular.
bool invert(std::vector<cplx>& A, int n);

} // namespace bw::linalg
