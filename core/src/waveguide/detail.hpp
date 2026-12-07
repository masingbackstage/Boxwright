#pragma once
// Private helpers of the waveguide module (not part of the public API). MODEL.md §4.2.
#include <cstddef>
#include <vector>
#include "boxwright/math/types.hpp"

namespace bw::waveguide::detail {

// J0(x), J1(x) for x ≥ 0. Power series for x < 12 (cancellation error ≲ 1e-10 absolute there),
// Hankel asymptotic expansion (A&S 9.2.5–9.2.10) for x ≥ 12 (truncation error ≲ 1e-11). These are
// used in the inner loops, where radiation::besselJ0/J1 (trapezoid, O(x) per call) is too slow.
void besselJ0J1(double x, double& j0, double& j1);

// Radial duct-mode eigenvalues: α_0 = 0 (plane mode), α_m = m-th positive zero of J1 (= zero of J0').
// Computed once (Newton from McMahon's guess). m ≤ kMaxZeroIndex.
inline constexpr int kMaxZeroIndex = 96;
double besselJ1Zero(int m);

// Gauss–Legendre nodes/weights on [-1, 1] (Newton on P_n), deterministic. n ≥ 1.
void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w);

// Cached Gauss–Legendre rule of order n: the same nodes and weights as gaussLegendre, computed once per order.
struct GaussRule {
    std::vector<double> x, w;
};
const GaussRule& gaussLegendreRule(int n);

// Radiation-impedance matrix of a baffled circular aperture of radius a, normalised by ρc/(πa²) and
// computed with the Sommerfeld/Hankel representation (see zorumski.cpp for the derivation).
// `ka` > 0, n modes m = 0..n-1 with eigenvalues α_m = besselJ1Zero(m). Row-major n×n.
void zorumskiMatrix(double ka, int n, std::vector<cplx>& Z);

} // namespace bw::waveguide::detail
