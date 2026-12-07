#pragma once
// Numerical helpers of the cavity module (MODEL.md §5.2, §5.5). Exposed (not part of the public
// CavityModel API) so that the quadrature can be tested against a brute-force reference.
#include <vector>

namespace bw::cavity::detail {

// Gauss–Legendre nodes x_i and weights w_i on [-1, 1] for n ≥ 1, from Newton iteration on P_n.
// Deterministic: fixed initial guesses, fixed iteration cap.
void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w);

// Mean over a disk of radius a centred at (x0, y0) of cos(nx·π·x/Lx)·cos(ny·π·y/Ly), in the internal
// frame of MODEL §5.1. Gauss–Legendre in r with nr nodes, periodic trapezoid in θ with nt nodes.
// This is ψ̄_n,i of MODEL §5.2 for a rear face at z' = 0 (the z-factor is then 1).
double diskMeanCosineMode(int nx, int ny, double Lx, double Ly, double x0, double y0, double a,
                          int nr, int nt);

// Node counts for the disk quadrature. kMaxA = a · max_n √((nx π/Lx)² + (ny π/Ly)²) over the retained
// modes, i.e. the largest in-plane wavenumber times the disk radius. The counts grow with it so that
// the disk-mean error is below 1e-6 (verified against a brute-force grid in the tests).
int diskRadialNodes(double kMaxA);
int diskAzimuthNodes(double kMaxA);

// Exact mean of cos(n·π·x/L) over [x1, x2] (n = 0 gives 1). Used for patch-averaged mode shapes on the
// opening (MODEL §5.5).
double meanCos1D(int n, double L, double x1, double x2);

} // namespace bw::cavity::detail
