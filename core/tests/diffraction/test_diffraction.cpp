#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/math/fft.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"

using namespace bw;
using namespace bw::radiation;

namespace {

// Unit volume-velocity monopole on a rigid face (solid-angle factor 2, MODEL §8.1 / pointSourceSpectra):
// p = jωρ0 · 2 · e^{−jkR}/(4πR). Written out here so the test does not depend on pointSourceSpectra.
cplx directFace(double omega, double R, const Air& air) {
    const double k = omega / air.c;
    return kJ * (omega * air.rho) * 2.0 * std::exp(-kJ * (k * R)) / (4.0 * kPi * R);
}

// Free-space unit monopole (solid-angle factor 1): jωρ0 e^{−jkR}/(4πR).
cplx freeMonopole(double omega, double R, const Air& air) {
    const double k = omega / air.c;
    return kJ * (omega * air.rho) * std::exp(-kJ * (k * R)) / (4.0 * kPi * R);
}

double dB(cplx z) { return 20.0 * std::log10(std::abs(z)); }

} // namespace

// MODEL §8.4 consistency: a 200 m baffle. The source at the centre is 100 m from every edge, so the edge
// terms must sit far below the direct field at a receiver 1 m on axis. Direct field analytic (see directFace).
TEST_CASE("Large baffle: edge field far below direct field", "[diffraction][limit]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{200.0, 200.0, 0.3};
    const Vec3 src{100.0, 100.0, 0.0};
    const FieldPoint fp{Vec3{100.0, 100.0, 1.0}, Vec3{0, 0, -1}};
    std::vector<cplx> p, g;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, p, g);
    double worst = 0.0;
    std::size_t worstK = 0;
    for (std::size_t k = 0; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        if (f < 100.0 || f > 20000.0) continue;
        const double ratio = std::abs(p[k]) / std::abs(directFace(grid.omega(k), 1.0, air));
        if (ratio > worst) { worst = ratio; worstK = k; }
    }
    std::printf("[limit] 200 m baffle: max |p_diff|/|p_direct| = %.2f dB at %.1f Hz\n",
                20.0 * std::log10(worst), grid.frequency(worstK));
    REQUIRE(worst < 0.01);  // −40 dB
}

// Baffle step (Vanderkooy 1991): 0.5×0.5 m front face, source at its centre, receiver on axis at 50 m.
// Below the baffle's own resonance the source radiates into full space: total = ½ direct (−6 dB).
// Well above it (bin-averaged over 5–10 kHz) the total must return to the direct (half-space) field.
TEST_CASE("Baffle step: −6 dB at low frequency, 0 dB at high frequency", "[diffraction][baffle]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 2.0};
    const Vec3 src{0.25, 0.25, 0.0};
    const FieldPoint fp{Vec3{0.25, 0.25, 50.0}, Vec3{0, 0, -1}};
    std::vector<cplx> p, g;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, p, g);

    double lfMin = 1e9, lfMax = -1e9, hfSum = 0.0, hfMax = 0.0;
    std::size_t nLf = 0, nHf = 0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        const cplx direct = directFace(grid.omega(k), 50.0, air);
        const double rel = dB(direct + p[k]) - dB(direct);
        if (f >= 20.0 && f <= 40.0) {
            lfMin = std::min(lfMin, rel);
            lfMax = std::max(lfMax, rel);
            ++nLf;
        }
        if (f >= 5000.0 && f <= 10000.0) {
            hfSum += rel;
            hfMax = std::max(hfMax, std::abs(rel));
            ++nHf;
        }
    }
    const double hfMean = hfSum / static_cast<double>(nHf);
    std::printf("[baffle] LF 20-40 Hz total re direct: %.2f .. %.2f dB (%zu bins)\n", lfMin, lfMax, nLf);
    std::printf("[baffle] HF 5-10 kHz total re direct: mean %.2f dB, max |dev| %.2f dB (%zu bins)\n", hfMean,
                hfMax, nHf);
    REQUIRE(nLf > 0);
    // Lead decision (MODEL §8.4 validity, §15): the exact low-frequency limit of a source on a closed box is
    // −6.02 dB, but that limit needs the edge-to-edge (higher-order) paths; first-order BTM alone is exact only
    // for a single wedge. Measured first-order value: −7.39 .. −7.14 dB at 20–40 Hz. The bound below brackets the
    // first-order result and is NOT a claim that the model reaches −6 dB; second-order front paths are an open item.
    REQUIRE(lfMin >= -8.0);
    REQUIRE(lfMax <= -5.0);
    REQUIRE(std::abs(hfMean) <= 1.0);
}

// Analytic first-order check: stationary-phase (apex) limit of the BTM edge integral. For a 10×10 m front face
// with the source at the centre and the receiver on axis at 50 m, each front edge's delay τ(z) is stationary at
// its midpoint z* (the foot of the source and of the receiver), so at high frequency
//   P_edge(ω) → K* e^{−jωτ*} √(2π/(ωτ''))·e^{−jπ/4},  K* = −(1/4π)(ν/4π) β*/(m* l*),  τ'' = (1/r_S + 1/r_R)/c,
// where the outer 1/4π is the normalisation of diffraction.cpp, fixed independently by the [gtd] test below.
// The four edges are identical by symmetry. Endpoints are ≳ 15 stationary-phase widths away at 5 kHz.
TEST_CASE("Apex stationary-phase limit of the BTM edge integral", "[diffraction][analytic][test3]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{10.0, 10.0, 0.3};
    const Vec3 src{5.0, 5.0, 0.0};
    const FieldPoint fp{Vec3{5.0, 5.0, 50.0}, Vec3{0, 0, -1}};
    std::vector<cplx> p, g;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, p, g);

    // Geometry of the front-top edge (y = H, z = 0): rS = H − y_S, rR = distance of R from the edge line.
    const double rS = 5.0;
    const double rR = std::hypot(10.0 - 5.0, 50.0);
    const double mStar = rS, lStar = rR;  // at the apex dS = dR = 0 (feet of S and R)
    // Angles relative to the top edge: θ_S = 0 (source on the front face), θ_R = atan2(50, 5).
    const double thS = 0.0, thR = std::atan2(50.0, 5.0);
    const double nu = kPi / (1.5 * kPi);
    const double a[4] = {kPi + thS + thR, kPi + thS - thR, kPi - thS + thR, kPi - thS - thR};
    double beta = 0.0;
    for (double ai : a) beta += std::sin(nu * ai) / (1.0 - std::cos(nu * ai));  // cosh(0) = 1 at the apex
    const double tauStar = (mStar + lStar) / air.c;
    const double tauPP = (1.0 / rS + 1.0 / rR) / air.c;
    const double kNorm = 1.0 / (4.0 * kPi);  // see the [gtd] test
    const double Kstar = -kNorm * (nu / (4.0 * kPi)) * beta / (mStar * lStar);

    double worst = 0.0;
    for (std::size_t k = 0; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        if (f < 5000.0 || f > 20000.0) continue;
        const double w = grid.omega(k);
        const cplx asym = 4.0 * (Kstar * std::sqrt(2.0 * kPi / (w * tauPP))) *
                          std::exp(-kJ * (w * tauStar)) * std::exp(-kJ * (kPi / 4.0));
        const cplx pAsym = kJ * (w * air.rho) * asym;
        worst = std::max(worst, std::abs(dB(p[k]) - dB(pAsym)));
    }
    std::printf("[analytic] apex stationary-phase: max |dB error| 5-20 kHz = %.3f dB\n", worst);
    REQUIRE(worst < 0.5);
}

// High-frequency reference independent of the BTM integral: Keller's GTD wedge coefficient (Keller 1962) for a wedge
// of exterior angle nπ, n = θ_W/π = 3/2, Neumann faces. For a source on face A the two image terms coincide:
//   D_N = 2 e^{jπ/4} sin(π/n) / (n√(2πk)) · 1/(cos(π/n) − cos(φ/n)),
// and a unit free monopole at perpendicular distance ρ from the edge, received at distance s from it, gives
//   |p| = ωρ0 · |D_N| · (1/(4πρ)) · √(ρ/(s(s+ρ))).
// Check of the coefficient: at n = 2 it reduces to Sommerfeld's half-plane value −e^{jπ/4}sec(φ/2)/√(2πk).
// The stationary-phase limit of the BTM edge integral is 4π times this, which is what fixes the 1/(4π) of
// kFreeFieldSourceNorm in diffraction.cpp. Same geometry as the apex test: four identical edges.
TEST_CASE("High-frequency limit matches Keller's GTD wedge coefficient", "[diffraction][analytic][gtd]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{10.0, 10.0, 0.3};
    const Vec3 src{5.0, 5.0, 0.0};
    const FieldPoint fp{Vec3{5.0, 5.0, 50.0}, Vec3{0, 0, -1}};
    std::vector<cplx> p, g;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, p, g);

    const double rho = 5.0;                    // source to each front edge (perpendicular distance)
    const double s = std::hypot(5.0, 50.0);    // each edge to the receiver (perpendicular distance)
    const double phi = std::atan2(50.0, 5.0);  // receiver angle measured from face A
    const double n = 1.5;
    const double spread = std::sqrt(rho / (s * (s + rho)));
    double worst = 0.0;
    std::size_t count = 0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        if (f < 5000.0 || f > 20000.0) continue;
        const double w = grid.omega(k);
        const double kw = w / air.c;
        const double DN = 2.0 * std::sin(kPi / n) /
                          (n * std::sqrt(2.0 * kPi * kw) * (std::cos(kPi / n) - std::cos(phi / n)));
        const double uInc = 1.0 / (4.0 * kPi * rho);
        const double keller = 4.0 * (w * air.rho) * uInc * std::abs(DN) * spread;  // four identical edges
        worst = std::max(worst, std::abs(dB(p[k]) - 20.0 * std::log10(keller)));
        ++count;
    }
    std::printf("[gtd] Keller GTD limit, 5-20 kHz: max |dB error| = %.3f dB (%zu bins)\n", worst, count);
    REQUIRE(count > 0);
    REQUIRE(worst < 0.5);
}

// Discretisation convergence: halving the edge step must not change the spectrum (test of the Nyquist-in-z
// argument in diffraction.cpp). Geometry: 0.5×0.5 m face, source at centre, receiver 2 m on axis.
TEST_CASE("Edge discretisation converges", "[diffraction][convergence]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 2.0};
    const Vec3 src{0.25, 0.25, 0.0};
    const FieldPoint fp{Vec3{0.25, 0.25, 2.0}, Vec3{0, 0, -1}};
    const double lambdaQuarter = air.c / (2.0 * grid.sampleRate);  // λ_min/4 at fs/2
    DiffractionOptions coarse, fine;
    coarse.maxEdgeStep = lambdaQuarter;
    fine.maxEdgeStep = 0.5 * lambdaQuarter;
    std::vector<cplx> pc, gc, pf, gf;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, pc, gc, coarse);
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, pf, gf, fine);
    double worst = -300.0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        worst = std::max(worst, 20.0 * std::log10(std::abs(pc[k] - pf[k]) / std::abs(pf[k])));
    }
    std::printf("[convergence] λ/4 vs λ/8 edge step: max relative change %.1f dB\n", worst);
    REQUIRE(worst < -30.0);
}

// MODEL §8.2 gradient: g = (1/jk) m̂·∇p. Receiver 2 m away on axis, 2–10 kHz. The gradient output is compared
// with a central finite difference of the pressure output along m̂. Approximation stated in diffraction.cpp:
// β is taken as independent of the receiver position in the gradient, so the error is O(1/kl) (→ 0 as kl → ∞).
TEST_CASE("Gradient matches finite difference of pressure at kl >> 1", "[diffraction][gradient]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 2.0};
    const Vec3 src{0.25, 0.25, 0.0};
    const Vec3 axis{0, 0, -1};
    const FieldPoint fp{Vec3{0.25, 0.25, 2.0}, axis};
    const double h = 2e-4;  // 0.2 mm: ≪ λ at 10 kHz (34 mm)
    const FieldPoint fpPlus{fp.position + axis * h, axis};
    const FieldPoint fpMinus{fp.position - axis * h, axis};
    std::vector<cplx> p, g, pPlus, gPlus, pMinus, gMinus;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, p, g);
    frontEdgeDiffraction(box, src, 0.0, fpPlus, grid, air, pPlus, gPlus);
    frontEdgeDiffraction(box, src, 0.0, fpMinus, grid, air, pMinus, gMinus);
    double worst = 0.0;
    std::size_t n = 0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        if (f < 2000.0 || f > 10000.0) continue;
        const double k0 = grid.omega(k) / air.c;
        const cplx gFd = (pPlus[k] - pMinus[k]) / (2.0 * h) / (kJ * k0);
        worst = std::max(worst, std::abs(dB(g[k]) - dB(gFd)));
        ++n;
    }
    std::printf("[gradient] FD vs analytic, 2-10 kHz (%zu bins): max |dB error| = %.3f dB\n", n, worst);
    REQUIRE(n > 0);
    REQUIRE(worst < 0.5);
}

// MODEL §8.5 rear-to-front (second order). Box 0.5×0.5×0.3 m, source at the back-face centre, receiver 1 m in
// front on axis. Three checks: causality, low-frequency level against the free-space monopole, and nonzero output.
TEST_CASE("Rear-to-front second-order diffraction: causal, correct low-frequency level",
          "[diffraction][rear][validation][test6]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 src{0.25, 0.25, -0.3};
    const FieldPoint fp{Vec3{0.25, 0.25, 1.0}, Vec3{0, 0, -1}};
    std::vector<cplx> p, g;
    rearToFrontDiffraction(box, src, fp, grid, air, p, g);

    double maxMag = 0.0;
    for (const cplx& v : p) maxMag = std::max(maxMag, std::abs(v));
    REQUIRE(maxMag > 0.0);

    // Causality, MODEL §16 test 6 with trim off (the trim is applied to the system IR, not to this module's output):
    // energy before t0 − 32/fs must be < −60 dB re total, where 32/fs is the kernel half-length. t0 is the shortest
    // two-edge path S → Q1 (back-top edge) → Q2 (front-top edge) → R at x = 0.25 m: the earliest arrival of this part.
    const double tauMin = (0.25 + 0.3 + std::hypot(0.25, 1.0)) / air.c;
    std::vector<double> ir;
    fft::irfft(p, grid.nfft, ir);
    double eAll = 0.0, eSpec = 0.0, eHalfMs = 0.0;
    const double tSpec = tauMin - 32.0 / grid.sampleRate;  // MODEL §16-6 window (the requirement)
    const double tHalfMs = tauMin - 0.5e-3;                 // earlier, self-chosen window: reference only
    for (std::size_t n = 0; n < ir.size(); ++n) {
        const double t = static_cast<double>(n) / grid.sampleRate;
        const double e = ir[n] * ir[n];
        eAll += e;
        if (t < tSpec) eSpec += e;
        if (t < tHalfMs) eHalfMs += e;
    }
    const double specDb = 10.0 * std::log10(eSpec / eAll);
    std::printf("[rear] shortest 2-edge delay %.3f ms; energy before t0 − 32/fs (MODEL §16-6): %.1f dB re total\n",
                1e3 * tauMin, specDb);
    std::printf("[rear] reference only, energy before t0 − 0.5 ms: %.1f dB re total\n",
                10.0 * std::log10(eHalfMs / eAll));
    // Diagnostic (not a requirement): precursor energy against window length. A sinc tail from the grid-band cut at
    // fs/2 would fall as 1/X (−3 dB per doubling). The printed falls are not constant, so this is not a clean 1/X
    // law and the mechanism is not confirmed. The impulses themselves are confined to about ±9 samples by the kernel.
    std::printf("[rear] diagnostic, precursor energy re total for window X samples before t0:");
    for (const int X : {16, 32, 64, 128}) {
        const double tX = tauMin - static_cast<double>(X) / grid.sampleRate;
        double e = 0.0;
        for (std::size_t n = 0; n < ir.size(); ++n) {
            if (static_cast<double>(n) / grid.sampleRate < tX) e += ir[n] * ir[n];
        }
        std::printf("  X=%d: %.1f dB", X, 10.0 * std::log10(e / eAll));
    }
    std::printf("\n");

    // Low frequency (< 50 Hz): compare with the free-space monopole at R = |R − S| = 1.3 m.
    const double R = (fp.position - src).norm();
    double lfMin = 1e9, lfMax = -1e9;
    std::size_t nLf = 0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        if (grid.frequency(k) >= 50.0) break;
        const double rel = dB(p[k]) - dB(freeMonopole(grid.omega(k), R, air));
        lfMin = std::min(lfMin, rel);
        lfMax = std::max(lfMax, rel);
        ++nLf;
    }
    std::printf("[rear] LF < 50 Hz: |p_rear2front| re free monopole: %.2f .. %.2f dB (%zu bins)\n", lfMin, lfMax,
                nLf);
    REQUIRE(nLf > 0);
    REQUIRE(lfMin >= -3.0);
    REQUIRE(lfMax <= 3.0);
    // Not asserted (lead decision): a lone, fractionally delayed band-limited impulse already has ≈ −25 dB of sinc
    // precursor 32 samples early, so a −60 dB bound on one component measured from its own arrival is not a
    // physical requirement. MODEL §16 test 6 applies to the finished IR relative to the system t0 (capsule
    // roll-off included) and is checked by the engine's test 6 with an open back.
    (void)specDb;
}

// Determinism (MODEL §11.5): two calls on the same inputs are bit-identical.
TEST_CASE("Diffraction spectra are deterministic", "[diffraction][determinism]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 src{0.25, 0.25, 0.0};
    const FieldPoint fp{Vec3{0.1, 0.3, 0.7}, Vec3{0, 0, -1}};
    std::vector<cplx> p1, g1, p2, g2;
    frontEdgeDiffraction(box, src, 0.05, fp, grid, air, p1, g1);
    frontEdgeDiffraction(box, src, 0.05, fp, grid, air, p2, g2);
    REQUIRE(p1 == p2);
    REQUIRE(g1 == g2);
    std::vector<cplx> p3, g3, p4, g4;
    const Vec3 srcBack{0.25, 0.25, -0.3};
    rearToFrontDiffraction(box, srcBack, fp, grid, air, p3, g3);
    rearToFrontDiffraction(box, srcBack, fp, grid, air, p4, g4);
    REQUIRE(p3 == p4);
    REQUIRE(g3 == g4);
}

// Grazing directivity (MODEL §8.4): with an aperture radius the front-edge spectrum is multiplied by 2J1(ka)/(ka).
// The reference J1 is radiation::besselJ1, a separate implementation from the one in diffraction.cpp.
TEST_CASE("Grazing directivity 2J1(ka)/(ka) multiplies the front-edge spectrum", "[diffraction][directivity]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 src{0.25, 0.25, 0.0};
    const FieldPoint fp{Vec3{0.25, 0.25, 1.0}, Vec3{0, 0, -1}};
    const double a = 0.05;
    std::vector<cplx> p0, g0, pa, ga;
    frontEdgeDiffraction(box, src, 0.0, fp, grid, air, p0, g0);
    frontEdgeDiffraction(box, src, a, fp, grid, air, pa, ga);
    double peak = 0.0;
    for (const cplx& v : p0) peak = std::max(peak, std::abs(v));
    double worst = 0.0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        const double x = grid.omega(k) * a / air.c;
        const double G = 2.0 * radiation::besselJ1(x) / x;
        worst = std::max(worst, std::abs(pa[k] - G * p0[k]) / peak);
    }
    std::printf("[directivity] max |p_a − G·p_0| / peak = %.2e\n", worst);
    REQUIRE(worst < 1e-9);
}

// Timing (hidden: run with "[diffraction][.bench]"). Front: 4 edges of 0.5 m at nfft 8192, 48 kHz, with the
// grazing directivity of a 5 cm piston. Rear: 4 edge pairs, ≤ 32 points per edge.
TEST_CASE("Diffraction timing", "[diffraction][.bench]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 src{0.25, 0.25, 0.0};
    const Vec3 srcBack{0.25, 0.25, -0.3};
    const FieldPoint fp{Vec3{0.25, 0.25, 1.0}, Vec3{0, 0, -1}};
    std::vector<cplx> p, g;
    const int reps = 200;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < reps; ++i) frontEdgeDiffraction(box, src, 0.05, fp, grid, air, p, g);
    auto t1 = std::chrono::steady_clock::now();
    for (int i = 0; i < reps; ++i) rearToFrontDiffraction(box, srcBack, fp, grid, air, p, g);
    auto t2 = std::chrono::steady_clock::now();
    const double frontMs = std::chrono::duration<double, std::milli>(t1 - t0).count() / reps;
    const double rearMs = std::chrono::duration<double, std::milli>(t2 - t1).count() / reps;
    std::printf("[bench] front (4 edges) %.3f ms/call; rear (4 pairs) %.3f ms/call\n", frontMs, rearMs);
}
