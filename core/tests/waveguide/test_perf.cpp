// Speed targets: the follow-up brief (construction ≤ 150 ms at 20 Hz anchors, bindGrid ≤ 10 ms at nfft 32768, interior
// operator ≤ 50 ms for 7 points) and MODEL §12.2 (< 30 ms per regeneration). Times are wall-clock, single thread,
// release build, measured on the test machine. Targets that the implementation does not meet are tagged [!shouldfail]:
// the target stays as written, and an unexpected pass is reported as a failure so the tag is removed when it is met.
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <cstdio>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

using Clock = std::chrono::steady_clock;

double elapsedMs(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

}  // namespace

TEST_CASE("Construction at 20 Hz anchors, M = 12, nfft 8192 (targets 150 ms and MODEL 30 ms)",
          "[waveguide][perf][!shouldfail]") {
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(8192);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 12, 64);
    const Clock::time_point t0 = Clock::now();
    const waveguide::FrontPath fp(c, 0, modes, grid, Air{});
    const double ms = elapsedMs(t0);
    std::printf("[perf] construction, %.0f Hz anchors, M = %d, nfft 8192, %zu bins: %.1f ms "
                "(targets 150 ms brief, 30 ms MODEL 12.2)\n",
                waveguide::WaveguideOptions{}.anchorSpacingHz, fp.numStructuralModes(), grid.numBins(), ms);
    CHECK(ms <= 150.0);
    CHECK(ms <= 30.0);
}

TEST_CASE("bindGrid at nfft 32768 (target 10 ms)", "[waveguide][perf]") {
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    waveguide::FrontPath fp(c, 0, modes, 48000.0, 24000.0, Air{});  // anchors only; the grid is bound below
    const FrequencyGrid grid = wgtest::makeGrid(32768);
    const Clock::time_point t0 = Clock::now();
    fp.bindGrid(grid);
    const double ms = elapsedMs(t0);
    std::printf("[perf] bindGrid, nfft 32768, %zu bins: %.2f ms (target 10 ms)\n", grid.numBins(), ms);
    CHECK(ms <= 10.0);
}

TEST_CASE("Interior microphone operator, 7 points, M = 12 (target 50 ms)", "[waveguide][perf][!shouldfail]") {
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(8192);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 12, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, Air{});
    const std::vector<Vec3> pts = {Vec3{0.0, 0.0, 0.010},  Vec3{0.03, 0.0, 0.012}, Vec3{0.06, 0.04, 0.008},
                                   Vec3{0.09, 0.0, 0.015}, Vec3{0.02, 0.05, 0.003}, Vec3{0.04, 0.0, 0.006},
                                   Vec3{0.30, 0.0, 0.010}};
    const std::vector<double> w(pts.size(), 1.0);
    std::vector<cplx> op;
    const Clock::time_point t0 = Clock::now();
    const std::vector<std::size_t> outside = fp.interiorMicOperator(pts, w, Vec3{0.0, 0.0, 1.0}, 0.5, op);
    const double ms = elapsedMs(t0);
    std::printf("[perf] interior operator, 7 points (%zu outside), %zu bins: %.1f ms (target 50 ms)\n", outside.size(),
                grid.numBins(), ms);
    CHECK(ms <= 50.0);
}

TEST_CASE("Zorumski matrix time over the anchor set (report only)", "[.perfsplit]") {
    // Breakdown of the construction cost: the Zorumski radiation matrix is one call per anchor.
    std::vector<cplx> Z;
    for (int n : {8, 14, 24}) {
        const Clock::time_point t0 = Clock::now();
        for (int j = 1; j <= 1200; ++j) {
            const double ka = kTwoPi * 20.0 * j * 0.1 / 343.0;  // aperture radius 0.1 m, anchors 20 Hz to 24 kHz
            waveguide::zorumskiImpedance(ka, n, Z);
        }
        std::printf("[perfsplit] zorumskiImpedance, N = %d, 1200 anchors: %.1f ms\n", n, elapsedMs(t0));
    }
}

TEST_CASE("Construction time vs duct-mode cap (report only)", "[.perfsplit]") {
    // Scaling of the anchor solve with the duct-mode count: maxModes caps N, so the count is 3 throughout for cap 3.
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(8192);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 12, 64);
    for (int cap : {3, 8, 24}) {
        waveguide::WaveguideOptions opt;
        opt.maxModes = cap;
        const Clock::time_point t0 = Clock::now();
        const waveguide::FrontPath fp(c, 0, modes, grid, Air{}, opt);
        std::printf("[perfsplit] construction, maxModes = %d: %.1f ms\n", cap, elapsedMs(t0));
    }
}
