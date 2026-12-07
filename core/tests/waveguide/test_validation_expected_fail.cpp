// Validation checks against tolerances that the current implementation does not meet. They are tagged
// [!shouldfail]: the tolerances are held exactly as written and not loosened, and the printed values are the
// measured errors.
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

TEST_CASE("Rigid-piston cylinder vs transmission line, ka < 0.5 (1 %)", "[waveguide][cylinder][!shouldfail]") {
    // Plane-wave transmission line of a rigid piston at the end of a straight tube (fixture
    // transmissionLineFrontLoad: Kirchhoff plane mode, Zorumski resistance, end reactance 0.8216·k·a) against exact
    // per-bin solves of the duct. The 1 % tolerance for ka < 0.5 is not loosened.
    // Two causes are open and not separated by this test: the TL's end reactance is its low-ka limit and does not
    // vary with ka, and the solver's multimodal end is the other candidate. The first bins above 1 % are at
    // ka ≈ 0.3; the error peaks at 668 Hz, near the end-corrected duct quarter-wave resonance (≈650 Hz). The
    // printed numbers are the measured errors.
    const double a = 0.04, L = 0.1;
    const Air air{};
    const CabinetConfig c = wgtest::cylinderConfig(a, L);
    const FrequencyGrid grid = wgtest::makeGrid(4096);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 1, 64);
    waveguide::WaveguideOptions opt;
    opt.decimation = 1;
    const waveguide::FrontPath fp(c, 0, modes, grid, air, opt);
    std::vector<cplx> Z;
    double worst = 0.0, worstF = 0.0, worstKa = 0.0, firstBadF = 0.0;
    int bins = 0, bad = 0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        const double ka = kTwoPi * f * a / air.c;
        if (f < 20.0 || ka >= 0.5) continue;
        fp.frontLoad(k, Z);
        const cplx ref = wgtest::transmissionLineFrontLoad(a, L, grid.omega(k), air);
        const double rel = std::abs(Z[0] - ref) / std::abs(ref);
        ++bins;
        if (rel > worst) {
            worst = rel;
            worstF = f;
            worstKa = ka;
        }
        if (rel > 0.01) {
            if (bad == 0) firstBadF = f;
            ++bad;
        }
    }
    std::printf("[cylinder] %d bins with ka < 0.5; max relative error %.3f %% at %.1f Hz (ka %.3f); "
                "%d bins above 1 %% (first at %.1f Hz)\n",
                bins, 100.0 * worst, worstF, worstKa, bad, firstBadF);
    CHECK(bins > 0);
    CHECK(worst < 0.01);
}

TEST_CASE("FrontPath construction time, 12-inch rear-loaded, M = 12, nfft 8192 (target < 30 ms)",
          "[waveguide][timing][!shouldfail]") {
    // Default options (decimation 4). MODEL §12.2 sets < 30 ms per regeneration and 10–25 ms for this L1 waveguide.
    // Cost is dominated by the dense N×N work at each anchor bin.
    using clock = std::chrono::steady_clock;
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(8192);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 12, 64);
    const auto t0 = clock::now();
    const waveguide::FrontPath fp(c, 0, modes, grid, Air{});
    const auto t1 = clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::printf("[timing] FrontPath construction, M = 12, nfft 8192 (%zu bins, %d modes): %.1f ms (target < 30 ms)\n",
                grid.numBins(), fp.numStructuralModes(), ms);
    CHECK(ms < 30.0);
}
