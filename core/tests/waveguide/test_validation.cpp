#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

// Largest level deviation (dB) of the aperture transfer T(0,0) between two front paths over 20 Hz – 20 kHz.
double maxTransferDeviationDb(const waveguide::FrontPath& x, const waveguide::FrontPath& y, const FrequencyGrid& g) {
    std::vector<cplx> Tx, Ty;
    double worst = 0.0;
    for (std::size_t k = 1; k < g.numBins(); ++k) {
        const double f = g.frequency(k);
        if (f < 20.0 || f > 20000.0) continue;
        x.apertureTransfer(k, Tx);
        y.apertureTransfer(k, Ty);
        worst = std::max(worst, std::abs(20.0 * std::log10(std::abs(Tx[0]) / std::abs(Ty[0]))));
    }
    return worst;
}

// The first n cone bands must be identical on both paths. Otherwise the comparison measures the stair-case
// discretization (23 vs 27 cone bands move the response by ~0.8 dB at 12 kHz) instead of the duct.
bool sameCone(const waveguide::FrontPathGeometry& a, const waveguide::FrontPathGeometry& b, std::size_t n) {
    const auto sized = [n](const waveguide::FrontPathGeometry& g) {
        return g.sectionZ0.size() >= n && g.sectionZ1.size() >= n && g.sectionRadius.size() >= n;
    };
    if (!sized(a) || !sized(b)) return false;
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(a.sectionZ0[i] - b.sectionZ0[i]) > 1e-12 || std::abs(a.sectionZ1[i] - b.sectionZ1[i]) > 1e-12 ||
            std::abs(a.sectionRadius[i] - b.sectionRadius[i]) > 1e-12) {
            return false;
        }
    }
    return true;
}

}  // namespace

TEST_CASE("Mounting convergence: rear to front-loaded as t_b -> 0 (MODEL sec. 16 test 8a)", "[waveguide][validation][test8]") {
    // 12-inch-class driver, t_g = 0, cutout radius = r_s = outer + surround width. Exact per-bin solves on both
    // paths. The surround roll height is 0.5 mm, so the sweep points 18, 9, 4.5 and 1 mm all lie above the roll
    // top. With a 5 mm roll the 4.5 mm and 1 mm points are not a test: buildWall skips the cutout when
    // t_b ≤ h_sur and places the aperture at the roll top, so those rear paths equal the front-loaded path by
    // construction. The t_b = 1e-5 m point is in the same situation, so its pass is by construction too.
    const double hSur = 0.5e-3;
    const double tbs[] = {18e-3, 9e-3, 4.5e-3, 1e-3, 1e-5};
    const FrequencyGrid grid = wgtest::makeGrid(4096);
    waveguide::WaveguideOptions opt;  // default N_s = 28: 27 cone bands + aperture
    opt.decimation = 1;
    const std::size_t nCone = static_cast<std::size_t>(opt.sections - 1);
    const CabinetConfig front = wgtest::driver12(Mounting::FrontLoaded, 0.018, hSur);
    const structure::StructuralModes modes = wgtest::syntheticModes(front, 1, 64);
    const waveguide::FrontPath frontPath(front, 0, modes, grid, Air{}, opt);
    double dev[5] = {};
    for (int i = 0; i < 5; ++i) {
        const CabinetConfig rear = wgtest::driver12(Mounting::RearLoaded, tbs[i], hSur);
        const waveguide::FrontPath rearPath(rear, 0, modes, grid, Air{}, opt);
        CHECK(sameCone(rearPath.geometry(), frontPath.geometry(), nCone));
        dev[i] = maxTransferDeviationDb(rearPath, frontPath, grid);
        std::printf("[test 8a] t_b = %7.3f mm: max |dT| over 20 Hz–20 kHz = %.4f dB\n", tbs[i] * 1e3, dev[i]);
    }
    CHECK(dev[4] < 0.1);  // t_b = 1e-5 m, MODEL §16 test 8a (by construction, see above)
    for (int i = 0; i < 4; ++i) CHECK(dev[i] >= dev[i + 1]);  // monotone approach over {18, 9, 4.5, 1, 0.01} mm
}

TEST_CASE("Front-cavity resonance vs 1-D Webster reference (MODEL sec. 16 test 8b)", "[waveguide][validation][test8]") {
    // The Webster reference is valid only while k·a_cut < 1 at the resonance. MODEL §4.4 chooses a small driver with
    // a deep cone for this reason; smallDeepRear() is that case, and the precondition is checked below.
    const CabinetConfig c = wgtest::smallDeepRear();
    const Air air{};
    const double fWebster = waveguide::websterFrontCavityHz(c, 0, air);
    const FrequencyGrid grid = wgtest::makeGrid(4096);
    waveguide::WaveguideOptions opt;
    opt.decimation = 1;  // exact per-bin solves (decimation 1): Im Zf_00 is not interpolated from anchor bins
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 1, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, air, opt);
    const double fSolver = fp.frontCavityResonanceHz();
    const double a = c.mounting.cutoutRadius;
    const double kaWebster = kTwoPi * fWebster * a / air.c;
    const double kaSolver = kTwoPi * fSolver * a / air.c;
    std::printf("[test 8b] Webster %.1f Hz (k·a_cut %.3f) | solver %.1f Hz (k·a_cut %.3f) | deviation %.2f %%\n",
                fWebster, kaWebster, fSolver, kaSolver, 100.0 * (fSolver - fWebster) / fWebster);
    CHECK(kaWebster < 1.0);
    CHECK(kaSolver < 1.0);
    CHECK(fWebster > 0.0);
    CHECK(fSolver > 0.0);
    CHECK(std::abs(fSolver - fWebster) <= 0.05 * fWebster);
}
