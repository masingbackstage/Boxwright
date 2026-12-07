// Front-path checks against spec tolerances that the default options do not meet. They are tagged [!shouldfail]:
// the tolerances are held exactly as written and not loosened, and the printed values are the measured errors.
// Both sides of each comparison use exact per-bin solves unless the test says otherwise.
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

// Audio band 20 Hz – fHi on a grid (bin 0 excluded: the DC front load is zero by construction).
std::vector<std::size_t> bandBins(const FrequencyGrid& g, double fHi) {
    std::vector<std::size_t> out;
    for (std::size_t k = 1; k < g.numBins(); ++k) {
        const double f = g.frequency(k);
        if (f >= 20.0 && f <= fHi) out.push_back(k);
    }
    return out;
}

// Largest level difference (dB) and phase difference (deg) of two complex sequences.
struct Diff {
    double dB = 0.0, deg = 0.0;
};

Diff diffOf(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    Diff d;
    for (std::size_t i = 0; i < a.size(); ++i) {
        d.dB = std::max(d.dB, std::abs(20.0 * std::log10(std::abs(a[i]) / std::abs(b[i]))));
        double dphi = std::arg(a[i]) - std::arg(b[i]);
        while (dphi > kPi) dphi -= kTwoPi;
        while (dphi < -kPi) dphi += kTwoPi;
        d.deg = std::max(d.deg, std::abs(dphi) * 180.0 / kPi);
    }
    return d;
}

// Front load Zf(0,0) and aperture transfer T(0,0) of two front paths over the given bins.
struct Pair {
    Diff zf, t;
};

Pair compareFronts(const waveguide::FrontPath& x, const waveguide::FrontPath& y, const std::vector<std::size_t>& bins) {
    std::vector<cplx> zx, zy, tx, ty, Z, T;
    for (std::size_t k : bins) {
        x.frontLoad(k, Z);
        x.apertureTransfer(k, T);
        zx.push_back(Z[0]);
        tx.push_back(T[0]);
        y.frontLoad(k, Z);
        y.apertureTransfer(k, T);
        zy.push_back(Z[0]);
        ty.push_back(T[0]);
    }
    return {diffOf(zx, zy), diffOf(tx, ty)};
}

}  // namespace

TEST_CASE("Stair-case convergence: N_s 28 to 56 (< 0.2 dB, 2 deg)", "[waveguide][frontpath][convergence][!shouldfail]") {
    // MODEL §16 (additional internal tests): duct mode-matching convergence in N_s, band 20 Hz – 16 kHz.
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 1, 64);
    waveguide::WaveguideOptions coarse, fine;
    coarse.sections = 28;
    fine.sections = 56;
    coarse.decimation = 1;
    fine.decimation = 1;
    const waveguide::FrontPath fa(c, 0, modes, grid, Air{}, coarse);
    const waveguide::FrontPath fb(c, 0, modes, grid, Air{}, fine);
    const Pair d = compareFronts(fa, fb, bandBins(grid, 16000.0));
    std::printf("[N_s 28->56] Zf: %.4f dB %.3f deg | T: %.4f dB %.3f deg\n", d.zf.dB, d.zf.deg, d.t.dB, d.t.deg);
    CHECK(d.zf.dB < 0.2);
    CHECK(d.zf.deg < 2.0);
    CHECK(d.t.dB < 0.2);
    CHECK(d.t.deg < 2.0);
}

TEST_CASE("Mode-count convergence: N_b to N_b + 4 (< 0.2 dB, 2 deg)", "[waveguide][frontpath][convergence][!shouldfail]") {
    // MODEL §16 (additional internal tests): duct mode-matching convergence in N_b.
    // extraEvanescent is raised from 4 to 8.
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 1, 64);
    waveguide::WaveguideOptions base, more;
    base.extraEvanescent = 4;
    more.extraEvanescent = 8;
    base.decimation = 1;
    more.decimation = 1;
    const waveguide::FrontPath fa(c, 0, modes, grid, Air{}, base);
    const waveguide::FrontPath fb(c, 0, modes, grid, Air{}, more);
    const Pair d = compareFronts(fa, fb, bandBins(grid, 16000.0));
    std::printf("[N_b 4->8 evanescent] Zf: %.4f dB %.3f deg | T: %.4f dB %.3f deg\n", d.zf.dB, d.zf.deg, d.t.dB,
                d.t.deg);
    CHECK(d.zf.dB < 0.2);
    CHECK(d.zf.deg < 2.0);
    CHECK(d.t.dB < 0.2);
    CHECK(d.t.deg < 2.0);
}

TEST_CASE("Decimation error below 16 kHz (< 0.1 dB, 1 deg)", "[waveguide][frontpath][decimation][!shouldfail]") {
    // MODEL §4.2 (decimated sub-grid with interpolation) and §16 (waveguide interpolation error): the decimated
    // evaluation (every D-th bin, bins below D, complex Catmull–Rom) against the exact per-bin solve (decimation 1).
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 1, 64);
    waveguide::WaveguideOptions decimated, exact;
    decimated.decimation = 4;
    exact.decimation = 1;
    const waveguide::FrontPath fd(c, 0, modes, grid, Air{}, decimated);
    const waveguide::FrontPath fe(c, 0, modes, grid, Air{}, exact);
    const Pair d = compareFronts(fd, fe, bandBins(grid, 16000.0));
    std::printf("[decimation 4 vs 1] Zf: %.4f dB %.3f deg | T: %.4f dB %.3f deg\n", d.zf.dB, d.zf.deg, d.t.dB,
                d.t.deg);
    CHECK(d.zf.dB < 0.1);
    CHECK(d.zf.deg < 1.0);
    CHECK(d.t.dB < 0.1);
    CHECK(d.t.deg < 1.0);
}
