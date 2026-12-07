// Convergence tables for the report (hidden: run with "[.wgconv]"). Each row gives the worst level (dB) and phase (deg)
// difference of Zf00 and T00 over 20 Hz – 16 kHz against the finest model of the table, on the same 20 Hz anchors.
// Observed order between rows: stair-case N_s doubles per row, p = log2(e_row / e_next_row); for N_b the table gives
// the error ratio per added duct mode.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

struct Transfers {
    std::vector<cplx> zf00, t00;
};

Transfers evaluate(const waveguide::FrontPath& fp, std::size_t bins) {
    Transfers t;
    t.zf00.resize(bins);
    t.t00.resize(bins);
    std::vector<cplx> Zf, T;
    for (std::size_t k = 0; k < bins; ++k) {
        fp.frontLoad(k, Zf);
        fp.apertureTransfer(k, T);
        t.zf00[k] = Zf[0];
        t.t00[k] = T[0];
    }
    return t;
}

}  // namespace

TEST_CASE("Convergence table: stair-case sections N_s (reference 128)", "[.wgconv]") {
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const std::size_t bins = grid.numBins();
    auto runFor = [&](int sections) {
        waveguide::WaveguideOptions opt;
        opt.sections = sections;
        return evaluate(waveguide::FrontPath(c, 0, modes, grid, Air{}, opt), bins);
    };
    const Transfers ref = runFor(128);
    std::printf("[N_s table] 12-inch rear-loaded, M = 3, anchors 20 Hz, 20 Hz to 16 kHz, reference N_s = 128\n");
    std::printf("  N_s   Zf00 dB   deg    T00 dB    deg   order(Zf00)  order(T00)\n");
    double prevZ = 0.0, prevT = 0.0;
    int prevNs = 0;
    for (int ns : {8, 16, 32, 64}) {
        const Transfers t = runFor(ns);
        const wgtest::LevelPhase z = wgtest::levelPhaseWorst(grid, t.zf00, ref.zf00, 20.0, 16000.0);
        const wgtest::LevelPhase tt = wgtest::levelPhaseWorst(grid, t.t00, ref.t00, 20.0, 16000.0);
        const double oZ = prevNs > 0 ? std::log2(prevZ / z.dB) : 0.0;
        const double oT = prevNs > 0 ? std::log2(prevT / tt.dB) : 0.0;
        std::printf("  %3d  %8.4f %6.3f  %8.4f %6.3f   %8.2f    %8.2f\n", ns, z.dB, z.deg, tt.dB, tt.deg,
                    prevNs > 0 ? oZ : 0.0, prevNs > 0 ? oT : 0.0);
        prevZ = z.dB;
        prevT = tt.dB;
        prevNs = ns;
    }
}

TEST_CASE("Convergence table: duct modes N_b (reference extraEvanescent 10)", "[.wgconv]") {
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const std::size_t bins = grid.numBins();
    auto runFor = [&](int extra) {
        waveguide::WaveguideOptions opt;
        opt.extraEvanescent = extra;
        return evaluate(waveguide::FrontPath(c, 0, modes, grid, Air{}, opt), bins);
    };
    const Transfers ref = runFor(10);
    std::printf("[N_b table] N_b = propagating + extraEvanescent (floor 3, cap 24), reference extraEvanescent = 10\n");
    std::printf("  extra   Zf00 dB   deg    T00 dB    deg   ratio(Zf00)  ratio(T00)\n");
    double prevZ = 0.0, prevT = 0.0;
    bool havePrev = false;
    for (int extra : {0, 1, 2, 4, 6, 8}) {
        const Transfers t = runFor(extra);
        const wgtest::LevelPhase z = wgtest::levelPhaseWorst(grid, t.zf00, ref.zf00, 20.0, 16000.0);
        const wgtest::LevelPhase tt = wgtest::levelPhaseWorst(grid, t.t00, ref.t00, 20.0, 16000.0);
        std::printf("  %5d  %8.4f %6.3f  %8.4f %6.3f   %9.3g   %9.3g\n", extra, z.dB, z.deg, tt.dB, tt.deg,
                    havePrev ? z.dB / prevZ : 0.0, havePrev ? tt.dB / prevT : 0.0);
        prevZ = z.dB;
        prevT = tt.dB;
        havePrev = true;
    }
}
