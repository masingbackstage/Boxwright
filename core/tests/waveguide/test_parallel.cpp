// Executor independence of the front path (WaveguideOptions::parallelFor, MODEL §4.2 anchors). The anchor solves are
// independent and each writes only its own slot, so a 4-thread executor must reproduce the serial construction bit for
// bit. The hidden [.][perf] case times the default cabinet with the serial and the 4-worker executor.
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <cstdio>
#include <functional>
#include <thread>
#include <vector>

#include "boxwright/config/presets.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

// Four std::thread workers: worker w runs the anchors i ≡ w (mod 4). All threads are joined before returning.
void fourWorkers(int count, const std::function<void(int)>& body) {
    std::vector<std::thread> workers;
    workers.reserve(4);
    for (int w = 0; w < 4; ++w) {
        workers.emplace_back([count, w, &body] {
            for (int i = w; i < count; i += 4) body(i);
        });
    }
    for (std::thread& t : workers) t.join();
}

double msSince(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

structure::StructuralModes defaultModes(const CabinetConfig& cfg, const Air& air) {
    const driver::DerivedTS ts = driver::deriveTS(cfg.speaker, air);
    structure::StructureOptions so;
    so.fMax = 24000.0;
    so.rigidOnly = !cfg.model.enableBreakup || cfg.speaker.breakupModel == BreakupModelKind::RigidOnly;
    return structure::computeModes(cfg.speaker, ts.Mmd, so);
}

}  // namespace

TEST_CASE("parallel anchors: 4-thread executor reproduces the serial front path bit for bit", "[waveguide][parallel]") {
    const CabinetConfig cab = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const Air air{};
    const structure::StructuralModes modes = wgtest::syntheticModes(cab, 3, 64);
    const FrequencyGrid grid = wgtest::makeGrid(8192);

    waveguide::WaveguideOptions serialOpt;
    waveguide::WaveguideOptions threadedOpt;
    threadedOpt.parallelFor = fourWorkers;
    const waveguide::FrontPath serial(cab, 0, modes, grid, air, serialOpt);
    const waveguide::FrontPath threaded(cab, 0, modes, grid, air, threadedOpt);

    std::size_t mismatches = 0;
    std::vector<cplx> Zs, Zt, Ts, Tt;
    for (std::size_t k = 0; k < grid.numBins(); ++k) {
        serial.frontLoad(k, Zs);
        threaded.frontLoad(k, Zt);
        serial.apertureTransfer(k, Ts);
        threaded.apertureTransfer(k, Tt);
        for (std::size_t i = 0; i < Zs.size(); ++i) mismatches += (Zs[i] != Zt[i]) ? 1 : 0;
        for (std::size_t i = 0; i < Ts.size(); ++i) mismatches += (Ts[i] != Tt[i]) ? 1 : 0;
    }
    CHECK(mismatches == 0);

    // Interior operator at a point inside the waveguide (5 mm from the flattened cap), both executors.
    Vec3 p{};
    p.z = serial.geometry().sectionZ0.front() + 0.002;
    Vec3 axis{};
    axis.z = 1.0;
    std::vector<cplx> opS, opT;
    serial.interiorMicOperator({p}, {1.0}, axis, 0.5, opS);
    threaded.interiorMicOperator({p}, {1.0}, axis, 0.5, opT);
    std::size_t interiorMismatches = 0;
    for (std::size_t i = 0; i < opS.size(); ++i) interiorMismatches += (opS[i] != opT[i]) ? 1 : 0;
    CHECK(opS.size() == opT.size());
    CHECK(interiorMismatches == 0);
}

// Timing only (hidden): default cabinet, full band, serial vs four workers. Not a pass/fail target.
TEST_CASE("perf: default cabinet front path construction, serial and 4 workers", "[.][perf][waveguide]") {
    const CabinetConfig cfg = presets::defaultConfig();
    const Air air{};
    const structure::StructuralModes modes = defaultModes(cfg, air);

    const waveguide::WaveguideOptions serialOpt;
    const auto t0 = std::chrono::steady_clock::now();
    const waveguide::FrontPath serial(cfg, 0, modes, 48000.0, 24000.0, air, serialOpt);
    const double serialMs = msSince(t0);

    waveguide::WaveguideOptions threadedOpt;
    threadedOpt.parallelFor = fourWorkers;
    const auto t1 = std::chrono::steady_clock::now();
    const waveguide::FrontPath threaded(cfg, 0, modes, 48000.0, 24000.0, air, threadedOpt);
    const double threadedMs = msSince(t1);

    std::printf("[perf] construction M=%d: serial %.1f ms | 4 workers %.1f ms | hardware threads %u | N_ap %d/%d\n",
                static_cast<int>(modes.omega.size()), serialMs, threadedMs, std::thread::hardware_concurrency(),
                serial.numApertureModes(), threaded.numApertureModes());
}
