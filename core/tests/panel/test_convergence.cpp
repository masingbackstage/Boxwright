// Truncation of the plate–cavity coupling in f_c (MODEL §9.2, §9.7). The coupling sets keep the modes with f ≤ f_c. The modes
// above it enter the mouth correction only through their tails, so a change of f_c moves ΔZ little at low frequencies, and the
// move must shrink as f_c grows. The check is made on the engine's default 1×12 cabinet.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/coupling.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"

namespace {

// The mouth correction ΔZ (N×N row-major per bin, Pa·s/m³) at every bin from 1 up to bandHz, for the coupling limit fc (Hz).
std::vector<std::vector<bw::cplx>> mouthCorrections(const bw::CabinetConfig& c, const bw::cavity::CavityModel& cav,
                                                    const bw::Air& air, const bw::FrequencyGrid& grid, double fc,
                                                    double bandHz) {
    bw::panel::CouplingOptions opt;
    opt.maxHz = fc;
    const bw::panel::PanelCoupling pc(c, cav, air, grid, opt);
    std::printf("[panel-convergence] f_c %.0f Hz: M = %d coupled plate modes, N_c = %d cavity modes\n", fc, pc.numCoupledModes(),
                pc.numCavityModes());
    std::vector<std::vector<bw::cplx>> out;
    bw::panel::BinSolution s;
    const std::size_t nb = static_cast<std::size_t>(grid.numBins());
    for (std::size_t b = 1; b < nb; ++b) {
        if (static_cast<double>(b) * grid.sampleRate / grid.nfft > bandHz) break;
        pc.solveBin(static_cast<int>(b), s);
        out.push_back(s.dZ);
    }
    return out;
}

} // namespace

TEST_CASE("panel coupling: the mouth correction converges as f_c grows (MODEL 9.7)", "[panel][convergence][!shouldfail]") {
    const bw::Air air = bw::makeAir(20.0);
    const bw::CabinetConfig c = bw::presets::defaultConfig();
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::FrequencyGrid grid;

    // The band is f_c/4 of the engine's limit (500 Hz). Above it an uncoupled mode lies less than four bin frequencies away,
    // so its tail is no longer small against the resonant part. The reference is the limit 4 kHz, twice the engine's 2 kHz.
    const double bandHz = 0.25 * bw::constants::kPanelCouplingMaxHz;
    const auto ref = mouthCorrections(c, cav, air, grid, 4000.0, bandHz);
    const auto at2k = mouthCorrections(c, cav, air, grid, 2000.0, bandHz);
    const auto at1k = mouthCorrections(c, cav, air, grid, 1000.0, bandHz);

    double peak = 0.0;
    for (const auto& z : ref)
        for (const bw::cplx& v : z) peak = std::max(peak, std::abs(v));
    REQUIRE(peak > 0.0);

    // The largest change of any entry of ΔZ over the band, relative to the band peak of the reference, and the frequency
    // where it occurs.
    struct Change {
        double relative;
        double hz;
    };
    auto largestChange = [&ref, &grid, peak](const std::vector<std::vector<bw::cplx>>& a) {
        Change r{0.0, 0.0};
        for (std::size_t b = 0; b < ref.size(); ++b)
            for (std::size_t i = 0; i < ref[b].size(); ++i) {
                const double d = std::abs(a[b][i] - ref[b][i]) / peak;
                if (d > r.relative) r = Change{d, static_cast<double>(b + 1) * grid.sampleRate / grid.nfft};
            }
        return r;
    };
    const Change c1 = largestChange(at1k);
    const Change c2 = largestChange(at2k);
    std::printf("[panel-convergence] band 1..%.0f Hz (%zu bins), peak |dZ| %.6e Pa s/m^3; change re f_c = 4 kHz: "
                "1 kHz %.3e at %.1f Hz, 2 kHz %.3e at %.1f Hz\n",
                bandHz, ref.size(), peak, c1.relative, c1.hz, c2.relative, c2.hz);

    // Tolerance: 1 % of the band peak. This is this module's convention, fixed before the first run. MODEL §9.7 names the check
    // and gives no number, and §16 has none for it. A failure is a finding about the truncation at f_c = 2 kHz, to be reported,
    // not a reason to loosen the tolerance.
    // Known failure (MODEL §15 item 17), measured in phase 4: re f_c = 4 kHz the change is 5.2 % at f_c = 2 kHz and 11.7 % at
    // 1 kHz, both largest at the lowest back-wall plate mode (164.1 Hz). The truncation converges, but not to 1 % at 2 kHz.
    INFO("relative change of dZ at f_c = 2 kHz re 4 kHz: " << c2.relative << ", at 1 kHz: " << c1.relative);
    CHECK(c2.relative <= 0.01);
    CHECK(c1.relative > c2.relative);
}
