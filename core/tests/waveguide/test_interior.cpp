// Interior microphone operator (MODEL §4.2 item 3): one exact solve per anchor with the state reused for all points, the
// operator interpolated to the bins with the anchor kernel. Reference: exact per-bin interiorField sums with the anchor
// spacing equal to the bin spacing (nfft 2048, 23.4 Hz). Outside points contribute zero and are reported by index.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

// Five points inside the 12-inch rear duct (aperture at z = 18 mm, cutout radius 120 mm) and one outside (index 5).
const std::vector<Vec3> kPoints = {Vec3{0.0, 0.0, 0.010},  Vec3{0.03, 0.0, 0.012}, Vec3{0.06, 0.04, 0.008},
                                   Vec3{0.09, 0.0, 0.015}, Vec3{0.02, 0.05, 0.003}, Vec3{0.30, 0.0, 0.010}};
const std::vector<double> kWeights = {0.5, 0.25, 0.5, 1.0, 0.75, 1.0};
const Vec3 kAxis{0.0, 0.0, 1.0};
constexpr double kAlpha = 0.5;  // pressure / gradient mix of the operator

}  // namespace

TEST_CASE("Interior microphone operator vs per-bin interiorField (0.1 dB, 1 deg)", "[waveguide][interior]") {
    // MODEL §4.2 item 3: the operator at the bins against the exact per-bin reference; entries below 1 % of the largest
    // one in their bin are skipped (their phase is not meaningful).
    const Air air{};
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    waveguide::WaveguideOptions exact;
    exact.anchorSpacingHz = grid.sampleRate / grid.nfft;
    const waveguide::FrontPath fpExact(c, 0, modes, grid, air, exact);
    const waveguide::FrontPath fp(c, 0, modes, grid, air);
    const std::size_t M = static_cast<std::size_t>(fp.numStructuralModes());

    std::vector<cplx> op;
    const std::vector<std::size_t> outside = fp.interiorMicOperator(kPoints, kWeights, kAxis, kAlpha, op);
    CHECK(outside == std::vector<std::size_t>{5});
    CHECK(op.size() == grid.numBins() * M);
    bool bin0Zero = true;
    for (std::size_t n = 0; n < M; ++n) bin0Zero = bin0Zero && op[n] == cplx{};
    CHECK(bin0Zero);

    const std::size_t bins[] = {10, 40, 100, 300, 600, 800};
    double worstDb = 0.0, worstDeg = 0.0;
    std::size_t entries = 0;
    for (std::size_t k : bins) {
        std::vector<cplx> expect(M, cplx{});
        std::vector<cplx> pr, gr;
        for (std::size_t q = 0; q < kPoints.size(); ++q) {
            if (!fpExact.interiorField(k, kPoints[q], kAxis, pr, gr)) continue;  // outside: contributes zero
            for (std::size_t n = 0; n < M; ++n) {
                expect[n] += kWeights[q] * (kAlpha * pr[n] + (1.0 - kAlpha) * gr[n]);
            }
        }
        double maxAbs = 0.0;
        for (const cplx& v : expect) maxAbs = std::max(maxAbs, std::abs(v));
        for (std::size_t n = 0; n < M; ++n) {
            if (std::abs(expect[n]) < 0.01 * maxAbs) continue;
            const cplx got = op[k * M + n];
            worstDb = std::max(worstDb, std::fabs(20.0 * std::log10(std::abs(got) / std::abs(expect[n]))));
            worstDeg = std::max(worstDeg, std::fabs(std::arg(got / expect[n])) * 180.0 / kPi);
            ++entries;
        }
    }
    std::printf("[interior op, %zu entries at 6 bins] worst %.4f dB, %.4f deg\n", entries, worstDb, worstDeg);
    CHECK(entries > 0);
    CHECK(worstDb < 0.1);
    CHECK(worstDeg < 1.0);
}
