#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

TEST_CASE("Front load is reciprocal (Zf symmetric to 1e-6)", "[waveguide][frontpath][reciprocity]") {
    // MODEL §4.2 / §16 reciprocity: Zf(n,n') = Zf(n',n) for the structural-mode load.
    const CabinetConfig c = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
    const FrequencyGrid grid = wgtest::makeGrid(2048);
    const structure::StructuralModes modes = wgtest::syntheticModes(c, 3, 64);
    const waveguide::FrontPath fp(c, 0, modes, grid, Air{});
    const std::size_t M = 3;
    std::vector<cplx> Z;
    for (std::size_t k : {4, 40, 100, 300}) {
        fp.frontLoad(k, Z);
        double scale = 0.0, asym = 0.0;
        for (std::size_t p = 0; p < M; ++p) {
            for (std::size_t q = 0; q < M; ++q) {
                scale = std::max(scale, std::abs(Z[p * M + q]));
                asym = std::max(asym, std::abs(Z[p * M + q] - Z[q * M + p]));
            }
        }
        CHECK(asym <= 1e-6 * scale);
    }
}
