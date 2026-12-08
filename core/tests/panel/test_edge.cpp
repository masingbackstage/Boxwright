// Panel edge paths (MODEL §9.4, §8.4): the four single-edge terms of a front-face source sum to the radiation module's
// frontEdgeDiffraction, bin by bin, in the delay histogram's passband.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/edge.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"

TEST_CASE("panel edge: four front-edge terms sum to frontEdgeDiffraction", "[panel][edge]") {
    const bw::Air air = bw::makeAir(20.0);
    const bw::FrequencyGrid grid;
    const bw::radiation::BoxShape box{0.6, 0.45, 0.3};
    const bw::Vec3 source{0.3, 0.2, 0.0};  // on the front face (z = 0), off-centre
    bw::radiation::FieldPoint fp;
    fp.position = bw::Vec3{0.1, 0.5, 0.8};  // in front of the box
    fp.axis = bw::Vec3{0.0, 0.0, -1.0};
    // Equal-area radius of the baffle, the directivity radius the baffle path uses (MODEL §9.4).
    const double apertureRadius = std::sqrt(box.width * box.height / bw::kPi);

    std::vector<bw::radiation::Wedge> front;
    for (const bw::radiation::Wedge& e : bw::radiation::boxEdges(box))
        if (e.start.z == 0.0 && e.end.z == 0.0) front.push_back(e);
    REQUIRE(front.size() == 4);

    const std::size_t nb = grid.numBins();
    std::vector<bw::cplx> pSum(nb), gSum(nb);
    for (const bw::radiation::Wedge& e : front) {
        std::vector<bw::cplx> p, g;
        bw::panel::singleEdgeDiffraction(e, source, apertureRadius, fp, grid, air, p, g);
        REQUIRE(p.size() == nb);
        for (std::size_t k = 0; k < nb; ++k) {
            pSum[k] += p[k];
            gSum[k] += g[k];
        }
    }
    std::vector<bw::cplx> pRef, gRef;
    bw::radiation::frontEdgeDiffraction(box, source, apertureRadius, fp, grid, air, pRef, gRef);

    // The delay histogram is exact up to its passband, above 0.9 · fs/2 (MODEL §8.1, radiation/histogram.cpp).
    double pScale = 0.0, gScale = 0.0, pErr = 0.0, gErr = 0.0;
    for (std::size_t k = 0; k < nb; ++k) {
        if (grid.frequency(k) > 0.9 * 0.5 * grid.sampleRate) break;
        pScale = std::max(pScale, std::abs(pRef[k]));
        gScale = std::max(gScale, std::abs(gRef[k]));
        pErr = std::max(pErr, std::abs(pSum[k] - pRef[k]));
        gErr = std::max(gErr, std::abs(gSum[k] - gRef[k]));
    }
    INFO("max |sum of edges - frontEdgeDiffraction| / max |frontEdgeDiffraction|: pressure " << pErr / pScale << ", gradient "
                                                                                              << gErr / gScale);
    REQUIRE(pScale > 0.0);
    REQUIRE(gScale > 0.0);
    CHECK(pErr <= 1e-3 * pScale);
    CHECK(gErr <= 1e-3 * gScale);
}
