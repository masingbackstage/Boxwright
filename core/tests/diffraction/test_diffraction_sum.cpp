// Summed edge-diffraction terms (MODEL §8.4, §8.5). A sum over field points must equal the weighted sum of the single-point
// spectra; one sum must serve every grid of its sample rate; front and rear terms must not share a sum.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/diffraction.hpp"

using namespace bw;
using namespace bw::radiation;

namespace {

struct WeightedPoint {
    FieldPoint fp;
    double weight;
};

// Five field points on a capsule-sized disc (4 mm, the order of the capsule radius, MODEL §10) 1 m in front of the box, with
// unequal weights so that a sum which ignored a weight would fail.
std::vector<WeightedPoint> capsuleLikePoints() {
    const double r = 0.004;
    const double xs[5] = {0.0, r, -r, 0.0, 0.0};
    const double ys[5] = {0.0, 0.0, 0.0, r, -r};
    const double ws[5] = {0.2, 0.25, 0.15, 0.2, 0.2};
    std::vector<WeightedPoint> out;
    for (std::size_t i = 0; i < 5; ++i)
        out.push_back({FieldPoint{Vec3{0.25 + xs[i], 0.25 + ys[i], 1.0}, Vec3{0.0, 0.0, 1.0}}, ws[i]});
    return out;
}

double maxAbs(const std::vector<cplx>& v) {
    double m = 0.0;
    for (const cplx& z : v) m = std::max(m, std::abs(z));
    return m;
}

double maxDiff(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    double m = 0.0;
    for (std::size_t k = 0; k < a.size(); ++k) m = std::max(m, std::abs(a[k] - b[k]));
    return m;
}

} // namespace

TEST_CASE("edge sum: front terms over field points equal the weighted single-point spectra", "[diffraction][sum]") {
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 source{0.25, 0.25, 0.0};
    const double apertureRadius = 0.05;
    const Air air;
    const FrequencyGrid grid{48000.0, 8192};
    const auto points = capsuleLikePoints();

    EdgeDiffractionSum sum(grid.sampleRate, air);
    std::vector<cplx> refP(grid.numBins(), cplx{}), refG(grid.numBins(), cplx{});
    for (const WeightedPoint& q : points) {
        sum.addFrontBox(box, source, q.fp, q.weight);
        std::vector<cplx> p, g;
        frontEdgeDiffraction(box, source, apertureRadius, q.fp, grid, air, p, g);
        for (std::size_t k = 0; k < refP.size(); ++k) {
            refP[k] += q.weight * p[k];
            refG[k] += q.weight * g[k];
        }
    }
    std::vector<cplx> P, G;
    sum.spectra(grid, apertureRadius, P, G);
    REQUIRE(P.size() == refP.size());
    REQUIRE(G.size() == refG.size());
    REQUIRE(maxAbs(refP) > 0.0);
    CHECK(maxDiff(P, refP) <= 1e-12 * maxAbs(refP));
    CHECK(maxDiff(G, refG) <= 1e-12 * maxAbs(refG));
}

TEST_CASE("edge sum: rear terms over field points equal the weighted single-point spectra", "[diffraction][sum]") {
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 patch{0.25, 0.2, -0.3};  // on the back face (z = −D)
    const Air air;
    const FrequencyGrid grid{48000.0, 8192};
    const auto points = capsuleLikePoints();

    EdgeDiffractionSum sum(grid.sampleRate, air);
    std::vector<cplx> refP(grid.numBins(), cplx{}), refG(grid.numBins(), cplx{});
    for (const WeightedPoint& q : points) {
        sum.addRear(box, patch, q.fp, q.weight);
        std::vector<cplx> p, g;
        rearToFrontDiffraction(box, patch, q.fp, grid, air, p, g);
        for (std::size_t k = 0; k < refP.size(); ++k) {
            refP[k] += q.weight * p[k];
            refG[k] += q.weight * g[k];
        }
    }
    std::vector<cplx> P, G;
    sum.spectra(grid, 0.0, P, G);
    REQUIRE(maxAbs(refP) > 0.0);
    CHECK(maxDiff(P, refP) <= 1e-12 * maxAbs(refP));
    CHECK(maxDiff(G, refG) <= 1e-12 * maxAbs(refG));
}

TEST_CASE("edge sum: one sum serves every grid of its sample rate", "[diffraction][sum]") {
    const BoxShape box{0.5, 0.5, 0.3};
    const Vec3 source{0.25, 0.25, 0.0};
    const double apertureRadius = 0.05;
    const Air air;
    const auto points = capsuleLikePoints();

    EdgeDiffractionSum sum(48000.0, air);
    for (const WeightedPoint& q : points) sum.addFrontBox(box, source, q.fp, q.weight);

    for (const int nfft : {8192, 16384, 32768}) {
        const FrequencyGrid grid{48000.0, nfft};
        std::vector<cplx> refP(grid.numBins(), cplx{}), refG(grid.numBins(), cplx{});
        for (const WeightedPoint& q : points) {
            std::vector<cplx> p, g;
            frontEdgeDiffraction(box, source, apertureRadius, q.fp, grid, air, p, g);
            for (std::size_t k = 0; k < refP.size(); ++k) {
                refP[k] += q.weight * p[k];
                refG[k] += q.weight * g[k];
            }
        }
        std::vector<cplx> P, G;
        sum.spectra(grid, apertureRadius, P, G);
        REQUIRE(maxAbs(refP) > 0.0);
        CHECK(maxDiff(P, refP) <= 1e-12 * maxAbs(refP));
        CHECK(maxDiff(G, refG) <= 1e-12 * maxAbs(refG));
    }
}

TEST_CASE("edge sum: a grid of another sample rate, or a non-positive sample rate, is refused", "[diffraction][sum]") {
    const BoxShape box{0.5, 0.5, 0.3};
    const Air air;
    EdgeDiffractionSum sum(48000.0, air);
    sum.addFrontBox(box, Vec3{0.25, 0.25, 0.0}, FieldPoint{Vec3{0.25, 0.25, 1.0}, Vec3{0.0, 0.0, 1.0}}, 1.0);
    std::vector<cplx> P, G;
    REQUIRE_THROWS_AS(sum.spectra(FrequencyGrid{44100.0, 8192}, 0.0, P, G), std::invalid_argument);
    REQUIRE_THROWS_AS(static_cast<void>(EdgeDiffractionSum(0.0, air)), std::invalid_argument);
}

TEST_CASE("edge sum: front and rear terms cannot share a sum", "[diffraction][sum]") {
    const BoxShape box{0.5, 0.5, 0.3};
    const Air air;
    const FieldPoint fp{Vec3{0.25, 0.25, 1.0}, Vec3{0.0, 0.0, 1.0}};
    const Vec3 frontSource{0.25, 0.25, 0.0};
    const Vec3 rearSource{0.25, 0.25, -0.3};

    EdgeDiffractionSum front(48000.0, air);
    front.addFrontBox(box, frontSource, fp, 1.0);
    REQUIRE_THROWS_AS(front.addRear(box, rearSource, fp, 1.0), std::logic_error);

    EdgeDiffractionSum rear(48000.0, air);
    rear.addRear(box, rearSource, fp, 1.0);
    REQUIRE_THROWS_AS(rear.addFrontBox(box, frontSource, fp, 1.0), std::logic_error);
}
