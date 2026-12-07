// radiateApertureToMic (additive fast path): must equal Σ_q w_q [α p_q + (1−α) g_q] from per-point
// radiateAperture calls, since the delay histogram is linear in its weights (MODEL §8.1, §8.2, §10).
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"

using namespace bw;
using namespace bw::radiation;

TEST_CASE("radiateApertureToMic equals per-point radiateAperture combined with the pattern", "[radiation]") {
    const Air air = makeAir(20.0);
    const FrequencyGrid grid{48000.0, 8192};
    PlanarAperture ap;
    ap.centre = {0.25, 0.23, -0.004};
    ap.radius = 0.135;
    ap.profiles.push_back([](double) { return 1.0; });
    ap.profiles.push_back([&ap](double r) { return 1.0 - 2.0 * (r / ap.radius) * (r / ap.radius); });
    // Seven points of a tilted 9 mm diaphragm 2 cm in front, off-centre, with non-uniform weights.
    const Vec3 axis = Vec3{-0.3, 0.1, -1.0}.normalized();
    std::vector<FieldPoint> pts;
    std::vector<double> w;
    for (int q = 0; q < 7; ++q) {
        const double ang = q * 0.9;
        const double rr = q == 0 ? 0.0 : 0.0073;
        pts.push_back({{0.29 + rr * std::cos(ang), 0.24 + rr * std::sin(ang), 0.02 + 0.001 * q}, axis});
        w.push_back(q == 0 ? 0.25 : 0.125);
    }
    for (const double alpha : {1.0, 0.5, 0.0}) {
        std::vector<std::vector<cplx>> ref(2, std::vector<cplx>(grid.numBins()));
        for (std::size_t q = 0; q < pts.size(); ++q) {
            const auto s = radiateAperture(ap, pts[q], grid, air);
            for (std::size_t m = 0; m < 2; ++m)
                for (std::size_t k = 0; k < grid.numBins(); ++k)
                    ref[m][k] += w[q] * (alpha * s.pressure[m][k] + (1.0 - alpha) * s.gradient[m][k]);
        }
        const auto fast = radiateApertureToMic(ap, pts, w, alpha, grid, air);
        double peak = 0.0, err = 0.0;
        for (std::size_t m = 0; m < 2; ++m)
            for (std::size_t k = 0; k < grid.numBins(); ++k) {
                peak = std::max(peak, std::abs(ref[m][k]));
                err = std::max(err, std::abs(fast.output[m][k] - ref[m][k]));
            }
        std::printf("[radiation mic] alpha %.1f: max |fast - reference| / peak = %.3e\n", alpha, err / peak);
        // Different histogram spans change only the FFT zero-padding of the same impulses: rounding-level agreement.
        REQUIRE(err <= 1e-9 * peak);
    }
    const auto t0 = std::chrono::steady_clock::now();
    (void)radiateApertureToMic(ap, pts, w, 0.5, grid, air);
    const auto t1 = std::chrono::steady_clock::now();
    std::printf("[radiation mic] 7 points, 2 profiles: %.2f ms\n",
                std::chrono::duration<double, std::milli>(t1 - t0).count());
}
