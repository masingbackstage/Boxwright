// Delay-histogram tests (MODEL §8.1): fractional-delay accuracy on the grid, equivalence of the shared-stencil
// path with per-histogram adds, and the length guard.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace {

// Largest grid bin whose frequency is at most `fraction` of the grid Nyquist frequency fs/2.
std::size_t binLimit(const bw::FrequencyGrid& grid, double fraction) {
    return static_cast<std::size_t>(fraction * grid.nfft / 2.0);
}

} // namespace

TEST_CASE("Single fractional delays are reproduced to 1e-3 up to 0.9 of the grid Nyquist",
          "[radiation][histogram]") {
    const bw::FrequencyGrid grid{48000.0, 8192};
    const double internalSample = 1.0 / (2.0 * grid.sampleRate);  // r = 2·fs
    const double tMin = 0.001;
    const double tMax = 0.003;
    // Fractions of an internal sample cover every kernel phase, including the ±½ extremes.
    for (double frac : {0.0, 0.1, -0.25, 0.37, 0.5, -0.5, 0.49}) {
        const double tau = 0.002 + frac * internalSample;
        bw::radiation::DelayHistogram h(grid, tMin, tMax);
        h.add(tau, 1.0);
        std::vector<bw::cplx> S;
        h.spectrum(S);
        REQUIRE(S.size() == grid.numBins());
        double worst = 0.0;
        for (std::size_t k = 0; k <= binLimit(grid, 0.9); ++k) {
            const bw::cplx exact = std::polar(1.0, -grid.omega(k) * tau);
            worst = std::max(worst, std::abs(S[k] - exact));
        }
        INFO("fractional offset (internal samples) = " << frac << ", worst |S - exact| = " << worst);
        CHECK(worst < 1e-3);
    }
}

TEST_CASE("Shared-stencil addToSet matches separate add calls", "[radiation][histogram]") {
    const bw::FrequencyGrid grid{48000.0, 4096};
    const std::vector<double> weights{1.0, -0.5, 2.0};
    std::vector<bw::radiation::DelayHistogram> set;
    std::vector<bw::radiation::DelayHistogram> single;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        set.emplace_back(grid, 0.0005, 0.0045);
        single.emplace_back(grid, 0.0005, 0.0045);
    }
    const double delays[] = {0.0005, 0.00123456, 0.0031 + 0.3 / 96000.0, 0.0045};
    for (double tau : delays) {
        bw::radiation::DelayHistogram::addToSet(set, tau, weights);
        for (std::size_t i = 0; i < weights.size(); ++i) single[i].add(tau, weights[i]);
    }
    for (std::size_t i = 0; i < weights.size(); ++i) {
        std::vector<bw::cplx> a, b;
        set[i].spectrum(a);
        single[i].spectrum(b);
        double worst = 0.0;
        for (std::size_t k = 0; k < a.size(); ++k) worst = std::max(worst, std::abs(a[k] - b[k]));
        CHECK(worst < 1e-12);
    }
}

TEST_CASE("Histogram sums distinct delays with their weights", "[radiation][histogram]") {
    const bw::FrequencyGrid grid{48000.0, 8192};
    bw::radiation::DelayHistogram h(grid, 0.0, 0.01);
    h.add(0.0031, 0.75);
    h.add(0.0077 + 0.2 / 96000.0, -1.25);
    std::vector<bw::cplx> S;
    h.spectrum(S);
    double worst = 0.0;
    for (std::size_t k = 0; k <= binLimit(grid, 0.9); ++k) {
        const bw::cplx exact = 0.75 * std::polar(1.0, -grid.omega(k) * 0.0031) -
                               1.25 * std::polar(1.0, -grid.omega(k) * (0.0077 + 0.2 / 96000.0));
        worst = std::max(worst, std::abs(S[k] - exact));
    }
    CHECK(worst < 1e-3);
}

TEST_CASE("Histogram rejects delay spans that do not fit the internal FFT", "[radiation][histogram]") {
    const bw::FrequencyGrid small{48000.0, 64};  // internal FFT length 2·nfft = 128 samples
    CHECK_THROWS_AS(bw::radiation::DelayHistogram(small, 0.0, 0.01), std::length_error);
    CHECK_NOTHROW(bw::radiation::DelayHistogram(small, 0.0, 0.0001));
}

TEST_CASE("Histogram refuses impulses outside its declared delay range", "[radiation][histogram]") {
    const bw::FrequencyGrid grid{48000.0, 8192};
    bw::radiation::DelayHistogram h(grid, 0.001, 0.002);
    CHECK_THROWS_AS(h.add(0.0, 1.0), std::out_of_range);
    CHECK_THROWS_AS(h.add(0.05, 1.0), std::out_of_range);
}
