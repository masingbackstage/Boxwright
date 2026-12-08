// Recovery: a noise-free synthetic curve from a non-generic set of the free parameters (cone E, cone η, flare κ_p,
// k_su/(k_sp + k_su)) is fitted from the generic preset. Magnitude-only data are non-unique (MODEL §15 item 9), so the
// criterion is the smoothed residual over the band, not the recovery of the parameters. The parameters are printed.
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <cstdio>
#include <limits>

#include "boxwright/fit/fit.hpp"

#include "fit_support.hpp"

using namespace bw;

namespace {

double truthValue(const SpeakerPreset& t, fit::Param p) {
    switch (p) {
    case fit::Param::ConeYoungsModulus: return t.cone.youngsModulus;
    case fit::Param::ConeLossFactor: return t.cone.lossFactor;
    case fit::Param::Flare: return t.geometry.flare;
    case fit::Param::SurroundStiffnessFraction: return t.surroundStiffnessFraction;
    default: return std::numeric_limits<double>::quiet_NaN();
    }
}

} // namespace

TEST_CASE("fit recovers a synthetic non-generic curve to 0.5 dB smoothed RMS", "[fit][recovery]") {
    const SpeakerPreset start = fit::readSpeakerJson(fit::test::genericPresetPath());
    SpeakerPreset truth = start;
    truth.cone.youngsModulus = 3.0e9;
    truth.cone.lossFactor = 0.07;
    truth.geometry.flare = 0.2;
    truth.surroundStiffnessFraction = 0.5;

    const fit::Condition c = fit::test::infiniteCondition();
    fit::FitOptions o = fit::test::reducedOptions();  // reduced configuration, see fit_support.hpp
    o.free = {fit::Param::ConeYoungsModulus, fit::Param::ConeLossFactor, fit::Param::Flare,
              fit::Param::SurroundStiffnessFraction};
    const fit::Measurement meas = fit::test::syntheticCurve(truth, c, o);

    const fit::FitResult r = fit::fitBreakup(start, meas, c, o);
    std::printf("\nrecovery: smoothed RMS %.4f dB over %zu points, %d evaluations, winning start %d, %d iterations, "
                "converged %s\n",
                r.rmsDb, r.pointsFitted, r.evaluations, r.winningStart, r.iterations, r.converged ? "yes" : "no");
    std::printf("  %-26s %-14s %-14s %-14s unit\n", "parameter", "truth", "input", "fitted");
    for (std::size_t i = 0; i < r.params.size(); ++i) {
        std::printf("  %-26s %-14.6g %-14.6g %-14.6g %s\n", fit::paramName(r.params[i]),
                    truthValue(truth, r.params[i]), r.startValues[i], r.values[i], fit::paramUnit(r.params[i]));
    }
    CHECK(r.rmsDb < 0.5);
}
