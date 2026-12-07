// MODEL §16 validation test 5 (free air): the driver alone, unflanged, no box. |Z_in| has its maximum at
// f_s (±1 %) with peak value R_e(1 + Q_ms/Q_es) (±3 %). Run for the three generic presets.
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/driver/driver.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "driver_test_presets.hpp"

using namespace bw;
using namespace bw::driver;

namespace {

struct Peak {
    double frequency;  // Hz
    double magnitude;  // Ω
};

// Free-air acoustic load on the piston, referred to volume velocity (MODEL §2.1): the air mass on both sides,
// the mass the datasheet M_ms includes. Z_a = jω·2·M_air,free/S_d², so S_d²·Z_a = jω·2·M_air,free.
cplx freeAirLoad(const SpeakerPreset& sp, const DerivedTS& ts, double omega) {
    return cplx{0.0, omega * 2.0 * ts.airLoadFreePerSide / (sp.Sd * sp.Sd)};
}

double inputMagnitude(const SpeakerPreset& sp, const DerivedTS& ts, double frequency) {
    const double omega = kTwoPi * frequency;
    return std::abs(rigidInputImpedance(sp, ts, omega, freeAirLoad(sp, ts, omega)));
}

// Golden-section search for the maximum of a unimodal function on [lo, hi].
template <class F>
double goldenSectionMaximum(F f, double lo, double hi, int iterations) {
    const double invPhi = (std::sqrt(5.0) - 1.0) / 2.0;
    double c = hi - invPhi * (hi - lo);
    double d = lo + invPhi * (hi - lo);
    double fc = f(c);
    double fd = f(d);
    for (int i = 0; i < iterations; ++i) {
        if (fc > fd) {  // maximum lies in [lo, d]
            hi = d;
            d = c;
            fd = fc;
            c = hi - invPhi * (hi - lo);
            fc = f(c);
        } else {        // maximum lies in [c, hi]
            lo = c;
            c = d;
            fc = fd;
            d = lo + invPhi * (hi - lo);
            fd = f(d);
        }
    }
    return 0.5 * (lo + hi);
}

// Dense log grid over 20–500 Hz (4001 points, well above the required 2000), then golden-section refinement
// inside the bracket around the best grid point.
Peak findFreeAirPeak(const SpeakerPreset& sp, const DerivedTS& ts) {
    constexpr int kPoints = 4001;
    constexpr double kLow = 20.0;
    constexpr double kHigh = 500.0;
    std::vector<double> frequency(static_cast<std::size_t>(kPoints));
    std::vector<double> magnitude(static_cast<std::size_t>(kPoints));
    std::size_t best = 0;
    for (int i = 0; i < kPoints; ++i) {
        const std::size_t k = static_cast<std::size_t>(i);
        frequency[k] = kLow * std::pow(kHigh / kLow, static_cast<double>(i) / (kPoints - 1));
        magnitude[k] = inputMagnitude(sp, ts, frequency[k]);
        if (magnitude[k] > magnitude[best]) best = k;
    }
    REQUIRE(best > 0);
    REQUIRE(best + 1 < static_cast<std::size_t>(kPoints));
    const double fPeak = goldenSectionMaximum(
        [&](double f) { return inputMagnitude(sp, ts, f); },
        frequency[best - 1], frequency[best + 1], 200);
    return {fPeak, inputMagnitude(sp, ts, fPeak)};
}

void requireFreeAirPeak(const SpeakerPreset& sp, const char* id, double targetFs) {
    const Air air = makeAir(20.0);
    const DerivedTS ts = deriveTS(sp, air);
    // Sanity on the preset construction: f_s matches the target within the task's 0.5 % (exact for the
    // generic-12-alnico and -highpower presets, whose Cms is built from f_s; 80.005 Hz for the ceramic defaults).
    REQUIRE(std::abs(ts.fs / targetFs - 1.0) <= 0.005);

    const Peak peak = findFreeAirPeak(sp, ts);
    const double expectedMagnitude = sp.Re * (1.0 + ts.Qms / ts.Qes);
    INFO(id << ": f_peak = " << peak.frequency << " Hz (f_s = " << ts.fs << " Hz, deviation "
             << 100.0 * (peak.frequency / ts.fs - 1.0) << " %); |Z|peak = " << peak.magnitude
             << " Ω vs R_e(1+Qms/Qes) = " << expectedMagnitude << " Ω (deviation "
             << 100.0 * (peak.magnitude / expectedMagnitude - 1.0) << " %)");
    REQUIRE(std::abs(peak.frequency / ts.fs - 1.0) <= 0.01);
    REQUIRE(std::abs(peak.magnitude / expectedMagnitude - 1.0) <= 0.03);
}

} // namespace

TEST_CASE("Validation test 5 (free air): generic-12-ceramic", "[driver][validation][test5]") {
    requireFreeAirPeak(SpeakerPreset{}, "generic-12-ceramic", 80.0);
}

TEST_CASE("Validation test 5 (free air): generic-12-alnico", "[driver][validation][test5]") {
    requireFreeAirPeak(bwtest::driver::alnicoPreset(), "generic-12-alnico", 95.0);
}

TEST_CASE("Validation test 5 (free air): generic-12-highpower", "[driver][validation][test5]") {
    requireFreeAirPeak(bwtest::driver::highpowerPreset(), "generic-12-highpower", 70.0);
}
