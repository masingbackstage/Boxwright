// Robustness of the fit's inputs: unsorted, duplicate, out-of-band and malformed measurements, and bad presets and
// settings. Every rejected input must throw with a message, never produce a silent fit.
#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "boxwright/fit/fit.hpp"

#include "fit_support.hpp"

using namespace bw;

namespace {

std::string tempFile(const std::string& name) {
    return (std::filesystem::temp_directory_path() / ("bw_fit_robustness_" + name)).string();
}

void writeText(const std::string& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    out << text;
}

const double kNaN = std::numeric_limits<double>::quiet_NaN();

} // namespace

TEST_CASE("cleanMeasurement sorts and merges duplicate frequencies by their mean level", "[fit][robustness]") {
    const std::vector<std::vector<double>> rows = {{400.0, 90.0}, {200.0, 88.0}, {1000.0, 85.0}, {200.0, 92.0},
                                                   {300.0, 89.0}};
    const fit::Measurement m = fit::cleanMeasurement(rows, "unit");
    const std::vector<double> wantF = {200.0, 300.0, 400.0, 1000.0};
    const std::vector<double> wantL = {90.0, 89.0, 90.0, 85.0};  // 200 Hz: mean of 88 and 92
    CHECK(m.frequency == wantF);
    CHECK(m.levelDb == wantL);
    CHECK(m.duplicatesMerged == 1);
}

TEST_CASE("cleanMeasurement rejects invalid rows with an error", "[fit][robustness]") {
    CHECK_THROWS_AS(fit::cleanMeasurement({{0.0, 80.0}, {100.0, 80.0}}, "unit"), std::runtime_error);
    CHECK_THROWS_AS(fit::cleanMeasurement({{100.0, kNaN}, {200.0, 80.0}}, "unit"), std::runtime_error);
    CHECK_THROWS_AS(fit::cleanMeasurement({{100.0, 80.0, 1.0}, {200.0, 80.0}}, "unit"), std::runtime_error);
    CHECK_THROWS_AS(fit::cleanMeasurement({{100.0, 80.0}}, "unit"), std::runtime_error);  // one frequency only
    CHECK_THROWS_AS(fit::cleanMeasurement({}, "unit"), std::runtime_error);
}

TEST_CASE("readMeasurementCsv accepts comments, a header and semicolons, and rejects bad files", "[fit][robustness]") {
    const std::string good = tempFile("good.csv");
    writeText(good, "# digitised on-axis curve\nfrequency_Hz;level_dB_SPL\n400;90\n200;88\n400;91\n");
    const fit::Measurement m = fit::readMeasurementCsv(good);
    const std::vector<double> wantF = {200.0, 400.0};
    const std::vector<double> wantL = {88.0, 90.5};  // duplicate 400 Hz rows: mean of 90 and 91
    CHECK(m.frequency == wantF);
    CHECK(m.levelDb == wantL);
    CHECK(m.duplicatesMerged == 1);

    const std::string bad = tempFile("bad.csv");
    writeText(bad, "200, 88\n2x0, 90\n");  // a non-numeric frequency
    CHECK_THROWS_AS(fit::readMeasurementCsv(bad), std::runtime_error);
    CHECK_THROWS_AS(fit::readMeasurementCsv(tempFile("no-such-file.csv")), std::runtime_error);
    std::filesystem::remove(good);
    std::filesystem::remove(bad);
}

TEST_CASE("readSpeakerJson rejects a missing file, invalid JSON and a non-object", "[fit][robustness]") {
    CHECK_THROWS_AS(fit::readSpeakerJson(tempFile("no-such-preset.json")), std::runtime_error);
    const std::string bad = tempFile("bad-preset.json");
    writeText(bad, "{ not json");
    CHECK_THROWS_AS(fit::readSpeakerJson(bad), std::runtime_error);
    writeText(bad, "[1, 2, 3]");
    CHECK_THROWS_AS(fit::readSpeakerJson(bad), std::runtime_error);
    std::filesystem::remove(bad);
}

TEST_CASE("fitBreakup refuses too little band coverage and invalid settings", "[fit][robustness]") {
    const SpeakerPreset start = fit::readSpeakerJson(fit::test::genericPresetPath());
    const fit::Condition c = fit::test::infiniteCondition();
    const fit::FitOptions o = fit::test::reducedOptions();

    fit::Measurement low;  // covers only 20–150 Hz, none of the 200 Hz–10 kHz band
    low.frequency = {20.0, 60.0, 150.0};
    low.levelDb = {80.0, 80.0, 80.0};
    CHECK_THROWS_AS(fit::fitBreakup(start, low, c, o), std::runtime_error);

    const fit::Measurement full = fit::test::syntheticCurve(start, c, o);
    fit::FitOptions noStarts = o;
    noStarts.starts = 0;
    CHECK_THROWS_AS(fit::fitBreakup(start, full, c, noStarts), std::invalid_argument);
    fit::FitOptions noFree = o;
    noFree.free.clear();
    CHECK_THROWS_AS(fit::fitBreakup(start, full, c, noFree), std::invalid_argument);
    fit::FitOptions highBand = o;
    highBand.bandHighHz = 11500.0;  // above 0.9 · Nyquist (12 kHz, MODEL §8.1)
    CHECK_THROWS_AS(fit::fitBreakup(start, full, c, highBand), std::invalid_argument);
}

TEST_CASE("points outside the objective band are counted and not fitted", "[fit][robustness]") {
    const SpeakerPreset start = fit::readSpeakerJson(fit::test::genericPresetPath());
    const fit::Condition c = fit::test::infiniteCondition();
    fit::FitOptions wide = fit::test::reducedOptions();
    wide.bandLowHz = 100.0;     // the curve reaches below the objective band (200 Hz)
    wide.bandHighHz = 11000.0;  // and above it (10 kHz)
    const fit::Measurement curve = fit::test::syntheticCurve(start, c, wide);

    fit::FitOptions o = fit::test::reducedOptions();  // objective band 200 Hz–10 kHz
    o.starts = 1;
    o.maxIterations = 1;
    o.free = {fit::Param::ConeYoungsModulus};
    const fit::FitResult r = fit::fitBreakup(start, curve, c, o);
    CHECK(r.pointsOutsideBand > 0);
    CHECK(r.pointsFitted > 0);
}
