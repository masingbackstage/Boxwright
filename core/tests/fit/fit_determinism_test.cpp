// Determinism: two fits of the same inputs give byte-identical preset JSON and an identical report.
#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include "boxwright/fit/fit.hpp"

#include "fit_support.hpp"

using namespace bw;

namespace {

std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

} // namespace

TEST_CASE("two identical fits give identical preset JSON and report", "[fit][determinism]") {
    const SpeakerPreset start = fit::readSpeakerJson(fit::test::genericPresetPath());
    SpeakerPreset truth = start;
    truth.cone.youngsModulus = 3.0e9;

    const fit::Condition c = fit::test::infiniteCondition();
    fit::FitOptions o = fit::test::reducedOptions();
    o.starts = 2;
    o.maxIterations = 3;  // short: the property under test is repeatability, not convergence
    o.free = {fit::Param::ConeYoungsModulus, fit::Param::ConeLossFactor};
    const fit::Measurement meas = fit::test::syntheticCurve(truth, c, o);

    const fit::FitResult a = fit::fitBreakup(start, meas, c, o);
    const fit::FitResult b = fit::fitBreakup(start, meas, c, o);

    const std::string pathA = (std::filesystem::temp_directory_path() / "bw_fit_determinism_a.json").string();
    const std::string pathB = (std::filesystem::temp_directory_path() / "bw_fit_determinism_b.json").string();
    fit::writeSpeakerJson(a.preset, pathA);
    fit::writeSpeakerJson(b.preset, pathB);
    const std::string jsonA = slurp(pathA);
    const std::string jsonB = slurp(pathB);
    std::filesystem::remove(pathA);
    std::filesystem::remove(pathB);

    REQUIRE(!jsonA.empty());
    CHECK(jsonA == jsonB);
    CHECK(fit::formatReport(a, c, o) == fit::formatReport(b, c, o));
    CHECK(a.values == b.values);
}
