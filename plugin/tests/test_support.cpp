// test_support.cpp: see test_support.hpp.
#include "test_support.hpp"

#include <catch2/catch_test_macros.hpp>

#include <thread>
#include <utility>

namespace bw::plugin::testing {

std::size_t GeneratorLog::count() {
    std::lock_guard<std::mutex> lock(mutex);
    return hashes.size();
}

StubGenerator::StubGenerator(std::shared_ptr<GeneratorLog> log, bool shapedByWidth)
    : log_(std::move(log)), shapedByWidth_(shapedByWidth) {}

bw::IrResult StubGenerator::generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) {
    const auto start = std::chrono::steady_clock::now();
    log_->entered.store(true);
    while (log_->gate.load()) {
        if (cancel_ != nullptr && cancel_->load()) {
            log_->cancelled.fetch_add(1);
            throw bw::GenerationCancelled();
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (log_->delay.count() > 0) std::this_thread::sleep_for(log_->delay);

    bw::IrResult result;
    result.configHash = bw::hashConfig(config, spec);
    result.ir.assign(static_cast<std::size_t>(spec.irLength), 0.0f);
    result.ir.front() = kStubGain;
    if (shapedByWidth_ && result.ir.size() > 1) {
        // The second tap is 0.1 times the width in metres: 0.051 at the default 51 cm, 0.04 at 40 cm. A width change therefore
        // changes the IR, and a constant input settles to 0.5 + tap, which the offline test checks.
        result.ir[1] = static_cast<float>(0.1 * config.cabinet.width);
    }
    {
        std::lock_guard<std::mutex> lock(log_->mutex);
        log_->hashes.push_back(result.configHash);
        log_->starts.push_back(start);
        log_->ends.push_back(std::chrono::steady_clock::now());
    }
    return result;
}

GeneratorFactory stubFactory(std::shared_ptr<GeneratorLog> log) {
    return [log]() -> std::unique_ptr<IrGenerator> { return std::make_unique<StubGenerator>(log); };
}

GeneratorFactory shapedStubFactory(std::shared_ptr<GeneratorLog> log) {
    return [log]() -> std::unique_ptr<IrGenerator> { return std::make_unique<StubGenerator>(log, true); };
}

RenderRequest validRequest(int irLengthChoice) {
    ParamValues values;
    values.irLength = irLengthChoice;
    return makeRenderRequest(values, ParsedExtra{}, 48000.0);
}

// A sound that is non-default in every parameter and also valid to build. The 4x12 layout (index 2) needs its four
// 12-inch cutouts to fit on the baffle with wallThickness to spare (bw::validate, core/src/config/layouts.cpp), which
// the earlier 40 x 36 x 22 cm cabinet did not allow. The sizes are the 4x12 typical size, 76 x 76 x 36 cm
// (defaultCabinetSize), and each lies inside its range in PARAMS.md §1. The slant angle is set although the layout is not
// the slanted one: the core takes the angle only for layout 5 (PARAMS.md §1), so it has no effect here. The panel settings
// are valid with the open back (validate allows panels on every layout but the slanted one).
const std::array<ParamSetting, kParamCount>& nonDefaultSettings() {
    static const std::array<ParamSetting, kParamCount> settings{{
        {"layout", 2.0f},
        {"width", 76.0f},
        {"height", 76.0f},
        {"depth", 36.0f},
        {"wallThickness", 12.0f},
        {"baffleThickness", 15.0f},
        {"backThickness", 9.0f},
        {"backType", 1.0f},
        {"openingHeight", 50.0f},
        {"liningThickness", 10.0f},
        {"liningCoverage", 60.0f},
        {"fillFraction", 30.0f},
        {"grilleCloth", 1.0f},
        {"mounting", 0.0f},
        {"cutoutDiameter", 26.0f},
        {"edgeProfile", 2.0f},
        {"edgeSize", 5.0f},
        {"speaker", 1.0f},
        {"wiring", 3.0f},
        {"ampOutputResistance", 2.5f},
        {"mic", 1.0f},
        {"micSpeaker", 2.0f},
        {"micOffsetX", -3.5f},
        {"micOffsetY", 4.0f},
        {"micDistance", 7.0f},
        {"micReference", 1.0f},
        {"micTilt", 20.0f},
        {"micTiltAzimuth", -45.0f},
        {"irLength", 3.0f},
        {"normalization", 2.0f},
        {"trimDelay", 0.0f},
        {"outputGain", -6.0f},
        {"mix", 40.0f},
        {"bypass", 1.0f},
        {"slantAngle", 15.0f},
        {"enablePanels", 1.0f},
        {"panelMaterial", 1.0f},
        {"tolex", 0.0f},
        {"panelBoundary", 1.0f},
    }};
    return settings;
}

void setParameter(BoxwrightProcessor& processor, const char* id, float value) {
    auto* parameter = processor.parameters().getParameter(id);
    REQUIRE(parameter != nullptr);
    parameter->setValueNotifyingHost(parameter->convertTo0to1(value));
}

float rawValue(BoxwrightProcessor& processor, const char* id) {
    return processor.parameters().getRawParameterValue(id)->load();
}

bool waitFor(const std::function<bool()>& predicate, std::chrono::milliseconds timeout) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    while (!predicate()) {
        if (std::chrono::steady_clock::now() >= deadline) return false;
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    return true;
}

}  // namespace bw::plugin::testing
