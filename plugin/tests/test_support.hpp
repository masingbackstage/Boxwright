#pragma once
// test_support.hpp: helpers shared by the [plugin] tests. The stub engine records what the worker asked for, so the tests can
// count builds and time them without running the physics (the physics has its own tests in core/tests).
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

#include "BoxwrightProcessor.hpp"
#include "IrGenerator.hpp"
#include "ParamMapper.hpp"
#include "ParameterIds.hpp"

namespace bw::plugin::testing {

// Gain of the stub's unit impulse. A convolution with it returns the input scaled by this, an exact check of the audio path.
inline constexpr float kStubGain = 0.5f;

// What the stub engines did. Every stub a factory makes writes here, and the worker threads run them, so it is locked.
struct GeneratorLog {
    std::mutex mutex;
    std::vector<std::uint64_t> hashes;  // configHash of each generate call, in call order
    std::vector<std::chrono::steady_clock::time_point> starts;
    std::vector<std::chrono::steady_clock::time_point> ends;
    std::chrono::milliseconds delay{0};  // how long one generate call takes
    // While gate is set, generate() blocks after it announces itself through entered.
    std::atomic<bool> gate{false};
    std::atomic<bool> entered{false};
    // generate() calls that stopped early on the cancel flag (IrGenerator::setCancelFlag). They are not in hashes.
    std::atomic<int> cancelled{0};

    std::size_t count();
};

// An engine that returns a unit impulse scaled by kStubGain, with spec.irLength samples. With shapedByWidth, the second tap
// also depends on the cabinet width, so a change of width changes the IR (the offline automation test needs that).
class StubGenerator final : public IrGenerator {
public:
    explicit StubGenerator(std::shared_ptr<GeneratorLog> log, bool shapedByWidth = false);
    bw::IrResult generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) override;
    // Like the engine, a gated call stops early with bw::GenerationCancelled once the flag is set.
    void setCancelFlag(const std::atomic<bool>* flag) noexcept override { cancel_ = flag; }

private:
    const std::atomic<bool>* cancel_ = nullptr;
    std::shared_ptr<GeneratorLog> log_;
    bool shapedByWidth_;
};

// A processor factory whose engines write to `log`.
GeneratorFactory stubFactory(std::shared_ptr<GeneratorLog> log);
// As stubFactory, with width-dependent IRs.
GeneratorFactory shapedStubFactory(std::shared_ptr<GeneratorLog> log);

// A valid request for the default cabinet with another IR length (choice index 0 to 3), so each index has its own hash.
RenderRequest validRequest(int irLengthChoice);

// One parameter and a value away from its default, in its own units (choices by index, toggles 0 or 1).
struct ParamSetting {
    const char* id;
    float value;
};
// A value for every parameter, in index order (kParamIds). Each one differs from its default.
const std::array<ParamSetting, kParamCount>& nonDefaultSettings();

// Sets a parameter through its normalised value, as a host or the page does, so the range and the snapping apply.
void setParameter(BoxwrightProcessor& processor, const char* id, float value);
// The raw value of a parameter, as the audio side reads it.
float rawValue(BoxwrightProcessor& processor, const char* id);

// Polls `predicate` until it holds or `timeout` passes. Returns whether it held.
bool waitFor(const std::function<bool()>& predicate, std::chrono::milliseconds timeout = std::chrono::milliseconds(5000));

}  // namespace bw::plugin::testing
