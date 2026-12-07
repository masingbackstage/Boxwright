#pragma once
// test_support.hpp: helpers shared by the [plugin] tests. The stub engine records what the worker asked for, so the tests can
// count builds and time them without running the physics (the physics has its own tests in core/tests).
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

    std::size_t count();
};

// An engine that returns a unit impulse scaled by kStubGain, with spec.irLength samples.
class StubGenerator final : public IrGenerator {
public:
    explicit StubGenerator(std::shared_ptr<GeneratorLog> log);
    bw::IrResult generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) override;

private:
    std::shared_ptr<GeneratorLog> log_;
};

// A processor factory whose engines write to `log`.
GeneratorFactory stubFactory(std::shared_ptr<GeneratorLog> log);

// A valid request for the default cabinet with another IR length (choice index 0 to 3), so each index has its own hash.
RenderRequest validRequest(int irLengthChoice);

// Polls `predicate` until it holds or `timeout` passes. Returns whether it held.
bool waitFor(const std::function<bool()>& predicate, std::chrono::milliseconds timeout = std::chrono::milliseconds(5000));

}  // namespace bw::plugin::testing
