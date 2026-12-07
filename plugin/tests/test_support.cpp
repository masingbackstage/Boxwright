// test_support.cpp: see test_support.hpp.
#include "test_support.hpp"

#include <thread>
#include <utility>

namespace bw::plugin::testing {

std::size_t GeneratorLog::count() {
    std::lock_guard<std::mutex> lock(mutex);
    return hashes.size();
}

StubGenerator::StubGenerator(std::shared_ptr<GeneratorLog> log) : log_(std::move(log)) {}

bw::IrResult StubGenerator::generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) {
    const auto start = std::chrono::steady_clock::now();
    log_->entered.store(true);
    while (log_->gate.load()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    if (log_->delay.count() > 0) std::this_thread::sleep_for(log_->delay);

    bw::IrResult result;
    result.configHash = bw::hashConfig(config, spec);
    result.ir.assign(static_cast<std::size_t>(spec.irLength), 0.0f);
    result.ir.front() = kStubGain;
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

RenderRequest validRequest(int irLengthChoice) {
    ParamValues values;
    values.irLength = irLengthChoice;
    return makeRenderRequest(values, ParsedExtra{}, 48000.0);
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
