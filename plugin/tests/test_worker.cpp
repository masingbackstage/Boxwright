// test_worker.cpp: the background IR worker (IrWorker.hpp): coalescing, spacing, the cache, the no-drop retry and the rule that
// an invalid request is never generated.
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <cstddef>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

#include "IrWorker.hpp"
#include "ParamMapper.hpp"
#include "test_support.hpp"

using namespace bw::plugin;
using namespace bw::plugin::testing;

TEST_CASE("plugin: a built IR is queued and installed by the audio side", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, false);
    worker.prepareChannels(ChannelLayout{});

    const RenderRequest request = validRequest(1);
    const BuildOutcome outcome = worker.buildNow(request);
    REQUIRE(outcome.ok);
    REQUIRE(outcome.published);
    REQUIRE(outcome.hash == request.hash);
    REQUIRE(log->count() == 1);

    channels.beginBlock();
    REQUIRE(channels.installedHash() == request.hash);
}

TEST_CASE("plugin: a configuration that is already playing is not generated again", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, false);
    worker.prepareChannels(ChannelLayout{});

    const RenderRequest request = validRequest(0);
    REQUIRE(worker.buildNow(request).ok);
    const BuildOutcome again = worker.buildNow(request);
    REQUIRE(again.ok);
    REQUIRE_FALSE(again.published);  // already queued or playing, so nothing new is published
    REQUIRE(log->count() == 1);
}

TEST_CASE("plugin: an invalid request is reported and never generated", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    ParamValues values;
    values.speaker = static_cast<int>(speakerChoiceLabels().size()) - 1;  // Custom, with a broken stored preset
    ParsedExtra extra;
    extra.customSpeakerErrors = {"customSpeakerJson: bad"};
    const RenderRequest bad = makeRenderRequest(values, extra, 48000.0);
    REQUIRE_FALSE(bad.valid());

    worker.submit(bad);
    std::vector<BuildOutcome> outcomes;
    REQUIRE(waitFor([&] {
        for (auto& outcome : worker.takeOutcomes()) outcomes.push_back(std::move(outcome));
        return !outcomes.empty();
    }));
    REQUIRE_FALSE(outcomes.front().ok);
    REQUIRE_FALSE(outcomes.front().error.empty());
    REQUIRE(log->count() == 0);
}

TEST_CASE("plugin: background builds start at least the spacing after the previous build ended", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    log->delay = std::chrono::milliseconds(5);
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    worker.submit(validRequest(0));
    REQUIRE(waitFor([&] { return log->count() >= 1 && !worker.busy(); }));
    worker.submit(validRequest(1));
    REQUIRE(waitFor([&] { return log->count() >= 2 && !worker.busy(); }));

    std::lock_guard<std::mutex> lock(log->mutex);
    REQUIRE(log->starts.size() == 2);
    // The worker stamps the end of a build after the engine returns, so the next start is at least the spacing after the
    // recorded end. The check is deterministic, not timing-dependent.
    REQUIRE(log->starts[1] - log->ends[0] >= IrWorker::kMinBuildSpacing);
}

TEST_CASE("plugin: requests made during a build replace each other, and only the newest is built", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    const RenderRequest first = validRequest(0);
    const RenderRequest second = validRequest(1);
    const RenderRequest newest = validRequest(2);

    log->gate = true;
    worker.submit(first);
    REQUIRE(waitFor([&] { return log->entered.load(); }));  // the first build is running
    worker.submit(second);
    worker.submit(newest);  // replaces the second while the first still runs
    log->gate = false;

    REQUIRE(waitFor([&] { return log->count() >= 2 && !worker.busy(); }));
    // Leave time for a wrong third build to start; none may.
    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    std::lock_guard<std::mutex> lock(log->mutex);
    REQUIRE(log->hashes.size() == 2);
    REQUIRE(log->hashes[0] == first.hash);
    REQUIRE(log->hashes[1] == newest.hash);
}

TEST_CASE("plugin: a finished IR waits for queue space and is published later, not dropped", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    // Fill the audio side's queue, so the worker's publish has no room.
    const std::vector<float> small(16, 0.25f);
    for (std::size_t i = 0; i < IrChannels::kQueueCapacity; ++i) {
        REQUIRE(channels.publish(small.data(), small.size(), 1000 + i));
    }

    const RenderRequest request = validRequest(0);
    worker.submit(request);
    REQUIRE(waitFor([&] { return log->count() >= 1; }));

    // The audio side drains the queue, which installs the queued pairs. The worker then publishes the waiting IR.
    REQUIRE(waitFor([&] {
        channels.beginBlock();
        channels.collectRetired();
        return channels.installedHash() == request.hash;
    }));
}

TEST_CASE("plugin: a burst of 100 requests during a build costs one more build", "[plugin][worker][coalescing]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    log->gate = true;
    worker.submit(validRequest(0));
    REQUIRE(waitFor([&] { return log->entered.load(); }));  // the first build is running, and blocked

    // A knob drag: 100 different widths, each a new configuration. Only the newest survives the burst.
    RenderRequest newest;
    for (int i = 0; i < 100; ++i) {
        ParamValues values;
        values.width = 60.0f + 0.25f * static_cast<float>(i);
        newest = makeRenderRequest(values, ParsedExtra{}, 48000.0);
        REQUIRE(newest.valid());
        worker.submit(newest);
    }
    log->gate = false;

    REQUIRE(waitFor([&] { return log->count() >= 2 && !worker.busy(); }));
    std::this_thread::sleep_for(std::chrono::milliseconds(100));  // time for a wrong third build to start; none may
    std::lock_guard<std::mutex> lock(log->mutex);
    REQUIRE(log->hashes.size() == 2);
    REQUIRE(log->hashes[1] == newest.hash);
}

TEST_CASE("plugin: schedule cancels a running build of another request and builds its own at once", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    log->gate = true;
    worker.submit(validRequest(0));
    REQUIRE(waitFor([&] { return log->entered.load(); }));  // the first build is running, and blocked
    log->entered = false;

    const RenderRequest wanted = validRequest(1);
    worker.prepareChannels(ChannelLayout{});  // returns although a build runs
    REQUIRE_FALSE(worker.schedule(wanted).has_value());  // not cached: built in the background
    REQUIRE(waitFor([&] { return log->cancelled.load() == 1; }));
    REQUIRE(waitFor([&] { return log->entered.load(); }));  // the new build started
    log->gate = false;

    REQUIRE(waitFor([&] { return !worker.busy(); }));
    const std::vector<BuildOutcome> outcomes = worker.takeOutcomes();
    REQUIRE(outcomes.size() == 1);  // the cancelled build reports nothing
    REQUIRE(outcomes[0].ok);
    REQUIRE(outcomes[0].hash == wanted.hash);
    channels.beginBlock();
    REQUIRE(channels.installedHash() == wanted.hash);
    std::lock_guard<std::mutex> lock(log->mutex);
    REQUIRE(log->hashes.size() == 1);
}

TEST_CASE("plugin: schedule adopts a running build of the same request", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, true);
    worker.prepareChannels(ChannelLayout{});

    const RenderRequest wanted = validRequest(2);
    log->gate = true;
    worker.submit(wanted);
    REQUIRE(waitFor([&] { return log->entered.load(); }));

    worker.prepareChannels(ChannelLayout{});  // a host re-prepares with the same rate while the build runs
    REQUIRE_FALSE(worker.schedule(wanted).has_value());
    log->gate = false;

    REQUIRE(waitFor([&] { return !worker.busy(); }));
    REQUIRE(log->cancelled.load() == 0);
    const std::vector<BuildOutcome> outcomes = worker.takeOutcomes();
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].published);
    channels.beginBlock();
    REQUIRE(channels.installedHash() == wanted.hash);
    REQUIRE(log->count() == 1);
}

TEST_CASE("plugin: schedule queues a cached IR without a build", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    IrWorker worker(stubFactory(log)(), channels, false);
    worker.prepareChannels(ChannelLayout{});
    const RenderRequest wanted = validRequest(3);
    REQUIRE(worker.buildNow(wanted).ok);

    worker.prepareChannels(ChannelLayout{});
    const auto outcome = worker.schedule(wanted);
    REQUIRE(outcome.has_value());
    REQUIRE(outcome->ok);
    REQUIRE(outcome->published);
    channels.beginBlock();
    REQUIRE(channels.installedHash() == wanted.hash);
    REQUIRE(log->count() == 1);
}

TEST_CASE("plugin: destroying the worker cancels a running build", "[plugin][worker]") {
    auto log = std::make_shared<GeneratorLog>();
    IrChannels channels;
    {
        IrWorker worker(stubFactory(log)(), channels, true);
        worker.prepareChannels(ChannelLayout{});
        log->gate = true;
        worker.submit(validRequest(0));
        REQUIRE(waitFor([&] { return log->entered.load(); }));
    }  // the gate is still closed: without the cancel, the destructor would never return
    REQUIRE(log->cancelled.load() == 1);
}
