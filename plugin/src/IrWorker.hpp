#pragma once
// IrWorker.hpp: turns the newest valid configuration into an IR off the audio thread and hands it to IrChannels
// (ARCHITECTURE.md §4.2, PARAMS.md §3). Requests coalesce: a burst of edits costs one build. Builds start at least
// kMinBuildSpacing apart, so the engine is never run in a tight loop. A finished IR is never dropped: when the audio
// side's queue is full, it waits and is queued on a later poll. prepareChannels() and schedule() never wait for a build:
// prepareToPlay uses them, and a host stalls while prepareToPlay runs (a cold build at 96 kHz takes many seconds).
// buildNow() is synchronous; the offline render uses it, where the IR must be ready before the audio that needs it.
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <vector>

#include "IrChannels.hpp"
#include "IrGenerator.hpp"
#include "ParamMapper.hpp"

namespace bw::plugin {

// The result of one request, reported to the message thread by takeOutcomes().
struct BuildOutcome {
    bool ok = false;                             // an IR exists for this request (built now or reused)
    bool published = false;                      // this call queued the IR to the audio side
    std::uint64_t hash = 0;                      // bw::hashConfig of the request
    std::uint64_t generation = 0;                // counts the IRs produced; the events carry it
    double sampleRate = 0.0;                     // the rate the IR was made for
    std::shared_ptr<const bw::IrResult> result;  // set when ok
    std::string error;                           // set when !ok
};

// Sizes for the convolver channels (IrChannels::prepare). The defaults are the plugin's: 8192 taps, 1024-sample fade,
// 128-sample partitions (ARCHITECTURE.md §4.3).
struct ChannelLayout {
    std::size_t maxIrLength = 8192;
    std::size_t maxBlockSize = 512;
    std::size_t fadeLength = 1024;
    std::size_t partitionSize = 128;
};

class IrWorker {
public:
    // The thread wakes this often. Latency from a request to its build is at most one poll.
    static constexpr std::chrono::milliseconds kPollInterval{10};
    // Minimum time from the end of one background build to the start of the next. Two builds therefore never start closer
    // than this, so the engine is not run back to back in a tight loop.
    static constexpr std::chrono::milliseconds kMinBuildSpacing{40};

    // runThread = false: no background thread. Only buildNow() and prepareChannels() are then used (offline renders).
    IrWorker(std::unique_ptr<IrGenerator> generator, IrChannels& channels, bool runThread = true);
    ~IrWorker();
    IrWorker(const IrWorker&) = delete;
    IrWorker& operator=(const IrWorker&) = delete;

    // Any thread but the audio thread. Replaces a request still waiting (coalescing). Never waits for a build.
    void submit(RenderRequest request);

    // Synchronous. Supersedes queued work, then builds (or reuses the cache) and queues the IR. Waits while a background build runs.
    // The request must be valid.
    BuildOutcome buildNow(const RenderRequest& request);

    // Prepares both convolver channels (dropping every queued and installed IR) and supersedes queued work. Does not wait for a
    // running build: that build's IR is no longer published (it was made for the channels just dropped) unless schedule() adopts it.
    void prepareChannels(const ChannelLayout& layout);

    // For prepareToPlay, after prepareChannels. Never waits for a build. Supersedes queued work; then, when the cache holds this
    // request's IR, queues it at once and returns the outcome. Otherwise it returns nullopt and the background thread builds the
    // request without the kMinBuildSpacing wait: a running build of the same request is adopted (its IR will be published), and a
    // running build of another request is cancelled (bw::GenerationCancelled), since its IR could no longer be used.
    std::optional<BuildOutcome> schedule(RenderRequest request);

    // The outcomes of background builds since the last call, oldest first.
    std::vector<BuildOutcome> takeOutcomes();

    // True while a request waits, a build runs, or a finished IR waits for queue space.
    bool busy() const;

private:
    struct PendingJob {
        RenderRequest request;
        std::uint64_t epoch = 0;  // epoch at submit(): a buildNow/prepareChannels/schedule since then supersedes the job
        bool urgent = false;      // from schedule(): starts without the kMinBuildSpacing wait
    };
    struct Retry {
        std::uint64_t hash = 0;
        std::uint64_t generation = 0;
        std::shared_ptr<const bw::IrResult> result;
    };
    struct Cache {
        std::uint64_t hash = 0;
        std::shared_ptr<const bw::IrResult> result;
    };

    struct Generated {
        std::shared_ptr<const bw::IrResult> result;  // set on success (built or from the cache)
        std::string error;                           // set on failure
        bool cancelled = false;                      // the build stopped early; neither result nor error
    };

    void run();
    void runJob(const PendingJob& job);
    void publishRetry(const Retry& retry);
    Generated generateLocked(const RenderRequest& request);                        // genMutex_ held
    BuildOutcome publishLocked(const RenderRequest& request, const Generated& g);  // publishMutex_ held

    IrChannels& channels_;
    std::atomic<bool> cancel_{false};  // the generator's cancel flag (IrGenerator::setCancelFlag); guarded writes under mutex_

    // Lock order: genMutex_, then publishMutex_, then mutex_. genMutex_ serialises the generator and is held across a build;
    // publishMutex_ serialises the channels (prepare, publish) and is never held across a build, so prepareToPlay never waits
    // for the engine.
    std::mutex genMutex_;
    std::unique_ptr<IrGenerator> generator_;
    std::mutex publishMutex_;
    std::uint64_t publishedHash_ = 0;  // hash of the IR queued or playing, 0 for none
    std::uint64_t generation_ = 0;

    // mutex_ guards the queue, the flags and the cache. It is held for copies only, never across a build.
    mutable std::mutex mutex_;
    Cache cache_;
    std::optional<PendingJob> pending_;
    std::optional<Retry> retry_;
    std::vector<BuildOutcome> outcomes_;
    bool building_ = false;
    std::uint64_t runningHash_ = 0;   // the request the background build is running, while building_
    std::uint64_t runningEpoch_ = 0;  // its epoch: the build's IR is published only while this equals epoch_
    bool stopping_ = false;
    std::uint64_t epoch_ = 0;
    std::chrono::steady_clock::time_point lastBuildEnd_{};  // when the last background build returned

    std::thread thread_;  // declared last: it starts after every member above exists
};

}  // namespace bw::plugin
