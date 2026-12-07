#pragma once
// IrWorker.hpp: turns the newest valid configuration into an IR off the audio thread and hands it to IrChannels
// (ARCHITECTURE.md §4.2, PARAMS.md §3). Requests coalesce: a burst of edits costs one build. Builds start at least
// kMinBuildSpacing apart, so the engine is never run in a tight loop. A finished IR is never dropped: when the audio
// side's queue is full, it waits and is queued on a later poll. buildNow() and prepareChannels() are synchronous; they
// are used by prepareToPlay and by the offline render, where the IR must be ready before the audio that needs it.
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

    // Synchronous. Prepares both convolver channels (dropping every queued and installed IR) and supersedes queued work.
    void prepareChannels(const ChannelLayout& layout);

    // The outcomes of background builds since the last call, oldest first.
    std::vector<BuildOutcome> takeOutcomes();

    // True while a request waits, a build runs, or a finished IR waits for queue space.
    bool busy() const;

private:
    struct PendingJob {
        RenderRequest request;
        std::uint64_t epoch = 0;  // epoch at submit(): a buildNow/prepareChannels since then supersedes the job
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

    void run();
    void runJob(const PendingJob& job);
    void publishRetry(const Retry& retry);
    BuildOutcome buildLocked(const RenderRequest& request);  // buildMutex_ held

    IrChannels& channels_;

    // buildMutex_ serialises the generator, the cache and the publish side. Lock order: buildMutex_, then mutex_.
    std::mutex buildMutex_;
    std::unique_ptr<IrGenerator> generator_;
    Cache cache_;
    std::uint64_t publishedHash_ = 0;  // hash of the IR queued or playing, 0 for none
    std::uint64_t generation_ = 0;

    // mutex_ guards the queue and the flags. It is held for copies only, never across a build.
    mutable std::mutex mutex_;
    std::optional<PendingJob> pending_;
    std::optional<Retry> retry_;
    std::vector<BuildOutcome> outcomes_;
    bool building_ = false;
    bool stopping_ = false;
    std::uint64_t epoch_ = 0;
    std::chrono::steady_clock::time_point lastBuildEnd_{};  // when the last background build returned

    std::thread thread_;  // declared last: it starts after every member above exists
};

}  // namespace bw::plugin
