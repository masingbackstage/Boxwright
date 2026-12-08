// IrWorker.cpp: the background build and the hand-off to the audio side (see IrWorker.hpp).
#include "IrWorker.hpp"

#include <exception>
#include <utility>

namespace bw::plugin {
namespace {

using Clock = std::chrono::steady_clock;

std::string joinErrors(const std::vector<std::string>& errors) {
    std::string out;
    for (const auto& error : errors) {
        if (!out.empty()) out += "; ";
        out += error;
    }
    return out;
}

}  // namespace

IrWorker::IrWorker(std::unique_ptr<IrGenerator> generator, IrChannels& channels, bool runThread)
    : channels_(channels), generator_(std::move(generator)) {
    if (generator_) generator_->setCancelFlag(&cancel_);
    if (runThread) thread_ = std::thread([this] { run(); });
}

IrWorker::~IrWorker() {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        stopping_ = true;
        // A running build stops at the engine's next stage boundary (bw::IrEngine::setCancelFlag), so closing the plugin
        // waits for one stage, not for a whole build.
        cancel_.store(true);
    }
    if (thread_.joinable()) thread_.join();
}

void IrWorker::submit(RenderRequest request) {
    std::lock_guard<std::mutex> lock(mutex_);
    // Coalescing: a request still waiting is replaced, so a burst of edits costs one build (PARAMS.md §3).
    pending_ = PendingJob{std::move(request), epoch_, false};
}

BuildOutcome IrWorker::buildNow(const RenderRequest& request) {
    std::lock_guard<std::mutex> gen(genMutex_);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        ++epoch_;
        pending_.reset();
        retry_.reset();
        if (!stopping_) cancel_.store(false);  // a cancel aimed at an earlier background build must not stop this one
    }
    const Generated g = generateLocked(request);
    std::lock_guard<std::mutex> pub(publishMutex_);
    return publishLocked(request, g);
}

void IrWorker::prepareChannels(const ChannelLayout& layout) {
    std::lock_guard<std::mutex> pub(publishMutex_);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        ++epoch_;
        pending_.reset();
        retry_.reset();
    }
    // Drops every queued and installed IR. Called from prepareToPlay, while the audio thread is stopped.
    channels_.prepare(layout.maxIrLength, layout.maxBlockSize, layout.fadeLength, layout.partitionSize);
    publishedHash_ = 0;
}

std::optional<BuildOutcome> IrWorker::schedule(RenderRequest request) {
    std::lock_guard<std::mutex> pub(publishMutex_);
    std::shared_ptr<const bw::IrResult> cached;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        ++epoch_;
        pending_.reset();
        if (building_ && runningHash_ != request.hash) cancel_.store(true);  // its IR could no longer be published
        if (cache_.result && cache_.hash == request.hash && request.valid()) {
            cached = cache_.result;
        } else if (building_ && runningHash_ == request.hash) {
            runningEpoch_ = epoch_;  // adopt the running build: its IR is the one wanted
            return std::nullopt;
        } else {
            pending_ = PendingJob{std::move(request), epoch_, true};
            return std::nullopt;
        }
    }
    Generated g;
    g.result = std::move(cached);
    return publishLocked(request, g);
}

std::vector<BuildOutcome> IrWorker::takeOutcomes() {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<BuildOutcome> out;
    out.swap(outcomes_);
    return out;
}

bool IrWorker::busy() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return building_ || pending_.has_value() || retry_.has_value();
}

void IrWorker::run() {
    for (;;) {
        std::this_thread::sleep_for(kPollInterval);
        {
            // The slots the audio side retired (replaced IRs) are freed here, on the worker, once per poll. Nothing else calls
            // this when no build runs, so without it retired slots would pile up for as long as the audio side keeps swapping.
            // publishMutex_ keeps it apart from prepareChannels, which re-allocates the channels.
            std::lock_guard<std::mutex> pub(publishMutex_);
            channels_.collectRetired();
        }
        std::optional<PendingJob> job;
        std::optional<Retry> retry;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (stopping_) return;
            if (pending_) {
                // The spacing check runs before the request is taken, so a newer request can still replace it while we wait.
                // A request from schedule() (prepareToPlay) does not wait: no IR plays until it is built.
                if (pending_->urgent || Clock::now() - lastBuildEnd_ >= kMinBuildSpacing) {
                    job = std::move(pending_);
                    pending_.reset();
                    building_ = true;
                    runningHash_ = job->request.hash;
                    runningEpoch_ = job->epoch;
                    cancel_.store(false);
                }
            } else if (retry_) {
                retry = retry_;
            }
        }
        if (job) {
            runJob(*job);
        } else if (retry) {
            publishRetry(*retry);
        }
    }
}

void IrWorker::runJob(const PendingJob& job) {
    std::lock_guard<std::mutex> gen(genMutex_);
    bool current = false;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        current = runningEpoch_ == epoch_;  // a buildNow, prepareChannels or schedule since submit() supersedes this request
    }
    Generated g;
    if (current) g = generateLocked(job.request);

    std::lock_guard<std::mutex> pub(publishMutex_);
    bool publish = false;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        // Checked again after the build: prepareChannels may have dropped the channels it was made for, unless schedule()
        // adopted it since.
        publish = current && !g.cancelled && runningEpoch_ == epoch_;
    }
    BuildOutcome outcome;
    if (publish) outcome = publishLocked(job.request, g);
    std::lock_guard<std::mutex> lock(mutex_);
    building_ = false;
    // Stamped when the build returns, so the next build starts at least kMinBuildSpacing after this one ended.
    if (current) lastBuildEnd_ = Clock::now();
    if (publish) outcomes_.push_back(std::move(outcome));
}

void IrWorker::publishRetry(const Retry& retry) {
    std::lock_guard<std::mutex> pub(publishMutex_);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        // Only the retry still waiting counts: a newer build or prepareChannels may have replaced it since the copy.
        if (!retry_ || retry_->generation != retry.generation) return;
    }
    bool queued = false;
    try {
        queued = channels_.publish(retry.result->ir.data(), retry.result->ir.size(), retry.hash);
    } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lock(mutex_);
        retry_.reset();
        BuildOutcome failed;
        failed.hash = retry.hash;
        failed.error = e.what();
        outcomes_.push_back(std::move(failed));
        return;
    }
    if (!queued) return;  // the queue is still full: try again on the next poll
    publishedHash_ = retry.hash;
    std::lock_guard<std::mutex> lock(mutex_);
    retry_.reset();
}

IrWorker::Generated IrWorker::generateLocked(const RenderRequest& request) {
    Generated g;
    if (!request.valid()) {
        // PARAMS.md §3: an invalid configuration is not generated. The last valid IR stays queued or playing.
        g.error = joinErrors(request.errors);
        return g;
    }
    if (!generator_) {
        g.error = "no IR engine";
        return g;
    }
    {
        std::lock_guard<std::mutex> lock(mutex_);
        // Same configuration and spec as the last build. The engine is deterministic (MODEL §0), so the cached IR is exact.
        if (cache_.result && cache_.hash == request.hash) {
            g.result = cache_.result;
            return g;
        }
    }
    try {
        g.result = std::make_shared<const bw::IrResult>(generator_->generate(request.config, request.spec));
    } catch (const bw::GenerationCancelled&) {
        g.cancelled = true;  // not an error of the configuration: nothing is reported
        return g;
    } catch (const std::exception& e) {
        g.error = e.what();
        return g;
    } catch (...) {
        g.error = "the IR engine failed";
        return g;
    }
    std::lock_guard<std::mutex> lock(mutex_);
    cache_ = Cache{request.hash, g.result};
    return g;
}

BuildOutcome IrWorker::publishLocked(const RenderRequest& request, const Generated& g) {
    BuildOutcome out;
    out.hash = request.hash;
    out.sampleRate = request.spec.sampleRate;
    if (!g.result) {
        out.error = g.error;
        return out;
    }
    std::shared_ptr<const bw::IrResult> result = g.result;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        // The newest valid request supersedes an IR still waiting for queue space: that IR belongs to an older configuration.
        retry_.reset();
    }
    ++generation_;
    out.generation = generation_;
    out.ok = true;
    out.result = result;
    if (publishedHash_ == request.hash) return out;  // already queued or playing: nothing to publish

    try {
        if (channels_.publish(result->ir.data(), result->ir.size(), request.hash)) {
            publishedHash_ = request.hash;
            out.published = true;
        } else {
            std::lock_guard<std::mutex> lock(mutex_);
            retry_ = Retry{request.hash, generation_, result};
        }
    } catch (const std::exception& e) {
        out.ok = false;
        out.result.reset();
        out.error = e.what();
    }
    return out;
}

}  // namespace bw::plugin
