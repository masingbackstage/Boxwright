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
    if (runThread) thread_ = std::thread([this] { run(); });
}

IrWorker::~IrWorker() {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        stopping_ = true;
    }
    // A build that is already running finishes first: the engine has no cancellation point.
    if (thread_.joinable()) thread_.join();
}

void IrWorker::submit(RenderRequest request) {
    std::lock_guard<std::mutex> lock(mutex_);
    // Coalescing: a request still waiting is replaced, so a burst of edits costs one build (PARAMS.md §3).
    pending_ = PendingJob{std::move(request), epoch_};
}

BuildOutcome IrWorker::buildNow(const RenderRequest& request) {
    std::lock_guard<std::mutex> build(buildMutex_);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        ++epoch_;
        pending_.reset();
        retry_.reset();
    }
    return buildLocked(request);
}

void IrWorker::prepareChannels(const ChannelLayout& layout) {
    std::lock_guard<std::mutex> build(buildMutex_);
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
        // The slots the audio side retired (replaced IRs) are freed here, on the worker, once per poll. Nothing else calls this
        // when no build runs, so without it retired slots would pile up for as long as the audio side keeps swapping.
        channels_.collectRetired();
        std::optional<PendingJob> job;
        std::optional<Retry> retry;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (stopping_) return;
            if (pending_) {
                // The spacing check runs before the request is taken, so a newer request can still replace it while we wait.
                if (Clock::now() - lastBuildEnd_ >= kMinBuildSpacing) {
                    job = std::move(pending_);
                    pending_.reset();
                    building_ = true;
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
    std::lock_guard<std::mutex> build(buildMutex_);
    bool current = false;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        current = job.epoch == epoch_;  // a buildNow or prepareChannels since submit() supersedes this request
    }
    BuildOutcome outcome;
    if (current) outcome = buildLocked(job.request);
    std::lock_guard<std::mutex> lock(mutex_);
    building_ = false;
    if (current) {
        // Stamped when the build returns, so the next build starts at least kMinBuildSpacing after this one ended.
        lastBuildEnd_ = Clock::now();
        outcomes_.push_back(std::move(outcome));
    }
}

void IrWorker::publishRetry(const Retry& retry) {
    std::lock_guard<std::mutex> build(buildMutex_);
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

BuildOutcome IrWorker::buildLocked(const RenderRequest& request) {
    BuildOutcome out;
    out.hash = request.hash;
    out.sampleRate = request.spec.sampleRate;
    if (!request.valid()) {
        // PARAMS.md §3: an invalid configuration is not generated. The last valid IR stays queued or playing.
        out.error = joinErrors(request.errors);
        return out;
    }
    {
        std::lock_guard<std::mutex> lock(mutex_);
        // The newest valid request supersedes an IR still waiting for queue space: that IR belongs to an older configuration.
        retry_.reset();
    }
    if (!generator_) {
        out.error = "no IR engine";
        return out;
    }

    std::shared_ptr<const bw::IrResult> result;
    if (cache_.result && cache_.hash == request.hash) {
        // Same configuration and spec as the last build. The engine is deterministic (MODEL §0), so the cached IR is exact.
        result = cache_.result;
    } else {
        try {
            result = std::make_shared<const bw::IrResult>(generator_->generate(request.config, request.spec));
        } catch (const std::exception& e) {
            out.error = e.what();
            return out;
        } catch (...) {
            out.error = "the IR engine failed";
            return out;
        }
        cache_ = Cache{request.hash, result};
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
