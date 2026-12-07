// IrChannels.cpp: the producer side allocates and queues, the audio side only installs and convolves (see IrChannels.hpp).
#include "IrChannels.hpp"

namespace bw::plugin {

IrChannels::IrChannels() = default;

IrChannels::~IrChannels() {
    std::lock_guard<std::mutex> lock(producerMutex_);
    IrPair pair;
    while (pending_.pop(pair)) freePair(pair);
    drainRetired();
    // The convolvers delete the slots they still own when they are destroyed (CrossfadingConvolver::~CrossfadingConvolver).
}

void IrChannels::prepare(std::size_t maxIrLength, std::size_t maxBlockSize, std::size_t fadeLength,
                         std::size_t partitionSize) {
    std::lock_guard<std::mutex> lock(producerMutex_);
    // prepareToPlay runs while the audio thread is stopped, so this side is the only consumer of the queue.
    IrPair pair;
    while (pending_.pop(pair)) freePair(pair);
    drainRetired();
    for (auto& convolver : convolvers_) convolver.prepare(maxIrLength, maxBlockSize, fadeLength, partitionSize);
    drainRetired();
    installedHash_.store(0, std::memory_order_release);
    partitionSize_ = partitionSize;
    prepared_ = true;
}

bool IrChannels::publish(const float* ir, std::size_t length, std::uint64_t hash) {
    std::lock_guard<std::mutex> lock(producerMutex_);
    if (!prepared_ || ir == nullptr || length == 0) return false;
    // Free what the audio side retired since the last call. The offline path has no worker thread of its own, so a publish is
    // its only chance to do this (ARCHITECTURE.md §4.2: retired slots are freed on the producer side, never on the audio thread).
    drainRetired();

    IrPair pair;
    pair.hash = hash;
    try {
        for (std::size_t c = 0; c < kChannels; ++c) pair.slots[c] = new bw::dsp::IrSlot(ir, length, partitionSize_);
    } catch (...) {
        freePair(pair);
        throw;
    }
    if (!pending_.push(pair)) {
        freePair(pair);
        return false;
    }
    return true;
}

void IrChannels::collectRetired() {
    std::lock_guard<std::mutex> lock(producerMutex_);
    drainRetired();
}

void IrChannels::beginBlock() noexcept {
    IrPair pair;
    while (pending_.pop(pair)) {
        // Both channels install the pair before either one processes this block, so the switch is sample-synchronous.
        for (std::size_t c = 0; c < kChannels; ++c) convolvers_[c].installNow(pair.slots[c]);
        installedHash_.store(pair.hash, std::memory_order_release);
    }
}

void IrChannels::processChannel(std::size_t channel, const float* in, float* out, std::size_t n) noexcept {
    if (channel < kChannels) convolvers_[channel].process(in, out, n);
}

void IrChannels::reset() noexcept {
    for (auto& convolver : convolvers_) convolver.reset();
}

void IrChannels::freePair(IrPair& pair) noexcept {
    for (auto& slot : pair.slots) {
        delete slot;
        slot = nullptr;
    }
}

void IrChannels::drainRetired() {
    for (auto& convolver : convolvers_) {
        bw::dsp::IrSlot* slot = nullptr;
        while (convolver.popRetired(slot)) delete slot;
    }
}

}  // namespace bw::plugin
