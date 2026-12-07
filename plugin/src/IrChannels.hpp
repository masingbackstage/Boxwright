#pragma once
// The audio-side convolution of the plugin (ARCHITECTURE.md §4.3–4.4): one CrossfadingConvolver per channel, fed by a
// queue of IR pairs. A pair is installed on both channels in the same beginBlock() call, so the two channels switch on
// the same sample and the stereo image never splits. The producer side (the IR worker, or the message thread while the
// audio thread is stopped) is serialised by producerMutex_. The audio side never takes a lock.
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>

#include "boxwright/dsp/convolver.hpp"

namespace bw::plugin {

// One IR for both channels. Each channel owns its own slot object: a convolver retires the slot it stops using, so two
// channels cannot share one.
struct IrPair {
    bw::dsp::IrSlot* slots[2] = {nullptr, nullptr};
    std::uint64_t hash = 0;  // bw::hashConfig of the request that produced the IR
};

class IrChannels {
public:
    static constexpr std::size_t kChannels = 2;
    static constexpr std::size_t kQueueCapacity = 8;

    IrChannels();
    ~IrChannels();
    IrChannels(const IrChannels&) = delete;
    IrChannels& operator=(const IrChannels&) = delete;

    // Producer side. Allocates. The audio thread must not be running (prepareToPlay). Drops what was queued or installed.
    void prepare(std::size_t maxIrLength, std::size_t maxBlockSize, std::size_t fadeLength, std::size_t partitionSize);

    // Producer side. Builds one slot per channel from `ir` and queues the pair. Returns false, with nothing left behind,
    // when the channels are not prepared, the IR is empty or the queue is full (the caller tries again later).
    bool publish(const float* ir, std::size_t length, std::uint64_t hash);

    // Producer side. Frees the slots the audio side has retired. Call it regularly.
    void collectRetired();

    // Audio side, RT-safe. Installs the queued pairs in order. A newer pair replaces a pending one inside the convolvers.
    void beginBlock() noexcept;

    // Audio side, RT-safe. Convolves one channel of the current block (in and out may alias).
    void processChannel(std::size_t channel, const float* in, float* out, std::size_t n) noexcept;

    // Audio side, RT-safe. Clears the input histories; the IR is kept.
    void reset() noexcept;

    // Hash of the IR the audio side is playing, 0 for none. Safe from any thread.
    std::uint64_t installedHash() const noexcept { return installedHash_.load(std::memory_order_acquire); }

private:
    static void freePair(IrPair& pair) noexcept;
    void drainRetired();  // producerMutex_ held

    std::mutex producerMutex_;
    std::array<bw::dsp::CrossfadingConvolver, kChannels> convolvers_;
    bw::dsp::SpscQueue<IrPair, kQueueCapacity> pending_;
    std::atomic<std::uint64_t> installedHash_{0};
    std::size_t partitionSize_ = 128;  // producer side, under producerMutex_
    bool prepared_ = false;            // producer side, under producerMutex_
};

}  // namespace bw::plugin
