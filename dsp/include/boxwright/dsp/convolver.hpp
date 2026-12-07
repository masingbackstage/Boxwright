#pragma once
// Zero-latency non-uniform partitioned convolution with sample-accurate crossfaded IR swaps.
// ARCHITECTURE.md §4.3 and §4.4. Real-time contract: process() never allocates, frees, locks or waits.
//
// Additions to the original signatures (all additive): IrSlot copy operations are deleted (the class owns
// a raw pointer), PartitionedConvolver::updateHistory() keeps an idle convolver warm, and
// detail::liveIrSlots() is a diagnostic for the leak tests.
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace bw::dsp {

// A fully prepared IR: time-domain head + frequency-domain partitions of the tail. Built on a non-audio
// thread; immutable afterwards except for `tag`.
class IrSlot {
public:
    // Prepares the partitions for `ir` (length >= 1). partitionSize = B is a power of two >= 16: the head is
    // the first B taps and the tail is split into partitions of B taps. Throws std::invalid_argument on bad
    // arguments and std::bad_alloc on allocation failure. Not RT-safe.
    IrSlot(const float* ir, std::size_t length, std::size_t partitionSize = 128);
    ~IrSlot();
    IrSlot(const IrSlot&) = delete;
    IrSlot& operator=(const IrSlot&) = delete;
    std::size_t length() const;
    std::size_t partitionSize() const;
    std::uint64_t tag = 0;   // caller-defined (e.g. config hash / generation)
    struct Impl;
    Impl* impl() const { return impl_; }
private:
    Impl* impl_;
};

namespace detail {
// Number of IrSlot objects currently alive. Diagnostic for the leak tests (not for production use).
std::size_t liveIrSlots() noexcept;
}

// Single-channel convolution engine for one prepared slot: direct-form FIR head (B taps) + uniformly
// partitioned overlap-save tail with a frequency-domain delay line. Zero latency: output sample n depends
// on input samples up to n only.
class PartitionedConvolver {
public:
    PartitionedConvolver();
    ~PartitionedConvolver();
    // Allocates. Must not run concurrently with process() (prepare before the audio thread starts).
    void prepare(std::size_t maxIrLength, std::size_t partitionSize, std::size_t maxBlockSize);
    // RT-safe. Swaps the IR; nullptr means silence. The convolver does not own the slot, which must stay alive
    // while it is set. The input history does not depend on the IR and is kept, so the new IR is exact from the
    // next sample on; the tail of the block in progress is recomputed from the delay line. A slot with another
    // partition size counts as nullptr. A slot longer than the prepared capacity B * (P_max + 1) taps is
    // truncated to whole partitions (CrossfadingConvolver never passes such a slot).
    void setSlot(const IrSlot* slot);
    // RT-safe. Clears the input history and the delay line; the IR is kept.
    void reset();
    // RT-safe. out[i] = (in * ir)[i] for any n; in and out may alias.
    void process(const float* in, float* out, std::size_t n);
    // RT-safe. Advances the input history exactly as process() does, without producing output.
    // CrossfadingConvolver uses it to keep an idle convolver warm.
    void updateHistory(const float* in, std::size_t n);
    struct Impl;
private:
    std::unique_ptr<Impl> impl_;
};

// Lock-free single-producer single-consumer pointer queue (fixed capacity, power of two).
template <typename T, std::size_t Capacity>
class SpscQueue {
    static_assert((Capacity & (Capacity - 1)) == 0, "Capacity must be a power of two");
public:
    bool push(T v) {
        const auto w = write_.load(std::memory_order_relaxed);
        if (w - read_.load(std::memory_order_acquire) == Capacity) return false;
        buf_[w & (Capacity - 1)] = v;
        write_.store(w + 1, std::memory_order_release);
        return true;
    }
    bool pop(T& v) {
        const auto r = read_.load(std::memory_order_relaxed);
        if (r == write_.load(std::memory_order_acquire)) return false;
        v = buf_[r & (Capacity - 1)];
        read_.store(r + 1, std::memory_order_release);
        return true;
    }
private:
    T buf_[Capacity]{};
    std::atomic<std::size_t> write_{0}, read_{0};
};

// Crossfading convolver: owns two PartitionedConvolvers (outgoing and incoming). Slots arrive through submit()
// from the producer thread; process() picks up the newest one at the first sample of its block and crossfades
// linearly over `fadeLength` samples. Fade sample t (0 <= t < fadeLength) outputs (1 - g)·old + g·new with
// g = t / fadeLength; from sample fadeLength on, the output is the new slot. The first slot fades in from
// silence. A slot that arrives mid-fade is held (latest wins) and starts exactly when the current fade ends.
// Slots that are no longer used are handed back through popRetired(), and the producer deletes them.
// Deterministic: swap points depend only on the sample stream and on the submit/installNow calls made there.
class CrossfadingConvolver {
public:
    CrossfadingConvolver();
    ~CrossfadingConvolver();   // deletes every slot the convolver still owns (producer side)
    // Producer side, while the audio thread is not processing. Deletes the slots left from an earlier prepare().
    // fadeLength is clamped to >= 1. Slots must use the partitionSize given here.
    void prepare(std::size_t maxIrLength, std::size_t maxBlockSize, std::size_t fadeLength = 1024,
                 std::size_t partitionSize = 128);
    // Producer side. Ownership passes to the convolver only when this returns true. It returns false, and the
    // caller keeps the slot, if the queue is full, the slot is longer than maxIrLength, its partition size
    // differs, or the convolver is not prepared.
    bool submit(IrSlot* slot);
    // Producer side. Returns a slot the audio thread has finished with; the caller deletes it. Retirement never
    // blocks or allocates on the audio side, so any number of retired slots may wait here.
    bool popRetired(IrSlot*& slot);
    // Audio side. Mono; one instance per channel. RT-safe. in and out may alias.
    void process(const float* in, float* out, std::size_t n);
    // Audio side, offline mode (ARCHITECTURE.md §4.4): installs the slot with the same fade semantics, the fade
    // starting at the first sample of the next process() call. Call it on the audio thread between process()
    // calls; it does not go through the queue, and the newest slot wins over pending ones. Takes ownership
    // unconditionally: an unusable slot (wrong partition size, too long, not prepared) is retired. RT-safe.
    void installNow(IrSlot* slot);
    // Producer side: true while a fade runs, as of the end of the last process() call.
    bool isFading() const;
    // Producer side: the audible slot (the outgoing one during a fade), as of the end of the last process()
    // call; nullptr is silence. Pointers may be compared freely; dereference only a slot you have not popped.
    const IrSlot* activeSlot() const;
    // Audio side, RT-safe: clears both input histories. Slots and fade state are kept.
    void reset();
    struct Impl;
private:
    std::unique_ptr<Impl> impl_;
};

} // namespace bw::dsp
