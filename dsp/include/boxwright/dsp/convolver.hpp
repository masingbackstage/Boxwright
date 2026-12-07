#pragma once
// Zero-latency non-uniform partitioned convolution with sample-accurate crossfaded IR swaps.
// ARCHITECTURE.md §4.3. Real-time contract: process() never allocates, frees, locks or waits.
#include <atomic>
#include <cstddef>
#include <memory>
#include <vector>

namespace bw::dsp {

// A fully prepared IR: time-domain head + frequency-domain partitions of the tail, allocated on a
// non-audio thread. Immutable after preparation.
class IrSlot {
public:
    // Prepares partitions for `ir` (any length ≥ 1). headLength = partition size B (power of two).
    IrSlot(const float* ir, std::size_t length, std::size_t partitionSize = 128);
    ~IrSlot();
    std::size_t length() const;
    std::size_t partitionSize() const;
    uint64_t tag = 0;   // caller-defined (e.g. config hash / generation)
    struct Impl;
    Impl* impl() const { return impl_; }
private:
    Impl* impl_;
};

// Single-channel convolution engine for one prepared slot: FIR head (B taps, direct form) +
// uniformly partitioned overlap-save tail with frequency-domain delay line. Zero latency.
// State buffers are sized in prepare() for the max IR length and max block size.
class PartitionedConvolver {
public:
    PartitionedConvolver();
    ~PartitionedConvolver();
    void prepare(std::size_t maxIrLength, std::size_t partitionSize, std::size_t maxBlockSize); // allocates
    void setSlot(const IrSlot* slot);   // RT-safe: pointer swap + state reset (no allocation)
    void reset();                       // RT-safe: clears history
    // out[i] = (in * ir)[i]; in and out may alias. RT-safe.
    void process(const float* in, float* out, std::size_t n);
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

// Crossfading convolver: owns two PartitionedConvolvers (active, incoming). New slots arrive via
// submit() from the producer thread; the audio thread picks the latest at the start of process()
// and crossfades linearly over `fadeLength` samples. A slot arriving mid-fade is held (latest wins)
// and starts when the current fade ends. Retired slots are returned through retired() for the
// producer to delete. Deterministic: swap points depend only on the sample stream position.
class CrossfadingConvolver {
public:
    CrossfadingConvolver();
    ~CrossfadingConvolver();
    void prepare(std::size_t maxIrLength, std::size_t maxBlockSize, std::size_t fadeLength = 1024,
                 std::size_t partitionSize = 128);
    // Producer side (non-audio thread). Ownership passes to the convolver. Returns false if queue full.
    bool submit(IrSlot* slot);
    // Producer side: collect slots the audio thread no longer uses (delete them there).
    bool popRetired(IrSlot*& slot);
    // Audio side. Mono; call once per channel instance. RT-safe.
    void process(const float* in, float* out, std::size_t n);
    // Audio side, for offline mode: install immediately WITH crossfade starting now (same as submit +
    // process pickup, but callable from the audio thread itself without the queue).
    void installNow(IrSlot* slot);
    bool isFading() const;
    const IrSlot* activeSlot() const;
    void reset();
    struct Impl;
private:
    std::unique_ptr<Impl> impl_;
};

} // namespace bw::dsp
