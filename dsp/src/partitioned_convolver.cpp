#include <algorithm>
#include <stdexcept>
#include <vector>

#include "boxwright/dsp/convolver.hpp"
#include "ir_slot_impl.hpp"
#include "pffft_raii.hpp"

// Algorithm (ARCHITECTURE.md §4.3). Block k covers samples [kB, kB + B). Its window is w_k = [x_{k-1} | x_k]
// (2B samples), and W_k = FFT(w_k) enters a delay line of P_max spectra. Tail partition p holds taps
// [B(p+1), B(p+2)); its spectrum T_p is the FFT of those B taps zero-padded to 2B. The tail of block k+1 is
//     tail[i] = sum_p (w_{k-p} (*) t_p)[B + i],   i = 0..B-1,
// where (*) is a circular convolution of length 2B. For indices B..2B-1 a B-tap partition never wraps, so the
// circular result equals the linear one. In the frequency domain the sum is a pointwise product accumulated
// over p and followed by one inverse FFT. The tail of block k+1 needs only input up to the end of block k, so
// it is ready before block k+1 starts. The head is a per-sample FIR over the newest B inputs, so the output is
// zero-latency.

namespace bw::dsp {

struct PartitionedConvolver::Impl {
    std::size_t B = 0;          // partition size = head length
    std::size_t N = 0;          // FFT size 2B
    std::size_t pMax = 0;       // delay-line depth: tail partitions the prepared capacity needs
    std::size_t ringCap = 1;    // delay-line slots, max(pMax, 1)
    std::size_t newest = 0;     // delay-line slot of the most recent window spectrum W_k
    std::size_t fill = 0;       // samples of the current block already consumed, 0..B-1
    std::size_t pUsed = 0;      // tail partitions of the current slot, <= pMax
    float invN = 1.0f;          // scaling for zconvolve: unscaled forward and inverse FFTs give N * (circular conv)
    bool prepared = false;

    const float* head = nullptr;     // current slot's head coefficients (headRev), nullptr for silence
    const float* spectra = nullptr;  // current slot's partition spectra

    detail::PffftSetup setup;
    detail::AlignedFloats window;    // [x_{k-1} | x_k]
    detail::AlignedFloats ring;      // ringCap window spectra of N floats each
    detail::AlignedFloats acc;       // accumulated product spectrum
    detail::AlignedFloats timeBuf;   // inverse transform output
    detail::AlignedFloats work;      // PFFFT work area
    std::vector<float> tail;         // tail output of the current block, B samples
};

namespace {

bool isValidPartitionSize(std::size_t b) noexcept {
    return b >= 16 && (b & (b - 1)) == 0;
}

// Head dot product sum_q h[q] * w[q] with eight independent accumulators reduced in a fixed order, so the
// result does not depend on how the compiler vectorises the loop (MODEL §11.5 determinism; ARCHITECTURE §6).
float headDot(const float* h, const float* w, std::size_t b) noexcept {
    float a0 = 0.0f, a1 = 0.0f, a2 = 0.0f, a3 = 0.0f, a4 = 0.0f, a5 = 0.0f, a6 = 0.0f, a7 = 0.0f;
    for (std::size_t q = 0; q < b; q += 8) {
        a0 += h[q + 0] * w[q + 0];
        a1 += h[q + 1] * w[q + 1];
        a2 += h[q + 2] * w[q + 2];
        a3 += h[q + 3] * w[q + 3];
        a4 += h[q + 4] * w[q + 4];
        a5 += h[q + 5] * w[q + 5];
        a6 += h[q + 6] * w[q + 6];
        a7 += h[q + 7] * w[q + 7];
    }
    return ((a0 + a1) + (a2 + a3)) + ((a4 + a5) + (a6 + a7));
}

// Recomputes the tail of the block in progress from the delay line and the current slot. It uses completed
// blocks only, so calling it at any position inside the block gives the same tail for that block.
void computeTail(PartitionedConvolver::Impl& s) noexcept {
    if (s.pUsed == 0) {
        std::fill(s.tail.begin(), s.tail.end(), 0.0f);
        return;
    }
    float* acc = s.acc.data();
    std::fill(acc, acc + s.N, 0.0f);
    std::size_t idx = s.newest;
    for (std::size_t p = 0; p < s.pUsed; ++p) {
        pffft_zconvolve_accumulate(s.setup.get(), s.ring.data() + idx * s.N, s.spectra + p * s.N, acc, s.invN);
        idx = (idx == 0) ? s.ringCap - 1 : idx - 1;
    }
    pffft_transform(s.setup.get(), acc, s.timeBuf.data(), s.work.data(), PFFFT_BACKWARD);
    std::copy(s.timeBuf.data() + s.B, s.timeBuf.data() + 2 * s.B, s.tail.begin());
}

// Completes the current block k. Pushes W_k = FFT([x_{k-1} | x_k]) into the delay line (only when the prepared
// capacity has a tail), optionally computes the tail of block k+1, and moves x_k into the first half of the window.
// An idle convolver calls this with withTail = false: its history stays exact, and the tail is recomputed
// when it becomes active (setSlot).
void finishBlock(PartitionedConvolver::Impl& s, bool withTail) noexcept {
    if (s.pMax > 0) {
        const std::size_t next = (s.newest + 1) % s.ringCap;
        pffft_transform(s.setup.get(), s.window.data(), s.ring.data() + next * s.N, s.work.data(), PFFFT_FORWARD);
        s.newest = next;
    }
    if (withTail) computeTail(s);
    float* w = s.window.data();
    std::copy(w + s.B, w + 2 * s.B, w);
    s.fill = 0;
}

} // namespace

PartitionedConvolver::PartitionedConvolver() : impl_(std::make_unique<Impl>()) {}

PartitionedConvolver::~PartitionedConvolver() = default;

void PartitionedConvolver::prepare(std::size_t maxIrLength, std::size_t partitionSize, std::size_t maxBlockSize) {
    if (!isValidPartitionSize(partitionSize)) {
        throw std::invalid_argument("PartitionedConvolver: partition size must be a power of two >= 16");
    }
    if (maxIrLength == 0 || maxBlockSize == 0) {
        throw std::invalid_argument("PartitionedConvolver: maxIrLength and maxBlockSize must be >= 1");
    }
    Impl& s = *impl_;
    s.prepared = false;
    s.B = partitionSize;
    s.N = 2 * partitionSize;
    s.pMax = (maxIrLength - 1) / partitionSize;   // ceil((maxIrLength - B) / B), 0 when maxIrLength <= B
    s.ringCap = std::max<std::size_t>(s.pMax, 1);
    s.setup = detail::PffftSetup(s.N);
    s.window = detail::AlignedFloats(s.N);
    s.ring = detail::AlignedFloats(s.ringCap * s.N);
    s.acc = detail::AlignedFloats(s.N);
    s.timeBuf = detail::AlignedFloats(s.N);
    s.work = detail::AlignedFloats(s.N);
    s.tail.assign(s.B, 0.0f);
    s.invN = 1.0f / static_cast<float>(s.N);
    s.newest = 0;
    s.fill = 0;
    s.pUsed = 0;
    s.head = nullptr;
    s.spectra = nullptr;
    s.prepared = true;
}

void PartitionedConvolver::setSlot(const IrSlot* slot) {
    Impl& s = *impl_;
    if (!s.prepared) return;
    if (slot != nullptr && slot->partitionSize() != s.B) slot = nullptr;
    if (slot != nullptr) {
        const IrSlot::Impl* si = slot->impl();
        s.head = si->headRev.data();
        s.spectra = si->spectra.data();
        s.pUsed = std::min(si->numPartitions, s.pMax);
    } else {
        s.head = nullptr;
        s.spectra = nullptr;
        s.pUsed = 0;
    }
    // The block in progress keeps its place; its tail is recomputed from the (already warm) delay line.
    computeTail(s);
}

void PartitionedConvolver::reset() {
    Impl& s = *impl_;
    if (!s.prepared) return;
    std::fill(s.window.data(), s.window.data() + s.N, 0.0f);
    std::fill(s.ring.data(), s.ring.data() + s.ringCap * s.N, 0.0f);
    std::fill(s.tail.begin(), s.tail.end(), 0.0f);
}

void PartitionedConvolver::process(const float* in, float* out, std::size_t n) {
    Impl& s = *impl_;
    if (!s.prepared) {
        std::fill(out, out + n, 0.0f);
        return;
    }
    const std::size_t B = s.B;
    float* w = s.window.data();
    for (std::size_t i = 0; i < n; ++i) {
        const float x = in[i];   // read before out[i] is written: in and out may alias
        w[B + s.fill] = x;
        // Head: out = sum_m h[m] x[n - m] over m < B. With headRev[q] = h[B-1-q] this is a dot product with
        // the window starting at fill + 1.
        const float head = s.head != nullptr ? headDot(s.head, w + s.fill + 1, B) : 0.0f;
        out[i] = head + s.tail[s.fill];
        if (++s.fill == B) finishBlock(s, true);
    }
}

void PartitionedConvolver::updateHistory(const float* in, std::size_t n) {
    Impl& s = *impl_;
    if (!s.prepared) return;
    const std::size_t B = s.B;
    float* w = s.window.data();
    for (std::size_t i = 0; i < n; ++i) {
        w[B + s.fill] = in[i];
        if (++s.fill == B) finishBlock(s, false);
    }
}

} // namespace bw::dsp
