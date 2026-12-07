#include <atomic>
#include <memory>
#include <stdexcept>

#include "boxwright/dsp/convolver.hpp"
#include "ir_slot_impl.hpp"
#include "pffft_raii.hpp"

namespace bw::dsp {

namespace {

std::atomic<std::size_t> g_liveIrSlots{0};

// Partitions are FFTs of size 2B (PFFFT needs >= 32). The head FIR accumulates in groups of eight, so B must
// be a multiple of eight; a power of two >= 16 satisfies both.
bool isValidPartitionSize(std::size_t b) noexcept {
    return b >= 16 && (b & (b - 1)) == 0;
}

} // namespace

IrSlot::IrSlot(const float* ir, std::size_t length, std::size_t partitionSize) {
    if (ir == nullptr || length == 0) throw std::invalid_argument("IrSlot: needs a non-empty IR");
    if (!isValidPartitionSize(partitionSize)) {
        throw std::invalid_argument("IrSlot: partition size must be a power of two >= 16");
    }

    const std::size_t B = partitionSize;
    const std::size_t N = 2 * B;
    auto impl = std::make_unique<Impl>();
    impl->length = length;
    impl->partitionSize = B;
    // ceil((L - B) / B) for L > B, and (L - 1) / B gives the same value; it is 0 when L <= B.
    impl->numPartitions = (length - 1) / B;

    // Head, reversed so that the per-sample FIR is a dot product with the window (see partitioned_convolver.cpp).
    impl->headRev = detail::AlignedFloats(B);
    float* headRev = impl->headRev.data();
    for (std::size_t q = 0; q < B; ++q) {
        const std::size_t m = B - 1 - q;   // tap index of this head coefficient
        headRev[q] = m < length ? ir[m] : 0.0f;
    }

    // Tail partition p holds taps [B(p+1), B(p+2)), zero-padded to the FFT size 2B.
    const std::size_t P = impl->numPartitions;
    impl->spectra = detail::AlignedFloats(P * N);
    if (P > 0) {
        detail::PffftSetup setup(N);
        detail::AlignedFloats frame(N);
        detail::AlignedFloats work(N);
        for (std::size_t p = 0; p < P; ++p) {
            float* f = frame.data();
            for (std::size_t j = 0; j < N; ++j) {
                const std::size_t tap = B * (p + 1) + j;
                f[j] = (j < B && tap < length) ? ir[tap] : 0.0f;
            }
            pffft_transform(setup.get(), f, impl->spectra.data() + p * N, work.data(), PFFFT_FORWARD);
        }
    }

    impl_ = impl.release();
    g_liveIrSlots.fetch_add(1, std::memory_order_relaxed);
}

IrSlot::~IrSlot() {
    delete impl_;
    g_liveIrSlots.fetch_sub(1, std::memory_order_relaxed);
}

std::size_t IrSlot::length() const {
    return impl_->length;
}

std::size_t IrSlot::partitionSize() const {
    return impl_->partitionSize;
}

namespace detail {
std::size_t liveIrSlots() noexcept {
    return g_liveIrSlots.load(std::memory_order_relaxed);
}
} // namespace detail

} // namespace bw::dsp
