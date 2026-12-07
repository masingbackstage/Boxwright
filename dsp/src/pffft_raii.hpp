#pragma once
// RAII wrappers for the PFFFT resources used by the convolver (ARCHITECTURE.md §4.3). Setups and buffers are
// created only in IrSlot construction and PartitionedConvolver::prepare(), which are not audio-thread calls.
// The audio path only uses the buffers it already owns.
#include <cstddef>
#include <cstring>
#include <new>

#include "pffft.h"

namespace bw::dsp::detail {

// A real-FFT setup of size n (a PFFFT-valid size: a power of two >= 32 here).
class PffftSetup {
public:
    PffftSetup() noexcept = default;
    explicit PffftSetup(std::size_t n) : setup_(create(n)) {}
    PffftSetup(PffftSetup&& other) noexcept : setup_(other.setup_) { other.setup_ = nullptr; }
    PffftSetup& operator=(PffftSetup&& other) noexcept {
        if (this != &other) {
            destroy();
            setup_ = other.setup_;
            other.setup_ = nullptr;
        }
        return *this;
    }
    PffftSetup(const PffftSetup&) = delete;
    PffftSetup& operator=(const PffftSetup&) = delete;
    ~PffftSetup() { destroy(); }

    PFFFT_Setup* get() const noexcept { return setup_; }

private:
    // The size is validated by the callers, so a null setup means allocation failure.
    static PFFFT_Setup* create(std::size_t n) {
        PFFFT_Setup* setup = pffft_new_setup(static_cast<int>(n), PFFFT_REAL);
        if (setup == nullptr) throw std::bad_alloc();
        return setup;
    }
    void destroy() noexcept {
        if (setup_ != nullptr) pffft_destroy_setup(setup_);
        setup_ = nullptr;
    }

    PFFFT_Setup* setup_ = nullptr;
};

// Zero-filled float buffer with the 64-byte alignment that PFFFT requires for its input and output.
class AlignedFloats {
public:
    AlignedFloats() noexcept = default;
    explicit AlignedFloats(std::size_t count) : count_(count) {
        if (count == 0) return;
        data_ = static_cast<float*>(pffft_aligned_malloc(count * sizeof(float)));
        if (data_ == nullptr) throw std::bad_alloc();
        std::memset(data_, 0, count * sizeof(float));
    }
    AlignedFloats(AlignedFloats&& other) noexcept : data_(other.data_), count_(other.count_) {
        other.data_ = nullptr;
        other.count_ = 0;
    }
    AlignedFloats& operator=(AlignedFloats&& other) noexcept {
        if (this != &other) {
            release();
            data_ = other.data_;
            count_ = other.count_;
            other.data_ = nullptr;
            other.count_ = 0;
        }
        return *this;
    }
    AlignedFloats(const AlignedFloats&) = delete;
    AlignedFloats& operator=(const AlignedFloats&) = delete;
    ~AlignedFloats() { release(); }

    float* data() noexcept { return data_; }
    const float* data() const noexcept { return data_; }
    std::size_t size() const noexcept { return count_; }

private:
    void release() noexcept {
        pffft_aligned_free(data_);   // pffft_aligned_free(nullptr) is a no-op
        data_ = nullptr;
        count_ = 0;
    }

    float* data_ = nullptr;
    std::size_t count_ = 0;
};

} // namespace bw::dsp::detail
