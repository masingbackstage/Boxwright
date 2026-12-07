#pragma once
// Internal representation of an IrSlot (not part of the public API).
#include <cstddef>

#include "boxwright/dsp/convolver.hpp"
#include "pffft_raii.hpp"

namespace bw::dsp {

struct IrSlot::Impl {
    std::size_t length = 0;          // IR length in taps
    std::size_t partitionSize = 0;   // B: head length and tail partition length
    std::size_t numPartitions = 0;   // P = ceil((L - B) / B) for L > B, 0 otherwise
    detail::AlignedFloats headRev;   // headRev[q] = h[B - 1 - q], q = 0..B-1 (ARCHITECTURE.md §4.3)
    detail::AlignedFloats spectra;   // P spectra of 2B floats each, PFFFT unordered real format
    // Intrusive link used by CrossfadingConvolver when its fixed-size retire storage is full. Written only by
    // the audio thread while the slot is retired, read only by the producer after it took the chain.
    IrSlot* retireNext = nullptr;
};

} // namespace bw::dsp
