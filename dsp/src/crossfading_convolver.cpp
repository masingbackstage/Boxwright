#include <algorithm>
#include <atomic>
#include <memory>
#include <stdexcept>
#include <vector>

#include "boxwright/dsp/convolver.hpp"
#include "ir_slot_impl.hpp"
#include "pffft_raii.hpp"

// Slot life cycle (ARCHITECTURE.md §4.3, §4.4):
//   submit() -> inbox (SPSC, producer to audio) -> pending (audio; newest wins) -> incoming (fade running)
//   -> audible (fade finished) -> retired (audio to producer) -> popRetired() -> deleted by the producer.
// Ownership moves with each arrow. The audio thread never deletes a slot and never allocates. Retirement has
// three levels, all lock-free: the SPSC queue (16), a fixed array of 8 atomic entries, then an intrusive LIFO
// through IrSlot::Impl::retireNext. The last level makes retirement unconditional, so a swap never has to wait
// for the producer to pop, and the total capacity is bounded only by the number of live slots.

namespace bw::dsp {

namespace {
constexpr std::size_t kOverflowSlots = 8;
} // namespace

struct CrossfadingConvolver::Impl {
    // Audio-thread state (touched only by process, installNow and reset).
    PartitionedConvolver conv[2];
    std::size_t cur = 0;            // convolver whose slot is audible (the outgoing one during a fade)
    IrSlot* audible = nullptr;      // slot in conv[cur]; nullptr is silence
    IrSlot* incoming = nullptr;     // slot in conv[1 - cur] while a fade runs
    IrSlot* pending = nullptr;      // newest slot waiting for the current fade to end (latest wins)
    bool fading = false;
    std::size_t fadePos = 0;        // samples already output by the current fade
    std::size_t fadeLen = 1024;
    std::size_t maxBlock = 0;
    std::vector<float> bufA;        // outgoing and incoming convolver outputs during a fade
    std::vector<float> bufB;

    // Producer-side configuration, written by prepare() and read by submit().
    bool prepared = false;
    std::size_t maxIrLength = 0;
    std::size_t partitionSize = 128;

    // Channels between the threads.
    SpscQueue<IrSlot*, 16> inbox;                          // producer to audio
    SpscQueue<IrSlot*, 16> retired;                        // audio to producer, first level
    std::atomic<IrSlot*> overflow[kOverflowSlots]{};       // audio to producer, second level
    std::atomic<IrSlot*> chainHead{nullptr};               // audio to producer, last level
    IrSlot* producerChain = nullptr;                       // producer-only cursor into a taken chain

    // Published for the producer thread at the end of every process() call.
    std::atomic<const IrSlot*> audiblePublished{nullptr};
    std::atomic<bool> fadingPublished{false};
};

namespace {

using Impl = CrossfadingConvolver::Impl;

// Audio thread. Hands a slot to the producer. Never allocates, frees or blocks.
void retire(Impl& s, IrSlot* slot) noexcept {
    if (s.retired.push(slot)) return;
    for (auto& entry : s.overflow) {
        if (entry.load(std::memory_order_acquire) == nullptr) {
            entry.store(slot, std::memory_order_release);
            return;
        }
    }
    // Only the audio thread pushes, and the producer takes the whole list at once, so a CAS loop on the head is
    // enough. The link is written before the release CAS that publishes it.
    IrSlot* head = s.chainHead.load(std::memory_order_relaxed);
    do {
        slot->impl()->retireNext = head;
    } while (!s.chainHead.compare_exchange_weak(head, slot, std::memory_order_release, std::memory_order_relaxed));
}

// Audio thread. Moves every submitted slot into `pending`; each one it replaces is retired.
void drainInbox(Impl& s) noexcept {
    IrSlot* slot = nullptr;
    while (s.inbox.pop(slot)) {
        if (s.pending != nullptr) retire(s, s.pending);
        s.pending = slot;
    }
}

bool usable(const Impl& s, const IrSlot* slot) noexcept {
    return slot != nullptr && s.prepared && slot->length() <= s.maxIrLength &&
           slot->partitionSize() == s.partitionSize;
}

// Audio thread. Starts a fade to `pending` at the current sample. The incoming convolver has been running on the
// shared input all along, so its setSlot() is exact from this sample on.
void startFade(Impl& s) noexcept {
    s.incoming = s.pending;
    s.pending = nullptr;
    s.conv[1 - s.cur].setSlot(s.incoming);
    s.fading = true;
    s.fadePos = 0;
}

// Audio thread. The fade is complete: the incoming slot becomes audible and the outgoing one is retired.
void finishFade(Impl& s) noexcept {
    IrSlot* outgoing = s.audible;
    const std::size_t outIdx = s.cur;
    s.cur = 1 - s.cur;
    s.audible = s.incoming;
    s.incoming = nullptr;
    s.fading = false;
    s.fadePos = 0;
    // The idle convolver must not keep a pointer to a slot the producer may delete.
    s.conv[outIdx].setSlot(nullptr);
    if (outgoing != nullptr) retire(s, outgoing);
}

void publish(Impl& s) noexcept {
    s.audiblePublished.store(s.audible, std::memory_order_release);
    s.fadingPublished.store(s.fading, std::memory_order_release);
}

void deleteChain(IrSlot* link) {
    while (link != nullptr) {
        IrSlot* next = link->impl()->retireNext;   // read the link before the slot is deleted
        delete link;
        link = next;
    }
}

// Producer side, or after the audio thread has stopped: deletes every slot the convolver still owns.
void purge(Impl& s) {
    s.prepared = false;
    delete s.pending;
    delete s.audible;
    delete s.incoming;
    s.pending = nullptr;
    s.audible = nullptr;
    s.incoming = nullptr;
    s.fading = false;
    s.fadePos = 0;
    s.cur = 0;

    IrSlot* slot = nullptr;
    while (s.inbox.pop(slot)) delete slot;
    while (s.retired.pop(slot)) delete slot;
    for (auto& entry : s.overflow) delete entry.exchange(nullptr, std::memory_order_acq_rel);
    deleteChain(s.producerChain);
    s.producerChain = nullptr;
    deleteChain(s.chainHead.exchange(nullptr, std::memory_order_acquire));
    publish(s);
}

} // namespace

CrossfadingConvolver::CrossfadingConvolver() : impl_(std::make_unique<Impl>()) {}

CrossfadingConvolver::~CrossfadingConvolver() {
    purge(*impl_);
}

void CrossfadingConvolver::prepare(std::size_t maxIrLength, std::size_t maxBlockSize, std::size_t fadeLength,
                                   std::size_t partitionSize) {
    if (maxIrLength == 0 || maxBlockSize == 0) {
        throw std::invalid_argument("CrossfadingConvolver: maxIrLength and maxBlockSize must be >= 1");
    }
    Impl& s = *impl_;
    s.prepared = false;
    purge(s);
    s.conv[0].prepare(maxIrLength, partitionSize, maxBlockSize);   // validates partitionSize
    s.conv[1].prepare(maxIrLength, partitionSize, maxBlockSize);
    s.fadeLen = std::max<std::size_t>(fadeLength, 1);
    s.maxBlock = maxBlockSize;
    s.bufA.assign(maxBlockSize, 0.0f);
    s.bufB.assign(maxBlockSize, 0.0f);
    s.maxIrLength = maxIrLength;
    s.partitionSize = partitionSize;
    s.prepared = true;
}

bool CrossfadingConvolver::submit(IrSlot* slot) {
    Impl& s = *impl_;
    if (!usable(s, slot)) return false;
    return s.inbox.push(slot);
}

bool CrossfadingConvolver::popRetired(IrSlot*& slot) {
    Impl& s = *impl_;
    if (s.retired.pop(slot)) return true;
    for (auto& entry : s.overflow) {
        if (entry.load(std::memory_order_acquire) != nullptr) {
            if (IrSlot* taken = entry.exchange(nullptr, std::memory_order_acq_rel)) {
                slot = taken;
                return true;
            }
        }
    }
    if (s.producerChain == nullptr) s.producerChain = s.chainHead.exchange(nullptr, std::memory_order_acquire);
    if (s.producerChain != nullptr) {
        slot = s.producerChain;
        s.producerChain = slot->impl()->retireNext;   // read before the caller may delete the slot
        return true;
    }
    return false;
}

void CrossfadingConvolver::process(const float* in, float* out, std::size_t n) {
    Impl& s = *impl_;
    if (!s.prepared) {
        std::fill(out, out + n, 0.0f);
        return;
    }
    // Block start: the newest submitted slot is picked up here. If no fade is running it starts at this block's
    // first sample; otherwise it waits in `pending` until the current fade ends.
    drainInbox(s);
    if (!s.fading && s.pending != nullptr) startFade(s);

    std::size_t done = 0;
    while (done < n) {
        if (!s.fading) {
            // Steady state: only the audible convolver produces output. The idle one keeps its input history
            // warm, so the next swap is exact from its first sample.
            s.conv[s.cur].process(in + done, out + done, n - done);
            s.conv[1 - s.cur].updateHistory(in + done, n - done);
            break;
        }
        // Sample t of a fade outputs (1 - g)·old + g·new with g = t / fadeLen, so the ramp is evaluated per sample
        // and a fade can end in the middle of a block. Segments are capped by the scratch size.
        const std::size_t seg = std::min({n - done, s.fadeLen - s.fadePos, s.maxBlock});
        s.conv[s.cur].process(in + done, s.bufA.data(), seg);
        s.conv[1 - s.cur].process(in + done, s.bufB.data(), seg);
        for (std::size_t i = 0; i < seg; ++i) {
            const float g = static_cast<float>(s.fadePos + i) / static_cast<float>(s.fadeLen);
            out[done + i] = (1.0f - g) * s.bufA[i] + g * s.bufB[i];
        }
        s.fadePos += seg;
        done += seg;
        if (s.fadePos == s.fadeLen) {
            finishFade(s);
            // A slot that arrived mid-fade starts exactly when that fade ends, at the next sample to output.
            if (s.pending != nullptr) startFade(s);
        }
    }
    publish(s);
}

void CrossfadingConvolver::installNow(IrSlot* slot) {
    Impl& s = *impl_;
    if (slot == nullptr) return;
    // Slots already in the inbox were submitted earlier, so this install must win over them.
    drainInbox(s);
    if (!usable(s, slot)) {
        retire(s, slot);
        return;
    }
    if (s.pending != nullptr) retire(s, s.pending);
    s.pending = slot;
}

bool CrossfadingConvolver::isFading() const {
    return impl_->fadingPublished.load(std::memory_order_acquire);
}

const IrSlot* CrossfadingConvolver::activeSlot() const {
    return impl_->audiblePublished.load(std::memory_order_acquire);
}

void CrossfadingConvolver::reset() {
    Impl& s = *impl_;
    if (!s.prepared) return;
    s.conv[0].reset();
    s.conv[1].reset();
}

} // namespace bw::dsp
