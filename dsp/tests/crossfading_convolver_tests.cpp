// CrossfadingConvolver: fade shape, latest-wins, retirement and ownership, determinism, real-time allocation rules and a
// producer-thread stress run (ARCHITECTURE.md §4.3, §4.4). Tolerance: 1e-5 times the peak of the double-precision
// reference output.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

#include "boxwright/dsp/convolver.hpp"
#include "rt_alloc_hooks.hpp"
#include "test_support.hpp"

namespace {

using bw::dsp::CrossfadingConvolver;
using bw::dsp::IrSlot;
using bw::dsp::detail::liveIrSlots;
namespace t = bw::dsp::testing;

constexpr std::size_t kPartition = 128;
constexpr double kRelTol = 1e-5;

// A slot the test owns until it hands it to the convolver.
std::unique_ptr<IrSlot> makeSlot(const std::vector<float>& ir, std::size_t partition = kPartition) {
    return std::make_unique<IrSlot>(ir.data(), ir.size(), partition);
}

// Collects every slot the audio side has retired so far. The caller owns the result.
std::vector<IrSlot*> drainRetired(CrossfadingConvolver& cf) {
    std::vector<IrSlot*> slots;
    IrSlot* slot = nullptr;
    while (cf.popRetired(slot)) slots.push_back(slot);
    return slots;
}

bool contains(const std::vector<IrSlot*>& slots, const IrSlot* wanted) {
    return std::find(slots.begin(), slots.end(), wanted) != slots.end();
}

// Adds the allocations and frees counted inside `scope` to `total`. Reading the counters allocates nothing.
void tally(const t::CountingScope& scope, t::AllocCounts& total) noexcept {
    const t::AllocCounts c = scope.counts();
    total.allocations += c.allocations;
    total.frees += c.frees;
}

// Slots arrive at fixed sample positions (0, 1000 and 2000). Returns the whole output; the convolver is destroyed
// inside, and everything it retired is deleted here.
std::vector<float> runScenario(bool viaInstall) {
    constexpr std::size_t kBlock = 100;
    const std::vector<float> irA = t::noise(700, 161);
    const std::vector<float> irB = t::noise(300, 162);
    const std::vector<float> irC = t::noise(900, 163);
    const std::vector<float> x = t::noise(3000, 164);
    std::vector<float> out(x.size(), 0.0f);
    CrossfadingConvolver cf;
    cf.prepare(1024, kBlock, 256, kPartition);
    for (std::size_t pos = 0; pos < x.size(); pos += kBlock) {
        const std::vector<float>* next = nullptr;
        if (pos == 0) next = &irA;
        if (pos == 1000) next = &irB;
        if (pos == 2000) next = &irC;
        if (next != nullptr) {
            auto slot = makeSlot(*next);
            IrSlot* raw = slot.get();
            if (viaInstall) {
                cf.installNow(raw);
            } else {
                REQUIRE(cf.submit(raw));
            }
            slot.release();
        }
        cf.process(x.data() + pos, out.data() + pos, kBlock);
    }
    for (IrSlot* slot : drainRetired(cf)) delete slot;
    return out;
}

} // namespace

TEST_CASE("CrossfadingConvolver fades sample-accurately from silence and between slots", "[dsp][crossfade]") {
    constexpr std::size_t kFade = 256;
    constexpr std::size_t kBlock = 100;
    constexpr std::size_t kSwap = 1000;   // a block boundary, after the first fade has finished
    const std::vector<float> irA = t::noise(700, 101);
    const std::vector<float> irB = t::noise(300, 102);
    const std::vector<float> x = t::noise(3000, 103);
    const std::vector<double> refA = t::directConvolution(irA, x);
    const std::vector<double> refB = t::directConvolution(irB, x);
    std::vector<double> expected(x.size());
    for (std::size_t n = 0; n < x.size(); ++n) {
        expected[n] = n < kSwap ? t::rampedSample(0.0, refA[n], n, 0, kFade)
                                : t::rampedSample(refA[n], refB[n], n, kSwap, kFade);
    }
    const double tol = kRelTol * t::peakAbs(expected);

    CrossfadingConvolver cf;
    cf.prepare(1024, kBlock, kFade, kPartition);
    auto slotA = makeSlot(irA);
    auto slotB = makeSlot(irB);
    IrSlot* rawA = slotA.get();
    IrSlot* rawB = slotB.get();
    REQUIRE(cf.submit(rawA));
    slotA.release();

    std::vector<float> out(x.size(), 0.0f);
    for (std::size_t pos = 0; pos < x.size(); pos += kBlock) {
        if (pos == kSwap) {
            REQUIRE(cf.submit(rawB));
            slotB.release();
        }
        cf.process(x.data() + pos, out.data() + pos, kBlock);
        if (pos + kBlock == 300) {   // the first fade ended at sample 256, inside this block
            CHECK_FALSE(cf.isFading());
            CHECK(cf.activeSlot() == rawA);
        }
        if (pos + kBlock == 1200) {  // the fade to B runs from 1000 to 1256
            CHECK(cf.isFading());
            CHECK(cf.activeSlot() == rawA);
        }
    }
    CHECK(t::maxAbsError(out, expected) < tol);
    CHECK_FALSE(cf.isFading());
    CHECK(cf.activeSlot() == rawB);
}

TEST_CASE("A slot submitted mid-fade starts exactly when the running fade ends", "[dsp][crossfade]") {
    constexpr std::size_t kFade = 250;
    constexpr std::size_t kBlock = 100;
    const std::vector<float> irA = t::noise(400, 111);
    const std::vector<float> irB = t::noise(400, 112);
    const std::vector<float> x = t::noise(1000, 113);
    const std::vector<double> refA = t::directConvolution(irA, x);
    const std::vector<double> refB = t::directConvolution(irB, x);
    std::vector<double> expected(x.size());
    for (std::size_t n = 0; n < x.size(); ++n) {
        // The first fade runs over 0..249, so B must start at sample 250, inside the third block.
        expected[n] = n < kFade ? t::rampedSample(0.0, refA[n], n, 0, kFade)
                                : t::rampedSample(refA[n], refB[n], n, kFade, kFade);
    }
    const double tol = kRelTol * t::peakAbs(expected);

    CrossfadingConvolver cf;
    cf.prepare(1024, kBlock, kFade, kPartition);
    auto slotA = makeSlot(irA);
    auto slotB = makeSlot(irB);
    IrSlot* rawB = slotB.get();
    REQUIRE(cf.submit(slotA.get()));
    slotA.release();

    std::vector<float> out(x.size(), 0.0f);
    for (std::size_t pos = 0; pos < x.size(); pos += kBlock) {
        if (pos == kBlock) {   // during the first fade
            REQUIRE(cf.submit(rawB));
            slotB.release();
        }
        cf.process(x.data() + pos, out.data() + pos, kBlock);
    }
    CHECK(t::maxAbsError(out, expected) < tol);
    CHECK(cf.activeSlot() == rawB);
}

TEST_CASE("Latest wins: with two slots queued behind a fade, only the newest is heard", "[dsp][crossfade]") {
    constexpr std::size_t kFade = 200;
    constexpr std::size_t kBlock = 100;
    const std::vector<float> irA = t::noise(500, 121);
    const std::vector<float> irB = t::noise(500, 122);
    const std::vector<float> irC = t::noise(500, 123);
    const std::vector<float> x = t::noise(1000, 124);
    const std::vector<double> refA = t::directConvolution(irA, x);
    const std::vector<double> refC = t::directConvolution(irC, x);
    std::vector<double> expected(x.size());
    for (std::size_t n = 0; n < x.size(); ++n) {
        // A fades in over 0..199. B and C arrive during that fade and C replaces B, so A -> C runs over 200..399.
        expected[n] = n < kFade ? t::rampedSample(0.0, refA[n], n, 0, kFade)
                                : t::rampedSample(refA[n], refC[n], n, kFade, kFade);
    }
    const double tol = kRelTol * t::peakAbs(expected);

    CrossfadingConvolver cf;
    cf.prepare(1024, kBlock, kFade, kPartition);
    auto slotA = makeSlot(irA);
    auto slotB = makeSlot(irB);
    auto slotC = makeSlot(irC);
    IrSlot* rawA = slotA.get();
    IrSlot* rawB = slotB.get();
    IrSlot* rawC = slotC.get();
    REQUIRE(cf.submit(rawA));
    slotA.release();

    std::vector<float> out(x.size(), 0.0f);
    for (std::size_t pos = 0; pos < x.size(); pos += kBlock) {
        if (pos == kBlock) {
            REQUIRE(cf.submit(rawB));
            slotB.release();
            REQUIRE(cf.submit(rawC));
            slotC.release();
        }
        cf.process(x.data() + pos, out.data() + pos, kBlock);
    }
    CHECK(t::maxAbsError(out, expected) < tol);
    CHECK(cf.activeSlot() == rawC);

    const std::vector<IrSlot*> retired = drainRetired(cf);
    CHECK(retired.size() == 2);
    CHECK(contains(retired, rawA));   // retired when the A -> C fade ended
    CHECK(contains(retired, rawB));   // replaced in the pending position before it ever played
    CHECK_FALSE(contains(retired, rawC));
    for (IrSlot* slot : retired) delete slot;
}

TEST_CASE("Every retired slot comes back exactly once and nothing leaks", "[dsp][crossfade]") {
    const std::size_t base = liveIrSlots();
    {
        constexpr std::size_t kBlock = 32;
        CrossfadingConvolver cf;
        cf.prepare(64, kBlock, kBlock, kPartition);   // a one-block fade: each slot is audible at the block end
        const std::vector<float> x = t::noise(kBlock, 131);
        std::vector<float> out(kBlock, 0.0f);
        std::vector<IrSlot*> submitted;
        for (std::size_t k = 0; k < 12; ++k) {
            auto slot = makeSlot(t::noise(64, static_cast<std::uint32_t>(200 + k)));
            IrSlot* raw = slot.get();
            REQUIRE(cf.submit(raw));
            slot.release();
            submitted.push_back(raw);
            cf.process(x.data(), out.data(), kBlock);
        }
        const std::vector<IrSlot*> retired = drainRetired(cf);
        REQUIRE(retired.size() == 11);
        for (std::size_t k = 0; k < 11; ++k) {
            CAPTURE(k);
            CHECK(std::count(retired.begin(), retired.end(), submitted[k]) == 1);
        }
        CHECK(cf.activeSlot() == submitted[11]);
        for (IrSlot* slot : retired) delete slot;
    }   // the convolver deletes the slot that is still audible
    CHECK(liveIrSlots() == base);
}

TEST_CASE("Retirement holds more slots than the queues do, without blocking", "[dsp][crossfade]") {
    const std::size_t base = liveIrSlots();
    constexpr std::size_t kBlock = 16;
    constexpr std::size_t kSlots = 40;   // more than the 16-entry queue and the 8 overflow entries together
    std::vector<IrSlot*> submitted;
    std::vector<IrSlot*> retired;
    {
        CrossfadingConvolver cf;
        cf.prepare(16, kBlock, 1, kPartition);   // a one-sample fade: each slot is audible at the next block
        const std::vector<float> x = t::noise(kBlock, 141);
        std::vector<float> out(kBlock, 0.0f);
        for (std::size_t k = 0; k < kSlots; ++k) {
            auto slot = makeSlot(t::noise(16, static_cast<std::uint32_t>(300 + k)));
            IrSlot* raw = slot.get();
            REQUIRE(cf.submit(raw));
            slot.release();
            submitted.push_back(raw);
            cf.process(x.data(), out.data(), kBlock);
        }
        retired = drainRetired(cf);
        CHECK(retired.size() == kSlots - 1);
        const std::set<const IrSlot*> distinct(retired.begin(), retired.end());
        CHECK(distinct.size() == retired.size());
        for (std::size_t k = 0; k + 1 < kSlots; ++k) {
            CAPTURE(k);
            CHECK(contains(retired, submitted[k]));
        }
        CHECK(cf.activeSlot() == submitted.back());
        for (IrSlot* slot : retired) delete slot;
    }
    CHECK(liveIrSlots() == base);
}

TEST_CASE("Unusable slots are refused or retired, never leaked", "[dsp][crossfade]") {
    const std::size_t base = liveIrSlots();
    {
        const std::vector<float> ir = t::noise(300, 151);
        CrossfadingConvolver cf;
        CHECK(cf.activeSlot() == nullptr);
        CHECK_FALSE(cf.isFading());

        IrSlot beforePrepare(ir.data(), ir.size(), kPartition);
        CHECK_FALSE(cf.submit(&beforePrepare));   // not prepared yet

        cf.prepare(256, 64, 64, kPartition);
        IrSlot tooLong(ir.data(), ir.size(), kPartition);   // 300 taps > 256
        IrSlot otherPartition(ir.data(), 200, 64);          // partition 64 != 128
        CHECK_FALSE(cf.submit(&tooLong));
        CHECK_FALSE(cf.submit(&otherPartition));
        CHECK(drainRetired(cf).empty());
        CHECK_THROWS_AS(cf.prepare(0, 64), std::invalid_argument);

        // installNow takes ownership even of an unusable slot: it comes back through popRetired.
        IrSlot* installed = new IrSlot(ir.data(), 200, 64);
        cf.installNow(installed);
        const std::vector<IrSlot*> retired = drainRetired(cf);
        CHECK(retired.size() == 1);
        CHECK(contains(retired, installed));
        for (IrSlot* slot : retired) delete slot;
    }
    CHECK(liveIrSlots() == base);
}

TEST_CASE("Crossfading output is deterministic and installNow matches submit bit for bit", "[dsp][crossfade]") {
    const std::vector<float> first = runScenario(false);
    const std::vector<float> second = runScenario(false);
    const std::vector<float> installed = runScenario(true);
    CHECK(std::memcmp(first.data(), second.data(), first.size() * sizeof(float)) == 0);
    CHECK(std::memcmp(first.data(), installed.data(), first.size() * sizeof(float)) == 0);
}

TEST_CASE("The allocation counter sees heap traffic, so a zero count means something", "[dsp][crossfade][rt]") {
    // Control for the zero-allocation test below: a deliberate allocation and free must be counted.
    t::AllocCounts counted;
    {
        int* volatile sink = nullptr;
        t::CountingScope scope;
        sink = new int[64];
        delete[] sink;
        counted = scope.counts();
    }
    CHECK(counted.allocations >= 1);
    CHECK(counted.frees >= 1);
}

TEST_CASE("process, installNow and reset neither allocate nor free", "[dsp][crossfade][rt]") {
    constexpr std::size_t kBlock = 64;
    constexpr std::size_t kBlocks = 4000;
    constexpr std::size_t kSwapEvery = 25;
    const std::size_t base = liveIrSlots();
    const std::vector<float> x = t::noise(kBlock * kBlocks, 171);
    std::vector<float> out(x.size(), 0.0f);
    t::AllocCounts total;
    std::size_t swaps = 0;
    {
        CrossfadingConvolver cf;
        cf.prepare(1024, kBlock, 256, kPartition);
        for (std::size_t k = 0; k < kBlocks; ++k) {
            const std::size_t pos = k * kBlock;
            if (k > 0 && k % kSwapEvery == 0) {
                // Building a slot allocates, so it happens on the producer side, outside the counted scopes.
                auto slot = makeSlot(t::noise(1024, static_cast<std::uint32_t>(1000 + k)));
                IrSlot* raw = slot.get();
                if ((k / kSwapEvery) % 2 == 1) {
                    t::CountingScope scope;
                    cf.installNow(raw);
                    tally(scope, total);
                } else {
                    REQUIRE(cf.submit(raw));
                }
                slot.release();
                ++swaps;
            }
            {
                t::CountingScope scope;
                cf.process(x.data() + pos, out.data() + pos, kBlock);
                tally(scope, total);
            }
            if (k % 10 == 9) {
                t::CountingScope scope;
                cf.reset();
                tally(scope, total);
            }
            for (IrSlot* slot : drainRetired(cf)) delete slot;   // deleting happens outside the counted scopes
        }
    }
    CHECK(swaps == kBlocks / kSwapEvery - 1);
    CHECK(total.allocations == 0);
    CHECK(total.frees == 0);
    CHECK(liveIrSlots() == base);
}

TEST_CASE("A producer thread and the audio thread race without losing or leaking a slot", "[dsp][crossfade][stress]") {
    constexpr std::size_t kSlots = 400;
    constexpr std::size_t kBlock = 64;
    constexpr std::size_t kLength = 256;
    const std::size_t base = liveIrSlots();
    std::size_t popped = 0;   // written by the producer thread only, read after join()
    bool finite = true;
    {
        CrossfadingConvolver cf;
        cf.prepare(kLength, kBlock, 64, kPartition);
        std::atomic<bool> producing{true};

        std::thread producer([&cf, &popped, &producing] {
            for (std::size_t k = 0; k < kSlots; ++k) {
                auto slot = makeSlot(t::noise(kLength, static_cast<std::uint32_t>(5000 + k)));
                IrSlot* raw = slot.get();
                for (;;) {
                    IrSlot* old = nullptr;
                    while (cf.popRetired(old)) {
                        delete old;
                        ++popped;
                    }
                    if (cf.submit(raw)) break;   // inbox full: let the audio thread catch up
                    std::this_thread::yield();
                }
                slot.release();
            }
            producing.store(false, std::memory_order_release);
        });

        const std::vector<float> x = t::noise(kBlock, 181);
        std::vector<float> out(kBlock, 0.0f);
        while (producing.load(std::memory_order_acquire)) {
            cf.process(x.data(), out.data(), kBlock);
            for (float v : out) finite = finite && std::isfinite(v);
        }
        producer.join();

        // Let the last fades finish and the inbox drain. Whatever is still owned is deleted by the destructor.
        for (int i = 0; i < 8; ++i) {
            cf.process(x.data(), out.data(), kBlock);
            for (float v : out) finite = finite && std::isfinite(v);
        }
        IrSlot* old = nullptr;
        while (cf.popRetired(old)) {
            delete old;
            ++popped;
        }
    }
    CHECK(finite);
    CHECK(popped < kSlots);   // the audible slot is still owned by the convolver
    CHECK(liveIrSlots() == base);
}
