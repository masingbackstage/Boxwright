// PartitionedConvolver: agreement with direct convolution, zero latency, in-place use, warm history, reset and argument
// checks (ARCHITECTURE.md §4.3). Tolerance: 1e-5 times the peak of the double-precision reference output.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "boxwright/dsp/convolver.hpp"
#include "test_support.hpp"

namespace {

using bw::dsp::IrSlot;
using bw::dsp::PartitionedConvolver;
namespace t = bw::dsp::testing;

// The task fixes the bound at 1e-5 times the signal scale; the scale is the peak of the reference output.
constexpr double kRelTol = 1e-5;

// Runs x[from, to) through the convolver in calls of `block` samples; the last call may be shorter.
void feed(PartitionedConvolver& conv, const std::vector<float>& x, std::vector<float>& out, std::size_t from,
          std::size_t to, std::size_t block) {
    for (std::size_t pos = from; pos < to;) {
        const std::size_t n = std::min(block, to - pos);
        conv.process(x.data() + pos, out.data() + pos, n);
        pos += n;
    }
}

bool allZero(const std::vector<float>& v, std::size_t from, std::size_t to) {
    for (std::size_t i = from; i < to; ++i) {
        if (v[i] != 0.0f) return false;
    }
    return true;
}

} // namespace

TEST_CASE("PartitionedConvolver matches direct convolution for every IR and block size", "[dsp][partitioned]") {
    constexpr std::size_t kB = 128;
    const std::size_t irLengths[] = {1, 7, 128, 129, 1000, 2048, 8192};
    const std::size_t blockSizes[] = {1, 3, 64, 100, 128, 511, 1024};
    double worst = 0.0;
    for (std::size_t L : irLengths) {
        const std::vector<float> ir = t::noise(L, static_cast<std::uint32_t>(1000 + L));
        const std::vector<float> x = t::noise(L + 4096, 7);
        const std::vector<double> ref = t::directConvolution(ir, x);
        const double scale = t::peakAbs(ref);
        IrSlot slot(ir.data(), L, kB);
        for (std::size_t block : blockSizes) {
            PartitionedConvolver conv;
            conv.prepare(L, kB, block);
            conv.setSlot(&slot);
            std::vector<float> out(x.size(), 0.0f);
            feed(conv, x, out, 0, x.size(), block);
            const double err = t::maxAbsError(out, ref);
            worst = std::max(worst, err / scale);
            CAPTURE(L, block, err, scale);
            CHECK(err < kRelTol * scale);
        }
    }
    std::printf("[dsp] PartitionedConvolver matrix: worst |error| / peak = %.3e (bound %.0e)\n", worst, kRelTol);
}

TEST_CASE("PartitionedConvolver matches direct convolution for other partition sizes", "[dsp][partitioned]") {
    const std::size_t partitionSizes[] = {16, 32, 64, 256};
    const std::size_t irLengths[] = {1000, 2048};
    const std::size_t blockSizes[] = {1, 100, 1024};
    for (std::size_t B : partitionSizes) {
        for (std::size_t L : irLengths) {
            const std::vector<float> ir = t::noise(L, static_cast<std::uint32_t>(2000 + 10 * L + B));
            const std::vector<float> x = t::noise(L + 2048, 17);
            const std::vector<double> ref = t::directConvolution(ir, x);
            const double tol = kRelTol * t::peakAbs(ref);
            IrSlot slot(ir.data(), L, B);
            for (std::size_t block : blockSizes) {
                PartitionedConvolver conv;
                conv.prepare(L, B, block);
                conv.setSlot(&slot);
                std::vector<float> out(x.size(), 0.0f);
                feed(conv, x, out, 0, x.size(), block);
                CAPTURE(B, L, block);
                CHECK(t::maxAbsError(out, ref) < tol);
            }
        }
    }
}

TEST_CASE("PartitionedConvolver has zero latency", "[dsp][partitioned]") {
    constexpr std::size_t kB = 128;
    const std::vector<float> ir = t::noise(1000, 11);
    IrSlot slot(ir.data(), ir.size(), kB);
    for (std::size_t n0 : {std::size_t{0}, std::size_t{37}, std::size_t{300}}) {
        PartitionedConvolver conv;
        conv.prepare(ir.size(), kB, 64);
        conv.setSlot(&slot);
        std::vector<float> x(n0 + 1200, 0.0f);
        x[n0] = 1.0f;
        std::vector<float> out(x.size(), 0.0f);
        feed(conv, x, out, 0, x.size(), 64);

        CAPTURE(n0);
        CHECK(allZero(out, 0, n0));    // nothing comes out before the impulse goes in
        CHECK(out[n0] == ir[0]);       // the first tap appears on the impulse's own sample
        std::vector<double> ref(x.size(), 0.0);
        for (std::size_t m = 0; m < ir.size() && n0 + m < x.size(); ++m) ref[n0 + m] = ir[m];
        CHECK(t::maxAbsError(out, ref) < kRelTol * t::peakAbs(ref));
    }
}

TEST_CASE("PartitionedConvolver processes in place bit for bit", "[dsp][partitioned]") {
    constexpr std::size_t kB = 128;
    const std::vector<float> ir = t::noise(1000, 21);
    const std::vector<float> x = t::noise(3000, 22);
    IrSlot slot(ir.data(), ir.size(), kB);

    PartitionedConvolver separate;
    separate.prepare(ir.size(), kB, 100);
    separate.setSlot(&slot);
    std::vector<float> outOfPlace(x.size(), 0.0f);
    feed(separate, x, outOfPlace, 0, x.size(), 100);

    PartitionedConvolver inPlace;
    inPlace.prepare(ir.size(), kB, 100);
    inPlace.setSlot(&slot);
    std::vector<float> io = x;
    for (std::size_t pos = 0; pos < io.size(); pos += 100) {
        inPlace.process(io.data() + pos, io.data() + pos, std::min<std::size_t>(100, io.size() - pos));
    }
    CHECK(std::memcmp(outOfPlace.data(), io.data(), outOfPlace.size() * sizeof(float)) == 0);
}

TEST_CASE("A late setSlot is exact from the next sample", "[dsp][partitioned]") {
    constexpr std::size_t kB = 128;
    const std::vector<float> ir = t::noise(1000, 31);
    const std::vector<float> x = t::noise(4000, 32);
    const std::vector<double> ref = t::directConvolution(ir, x);
    const double tol = kRelTol * t::peakAbs(ref);
    IrSlot slot(ir.data(), ir.size(), kB);
    // 1 and 127 are mid-block, 128 is a block boundary, 1234 is mid-block again.
    for (std::size_t s0 : {std::size_t{1}, std::size_t{127}, std::size_t{128}, std::size_t{1234}}) {
        PartitionedConvolver conv;
        conv.prepare(ir.size(), kB, 100);
        std::vector<float> out(x.size(), 0.0f);
        feed(conv, x, out, 0, s0, 100);   // no IR yet: silence, while the input history is kept
        conv.setSlot(&slot);
        feed(conv, x, out, s0, x.size(), 100);
        CAPTURE(s0);
        CHECK(allZero(out, 0, s0));
        CHECK(t::maxAbsError(out, ref, s0) < tol);   // the history from before s0 is already in the output
    }
}

TEST_CASE("A slot with another partition size, or nullptr, is silence", "[dsp][partitioned]") {
    const std::vector<float> ir = t::noise(300, 41);
    IrSlot slot(ir.data(), ir.size(), 64);
    const std::vector<float> x = t::noise(1000, 42);
    PartitionedConvolver conv;
    conv.prepare(300, 128, 64);

    conv.setSlot(&slot);   // partition 64 against a convolver of 128: counts as nullptr
    std::vector<float> out(x.size(), 1.0f);
    feed(conv, x, out, 0, x.size(), 64);
    CHECK(allZero(out, 0, out.size()));

    IrSlot matching(ir.data(), ir.size(), 128);
    conv.setSlot(&matching);
    feed(conv, x, out, 0, x.size(), 64);
    CHECK_FALSE(allZero(out, 0, out.size()));

    conv.setSlot(nullptr);
    feed(conv, x, out, 0, x.size(), 64);
    CHECK(allZero(out, 0, out.size()));
}

TEST_CASE("PartitionedConvolver is silent before prepare and validates its arguments", "[dsp][partitioned]") {
    PartitionedConvolver conv;
    const std::vector<float> x = t::noise(64, 51);
    std::vector<float> out(x.size(), 1.0f);
    conv.process(x.data(), out.data(), x.size());
    CHECK(allZero(out, 0, out.size()));
    CHECK_THROWS_AS(conv.prepare(1000, 100, 64), std::invalid_argument);   // not a power of two
    CHECK_THROWS_AS(conv.prepare(1000, 8, 64), std::invalid_argument);     // below 16
    CHECK_THROWS_AS(conv.prepare(0, 128, 64), std::invalid_argument);
    CHECK_THROWS_AS(conv.prepare(1000, 128, 0), std::invalid_argument);
}

TEST_CASE("updateHistory keeps the history that an idle process() call keeps", "[dsp][partitioned]") {
    constexpr std::size_t kB = 128;
    const std::vector<float> ir = t::noise(900, 61);
    const std::vector<float> x = t::noise(2000, 62);
    IrSlot slot(ir.data(), ir.size(), kB);
    for (std::size_t s0 : {std::size_t{0}, std::size_t{200}, std::size_t{1000}}) {
        PartitionedConvolver processed;
        processed.prepare(ir.size(), kB, 100);
        PartitionedConvolver updated;
        updated.prepare(ir.size(), kB, 100);

        std::vector<float> discarded(x.size(), 0.0f);
        feed(processed, x, discarded, 0, s0, 100);
        updated.updateHistory(x.data(), s0);

        processed.setSlot(&slot);
        updated.setSlot(&slot);
        std::vector<float> outA(x.size(), 0.0f);
        std::vector<float> outB(x.size(), 0.0f);
        feed(processed, x, outA, s0, x.size(), 100);
        feed(updated, x, outB, s0, x.size(), 100);
        CAPTURE(s0);
        CHECK(std::memcmp(outA.data() + s0, outB.data() + s0, (x.size() - s0) * sizeof(float)) == 0);
    }
}

TEST_CASE("reset clears the input history and keeps the IR", "[dsp][partitioned]") {
    constexpr std::size_t kB = 128;
    const std::vector<float> ir = t::noise(700, 51);
    const std::vector<float> x = t::noise(3000, 52);
    const std::vector<double> full = t::directConvolution(ir, x);
    IrSlot slot(ir.data(), ir.size(), kB);
    // 50 and 300 are mid-block, 256 is a block boundary.
    for (std::size_t r : {std::size_t{50}, std::size_t{256}, std::size_t{300}}) {
        PartitionedConvolver conv;
        conv.prepare(ir.size(), kB, 64);
        conv.setSlot(&slot);
        std::vector<float> out(x.size(), 0.0f);
        feed(conv, x, out, 0, r, 64);
        conv.reset();
        feed(conv, x, out, r, x.size(), 64);

        // After the reset the input before r acts as silence, so the output is the convolution of the input with
        // that prefix removed.
        std::vector<float> cleared = x;
        std::fill(cleared.begin(), cleared.begin() + static_cast<std::ptrdiff_t>(r), 0.0f);
        const std::vector<double> afterReset = t::directConvolution(ir, cleared);
        CAPTURE(r);
        CHECK(t::maxAbsError(out, full, 0, r) < kRelTol * t::peakAbs(full));
        CHECK(t::maxAbsError(out, afterReset, r) < kRelTol * t::peakAbs(afterReset));
    }
}
