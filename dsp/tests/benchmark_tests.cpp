// Printed cost of the convolution engines. Not a pass/fail test beyond sanity: ns per sample at 48 kHz for IR lengths
// 2048 and 8192 and block sizes 64 and 512. Best of three runs over two seconds of audio each. The first 8192 samples
// of every run are untimed, so the fade of the crossfading engine is over when timing starts.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

#include "boxwright/dsp/convolver.hpp"
#include "test_support.hpp"

namespace {

using bw::dsp::CrossfadingConvolver;
using bw::dsp::IrSlot;
using bw::dsp::PartitionedConvolver;
namespace t = bw::dsp::testing;

constexpr std::size_t kPartition = 128;
constexpr std::size_t kSampleRate = 48000;
constexpr std::size_t kSamples = 2 * kSampleRate;
constexpr std::size_t kWarmup = 8192;
constexpr double kBudgetNs = 1.0e9 / static_cast<double>(kSampleRate);   // one sample period

// Feeds x through `process` in blocks and returns the mean time per timed sample in nanoseconds.
template <typename Process>
double nsPerSample(const std::vector<float>& x, std::vector<float>& out, std::size_t block, Process&& process) {
    for (std::size_t pos = 0; pos < kWarmup; pos += block) {
        process(x.data() + pos, out.data() + pos, std::min(block, kWarmup - pos));
    }
    const auto start = std::chrono::steady_clock::now();
    for (std::size_t pos = kWarmup; pos < kSamples; pos += block) {
        process(x.data() + pos, out.data() + pos, std::min(block, kSamples - pos));
    }
    const auto stop = std::chrono::steady_clock::now();
    return std::chrono::duration<double, std::nano>(stop - start).count() /
           static_cast<double>(kSamples - kWarmup);
}

} // namespace

TEST_CASE("Benchmark: convolution cost per sample at 48 kHz", "[dsp][benchmark]") {
    const std::size_t irLengths[] = {2048, 8192};
    const std::size_t blockSizes[] = {64, 512};
    const std::vector<float> x = t::noise(kSamples, 777);
    std::vector<float> out(kSamples, 0.0f);
    volatile float sink = 0.0f;

    std::printf("\n[bench] partition %zu, 48 kHz, best of 3 runs over %zu s of audio\n", kPartition,
                kSamples / kSampleRate);
    std::printf("[bench] %-22s %6s %6s %13s %12s\n", "engine", "IR", "block", "ns/sample", "of budget");
    for (std::size_t L : irLengths) {
        const std::vector<float> ir = t::noise(L, static_cast<std::uint32_t>(9000 + L));
        for (std::size_t block : blockSizes) {
            double bestPart = 1.0e30;
            double bestCross = 1.0e30;
            for (int rep = 0; rep < 3; ++rep) {
                IrSlot slot(ir.data(), L, kPartition);
                PartitionedConvolver conv;
                conv.prepare(L, kPartition, block);
                conv.setSlot(&slot);
                bestPart = std::min(bestPart, nsPerSample(x, out, block,
                                                          [&conv](const float* in, float* o, std::size_t n) {
                                                              conv.process(in, o, n);
                                                          }));
                sink = out[kSamples - 1];
            }
            for (int rep = 0; rep < 3; ++rep) {
                CrossfadingConvolver cf;
                cf.prepare(L, block, 1024, kPartition);
                auto slot = std::make_unique<IrSlot>(ir.data(), L, kPartition);
                REQUIRE(cf.submit(slot.get()));
                slot.release();
                bestCross = std::min(bestCross, nsPerSample(x, out, block,
                                                            [&cf](const float* in, float* o, std::size_t n) {
                                                                cf.process(in, o, n);
                                                            }));
                sink = out[kSamples - 1];
            }
            std::printf("[bench] %-22s %6zu %6zu %10.1f ns %10.2f %%\n", "PartitionedConvolver", L, block, bestPart,
                        100.0 * bestPart / kBudgetNs);
            std::printf("[bench] %-22s %6zu %6zu %10.1f ns %10.2f %%\n", "CrossfadingConvolver", L, block, bestCross,
                        100.0 * bestCross / kBudgetNs);
            CHECK(bestPart > 0.0);
            CHECK(bestCross > 0.0);
        }
    }
    std::printf("[bench] sink %g\n", static_cast<double>(sink));
}
