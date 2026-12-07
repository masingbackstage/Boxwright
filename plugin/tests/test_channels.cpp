// test_channels.cpp: the convolver channels the audio thread runs (IrChannels.hpp, ARCHITECTURE.md §4.2-§4.4). An IR swap on the
// audio side neither allocates nor frees, and the slots it replaces are freed by the producer, never by the audio thread.
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

#include "IrChannels.hpp"
#include "rt_alloc_hooks.hpp"

using namespace bw::plugin;

namespace {

constexpr std::size_t kBlock = 512;

void prepareChannels(IrChannels& channels) {
    channels.prepare(8192, kBlock, 1024, 128);  // the plugin's layout (BoxwrightProcessor::prepareToPlay)
}

// One tap of `gain` at lag 0: the output is the input scaled by `gain` once the fade has finished.
std::vector<float> singleTap(float gain) {
    std::vector<float> ir(16, 0.0f);
    ir[0] = gain;
    return ir;
}

// Runs `blocks` audio blocks through both channels, as processBlock does: install, then convolve each channel. The buffers are
// the caller's, so nothing here allocates.
void runBlocks(IrChannels& channels, int blocks, const std::vector<float>& in, std::vector<float>& out) {
    for (int block = 0; block < blocks; ++block) {
        channels.beginBlock();
        for (std::size_t c = 0; c < IrChannels::kChannels; ++c) channels.processChannel(c, in.data(), out.data(), kBlock);
    }
}

}  // namespace

TEST_CASE("plugin: an IR swap on the audio side neither allocates nor frees", "[plugin][channels][realtime]") {
    IrChannels channels;
    prepareChannels(channels);
    const std::vector<float> first = singleTap(0.5f);
    const std::vector<float> second = singleTap(0.25f);
    const std::vector<float> in(kBlock, 1.0f);
    std::vector<float> out(kBlock, 0.0f);

    REQUIRE(channels.publish(first.data(), first.size(), 1));
    runBlocks(channels, 4, in, out);
    REQUIRE(channels.installedHash() == 1);

    // The producer queues the new IR first. The audio side picks it up inside the counted blocks.
    REQUIRE(channels.publish(second.data(), second.size(), 2));
    bw::dsp::testing::AllocCounts counts;
    {
        bw::dsp::testing::CountingScope scope;
        // The install, the crossfade and the retirement of the first IR all happen in these blocks.
        runBlocks(channels, 4, in, out);
        counts = scope.counts();
    }
    REQUIRE(channels.installedHash() == 2);
    REQUIRE(counts.allocations == 0);
    REQUIRE(counts.frees == 0);
}

TEST_CASE("plugin: the producer frees the slots the audio side has retired", "[plugin][channels]") {
    IrChannels channels;
    prepareChannels(channels);
    const std::vector<float> first = singleTap(0.5f);
    const std::vector<float> second = singleTap(0.25f);
    const std::vector<float> in(kBlock, 1.0f);
    std::vector<float> out(kBlock, 0.0f);

    REQUIRE(channels.publish(first.data(), first.size(), 1));
    runBlocks(channels, 4, in, out);
    REQUIRE(channels.publish(second.data(), second.size(), 2));
    runBlocks(channels, 4, in, out);  // the crossfade ends here, and the first IR's slots are retired to the producer
    REQUIRE(channels.installedHash() == 2);

    bw::dsp::testing::AllocCounts freed;
    {
        bw::dsp::testing::CountingScope scope;
        channels.collectRetired();
        freed = scope.counts();
    }
    // One slot per channel is freed here, each with its own storage, so the count is well above zero.
    REQUIRE(freed.frees > 0);

    bw::dsp::testing::AllocCounts again;
    {
        bw::dsp::testing::CountingScope scope;
        channels.collectRetired();  // nothing is left to free
        again = scope.counts();
    }
    REQUIRE(again.frees == 0);
}
