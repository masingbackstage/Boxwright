// test_processor.cpp: the processor end to end with stub engines: the first IR, the audio path, bypass, the real-time rule,
// the background rebuild, export, state and the microphone gesture (PARAMS.md §3, §4; ARCHITECTURE.md §4).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <string>

#include "BoxwrightProcessor.hpp"
#include "boxwright/io/wav.hpp"
#include "rt_alloc_hooks.hpp"
#include "test_support.hpp"

using namespace bw::plugin;
using namespace bw::plugin::testing;

namespace {

// A processor with stub engines, prepared the way a host prepares it: 48 kHz and 512-sample blocks.
struct Harness {
    std::shared_ptr<GeneratorLog> log = std::make_shared<GeneratorLog>();
    BoxwrightProcessor processor{stubFactory(log)};
    Harness() { processor.prepareToPlay(48000.0, 512); }
};

// Runs audio blocks and drains the builds until `done` holds. The audio side installs a queued IR only inside processBlock.
void pumpUntil(BoxwrightProcessor& processor, const std::function<bool()>& done) {
    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    REQUIRE(waitFor([&] {
        buffer.clear();
        processor.processBlock(buffer, midi);
        processor.drainOutcomes();
        return done();
    }));
}

float rawValue(BoxwrightProcessor& processor, const char* id) {
    return processor.parameters().getRawParameterValue(id)->load();
}

void setParameter(BoxwrightProcessor& processor, const char* id, float value) {
    auto* parameter = processor.parameters().getParameter(id);
    REQUIRE(parameter != nullptr);
    parameter->setValueNotifyingHost(parameter->convertTo0to1(value));
}

}  // namespace

TEST_CASE("plugin: prepareToPlay builds the IR and the first block installs it", "[plugin][processor]") {
    Harness h;
    const RenderRequest expected = h.processor.currentRequest();
    REQUIRE(expected.valid());
    REQUIRE(h.log->count() >= 1);
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });
    REQUIRE(h.processor.status().state == "idle");
}

TEST_CASE("plugin: bypass passes the input through unchanged", "[plugin][processor]") {
    Harness h;
    setParameter(h.processor, "bypass", 1.0f);

    juce::AudioBuffer<float> buffer(2, 256);
    for (int ch = 0; ch < 2; ++ch) {
        for (int i = 0; i < 256; ++i) buffer.setSample(ch, i, 0.1f * static_cast<float>(i % 7) - 0.3f + 0.05f * static_cast<float>(ch));
    }
    const juce::AudioBuffer<float> original(buffer);
    juce::MidiBuffer midi;
    h.processor.processBlock(buffer, midi);
    for (int ch = 0; ch < 2; ++ch) {
        for (int i = 0; i < 256; ++i) REQUIRE(buffer.getSample(ch, i) == original.getSample(ch, i));
    }
}

TEST_CASE("plugin: the audio path scales the input by the stub impulse", "[plugin][processor]") {
    Harness h;
    const RenderRequest expected = h.processor.currentRequest();
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });

    // Several blocks, so the install's fade-in (1024 samples, ARCHITECTURE.md §4.3) is over before the last block is checked.
    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    for (int block = 0; block < 4; ++block) {
        for (int ch = 0; ch < 2; ++ch) {
            for (int i = 0; i < 512; ++i) buffer.setSample(ch, i, 1.0f);
        }
        h.processor.processBlock(buffer, midi);
    }
    // The margin is float round-off of the partitioned FFT convolution (about 1e-7 per sample here). It is not a physics tolerance.
    for (int ch = 0; ch < 2; ++ch) {
        for (int i = 0; i < 512; ++i) REQUIRE(buffer.getSample(ch, i) == Catch::Approx(kStubGain).margin(1e-4f));
    }
}

TEST_CASE("plugin: processBlock allocates nothing once the IR is installed", "[plugin][processor][realtime]") {
    Harness h;
    const RenderRequest expected = h.processor.currentRequest();
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });

    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    buffer.clear();
    bw::dsp::testing::CountingScope scope;
    for (int block = 0; block < 16; ++block) h.processor.processBlock(buffer, midi);
    const bw::dsp::testing::AllocCounts counts = scope.counts();
    REQUIRE(counts.allocations == 0);
    REQUIRE(counts.frees == 0);
}

TEST_CASE("plugin: a changed width is built in the background and installed by the audio side", "[plugin][processor]") {
    Harness h;
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == h.processor.currentRequest().hash; });
    const std::uint64_t before = h.processor.installedHash();

    setParameter(h.processor, "width", 40.0f);
    h.processor.refreshNow();
    const RenderRequest changed = h.processor.currentRequest();
    REQUIRE(changed.hash != before);
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == changed.hash; });
    REQUIRE(h.log->count() >= 2);
}

TEST_CASE("plugin: setMicPosition moves the three parameters and ignores a non-finite value", "[plugin][processor]") {
    Harness h;
    h.processor.setMicPosition(1.5f, -2.0f, 4.0f);
    REQUIRE(rawValue(h.processor, "micOffsetX") == Catch::Approx(1.5f));
    REQUIRE(rawValue(h.processor, "micOffsetY") == Catch::Approx(-2.0f));
    REQUIRE(rawValue(h.processor, "micDistance") == Catch::Approx(4.0f));

    h.processor.setMicPosition(std::numeric_limits<float>::quiet_NaN(), 0.0f, 0.0f);
    REQUIRE(rawValue(h.processor, "micOffsetX") == Catch::Approx(1.5f));
    REQUIRE(rawValue(h.processor, "micOffsetY") == Catch::Approx(-2.0f));
}

TEST_CASE("plugin: export options are refused unless the rate, length and format are supported", "[plugin][processor][export]") {
    ExportOptions options;  // 48 kHz, 2048 samples, 24-bit WAV
    REQUIRE_FALSE(BoxwrightProcessor::validateExportOptions(options).has_value());

    ExportOptions float32 = options;
    float32.format = "wav32f";
    REQUIRE_FALSE(BoxwrightProcessor::validateExportOptions(float32).has_value());

    ExportOptions format = options;
    format.format = "mp3";
    REQUIRE(BoxwrightProcessor::validateExportOptions(format).has_value());

    ExportOptions length = options;
    length.length = 3000;  // not one of the four choices
    REQUIRE(BoxwrightProcessor::validateExportOptions(length).has_value());

    ExportOptions tooLow = options;
    tooLow.sampleRate = 4000.0;
    REQUIRE(BoxwrightProcessor::validateExportOptions(tooLow).has_value());

    ExportOptions nan = options;
    nan.sampleRate = std::numeric_limits<double>::quiet_NaN();
    REQUIRE(BoxwrightProcessor::validateExportOptions(nan).has_value());

    // "Host" sends the host's rate, which can be 176.4 kHz, so the range covers it.
    ExportOptions hostRate = options;
    hostRate.sampleRate = 176400.0;
    REQUIRE_FALSE(BoxwrightProcessor::validateExportOptions(hostRate).has_value());
}

TEST_CASE("plugin: an export writes a WAV of the requested length and rate", "[plugin][processor][export]") {
    Harness h;
    const std::filesystem::path path = std::filesystem::temp_directory_path() / "boxwright_plugin_test_export.wav";
    ExportOptions options;
    options.sampleRate = 44100.0;
    options.length = 1024;
    options.format = "wav32f";

    std::mutex mutex;
    ExportResult got;
    std::atomic<bool> finished{false};
    std::string error;
    REQUIRE(h.processor.startExport(
        options, path.string(),
        [&](const ExportResult& result) {
            std::lock_guard<std::mutex> lock(mutex);
            got = result;
            finished.store(true);
        },
        error));
    REQUIRE(waitFor([&] { return finished.load(); }));
    {
        std::lock_guard<std::mutex> lock(mutex);
        REQUIRE(got.ok);
        REQUIRE(got.error.empty());
    }

    const bw::io::WavData wav = bw::io::readWav(path.string());
    REQUIRE(wav.samples.size() == 1024);
    REQUIRE(wav.sampleRate == Catch::Approx(44100.0));
    std::filesystem::remove(path);
}

TEST_CASE("plugin: state round-trips the parameter values", "[plugin][processor][state]") {
    Harness h;
    setParameter(h.processor, "width", 40.0f);
    juce::MemoryBlock state;
    h.processor.getStateInformation(state);

    auto other = std::make_unique<BoxwrightProcessor>(stubFactory(std::make_shared<GeneratorLog>()));
    other->setStateInformation(state.getData(), static_cast<int>(state.getSize()));
    REQUIRE(rawValue(*other, "width") == Catch::Approx(40.0f));
}

TEST_CASE("plugin: state that is not XML leaves the parameters alone", "[plugin][processor][state]") {
    Harness h;
    const float before = rawValue(h.processor, "width");
    const char junk[] = "not a state";
    h.processor.setStateInformation(junk, static_cast<int>(sizeof(junk)));
    REQUIRE(rawValue(h.processor, "width") == before);
}
