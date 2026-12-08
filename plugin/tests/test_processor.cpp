// test_processor.cpp: the processor end to end with stub engines: the first IR, the audio path, bypass, the real-time rule,
// the background rebuild, mono, latency, the offline render, export, state and the microphone gesture (PARAMS.md §3, §4;
// ARCHITECTURE.md §4). The last export test runs the real engine and is tagged [slow].
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "BoxwrightProcessor.hpp"
#include "IrGenerator.hpp"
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

// Renders `blocks` blocks of a constant 1.0 input (left channel) in offline mode, with stubs whose IR depends on the width.
std::vector<float> renderOffline(double widthCm, int blocks) {
    auto log = std::make_shared<GeneratorLog>();
    BoxwrightProcessor processor(shapedStubFactory(log));
    processor.prepareToPlay(48000.0, 512);
    setParameter(processor, "width", static_cast<float>(widthCm));
    processor.setNonRealtime(true);

    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    std::vector<float> out;
    for (int block = 0; block < blocks; ++block) {
        for (int ch = 0; ch < 2; ++ch) {
            for (int i = 0; i < 512; ++i) buffer.setSample(ch, i, 1.0f);
        }
        processor.processBlock(buffer, midi);
        for (int i = 0; i < 512; ++i) out.push_back(buffer.getSample(0, i));
    }
    return out;
}

}  // namespace

TEST_CASE("plugin: prepareToPlay requests the IR and a block installs it once built", "[plugin][processor]") {
    Harness h;
    const RenderRequest expected = h.processor.currentRequest();
    REQUIRE(expected.valid());
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });
    REQUIRE(h.log->count() >= 1);
    REQUIRE(h.processor.status().state == "idle");
}

TEST_CASE("plugin: prepareToPlay at a new rate does not wait for a running build", "[plugin][processor]") {
    // A host stalls while prepareToPlay runs, and a cold build at 96 kHz takes many seconds (pluginval times out at 30 s).
    Harness h;
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == h.processor.currentRequest().hash; });

    h.log->gate = true;  // every build from now on blocks until the gate opens, or until it is cancelled
    h.log->entered = false;
    h.processor.prepareToPlay(96000.0, 512);
    REQUIRE(waitFor([&] { return h.log->entered.load(); }));
    h.log->entered = false;

    // Another rate while the 96 kHz build runs: prepareToPlay returns at once and cancels the stale build.
    const auto start = std::chrono::steady_clock::now();
    h.processor.prepareToPlay(44100.0, 256);
    REQUIRE(std::chrono::steady_clock::now() - start < std::chrono::seconds(1));
    REQUIRE(waitFor([&] { return h.log->cancelled.load() >= 1; }));
    REQUIRE(waitFor([&] { return h.log->entered.load(); }));  // the 44.1 kHz build started without the build spacing

    h.log->gate = false;
    const RenderRequest expected = h.processor.currentRequest();
    REQUIRE(expected.spec.sampleRate == 44100.0);
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });
}

TEST_CASE("plugin: prepareToPlay at the same rate installs the cached IR on the first block", "[plugin][processor]") {
    Harness h;
    const RenderRequest expected = h.processor.currentRequest();
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });
    const std::size_t builds = h.log->count();

    h.processor.prepareToPlay(48000.0, 256);  // a new block size drops the channels; the IR comes back from the worker's cache
    juce::AudioBuffer<float> buffer(2, 256);
    juce::MidiBuffer midi;
    buffer.clear();
    h.processor.processBlock(buffer, midi);
    REQUIRE(h.processor.installedHash() == expected.hash);
    REQUIRE(h.log->count() == builds);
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

TEST_CASE("plugin: a mono bus is accepted and processed through its channel", "[plugin][processor][mono]") {
    Harness h;
    const RenderRequest expected = h.processor.currentRequest();
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == expected.hash; });

    juce::AudioProcessor::BusesLayout mono;
    mono.inputBuses.add(juce::AudioChannelSet::mono());
    mono.outputBuses.add(juce::AudioChannelSet::mono());
    REQUIRE(h.processor.isBusesLayoutSupported(mono));

    juce::AudioProcessor::BusesLayout mismatched = mono;
    mismatched.outputBuses.clear();
    mismatched.outputBuses.add(juce::AudioChannelSet::stereo());
    REQUIRE_FALSE(h.processor.isBusesLayoutSupported(mismatched));

    juce::AudioBuffer<float> buffer(1, 512);
    juce::MidiBuffer midi;
    for (int block = 0; block < 4; ++block) {
        for (int i = 0; i < 512; ++i) buffer.setSample(0, i, 1.0f);
        h.processor.processBlock(buffer, midi);
    }
    for (int i = 0; i < 512; ++i) REQUIRE(buffer.getSample(0, i) == Catch::Approx(kStubGain).margin(1e-4f));
}

TEST_CASE("plugin: the plugin adds no latency, and its tail is one IR length", "[plugin][processor]") {
    Harness h;
    REQUIRE(h.processor.getLatencySamples() == 0);
    // irLength choice 1 is 2048 samples (PARAMS.md §1), at 48 kHz.
    REQUIRE(h.processor.getTailLengthSeconds() == Catch::Approx(2048.0 / 48000.0));
    setParameter(h.processor, "irLength", 3.0f);
    REQUIRE(h.processor.getTailLengthSeconds() == Catch::Approx(8192.0 / 48000.0));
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

TEST_CASE("plugin: an IR swap on the audio thread allocates and frees nothing", "[plugin][processor][realtime]") {
    Harness h;
    pumpUntil(h.processor, [&] { return h.processor.installedHash() == h.processor.currentRequest().hash; });

    // The background worker builds the new IR and queues it. Only the audio thread (processBlock) installs it.
    setParameter(h.processor, "width", 40.0f);
    h.processor.refreshNow();
    const std::uint64_t changed = h.processor.currentRequest().hash;
    REQUIRE(waitFor([&] { return h.log->count() >= 2; }));  // the new IR has been generated

    juce::AudioBuffer<float> buffer(2, 512);
    juce::MidiBuffer midi;
    buffer.clear();
    bw::dsp::testing::AllocCounts counts;
    {
        // Only processBlock and the atomic read run inside the scope, so the test thread's own bookkeeping is not counted.
        // The install happens inside this loop; a few more blocks let the crossfade finish and retire the replaced IR.
        bw::dsp::testing::CountingScope scope;
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
        while (h.processor.installedHash() != changed && std::chrono::steady_clock::now() < deadline) {
            h.processor.processBlock(buffer, midi);
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        for (int block = 0; block < 8; ++block) h.processor.processBlock(buffer, midi);
        counts = scope.counts();
    }
    REQUIRE(h.processor.installedHash() == changed);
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

TEST_CASE("plugin: an offline render is deterministic and follows the width", "[plugin][processor][offline]") {
    // The stub's IR is 0.5 at lag 0 and 0.1 times the width in metres at lag 1 (test_support.cpp). A constant input therefore
    // settles to 0.5 + 0.1 * width: 0.551 at the default 51 cm and 0.54 at 40 cm. Eight blocks (4096 samples) are past the
    // 1024-sample fade-in of the first IR.
    const std::vector<float> first = renderOffline(51.0, 8);
    const std::vector<float> again = renderOffline(51.0, 8);
    REQUIRE(first.size() == 8 * 512);
    const bool identical = first == again;  // bit for bit: the same parameters give the same samples
    REQUIRE(identical);
    REQUIRE(first.back() == Catch::Approx(0.551f).margin(1e-4f));

    const std::vector<float> narrow = renderOffline(40.0, 8);
    REQUIRE(narrow.back() == Catch::Approx(0.54f).margin(1e-4f));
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

TEST_CASE("plugin: an export with the real engine writes the engine's IR bit for bit", "[plugin][processor][export][slow]") {
    // The default factory: the real engine. prepareToPlay only requests the default IR; the export builds its own.
    BoxwrightProcessor processor;
    processor.prepareToPlay(48000.0, 512);

    ExportOptions options;  // 48 kHz
    options.length = 1024;
    options.format = "wav32f";  // float samples, so the file holds the engine's bits exactly
    const RenderRequest request = processor.buildExportRequest(options);
    REQUIRE(request.valid());
    const std::unique_ptr<IrGenerator> engine = makeEngineGenerator();
    const bw::IrResult direct = engine->generate(request.config, request.spec);

    const std::filesystem::path path = std::filesystem::temp_directory_path() / "boxwright_plugin_test_engine.wav";
    std::mutex mutex;
    ExportResult got;
    std::atomic<bool> finished{false};
    std::string error;
    REQUIRE(processor.startExport(
        options, path.string(),
        [&](const ExportResult& result) {
            std::lock_guard<std::mutex> lock(mutex);
            got = result;
            finished.store(true);
        },
        error));
    REQUIRE(waitFor([&] { return finished.load(); }, std::chrono::minutes(30)));
    {
        std::lock_guard<std::mutex> lock(mutex);
        REQUIRE(got.ok);
    }

    const bw::io::WavData wav = bw::io::readWav(path.string());
    std::filesystem::remove(path);
    REQUIRE(wav.samples.size() == direct.ir.size());
    const bool identical = wav.samples == direct.ir;
    REQUIRE(identical);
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
