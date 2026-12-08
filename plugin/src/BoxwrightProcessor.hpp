#pragma once
// BoxwrightProcessor.hpp: the plugin processor (PARAMS.md §1–§4, ARCHITECTURE.md §4). It owns the parameters and the extra
// state, turns them into IRs in the background and convolves the audio. processBlock reads atomics and the convolver channels
// only. Everything that allocates runs on the message thread (the timer), in prepareToPlay, or on the offline render thread.
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <juce_audio_processors/juce_audio_processors.h>

#include "boxwright/config/presets.hpp"
#include "EventPayloads.hpp"
#include "Exporter.hpp"
#include "ExtraState.hpp"
#include "IrChannels.hpp"
#include "IrGenerator.hpp"
#include "IrWorker.hpp"
#include "ParamMapper.hpp"
#include "ParameterIds.hpp"

namespace bw::plugin {

// Creates the IR generators the plugin uses. The plugin passes makeEngineGenerator; tests pass a stub.
using GeneratorFactory = std::function<std::unique_ptr<IrGenerator>()>;

// One event for the web UI (PARAMS.md §4): its name and JSON payload.
struct PendingEvent {
    juce::Identifier name;
    juce::var payload;
};

// The export options the web sends (PARAMS.md §4 exportIr).
struct ExportOptions {
    double sampleRate = 48000.0;
    int length = 2048;
    std::string format = "wav24";
};

// The outcome of a snapshot operation (PARAMS.md §4). For a toggle, `slot` is the slot it chose, whether or not it recalled it.
struct SnapshotReply {
    bool ok = false;
    SnapshotSlot slot = SnapshotSlot::A;
    std::string error;
};

// The outcome of a preset load (PARAMS.md §4). `index` is the index the load was asked for.
struct PresetReply {
    bool ok = false;
    int index = -1;
    std::string error;
};

class BoxwrightProcessor final : public juce::AudioProcessor, private juce::Timer {
public:
    explicit BoxwrightProcessor(GeneratorFactory factory = {});
    ~BoxwrightProcessor() override;

    // juce::AudioProcessor
    const juce::String getName() const override;
    void prepareToPlay(double sampleRate, int samplesPerBlock) override;
    void releaseResources() override;
    bool isBusesLayoutSupported(const BusesLayout& layouts) const override;
    void processBlock(juce::AudioBuffer<float>& buffer, juce::MidiBuffer& midiMessages) override;
    using juce::AudioProcessor::processBlock;
    juce::AudioProcessorEditor* createEditor() override;
    bool hasEditor() const override { return true; }
    bool acceptsMidi() const override { return false; }
    bool producesMidi() const override { return false; }
    double getTailLengthSeconds() const override;
    // The built-in cabinet presets are the program list (PARAMS.md §4). A program loads like a snapshot recall. The program index
    // is saved in state (PARAMS.md §2), and a state with none restores no preset.
    int getNumPrograms() override;
    int getCurrentProgram() override;
    void setCurrentProgram(int index) override;
    const juce::String getProgramName(int index) override;
    void changeProgramName(int, const juce::String&) override {}
    void getStateInformation(juce::MemoryBlock& destData) override;
    void setStateInformation(const void* data, int sizeInBytes) override;
    juce::AudioProcessorParameter* getBypassParameter() const override;

    // The parameter tree. The editor binds its relays and attachments to it.
    juce::AudioProcessorValueTreeState& parameters() noexcept { return apvts_; }

    // Message thread. Reads the parameters and the extra state, and submits the configuration when it changed. An invalid
    // configuration is not submitted: its errors go to the status, and the last valid IR stays active (PARAMS.md §3).
    void refreshNow();

    // Message thread. Applies the outcomes of background builds (the timer does this too).
    void drainOutcomes();

    // Message thread. The events due since the last call, each kind at most once (latest value only).
    std::vector<PendingEvent> takePendingEvents();

    // Message thread. Makes every event due again (PARAMS.md §4 requestState).
    void requestAllEvents();

    // Message thread. Sets width, height and depth to the typical size of the layout, as ordinary parameter changes (PARAMS.md §3).
    void useTypicalSize();

    // Message thread. Sets the three microphone parameters (cm) as one gesture (PARAMS.md §4 setMicPosition).
    void setMicPosition(float offsetXcm, float offsetYcm, float distanceCm);

    // Message thread. Checks the options. Returns the problem, or nullopt when they are valid.
    static std::optional<std::string> validateExportOptions(const ExportOptions& options);

    // Message thread. Starts the background export to `path`. On failure returns false and sets `error`. `done` runs on the
    // export thread.
    bool startExport(const ExportOptions& options, const std::string& path, ExportDone done, std::string& error);

    // The request for the current parameters, computed now. Valid or not.
    RenderRequest currentRequest() const;
    // The export request for the current parameters with the export's rate and length (validated by the caller).
    RenderRequest buildExportRequest(const ExportOptions& options) const;

    // The last valid configuration, if any (the IR the plugin keeps playing while the current one is invalid).
    std::optional<RenderRequest> lastValidRequest() const;
    // The IR last reported by the worker, or null before the first build.
    std::shared_ptr<const bw::IrResult> latestResult() const;
    // The status the web shows (PARAMS.md §4).
    StatusInfo status() const;
    // Hash of the IR the audio side is playing (0 for silence).
    std::uint64_t installedHash() const noexcept { return channels_.installedHash(); }

    // Message thread. A/B snapshots (PARAMS.md §5). Store copies the current sound into a slot and makes that slot active. Recall
    // applies a stored sound as ordinary parameter changes, one gesture each, and asks for one IR, and makes its slot active.
    // Toggle recalls the other slot. None of them stores anything implicitly, and a recall of an empty slot is refused.
    SnapshotReply storeSnapshot(SnapshotSlot slot);
    SnapshotReply recallSnapshot(SnapshotSlot slot);
    SnapshotReply toggleSnapshot();
    // The snapshot status now: the active slot, the filled slots, and whether the sound differs from the active snapshot.
    SnapshotStatus snapshotStatus() const;

    // Message thread. Loads built-in cabinet preset `index` (PARAMS.md §4): its cabinet parameters are set as one gesture, the
    // environment and model options return to their defaults, the custom speaker is kept, and one IR is asked for. The mic and
    // output keep their values. An index the processor does not hold is refused, and nothing changes.
    PresetReply loadPreset(int index);

    static constexpr int kEventCheckIntervalMs = 20;

private:
    void timerCallback() override;

    std::array<float, kParamCount> snapshotParameters() const noexcept;
    RenderRequest buildRequest(double sampleRate) const;
    void applyOutcome(const BuildOutcome& outcome);
    void updateStatus();
    void ensureOfflineIr();
    void setParametersAsGesture(const std::vector<std::pair<ParamIndex, float>>& changes);
    void setSnapshotValuesAsGesture(const SnapshotValues& values);
    SnapshotValues currentSnapshotValues() const noexcept;
    SnapshotStatus snapshotStatusLocked() const;  // stateMutex_ held
    SnapshotSlot toggleTargetLocked() const;      // stateMutex_ held
    void updateSnapshotStatus();                  // takes stateMutex_; marks the snapshots event due when the status has moved

    GeneratorFactory factory_;
    juce::AudioProcessorValueTreeState apvts_;
    RawParams raw_{};  // the parameters' atomics, looked up once: the audio thread never searches the tree
    // The parameters themselves, for their normalised values (a snapshot holds those). Set once, in the constructor.
    std::array<juce::RangedAudioParameter*, kParamCount> parameters_{};
    SnapshotValues snapshotDefaults_{};  // the normalised defaults of the snapshot parameters, set once in the constructor
    std::vector<bw::presets::CabinetPreset> presets_;  // the built-in cabinet presets: the program list, set once in the constructor

    IrChannels channels_;         // realtime: fed by worker_
    IrChannels offlineChannels_;  // offline renders: fed synchronously by offlineWorker_
    std::unique_ptr<IrWorker> worker_;
    std::unique_ptr<IrWorker> offlineWorker_;
    std::unique_ptr<Exporter> exporter_;

    // Audio-thread state. prepareToPlay sizes everything here, so processBlock never allocates.
    std::atomic<double> sampleRate_{48000.0};
    int maxBlock_ = 512;
    juce::SmoothedValue<float> mix_{1.0f};
    juce::SmoothedValue<float> gain_{1.0f};
    juce::AudioBuffer<float> wet_;
    std::vector<float> mixRamp_;
    std::vector<float> gainRamp_;
    bool audioOffline_ = false;
    bool audioBypassed_ = false;

    // Shared between the message thread, the host thread (prepareToPlay, setStateInformation) and the offline render thread.
    // Held for copies only.
    mutable std::mutex stateMutex_;
    ExtraState extra_;
    ParsedExtra parsed_;
    std::uint64_t extraRevision_ = 0;  // bumped by setStateInformation
    std::optional<int> loadedPreset_;  // the preset last loaded, or restored from state; nullopt when there is none (PARAMS.md §4)
    std::array<float, kParamCount> lastSnapshot_{};
    std::uint64_t lastRevision_ = 0;
    double lastRate_ = 0.0;
    bool snapshotValid_ = false;
    std::array<float, kParamCount> offlineSnapshot_{};
    std::uint64_t offlineRevision_ = 0;
    double offlineRate_ = 0.0;
    bool offlineReady_ = false;
    RenderRequest request_;
    std::optional<RenderRequest> lastValid_;
    std::uint64_t submittedHash_ = 0;  // the hash last handed to worker_ (0 for none)
    std::string buildError_;
    StatusInfo status_;
    std::shared_ptr<const bw::IrResult> latest_;
    std::uint64_t latestGeneration_ = 0;
    double latestSampleRate_ = 0.0;
    SnapshotBank bank_;            // the two slots and the active one: saved in the Extra node (PARAMS.md §2, §5)
    SnapshotStatus snapshotStatus_;  // the status last reported; updateSnapshotStatus() compares against it
    struct Due {
        bool status = false;
        bool geometry = false;
        bool diagnostics = false;
        bool ir = false;
        bool snapshots = false;
        bool presets = false;
    };
    Due due_;
};

}  // namespace bw::plugin
