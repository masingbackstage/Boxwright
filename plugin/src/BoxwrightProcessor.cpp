// BoxwrightProcessor.cpp: parameters, state, the configuration pipeline, the audio path and the export entry points.
#include "BoxwrightProcessor.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>

#include "BoxwrightEditor.hpp"
#include "ParameterLayout.hpp"
#include "boxwright/config/layouts.hpp"

namespace bw::plugin {
namespace {

// Whether a state holds an entry for the parameter `id`: a PARAM child whose id names it (PARAMS.md §2). JUCE keeps the current value
// of a parameter that has no entry in replaceState, so the caller checks this for each parameter.
bool hasParameterEntry(const juce::ValueTree& state, const char* id) {
    for (int i = 0; i < state.getNumChildren(); ++i) {
        const juce::ValueTree child = state.getChild(i);
        if (child.hasType("PARAM") && child.getProperty("id").toString() == juce::String(id)) return true;
    }
    return false;
}

constexpr double kRampSeconds = 0.02;  // mix and gain ramps: 20 ms, so a knob never clicks (ARCHITECTURE.md §4.4)
constexpr std::size_t kMaxIrLength = 8192;
constexpr std::size_t kFadeLength = 1024;
constexpr std::size_t kPartitionSize = 128;

bool sameStatus(const StatusInfo& a, const StatusInfo& b) {
    return a.state == b.state && a.errors == b.errors && a.speakerName == b.speakerName &&
           a.speakerProvenance == b.speakerProvenance && a.micName == b.micName && a.generic == b.generic;
}

std::string joinErrors(const std::vector<std::string>& errors) {
    std::string out;
    for (const auto& error : errors) {
        if (!out.empty()) out += "; ";
        out += error;
    }
    return out;
}

// A copy of a valid request at another sample rate. The IR depends on the rate, so the hash changes with it.
RenderRequest atSampleRate(const RenderRequest& request, double sampleRate) {
    RenderRequest out = request;
    out.spec.sampleRate = sampleRate;
    out.hash = bw::hashConfig(out.config, out.spec);
    return out;
}

// PARAMS.md §4: the web offers 44.1, 48, 88.2 and 96 kHz (params.js EXPORT_RATES). "Host" sends the host's own rate, which can
// be any common rate (176.4 and 192 kHz included), so the accepted range covers them all.
bool exportRateAllowed(double rate) {
    return std::isfinite(rate) && rate >= 8000.0 && rate <= 384000.0;
}

bool exportLengthAllowed(int length) {
    return std::find(std::begin(kIrLengthChoices), std::end(kIrLengthChoices), length) != std::end(kIrLengthChoices);
}

}  // namespace

BoxwrightProcessor::BoxwrightProcessor(GeneratorFactory factory)
    : juce::AudioProcessor(BusesProperties()
                               .withInput("Input", juce::AudioChannelSet::stereo(), true)
                               .withOutput("Output", juce::AudioChannelSet::stereo(), true)),
      factory_(std::move(factory)),
      apvts_(*this, nullptr, "PARAMETERS", createParameterLayout()) {
    if (!factory_) factory_ = &makeEngineGenerator;
    for (std::size_t i = 0; i < kParamCount; ++i) {
        raw_[i] = apvts_.getRawParameterValue(kParamIds[i]);
        parameters_[i] = apvts_.getParameter(kParamIds[i]);
    }
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        const juce::RangedAudioParameter* p = parameters_[indexOf(kSnapshotParams[k])];
        snapshotDefaults_[k] = p != nullptr ? p->getDefaultValue() : 0.0f;
    }

    // The program list, fixed from here on. Program 0 is the default configuration: a host reports program 0 before any
    // preset is loaded and may set it again when it restores a project, so program 0 must be a sound that the guard in
    // setCurrentProgram can safely skip. The built-in cabinets follow from index 1 (PARAMS.md §4).
    {
        bw::presets::CabinetPreset initial;
        initial.id = "default";
        initial.name = "Default (1x12 closed, generic / approximated)";
        initial.provenance = "bw::presets::defaultConfig()";
        initial.config = bw::presets::defaultConfig();
        presets_.push_back(std::move(initial));
        for (auto& preset : bw::presets::builtinCabinets()) presets_.push_back(std::move(preset));
    }

    // One worker for realtime, one synchronous for offline renders. Each owns its generator, because an IrEngine is not
    // thread-safe (one instance per owner).
    worker_ = std::make_unique<IrWorker>(factory_(), channels_, true);
    offlineWorker_ = std::make_unique<IrWorker>(factory_(), offlineChannels_, false);
    exporter_ = std::make_unique<Exporter>(factory_());

    parsed_ = parseExtra(extra_);
    request_ = buildRequest(sampleRate_.load());
    updateStatus();
    startTimer(kEventCheckIntervalMs);
}

BoxwrightProcessor::~BoxwrightProcessor() {
    stopTimer();
}

const juce::String BoxwrightProcessor::getName() const {
    return "Boxwright";
}

void BoxwrightProcessor::prepareToPlay(double sampleRate, int samplesPerBlock) {
    sampleRate_.store(sampleRate);
    maxBlock_ = std::max(1, samplesPerBlock);
    // Everything the audio thread touches is sized here, so processBlock never allocates.
    wet_.setSize(2, maxBlock_, false, true, false);
    mixRamp_.assign(static_cast<std::size_t>(maxBlock_), 0.0f);
    gainRamp_.assign(static_cast<std::size_t>(maxBlock_), 0.0f);
    mix_.reset(sampleRate, kRampSeconds);
    gain_.reset(sampleRate, kRampSeconds);

    // The host has stopped the audio thread, so the channels can be re-prepared. Both channel sets are prepared, because the
    // host may switch between realtime and offline without preparing again.
    ChannelLayout layout;
    layout.maxIrLength = kMaxIrLength;
    layout.maxBlockSize = static_cast<std::size_t>(maxBlock_);
    layout.fadeLength = kFadeLength;
    layout.partitionSize = kPartitionSize;
    worker_->prepareChannels(layout);
    offlineWorker_->prepareChannels(layout);

    // The IR for the new rate is requested here, ahead of the worker's build spacing. prepareToPlay does not wait for it: a host
    // stalls while prepareToPlay runs, and a cold build takes seconds (more at 96 kHz). When the worker's cache already holds it
    // (the host re-prepares at the same rate), it is queued at once and the first block installs it; otherwise the wet signal is
    // silent until the background build installs the IR with its fade-in (ARCHITECTURE.md §4.3). An invalid configuration at
    // prepare time falls back to the last valid one, re-made at the new rate (PARAMS.md §3: the last valid IR is kept).
    const RenderRequest request = buildRequest(sampleRate);
    const bool offline = isNonRealtime();
    std::optional<RenderRequest> toBuild;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        request_ = request;
        offlineReady_ = false;
        submittedHash_ = 0;
        if (request.valid()) {
            lastValid_ = request;
            toBuild = request;
        } else if (lastValid_) {
            lastValid_ = atSampleRate(*lastValid_, sampleRate);
            toBuild = lastValid_;
        }
        if (toBuild && !offline) submittedHash_ = toBuild->hash;
    }
    if (toBuild && !offline) {
        if (const auto outcome = worker_->schedule(*toBuild)) applyOutcome(*outcome);
    }
    updateStatus();
}

void BoxwrightProcessor::releaseResources() {}

bool BoxwrightProcessor::isBusesLayoutSupported(const BusesLayout& layouts) const {
    const auto& in = layouts.getMainInputChannelSet();
    const auto& out = layouts.getMainOutputChannelSet();
    // Mono -> mono, stereo -> stereo (dual mono, the same IR on both channels), and mono -> stereo: one guitar track
    // into a stereo bus. The cabinet IR is one mono response (MODEL §11), so mono -> stereo gives the same signal on
    // both outputs; it is a routing convenience, not a stereo cabinet model.
    const bool monoOrStereoIn = in == juce::AudioChannelSet::mono() || in == juce::AudioChannelSet::stereo();
    if (!monoOrStereoIn) return false;
    if (in == out) return true;
    return in == juce::AudioChannelSet::mono() && out == juce::AudioChannelSet::stereo();
}

void BoxwrightProcessor::processBlock(juce::AudioBuffer<float>& buffer, juce::MidiBuffer&) {
    juce::ScopedNoDenormals noDenormals;
    // The realtime path below neither allocates nor locks (ARCHITECTURE.md §4.4). An offline render is not held to real
    // time, so it first builds the IR it needs (ensureOfflineIr) before the block that uses it.
    const bool offline = isNonRealtime();
    if (offline) ensureOfflineIr();
    IrChannels& channels = offline ? offlineChannels_ : channels_;

    const ParamValues values = readParamValues(raw_);
    channels.beginBlock();  // installs the IR pairs queued for this channel set, sample-synchronously for both channels

    if (offline != audioOffline_ || values.bypass != audioBypassed_) {
        // The input histories belong to the signal that was running. A new mode starts from silence.
        channels_.reset();
        offlineChannels_.reset();
        audioOffline_ = offline;
        audioBypassed_ = values.bypass;
    }
    // Mono in, stereo out: channel 1 carries no input (JUCE leaves it undefined), so the result of channel 0 is copied there,
    // dry under bypass and processed otherwise. Only channel 0 is convolved.
    const bool monoToStereo = getTotalNumInputChannels() == 1 && buffer.getNumChannels() >= 2;
    if (values.bypass) {
        if (monoToStereo) buffer.copyFrom(1, 0, buffer, 0, 0, buffer.getNumSamples());
        return;
    }

    // PARAMS.md §1: mix is dry/wet, outputGain is post-convolution gain. Neither is part of the IR.
    mix_.setTargetValue(values.mixPct * 0.01f);
    gain_.setTargetValue(gainDbToLinear(values.outputGainDb));

    const int channelCount = monoToStereo ? 1 : std::min(buffer.getNumChannels(), 2);
    const int total = buffer.getNumSamples();
    float* mixRamp = mixRamp_.data();
    float* gainRamp = gainRamp_.data();
    for (int start = 0; start < total; start += maxBlock_) {
        const int count = std::min(maxBlock_, total - start);
        // The ramps advance once per sample and are shared by both channels, so a stereo pair stays in step.
        for (int i = 0; i < count; ++i) {
            mixRamp[i] = mix_.getNextValue();
            gainRamp[i] = gain_.getNextValue();
        }
        for (int ch = 0; ch < channelCount; ++ch) {
            float* dry = buffer.getWritePointer(ch, start);
            float* wet = wet_.getWritePointer(ch);
            channels.processChannel(static_cast<std::size_t>(ch), dry, wet, static_cast<std::size_t>(count));
            for (int i = 0; i < count; ++i) {
                const float m = mixRamp[i];
                dry[i] = dry[i] * (1.0f - m) + m * gainRamp[i] * wet[i];
            }
        }
    }
    if (monoToStereo) buffer.copyFrom(1, 0, buffer, 0, 0, total);
}

juce::AudioProcessorEditor* BoxwrightProcessor::createEditor() {
    return new BoxwrightEditor(*this);
}

double BoxwrightProcessor::getTailLengthSeconds() const {
    const ParamValues values = readParamValues(raw_);
    const int choice = std::clamp(values.irLength, 0, static_cast<int>(std::size(kIrLengthChoices)) - 1);
    const double rate = sampleRate_.load();
    return rate > 0.0 ? static_cast<double>(kIrLengthChoices[choice]) / rate : 0.0;
}

int BoxwrightProcessor::getNumPrograms() {
    return static_cast<int>(presets_.size());
}

int BoxwrightProcessor::getCurrentProgram() {
    std::lock_guard<std::mutex> lock(stateMutex_);
    // Until a preset is loaded, and after a state with no program, the program reads 0 (PARAMS.md §4).
    return loadedPreset_.value_or(0);
}

void BoxwrightProcessor::setCurrentProgram(int index) {
    // A host also sets the program it restores. The program already reported is not loaded again, since that would undo the sound
    // the host just restored.
    if (index == getCurrentProgram()) return;
    loadPreset(index);  // an index the processor does not hold is refused, and nothing changes
}

const juce::String BoxwrightProcessor::getProgramName(int index) {
    if (index < 0 || index >= static_cast<int>(presets_.size())) return {};
    return juce::String(presets_[static_cast<std::size_t>(index)].name);
}

void BoxwrightProcessor::getStateInformation(juce::MemoryBlock& destData) {
    // PARAMS.md §2: the APVTS tree, plus one child "Extra" that carries the stateVersion, the JSON settings, the A/B snapshots
    // (PARAMS.md §5) and the program index (PARAMS.md §4).
    juce::ValueTree state = apvts_.copyState();
    for (int i = state.getNumChildren() - 1; i >= 0; --i) {
        if (state.getChild(i).hasType(kExtraNodeType)) state.removeChild(i, nullptr);
    }
    ExtraState extra;
    SnapshotBank bank;
    std::optional<int> loaded;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        extra = extra_;
        bank = bank_;
        loaded = loadedPreset_;
    }
    state.appendChild(writeExtraTree(extra, bank, loaded), nullptr);
    const std::unique_ptr<juce::XmlElement> xml(state.createXml());
    if (xml) copyXmlToBinary(*xml, destData);
}

void BoxwrightProcessor::setStateInformation(const void* data, int sizeInBytes) {
    const std::unique_ptr<juce::XmlElement> xml(getXmlFromBinary(data, sizeInBytes));
    if (xml == nullptr) return;
    const juce::ValueTree tree = juce::ValueTree::fromXml(*xml);
    if (!tree.isValid() || !tree.hasType(apvts_.state.getType())) return;

    // Each part that is corrupt is left out and logged; the rest of the state still loads (PARAMS.md §2, §5).
    std::vector<std::string> warnings;
    const juce::ValueTree extraNode = tree.getChildWithName(kExtraNodeType);
    const ExtraState extra = readExtraTree(extraNode, warnings);
    const SnapshotBank bank = readSnapshotBank(extraNode, snapshotDefaults_, warnings);
    // The program is the index of a preset this build holds. One it does not hold is dropped, so no preset is shown as loaded.
    std::optional<int> program = readProgram(extraNode, warnings);
    if (program && (*program < 0 || *program >= static_cast<int>(presets_.size()))) {
        warnings.push_back("program " + std::to_string(*program) + " names no preset, so no preset is loaded");
        program.reset();
    }
    for (const auto& warning : warnings) juce::Logger::writeToLog("Boxwright: " + juce::String(warning));

    // The Extra child stays out of the APVTS tree; getStateInformation writes it back from extra_.
    juce::ValueTree parameters = tree.createCopy();
    for (int i = parameters.getNumChildren() - 1; i >= 0; --i) {
        if (parameters.getChild(i).hasType(kExtraNodeType)) parameters.removeChild(i, nullptr);
    }
    // Which parameters the state has no entry for, found before the state is applied: JUCE adds an entry for each of them at its
    // current value once the state is in, so the check would pass afterwards.
    std::array<bool, kParamCount> missing{};
    for (std::size_t i = 0; i < kParamCount; ++i) missing[i] = !hasParameterEntry(parameters, kParamIds[i]);
    apvts_.replaceState(parameters);
    // A parameter the state has no entry for keeps its current value in replaceState, so an older state would keep the settings of the
    // one before it. Such a parameter takes its default instead (PARAMS.md §2).
    for (std::size_t i = 0; i < kParamCount; ++i) {
        juce::RangedAudioParameter* p = parameters_[i];
        if (p != nullptr && missing[i]) p->setValueNotifyingHost(p->getDefaultValue());
    }
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        extra_ = extra;
        parsed_ = parseExtra(extra_);
        bank_ = bank;
        ++extraRevision_;
        // The program index is restored from the state (PARAMS.md §4). A state with none loads with no preset loaded.
        loadedPreset_ = program;
        due_.presets = true;
    }
    updateSnapshotStatus();
}

juce::AudioProcessorParameter* BoxwrightProcessor::getBypassParameter() const {
    return apvts_.getParameter(kParamIds[indexOf(ParamIndex::bypass)]);
}

void BoxwrightProcessor::refreshNow() {
    RenderRequest request = buildRequest(sampleRate_.load());
    std::optional<RenderRequest> toSubmit;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        request_ = request;
        if (request.valid()) {
            if (!lastValid_ || lastValid_->hash != request.hash) due_.geometry = true;
            lastValid_ = request;
            // A configuration already queued or playing is not submitted again: the worker would only reuse it.
            if (request.hash != submittedHash_) {
                submittedHash_ = request.hash;
                toSubmit = request;
            }
        }
    }
    if (toSubmit) worker_->submit(std::move(*toSubmit));
    updateStatus();
}

void BoxwrightProcessor::drainOutcomes() {
    for (const auto& outcome : worker_->takeOutcomes()) applyOutcome(outcome);
    updateStatus();
}

std::vector<PendingEvent> BoxwrightProcessor::takePendingEvents() {
    // A parameter can move at any time, so 'differs' is checked here, on the message thread, before the due events are taken.
    updateSnapshotStatus();

    std::shared_ptr<const bw::IrResult> result;
    std::uint64_t generation = 0;
    double sampleRate = 0.0;
    bool wantGeometry = false;
    CabinetConfig geometryConfig;
    StatusInfo status;
    SnapshotStatus snapshots;
    std::optional<int> loaded;
    Due due;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        result = latest_;
        generation = latestGeneration_;
        sampleRate = latestSampleRate_;
        wantGeometry = due_.geometry && lastValid_.has_value();
        if (wantGeometry) geometryConfig = lastValid_->config;
        status = status_;
        snapshots = snapshotStatus_;
        loaded = loadedPreset_;
        due = due_;
        due_ = Due{};
    }

    std::vector<PendingEvent> out;
    if (due.status) out.push_back(PendingEvent{juce::Identifier{"status"}, statusPayload(status)});
    if (wantGeometry) out.push_back(PendingEvent{juce::Identifier{"geometry"}, geometryPayload(geometryConfig)});
    if (due.diagnostics && result) {
        out.push_back(PendingEvent{juce::Identifier{"diagnostics"}, diagnosticsPayload(*result, generation)});
    }
    if (due.ir && result) out.push_back(PendingEvent{juce::Identifier{"ir"}, irPayload(result->ir, sampleRate, generation)});
    if (due.snapshots) out.push_back(PendingEvent{juce::Identifier{"snapshots"}, snapshotsPayload(snapshots)});
    if (due.presets) out.push_back(PendingEvent{juce::Identifier{"presets"}, presetsPayload(presets_, loaded)});
    return out;
}

void BoxwrightProcessor::requestAllEvents() {
    std::lock_guard<std::mutex> lock(stateMutex_);
    due_ = Due{true, true, true, true, true, true};
}

void BoxwrightProcessor::useTypicalSize() {
    const ParamValues values = readParamValues(raw_);
    const bw::ExternalSize size = bw::defaultCabinetSize(layoutFromIndex(values.layout));
    // defaultCabinetSize is in metres; the parameters are in cm.
    constexpr double kCmPerMetre = 100.0;
    setParametersAsGesture({{ParamIndex::width, static_cast<float>(size.width * kCmPerMetre)},
                            {ParamIndex::height, static_cast<float>(size.height * kCmPerMetre)},
                            {ParamIndex::depth, static_cast<float>(size.depth * kCmPerMetre)}});
}

void BoxwrightProcessor::setMicPosition(float offsetXcm, float offsetYcm, float distanceCm) {
    setParametersAsGesture({{ParamIndex::micOffsetX, offsetXcm},
                            {ParamIndex::micOffsetY, offsetYcm},
                            {ParamIndex::micDistance, distanceCm}});
}

void BoxwrightProcessor::setParametersAsGesture(const std::vector<std::pair<ParamIndex, float>>& changes) {
    // A non-finite value (a malformed request from the page) changes nothing: clamping NaN would keep NaN in the tree.
    for (const auto& change : changes) {
        if (!std::isfinite(change.second)) return;
    }
    // One gesture per parameter, begun before any value is set and ended after, so a host records each edit once.
    for (const auto& change : changes) {
        if (auto* p = apvts_.getParameter(kParamIds[indexOf(change.first)])) p->beginChangeGesture();
    }
    for (const auto& change : changes) {
        const char* id = kParamIds[indexOf(change.first)];
        auto* p = apvts_.getParameter(id);
        if (p == nullptr) continue;
        const juce::Range<float> range = apvts_.getParameterRange(id).getRange();
        const float value = std::clamp(change.second, range.getStart(), range.getEnd());
        p->setValueNotifyingHost(p->convertTo0to1(value));
    }
    for (const auto& change : changes) {
        if (auto* p = apvts_.getParameter(kParamIds[indexOf(change.first)])) p->endChangeGesture();
    }
}

SnapshotReply BoxwrightProcessor::storeSnapshot(SnapshotSlot slot) {
    // Message thread only (PARAMS.md §5). Nothing is built and no parameter moves: the slot takes the current values as they are.
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        Snapshot snapshot;
        snapshot.values = currentSnapshotValues();
        snapshot.extra = extra_;
        bank_.slots[slotIndex(slot)] = std::move(snapshot);
        bank_.active = slot;
    }
    updateSnapshotStatus();
    return SnapshotReply{true, slot, {}};
}

SnapshotReply BoxwrightProcessor::recallSnapshot(SnapshotSlot slot) {
    std::optional<Snapshot> stored;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        stored = bank_.slots[slotIndex(slot)];
    }
    if (!stored) {
        return SnapshotReply{false, slot,
                             std::string("Slot ") + snapshotSlotName(slot) + " is empty; store the current settings there first."};
    }

    // The parameters first, one gesture each (PARAMS.md §5). Then the Extra strings, through the same fields a state load sets. The
    // message thread cannot run the timer in between, so one refreshNow() asks for the one IR the whole recall needs.
    setSnapshotValuesAsGesture(stored->values);
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        extra_ = stored->extra;
        parsed_ = parseExtra(extra_);
        ++extraRevision_;
        bank_.active = slot;
    }
    refreshNow();
    updateSnapshotStatus();
    return SnapshotReply{true, slot, {}};
}

SnapshotReply BoxwrightProcessor::toggleSnapshot() {
    SnapshotSlot target = SnapshotSlot::A;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        target = toggleTargetLocked();
    }
    // A toggle recalls and stores nothing, so an edit made since the active snapshot was stored is dropped (PARAMS.md §5).
    return recallSnapshot(target);
}

SnapshotStatus BoxwrightProcessor::snapshotStatus() const {
    std::lock_guard<std::mutex> lock(stateMutex_);
    return snapshotStatusLocked();
}

PresetReply BoxwrightProcessor::loadPreset(int index) {
    if (index < 0 || index >= static_cast<int>(presets_.size())) {
        return PresetReply{false, index, "Unknown cabinet preset."};
    }
    const bw::presets::CabinetPreset& preset = presets_[static_cast<std::size_t>(index)];
    // The cabinet group as one gesture, the same path a snapshot recall takes. The mic and the output are not part of a preset.
    setParametersAsGesture(cabinetPresetChanges(paramValuesFromConfig(preset.config)));
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        // A preset holds the default environment and model options, so both return to their defaults (empty strings). The custom
        // speaker is kept: a preset does not replace it, and the Custom choice still works after a load.
        extra_.environmentJson.clear();
        extra_.modelOptionsJson.clear();
        parsed_ = parseExtra(extra_);
        ++extraRevision_;
        loadedPreset_ = index;
        due_.presets = true;
    }
    // One refresh for the whole load. The parameter changes and the extra change arrive together, so the worker gets one request.
    refreshNow();
    return PresetReply{true, index, {}};
}

void BoxwrightProcessor::setSnapshotValuesAsGesture(const SnapshotValues& values) {
    // One gesture per parameter, begun before any value is set and ended after, as setParametersAsGesture does. The values are
    // normalised, so each one is set exactly as it was stored (no conversion from plain units).
    for (const ParamIndex i : kSnapshotParams) {
        if (auto* p = parameters_[indexOf(i)]) p->beginChangeGesture();
    }
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        if (auto* p = parameters_[indexOf(kSnapshotParams[k])]) p->setValueNotifyingHost(values[k]);
    }
    for (const ParamIndex i : kSnapshotParams) {
        if (auto* p = parameters_[indexOf(i)]) p->endChangeGesture();
    }
}

SnapshotValues BoxwrightProcessor::currentSnapshotValues() const noexcept {
    SnapshotValues out{};
    for (std::size_t k = 0; k < kSnapshotParamCount; ++k) {
        const juce::RangedAudioParameter* p = parameters_[indexOf(kSnapshotParams[k])];
        const float value = p != nullptr ? p->getValue() : snapshotDefaults_[k];
        out[k] = std::isfinite(value) ? value : snapshotDefaults_[k];
    }
    return out;
}

SnapshotStatus BoxwrightProcessor::snapshotStatusLocked() const {
    SnapshotStatus status;
    status.active = bank_.active;
    for (std::size_t s = 0; s < kSnapshotSlotCount; ++s) status.filled[s] = bank_.slots[s].has_value();
    if (bank_.active) {
        const std::optional<Snapshot>& stored = bank_.slots[slotIndex(*bank_.active)];
        if (stored) {
            status.differs = snapshotValuesDiffer(currentSnapshotValues(), stored->values) || extraDiffers(extra_, stored->extra);
        }
    }
    return status;
}

SnapshotSlot BoxwrightProcessor::toggleTargetLocked() const {
    if (bank_.active) return *bank_.active == SnapshotSlot::A ? SnapshotSlot::B : SnapshotSlot::A;
    // Nothing is active yet: A, unless A is empty and B holds a snapshot. The page's toggle follows the same rule (snapshot-model.js).
    const bool aFilled = bank_.slots[slotIndex(SnapshotSlot::A)].has_value();
    const bool bFilled = bank_.slots[slotIndex(SnapshotSlot::B)].has_value();
    return (aFilled || !bFilled) ? SnapshotSlot::A : SnapshotSlot::B;
}

void BoxwrightProcessor::updateSnapshotStatus() {
    std::lock_guard<std::mutex> lock(stateMutex_);
    const SnapshotStatus next = snapshotStatusLocked();
    const bool same = next.active == snapshotStatus_.active && next.filled == snapshotStatus_.filled &&
                      next.differs == snapshotStatus_.differs;
    if (!same) {
        snapshotStatus_ = next;
        due_.snapshots = true;
    }
}

std::optional<std::string> BoxwrightProcessor::validateExportOptions(const ExportOptions& options) {
    if (!exportRateAllowed(options.sampleRate)) return "unsupported sample rate";
    if (!exportLengthAllowed(options.length)) return "unsupported IR length";
    if (!parseExportFormat(options.format)) return "unsupported format";
    return std::nullopt;
}

bool BoxwrightProcessor::startExport(const ExportOptions& options, const std::string& path, ExportDone done,
                                     std::string& error) {
    if (const auto problem = validateExportOptions(options)) {
        error = *problem;
        return false;
    }
    const auto format = parseExportFormat(options.format);
    RenderRequest request = buildExportRequest(options);
    if (!request.valid()) {
        error = joinErrors(request.errors);
        return false;
    }
    if (!exporter_->start(std::move(request), path, *format, std::move(done))) {
        error = "an export is already running";
        return false;
    }
    return true;
}

RenderRequest BoxwrightProcessor::currentRequest() const {
    return buildRequest(sampleRate_.load());
}

RenderRequest BoxwrightProcessor::buildExportRequest(const ExportOptions& options) const {
    const ParamValues values = readParamValues(raw_);
    RenderRequest request;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        request = makeRenderRequest(values, parsed_, options.sampleRate);
    }
    // The export names its own IR length; the parameter only sets the plugin's own length.
    request.spec.irLength = options.length;
    request.hash = bw::hashConfig(request.config, request.spec);
    return request;
}

std::optional<RenderRequest> BoxwrightProcessor::lastValidRequest() const {
    std::lock_guard<std::mutex> lock(stateMutex_);
    return lastValid_;
}

std::shared_ptr<const bw::IrResult> BoxwrightProcessor::latestResult() const {
    std::lock_guard<std::mutex> lock(stateMutex_);
    return latest_;
}

StatusInfo BoxwrightProcessor::status() const {
    std::lock_guard<std::mutex> lock(stateMutex_);
    return status_;
}

void BoxwrightProcessor::timerCallback() {
    // Parameter and state changes can come from any thread (a host automates on the audio thread), so they are found here by
    // comparing values. A listener would run on that thread, and the audio thread must not take part in the build pipeline.
    const auto now = snapshotParameters();
    const double rate = sampleRate_.load();
    bool changed = false;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        changed = !snapshotValid_ || now != lastSnapshot_ || extraRevision_ != lastRevision_ || rate != lastRate_;
        if (changed) {
            lastSnapshot_ = now;
            lastRevision_ = extraRevision_;
            lastRate_ = rate;
            snapshotValid_ = true;
        }
    }
    if (changed) refreshNow();
    drainOutcomes();
}

std::array<float, kParamCount> BoxwrightProcessor::snapshotParameters() const noexcept {
    std::array<float, kParamCount> out{};
    for (std::size_t i = 0; i < kParamCount; ++i) out[i] = raw_[i]->load();
    return out;
}

RenderRequest BoxwrightProcessor::buildRequest(double sampleRate) const {
    const ParamValues values = readParamValues(raw_);
    std::lock_guard<std::mutex> lock(stateMutex_);
    return makeRenderRequest(values, parsed_, sampleRate);
}

void BoxwrightProcessor::applyOutcome(const BuildOutcome& outcome) {
    std::lock_guard<std::mutex> lock(stateMutex_);
    if (outcome.ok && outcome.result) {
        latest_ = outcome.result;
        latestGeneration_ = outcome.generation;
        latestSampleRate_ = outcome.sampleRate;
        buildError_.clear();
        due_.diagnostics = true;
        due_.ir = true;
    } else if (!outcome.error.empty()) {
        buildError_ = outcome.error;
    }
}

void BoxwrightProcessor::updateStatus() {
    const bool generating = worker_->busy();  // the worker's own lock; taken first, so the lock order stays stateMutex_ → worker
    std::lock_guard<std::mutex> lock(stateMutex_);
    std::vector<std::string> errors = request_.errors;
    if (!buildError_.empty()) errors.push_back(buildError_);
    StatusInfo next = makeStatus(request_.config, errors, generating);
    if (!sameStatus(next, status_)) {
        status_ = std::move(next);
        due_.status = true;
    }
}

void BoxwrightProcessor::ensureOfflineIr() {
    // An offline render runs as fast as the host can manage, not in real time, so the IR is built here, synchronously, before
    // the block that uses it. The check compares values, so an unchanged state costs 34 loads per block.
    const auto now = snapshotParameters();
    const double rate = sampleRate_.load();
    bool unchanged = false;
    std::uint64_t revision = 0;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        revision = extraRevision_;
        unchanged = offlineReady_ && now == offlineSnapshot_ && revision == offlineRevision_ && rate == offlineRate_;
    }
    if (unchanged) return;

    const RenderRequest request = buildRequest(rate);
    std::optional<RenderRequest> toBuild;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        request_ = request;
        if (request.valid()) {
            lastValid_ = request;
            toBuild = request;
        } else if (lastValid_) {
            lastValid_ = atSampleRate(*lastValid_, rate);
            toBuild = lastValid_;
        }
    }
    // buildNow() queues the IR; the processBlock that follows installs it before its first sample.
    if (toBuild) applyOutcome(offlineWorker_->buildNow(*toBuild));
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        offlineSnapshot_ = now;
        offlineRevision_ = revision;
        offlineRate_ = rate;
        offlineReady_ = true;
    }
    updateStatus();
}

}  // namespace bw::plugin
