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
    for (std::size_t i = 0; i < kParamCount; ++i) raw_[i] = apvts_.getRawParameterValue(kParamIds[i]);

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
    if (in != out) return false;
    return in == juce::AudioChannelSet::mono() || in == juce::AudioChannelSet::stereo();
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
    if (values.bypass) return;

    // PARAMS.md §1: mix is dry/wet, outputGain is post-convolution gain. Neither is part of the IR.
    mix_.setTargetValue(values.mixPct * 0.01f);
    gain_.setTargetValue(gainDbToLinear(values.outputGainDb));

    const int channelCount = std::min(buffer.getNumChannels(), 2);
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

void BoxwrightProcessor::getStateInformation(juce::MemoryBlock& destData) {
    // PARAMS.md §2: the APVTS tree, plus one child "Extra" that carries the stateVersion and the JSON settings.
    juce::ValueTree state = apvts_.copyState();
    for (int i = state.getNumChildren() - 1; i >= 0; --i) {
        if (state.getChild(i).hasType(kExtraNodeType)) state.removeChild(i, nullptr);
    }
    ExtraState extra;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        extra = extra_;
    }
    state.appendChild(writeExtraTree(extra), nullptr);
    const std::unique_ptr<juce::XmlElement> xml(state.createXml());
    if (xml) copyXmlToBinary(*xml, destData);
}

void BoxwrightProcessor::setStateInformation(const void* data, int sizeInBytes) {
    const std::unique_ptr<juce::XmlElement> xml(getXmlFromBinary(data, sizeInBytes));
    if (xml == nullptr) return;
    const juce::ValueTree tree = juce::ValueTree::fromXml(*xml);
    if (!tree.isValid() || !tree.hasType(apvts_.state.getType())) return;

    std::vector<std::string> warnings;
    const ExtraState extra = readExtraTree(tree.getChildWithName(kExtraNodeType), warnings);
    for (const auto& warning : warnings) juce::Logger::writeToLog("Boxwright: " + juce::String(warning));

    // The Extra child stays out of the APVTS tree; getStateInformation writes it back from extra_.
    juce::ValueTree parameters = tree.createCopy();
    for (int i = parameters.getNumChildren() - 1; i >= 0; --i) {
        if (parameters.getChild(i).hasType(kExtraNodeType)) parameters.removeChild(i, nullptr);
    }
    apvts_.replaceState(parameters);
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        extra_ = extra;
        parsed_ = parseExtra(extra_);
        ++extraRevision_;
    }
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
    std::shared_ptr<const bw::IrResult> result;
    std::uint64_t generation = 0;
    double sampleRate = 0.0;
    bool wantGeometry = false;
    CabinetConfig geometryConfig;
    StatusInfo status;
    Due due;
    {
        std::lock_guard<std::mutex> lock(stateMutex_);
        result = latest_;
        generation = latestGeneration_;
        sampleRate = latestSampleRate_;
        wantGeometry = due_.geometry && lastValid_.has_value();
        if (wantGeometry) geometryConfig = lastValid_->config;
        status = status_;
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
    return out;
}

void BoxwrightProcessor::requestAllEvents() {
    std::lock_guard<std::mutex> lock(stateMutex_);
    due_ = Due{true, true, true, true};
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

void BoxwrightProcessor::setParametersAsGesture(std::initializer_list<std::pair<ParamIndex, float>> changes) {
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
