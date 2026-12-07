// ParamMapper.cpp: UI units to SI. Every conversion is a fixed decimal factor, so a default value maps to exactly the
// number the core default config holds (PARAMS.md §1: "Defaults equal bw::presets::defaultConfig()").
#include "ParamMapper.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>

#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"

namespace bw::plugin {
namespace {

constexpr double kMetresPerCm = 0.01;
constexpr double kMetresPerMm = 0.001;
constexpr double kFractionPerPercent = 0.01;

int clampIndex(int value, int lo, int hi) noexcept { return std::clamp(value, lo, hi); }

bw::BackType backTypeFromIndex(int i) noexcept {
    switch (i) {
    case 1: return bw::BackType::Open;
    case 2: return bw::BackType::HalfOpen;
    default: return bw::BackType::Closed;
    }
}

bw::EdgeProfile edgeFromIndex(int i) noexcept {
    switch (i) {
    case 1: return bw::EdgeProfile::Chamfer;
    case 2: return bw::EdgeProfile::Roundover;
    default: return bw::EdgeProfile::Square;
    }
}

bw::WiringKind wiringFromIndex(int i) noexcept {
    switch (i) {
    case 1: return bw::WiringKind::Parallel;
    case 2: return bw::WiringKind::Series;
    case 3: return bw::WiringKind::SeriesParallel;
    default: return bw::WiringKind::Auto;
    }
}

bw::MicReference referenceFromIndex(int i) noexcept {
    switch (i) {
    case 1: return bw::MicReference::ConeRim;
    case 2: return bw::MicReference::BafflePlane;
    default: return bw::MicReference::DustCap;
    }
}

bw::Normalization normalizationFromIndex(int i) noexcept {
    switch (i) {
    case 1: return bw::Normalization::Peak;
    case 2: return bw::Normalization::Loudness;
    default: return bw::Normalization::None;
    }
}

template <typename T>
void appendAll(std::vector<T>& to, const std::vector<T>& from) {
    to.insert(to.end(), from.begin(), from.end());
}

float rawValue(const RawParams& raw, ParamIndex p) noexcept { return raw[indexOf(p)]->load(); }

int choiceValue(const RawParams& raw, ParamIndex p) noexcept {
    return static_cast<int>(std::lround(rawValue(raw, p)));
}

bool boolValue(const RawParams& raw, ParamIndex p) noexcept { return rawValue(raw, p) >= 0.5f; }

}  // namespace

ParamValues readParamValues(const RawParams& raw) noexcept {
    ParamValues v;
    v.layout = choiceValue(raw, ParamIndex::layout);
    v.width = rawValue(raw, ParamIndex::width);
    v.height = rawValue(raw, ParamIndex::height);
    v.depth = rawValue(raw, ParamIndex::depth);
    v.wallThicknessMm = rawValue(raw, ParamIndex::wallThickness);
    v.baffleThicknessMm = rawValue(raw, ParamIndex::baffleThickness);
    v.backThicknessMm = rawValue(raw, ParamIndex::backThickness);
    v.backType = choiceValue(raw, ParamIndex::backType);
    v.openingHeightPct = rawValue(raw, ParamIndex::openingHeight);
    v.liningThicknessMm = rawValue(raw, ParamIndex::liningThickness);
    v.liningCoveragePct = rawValue(raw, ParamIndex::liningCoverage);
    v.fillFractionPct = rawValue(raw, ParamIndex::fillFraction);
    v.grilleCloth = boolValue(raw, ParamIndex::grilleCloth);
    v.mounting = choiceValue(raw, ParamIndex::mounting);
    v.cutoutDiameterCm = rawValue(raw, ParamIndex::cutoutDiameter);
    v.edgeProfile = choiceValue(raw, ParamIndex::edgeProfile);
    v.edgeSizeMm = rawValue(raw, ParamIndex::edgeSize);
    v.speaker = choiceValue(raw, ParamIndex::speaker);
    v.wiring = choiceValue(raw, ParamIndex::wiring);
    v.ampOutputResistance = rawValue(raw, ParamIndex::ampOutputResistance);
    v.mic = choiceValue(raw, ParamIndex::mic);
    v.micSpeaker = choiceValue(raw, ParamIndex::micSpeaker);
    v.micOffsetXCm = rawValue(raw, ParamIndex::micOffsetX);
    v.micOffsetYCm = rawValue(raw, ParamIndex::micOffsetY);
    v.micDistanceCm = rawValue(raw, ParamIndex::micDistance);
    v.micReference = choiceValue(raw, ParamIndex::micReference);
    v.micTiltDeg = rawValue(raw, ParamIndex::micTilt);
    v.micTiltAzimuthDeg = rawValue(raw, ParamIndex::micTiltAzimuth);
    v.irLength = choiceValue(raw, ParamIndex::irLength);
    v.normalization = choiceValue(raw, ParamIndex::normalization);
    v.trimDelay = boolValue(raw, ParamIndex::trimDelay);
    v.outputGainDb = rawValue(raw, ParamIndex::outputGain);
    v.mixPct = rawValue(raw, ParamIndex::mix);
    v.bypass = boolValue(raw, ParamIndex::bypass);
    return v;
}

MappedConfig mapToConfig(const ParamValues& p, const ParsedExtra& extra) {
    MappedConfig out;
    bw::CabinetConfig& c = out.config;
    bw::Cabinet& cab = c.cabinet;

    cab.layout = layoutFromIndex(p.layout);
    cab.width = p.width * kMetresPerCm;
    cab.height = p.height * kMetresPerCm;
    cab.depth = p.depth * kMetresPerCm;
    cab.wallThickness = p.wallThicknessMm * kMetresPerMm;
    cab.baffleThickness = p.baffleThicknessMm * kMetresPerMm;
    cab.backThickness = p.backThicknessMm * kMetresPerMm;
    cab.backType = backTypeFromIndex(p.backType);
    cab.liningThickness = p.liningThicknessMm * kMetresPerMm;
    cab.liningCoverage = p.liningCoveragePct * kFractionPerPercent;
    cab.fillFraction = p.fillFractionPct * kFractionPerPercent;
    cab.grilleCloth = p.grilleCloth;

    // Half-open back (MODEL §5.5, bw::validate): the opening spans the full internal width and openingHeight of the
    // internal back height. Its top edge is the top of the internal back, so the centre sits half an opening below
    // it. Closed and open backs keep the core defaults (0), which is what presets::defaultConfig() holds.
    if (cab.backType == bw::BackType::HalfOpen) {
        const double innerWidth = cab.width - 2.0 * cab.wallThickness;
        const double innerHeight = cab.height - 2.0 * cab.wallThickness;
        cab.openingWidth = innerWidth;
        cab.openingHeight = p.openingHeightPct * kFractionPerPercent * innerHeight;
        cab.openingCenterY = cab.height - cab.wallThickness - 0.5 * cab.openingHeight;
    }

    c.mounting.mounting = p.mounting == 0 ? bw::Mounting::FrontLoaded : bw::Mounting::RearLoaded;
    c.mounting.cutoutRadius = 0.5 * p.cutoutDiameterCm * kMetresPerCm;
    c.mounting.edgeProfile = edgeFromIndex(p.edgeProfile);
    c.mounting.edgeSize = p.edgeSizeMm * kMetresPerMm;

    // Speaker: the built-ins in presets order, then Custom (PARAMS.md §1). Custom without a stored preset is the default
    // speaker. A stored preset that fails to parse blocks generation while Custom is selected.
    const std::vector<bw::SpeakerPreset> speakers = bw::presets::builtinSpeakers();
    const int customIndex = static_cast<int>(speakers.size());
    const int speakerChoice = clampIndex(p.speaker, 0, customIndex);
    if (speakerChoice < customIndex) {
        c.speaker = speakers[static_cast<std::size_t>(speakerChoice)];
    } else {
        c.speaker = extra.hasCustomSpeaker ? extra.customSpeaker : speakers.front();
        appendAll(out.errors, extra.customSpeakerErrors);
    }

    c.wiring.kind = wiringFromIndex(p.wiring);
    c.amp.outputResistance = p.ampOutputResistance;

    const std::vector<bw::MicModel> mics = bw::presets::builtinMics();
    c.mic.model = mics[static_cast<std::size_t>(clampIndex(p.mic, 0, static_cast<int>(mics.size()) - 1))];
    c.mic.offsetX = p.micOffsetXCm * kMetresPerCm;
    c.mic.offsetY = p.micOffsetYCm * kMetresPerCm;
    c.mic.distance = p.micDistanceCm * kMetresPerCm;
    c.mic.reference = referenceFromIndex(p.micReference);
    c.mic.tiltDeg = p.micTiltDeg;
    c.mic.tiltAzimuthDeg = p.micTiltAzimuthDeg;

    c.output.normalization = normalizationFromIndex(p.normalization);
    c.output.trimBulkDelay = p.trimDelay;
    c.environment = extra.environment;
    c.model = extra.model;
    appendAll(out.errors, extra.settingsErrors);

    // Drivers: a Custom layout keeps the stored positions, which applyLayout then leaves alone. Every other layout is
    // rebuilt from the layout at the current size (PARAMS.md §3).
    if (cab.layout == bw::Layout::Custom) {
        appendAll(out.errors, extra.customDriverErrors);
        cab.drivers = extra.customDrivers;
    }
    bw::applyLayout(c);

    // The mic choice is the driver number (1..4), clamped to the drivers the layout actually has.
    const int driverCount = static_cast<int>(cab.drivers.size());
    c.mic.speakerIndex = clampIndex(p.micSpeaker, 0, std::max(driverCount - 1, 0));
    return out;
}

bw::RenderSpec mapToRenderSpec(const ParamValues& p, double sampleRate) {
    bw::RenderSpec spec;
    spec.sampleRate = sampleRate;
    spec.irLength = kIrLengthChoices[clampIndex(p.irLength, 0, static_cast<int>(std::size(kIrLengthChoices)) - 1)];
    return spec;
}

RenderRequest makeRenderRequest(const ParamValues& values, const ParsedExtra& extra, double sampleRate) {
    MappedConfig mapped = mapToConfig(values, extra);
    RenderRequest request;
    request.config = std::move(mapped.config);
    request.spec = mapToRenderSpec(values, sampleRate);
    request.errors = std::move(mapped.errors);
    appendAll(request.errors, bw::validate(request.config));
    request.hash = bw::hashConfig(request.config, request.spec);
    return request;
}

bw::Layout layoutFromIndex(int index) noexcept {
    switch (clampIndex(index, 0, 4)) {
    case 1: return bw::Layout::L2x12;
    case 2: return bw::Layout::L4x12;
    case 3: return bw::Layout::L4x12Oversized;
    case 4: return bw::Layout::Custom;
    default: return bw::Layout::L1x12;
    }
}

float gainDbToLinear(float db) noexcept {
    return static_cast<float>(std::pow(10.0, static_cast<double>(db) / 20.0));
}

std::vector<std::string> speakerChoiceLabels() {
    std::vector<std::string> labels;
    for (const auto& speaker : bw::presets::builtinSpeakers()) labels.push_back(speaker.name);
    labels.emplace_back("Custom");
    return labels;
}

std::vector<std::string> micChoiceLabels() {
    std::vector<std::string> labels;
    for (const auto& mic : bw::presets::builtinMics()) labels.push_back(mic.name);
    return labels;
}

}  // namespace bw::plugin
