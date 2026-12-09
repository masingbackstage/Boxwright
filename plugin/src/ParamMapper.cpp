// ParamMapper.cpp: UI units to SI. Every conversion is a fixed decimal factor, so a default value maps to exactly the
// number the core default config holds (PARAMS.md §1: "Defaults equal bw::presets::defaultConfig()").
#include "ParamMapper.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>

#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/physics/materials.hpp"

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

// The panel material ID at a choice index, clamped to the core's list (PARAMS.md §1).
std::string panelMaterialIdFromIndex(int i) {
    const auto& materials = bw::panelMaterials();
    return materials[static_cast<std::size_t>(clampIndex(i, 0, static_cast<int>(materials.size()) - 1))].id;
}

bw::PanelBoundary panelBoundaryFromIndex(int i) noexcept {
    return i == 1 ? bw::PanelBoundary::Clamped : bw::PanelBoundary::SimplySupported;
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

// The inverses of the index maps above, for paramValuesFromConfig. Each returns the index of the same choice (PARAMS.md §1).
int layoutIndexOf(bw::Layout layout) noexcept {
    switch (layout) {
    case bw::Layout::L2x12: return 1;
    case bw::Layout::L4x12: return 2;
    case bw::Layout::L4x12Oversized: return 3;
    case bw::Layout::Custom: return 4;
    case bw::Layout::L4x12Slant: return 5;
    default: return 0;
    }
}

int backTypeIndexOf(bw::BackType type) noexcept {
    switch (type) {
    case bw::BackType::Open: return 1;
    case bw::BackType::HalfOpen: return 2;
    default: return 0;
    }
}

int mountingIndexOf(bw::Mounting mounting) noexcept {
    return mounting == bw::Mounting::FrontLoaded ? 0 : 1;
}

int edgeIndexOf(bw::EdgeProfile edge) noexcept {
    switch (edge) {
    case bw::EdgeProfile::Chamfer: return 1;
    case bw::EdgeProfile::Roundover: return 2;
    default: return 0;
    }
}

int wiringIndexOf(bw::WiringKind kind) noexcept {
    switch (kind) {
    case bw::WiringKind::Parallel: return 1;
    case bw::WiringKind::Series: return 2;
    case bw::WiringKind::SeriesParallel: return 3;
    default: return 0;
    }
}

// The choice index of the built-in at `builtin` (PARAMS.md §1). The first kCustomSpeakerChoice built-ins keep their index, and the
// ones after them come after Custom.
int speakerChoiceOfBuiltin(int builtin) { return builtin < kCustomSpeakerChoice ? builtin : builtin + 1; }

// The built-in at a choice index other than Custom. The caller checks for Custom first.
int builtinOfSpeakerChoice(int choice) { return choice < kCustomSpeakerChoice ? choice : choice - 1; }

// The choice index of a speaker among the built-ins, or the Custom index when it is not one of them (PARAMS.md §1).
int speakerIndexOf(const bw::SpeakerPreset& speaker) {
    const std::vector<bw::SpeakerPreset> speakers = bw::presets::builtinSpeakers();
    for (std::size_t i = 0; i < speakers.size(); ++i) {
        if (speakers[i].id == speaker.id) return speakerChoiceOfBuiltin(static_cast<int>(i));
    }
    return kCustomSpeakerChoice;
}

// The index of a panel material among the core's, or 0 (birch plywood, the default) for an ID the core does not hold.
int panelMaterialIndexOf(const std::string& id) {
    const auto& materials = bw::panelMaterials();
    for (std::size_t i = 0; i < materials.size(); ++i) {
        if (materials[i].id == id) return static_cast<int>(i);
    }
    return 0;
}

int panelBoundaryIndexOf(bw::PanelBoundary boundary) noexcept {
    return boundary == bw::PanelBoundary::Clamped ? 1 : 0;
}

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
    v.slantAngleDeg = rawValue(raw, ParamIndex::slantAngle);
    v.enablePanels = boolValue(raw, ParamIndex::enablePanels);
    v.panelMaterial = choiceValue(raw, ParamIndex::panelMaterial);
    v.tolex = boolValue(raw, ParamIndex::tolex);
    v.panelBoundary = choiceValue(raw, ParamIndex::panelBoundary);
    return v;
}

ParamValues paramValuesFromConfig(const bw::CabinetConfig& config) {
    const bw::Cabinet& cab = config.cabinet;
    ParamValues v;
    v.layout = layoutIndexOf(cab.layout);
    v.width = static_cast<float>(cab.width / kMetresPerCm);
    v.height = static_cast<float>(cab.height / kMetresPerCm);
    v.depth = static_cast<float>(cab.depth / kMetresPerCm);
    v.wallThicknessMm = static_cast<float>(cab.wallThickness / kMetresPerMm);
    v.baffleThicknessMm = static_cast<float>(cab.baffleThickness / kMetresPerMm);
    v.backThicknessMm = static_cast<float>(cab.backThickness / kMetresPerMm);
    v.backType = backTypeIndexOf(cab.backType);
    if (cab.backType == bw::BackType::HalfOpen) {
        // The inverse of the opening height in mapToConfig: a percentage of the internal back height.
        const double innerHeight = cab.height - 2.0 * cab.wallThickness;
        v.openingHeightPct = static_cast<float>(100.0 * cab.openingHeight / innerHeight);
    }
    v.liningThicknessMm = static_cast<float>(cab.liningThickness / kMetresPerMm);
    v.liningCoveragePct = static_cast<float>(cab.liningCoverage / kFractionPerPercent);
    v.fillFractionPct = static_cast<float>(cab.fillFraction / kFractionPerPercent);
    v.grilleCloth = cab.grilleCloth;
    v.mounting = mountingIndexOf(config.mounting.mounting);
    v.cutoutDiameterCm = static_cast<float>(2.0 * config.mounting.cutoutRadius / kMetresPerCm);
    v.edgeProfile = edgeIndexOf(config.mounting.edgeProfile);
    v.edgeSizeMm = static_cast<float>(config.mounting.edgeSize / kMetresPerMm);
    v.speaker = speakerIndexOf(config.speaker);
    v.wiring = wiringIndexOf(config.wiring.kind);
    v.ampOutputResistance = static_cast<float>(config.amp.outputResistance);
    v.slantAngleDeg = static_cast<float>(cab.slantAngleDeg);
    v.enablePanels = config.model.enablePanels;
    v.panelMaterial = panelMaterialIndexOf(cab.materialId);
    v.tolex = cab.tolex;
    v.panelBoundary = panelBoundaryIndexOf(cab.panelBoundary);
    return v;
}

std::vector<std::pair<ParamIndex, float>> cabinetPresetChanges(const ParamValues& v) {
    return {
        {ParamIndex::layout, static_cast<float>(v.layout)},
        {ParamIndex::width, v.width},
        {ParamIndex::height, v.height},
        {ParamIndex::depth, v.depth},
        {ParamIndex::wallThickness, v.wallThicknessMm},
        {ParamIndex::baffleThickness, v.baffleThicknessMm},
        {ParamIndex::backThickness, v.backThicknessMm},
        {ParamIndex::backType, static_cast<float>(v.backType)},
        {ParamIndex::openingHeight, v.openingHeightPct},
        {ParamIndex::liningThickness, v.liningThicknessMm},
        {ParamIndex::liningCoverage, v.liningCoveragePct},
        {ParamIndex::fillFraction, v.fillFractionPct},
        {ParamIndex::grilleCloth, v.grilleCloth ? 1.0f : 0.0f},
        {ParamIndex::mounting, static_cast<float>(v.mounting)},
        {ParamIndex::cutoutDiameter, v.cutoutDiameterCm},
        {ParamIndex::edgeProfile, static_cast<float>(v.edgeProfile)},
        {ParamIndex::edgeSize, v.edgeSizeMm},
        {ParamIndex::speaker, static_cast<float>(v.speaker)},
        {ParamIndex::wiring, static_cast<float>(v.wiring)},
        {ParamIndex::ampOutputResistance, v.ampOutputResistance},
        {ParamIndex::slantAngle, v.slantAngleDeg},
        {ParamIndex::enablePanels, v.enablePanels ? 1.0f : 0.0f},
        {ParamIndex::panelMaterial, static_cast<float>(v.panelMaterial)},
        {ParamIndex::tolex, v.tolex ? 1.0f : 0.0f},
        {ParamIndex::panelBoundary, static_cast<float>(v.panelBoundary)},
    };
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

    // The slant angle belongs to the slanted layout. The core rejects a nonzero angle on any other layout, so the angle is sent only
    // with that layout and is zero otherwise (PARAMS.md §1). The UI says so beside the control.
    cab.slantAngleDeg = cab.layout == bw::Layout::L4x12Slant ? static_cast<double>(p.slantAngleDeg) : 0.0;

    // Panels (MODEL §9): the material is one of the core's panelMaterials(), by index; tolex and the boundary are as set.
    cab.materialId = panelMaterialIdFromIndex(p.panelMaterial);
    cab.tolex = p.tolex;
    cab.panelBoundary = panelBoundaryFromIndex(p.panelBoundary);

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

    // Speaker: the built-ins in presets order, with Custom at kCustomSpeakerChoice (PARAMS.md §1). Custom without a stored preset
    // is the default speaker. A stored preset that fails to parse blocks generation while Custom is selected.
    const std::vector<bw::SpeakerPreset> speakers = bw::presets::builtinSpeakers();
    // The built-ins and Custom, so the largest index is the number of built-ins.
    const int speakerChoice = clampIndex(p.speaker, 0, static_cast<int>(speakers.size()));
    if (speakerChoice != kCustomSpeakerChoice) {
        c.speaker = speakers[static_cast<std::size_t>(builtinOfSpeakerChoice(speakerChoice))];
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
    // The panel parameter wins over the modelOptionsJson value, which is read first (PARAMS.md §1, §2).
    c.model.enablePanels = p.enablePanels;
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
    switch (clampIndex(index, 0, 5)) {
    case 1: return bw::Layout::L2x12;
    case 2: return bw::Layout::L4x12;
    case 3: return bw::Layout::L4x12Oversized;
    case 4: return bw::Layout::Custom;
    case 5: return bw::Layout::L4x12Slant;
    default: return bw::Layout::L1x12;
    }
}

float gainDbToLinear(float db) noexcept {
    return static_cast<float>(std::pow(10.0, static_cast<double>(db) / 20.0));
}

std::vector<std::string> speakerChoiceLabels() {
    const std::vector<bw::SpeakerPreset> speakers = bw::presets::builtinSpeakers();
    std::vector<std::string> labels;
    for (int choice = 0; choice <= static_cast<int>(speakers.size()); ++choice) {
        labels.push_back(choice == kCustomSpeakerChoice
                             ? std::string("Custom")
                             : speakers[static_cast<std::size_t>(builtinOfSpeakerChoice(choice))].name);
    }
    return labels;
}

std::vector<std::string> micChoiceLabels() {
    std::vector<std::string> labels;
    for (const auto& mic : bw::presets::builtinMics()) labels.push_back(mic.name);
    return labels;
}

std::vector<std::string> panelMaterialChoiceLabels() {
    std::vector<std::string> labels;
    for (const auto& material : bw::panelMaterials()) labels.push_back(material.name);
    return labels;
}

}  // namespace bw::plugin
