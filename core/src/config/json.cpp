// JSON (de)serialization of CabinetConfig, SpeakerPreset and MicModel (ARCHITECTURE.md §2, schema v1).
//
// Keys are the C++ member names exactly (camelCase; "Re", "Bl", … for the Thiele–Small set), and enums use the
// lowercase names in the tables below. Those strings are part of the file format: renaming one is a schema change.
//
// Reading is partial-friendly. A key that is absent leaves the member at its default, so a hand-written file only
// has to state what differs from the defaults. Unknown keys are ignored so that older builds can open files that
// add fields; a change that alters the meaning of existing keys must bump schemaVersion instead.
//
// Exactness: nlohmann::json writes each double with enough digits to parse back to the same value, so save → load
// reproduces every value bit for bit. NaN and infinity have no JSON form (nlohmann writes null), so saveConfigFile
// refuses them. The reader rejects null in a required number and names the field, rather than silently keeping the
// default.
#include "boxwright/config/json.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "boxwright/config/layouts.hpp"

namespace bw {
namespace {

using nlohmann::json;

// ----------------------------------------------------------------------------------------- enum names
template <typename E, std::size_t N>
using NameTable = std::array<std::pair<E, std::string_view>, N>;

constexpr NameTable<PanelBoundary, 2> kPanelBoundaryNames{{
    {PanelBoundary::SimplySupported, "simply-supported"},
    {PanelBoundary::Clamped, "clamped"},
}};

constexpr NameTable<BackType, 3> kBackTypeNames{{
    {BackType::Closed, "closed"},
    {BackType::Open, "open"},
    {BackType::HalfOpen, "half-open"},
}};
constexpr NameTable<Mounting, 2> kMountingNames{{
    {Mounting::FrontLoaded, "front-loaded"},
    {Mounting::RearLoaded, "rear-loaded"},
}};
constexpr NameTable<EdgeProfile, 3> kEdgeProfileNames{{
    {EdgeProfile::Square, "square"},
    {EdgeProfile::Chamfer, "chamfer"},
    {EdgeProfile::Roundover, "roundover"},
}};
constexpr NameTable<Layout, 6> kLayoutNames{{
    {Layout::L1x12, "1x12"},
    {Layout::L2x12, "2x12"},
    {Layout::L4x12, "4x12"},
    {Layout::L4x12Oversized, "4x12-oversized"},
    {Layout::Custom, "custom"},
    {Layout::L4x12Slant, "4x12-slant"},
}};
constexpr NameTable<WiringKind, 4> kWiringNames{{
    {WiringKind::Auto, "auto"},
    {WiringKind::Parallel, "parallel"},
    {WiringKind::Series, "series"},
    {WiringKind::SeriesParallel, "series-parallel"},
}};
constexpr NameTable<MicReference, 3> kMicReferenceNames{{
    {MicReference::DustCap, "dust-cap"},
    {MicReference::ConeRim, "cone-rim"},
    {MicReference::BafflePlane, "baffle-plane"},
}};
constexpr NameTable<Normalization, 3> kNormalizationNames{{
    {Normalization::None, "none"},
    {Normalization::Peak, "peak"},
    {Normalization::Loudness, "loudness"},
}};
constexpr NameTable<VoiceCoilModel, 2> kVoiceCoilNames{{
    {VoiceCoilModel::LR2, "lr2"},
    {VoiceCoilModel::Wright, "wright"},
}};
constexpr NameTable<BreakupModelKind, 3> kBreakupNames{{
    {BreakupModelKind::RigidOnly, "rigid"},
    {BreakupModelKind::ShellFE, "shell-fe"},
    {BreakupModelKind::ModalTable, "modal-table"},
}};

template <typename E, std::size_t N>
std::string allowedNames(const NameTable<E, N>& table) {
    std::string list;
    for (const auto& entry : table) {
        if (!list.empty()) list += ", ";
        list += '"';
        list += entry.second;
        list += '"';
    }
    return list;
}

template <typename E, std::size_t N>
std::optional<E> enumFromName(const NameTable<E, N>& table, std::string_view name) {
    for (const auto& entry : table) {
        if (entry.second == name) return entry.first;
    }
    return std::nullopt;
}

template <typename E, std::size_t N>
std::string enumToName(const NameTable<E, N>& table, E value) {
    for (const auto& entry : table) {
        if (entry.first == value) return std::string(entry.second);
    }
    // Only reachable for an integer cast to the enum type that is not one of its enumerators.
    throw std::runtime_error("config: enum value " + std::to_string(static_cast<int>(value)) + " has no JSON name");
}

// Short text for a JSON value in an error message: numbers by value, everything else by its type.
std::string describe(const json& v) {
    if (v.is_number()) return v.dump();
    return std::string(v.type_name());
}

// ----------------------------------------------------------------------------------- reading helpers
// Reads one JSON object into an existing C++ struct. An absent key leaves its member untouched, which is what makes
// partial configs valid. A present key must have the right type. Every error names the dotted path of the field
// (e.g. "cabinet.backType") so the user can find it in a hand-edited file.
class ObjectReader {
public:
    // `path` is the dotted location of this object; empty for the document root.
    ObjectReader(const json& value, std::string path) : value_(&value), path_(std::move(path)) {
        if (!value.is_object()) {
            throw std::runtime_error(where() + " must be a JSON object, got " + std::string(value.type_name()));
        }
    }

    void number(const char* key, double& out) const {
        if (const json* v = raw(key)) {
            if (!v->is_number()) fail(key, "expected a number, got " + describe(*v));
            out = v->get<double>();
        }
    }

    void optionalNumber(const char* key, std::optional<double>& out) const {
        if (const json* v = raw(key)) {
            if (v->is_null()) {
                out.reset();
                return;
            }
            if (!v->is_number()) fail(key, "expected a number, got " + describe(*v));
            out = v->get<double>();
        }
    }

    void integer(const char* key, int& out) const {
        if (const json* v = raw(key)) {
            // 4 and 4.0 are both accepted; 4.5, NaN and values outside int's range are not.
            const double d = v->is_number() ? v->get<double>() : std::numeric_limits<double>::quiet_NaN();
            const bool whole = d == std::trunc(d);
            if (!whole || d < std::numeric_limits<int>::min() || d > std::numeric_limits<int>::max()) {
                fail(key, "expected an integer, got " + describe(*v));
            }
            out = static_cast<int>(d);
        }
    }

    void boolean(const char* key, bool& out) const {
        if (const json* v = raw(key)) {
            if (!v->is_boolean()) fail(key, "expected true or false, got " + describe(*v));
            out = v->get<bool>();
        }
    }

    void text(const char* key, std::string& out) const {
        if (const json* v = raw(key)) {
            if (!v->is_string()) fail(key, "expected a string, got " + describe(*v));
            out = v->get<std::string>();
        }
    }

    void numbers(const char* key, std::vector<double>& out) const {
        if (const json* v = raw(key)) {
            if (!v->is_array()) fail(key, "expected an array of numbers, got " + describe(*v));
            std::vector<double> values;
            values.reserve(v->size());
            for (const json& element : *v) {
                if (!element.is_number()) fail(key, "array elements must be numbers, got " + describe(element));
                values.push_back(element.get<double>());
            }
            out = std::move(values);
        }
    }

    template <typename E, std::size_t N>
    void choice(const char* key, const NameTable<E, N>& table, E& out) const {
        if (const json* v = raw(key)) out = parseChoice(key, table, *v);
    }

    template <typename E, std::size_t N>
    void optionalChoice(const char* key, const NameTable<E, N>& table, std::optional<E>& out) const {
        if (const json* v = raw(key)) {
            if (v->is_null()) {
                out.reset();
            } else {
                out = parseChoice(key, table, *v);
            }
        }
    }

    // Child object at `key`, or nullopt if the key is absent.
    std::optional<ObjectReader> object(const char* key) const {
        if (const json* v = raw(key)) return ObjectReader(*v, field(key));
        return std::nullopt;
    }

    // Array of objects at `key`, or nullopt if the key is absent. Element paths carry their index: "drivers[2]".
    std::optional<std::vector<ObjectReader>> objects(const char* key) const {
        const json* v = raw(key);
        if (v == nullptr) return std::nullopt;
        if (!v->is_array()) fail(key, "expected an array, got " + describe(*v));
        std::vector<ObjectReader> elements;
        elements.reserve(v->size());
        for (std::size_t i = 0; i < v->size(); ++i) {
            elements.emplace_back((*v)[i], field(key) + "[" + std::to_string(i) + "]");
        }
        return elements;
    }

private:
    [[noreturn]] void fail(const char* key, const std::string& problem) const {
        throw std::runtime_error("config field '" + field(key) + "': " + problem);
    }

    std::string field(const char* key) const { return path_.empty() ? std::string(key) : path_ + "." + key; }

    std::string where() const {
        return path_.empty() ? std::string("config document") : "config field '" + path_ + "'";
    }

    // The member's JSON value, or nullptr when the key is absent. Null is returned as a value so that each reader
    // decides whether null is acceptable (only optional members accept it).
    const json* raw(const char* key) const {
        const auto it = value_->find(key);
        return it == value_->end() ? nullptr : &*it;
    }

    template <typename E, std::size_t N>
    E parseChoice(const char* key, const NameTable<E, N>& table, const json& v) const {
        if (!v.is_string()) fail(key, "expected one of " + allowedNames(table) + ", got " + describe(v));
        const std::string name = v.get<std::string>();
        if (const std::optional<E> value = enumFromName(table, name)) return *value;
        fail(key, "unknown value \"" + name + "\" (expected one of " + allowedNames(table) + ")");
    }

    const json* value_;
    std::string path_;
};

void readConeGeometry(const ObjectReader& o, ConeGeometry& g) {
    o.number("neckRadius", g.neckRadius);
    o.number("outerRadius", g.outerRadius);
    o.number("depth", g.depth);
    o.number("flare", g.flare);
    o.number("dustCapRadius", g.dustCapRadius);
    o.number("dustCapHeight", g.dustCapHeight);
    o.number("surroundWidth", g.surroundWidth);
    o.number("surroundHeight", g.surroundHeight);
    o.number("gasketThickness", g.gasketThickness);
    o.number("frameOpeningRadius", g.frameOpeningRadius);
    o.number("displacementVolume", g.displacementVolume);
}

void readShellMaterial(const ObjectReader& o, ShellMaterial& s) {
    o.number("youngsModulus", s.youngsModulus);
    o.number("density", s.density);
    o.number("thickness", s.thickness);
    o.number("poisson", s.poisson);
    o.number("lossFactor", s.lossFactor);
}

void readModalEntry(const ObjectReader& o, ModalEntry& e) {
    o.number("frequency", e.frequency);
    o.number("lossFactor", e.lossFactor);
    o.number("modalMass", e.modalMass);
    o.integer("nodalCircles", e.nodalCircles);
    o.numbers("s", e.s);
    o.numbers("axial", e.axial);
    o.numbers("radial", e.radial);
}

void readSpeaker(const ObjectReader& o, SpeakerPreset& s) {
    o.text("id", s.id);
    o.text("name", s.name);
    o.text("provenance", s.provenance);
    o.boolean("generic", s.generic);
    o.choice("voiceCoilModel", kVoiceCoilNames, s.voiceCoilModel);
    o.number("Re", s.Re);
    o.number("Le", s.Le);
    o.number("R2", s.R2);
    o.number("L2", s.L2);
    o.number("Kr", s.Kr);
    o.number("Xr", s.Xr);
    o.number("Ki", s.Ki);
    o.number("Xi", s.Xi);
    o.number("nominalImpedance", s.nominalImpedance);
    o.number("Bl", s.Bl);
    o.number("Mms", s.Mms);
    o.number("Cms", s.Cms);
    o.number("Rms", s.Rms);
    o.number("Sd", s.Sd);
    o.optionalNumber("datasheetFs", s.datasheetFs);
    o.optionalNumber("datasheetQes", s.datasheetQes);
    o.optionalNumber("datasheetQms", s.datasheetQms);
    o.optionalNumber("datasheetVas", s.datasheetVas);
    if (const auto g = o.object("geometry")) readConeGeometry(*g, s.geometry);
    o.choice("breakupModel", kBreakupNames, s.breakupModel);
    if (const auto m = o.object("cone")) readShellMaterial(*m, s.cone);
    if (const auto m = o.object("dustCap")) readShellMaterial(*m, s.dustCap);
    if (const auto m = o.object("surround")) readShellMaterial(*m, s.surround);
    o.number("voiceCoilMass", s.voiceCoilMass);
    o.number("surroundStiffnessFraction", s.surroundStiffnessFraction);
    if (const auto table = o.objects("modalTable")) {
        s.modalTable.clear();
        for (const ObjectReader& element : *table) {
            ModalEntry entry;
            readModalEntry(element, entry);
            s.modalTable.push_back(entry);
        }
    }
}

void readMicModel(const ObjectReader& o, MicModel& m) {
    o.text("id", m.id);
    o.text("name", m.name);
    o.boolean("generic", m.generic);
    o.number("pattern", m.pattern);
    o.number("capsuleRadius", m.capsuleRadius);
    o.number("resonanceHz", m.resonanceHz);
    o.number("resonanceQ", m.resonanceQ);
    o.number("resonanceGainDb", m.resonanceGainDb);
    o.number("lowCornerHz", m.lowCornerHz);
    o.number("highCornerHz", m.highCornerHz);
}

void readDriver(const ObjectReader& o, DriverPlacement& d) {
    o.number("x", d.x);
    o.number("y", d.y);
    o.optionalChoice("mountingOverride", kMountingNames, d.mountingOverride);
}

void readCabinet(const ObjectReader& o, Cabinet& c) {
    o.choice("layout", kLayoutNames, c.layout);
    o.number("width", c.width);
    o.number("height", c.height);
    o.number("depth", c.depth);
    o.number("wallThickness", c.wallThickness);
    o.number("baffleThickness", c.baffleThickness);
    o.number("backThickness", c.backThickness);
    o.text("materialId", c.materialId);
    o.boolean("tolex", c.tolex);
    o.boolean("grilleCloth", c.grilleCloth);
    o.number("grilleFlowResistance", c.grilleFlowResistance);
    o.number("grilleSurfaceMass", c.grilleSurfaceMass);
    o.number("grilleOffset", c.grilleOffset);
    o.choice("backType", kBackTypeNames, c.backType);
    o.choice("panelBoundary", kPanelBoundaryNames, c.panelBoundary);
    o.number("openingWidth", c.openingWidth);
    o.number("openingHeight", c.openingHeight);
    o.number("openingCenterY", c.openingCenterY);
    o.number("liningThickness", c.liningThickness);
    o.number("liningFlowResistivity", c.liningFlowResistivity);
    o.number("liningCoverage", c.liningCoverage);
    o.number("fillFraction", c.fillFraction);
    o.number("bracingVolume", c.bracingVolume);
    o.number("slantAngleDeg", c.slantAngleDeg);
    if (const auto drivers = o.objects("drivers")) {
        // The list is replaced as a whole when present, so an omitted list keeps the default (empty).
        c.drivers.clear();
        for (const ObjectReader& element : *drivers) {
            DriverPlacement placement;
            readDriver(element, placement);
            c.drivers.push_back(placement);
        }
    }
}

void readMounting(const ObjectReader& o, MountingConfig& m) {
    o.choice("mounting", kMountingNames, m.mounting);
    o.number("cutoutRadius", m.cutoutRadius);
    o.choice("edgeProfile", kEdgeProfileNames, m.edgeProfile);
    o.number("edgeSize", m.edgeSize);
}

void readAmp(const ObjectReader& o, AmpConfig& a) {
    o.number("outputResistance", a.outputResistance);
    o.number("outputInductance", a.outputInductance);
}

void readWiring(const ObjectReader& o, WiringConfig& w) {
    o.choice("kind", kWiringNames, w.kind);
}

void readMic(const ObjectReader& o, MicConfig& m) {
    if (const auto model = o.object("model")) readMicModel(*model, m.model);
    o.integer("speakerIndex", m.speakerIndex);
    o.number("offsetX", m.offsetX);
    o.number("offsetY", m.offsetY);
    o.number("distance", m.distance);
    o.choice("reference", kMicReferenceNames, m.reference);
    o.number("tiltDeg", m.tiltDeg);
    o.number("tiltAzimuthDeg", m.tiltAzimuthDeg);
}

void readOutput(const ObjectReader& o, OutputConfig& out) {
    o.choice("normalization", kNormalizationNames, out.normalization);
    o.boolean("trimBulkDelay", out.trimBulkDelay);
}

void readEnvironment(const ObjectReader& o, EnvironmentConfig& e) {
    o.number("temperatureC", e.temperatureC);
    o.number("staticPressure", e.staticPressure);
}

void readModelOptions(const ObjectReader& o, ModelOptions& m) {
    o.number("cavitySwitchHz", m.cavitySwitchHz);
    o.integer("maxCavityModes", m.maxCavityModes);
    o.integer("waveguideDecimation", m.waveguideDecimation);  // legacy: read and ignored (MODEL §4.2), never written
    o.integer("waveguideSections", m.waveguideSections);
    o.integer("waveguideMaxModes", m.waveguideMaxModes);
    o.integer("capsuleRadialNodes", m.capsuleRadialNodes);
    o.integer("capsuleAzimuthNodes", m.capsuleAzimuthNodes);
    o.integer("openingPatchesX", m.openingPatchesX);
    o.integer("openingPatchesY", m.openingPatchesY);
    o.boolean("enableBreakup", m.enableBreakup);
    o.boolean("enableCavityModes", m.enableCavityModes);
    o.boolean("enableDiffraction", m.enableDiffraction);
    o.boolean("enablePanels", m.enablePanels);
}

// ----------------------------------------------------------------------------------- writing helpers
// Every writer emits every member. Optional members are omitted when empty (see json.hpp).

json coneGeometryJson(const ConeGeometry& g) {
    json j = json::object();
    j["neckRadius"] = g.neckRadius;
    j["outerRadius"] = g.outerRadius;
    j["depth"] = g.depth;
    j["flare"] = g.flare;
    j["dustCapRadius"] = g.dustCapRadius;
    j["dustCapHeight"] = g.dustCapHeight;
    j["surroundWidth"] = g.surroundWidth;
    j["surroundHeight"] = g.surroundHeight;
    j["gasketThickness"] = g.gasketThickness;
    j["frameOpeningRadius"] = g.frameOpeningRadius;
    j["displacementVolume"] = g.displacementVolume;
    return j;
}

json shellMaterialJson(const ShellMaterial& s) {
    json j = json::object();
    j["youngsModulus"] = s.youngsModulus;
    j["density"] = s.density;
    j["thickness"] = s.thickness;
    j["poisson"] = s.poisson;
    j["lossFactor"] = s.lossFactor;
    return j;
}

json modalEntryJson(const ModalEntry& e) {
    json j = json::object();
    j["frequency"] = e.frequency;
    j["lossFactor"] = e.lossFactor;
    j["modalMass"] = e.modalMass;
    j["nodalCircles"] = e.nodalCircles;
    j["s"] = e.s;
    j["axial"] = e.axial;
    j["radial"] = e.radial;
    return j;
}

json speakerJson(const SpeakerPreset& s) {
    json j = json::object();
    j["id"] = s.id;
    j["name"] = s.name;
    j["provenance"] = s.provenance;
    j["generic"] = s.generic;
    j["voiceCoilModel"] = enumToName(kVoiceCoilNames, s.voiceCoilModel);
    j["Re"] = s.Re;
    j["Le"] = s.Le;
    j["R2"] = s.R2;
    j["L2"] = s.L2;
    j["Kr"] = s.Kr;
    j["Xr"] = s.Xr;
    j["Ki"] = s.Ki;
    j["Xi"] = s.Xi;
    j["nominalImpedance"] = s.nominalImpedance;
    j["Bl"] = s.Bl;
    j["Mms"] = s.Mms;
    j["Cms"] = s.Cms;
    j["Rms"] = s.Rms;
    j["Sd"] = s.Sd;
    if (s.datasheetFs) j["datasheetFs"] = *s.datasheetFs;
    if (s.datasheetQes) j["datasheetQes"] = *s.datasheetQes;
    if (s.datasheetQms) j["datasheetQms"] = *s.datasheetQms;
    if (s.datasheetVas) j["datasheetVas"] = *s.datasheetVas;
    j["geometry"] = coneGeometryJson(s.geometry);
    j["breakupModel"] = enumToName(kBreakupNames, s.breakupModel);
    j["cone"] = shellMaterialJson(s.cone);
    j["dustCap"] = shellMaterialJson(s.dustCap);
    j["surround"] = shellMaterialJson(s.surround);
    j["voiceCoilMass"] = s.voiceCoilMass;
    j["surroundStiffnessFraction"] = s.surroundStiffnessFraction;
    json table = json::array();
    for (const ModalEntry& entry : s.modalTable) table.push_back(modalEntryJson(entry));
    j["modalTable"] = std::move(table);
    return j;
}

json micModelJson(const MicModel& m) {
    json j = json::object();
    j["id"] = m.id;
    j["name"] = m.name;
    j["generic"] = m.generic;
    j["pattern"] = m.pattern;
    j["capsuleRadius"] = m.capsuleRadius;
    j["resonanceHz"] = m.resonanceHz;
    j["resonanceQ"] = m.resonanceQ;
    j["resonanceGainDb"] = m.resonanceGainDb;
    j["lowCornerHz"] = m.lowCornerHz;
    j["highCornerHz"] = m.highCornerHz;
    return j;
}

json driverJson(const DriverPlacement& d) {
    json j = json::object();
    j["x"] = d.x;
    j["y"] = d.y;
    if (d.mountingOverride) j["mountingOverride"] = enumToName(kMountingNames, *d.mountingOverride);
    return j;
}

json cabinetJson(const Cabinet& c) {
    json j = json::object();
    j["layout"] = enumToName(kLayoutNames, c.layout);
    j["width"] = c.width;
    j["height"] = c.height;
    j["depth"] = c.depth;
    j["wallThickness"] = c.wallThickness;
    j["baffleThickness"] = c.baffleThickness;
    j["backThickness"] = c.backThickness;
    j["materialId"] = c.materialId;
    j["tolex"] = c.tolex;
    j["grilleCloth"] = c.grilleCloth;
    j["grilleFlowResistance"] = c.grilleFlowResistance;
    j["grilleSurfaceMass"] = c.grilleSurfaceMass;
    j["grilleOffset"] = c.grilleOffset;
    j["backType"] = enumToName(kBackTypeNames, c.backType);
    j["panelBoundary"] = enumToName(kPanelBoundaryNames, c.panelBoundary);
    j["openingWidth"] = c.openingWidth;
    j["openingHeight"] = c.openingHeight;
    j["openingCenterY"] = c.openingCenterY;
    j["liningThickness"] = c.liningThickness;
    j["liningFlowResistivity"] = c.liningFlowResistivity;
    j["liningCoverage"] = c.liningCoverage;
    j["fillFraction"] = c.fillFraction;
    j["bracingVolume"] = c.bracingVolume;
    j["slantAngleDeg"] = c.slantAngleDeg;
    json drivers = json::array();
    for (const DriverPlacement& d : c.drivers) drivers.push_back(driverJson(d));
    j["drivers"] = std::move(drivers);
    return j;
}

json mountingJson(const MountingConfig& m) {
    json j = json::object();
    j["mounting"] = enumToName(kMountingNames, m.mounting);
    j["cutoutRadius"] = m.cutoutRadius;
    j["edgeProfile"] = enumToName(kEdgeProfileNames, m.edgeProfile);
    j["edgeSize"] = m.edgeSize;
    return j;
}

json micJson(const MicConfig& m) {
    json j = json::object();
    j["model"] = micModelJson(m.model);
    j["speakerIndex"] = m.speakerIndex;
    j["offsetX"] = m.offsetX;
    j["offsetY"] = m.offsetY;
    j["distance"] = m.distance;
    j["reference"] = enumToName(kMicReferenceNames, m.reference);
    j["tiltDeg"] = m.tiltDeg;
    j["tiltAzimuthDeg"] = m.tiltAzimuthDeg;
    return j;
}

json modelOptionsJson(const ModelOptions& m) {
    json j = json::object();
    j["cavitySwitchHz"] = m.cavitySwitchHz;
    j["maxCavityModes"] = m.maxCavityModes;
    j["waveguideSections"] = m.waveguideSections;
    j["waveguideMaxModes"] = m.waveguideMaxModes;
    j["capsuleRadialNodes"] = m.capsuleRadialNodes;
    j["capsuleAzimuthNodes"] = m.capsuleAzimuthNodes;
    j["openingPatchesX"] = m.openingPatchesX;
    j["openingPatchesY"] = m.openingPatchesY;
    j["enableBreakup"] = m.enableBreakup;
    j["enableCavityModes"] = m.enableCavityModes;
    j["enableDiffraction"] = m.enableDiffraction;
    j["enablePanels"] = m.enablePanels;
    return j;
}

// The schema version of a document, read before any other key is interpreted. A document without the key predates
// it and is version 1.
int schemaVersionOf(const json& doc) {
    int version = 1;
    ObjectReader(doc, "").integer("schemaVersion", version);
    return version;
}

// True if any number in the document is NaN or infinite. Such a double is stored as a float and only becomes null when
// it is dumped, and the reader rejects null, so saveConfigFile must catch it before writing.
bool holdsNonFinite(const json& v) {
    if (v.is_number_float()) return !std::isfinite(v.get<double>());
    if (v.is_array()) {
        for (const json& element : v) {
            if (holdsNonFinite(element)) return true;
        }
    } else if (v.is_object()) {
        for (const auto& member : v.items()) {
            if (holdsNonFinite(member.value())) return true;
        }
    }
    return false;
}

} // namespace

// ------------------------------------------------------------------------------------ public API
void to_json(json& j, const CabinetConfig& c) {
    j = json::object();
    j["schemaVersion"] = c.schemaVersion;
    j["cabinet"] = cabinetJson(c.cabinet);
    j["mounting"] = mountingJson(c.mounting);
    j["speaker"] = speakerJson(c.speaker);
    json amp = json::object();
    amp["outputResistance"] = c.amp.outputResistance;
    amp["outputInductance"] = c.amp.outputInductance;
    j["amp"] = std::move(amp);
    json wiring = json::object();
    wiring["kind"] = enumToName(kWiringNames, c.wiring.kind);
    j["wiring"] = std::move(wiring);
    j["mic"] = micJson(c.mic);
    json output = json::object();
    output["normalization"] = enumToName(kNormalizationNames, c.output.normalization);
    output["trimBulkDelay"] = c.output.trimBulkDelay;
    j["output"] = std::move(output);
    json environment = json::object();
    environment["temperatureC"] = c.environment.temperatureC;
    environment["staticPressure"] = c.environment.staticPressure;
    j["environment"] = std::move(environment);
    j["model"] = modelOptionsJson(c.model);
}

void from_json(const json& j, CabinetConfig& c) {
    const ObjectReader root(j, "");
    root.integer("schemaVersion", c.schemaVersion);
    if (const auto o = root.object("cabinet")) readCabinet(*o, c.cabinet);
    if (const auto o = root.object("mounting")) readMounting(*o, c.mounting);
    if (const auto o = root.object("speaker")) readSpeaker(*o, c.speaker);
    if (const auto o = root.object("amp")) readAmp(*o, c.amp);
    if (const auto o = root.object("wiring")) readWiring(*o, c.wiring);
    if (const auto o = root.object("mic")) readMic(*o, c.mic);
    if (const auto o = root.object("output")) readOutput(*o, c.output);
    if (const auto o = root.object("environment")) readEnvironment(*o, c.environment);
    if (const auto o = root.object("model")) readModelOptions(*o, c.model);
}

void to_json(json& j, const SpeakerPreset& s) { j = speakerJson(s); }

void from_json(const json& j, SpeakerPreset& s) { readSpeaker(ObjectReader(j, ""), s); }

void to_json(json& j, const MicModel& m) { j = micModelJson(m); }

void from_json(const json& j, MicModel& m) { readMicModel(ObjectReader(j, ""), m); }

void migrateConfigJson(json& j) {
    const int version = schemaVersionOf(j);  // also rejects a non-object document or a non-integer version
    if (version > kConfigSchemaVersion) {
        throw std::runtime_error("config schemaVersion " + std::to_string(version) +
                                 " is newer than this build supports (up to " +
                                 std::to_string(kConfigSchemaVersion) + "); update Boxwright to open this file");
    }
    if (version < 1) {
        throw std::runtime_error("config schemaVersion " + std::to_string(version) +
                                 " is invalid: versions start at 1");
    }
    if (version < kConfigSchemaVersion) {
        // Upgrade chain (ARCHITECTURE.md §2): one migrate_vN_to_vN+1 step per schema bump goes here, applied in
        // order. There is no older schema yet, so reaching this branch means a bump was made without its step.
        throw std::runtime_error("config schemaVersion " + std::to_string(version) +
                                 " has no upgrade path to version " + std::to_string(kConfigSchemaVersion));
    }
    j["schemaVersion"] = kConfigSchemaVersion;
}

CabinetConfig loadConfigFile(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open config file '" + path + "'");

    json doc;
    try {
        doc = json::parse(in);
    } catch (const json::parse_error& e) {
        throw std::runtime_error("config file '" + path + "' is not valid JSON: " + e.what());
    }

    CabinetConfig cfg;
    try {
        migrateConfigJson(doc);
        from_json(doc, cfg);
    } catch (const std::runtime_error& e) {
        throw std::runtime_error("config file '" + path + "': " + e.what());
    } catch (const json::exception& e) {
        throw std::runtime_error("config file '" + path + "': " + e.what());
    }

    applyLayout(cfg);
    const std::vector<std::string> errors = validate(cfg);
    if (!errors.empty()) {
        // All errors are listed at once so that a file can be fixed in one pass.
        std::string message = "config file '" + path + "' describes an invalid cabinet:";
        for (const std::string& error : errors) message += "\n  - " + error;
        throw std::runtime_error(message);
    }
    return cfg;
}

void saveConfigFile(const CabinetConfig& c, const std::string& path) {
    json doc;
    to_json(doc, c);
    // Checked before the file is opened, so a refused save leaves no unreadable file behind.
    if (holdsNonFinite(doc)) {
        throw std::runtime_error("cannot save config file '" + path + "': a value is NaN or infinite");
    }
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot write config file '" + path + "'");
    out << doc.dump(2) << '\n';
    out.flush();
    if (!out) throw std::runtime_error("failed while writing config file '" + path + "'");
}

} // namespace bw
