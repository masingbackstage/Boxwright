// EventPayloads.cpp: the event payloads (PARAMS.md §4). Every number passes through finite() or decibels(): JSON has no
// infinity or NaN, and an empty band can produce either. A non-finite value is clamped, not recomputed.
#include "EventPayloads.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

#include "boxwright/mic/mic.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/waveguide/waveguide.hpp"

namespace bw::plugin {
namespace {

using ObjectPtr = juce::DynamicObject::Ptr;

// The lowest dB value on the wire. log10(0) is −∞, which JSON cannot carry.
constexpr double kFloorDb = -300.0;

double finite(double value) noexcept { return std::isfinite(value) ? value : 0.0; }

double decibels(double value) noexcept { return std::isfinite(value) ? std::max(value, kFloorDb) : kFloorDb; }

// Phases leave the core in radians; the UI shows degrees (PARAMS.md §4).
double degrees(double radians) noexcept { return finite(radians * 180.0 / std::numbers::pi); }

juce::String text(const std::string& s) { return juce::String::fromUTF8(s.c_str(), static_cast<int>(s.size())); }

juce::var stringList(const std::vector<std::string>& items) {
    juce::Array<juce::var> out;
    for (const auto& item : items) out.add(text(item));
    return juce::var(out);
}

juce::var numberList(const std::vector<double>& values) {
    juce::Array<juce::var> out;
    for (const double v : values) out.add(finite(v));
    return juce::var(out);
}

// Response: |H| in dB and phase in degrees on the core's grid.
juce::var responsePoints(const std::vector<bw::CurvePoint>& points) {
    juce::Array<juce::var> out;
    for (const auto& p : points) {
        ObjectPtr o = new juce::DynamicObject();
        o->setProperty("f", finite(p.frequency));
        o->setProperty("db", decibels(p.magnitudeDb));
        o->setProperty("ph", degrees(p.phaseRad));
        out.add(juce::var(o.get()));
    }
    return juce::var(out);
}

// Impedance: the core stores |Z| in ohms in the magnitudeDb field of these points (engine.cpp, impedance push_back).
juce::var impedancePoints(const std::vector<bw::CurvePoint>& points) {
    juce::Array<juce::var> out;
    for (const auto& p : points) {
        ObjectPtr o = new juce::DynamicObject();
        o->setProperty("f", finite(p.frequency));
        o->setProperty("ohm", finite(p.magnitudeDb));
        o->setProperty("ph", degrees(p.phaseRad));
        out.add(juce::var(o.get()));
    }
    return juce::var(out);
}

std::string backTypeName(bw::BackType type) {
    switch (type) {
    case bw::BackType::Open: return "open";
    case bw::BackType::HalfOpen: return "halfOpen";
    case bw::BackType::Closed: break;
    }
    return "closed";
}

// A length in metres as centimetres, to 0.1 cm. The presets are whole millimetres, so this drops the binary noise of the
// conversion (0.46 m is 46.00000000000001 cm in binary).
double centimetres(double metres) noexcept { return finite(std::round(metres * 1000.0) / 10.0); }

// The layout's machine name in the presets event; the page maps it to a label.
std::string layoutName(bw::Layout layout) {
    switch (layout) {
    case bw::Layout::L2x12: return "2x12";
    case bw::Layout::L4x12: return "4x12";
    case bw::Layout::L4x12Oversized: return "4x12-oversized";
    case bw::Layout::Custom: return "custom";
    case bw::Layout::L4x12Slant: return "4x12-slant";
    default: return "1x12";
    }
}

std::string mountingName(bw::Mounting mounting) {
    return mounting == bw::Mounting::FrontLoaded ? "front" : "rear";
}

juce::var vec3(const bw::Vec3& v) {
    juce::Array<juce::var> out;
    out.add(finite(v.x));
    out.add(finite(v.y));
    out.add(finite(v.z));
    return juce::var(out);
}

// The front plane of a driver, as IrEngine builds its frames (MODEL §5.6.1; engine.cpp, buildFrames): the outer centre C, the axis n̂
// and the in-plane vector t̂ along y. A driver on the slanted layout's upper plane (y ≥ H/2) has n̂ = (0, sinθ, cosθ),
// t̂ = (0, cosθ, −sinθ) and C = (x, y, −(y − H/2) tanθ). Every other driver is planar: C = (x, y, 0), n̂ = ẑ, t̂ = ŷ. The page places
// its driver groups on the same planes.
struct DriverPlane {
    bw::Vec3 centre;
    bw::Vec3 axis;
    bw::Vec3 across;
    double tiltDeg = 0.0;  // the angle of the axis from the cabinet's z axis, toward +y, in degrees
};

DriverPlane driverPlaneOf(const bw::CabinetConfig& c, const bw::DriverPlacement& d) {
    const bw::Cabinet& cab = c.cabinet;
    DriverPlane plane{bw::Vec3{d.x, d.y, 0.0}, bw::Vec3{0.0, 0.0, 1.0}, bw::Vec3{0.0, 1.0, 0.0}, 0.0};
    const double hinge = 0.5 * cab.height;  // y_j = H/2 (MODEL §5.6.1)
    if (cab.layout == bw::Layout::L4x12Slant && d.y >= hinge) {
        const double theta = cab.slantAngleDeg * std::numbers::pi / 180.0;
        plane.centre = bw::Vec3{d.x, d.y, -(d.y - hinge) * std::tan(theta)};
        plane.axis = bw::Vec3{0.0, std::sin(theta), std::cos(theta)};
        plane.across = bw::Vec3{0.0, std::cos(theta), -std::sin(theta)};
        plane.tiltDeg = cab.slantAngleDeg;
    }
    return plane;
}

// A point q given in the driver's frame, in cabinet coordinates: C + x̂ q.x + t̂ q.y + n̂ q.z, with x̂ the cabinet x axis.
bw::Vec3 planePoint(const DriverPlane& p, const bw::Vec3& q) {
    return p.centre + bw::Vec3{q.x, 0.0, 0.0} + p.across * q.y + p.axis * q.z;
}

// A direction v given in the driver's frame, in cabinet coordinates.
bw::Vec3 planeDirection(const DriverPlane& p, const bw::Vec3& v) {
    return bw::Vec3{v.x, 0.0, 0.0} + p.across * v.y + p.axis * v.z;
}

}  // namespace

std::vector<float> decimateForDisplay(const std::vector<float>& samples, std::size_t maxPoints) {
    if (samples.empty() || maxPoints == 0) return {};
    // stride = ceil(n / maxPoints), so ceil(n / stride) <= maxPoints.
    const std::size_t stride = (samples.size() + maxPoints - 1) / maxPoints;
    std::vector<float> out;
    out.reserve((samples.size() + stride - 1) / stride);
    for (std::size_t i = 0; i < samples.size(); i += stride) out.push_back(samples[i]);
    return out;
}

juce::var diagnosticsPayload(const bw::IrResult& result, std::uint64_t generation) {
    const bw::Diagnostics& d = result.diag;
    ObjectPtr o = new juce::DynamicObject();
    o->setProperty("generation", static_cast<juce::int64>(generation));
    o->setProperty("generateMs", finite(d.generateMs));
    o->setProperty("fc", finite(d.fc));
    o->setProperty("Qtc", finite(d.Qtc));
    o->setProperty("frontCavityHz", finite(d.frontCavityHz));
    o->setProperty("openingResonanceHz", finite(d.openingResonanceHz));
    o->setProperty("netVolumeL", finite(d.netVolume * 1000.0));
    o->setProperty("complianceM3PerPa", finite(d.compliance));
    o->setProperty("bulkDelayMs", finite(d.bulkDelaySeconds * 1000.0));
    o->setProperty("nfft", d.nfftUsed);
    o->setProperty("tailResidualDb", finite(d.tailResidualDb));
    o->setProperty("truncatedEnergyDb", finite(d.truncatedEnergyDb));
    o->setProperty("appliedGainDb", decibels(20.0 * std::log10(d.appliedGain)));

    juce::Array<juce::var> modes;
    for (const auto& m : d.lowestCavityModes) {
        ObjectPtr mode = new juce::DynamicObject();
        mode->setProperty("nx", m.nx);
        mode->setProperty("ny", m.ny);
        mode->setProperty("nz", m.nz);
        mode->setProperty("f", finite(m.frequency));
        modes.add(juce::var(mode.get()));
    }
    o->setProperty("cavityModes", juce::var(modes));
    o->setProperty("coneModesHz", numberList(d.coneModesHz));
    o->setProperty("response", responsePoints(d.response));
    o->setProperty("impedance", impedancePoints(d.impedance));

    // Additive to PARAMS.md §4: wall time per engine stage, for the diagnostics panel.
    juce::Array<juce::var> stages;
    for (const auto& s : d.stageMs) {
        ObjectPtr stage = new juce::DynamicObject();
        stage->setProperty("stage", text(s.stage));
        stage->setProperty("ms", finite(s.ms));
        stages.add(juce::var(stage.get()));
    }
    o->setProperty("stageMs", juce::var(stages));
    o->setProperty("warnings", stringList(d.warnings));
    return juce::var(o.get());
}

juce::var irPayload(const std::vector<float>& samples, double sampleRate, std::uint64_t generation) {
    const std::vector<float> points = decimateForDisplay(samples);
    juce::Array<juce::var> values;
    values.ensureStorageAllocated(static_cast<int>(points.size()));
    for (const float s : points) values.add(finite(static_cast<double>(s)));

    ObjectPtr o = new juce::DynamicObject();
    o->setProperty("generation", static_cast<juce::int64>(generation));
    o->setProperty("sampleRate", finite(sampleRate));
    o->setProperty("samples", juce::var(values));
    return juce::var(o.get());
}

juce::var geometryPayload(const bw::CabinetConfig& c) {
    const bw::Cabinet& cab = c.cabinet;
    ObjectPtr o = new juce::DynamicObject();
    o->setProperty("width", finite(cab.width));
    o->setProperty("height", finite(cab.height));
    o->setProperty("depth", finite(cab.depth));
    o->setProperty("wall", finite(cab.wallThickness));
    o->setProperty("baffle", finite(cab.baffleThickness));
    o->setProperty("back", finite(cab.backThickness));
    o->setProperty("backType", text(backTypeName(cab.backType)));
    o->setProperty("openingWidth", finite(cab.openingWidth));
    o->setProperty("openingHeight", finite(cab.openingHeight));
    o->setProperty("openingCenterY", finite(cab.openingCenterY));
    o->setProperty("cutoutRadius", finite(c.mounting.cutoutRadius));
    o->setProperty("mounting", text(mountingName(c.mounting.mounting)));

    // The slanted layout's hinge (MODEL §5.6.1): the upper baffle plane is tilted by slantAngle about the line y = hingeY = H/2. A
    // box has slantAngle 0, and the page then draws the flat baffle as before.
    const bool slanted = cab.layout == bw::Layout::L4x12Slant;
    o->setProperty("slantAngle", finite(slanted ? cab.slantAngleDeg : 0.0));
    o->setProperty("hingeY", finite(0.5 * cab.height));

    // The cone's outer radius (r_o) and depth (h_c) come from the speaker; the dust-cap apex is in the cabinet frame,
    // where z = 0 is the baffle front face (local z minus baffleFrontZ, as the engine's mic reference does).
    const std::size_t driverCount = cab.drivers.size();
    juce::Array<juce::var> drivers;
    for (std::size_t i = 0; i < driverCount; ++i) {
        const bw::DriverPlacement& placement = cab.drivers[i];
        const bw::waveguide::FrontPathGeometry front = bw::waveguide::frontPathGeometry(c, static_cast<int>(i));
        ObjectPtr d = new juce::DynamicObject();
        d->setProperty("x", finite(placement.x));
        d->setProperty("y", finite(placement.y));
        d->setProperty("coneRadius", finite(c.speaker.geometry.outerRadius));
        d->setProperty("depth", finite(c.speaker.geometry.depth));
        d->setProperty("apexZ", finite(bw::structure::dustCapApexZ(c.speaker.geometry) - front.baffleFrontZ));
        // The driver's front plane (see driverPlaneOf): the z of its outer centre, and the tilt of its axis from the cabinet's z axis.
        // The page places the driver group at (x, y, frontZ) and tilts it by `tilt`; both are zero on a flat baffle.
        const DriverPlane plane = driverPlaneOf(c, placement);
        d->setProperty("frontZ", finite(plane.centre.z));
        d->setProperty("tilt", finite(plane.tiltDeg));
        drivers.add(juce::var(d.get()));
    }
    o->setProperty("drivers", juce::var(drivers));

    if (driverCount > 0) {
        // The mic's reference plane (MODEL §10), as IrEngine uses it: local z minus the baffle front plane.
        const int si = std::clamp(c.mic.speakerIndex, 0, static_cast<int>(driverCount) - 1);
        const bw::waveguide::FrontPathGeometry g0 = bw::waveguide::frontPathGeometry(c, si);
        double referenceZ = 0.0;
        switch (c.mic.reference) {
        case bw::MicReference::DustCap:
            referenceZ = bw::structure::dustCapApexZ(c.speaker.geometry) - g0.baffleFrontZ;
            break;
        case bw::MicReference::ConeRim: referenceZ = g0.apertureZ - g0.baffleFrontZ; break;
        case bw::MicReference::BafflePlane: referenceZ = 0.0; break;
        }
        // Built in the referenced driver's frame and mapped to the cabinet frame, as IrEngine's micPoseNow does (MODEL §10), so on a
        // tilted driver the gizmo sits where the IR is taken. On a flat baffle the frame is the identity and this is the same pose.
        const DriverPlane plane = driverPlaneOf(c, cab.drivers[static_cast<std::size_t>(si)]);
        const bw::mic::Pose local = bw::mic::computePose(c.mic, bw::Vec3{0.0, 0.0, 0.0}, referenceZ);
        const bw::Vec3 position = planePoint(plane, local.position);
        const bw::Vec3 axis = planeDirection(plane, local.axis);
        ObjectPtr m = new juce::DynamicObject();
        m->setProperty("x", finite(position.x));
        m->setProperty("y", finite(position.y));
        m->setProperty("z", finite(position.z));
        m->setProperty("axis", vec3(axis));
        o->setProperty("mic", juce::var(m.get()));
    }
    return juce::var(o.get());
}

StatusInfo makeStatus(const bw::CabinetConfig& config, const std::vector<std::string>& errors, bool generating) {
    StatusInfo status;
    status.errors = errors;
    // A blocking error takes precedence: nothing is generated while the configuration is invalid (PARAMS.md §3).
    status.state = !errors.empty() ? "invalid" : (generating ? "generating" : "idle");
    status.speakerName = config.speaker.name;
    status.speakerProvenance = config.speaker.provenance;
    status.micName = config.mic.model.name;
    status.generic = config.speaker.generic || config.mic.model.generic;
    return status;
}

juce::var statusPayload(const StatusInfo& status) {
    ObjectPtr o = new juce::DynamicObject();
    o->setProperty("state", text(status.state));
    o->setProperty("errors", stringList(status.errors));
    o->setProperty("speakerName", text(status.speakerName));
    o->setProperty("speakerProvenance", text(status.speakerProvenance));
    o->setProperty("micName", text(status.micName));
    o->setProperty("generic", status.generic);
    return juce::var(o.get());
}

juce::var snapshotsPayload(const SnapshotStatus& status) {
    ObjectPtr filled = new juce::DynamicObject();
    filled->setProperty("A", status.filled[slotIndex(SnapshotSlot::A)]);
    filled->setProperty("B", status.filled[slotIndex(SnapshotSlot::B)]);

    // A null active slot is JSON null, which the page reads as "no snapshot is active".
    ObjectPtr o = new juce::DynamicObject();
    o->setProperty("active", status.active ? juce::var(text(snapshotSlotName(*status.active))) : juce::var());
    o->setProperty("filled", juce::var(filled.get()));
    o->setProperty("differs", status.differs);
    return juce::var(o.get());
}

juce::var presetsPayload(const std::vector<bw::presets::CabinetPreset>& presets, std::optional<int> loaded) {
    juce::Array<juce::var> items;
    for (const auto& preset : presets) {
        const bw::Cabinet& cab = preset.config.cabinet;
        ObjectPtr o = new juce::DynamicObject();
        o->setProperty("id", text(preset.id));
        o->setProperty("name", text(preset.name));
        o->setProperty("provenance", text(preset.provenance));
        o->setProperty("note", text(preset.note));
        o->setProperty("generic", preset.generic);
        o->setProperty("layout", text(layoutName(cab.layout)));
        o->setProperty("backType", text(backTypeName(cab.backType)));
        o->setProperty("widthCm", centimetres(cab.width));
        o->setProperty("heightCm", centimetres(cab.height));
        o->setProperty("depthCm", centimetres(cab.depth));
        o->setProperty("speakerName", text(preset.config.speaker.name));
        items.add(juce::var(o.get()));
    }
    // The page highlights the loaded preset; -1 when none is loaded.
    ObjectPtr o = new juce::DynamicObject();
    o->setProperty("presets", juce::var(items));
    o->setProperty("loaded", loaded.value_or(-1));
    return juce::var(o.get());
}

}  // namespace bw::plugin
