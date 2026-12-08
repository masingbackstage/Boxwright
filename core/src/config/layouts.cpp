// Layout tables, driver placement, wiring and mounting resolution, and physical validation of a CabinetConfig.
// Sizes and spacings are the typical builds named in layouts.hpp. The validity checks cover the geometry the model
// needs (cutout placement on the baffle, internal dimensions MODEL §5.1, the back opening MODEL §5.5) and the rules
// listed in layouts.hpp.
#include "boxwright/config/layouts.hpp"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "boxwright/math/types.hpp"
#include "boxwright/physics/materials.hpp"

namespace bw {
namespace {

// Half the centre-to-centre spacing of a driver grid: neighbouring drivers sit 0.31 m apart, ±0.155 m either side of
// the baffle centre. This is a layout convention, not a physical constant.
constexpr double kHalfDriverSpacing = 0.155;

// Four significant digits: enough to name a dimension in an error message without drowning it in digits.
std::string num(double v) {
    std::ostringstream out;
    out << std::setprecision(4) << v;
    return out.str();
}

// A driver centre with no mounting override. The members are assigned one by one: a braced list that leaves out the
// optional override would trip -Wmissing-field-initializers on some compilers.
DriverPlacement driverAt(double x, double y) {
    DriverPlacement d;
    d.x = x;
    d.y = y;
    return d;
}

} // namespace

ExternalSize defaultCabinetSize(Layout layout) {
    switch (layout) {
        case Layout::L2x12:
            return {0.76, 0.50, 0.27};
        case Layout::L4x12:
            return {0.76, 0.76, 0.36};
        case Layout::L4x12Slant:
            // The slanted box starts from the straight 4×12 box; the angle is set separately (MODEL §5.6.7(iv)).
            return {0.76, 0.76, 0.36};
        case Layout::L4x12Oversized:
            return {0.80, 0.82, 0.38};
        case Layout::L1x12:
        case Layout::Custom:
        default:
            // Custom has no typical size of its own; it starts from the 1x12 cabinet like any other new cabinet.
            return {0.51, 0.46, 0.27};
    }
}

std::vector<DriverPlacement> defaultDriverPlacements(Layout layout, double width, double height) {
    const double cx = 0.5 * width;
    const double cy = 0.5 * height;
    const double h = kHalfDriverSpacing;
    switch (layout) {
        case Layout::L2x12:
            // Left then right, both at mid height.
            return {driverAt(cx - h, cy), driverAt(cx + h, cy)};
        case Layout::L4x12:
        case Layout::L4x12Oversized:
        case Layout::L4x12Slant:
            // Order: top row (left, right), then bottom row (left, right); "top" means the larger y. For the slanted box
            // the top row lies on the tilted plane (MODEL §5.6.3).
            return {driverAt(cx - h, cy + h), driverAt(cx + h, cy + h), driverAt(cx - h, cy - h),
                    driverAt(cx + h, cy - h)};
        case Layout::L1x12:
        case Layout::Custom:
        default:
            // Custom with no positions yet gets one centred driver, the same as 1x12, which the user then moves.
            return {driverAt(cx, cy)};
    }
}

void applyLayout(CabinetConfig& c) {
    Cabinet& cab = c.cabinet;
    if (cab.layout == Layout::Custom && !cab.drivers.empty()) return;  // hand-placed drivers are kept as they are

    std::vector<DriverPlacement> placed = defaultDriverPlacements(cab.layout, cab.width, cab.height);
    // Positions come from the layout, but a per-driver mounting override is a user choice tied to a driver slot.
    // Carry it over by index so that refilling the layout does not silently discard it.
    for (std::size_t i = 0; i < placed.size() && i < cab.drivers.size(); ++i) {
        placed[i].mountingOverride = cab.drivers[i].mountingOverride;
    }
    cab.drivers = std::move(placed);
}

WiringKind resolveWiring(const CabinetConfig& c) {
    if (c.wiring.kind != WiringKind::Auto) return c.wiring.kind;
    // Four drivers are wired series-parallel: two series strings of two, in parallel. With 8 Ω drivers that gives an
    // 8 Ω load. Every other count is wired in parallel.
    return c.cabinet.drivers.size() == 4 ? WiringKind::SeriesParallel : WiringKind::Parallel;
}

Mounting effectiveMounting(const CabinetConfig& c, int driverIndex) {
    const std::vector<DriverPlacement>& drivers = c.cabinet.drivers;
    if (driverIndex >= 0 && static_cast<std::size_t>(driverIndex) < drivers.size()) {
        const std::optional<Mounting>& perDriver = drivers[static_cast<std::size_t>(driverIndex)].mountingOverride;
        if (perDriver) return *perDriver;
    }
    return c.mounting.mounting;
}

std::vector<std::string> validate(const CabinetConfig& c) {
    std::vector<std::string> errors;
    // Each condition is written as the requirement that must hold. A NaN fails every comparison, so a NaN value is
    // reported as an error rather than passing.
    const auto require = [&errors](bool holds, std::string message) {
        if (!holds) errors.push_back(std::move(message));
    };

    // --- cabinet: external, wall and internal dimensions (MODEL §5.1)
    const Cabinet& cab = c.cabinet;
    const double W = cab.width;
    const double H = cab.height;
    const double D = cab.depth;
    const double tw = cab.wallThickness;
    const double tb = cab.baffleThickness;
    const bool openBack = cab.backType == BackType::Open;
    // An open back has no back panel and so takes no depth; CabinetConfig::backThickness is ignored for it.
    const double tBack = openBack ? 0.0 : cab.backThickness;

    require(W > 0.0, "cabinet.width must be > 0 (got " + num(W) + " m)");
    require(H > 0.0, "cabinet.height must be > 0 (got " + num(H) + " m)");
    require(D > 0.0, "cabinet.depth must be > 0 (got " + num(D) + " m)");
    require(tw > 0.0, "cabinet.wallThickness must be > 0 (got " + num(tw) + " m)");
    require(tb > 0.0, "cabinet.baffleThickness must be > 0 (got " + num(tb) + " m)");
    require(openBack || cab.backThickness > 0.0,
            "cabinet.backThickness must be > 0 unless backType is open (got " + num(cab.backThickness) + " m)");

    constexpr double kMinInternal = 0.02;  // m; smallest internal dimension accepted
    const double Lx = W - 2.0 * tw;
    const double Ly = H - 2.0 * tw;
    const double Lz = D - tb - tBack;
    require(Lx > kMinInternal, "internal width W - 2*wallThickness = " + num(Lx) + " m must exceed 0.02 m");
    require(Ly > kMinInternal, "internal height H - 2*wallThickness = " + num(Ly) + " m must exceed 0.02 m");
    require(Lz > kMinInternal,
            "internal depth D - baffleThickness - back panel = " + num(Lz) + " m must exceed 0.02 m");

    // --- cabinet: lining and fill (MODEL §5.3)
    require(cab.liningThickness >= 0.0, "cabinet.liningThickness must be >= 0 (got " + num(cab.liningThickness) + " m)");
    require(cab.liningFlowResistivity > 0.0,
            "cabinet.liningFlowResistivity must be > 0 (got " + num(cab.liningFlowResistivity) + " Pa·s/m²)");
    require(cab.liningCoverage >= 0.0 && cab.liningCoverage <= 1.0,
            "cabinet.liningCoverage must lie in [0, 1] (got " + num(cab.liningCoverage) + ")");
    require(cab.fillFraction >= 0.0 && cab.fillFraction <= 1.0,
            "cabinet.fillFraction must lie in [0, 1] (got " + num(cab.fillFraction) + ")");
    require(cab.bracingVolume >= 0.0, "cabinet.bracingVolume must be >= 0 (got " + num(cab.bracingVolume) + " m³)");

    // --- cabinet: panel material id must name a known material (physics/materials.hpp)
    require(findPanelMaterial(cab.materialId) != nullptr,
            "cabinet.materialId \"" + cab.materialId + "\" is not a known panel material");

    // --- cabinet: half-open back opening must fit the back panel's internal area (MODEL §5.5)
    if (cab.backType == BackType::HalfOpen) {
        const double ow = cab.openingWidth;
        const double oh = cab.openingHeight;
        require(ow > 0.0 && oh > 0.0, "a half-open back needs openingWidth and openingHeight > 0 (got " +
                                          num(ow) + " m by " + num(oh) + " m)");
        // CabinetConfig gives the opening a centre height but no horizontal offset, so it is centred on the back.
        const double x0 = 0.5 * W - 0.5 * ow;
        const double x1 = 0.5 * W + 0.5 * ow;
        const double y0 = cab.openingCenterY - 0.5 * oh;
        const double y1 = cab.openingCenterY + 0.5 * oh;
        require(x0 >= tw && x1 <= W - tw && y0 >= tw && y1 <= H - tw,
                "half-open opening x in [" + num(x0) + ", " + num(x1) + "] m, y in [" + num(y0) + ", " + num(y1) +
                    "] m does not fit inside the back panel's internal area x in [" + num(tw) + ", " +
                    num(W - tw) + "] m, y in [" + num(tw) + ", " + num(H - tw) + "] m");
    }

    // --- drivers and cutouts (MODEL §4.1)
    const std::vector<DriverPlacement>& drivers = cab.drivers;
    require(!drivers.empty(), "cabinet has no drivers: apply a layout or list the driver positions");

    const MountingConfig& mnt = c.mounting;
    const double a = mnt.cutoutRadius;
    require(a > 0.0, "mounting.cutoutRadius must be > 0 (got " + num(a) + " m)");
    require(mnt.edgeSize >= 0.0, "mounting.edgeSize must be >= 0 (got " + num(mnt.edgeSize) + " m)");
    const double coneOuterRadius = c.speaker.geometry.outerRadius;

    for (std::size_t i = 0; i < drivers.size(); ++i) {
        const DriverPlacement& d = drivers[i];
        const std::string who = "driver " + std::to_string(i);
        // The cutout circle must sit on the baffle with at least wallThickness of material to the outer edge.
        const bool onBaffle = d.x - a >= tw && d.x + a <= W - tw && d.y - a >= tw && d.y + a <= H - tw;
        require(onBaffle, who + " cutout (centre " + num(d.x) + ", " + num(d.y) + " m, radius " + num(a) +
                              " m) leaves less than wallThickness " + num(tw) + " m to the baffle edge");
        // Rear-loaded: the cone passes through its cutout from behind, so the cutout radius must be at least 0.9 x
        // the cone outer radius. A validation rule of this module; MODEL gives no equation for it.
        if (effectiveMounting(c, static_cast<int>(i)) == Mounting::RearLoaded) {
            require(a >= 0.9 * coneOuterRadius,
                    who + " is rear-loaded but cutoutRadius " + num(a) + " m is below 0.9 x cone outerRadius (" +
                        num(0.9 * coneOuterRadius) + " m): the cone must pass through the cutout");
        }
        for (std::size_t j = i + 1; j < drivers.size(); ++j) {
            const double centreDistance = std::hypot(d.x - drivers[j].x, d.y - drivers[j].y);
            require(centreDistance >= 2.0 * a,
                    "driver " + std::to_string(i) + " and driver " + std::to_string(j) +
                        " cutouts overlap (centre distance " + num(centreDistance) + " m < 2 x cutoutRadius)");
        }
    }

    // --- slanted cabinet (MODEL §5.6.7): scope, angle, admissible cross-section Ω (§5.6.1), cutouts and rear disks (§5.6.3).
    // The config module cannot use the cavity module, so these closed forms repeat the cavity's geometry; the cavity still
    // throws on the same conditions if it is built directly.
    if (cab.layout == Layout::L4x12Slant) {
        require(cab.backType == BackType::Closed,
                "layout 4x12-slant needs a closed back: open and half-open backs are not built on the prism (MODEL §5.6.7(i))");
        require(!c.model.enablePanels, "layout 4x12-slant does not support panels (MODEL §5.6.7(ii))");
        const double th = cab.slantAngleDeg;
        const bool angleOk = th >= 0.0 && th < 90.0;  // NaN fails both comparisons
        require(angleOk, "cabinet.slantAngleDeg must lie in [0, 90) degrees (got " + num(th) + ")");
        if (angleOk) {
            const double t = th * kPi / 180.0;
            const double cosT = std::cos(t), tanT = std::tan(t);
            // Admissibility (MODEL §5.6.1): L_y2 > 0 and L_z > h_3, which are the conditions z_Q3 > z_Q4 and H/2 − t_b tan(θ/2) > t_w.
            const double Ly2 = 0.5 * H - tw - tb * std::tan(0.5 * t);
            const double h3 = (0.5 * H - tw) * tanT + tb * (1.0 / cosT - 1.0);
            require(Ly2 > 0.0, "the slanted cross-section needs H/2 - t_b tan(θ/2) > t_w (got L_y2 = " + num(Ly2) +
                                   " m; MODEL §5.6.1)");
            require(Lz > h3, "the slanted cross-section needs L_z > h_3 (got L_z = " + num(Lz) + " m, h_3 = " + num(h3) +
                                 " m; MODEL §5.6.1)");
            if (Ly2 > 0.0 && Lz > h3) {
                // Ω in the internal frame (§5.1): (0,0), (L_y2,0), (L_y,h_3), (L_y,L_z), (0,L_z), counter-clockwise.
                const double vy[5] = {0.0, Ly2, Ly, Ly, 0.0};
                const double vz[5] = {0.0, 0.0, h3, Lz, Lz};
                const auto inside = [&](double py, double pz) {
                    for (int k = 0; k < 5; ++k) {
                        const int k1 = (k + 1) % 5;
                        const double ex = vy[k1] - vy[k], ez = vz[k1] - vz[k];
                        const double dist = (ex * (pz - vz[k]) - ez * (py - vy[k])) / std::hypot(ex, ez);
                        if (dist < -1e-12) return false;
                    }
                    return true;
                };
                const double hinge = 0.5 * H;
                const double rDisk = std::sqrt(c.speaker.Sd / kPi);  // a = √(S_d/π), as the cavity's rear disk (§5.2)
                for (std::size_t i = 0; i < drivers.size(); ++i) {
                    const DriverPlacement& d = drivers[i];
                    const std::string who = "driver " + std::to_string(i);
                    // A cutout that crosses the hinge line would cut both baffle planes (MODEL §5.6.7(v)).
                    require(std::fabs(d.y - hinge) >= a,
                            who + " cutout crosses the hinge line y = H/2 (MODEL §5.6.7(v))");
                    // Rear-face centre and tangent (MODEL §5.6.3) in the internal frame (§5.1), as prism::rearFrame forms them.
                    double nY = 0.0, nZ = 1.0, tY = 1.0, tZ = 0.0, zOut = 0.0;
                    if (d.y >= hinge) {
                        nY = std::sin(t);
                        nZ = cosT;
                        tY = cosT;
                        tZ = -std::sin(t);
                        zOut = -(d.y - hinge) * tanT;
                    }
                    const double fy = d.y - tb * nY - tw;
                    const double fz = -(zOut - tb * nZ + tb);
                    // The disk is inside the convex Ω iff both ends of its diameter are (a segment in a convex set).
                    const double ty = tY, tz = -tZ;
                    const bool ends = inside(fy + rDisk * ty, fz + rDisk * tz) && inside(fy - rDisk * ty, fz - rDisk * tz);
                    require(ends, who + " rear disk is not inside the slanted cross-section (MODEL §5.6.7(v))");
                }
            }
        }
    } else {
        require(cab.slantAngleDeg == 0.0,
                "cabinet.slantAngleDeg applies only to layout 4x12-slant (got " + num(cab.slantAngleDeg) + ")");
    }

    // --- wiring: series-parallel is two or more equal series strings in parallel, so it needs an even count of at least 4
    if (resolveWiring(c) == WiringKind::SeriesParallel) {
        const std::size_t n = drivers.size();
        require(n >= 4 && n % 2 == 0,
                "series-parallel wiring needs an even number of drivers, at least 4 (cabinet has " +
                    std::to_string(n) + ")");
    }

    // --- speaker: Thiele–Small inputs must be positive (MODEL §2.1) and the voice-coil values usable (MODEL §2.2)
    const SpeakerPreset& sp = c.speaker;
    require(sp.Re > 0.0, "speaker.Re must be > 0 (got " + num(sp.Re) + " ohm)");
    require(sp.Bl > 0.0, "speaker.Bl must be > 0 (got " + num(sp.Bl) + " T·m)");
    require(sp.Mms > 0.0, "speaker.Mms must be > 0 (got " + num(sp.Mms) + " kg)");
    require(sp.Cms > 0.0, "speaker.Cms must be > 0 (got " + num(sp.Cms) + " m/N)");
    require(sp.Rms > 0.0, "speaker.Rms must be > 0 (got " + num(sp.Rms) + " kg/s)");
    require(sp.Sd > 0.0, "speaker.Sd must be > 0 (got " + num(sp.Sd) + " m²)");
    require(sp.Le >= 0.0, "speaker.Le must be >= 0 (got " + num(sp.Le) + " H)");
    require(sp.L2 >= 0.0, "speaker.L2 must be >= 0 (got " + num(sp.L2) + " H)");
    if (sp.voiceCoilModel == VoiceCoilModel::LR2) {
        // The LR-2 term R2·jωL2/(R2 + jωL2) is undefined when R2 = 0 and L2 = 0 together.
        require(sp.R2 > 0.0, "speaker.R2 must be > 0 for the LR-2 voice-coil model (got " + num(sp.R2) + " ohm)");
    }
    require(coneOuterRadius > 0.0, "speaker.geometry.outerRadius must be > 0 (got " + num(coneOuterRadius) + " m)");

    // --- amplifier
    require(c.amp.outputResistance >= 0.0,
            "amp.outputResistance must be >= 0 (got " + num(c.amp.outputResistance) + " ohm)");
    require(c.amp.outputInductance >= 0.0,
            "amp.outputInductance must be >= 0 (got " + num(c.amp.outputInductance) + " H)");

    // --- microphone (MODEL §10)
    const MicConfig& mic = c.mic;
    if (!drivers.empty()) {
        require(mic.speakerIndex >= 0 && static_cast<std::size_t>(mic.speakerIndex) < drivers.size(),
                "mic.speakerIndex " + std::to_string(mic.speakerIndex) + " is out of range (cabinet has " +
                    std::to_string(drivers.size()) + " drivers)");
    }
    require(mic.distance >= 0.0, "mic.distance must be >= 0 (got " + num(mic.distance) + " m from the reference)");
    const MicModel& m = mic.model;
    require(m.pattern >= 0.0 && m.pattern <= 1.0, "mic.model.pattern must lie in [0, 1] (got " + num(m.pattern) + ")");
    require(m.capsuleRadius > 0.0, "mic.model.capsuleRadius must be > 0 (got " + num(m.capsuleRadius) + " m)");
    require(m.resonanceHz > 0.0, "mic.model.resonanceHz must be > 0 (got " + num(m.resonanceHz) + " Hz)");
    require(m.resonanceQ > 0.0, "mic.model.resonanceQ must be > 0 (got " + num(m.resonanceQ) + ")");
    require(m.lowCornerHz > 0.0, "mic.model.lowCornerHz must be > 0 (got " + num(m.lowCornerHz) + " Hz)");
    require(m.highCornerHz > m.lowCornerHz,
            "mic.model.highCornerHz must be above lowCornerHz (got " + num(m.highCornerHz) + " Hz)");

    // --- environment (MODEL §0): the ideal-gas air model needs T above absolute zero and positive pressure
    require(c.environment.temperatureC > -273.15,
            "environment.temperatureC must be above -273.15 (got " + num(c.environment.temperatureC) + ")");
    require(c.environment.staticPressure > 0.0,
            "environment.staticPressure must be > 0 (got " + num(c.environment.staticPressure) + " Pa)");

    // --- model options: counts used as sizes must be at least one
    const ModelOptions& opt = c.model;
    require(opt.cavitySwitchHz >= 0.0, "model.cavitySwitchHz must be >= 0 (0 = automatic)");
    require(opt.maxCavityModes >= 1, "model.maxCavityModes must be >= 1");
    require(opt.waveguideSections >= 1, "model.waveguideSections must be >= 1");
    require(opt.waveguideMaxModes >= 1, "model.waveguideMaxModes must be >= 1");
    require(opt.capsuleRadialNodes >= 1, "model.capsuleRadialNodes must be >= 1");
    require(opt.capsuleAzimuthNodes >= 1, "model.capsuleAzimuthNodes must be >= 1");
    require(opt.openingPatchesX >= 1, "model.openingPatchesX must be >= 1");
    require(opt.openingPatchesY >= 1, "model.openingPatchesY must be >= 1");

    return errors;
}

} // namespace bw
