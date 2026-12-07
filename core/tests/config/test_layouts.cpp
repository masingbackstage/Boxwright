// Standard layouts, driver placement, wiring, mounting resolution and physical validation (MODEL §4.1, §5.1, §5.5).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cstddef>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"

using namespace bw;
using Catch::Matchers::WithinAbs;

namespace {

constexpr double kTol = 1e-12;

// Does any validation error contain this text?
bool hasError(const std::vector<std::string>& errors, const std::string& text) {
    for (const std::string& error : errors) {
        if (error.find(text) != std::string::npos) return true;
    }
    return false;
}

std::string joined(const std::vector<std::string>& lines) {
    std::string out;
    for (const std::string& line : lines) {
        out += line;
        out += '\n';
    }
    return out;
}

// A config set up as the UI does when a layout is chosen: its typical external size, then its driver grid.
CabinetConfig configFor(Layout layout) {
    CabinetConfig c;
    c.cabinet.layout = layout;
    const ExternalSize size = defaultCabinetSize(layout);
    c.cabinet.width = size.width;
    c.cabinet.height = size.height;
    c.cabinet.depth = size.depth;
    applyLayout(c);
    return c;
}

} // namespace

TEST_CASE("typical external size per layout", "[config][layout]") {
    const ExternalSize one = defaultCabinetSize(Layout::L1x12);
    CHECK(one.width == 0.51);
    CHECK(one.height == 0.46);
    CHECK(one.depth == 0.27);
    const ExternalSize two = defaultCabinetSize(Layout::L2x12);
    CHECK(two.width == 0.76);
    CHECK(two.height == 0.50);
    CHECK(two.depth == 0.27);
    const ExternalSize four = defaultCabinetSize(Layout::L4x12);
    CHECK(four.width == 0.76);
    CHECK(four.height == 0.76);
    CHECK(four.depth == 0.36);
    const ExternalSize big = defaultCabinetSize(Layout::L4x12Oversized);
    CHECK(big.width == 0.80);
    CHECK(big.height == 0.82);
    CHECK(big.depth == 0.38);
    const ExternalSize custom = defaultCabinetSize(Layout::Custom);
    CHECK(custom.width == one.width);
    CHECK(custom.height == one.height);
    CHECK(custom.depth == one.depth);
}

TEST_CASE("1x12 and 2x12 driver centres", "[config][layout]") {
    const std::vector<DriverPlacement> one = defaultDriverPlacements(Layout::L1x12, 0.51, 0.46);
    REQUIRE(one.size() == std::size_t{1});
    CHECK_THAT(one[0].x, WithinAbs(0.255, kTol));
    CHECK_THAT(one[0].y, WithinAbs(0.23, kTol));

    const std::vector<DriverPlacement> two = defaultDriverPlacements(Layout::L2x12, 0.76, 0.50);
    REQUIRE(two.size() == std::size_t{2});
    CHECK_THAT(two[0].x, WithinAbs(0.38 - 0.155, kTol));  // left
    CHECK_THAT(two[0].y, WithinAbs(0.25, kTol));
    CHECK_THAT(two[1].x, WithinAbs(0.38 + 0.155, kTol));  // right
    CHECK_THAT(two[1].y, WithinAbs(0.25, kTol));
}

TEST_CASE("4x12 and oversized driver grids run the top row first", "[config][layout]") {
    struct Case {
        Layout layout;
        double width;
        double height;
    };
    const Case cases[] = {{Layout::L4x12, 0.76, 0.76}, {Layout::L4x12Oversized, 0.80, 0.82}};
    for (const Case& test : cases) {
        const std::vector<DriverPlacement> d = defaultDriverPlacements(test.layout, test.width, test.height);
        REQUIRE(d.size() == std::size_t{4});
        const double cx = 0.5 * test.width;
        const double cy = 0.5 * test.height;
        // top-left, top-right, bottom-left, bottom-right; "top" is the larger y
        CHECK_THAT(d[0].x, WithinAbs(cx - 0.155, kTol));
        CHECK_THAT(d[0].y, WithinAbs(cy + 0.155, kTol));
        CHECK_THAT(d[1].x, WithinAbs(cx + 0.155, kTol));
        CHECK_THAT(d[1].y, WithinAbs(cy + 0.155, kTol));
        CHECK_THAT(d[2].x, WithinAbs(cx - 0.155, kTol));
        CHECK_THAT(d[2].y, WithinAbs(cy - 0.155, kTol));
        CHECK_THAT(d[3].x, WithinAbs(cx + 0.155, kTol));
        CHECK_THAT(d[3].y, WithinAbs(cy - 0.155, kTol));
    }
}

TEST_CASE("applyLayout fills drivers and keeps hand-placed custom positions", "[config][layout]") {
    CabinetConfig c;  // default 1x12 with no drivers yet
    applyLayout(c);
    REQUIRE(c.cabinet.drivers.size() == std::size_t{1});

    c.cabinet.layout = Layout::L2x12;
    applyLayout(c);
    REQUIRE(c.cabinet.drivers.size() == std::size_t{2});  // refilled from the layout

    // Custom with positions: left alone.
    c.cabinet.layout = Layout::Custom;
    c.cabinet.drivers[0].x = 0.1;
    c.cabinet.drivers[0].y = 0.2;
    applyLayout(c);
    CHECK(c.cabinet.drivers[0].x == 0.1);
    CHECK(c.cabinet.drivers[0].y == 0.2);

    // Custom with no positions: one centred driver.
    c.cabinet.drivers.clear();
    applyLayout(c);
    REQUIRE(c.cabinet.drivers.size() == std::size_t{1});
    CHECK_THAT(c.cabinet.drivers[0].x, WithinAbs(0.255, kTol));
    CHECK_THAT(c.cabinet.drivers[0].y, WithinAbs(0.23, kTol));
}

TEST_CASE("applyLayout keeps per-driver mounting overrides by slot index", "[config][layout]") {
    CabinetConfig c = configFor(Layout::L4x12);
    c.cabinet.drivers[1].mountingOverride = Mounting::FrontLoaded;
    c.cabinet.drivers[3].mountingOverride = Mounting::FrontLoaded;
    applyLayout(c);  // refilled in place: same layout, same slots
    CHECK(c.cabinet.drivers[1].mountingOverride == Mounting::FrontLoaded);
    CHECK(c.cabinet.drivers[3].mountingOverride == Mounting::FrontLoaded);
    CHECK_FALSE(c.cabinet.drivers[0].mountingOverride.has_value());

    // Switching to a 2x12 keeps the override in slot 1 and drops the one in slot 3, which no longer exists.
    c.cabinet.layout = Layout::L2x12;
    applyLayout(c);
    REQUIRE(c.cabinet.drivers.size() == std::size_t{2});
    CHECK(c.cabinet.drivers[1].mountingOverride == Mounting::FrontLoaded);
    CHECK_FALSE(c.cabinet.drivers[0].mountingOverride.has_value());
}

TEST_CASE("resolveWiring picks series-parallel for four drivers and parallel otherwise", "[config][layout]") {
    CabinetConfig c = configFor(Layout::L4x12);
    CHECK(resolveWiring(c) == WiringKind::SeriesParallel);
    c = configFor(Layout::L4x12Oversized);
    CHECK(resolveWiring(c) == WiringKind::SeriesParallel);
    c = configFor(Layout::L2x12);
    CHECK(resolveWiring(c) == WiringKind::Parallel);
    c = configFor(Layout::L1x12);
    CHECK(resolveWiring(c) == WiringKind::Parallel);
    c.wiring.kind = WiringKind::Series;
    CHECK(resolveWiring(c) == WiringKind::Series);  // an explicit choice wins over Auto
}

TEST_CASE("effectiveMounting prefers a driver override over the cabinet setting", "[config][layout]") {
    CabinetConfig c = configFor(Layout::L2x12);
    c.mounting.mounting = Mounting::RearLoaded;
    c.cabinet.drivers[0].mountingOverride = Mounting::FrontLoaded;
    CHECK(effectiveMounting(c, 0) == Mounting::FrontLoaded);
    CHECK(effectiveMounting(c, 1) == Mounting::RearLoaded);
    CHECK(effectiveMounting(c, 9) == Mounting::RearLoaded);  // out of range: the cabinet setting
    CHECK(effectiveMounting(c, -1) == Mounting::RearLoaded);
}

TEST_CASE("each standard layout validates at its typical size", "[config][validate]") {
    const Layout layouts[] = {Layout::L1x12, Layout::L2x12, Layout::L4x12, Layout::L4x12Oversized};
    for (const Layout layout : layouts) {
        const std::vector<std::string> errors = validate(configFor(layout));
        INFO(joined(errors));
        CHECK(errors.empty());
    }
}

TEST_CASE("validate rejects non-positive and too-thin cabinet dimensions", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.cabinet.width = -0.5;
    CHECK(hasError(validate(c), "cabinet.width"));

    c = configFor(Layout::L1x12);
    c.cabinet.height = 0.0;
    CHECK(hasError(validate(c), "cabinet.height"));

    c = configFor(Layout::L1x12);
    c.cabinet.depth = 0.0;
    CHECK(hasError(validate(c), "cabinet.depth"));

    // Internal width W - 2 t_w = 0.03 - 0.036 is negative.
    c = configFor(Layout::L1x12);
    c.cabinet.width = 0.03;
    CHECK(hasError(validate(c), "internal width"));

    // Internal height H - 2 t_w = 0.05 - 0.036 is 0.014 m, below the 0.02 m minimum.
    c = configFor(Layout::L1x12);
    c.cabinet.height = 0.05;
    CHECK(hasError(validate(c), "internal height"));

    // A closed back takes depth: 0.04 - 0.018 - 0.012 = 0.01 m internal.
    c = configFor(Layout::L1x12);
    c.cabinet.depth = 0.04;
    CHECK(hasError(validate(c), "internal depth"));

    // An open back has no back panel: 0.04 - 0.018 = 0.022 m internal, which passes.
    c.cabinet.backType = BackType::Open;
    CHECK_FALSE(hasError(validate(c), "internal depth"));
}

TEST_CASE("driver cutouts stay a wall thickness inside the baffle", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.mounting.cutoutRadius = 0.23;  // centre height 0.23 m, so the cutout reaches the bottom edge
    CHECK(hasError(validate(c), "driver 0 cutout"));

    c = configFor(Layout::L1x12);
    c.mounting.cutoutRadius = 0.0;
    CHECK(hasError(validate(c), "mounting.cutoutRadius"));
}

TEST_CASE("rear-loaded drivers need a cutout of at least 0.9 cone radius", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.speaker.geometry.outerRadius = 0.123;
    c.mounting.cutoutRadius = 0.10;  // 0.10 < 0.9 x 0.123 = 0.1107 m
    CHECK(hasError(validate(c), "rear-loaded but cutoutRadius"));

    c.mounting.mounting = Mounting::FrontLoaded;
    CHECK(validate(c).empty());

    // A per-driver override brings the rule back for that driver only.
    c.cabinet.drivers[0].mountingOverride = Mounting::RearLoaded;
    CHECK(hasError(validate(c), "driver 0 is rear-loaded"));
}

TEST_CASE("driver cutouts must not overlap", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L2x12);  // centres 0.31 m apart
    c.mounting.cutoutRadius = 0.16;              // 2a = 0.32 m > 0.31 m
    CHECK(hasError(validate(c), "cutouts overlap"));

    c.mounting.cutoutRadius = 0.15;  // 2a = 0.30 m < 0.31 m
    CHECK(validate(c).empty());
}

TEST_CASE("half-open back opening must fit inside the back panel", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.cabinet.backType = BackType::HalfOpen;
    c.cabinet.openingWidth = 0.2;
    c.cabinet.openingHeight = 0.2;
    c.cabinet.openingCenterY = 0.23;
    CHECK(validate(c).empty());

    c.cabinet.openingWidth = 0.6;  // wider than the 0.474 m internal width
    CHECK(hasError(validate(c), "half-open opening"));

    c = configFor(Layout::L1x12);
    c.cabinet.backType = BackType::HalfOpen;  // no opening size given
    CHECK(hasError(validate(c), "openingWidth and openingHeight > 0"));
}

TEST_CASE("speaker Thiele-Small inputs must be positive", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.speaker.Bl = 0.0;
    CHECK(hasError(validate(c), "speaker.Bl"));

    c = configFor(Layout::L1x12);
    c.speaker.Mms = 0.0;
    CHECK(hasError(validate(c), "speaker.Mms"));

    c = configFor(Layout::L1x12);
    c.speaker.Cms = 0.0;
    CHECK(hasError(validate(c), "speaker.Cms"));

    c = configFor(Layout::L1x12);
    c.speaker.Rms = 0.0;
    CHECK(hasError(validate(c), "speaker.Rms"));

    c = configFor(Layout::L1x12);
    c.speaker.Sd = 0.0;
    CHECK(hasError(validate(c), "speaker.Sd"));

    c = configFor(Layout::L1x12);
    c.speaker.Re = -6.0;
    CHECK(hasError(validate(c), "speaker.Re"));
}

TEST_CASE("mic speaker index and distance are range checked", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L2x12);
    c.mic.speakerIndex = 2;  // only drivers 0 and 1 exist
    CHECK(hasError(validate(c), "mic.speakerIndex"));

    c.mic.speakerIndex = -1;
    CHECK(hasError(validate(c), "mic.speakerIndex"));

    c.mic.speakerIndex = 1;
    CHECK(validate(c).empty());

    c.mic.distance = -0.01;
    CHECK(hasError(validate(c), "mic.distance"));

    c.mic.distance = 0.0;
    CHECK(validate(c).empty());
}

TEST_CASE("explicit series-parallel wiring needs an even count of at least four", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L2x12);
    c.wiring.kind = WiringKind::SeriesParallel;
    CHECK(hasError(validate(c), "series-parallel wiring needs an even number"));

    c = configFor(Layout::L4x12);
    c.wiring.kind = WiringKind::SeriesParallel;
    CHECK(validate(c).empty());
}

TEST_CASE("material id must name a known panel material", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.cabinet.materialId = "unobtainium";
    CHECK(hasError(validate(c), "cabinet.materialId"));

    c.cabinet.materialId = "birch_ply";
    CHECK(validate(c).empty());
}

TEST_CASE("environment and model options are range checked", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.environment.temperatureC = -300.0;
    CHECK(hasError(validate(c), "environment.temperatureC"));

    c = configFor(Layout::L1x12);
    c.environment.staticPressure = 0.0;
    CHECK(hasError(validate(c), "environment.staticPressure"));

    c = configFor(Layout::L1x12);
    c.model.maxCavityModes = 0;
    CHECK(hasError(validate(c), "model.maxCavityModes"));

    c = configFor(Layout::L1x12);
    c.model.openingPatchesX = 0;
    CHECK(hasError(validate(c), "model.openingPatchesX"));
}

TEST_CASE("validate returns every error, not just the first", "[config][validate]") {
    CabinetConfig c = configFor(Layout::L1x12);
    c.cabinet.width = -0.5;
    c.speaker.Bl = 0.0;
    c.mic.distance = -0.01;
    const std::vector<std::string> errors = validate(c);
    CHECK(hasError(errors, "cabinet.width"));
    CHECK(hasError(errors, "speaker.Bl"));
    CHECK(hasError(errors, "mic.distance"));
    CHECK(errors.size() >= std::size_t{3});
}
