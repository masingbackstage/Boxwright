// Geometry helpers, speaker mesh and front samples (MODEL §3.1, §3.2): analytic checks. Tagged [structure][geometry].
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/structure/structure.hpp"
#include "../../src/structure/shell_fe.hpp"
#include "../../src/structure/speaker_mesh.hpp"

namespace bws = bw::structure;
namespace det = bw::structure::detail;
namespace fe = bw::structure::fe;

namespace {
constexpr double kTwoPi = 2.0 * std::numbers::pi;
} // namespace

TEST_CASE("geometry: cone profile runs from the rim (z=0) to the neck (z=-h_c)", "[structure][geometry]") {
    const bw::ConeGeometry g;
    REQUIRE(bws::coneSurfaceZ(g, g.outerRadius) == 0.0);
    REQUIRE(bws::coneSurfaceZ(g, g.neckRadius) == -g.depth);
    bw::ConeGeometry curved = g;
    curved.flare = 1.0;
    const double rMid = 0.5 * (g.outerRadius + g.neckRadius);  // u = 1/2, so z = −h·u² = −h/4
    REQUIRE(std::abs(bws::coneSurfaceZ(curved, rMid) + 0.25 * g.depth) < 1e-15);
}

TEST_CASE("geometry: dust-cap apex agrees with the speaker mesh", "[structure][geometry]") {
    const bw::SpeakerPreset sp;
    const det::SpeakerMesh sm = det::buildSpeakerMesh(sp, bws::StructureOptions{});
    REQUIRE(std::abs(bws::dustCapApexZ(sp.geometry) - sm.apexZ) < 1e-15);
    REQUIRE(std::abs(sm.junctionZ - bws::coneSurfaceZ(sp.geometry, sp.geometry.dustCapRadius)) < 1e-15);
    REQUIRE(std::abs(sm.apexZ - sm.junctionZ - sp.geometry.dustCapHeight) < 1e-15);
}

TEST_CASE("geometry: recess volume matches the closed form for a flat cap and no roll", "[structure][geometry]") {
    bw::ConeGeometry g;
    g.dustCapHeight = 0.0;
    g.surroundWidth = 0.0;
    const double rvc = g.neckRadius, ro = g.outerRadius, rdc = g.dustCapRadius, h = g.depth;
    const double span = ro - rvc;
    const double zJ = -h * (ro - rdc) / span;
    const double iCap = zJ * rdc * rdc / 2.0;  // ∫_0^{r_dc} z·r dr, flat disc at z_J
    const double iCone = -(h / span) * (ro * ro * ro / 6.0 - ro * rdc * rdc / 2.0 + rdc * rdc * rdc / 3.0);
    const double ref = -2.0 * std::numbers::pi * (iCap + iCone);
    REQUIRE(std::abs(bws::recessVolume(g) / ref - 1.0) < 1e-9);
}

TEST_CASE("geometry: recess volume of the default cone is positive and below its bounding cylinder",
          "[structure][geometry]") {
    const bw::ConeGeometry g;
    const double v = bws::recessVolume(g);
    REQUIRE(v > 0.0);
    REQUIRE(v < std::numbers::pi * g.outerRadius * g.outerRadius * g.depth);
}

TEST_CASE("geometry: front samples are unit-normal, ordered outward and project exactly onto the disc",
          "[structure][geometry]") {
    const bw::SpeakerPreset sp;
    const det::SpeakerMesh sm = det::buildSpeakerMesh(sp, bws::StructureOptions{});
    const double ro = sp.geometry.outerRadius;
    const double rs = ro + sp.geometry.surroundWidth;
    double total = 0.0, inner = 0.0, prevR = -1.0;
    for (const det::FrontSample& s : sm.samples) {
        REQUIRE(std::abs(s.nr * s.nr + s.nz * s.nz - 1.0) < 1e-12);
        REQUIRE(s.r >= prevR - 1e-15);
        prevR = s.r;
        // Telescoping projection: nz·dS = 2πr·dr along the chain apex → rim → outer edge.
        const double proj = s.nz * s.dS;
        total += proj;
        if (s.r < ro) inner += proj;
    }
    REQUIRE(std::abs(total / (std::numbers::pi * rs * rs) - 1.0) < 1e-9);
    REQUIRE(std::abs(inner / (std::numbers::pi * ro * ro) - 1.0) < 1e-9);
}

TEST_CASE("geometry: element sizes obey the bending-wavelength rule at 1.5 fMax", "[structure][geometry]") {
    const bw::SpeakerPreset sp;
    const bws::StructureOptions opt;
    const det::SpeakerMesh sm = det::buildSpeakerMesh(sp, opt);
    const double omegaStar = kTwoPi * 1.5 * opt.fMax;
    REQUIRE(sm.mesh.a.size() >= static_cast<std::size_t>(opt.minElements));
    std::size_t surroundElements = 0;
    std::size_t frontElements = 0;
    for (std::size_t e = 0; e < sm.mesh.a.size(); ++e) {
        const fe::Material& mat = sm.mesh.materials[static_cast<std::size_t>(sm.mesh.region[e])];
        const double D = mat.E * std::pow(mat.t, 3) / (12.0 * (1.0 - mat.nu * mat.nu));
        const double lambda = kTwoPi * std::pow(D / (mat.rho * mat.t), 0.25) / std::sqrt(omegaStar);
        const double L = fe::elementGeometry(sm.mesh, static_cast<int>(e)).L;
        REQUIRE(L <= lambda / opt.elementsPerBendingWavelength * (1.0 + 1e-12));
        if (sm.mesh.region[e] == 2) ++surroundElements;
        if (sm.mesh.front[e]) ++frontElements;
    }
    REQUIRE(surroundElements >= 6);
    REQUIRE(sm.samples.size() == static_cast<std::size_t>(fe::kGaussPoints) * frontElements);
}
