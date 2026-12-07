// Panel material presets (MODEL §9.1) and the tolex covering (MODEL §9.3).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cstddef>
#include <string>

#include "boxwright/physics/materials.hpp"

using namespace bw;
using Catch::Matchers::WithinRel;

namespace {

const char* const kPanelIds[] = {"birch_ply", "poplar_ply", "mdf", "pine"};

// Looks up a material that must exist; the test fails otherwise. It takes a C string so that a call with a literal does
// not create a temporary std::string that the returned reference could appear to outlive (-Wdangling-reference).
const PanelMaterial& requireMaterial(const char* id) {
    const PanelMaterial* m = findPanelMaterial(std::string(id));
    REQUIRE(m != nullptr);
    return *m;
}

} // namespace

TEST_CASE("panel presets exist for birch ply, poplar ply, MDF and pine", "[config][materials]") {
    CHECK(panelMaterials().size() == std::size_t{4});
    for (const char* id : kPanelIds) {
        INFO(id);
        const PanelMaterial& m = requireMaterial(id);
        CHECK(m.id == id);
        CHECK(!m.name.empty());
        CHECK(!m.source.empty());
    }
    CHECK(findPanelMaterial("unobtainium") == nullptr);
}

TEST_CASE("panel moduli, densities and loss factors are the specified midpoints", "[config][materials]") {
    const PanelMaterial& birch = requireMaterial("birch_ply");
    CHECK_THAT(birch.youngsAlong, WithinRel(11.0e9, 1e-12));
    CHECK_THAT(birch.youngsAcross, WithinRel(7.0e9, 1e-12));
    CHECK_THAT(birch.density, WithinRel(680.0, 1e-12));
    CHECK_THAT(birch.lossFactor, WithinRel(0.015, 1e-12));

    const PanelMaterial& poplar = requireMaterial("poplar_ply");
    CHECK_THAT(poplar.youngsAlong, WithinRel(7.0e9, 1e-12));
    CHECK_THAT(poplar.youngsAcross, WithinRel(3.5e9, 1e-12));
    CHECK_THAT(poplar.density, WithinRel(475.0, 1e-12));
    CHECK_THAT(poplar.lossFactor, WithinRel(0.015, 1e-12));

    const PanelMaterial& mdf = requireMaterial("mdf");
    CHECK_THAT(mdf.youngsAlong, WithinRel(3.25e9, 1e-12));
    CHECK_THAT(mdf.youngsAcross, WithinRel(3.25e9, 1e-12));
    CHECK_THAT(mdf.density, WithinRel(725.0, 1e-12));
    CHECK_THAT(mdf.lossFactor, WithinRel(0.03, 1e-12));

    const PanelMaterial& pine = requireMaterial("pine");
    CHECK_THAT(pine.youngsAlong, WithinRel(8.75e9, 1e-12));
    CHECK_THAT(pine.youngsAcross, WithinRel(8.75e9 * 0.045, 1e-12));
    CHECK_THAT(pine.density, WithinRel(425.0, 1e-12));
    CHECK_THAT(pine.lossFactor, WithinRel(0.015, 1e-12));
}

TEST_CASE("shear moduli follow the relations stated in their sources", "[config][materials]") {
    // Plies: G_xy = E_x × 520/7000 (MDPI Forests 16 birch-plywood ratio; poplar uses the same ratio as an assumption).
    CHECK_THAT(requireMaterial("birch_ply").shearModulus, WithinRel(11.0e9 * 520.0 / 7000.0, 1e-12));
    CHECK_THAT(requireMaterial("poplar_ply").shearModulus, WithinRel(7.0e9 * 520.0 / 7000.0, 1e-12));

    // MDF is treated as isotropic: G = E / (2(1 + ν)).
    const PanelMaterial& mdf = requireMaterial("mdf");
    CHECK_THAT(mdf.shearModulus, WithinRel(mdf.youngsAlong / (2.0 * (1.0 + mdf.poisson)), 1e-12));

    // Pine: G_LT = 0.060 E_L.
    CHECK_THAT(requireMaterial("pine").shearModulus, WithinRel(8.75e9 * 0.060, 1e-12));
}

TEST_CASE("panel values are physically ordered and every entry is sourced", "[config][materials]") {
    for (const PanelMaterial& m : panelMaterials()) {
        INFO(m.id);
        CHECK(m.youngsAlong >= m.youngsAcross);
        CHECK(m.shearModulus > 0.0);
        CHECK(m.shearModulus < m.youngsAlong);
        CHECK(m.poisson > 0.0);
        CHECK(m.poisson < 0.5);
        CHECK(m.density > 300.0);
        CHECK(m.density < 1200.0);
        CHECK(m.lossFactor > 0.0);
        CHECK(m.lossFactor < 0.1);
        CHECK(!m.source.empty());
    }
}

TEST_CASE("tolex covering is inside the MODEL section 9.3 ranges", "[config][materials]") {
    const TolexProperties tolex = tolexProperties();
    // MODEL §9.3: surface mass ≈ 0.3–0.6 kg/m² and Δη ≈ 0.002–0.01.
    CHECK(tolex.surfaceMass >= 0.3);
    CHECK(tolex.surfaceMass <= 0.6);
    CHECK_THAT(tolex.surfaceMass, WithinRel(0.45, 1e-12));
    CHECK(tolex.addedLossFactor >= 0.002);
    CHECK(tolex.addedLossFactor <= 0.01);
    CHECK(!tolex.source.empty());
}
