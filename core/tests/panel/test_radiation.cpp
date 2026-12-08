// Panel radiated energy fraction (MODEL §9.5): a thin MDF back radiates a larger share of the power than a thick birch back.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>
#include <vector>

#include "../cavity/cavity_test_support.hpp"
#include "boxwright/cavity/cavity.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/panel/coupling.hpp"
#include "boxwright/panel/panel.hpp"
#include "boxwright/panel/radiation.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/physics/materials.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace {

// f = ΣP_wall / (ΣP_wall + ΣP_drv), summed over the coupled bins 1 … f_c (MODEL §9.5), for a closed one-driver cabinet whose
// back plate is material `materialId` of thickness `h`. The other walls are birch plywood. The drive is a unit mouth volume
// velocity, the same for both cabinets, so the comparison depends only on the back plate.
double panelFraction(const std::string& materialId, double h) {
    const bw::Air air = bw::makeAir(20.0);
    bw::CabinetConfig c = bw::cavity_test::makeCabinet(0.6, 0.45, 0.3, bw::BackType::Closed, {{0.3, 0.2}});
    c.mounting.cutoutRadius = 0.05;  // the default 0.141 m cutout does not fit this small baffle (MODEL §9.1)
    c.cabinet.tolex = false;
    c.cabinet.backThickness = h;
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::cavity::InternalGeometry& g = cav.geometry();
    std::vector<bw::panel::PlateSpec> walls = bw::panel::wallSpecs(c, g.Lx, g.Ly, g.Lz);
    const bw::PanelMaterial* m = bw::findPanelMaterial(materialId);
    REQUIRE(m != nullptr);
    for (bw::panel::PlateSpec& s : walls) {
        if (s.wall != bw::panel::WallId::Back) continue;
        s.h = h;
        s.youngsAlong = m->youngsAlong;
        s.youngsAcross = m->youngsAcross;
        s.shearModulus = m->shearModulus;
        s.poisson = m->poisson;
        s.surfaceMass = m->density * h;
        s.lossFactor = m->lossFactor;
    }

    const bw::FrequencyGrid grid;
    const bw::panel::PanelCoupling pc(walls, cav, air, grid);
    REQUIRE(pc.numDrivers() == 1);
    const int top = static_cast<int>(std::lround(bw::constants::kPanelCouplingMaxHz * grid.nfft / grid.sampleRate));
    double sumWall = 0.0, sumDrv = 0.0;
    bw::panel::BinSolution s;
    for (int b = 1; b <= top; ++b) {
        pc.solveBin(b, s);
        const std::vector<double> P = bw::panel::wallRadiatedPower(pc, b, s.X);  // one drive, so X is one value per mode
        for (const double p : P) sumWall += p;
        const double omega = bw::kTwoPi * grid.frequency(static_cast<std::size_t>(b));
        // P_drv = ½ Re(Z_pist) |Q|² with Q = 1 (MODEL §9.5), the baffled piston of the driver's radius.
        sumDrv += 0.5 * bw::radiation::baffledPistonImpedance(omega / air.c, c.mounting.cutoutRadius, air).real();
    }
    return sumWall / (sumWall + sumDrv);
}

} // namespace

TEST_CASE("panel energy: a thin MDF back radiates a larger fraction than a thick birch back", "[panel][energy]") {
    const double thin = panelFraction("mdf", 0.012);
    const double thick = panelFraction("birch_ply", 0.018);
    INFO("panel-radiated energy fraction: thin MDF back " << thin << ", thick birch back " << thick);
    CHECK(thin > 0.0);
    CHECK(thick > 0.0);
    CHECK(thin > thick);
}

TEST_CASE("panel radiation: transfers are finite and the grille multiplies the baffle paths only", "[panel][radiation]") {
    // Two drivers on the 0.6 × 0.45 × 0.3 m closed box of the coupling tests, one microphone 0.5 m in front of the baffle.
    const bw::Air air = bw::makeAir(20.0);
    bw::CabinetConfig c = bw::cavity_test::makeCabinet(0.6, 0.45, 0.3, bw::BackType::Closed, {{0.15, 0.12}, {0.45, 0.33}});
    c.mounting.cutoutRadius = 0.05;
    const bw::cavity::CavityModel cav(c, air, bw::cavity::CavityOptions{});
    const bw::FrequencyGrid grid;
    const bw::panel::PanelCoupling pc(c, cav, air, grid);

    bw::panel::MicPose mic;
    bw::radiation::FieldPoint fp;
    fp.position = bw::Vec3{0.3, 0.2, 0.5};
    fp.axis = bw::Vec3{0.0, 0.0, -1.0};
    mic.points.push_back(fp);
    mic.weights.push_back(1.0);
    mic.alpha = 0.5;
    const bw::panel::PanelTransfer t = bw::panel::computePanelTransfer(pc, c, mic, air);
    REQUIRE(t.numModes == static_cast<std::size_t>(pc.numCoupledModes()));
    REQUIRE(t.numBins == grid.numBins());

    bool finite = true;
    double baffleMax = 0.0, freeMax = 0.0;
    for (const bw::cplx& z : t.baffle) finite = finite && std::isfinite(z.real()) && std::isfinite(z.imag());
    for (const bw::cplx& z : t.free) finite = finite && std::isfinite(z.real()) && std::isfinite(z.imag());
    for (const bw::cplx& z : t.baffle) baffleMax = std::max(baffleMax, std::abs(z));
    for (const bw::cplx& z : t.free) freeMax = std::max(freeMax, std::abs(z));
    CHECK(finite);
    CHECK(baffleMax > 0.0);
    CHECK(freeMax > 0.0);

    // The grille acts on the baffle paths only (MODEL §9.4): p(grille) − p(no grille) = Σ jω ξ_k baffle_k(ω).
    bw::panel::BinSolution s;
    const int bin = 40;  // about 234 Hz, where the wall modes respond
    pc.solveBin(bin, s);
    const double omega = bw::kTwoPi * grid.frequency(static_cast<std::size_t>(bin));
    const bw::cplx grille{0.7, -0.2};
    const bw::cplx pOpen = bw::panel::panelPressureAtBin(t, bin, omega, s.X, bw::cplx{1.0, 0.0});
    const bw::cplx pGrille = bw::panel::panelPressureAtBin(t, bin, omega, s.X, grille);
    bw::cplx baffleOnly{};
    for (std::size_t k = 0; k < t.numModes; ++k)
        baffleOnly += bw::kJ * (omega * s.X[k]) * t.baffle[k * t.numBins + static_cast<std::size_t>(bin)];
    INFO("grille split at bin " << bin << ": " << std::abs(pGrille - (grille * baffleOnly + (pOpen - baffleOnly))));
    CHECK(std::abs(pGrille - (grille * baffleOnly + (pOpen - baffleOnly))) <= 1e-12 * std::abs(pOpen));
}
