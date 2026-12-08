// Cavity side of the panel coupling (MODEL §9.2): the mouth-correction entry point must reproduce rearImpedance()
// exactly when there is no correction, must add ΔZ at the mouth for a rear-loaded box, and the coupling set must be
// the retained modes below f_c.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

#include "../cavity/cavity_test_support.hpp"
#include "boxwright/cavity/cavity.hpp"
#include "boxwright/physics/constants.hpp"

using namespace bw;
using namespace bw::cavity;
using bw::cavity_test::makeCabinet;

namespace {

const double kOmegas[] = {kTwoPi * 40.0, kTwoPi * 100.0, kTwoPi * 500.0, kTwoPi * 1000.0, kTwoPi * 1500.0};

} // namespace

TEST_CASE("panel cavity: no mouth correction reproduces rearImpedance exactly", "[panel][cavity]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.15, 0.12}, {0.45, 0.33}});
    const CavityModel m(c, air, CavityOptions{});
    const int N = m.numDrivers();
    REQUIRE(N == 2);
    const std::vector<cplx> zeros(static_cast<std::size_t>(N) * N, cplx{});
    for (const double w : kOmegas) {
        std::vector<cplx> ref, empty, zero;
        m.rearImpedance(w, ref);
        m.rearImpedanceWithMouthCorrection(w, {}, empty);
        m.rearImpedanceWithMouthCorrection(w, zeros, zero);
        REQUIRE(ref.size() == empty.size());
        for (std::size_t k = 0; k < ref.size(); ++k) {
            CHECK(empty[k] == ref[k]);
            CHECK(zero[k] == ref[k]);
        }
    }
}

TEST_CASE("panel cavity: a mouth correction adds to a rear-loaded rear impedance", "[panel][cavity]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    const CavityModel m(c, air, CavityOptions{});
    REQUIRE(m.numDrivers() == 1);
    const double w = kTwoPi * 120.0;
    const cplx dz{0.25e3, 1.5e3};  // Pa·s/m³, an arbitrary but finite correction
    std::vector<cplx> ref, corrected;
    m.rearImpedance(w, ref);
    m.rearImpedanceWithMouthCorrection(w, {dz}, corrected);
    // Rear-loaded: the duct is the identity, so Z_rear = Z_mouth + ΔZ exactly (MODEL §9.2).
    CHECK(std::abs(corrected[0] - (ref[0] + dz)) <= 1e-9 * std::abs(ref[0]));
}

TEST_CASE("panel cavity: rear-loaded drivers are driven by the cone flow, U = -Q", "[panel][cavity]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.15, 0.12}, {0.45, 0.33}});
    const CavityModel m(c, air, CavityOptions{});
    const std::vector<cplx> Q{{1.0e-3, 2.0e-4}, {-3.0e-4, 5.0e-5}};
    for (const double w : kOmegas) {
        std::vector<cplx> U;
        m.mouthVolumeVelocities(w, {}, Q, U);
        REQUIRE(U.size() == 2);
        CHECK(U[0] == -Q[0]);
        CHECK(U[1] == -Q[1]);
    }
}

TEST_CASE("panel cavity: the coupling set is the retained modes up to f_c, n = 0 first", "[panel][cavity]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c = makeCabinet(0.6, 0.45, 0.3, BackType::Closed, {{0.222, 0.1845}});
    const CavityModel m(c, air, CavityOptions{});
    const double fc = constants::kPanelCouplingMaxHz;
    const CouplingData cd = m.couplingData(fc);
    REQUIRE(!cd.modes.empty());
    CHECK(cd.modes[0].nx == 0);
    CHECK(cd.modes[0].ny == 0);
    CHECK(cd.modes[0].nz == 0);
    CHECK(cd.numDrivers == 1);
    for (const CouplingMode& mode : cd.modes) {
        CHECK(mode.frequency <= fc);
        REQUIRE(mode.psiBar.size() == 1);
        CHECK(std::isfinite(mode.lambda));
        CHECK(mode.lambda > 0.0);
    }
    // n = 0 has unit mode mean, and the set agrees with the Green's function vector length.
    CHECK(cd.modes[0].psiBar[0] == 1.0);
    std::vector<cplx> G;
    m.modalGreen(kTwoPi * 300.0, fc, G);
    CHECK(G.size() == cd.modes.size());
    // Every retained mode above the first one lies below f_c and the list is in frequency order.
    for (std::size_t n = 2; n < cd.modes.size(); ++n) CHECK(cd.modes[n].frequency >= cd.modes[n - 1].frequency);
}
