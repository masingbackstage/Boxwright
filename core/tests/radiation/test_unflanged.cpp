// Unflanged piston impedance (Silva et al. 2009 fits; MODEL §5.4 radiation load family): low-ka end correction,
// low-ka resistance, high-ka plane-wave match, passivity and continuity of the blend.
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstddef>

#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace {

// Normalised impedance Z·πa²/(ρc) = Z_r.
bw::cplx normalised(const bw::cplx& Z, double a, const bw::Air& air) {
    return Z * (bw::kPi * a * a / air.rhoC());
}

} // namespace

TEST_CASE("Unflanged end correction tends to 0.6133 a at low ka", "[radiation][unflanged]") {
    const bw::Air air = bw::makeAir(20.0);
    const double a = 0.02;
    for (double ka : {0.005, 0.01, 0.02}) {
        const double k = ka / a;
        const bw::cplx Zr = normalised(bw::radiation::unflangedPistonImpedance(k, a, air), a, air);
        // δ = Im Z_r / k, so δ/a = Im Z_r / (ka).
        const double deltaOverA = Zr.imag() / ka;
        INFO("ka = " << ka << ", delta/a = " << deltaOverA);
        CHECK(std::abs(deltaOverA / 0.6133 - 1.0) < 0.005);
    }
}

TEST_CASE("Unflanged low-ka resistance is (ka)^2/4 of the plane-wave value, half the baffled piston",
          "[radiation][unflanged]") {
    const bw::Air air = bw::makeAir(20.0);
    const double a = 0.02;
    const double ka = 0.05;
    const double k = ka / a;
    const bw::cplx Zr = normalised(bw::radiation::unflangedPistonImpedance(k, a, air), a, air);
    const double expected = ka * ka / 4.0;
    CHECK(std::abs(Zr.real() / expected - 1.0) < 0.02);

    const bw::cplx Zb = bw::radiation::baffledPistonImpedance(k, a, air);
    const double baffledNormalised = Zb.real() * bw::kPi * a * a / air.rhoC();  // (ka)²/2 at low ka
    CHECK(std::abs(Zr.real() / baffledNormalised - 0.5) < 0.02);
}

TEST_CASE("Unflanged impedance is the plane-wave match above ka = 3.83", "[radiation][unflanged]") {
    const bw::Air air = bw::makeAir(20.0);
    const double a = 0.05;
    for (double ka : {3.9, 5.0, 10.0}) {
        const bw::cplx Zr = normalised(bw::radiation::unflangedPistonImpedance(ka / a, a, air), a, air);
        CHECK(std::abs(Zr.real() - 1.0) < 1e-12);
        CHECK(std::abs(Zr.imag()) < 1e-12);
    }
}

TEST_CASE("Unflanged impedance is passive and continuous across the blend", "[radiation][unflanged]") {
    const bw::Air air = bw::makeAir(20.0);
    const double a = 0.03;
    for (double ka = 0.001; ka < 10.0; ka *= 1.05) {
        const bw::cplx Zr = normalised(bw::radiation::unflangedPistonImpedance(ka / a, a, air), a, air);
        INFO("ka = " << ka);
        CHECK(Zr.real() >= 0.0);
        if (ka <= 3.83) CHECK(Zr.imag() >= 0.0);  // mass-like reactance over the fitted range
    }
    // Continuity at both ends of the blend window (ka = 3 and ka = 3.83), relative to |Z|.
    for (double kaJoin : {3.0, 3.83}) {
        const bw::cplx below = normalised(bw::radiation::unflangedPistonImpedance((kaJoin - 1e-4) / a, a, air), a, air);
        const bw::cplx above = normalised(bw::radiation::unflangedPistonImpedance((kaJoin + 1e-4) / a, a, air), a, air);
        INFO("join at ka = " << kaJoin);
        CHECK(std::abs(above - below) < 1e-3 * std::abs(above));
    }
}
