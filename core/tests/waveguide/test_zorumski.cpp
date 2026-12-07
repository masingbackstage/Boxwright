// Zorumski modal radiation impedance (MODEL §4.2): reduction to the baffled piston and reciprocity.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/waveguide/waveguide.hpp"

using namespace bw;

TEST_CASE("Zorumski N=1 equals the baffled piston impedance", "[waveguide][zorumski]") {
    const Air air = makeAir(20.0);
    const double a = 1.0;  // normalisation ρc/(πa²) is then ρc/π: compare Ẑ = Z·πa²/(ρc)
    for (double ka : {0.1, 1.0, 3.0, 10.0, 30.0}) {
        std::vector<cplx> Z;
        waveguide::zorumskiImpedance(ka, 1, Z);
        REQUIRE(Z.size() == 1);
        const cplx ref = radiation::baffledPistonImpedance(ka / a, a, air) * (kPi * a * a / air.rhoC());
        INFO("ka = " << ka << "  Zorumski = " << Z[0] << "  piston = " << ref);
        REQUIRE(std::abs(Z[0] - ref) <= 1e-4 * std::abs(ref));
    }
}

TEST_CASE("Zorumski matrix is symmetric", "[waveguide][zorumski]") {
    for (double ka : {0.3, 2.0, 15.0}) {
        std::vector<cplx> Z;
        waveguide::zorumskiImpedance(ka, 6, Z);
        for (int m = 0; m < 6; ++m)
            for (int n = 0; n < 6; ++n) REQUIRE(Z[m * 6 + n] == Z[n * 6 + m]);
    }
}
