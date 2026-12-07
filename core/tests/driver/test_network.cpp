// Electrical wiring network (MODEL §6.3): solveNetwork against textbook combinations, closed forms for the
// mutually coupled cases, and the KCL/KVL/source residuals of every returned solution.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "boxwright/driver/driver.hpp"
#include "boxwright/math/linalg.hpp"

using namespace bw;
using namespace bw::driver;
using Catch::Matchers::WithinAbs;

namespace {

using Matrix = std::vector<cplx>;                 // row-major N×N
using Strings = std::vector<std::vector<int>>;   // drivers in series within each string; strings in parallel

Matrix diagonal(int n, cplx z) {
    Matrix Z(static_cast<std::size_t>(n * n), cplx{});
    for (int i = 0; i < n; ++i) Z[static_cast<std::size_t>(i * n + i)] = z;
    return Z;
}

std::vector<cplx> matVec(const Matrix& Z, int n, const std::vector<cplx>& x) {
    std::vector<cplx> y(static_cast<std::size_t>(n), cplx{});
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) y[static_cast<std::size_t>(i)] += Z[static_cast<std::size_t>(i * n + j)] * x[static_cast<std::size_t>(j)];
    }
    return y;
}

Strings parallelStrings(int n) {
    Strings s;
    for (int i = 0; i < n; ++i) s.push_back({i});
    return s;
}

Strings seriesStrings(int n) {
    std::vector<int> all;
    for (int i = 0; i < n; ++i) all.push_back(i);
    return {all};
}

Strings pairedStrings(int n) {
    Strings s;
    for (int i = 0; i < n; i += 2) s.push_back({i, i + 1});
    return s;
}

// Two-port closed form: for M = [[a, b], [c, d]], 1ᵀ M⁻¹ 1 = (a + d − b − c)/(ad − bc).
cplx twoByTwoInverseSum(cplx a, cplx b, cplx c, cplx d) { return (a * d - b * c) / (a + d - b - c); }

// Parallel network of n drivers: Z_in = 1/(1ᵀ Z⁻¹ 1), from the KVL rows Z·I = V_t·1 and KCL 1ᵀI = I_src.
cplx parallelClosedForm(const Matrix& Z, int n) {
    Matrix A = Z;
    std::vector<cplx> y(static_cast<std::size_t>(n), cplx{1.0, 0.0});
    REQUIRE(bw::linalg::solve(A, n, y, 1));
    cplx sum{};
    for (const cplx& v : y) sum += v;
    return 1.0 / sum;
}

// Series network: all drivers carry I_src, so V_t = (Σ_ij Z_ij)·I_src.
cplx seriesClosedForm(const Matrix& Z) {
    cplx sum{};
    for (const cplx& v : Z) sum += v;
    return sum;
}

// Largest residual of the constraint system for a returned solution, with the topology given as strings:
//   KCL inside a string:  I_d = I_first;        KVL:  Σ_{d in string} V_d = V_t  (V = Z·I recomputed here);
//   KCL at the amp:       Σ_strings I_first = I_src;     source:  V_t + Z_s I_src = 1 V;
//   input impedance:      Z_in · I_src = V_t.
double constraintResidual(const Matrix& Z, int n, const Strings& strings, cplx Zs, const NetworkSolution& sol) {
    const std::vector<cplx>& I = sol.currents;
    const std::vector<cplx> V = matVec(Z, n, I);  // the constitutive law, applied independently of the solver
    double residual = 0.0;

    cplx Isrc{};
    for (const auto& s : strings) {
        for (int d : s) residual = std::max(residual, std::abs(I[static_cast<std::size_t>(d)] - I[static_cast<std::size_t>(s[0])]));
        Isrc += I[static_cast<std::size_t>(s[0])];
    }

    cplx Vt{};
    for (int d : strings[0]) Vt += V[static_cast<std::size_t>(d)];
    for (const auto& s : strings) {
        cplx Vs{};
        for (int d : s) Vs += V[static_cast<std::size_t>(d)];
        residual = std::max(residual, std::abs(Vs - Vt));
    }

    residual = std::max(residual, std::abs(Vt + Zs * Isrc - 1.0));
    residual = std::max(residual, std::abs(sol.inputImpedance * Isrc - Vt));
    return residual;
}

} // namespace

TEST_CASE("Network: textbook combinations of 8 ohm drivers", "[driver]") {
    // Parallel of two 8 Ω: 4 Ω. Series of two: 16 Ω. Parallel of four: 2 Ω. Series of four: 32 Ω.
    // Two series pairs in parallel (2+2): (8+8) ∥ (8+8) = 8 Ω.
    const cplx Zs{0.1, 0.02};
    struct Case {
        int n;
        WiringKind kind;
        double expectedOhms;
        Strings strings;
        int stringCount;
    };
    const std::vector<Case> cases = {
        {2, WiringKind::Parallel, 4.0, parallelStrings(2), 2},
        {2, WiringKind::Series, 16.0, seriesStrings(2), 1},
        {4, WiringKind::Parallel, 2.0, parallelStrings(4), 4},
        {4, WiringKind::Series, 32.0, seriesStrings(4), 1},
        {4, WiringKind::SeriesParallel, 8.0, pairedStrings(4), 2},
    };

    for (const Case& c : cases) {
        INFO("n = " << c.n << ", expected " << c.expectedOhms << " Ω");
        const Matrix Z = diagonal(c.n, cplx{8.0, 0.0});
        const NetworkSolution sol = solveNetwork(Z, c.n, c.kind, Zs);
        REQUIRE(sol.solved);
        REQUIRE(std::abs(sol.inputImpedance - c.expectedOhms) <= 1e-12 * c.expectedOhms);

        // The load the amp sees does not depend on the amp's own output impedance; only the current does.
        const NetworkSolution ideal = solveNetwork(Z, c.n, c.kind, cplx{0.0, 0.0});
        REQUIRE(std::abs(ideal.inputImpedance - sol.inputImpedance) <= 1e-12 * c.expectedOhms);

        // Source current from E = 1 V: I_src = 1/(Z_s + Z_in). Equal split across the c.stringCount strings,
        // and every driver in a series string carries the full string current.
        const cplx Isrc = 1.0 / (Zs + sol.inputImpedance);
        for (int k = 0; k < c.n; ++k) {
            REQUIRE(std::abs(sol.currents[static_cast<std::size_t>(k)] - Isrc / static_cast<double>(c.stringCount)) <= 1e-12);
        }
        CHECK(constraintResidual(Z, c.n, c.strings, Zs, sol) <= 1e-12);
    }
}

TEST_CASE("Network: mutual coupling, parallel pair (V = Zdrv*I and KCL/KVL to 1e-12)", "[driver]") {
    // Symmetric (reciprocal) mutual term between two drivers with different impedances.
    const Matrix Z = {cplx{8.0, 1.0}, cplx{2.0, 0.5}, cplx{2.0, 0.5}, cplx{6.0, -2.0}};
    const cplx Zs{0.1, 0.0};
    const NetworkSolution sol = solveNetwork(Z, 2, WiringKind::Parallel, Zs);
    REQUIRE(sol.solved);

    // Closed form: Z_in = 1/(1ᵀZ⁻¹1) = (ad − bc)/(a + d − b − c).
    const cplx expected = twoByTwoInverseSum(Z[0], Z[1], Z[2], Z[3]);
    REQUIRE(std::abs(sol.inputImpedance - expected) <= 1e-12 * std::abs(expected));

    // Drivers see the same voltage, and the mutual term makes the currents unequal.
    CHECK(std::abs(sol.currents[0] - sol.currents[1]) > 1e-3);
    CHECK(constraintResidual(Z, 2, parallelStrings(2), Zs, sol) <= 1e-12);
}

TEST_CASE("Network: mutual coupling, series of three (non-diagonal)", "[driver]") {
    const int n = 3;
    const Matrix Z = {
        cplx{8.0, 1.0}, cplx{2.0, 0.5}, cplx{1.0, -0.5},
        cplx{2.0, 0.5}, cplx{6.0, -2.0}, cplx{0.5, 0.25},
        cplx{1.0, -0.5}, cplx{0.5, 0.25}, cplx{7.0, 0.5},
    };
    const cplx Zs{0.2, -0.05};
    const NetworkSolution sol = solveNetwork(Z, n, WiringKind::Series, Zs);
    REQUIRE(sol.solved);
    // Series: V_t = Σ_ij Z_ij · I_src, so Z_in equals the sum of all entries of Zdrv.
    const cplx expected = seriesClosedForm(Z);
    REQUIRE(std::abs(sol.inputImpedance - expected) <= 1e-12 * std::abs(expected));
    CHECK(constraintResidual(Z, n, seriesStrings(n), Zs, sol) <= 1e-12);
}

TEST_CASE("Network: mutual coupling, series-parallel 2+2 (non-symmetric 4x4)", "[driver]") {
    // Non-symmetric on purpose: the solver assumes no reciprocity. Z[1][0] ≠ Z[0][1].
    const int n = 4;
    const Matrix Z = {
        cplx{8.0, 1.0},  cplx{2.0, 0.5},  cplx{0.3, -0.2}, cplx{0.1, 0.1},
        cplx{2.5, 0.5},  cplx{6.0, -2.0}, cplx{0.4, 0.1},  cplx{-0.2, 0.3},
        cplx{0.3, -0.2}, cplx{0.4, 0.1},  cplx{7.0, 0.5},  cplx{1.5, 0.2},
        cplx{0.1, 0.1},  cplx{-0.2, 0.3}, cplx{1.5, 0.2},  cplx{5.0, 1.0},
    };
    const cplx Zs{0.1, 0.02};
    const NetworkSolution sol = solveNetwork(Z, n, WiringKind::SeriesParallel, Zs);
    REQUIRE(sol.solved);

    // Closed form with string matrix M = BᵀZB, M_pq = Σ_{i∈string p} Σ_{j∈string q} Z_ij.
    const cplx m00 = Z[0] + Z[1] + Z[4] + Z[5];
    const cplx m01 = Z[2] + Z[3] + Z[6] + Z[7];
    const cplx m10 = Z[8] + Z[9] + Z[12] + Z[13];
    const cplx m11 = Z[10] + Z[11] + Z[14] + Z[15];
    const cplx expected = twoByTwoInverseSum(m00, m01, m10, m11);
    REQUIRE(std::abs(sol.inputImpedance - expected) <= 1e-12 * std::abs(expected));
    CHECK(constraintResidual(Z, n, pairedStrings(n), Zs, sol) <= 1e-12);
}

TEST_CASE("Network: mutual coupling, parallel of four", "[driver]") {
    const int n = 4;
    const Matrix Z = {
        cplx{8.0, 1.0},  cplx{2.0, 0.5},  cplx{0.3, -0.2}, cplx{0.1, 0.1},
        cplx{2.0, 0.5},  cplx{6.0, -2.0}, cplx{0.4, 0.1},  cplx{-0.2, 0.3},
        cplx{0.3, -0.2}, cplx{0.4, 0.1},  cplx{7.0, 0.5},  cplx{1.5, 0.2},
        cplx{0.1, 0.1},  cplx{-0.2, 0.3}, cplx{1.5, 0.2},  cplx{5.0, 1.0},
    };
    const cplx Zs{0.1, 0.0};
    const NetworkSolution sol = solveNetwork(Z, n, WiringKind::Parallel, Zs);
    REQUIRE(sol.solved);
    const cplx expected = parallelClosedForm(Z, n);
    REQUIRE(std::abs(sol.inputImpedance - expected) <= 1e-12 * std::abs(expected));
    CHECK(constraintResidual(Z, n, parallelStrings(n), Zs, sol) <= 1e-12);
}

TEST_CASE("Network: the impedance seen by the amp is independent of Zs", "[driver]") {
    const int n = 4;
    const Matrix Z = {
        cplx{8.0, 1.0},  cplx{2.0, 0.5},  cplx{0.3, -0.2}, cplx{0.1, 0.1},
        cplx{2.0, 0.5},  cplx{6.0, -2.0}, cplx{0.4, 0.1},  cplx{-0.2, 0.3},
        cplx{0.3, -0.2}, cplx{0.4, 0.1},  cplx{7.0, 0.5},  cplx{1.5, 0.2},
        cplx{0.1, 0.1},  cplx{-0.2, 0.3}, cplx{1.5, 0.2},  cplx{5.0, 1.0},
    };
    const NetworkSolution reference = solveNetwork(Z, n, WiringKind::Parallel, cplx{0.0, 0.0});
    for (const cplx Zs : {cplx{0.5, 0.2}, cplx{2.0, 0.0}, cplx{0.05, -0.3}}) {
        const NetworkSolution sol = solveNetwork(Z, n, WiringKind::Parallel, Zs);
        REQUIRE(sol.solved);
        REQUIRE(std::abs(sol.inputImpedance - reference.inputImpedance) <= 1e-12 * std::abs(reference.inputImpedance));
        // The currents do scale with Zs: I_src = 1/(Zs + Z_in).
        const cplx Isrc = [&] { cplx s{}; for (const cplx& I : sol.currents) s += I; return s; }();
        REQUIRE(std::abs(Isrc - 1.0 / (Zs + sol.inputImpedance)) <= 1e-12 * std::abs(Isrc));
    }
}

TEST_CASE("Network: a singular system is reported through solved, not thrown", "[driver]") {
    // Zero-impedance drivers with a zero-impedance amp form a short that cannot carry E = 1 V.
    const Matrix Z = diagonal(2, cplx{0.0, 0.0});
    const NetworkSolution sol = solveNetwork(Z, 2, WiringKind::Parallel, cplx{0.0, 0.0});
    CHECK_FALSE(sol.solved);
    CHECK(std::isnan(sol.inputImpedance.real()));
    CHECK(std::isnan(sol.currents[0].real()));
}

TEST_CASE("Network: malformed arguments throw std::invalid_argument", "[driver]") {
    const Matrix Z4 = diagonal(4, cplx{8.0, 0.0});
    const Matrix Z2 = diagonal(2, cplx{8.0, 0.0});
    const cplx Zs{0.1, 0.0};
    REQUIRE_THROWS_AS(solveNetwork(Z2, 0, WiringKind::Parallel, Zs), std::invalid_argument);
    REQUIRE_THROWS_AS(solveNetwork(Z2, 3, WiringKind::Parallel, Zs), std::invalid_argument);     // not 3×3
    REQUIRE_THROWS_AS(solveNetwork(Z2, 2, WiringKind::Auto, Zs), std::invalid_argument);        // must be resolved
    REQUIRE_THROWS_AS(solveNetwork(Z2, 2, WiringKind::SeriesParallel, Zs), std::invalid_argument);  // N < 4
    const Matrix Z3 = diagonal(3, cplx{8.0, 0.0});
    REQUIRE_THROWS_AS(solveNetwork(Z3, 3, WiringKind::SeriesParallel, Zs), std::invalid_argument);  // odd N
    // Valid calls for comparison: one driver accepts Auto, and N = 4 accepts SeriesParallel.
    REQUIRE_NOTHROW(solveNetwork(diagonal(1, cplx{8.0, 0.0}), 1, WiringKind::Auto, Zs));
    REQUIRE_NOTHROW(solveNetwork(Z4, 4, WiringKind::SeriesParallel, Zs));
}
