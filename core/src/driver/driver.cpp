// Driver lumped electro-mechanical part (MODEL.md §2, §3.4 with n = 0) and the electrical wiring
// network (MODEL.md §6.3). Everything here is per-frequency arithmetic on small dense systems; no
// threading, no fast-math, and no exceptions in the numeric path (argument checks run once per call).
#include "boxwright/driver/driver.hpp"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "boxwright/math/linalg.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/constants.hpp"

namespace bw::driver {

namespace {

// Datasheet consistency band. MODEL §2.1: derived values that differ from a datasheet by more than
// 5 % raise a warning; the primary set still wins.
constexpr double kDatasheetTolerance = 0.05;

// Plausibility band for the diaphragm-only mass. MODEL §2.1 gives M_md = M_ms − 2·M_air,free. When the
// free-air air load removes at least half of the free-air moving mass, the preset's Mms and Sd are very
// likely inconsistent (or the cone is implausibly light), so the derivation is flagged.
constexpr double kSuspiciousDiaphragmFraction = 0.5;

// Value of the rigid-mode impedance at ω = 0 (sentinel, see rigidModeImpedance). The compliance term
// 1/(jωC_ms) diverges there; 1e30 is far above any physical mechanical impedance in the model and
// finite, so 0·∞ never appears in downstream arithmetic.
constexpr double kStaticRigidImpedance = 1.0e30;

std::string formatNumber(double v) {
    std::ostringstream os;
    os << std::setprecision(6) << v;
    return os.str();
}

// Records a warning and returns false unless `value` is strictly positive (NaN fails too).
bool requirePositive(std::vector<std::string>& warnings, const char* name, double value) {
    if (value > 0.0) return true;
    warnings.push_back(std::string(name) + " = " + formatNumber(value) +
                       " must be > 0; values that depend on it are left at 0");
    return false;
}

// Records a warning unless `value` is non-negative. Zero is physical for L_e, L_2 and R_2 (no inductor,
// no shunt branch), so only negative values are flagged here.
void requireNonNegative(std::vector<std::string>& warnings, const char* name, double value) {
    if (value >= 0.0) return;
    warnings.push_back(std::string(name) + " = " + formatNumber(value) + " must be >= 0");
}

bool isFiniteComplex(cplx z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

} // namespace

// MODEL §2.1. Every derived quantity uses only the primary set; datasheet values are compared, never used.
DerivedTS deriveTS(const SpeakerPreset& sp, const Air& air) {
    DerivedTS t;
    std::vector<std::string>& w = t.warnings;

    const bool okRe = requirePositive(w, "Re", sp.Re);
    const bool okBl = requirePositive(w, "Bl", sp.Bl);
    const bool okMms = requirePositive(w, "Mms", sp.Mms);
    const bool okCms = requirePositive(w, "Cms", sp.Cms);
    const bool okRms = requirePositive(w, "Rms", sp.Rms);
    const bool okSd = requirePositive(w, "Sd", sp.Sd);
    requireNonNegative(w, "Le", sp.Le);
    requireNonNegative(w, "R2", sp.R2);
    requireNonNegative(w, "L2", sp.L2);

    // ω_s = 1/sqrt(M_ms C_ms), f_s = ω_s/2π.
    if (okMms && okCms) {
        t.omegaS = 1.0 / std::sqrt(sp.Mms * sp.Cms);
        t.fs = t.omegaS / kTwoPi;
    }
    // Q_ms = ω_s M_ms / R_ms.   Q_es = ω_s M_ms R_e / (Bl)².   Q_ts = Q_ms Q_es / (Q_ms + Q_es).
    if (t.omegaS > 0.0 && okRms) t.Qms = t.omegaS * sp.Mms / sp.Rms;
    if (t.omegaS > 0.0 && okRe && okBl) t.Qes = t.omegaS * sp.Mms * sp.Re / (sp.Bl * sp.Bl);
    if (t.Qms > 0.0 && t.Qes > 0.0) t.Qts = t.Qms * t.Qes / (t.Qms + t.Qes);

    // Piston radius a = sqrt(S_d/π). Free-air air load per side: M_air,free = ρ π a² δ, with the unflanged
    // end correction δ = kFreeAirLoadEndCorrection · a (MODEL §2.1; a calibration knob for phase 5).
    // Mmd = M_ms − 2 M_air,free strips the air mass both sides carry in a free-air measurement.
    if (okSd) {
        t.pistonRadius = std::sqrt(sp.Sd / kPi);
        const double endCorrection = constants::kFreeAirLoadEndCorrection * t.pistonRadius;
        t.airLoadFreePerSide = air.rho * kPi * t.pistonRadius * t.pistonRadius * endCorrection;
        if (okMms) t.Mmd = sp.Mms - 2.0 * t.airLoadFreePerSide;
    }
    // V_as = ρ c² S_d² C_ms: the compliance of the suspension expressed as the air volume with the same
    // stiffness (adiabatic bulk modulus ρc²; MODEL §2.1).
    if (okSd && okCms) t.Vas = air.rhoC2() * sp.Sd * sp.Sd * sp.Cms;

    if (okMms && okSd && t.Mmd <= kSuspiciousDiaphragmFraction * sp.Mms) {
        w.push_back("Mmd = " + formatNumber(t.Mmd) + " kg is <= 50 % of Mms = " + formatNumber(sp.Mms) +
                    " kg: the free-air air load (" + formatNumber(2.0 * t.airLoadFreePerSide) +
                    " kg, both sides) dominates the moving mass; check Mms against Sd (MODEL §2.1)");
    }

    // Datasheet consistency: warn only, and only when both the datasheet value and the derived value exist.
    auto checkDatasheet = [&w](const std::optional<double>& datasheet, const char* name, double derived) {
        if (!datasheet) return;
        if (!(*datasheet > 0.0)) {
            w.push_back(std::string("datasheet ") + name + " = " + formatNumber(*datasheet) +
                        " must be > 0 and was ignored");
            return;
        }
        if (!(derived > 0.0)) return;  // derived value unavailable; a primary-set warning already says why
        const double relative = derived / *datasheet - 1.0;
        if (std::abs(relative) > kDatasheetTolerance) {
            w.push_back(std::string("derived ") + name + " = " + formatNumber(derived) + " differs from datasheet " +
                        formatNumber(*datasheet) + " by " + formatNumber(100.0 * relative) +
                        " % (> 5 %); the primary set is used");
        }
    };
    checkDatasheet(sp.datasheetFs, "fs", t.fs);
    checkDatasheet(sp.datasheetQes, "Qes", t.Qes);
    checkDatasheet(sp.datasheetQms, "Qms", t.Qms);
    checkDatasheet(sp.datasheetVas, "Vas", t.Vas);

    return t;
}

// MODEL §2.2. Real-valued DC limit at ω = 0: no reactance, so Z_e(0) = R_e for both models.
cplx voiceCoilImpedance(const SpeakerPreset& sp, double omega) {
    if (omega == 0.0) return {sp.Re, 0.0};

    if (sp.voiceCoilModel == VoiceCoilModel::Wright) {
        // Wright (1990): Z_e = R_e + K_r ω^{X_r} + j K_i ω^{X_i}. Empirical eddy-current fit.
        return {sp.Re + sp.Kr * std::pow(omega, sp.Xr), sp.Ki * std::pow(omega, sp.Xi)};
    }

    // LR-2: Z_e = R_e + jωL_e + jωL_2 R_2 / (R_2 + jωL_2). The second branch is the semi-inductance
    // (shunt eddy-current path). With L_2 = 0 it is absent, which is also the only case where R_2 may be 0
    // without a 0/0 in the expression.
    const cplx jw{0.0, omega};
    cplx z{sp.Re, 0.0};
    z += jw * sp.Le;
    if (sp.L2 != 0.0) {
        const cplx jwL2 = jw * sp.L2;
        z += jwL2 * sp.R2 / (sp.R2 + jwL2);
    }
    return z;
}

// MODEL §2.3: Z_s = R_s + jωL_s. The optional inductance is zero by default.
cplx sourceImpedance(const AmpConfig& amp, double omega) {
    return {amp.outputResistance, omega * amp.outputInductance};
}

// MODEL §3.4, n = 0: Z_0 = jωM_md + R_ms + 1/(jωC_ms) = R_ms + j(ωM_md − 1/(ωC_ms)).
// Uses the diaphragm-only mass M_md; the air loads enter through the acoustic load in rigidInputImpedance.
cplx rigidModeImpedance(const SpeakerPreset& sp, const DerivedTS& ts, double omega) {
    if (omega == 0.0) return {kStaticRigidImpedance, 0.0};
    return {sp.Rms, omega * ts.Mmd - 1.0 / (omega * sp.Cms)};
}

// Rigid-piston electrical input impedance (see header): Z_e + (Bl)²/(Z_0 + S_d² Z_a,tot).
// With the free-air load Z_a,tot = jω·2·M_air,free/S_d², the mechanical denominator becomes
// jωM_ms + R_ms + 1/(jωC_ms): the datasheet T/S mechanical impedance, air mass included.
cplx rigidInputImpedance(const SpeakerPreset& sp, const DerivedTS& ts, double omega, cplx acousticLoad) {
    const cplx mechanical = rigidModeImpedance(sp, ts, omega) + (sp.Sd * sp.Sd) * acousticLoad;
    return voiceCoilImpedance(sp, omega) + (sp.Bl * sp.Bl) / mechanical;
}

// MODEL §6.3. Modified nodal (branch) analysis of the wiring network, written as a constraint system
// that is solved once per frequency with bw::linalg::solve.
//
// Topology as KCL/KVL. Each wiring is a set of "strings": drivers in series inside a string, strings in
// parallel across the amp terminals. For driver currents I_j, amp terminal voltage V_t and the current
// leaving the amp I_src, the constraints are
//   (a) KCL inside a string:   I_d = I_first(string)                         one row per extra driver
//   (b) KVL around a string:   Σ_{d in string} V_d = V_t,  V_d = Σ_j Zdrv[d][j]·I_j   one row per string
//   (c) KCL at the amp:        Σ_strings I_first(string) = I_src             one row
//   (d) source loop:           V_t + Z_s·I_src = E = 1 V                     one row
// Driver voltages are eliminated with V = Zdrv·I, so the full mutual matrix appears in every row of (b).
// Rows: (N − #strings) + #strings + 2 = N + 2 equations in N + 2 unknowns [I_0..I_{N−1}, V_t, I_src].
//   Parallel:       N strings of 1 driver.       Series: 1 string of N drivers.
//   SeriesParallel: N/2 strings of 2 drivers.
// Example: Zdrv = diag(8 Ω), N = 2 gives Z_in = 4 Ω for Parallel and 16 Ω for Series (test_network.cpp).
NetworkSolution solveNetwork(const std::vector<cplx>& Zdrv, int n, WiringKind kind, cplx Zs) {
    if (n < 1) throw std::invalid_argument("solveNetwork: n must be >= 1");
    const std::size_t N = static_cast<std::size_t>(n);
    if (Zdrv.size() != N * N) throw std::invalid_argument("solveNetwork: Zdrv must be n x n");
    if (kind == WiringKind::Auto) {
        if (n != 1) {
            throw std::invalid_argument(
                "solveNetwork: WiringKind::Auto must be resolved from the layout before the solve (MODEL §6.3)");
        }
        kind = WiringKind::Parallel;  // one driver has one topology
    }
    if (kind == WiringKind::SeriesParallel && (n < 4 || n % 2 != 0)) {
        throw std::invalid_argument("solveNetwork: SeriesParallel needs an even number of drivers >= 4 (MODEL §6.3)");
    }

    std::vector<std::vector<int>> strings;
    if (kind == WiringKind::Parallel) {
        for (int i = 0; i < n; ++i) strings.push_back({i});
    } else if (kind == WiringKind::Series) {
        std::vector<int> all;
        for (int i = 0; i < n; ++i) all.push_back(i);
        strings.push_back(std::move(all));
    } else {  // SeriesParallel: pairs {0,1}, {2,3}, …
        for (int i = 0; i < n; i += 2) strings.push_back({i, i + 1});
    }

    const int m = n + 2;
    const int colVt = n;      // amp terminal voltage V_t
    const int colIsrc = n + 1;  // current leaving the amp
    const std::size_t M = static_cast<std::size_t>(m);
    std::vector<cplx> A(M * M, cplx{});
    std::vector<cplx> x(M, cplx{});  // right-hand side on entry, solution on exit
    auto at = [&A, M](int r, int c) -> cplx& { return A[static_cast<std::size_t>(r) * M + static_cast<std::size_t>(c)]; };

    int row = 0;
    // (a) KCL inside each string: every driver carries the string's current.
    for (const auto& s : strings) {
        for (std::size_t k = 1; k < s.size(); ++k, ++row) {
            at(row, s[k]) += 1.0;
            at(row, s[0]) -= 1.0;
        }
    }
    // (b) KVL around each string, V = Zdrv·I substituted: Σ_d Σ_j Zdrv[d][j] I_j − V_t = 0.
    for (const auto& s : strings) {
        for (int d : s) {
            for (int j = 0; j < n; ++j) at(row, j) += Zdrv[static_cast<std::size_t>(d) * N + static_cast<std::size_t>(j)];
        }
        at(row, colVt) -= 1.0;
        ++row;
    }
    // (c) KCL at the amp terminals: the string currents sum to the source current.
    for (const auto& s : strings) at(row, s[0]) += 1.0;
    at(row, colIsrc) -= 1.0;
    ++row;
    // (d) Source loop with E = 1 V: V_t + Z_s I_src = E.
    at(row, colVt) += 1.0;
    at(row, colIsrc) += Zs;
    x[static_cast<std::size_t>(row)] = 1.0;
    ++row;

    NetworkSolution out;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (!linalg::solve(A, m, x, 1)) {
        out.currents.assign(N, cplx{nan, nan});
        out.inputImpedance = cplx{nan, nan};
        return out;  // solved = false
    }

    const cplx Isrc = x[static_cast<std::size_t>(colIsrc)];
    out.currents.assign(N, cplx{});
    for (std::size_t i = 0; i < N; ++i) out.currents[i] = x[i];
    // Impedance the amp sees, (1 − Z_s I_src)/I_src = V_t/I_src. Excludes Z_s by construction.
    out.inputImpedance = (1.0 - Zs * Isrc) / Isrc;
    out.solved = isFiniteComplex(out.inputImpedance);
    for (const cplx& I : out.currents) out.solved = out.solved && isFiniteComplex(I);
    if (!out.solved) {
        out.currents.assign(N, cplx{nan, nan});
        out.inputImpedance = cplx{nan, nan};
    }
    return out;
}

} // namespace bw::driver
