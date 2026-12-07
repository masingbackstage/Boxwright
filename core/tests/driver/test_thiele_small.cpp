// Driver T/S derivation (MODEL §2.1), voice-coil, source and rigid-piston impedances (MODEL §2.2, §2.3, §3.4).
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <string>

#include "boxwright/driver/driver.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "driver_test_presets.hpp"

using namespace bw;
using namespace bw::driver;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

bool hasWarningMentioning(const DerivedTS& ts, const std::string& text) {
    for (const std::string& w : ts.warnings) {
        if (w.find(text) != std::string::npos) return true;
    }
    return false;
}

} // namespace

TEST_CASE("deriveTS: a fixed parameter set matches the hand calculation", "[driver]") {
    // Hand calculation (MODEL §2.1), default SpeakerPreset, air at 20 °C and 101325 Pa:
    //   ρ = P/(R_air·T) = 1.20409 kg/m³,  c = 331.3·sqrt(1 + 20/273.15) = 343.215 m/s,  ρc² = 1.41837e5 Pa
    //   ω_s = 1/sqrt(0.0235·1.684e-4) = 502.684 rad/s,  f_s = 80.005 Hz
    //   Q_ms = 502.684·0.0235/2.0 = 5.9065
    //   Q_es = 502.684·0.0235·6.2/12² = 0.50862
    //   Q_ts = 5.9065·0.50862/(5.9065 + 0.50862) = 0.46829
    //   V_as = 1.41837e5·0.0531²·1.684e-4 = 0.067347 m³ = 67.35 L
    //   a = sqrt(0.0531/π) = 0.130009 m;  M_air,free = 1.20409·π·a²·0.6133·a = 5.098 g per side
    //   M_md = 23.5 g − 2·5.098 g = 13.304 g
    const Air air = makeAir(20.0);
    SpeakerPreset sp;  // hand-calculation parameter set (the original default)
    sp.Bl = 12.0;
    sp.Mms = 0.0235;
    sp.Cms = 1.684e-4;
    const DerivedTS ts = deriveTS(sp, air);

    // Acceptance tolerances from the task.
    REQUIRE_THAT(ts.fs, WithinRel(80.0, 0.005));
    REQUIRE_THAT(ts.Qts, WithinRel(0.465, 0.01));
    REQUIRE_THAT(ts.Vas, WithinRel(0.067, 0.01));

    // Against the hand values above (relative 1e-4 is well inside the hand-calculation rounding).
    REQUIRE_THAT(ts.omegaS, WithinRel(502.684, 1e-5));
    REQUIRE_THAT(ts.fs, WithinRel(80.0046, 1e-5));
    REQUIRE_THAT(ts.Qms, WithinRel(5.90654, 1e-5));
    REQUIRE_THAT(ts.Qes, WithinRel(0.508618, 1e-5));
    REQUIRE_THAT(ts.Qts, WithinRel(0.468293, 1e-5));
    REQUIRE_THAT(ts.Vas, WithinRel(0.0673472, 1e-5));
    REQUIRE_THAT(ts.pistonRadius, WithinRel(0.130009, 1e-5));
    REQUIRE_THAT(ts.airLoadFreePerSide, WithinRel(5.09797e-3, 1e-5));
    REQUIRE_THAT(ts.Mmd, WithinRel(1.33041e-2, 1e-5));

    // The default preset carries no datasheet values and a plausible Mmd/Mms (0.566): no warnings.
    CHECK(ts.warnings.empty());
}

TEST_CASE("deriveTS: datasheet values are compared at 5 % and never override the primary set", "[driver]") {
    const Air air = makeAir(20.0);
    SpeakerPreset sp;  // hand-calculation parameter set of the test above
    sp.Bl = 12.0;
    sp.Mms = 0.0235;
    sp.Cms = 1.684e-4;
    sp.datasheetFs = 85.0;      // derived 80.005 Hz → −5.9 %: warning
    sp.datasheetQms = 6.5;      // derived 5.9065 → −9.1 %: warning
    sp.datasheetQes = 0.51;     // derived 0.50862 → −0.3 %: no warning
    sp.datasheetVas = 0.0675;   // derived 0.067347 → −0.2 %: no warning
    const DerivedTS ts = deriveTS(sp, air);

    CHECK(hasWarningMentioning(ts, "fs"));
    CHECK(hasWarningMentioning(ts, "Qms"));
    CHECK_FALSE(hasWarningMentioning(ts, "Qes"));
    CHECK_FALSE(hasWarningMentioning(ts, "Vas"));
    // The primary set wins: fs is still derived from Mms and Cms.
    REQUIRE_THAT(ts.fs, WithinRel(80.0046, 1e-5));
}

TEST_CASE("deriveTS: suspicious diaphragm mass is flagged (light-cone fixture, Mmd/Mms = 0.46)", "[driver]") {
    const Air air = makeAir(20.0);
    const DerivedTS ts = deriveTS(bwtest::driver::alnicoPreset(), air);
    // Mmd = 0.019 − 2·0.01020 = 0.00881 kg, i.e. 46 % of Mms: MODEL §2.1 plausibility check fires.
    CHECK(hasWarningMentioning(ts, "Mmd"));
    CHECK(ts.Mmd > 0.0);
}

TEST_CASE("deriveTS: non-positive primary values warn and leave dependents at zero", "[driver]") {
    const Air air = makeAir(20.0);
    SpeakerPreset sp;
    sp.Rms = 0.0;
    const DerivedTS ts = deriveTS(sp, air);

    CHECK(hasWarningMentioning(ts, "Rms"));
    CHECK_THAT(ts.Qms, WithinAbs(0.0, 0.0));  // needs R_ms
    CHECK_THAT(ts.Qts, WithinAbs(0.0, 0.0));  // needs Q_ms
    CHECK(std::isfinite(ts.Qes));         // independent of R_ms
    REQUIRE(std::isfinite(ts.fs));
    REQUIRE(std::isfinite(ts.Vas));
    REQUIRE(std::isfinite(ts.Mmd));
}

TEST_CASE("voiceCoilImpedance: DC limit, LR-2 structure and the L2 = 0 degenerate case", "[driver]") {
    SpeakerPreset sp;  // LR-2 defaults: Re 6.2 Ω, Le 0.25 mH, R2 12 Ω, L2 1.2 mH

    // At ω = 0 both models return R_e exactly (no reactance).
    const cplx dc = voiceCoilImpedance(sp, 0.0);
    CHECK_THAT(dc.real(), WithinAbs(sp.Re, 0.0));
    CHECK_THAT(dc.imag(), WithinAbs(0.0, 0.0));

    // Reference values at 1 kHz from an independent Python evaluation of Re + jωLe + jωL2R2/(R2 + jωL2).
    const cplx z1k = voiceCoilImpedance(sp, kTwoPi * 1000.0);
    REQUIRE_THAT(z1k.real(), WithinRel(9.596518, 1e-6));
    REQUIRE_THAT(z1k.imag(), WithinRel(6.976523, 1e-6));
    REQUIRE_THAT(std::abs(z1k), WithinRel(11.864444, 1e-6));

    // As ω → ∞ the L2 branch tends to R2, so Re(Z_e) → R_e + R_2 while Im(Z_e) keeps growing with ωL_e.
    const cplx zHi = voiceCoilImpedance(sp, 1.0e9);
    REQUIRE_THAT(zHi.real(), WithinRel(sp.Re + sp.R2, 1e-6));

    // L2 = 0 removes the shunt branch: Z_e = Re + jωLe exactly.
    SpeakerPreset noL2 = sp;
    noL2.L2 = 0.0;
    const double omega = kTwoPi * 1000.0;
    const cplx zNoL2 = voiceCoilImpedance(noL2, omega);
    REQUIRE_THAT(zNoL2.real(), WithinAbs(sp.Re, 1e-15));
    REQUIRE_THAT(zNoL2.imag(), WithinAbs(omega * sp.Le, 1e-15));

    // A shunt branch with R2 = 0 is a short (zero contribution), not a 0/0.
    SpeakerPreset shorted = sp;
    shorted.R2 = 0.0;
    const cplx zShort = voiceCoilImpedance(shorted, omega);
    REQUIRE_THAT(zShort.real(), WithinAbs(sp.Re, 1e-15));
    REQUIRE_THAT(zShort.imag(), WithinAbs(omega * sp.Le, 1e-15));
}

TEST_CASE("LR-2 voice-coil impedance rises monotonically from 1 kHz to 20 kHz", "[driver]") {
    // With x = ωL2/R2: |Z_e|² = (Re + R2·x²/(1+x²))² + (ωLe + R2·x/(1+x²))². The real part only grows, and the
    // imaginary part's slope Le + L2(1−x²)/(1+x²)² stays positive over 1–20 kHz for these defaults.
    const SpeakerPreset sp;
    double previous = 0.0;
    for (int i = 0; i <= 400; ++i) {
        const double f = 1000.0 * std::pow(20.0, static_cast<double>(i) / 400.0);
        const double magnitude = std::abs(voiceCoilImpedance(sp, kTwoPi * f));
        if (i > 0) {
            INFO("f = " << f << " Hz, |Ze| = " << magnitude << " Ω, previous = " << previous << " Ω");
            REQUIRE(magnitude > previous);
        }
        previous = magnitude;
    }
}

TEST_CASE("voiceCoilImpedance: Wright model", "[driver]") {
    SpeakerPreset sp;
    sp.voiceCoilModel = VoiceCoilModel::Wright;
    sp.Kr = 1.5;
    sp.Xr = 0.5;
    sp.Ki = 2.0;
    sp.Xi = 0.3;
    // At ω = 1000 rad/s: 1000^0.5 = 31.6228, 1000^0.3 = 10^0.9 = 7.94328.
    const cplx z = voiceCoilImpedance(sp, 1000.0);
    REQUIRE_THAT(z.real(), WithinRel(sp.Re + 1.5 * 31.62278, 1e-6));
    REQUIRE_THAT(z.imag(), WithinRel(2.0 * 7.943282, 1e-6));
    // ω = 0 returns Re regardless of the exponents.
    REQUIRE_THAT(voiceCoilImpedance(sp, 0.0).real(), WithinAbs(sp.Re, 1e-15));
}

TEST_CASE("sourceImpedance: Rs + jωLs", "[driver]") {
    AmpConfig amp;
    amp.outputResistance = 0.1;
    amp.outputInductance = 2.0e-6;
    const cplx z = sourceImpedance(amp, 1.0e4);
    REQUIRE_THAT(z.real(), WithinAbs(0.1, 1e-15));
    REQUIRE_THAT(z.imag(), WithinRel(0.02, 1e-12));
    // Default amp: purely resistive, so the DC value is Rs.
    const cplx zDc = sourceImpedance(AmpConfig{}, 0.0);
    REQUIRE_THAT(zDc.real(), WithinAbs(0.1, 1e-15));
    REQUIRE_THAT(zDc.imag(), WithinAbs(0.0, 1e-15));
}

TEST_CASE("rigidModeImpedance: n = 0 mechanical impedance and the ω = 0 sentinel", "[driver]") {
    const Air air = makeAir(20.0);
    const SpeakerPreset sp;
    const DerivedTS ts = deriveTS(sp, air);

    // At ω = ω_s the diaphragm-only reactance is ω_s(M_md − M_ms) = −2·ω_s·M_air,free because 1/(ω_s C_ms) = ω_s M_ms.
    const cplx z0 = rigidModeImpedance(sp, ts, ts.omegaS);
    REQUIRE_THAT(z0.real(), WithinRel(sp.Rms, 1e-12));
    REQUIRE_THAT(z0.imag(), WithinRel(-2.0 * ts.omegaS * ts.airLoadFreePerSide, 1e-9));

    // ω = 0: finite sentinel 1e30 (documented in driver.hpp).
    const cplx zStatic = rigidModeImpedance(sp, ts, 0.0);
    REQUIRE(std::isfinite(zStatic.real()));
    REQUIRE_THAT(zStatic.real(), WithinAbs(1.0e30, 0.0));
    REQUIRE_THAT(zStatic.imag(), WithinAbs(0.0, 0.0));
}

TEST_CASE("rigidInputImpedance: DC limit, free-air mass bookkeeping and resonance value", "[driver]") {
    const Air air = makeAir(20.0);
    SpeakerPreset sp;
    sp.Le = 0.0;   // remove inductance so the resonance value is exact
    sp.L2 = 0.0;
    const DerivedTS ts = deriveTS(sp, air);

    // DC: the mechanical branch is open (1/(jωC) → sentinel), so Z_in = R_e.
    const cplx zDc = rigidInputImpedance(sp, ts, 0.0, cplx{0.0, 0.0});
    REQUIRE_THAT(zDc.real(), WithinAbs(sp.Re, 1e-20));

    // Free-air load Z_a = jω·2·M_air,free/S_d² makes Z_0 + S_d²·Z_a = jωM_ms + R_ms + 1/(jωC_ms) (the datasheet
    // mechanical impedance). At ω_s it is purely R_ms, so Z_in = R_e + (Bl)²/R_ms = R_e(1 + Q_ms/Q_es).
    const cplx zFree = rigidInputImpedance(sp, ts, ts.omegaS, cplx{0.0, ts.omegaS * 2.0 * ts.airLoadFreePerSide / (sp.Sd * sp.Sd)});
    REQUIRE_THAT(zFree.real(), WithinRel(sp.Re + sp.Bl * sp.Bl / sp.Rms, 1e-9));
    REQUIRE_THAT(zFree.imag(), WithinAbs(0.0, 1e-9));

    // And the same identity away from resonance: the denominator equals the datasheet T/S mechanical impedance.
    const double omega = kTwoPi * 60.0;
    const cplx zaFree{0.0, omega * 2.0 * ts.airLoadFreePerSide / (sp.Sd * sp.Sd)};
    const cplx mechanicalDatasheet{sp.Rms, omega * sp.Mms - 1.0 / (omega * sp.Cms)};
    const cplx denominator = rigidModeImpedance(sp, ts, omega) + sp.Sd * sp.Sd * zaFree;
    REQUIRE_THAT(denominator.real(), WithinRel(mechanicalDatasheet.real(), 1e-12));
    REQUIRE_THAT(denominator.imag(), WithinRel(mechanicalDatasheet.imag(), 1e-12));
}
