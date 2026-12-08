// Open and half-open backs with the causal port construction (MODEL §5.4, §5.5, §8.5, §16 test 6). Tagged
// [cavity][openback]; the printed numbers are the measured values.
//   test 6      IR pre-onset energy and tail residual at 44.1/48/88.2/96 kHz for both back types (§16 test 6).
//   passivity   Re Z_ii >= 0, a PSD Hermitian part and Z_ij = Z_ji for the rear impedance, four drivers, 1 Hz - 24 kHz.
//   determinism a fresh and a warm CavityModel give bit-identical rear impedance and patch velocities.
//   switch      the rear load below f_switch/2 agrees with a 10 kHz-switch reference within 0.1 dB (tolerance chosen here, as §16 test 8).
//   dipole      below f_open the patch volume velocities sum to the driver rear volume velocity; the residual must scale
//               as f² (§5.5 volume balance). The slope over one octave is asserted in [1.8, 2.2] (chosen here); levels are printed.
//   continuity  largest 1/24-octave step of |v| inside f_switch/sqrt(2) ... f_switch*sqrt(2) must be at most 1 dB (§5.4).
//               Tagged [!shouldfail]: it is not met (MODEL §16). A 10 kHz-switch reference is printed for comparison.
//   causality   driver velocity has no pre-onset energy above -80 dB at nfft 65536. The inverse line 1/(S²Z11+1) is
//               tagged [!shouldfail]: its [16,64) window is not met (MODEL §16 row 17).
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/engine.hpp"
#include "boxwright/math/fft.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "cavity_test_support.hpp"

using namespace bw;
using bw::cavity_test::makeCabinet;

namespace {

const char* backName(BackType back) { return back == BackType::Open ? "Open" : "HalfOpen"; }

// Default 1x12 (one driver), rear-loaded. Half-open: a 0.30 x 0.20 m opening centred on the back panel.
CabinetConfig oneDriver(BackType back) {
    CabinetConfig c = presets::defaultConfig();
    c.mounting.mounting = Mounting::RearLoaded;
    c.cabinet.backType = back;
    if (back == BackType::HalfOpen) {
        c.cabinet.openingWidth = 0.30;
        c.cabinet.openingHeight = 0.20;
        c.cabinet.openingCenterY = 0.5 * c.cabinet.height;
    }
    return c;
}

// Four drivers at the quadrant centres of a 0.76 x 0.76 x 0.36 m internal box (the 4x12 stand-in of test_causal_continuum).
CabinetConfig fourDriver(BackType back) {
    CabinetConfig c = makeCabinet(0.76, 0.76, 0.36, back, {{0.2, 0.56}, {0.56, 0.56}, {0.2, 0.2}, {0.56, 0.2}});
    c.mounting.mounting = Mounting::RearLoaded;
    if (back == BackType::HalfOpen) {
        c.cabinet.openingWidth = 0.30;
        c.cabinet.openingHeight = 0.20;
        c.cabinet.openingCenterY = 0.5 * c.cabinet.height;
    }
    return c;
}

// Bitwise comparison: "bit-identical" is the requirement (MODEL §16 test 6), so -0.0 and 0.0 count as different.
bool sameBits(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(cplx)) == 0);
}

bool sameFloats(const std::vector<float>& a, const std::vector<float>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0);
}

// Smallest eigenvalue of a real symmetric n x n matrix (row-major) by cyclic Jacobi rotations.
double minEigenvalue(std::vector<double> A, std::size_t n) {
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += A[p * n + q] * A[p * n + q];
        if (off < 1e-30) break;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double apq = A[p * n + q];
                if (std::abs(apq) < 1e-300) continue;
                const double theta = (A[q * n + q] - A[p * n + p]) / (2.0 * apq);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < n; ++k) {  // A <- A J
                    const double akp = A[k * n + p], akq = A[k * n + q];
                    A[k * n + p] = c * akp - s * akq;
                    A[k * n + q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {  // A <- J^T A
                    const double apk = A[p * n + k], aqk = A[q * n + k];
                    A[p * n + k] = c * apk - s * aqk;
                    A[q * n + k] = s * apk + c * aqk;
                }
            }
        }
    }
    double lo = A[0];
    for (std::size_t i = 0; i < n; ++i) lo = std::min(lo, A[i * n + i]);
    return lo;
}

// Smallest eigenvalue of the Hermitian part (Z + Z^H)/2 of an n x n complex matrix, via the real embedding
// [[R, -I], [I, R]] of H = R + jI, whose eigenvalues are those of H, each doubled.
double minHermitianEigenvalue(const std::vector<cplx>& Z, std::size_t n) {
    const std::size_t m = 2 * n;
    std::vector<double> E(m * m, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const cplx h = 0.5 * (Z[i * n + j] + std::conj(Z[j * n + i]));
            E[i * m + j] = h.real();
            E[i * m + (j + n)] = -h.imag();
            E[(i + n) * m + j] = h.imag();
            E[(i + n) * m + (j + n)] = h.real();
        }
    }
    return minEigenvalue(E, m);
}

// Driver-0 velocity (rigid mode, driver 0's diagonal rear impedance only), as in test_causal_continuum.
cplx driverVelocity(const cavity::CavityModel& cav, const CabinetConfig& c, const driver::DerivedTS& ts, double w,
                    std::vector<cplx>& Z) {
    const SpeakerPreset& sp = c.speaker;
    cav.rearImpedance(w, Z);
    const cplx zr = sp.Sd * sp.Sd * Z[0];
    const cplx ze = driver::voiceCoilImpedance(sp, w);
    const cplx zm = driver::rigidModeImpedance(sp, ts, w);
    return sp.Bl / (ze * (zm + zr) + sp.Bl * sp.Bl);
}

// Pre-onset energy (dB re the total energy) in n in [-b, -a) of the irfft of H after the 8-16 kHz cosine taper and zero
// above 16 kHz, exactly as test_causal_continuum. The taper is that test's metric; the engine's A(f) is a different one.
double preOnsetDb(std::vector<cplx> H, int nfft, int a, int b) {
    H[0] = cplx{H[0].real(), 0.0};
    for (std::size_t k = 0; k < H.size(); ++k) {
        const double f = static_cast<double>(k) * 48000.0 / nfft;
        if (f > 16000.0) {
            H[k] = 0.0;
        } else if (f > 8000.0) {
            H[k] *= 0.5 * (1.0 + std::cos(kPi * (f - 8000.0) / 8000.0));
        }
    }
    std::vector<double> h;
    fft::irfft(H, nfft, h);
    double total = 0.0;
    for (const double v : h) total += v * v;
    double e2 = 0.0;
    for (int n = -b; n < -a; ++n) {
        const double v = h[static_cast<std::size_t>((n + nfft) % nfft)];
        e2 += v * v;
    }
    return 10.0 * std::log10(e2 / total + 1e-300);
}

// Driver-0 velocity and 1/(S^2 Z11 + 1) on the nfft 65536 grid at 48 kHz, one driver.
struct OpenSpectra {
    std::vector<cplx> vel, inv;
};

OpenSpectra openSpectra(BackType back) {
    constexpr int nfft = 65536;
    const Air air = makeAir(20.0);
    const CabinetConfig c = oneDriver(back);
    const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
    const driver::DerivedTS ts = driver::deriveTS(c.speaker, air);
    const FrequencyGrid grid{48000.0, nfft};
    const std::size_t K = grid.numBins();
    OpenSpectra out{std::vector<cplx>(K), std::vector<cplx>(K)};
    std::vector<cplx> Z;
    for (std::size_t k = 1; k < K; ++k) {
        out.vel[k] = driverVelocity(cav, c, ts, grid.omega(k), Z);  // Z now holds rearImpedance at this bin
        out.inv[k] = 1.0 / (c.speaker.Sd * c.speaker.Sd * Z[0] + 1.0);
    }
    return out;
}

// Computed once per process and back type; the two causality test cases read the same spectra.
const OpenSpectra& cachedOpenSpectra(BackType back) {
    static const OpenSpectra open = openSpectra(BackType::Open);
    static const OpenSpectra half = openSpectra(BackType::HalfOpen);
    return back == BackType::Open ? open : half;
}

// Largest 1/24-octave change (dB) of the 5-point-smoothed driver |v| inside the crossover band [fs/sqrt2, fs*sqrt2] and in
// the octaves beside it. The caller passes the band, so a reference model is measured over the same frequencies.
void bandSteps(const cavity::CavityModel& cav, const CabinetConfig& c, const driver::DerivedTS& ts, double fs,
               double& inside, double& beside) {
    const int perOct = 96, nOct = 10, half = 2;  // 1/96-octave grid, 5-point box (as test_causal_continuum)
    const int N = perOct * nOct;
    std::vector<double> mag(static_cast<std::size_t>(N + 1)), L(static_cast<std::size_t>(N + 1), 0.0);
    std::vector<cplx> Z;
    for (int i = 0; i <= N; ++i) {
        const double f = 20.0 * std::exp2(static_cast<double>(i) / perOct);
        mag[static_cast<std::size_t>(i)] = std::abs(driverVelocity(cav, c, ts, kTwoPi * f, Z));
    }
    for (int i = half; i + half <= N; ++i) {
        double sum = 0.0;
        for (int j = i - half; j <= i + half; ++j) sum += mag[static_cast<std::size_t>(j)];
        L[static_cast<std::size_t>(i)] = 20.0 * std::log10(sum / (2 * half + 1));
    }
    const double r2 = std::sqrt(2.0);
    inside = 0.0;
    beside = 0.0;
    for (int i = half; i + 4 <= N - half; ++i) {  // a change over 4 grid steps is a 1/24-octave change
        const double fc = 20.0 * std::exp2((i + 2.0) / perOct);
        const double J = std::abs(L[static_cast<std::size_t>(i + 4)] - L[static_cast<std::size_t>(i)]);
        if (fc >= fs / r2 && fc <= fs * r2) {
            inside = std::max(inside, J);
        } else if ((fc >= fs / (2.0 * r2) && fc < fs / r2) || (fc > fs * r2 && fc <= 2.0 * r2 * fs)) {
            beside = std::max(beside, J);
        }
    }
}

} // namespace

TEST_CASE("open back test 6: IR pre-onset energy below -60 dB, tail residual below -80 dB, bit-identical runs; "
          "Open and HalfOpen at 44.1/48/88.2/96 kHz",
          "[cavity][openback][validation][test6]") {
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        CabinetConfig c = oneDriver(back);
        c.output.trimBulkDelay = false;  // the pre-onset criterion needs the full propagation delay (MODEL §16)
        c.mic.reference = MicReference::BafflePlane;
        c.mic.distance = 1.0;            // as test 6: t0 ≈ 2.9 ms, so the pre-onset window is non-empty at every rate
        for (const double fs : {44100.0, 48000.0, 88200.0, 96000.0}) {
            RenderSpec spec;
            spec.sampleRate = fs;
            spec.irLength = 4096;
            IrEngine e1, e2;
            const IrResult a = e1.generate(c, spec);
            const IrResult b = e2.generate(c, spec);
            const IrResult a2 = e1.generate(c, spec);  // cached path
            const double t0 = a.diag.bulkDelaySeconds;
            const auto nPre = static_cast<std::size_t>(std::max(0.0, std::floor(t0 * fs - 32.0)));
            double ePre = 0.0, eTot = 0.0;
            for (std::size_t n = 0; n < a.ir.size(); ++n) {
                const double v = static_cast<double>(a.ir[n]) * a.ir[n];
                eTot += v;
                if (n < nPre) ePre += v;
            }
            const double preDb = 10.0 * std::log10(std::max(ePre, 1e-300) / eTot);
            std::printf("    %-8s fs %.0f: pre-onset %.1f dB re total (%zu samples), tail residual %.1f dB, nfft %d, "
                        "generate %.1f ms\n",
                        backName(back), fs, preDb, nPre, a.diag.tailResidualDb, a.diag.nfftUsed, a.diag.generateMs);
            CHECK(nPre > 0);
            CHECK(preDb < -60.0);
            CHECK(a.diag.tailResidualDb < -80.0);
            CHECK(sameFloats(a.ir, b.ir));
            CHECK(sameFloats(a.ir, a2.ir));
            CHECK(a.configHash == b.configHash);
        }
    }
}

TEST_CASE("open back passivity: Re Z_ii >= 0, PSD Hermitian part and Z_ij = Z_ji on 1 Hz - 24 kHz, four drivers",
          "[cavity][openback][passivity]") {
    const Air air = makeAir(20.0);
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const CabinetConfig c = fourDriver(back);
        const std::size_t n = c.cabinet.drivers.size();
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        double worstDiag = 1e300, worstEig = 1e300, worstRecip = 0.0, fEig = 0.0;
        std::vector<cplx> Z;
        const int steps = 1000;
        for (int i = 0; i <= steps; ++i) {
            const double f = std::pow(24000.0, static_cast<double>(i) / steps);  // 1 Hz ... 24 kHz, log spaced
            cav.rearImpedance(kTwoPi * f, Z);
            double trace = 0.0, minDiag = 0.0, zmax = 0.0, asym = 0.0;
            for (std::size_t d = 0; d < n; ++d) {
                trace += Z[d * n + d].real();
                minDiag = std::min(minDiag, Z[d * n + d].real());
                for (std::size_t e = 0; e < n; ++e) {
                    zmax = std::max(zmax, std::abs(Z[d * n + e]));
                    asym = std::max(asym, std::abs(Z[d * n + e] - Z[e * n + d]));
                }
            }
            const double scale = std::max(trace, 1e-300);
            worstDiag = std::min(worstDiag, minDiag / scale);
            const double eig = minHermitianEigenvalue(Z, n) / scale;
            if (eig < worstEig) {
                worstEig = eig;
                fEig = f;
            }
            worstRecip = std::max(worstRecip, asym / std::max(zmax, 1e-300));
        }
        std::printf("    %-8s worst min Re Z_ii / trace %.3e; worst PSD margin %.3e at %.1f Hz; "
                    "worst |Z_ij - Z_ji| / max|Z| %.3e\n",
                    backName(back), worstDiag, worstEig, fEig, worstRecip);
        CHECK(worstDiag >= -1e-9);
        CHECK(worstEig >= -1e-9);
        CHECK(worstRecip <= 1e-9);
    }
}

TEST_CASE("open back determinism: a fresh and a warm CavityModel give bit-identical rear impedance and patch velocities",
          "[cavity][openback][determinism]") {
    const Air air = makeAir(20.0);
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const CabinetConfig c = fourDriver(back);
        const std::size_t n = c.cabinet.drivers.size();
        const cavity::CavityModel warm(c, air, cavity::CavityOptions{});
        const cavity::CavityModel fresh(c, air, cavity::CavityOptions{});
        const std::vector<cplx> U(n, cplx{1.0, 0.0});
        const int steps = 200;
        std::vector<std::vector<cplx>> Zfirst(steps), Ufirst(steps);
        std::vector<cplx> Z, Up;
        for (int i = 0; i < steps; ++i) {
            const double w = kTwoPi * std::pow(24000.0, static_cast<double>(i) / (steps - 1));
            warm.rearImpedance(w, Z);
            Zfirst[static_cast<std::size_t>(i)] = Z;
            warm.openingVelocities(w, U, Up);
            Ufirst[static_cast<std::size_t>(i)] = Up;
        }
        bool identical = true;
        for (int i = 0; i < steps; ++i) {
            const double w = kTwoPi * std::pow(24000.0, static_cast<double>(i) / (steps - 1));
            fresh.rearImpedance(w, Z);
            identical = identical && sameBits(Z, Zfirst[static_cast<std::size_t>(i)]);
            warm.rearImpedance(w, Z);  // second pass on the same object
            identical = identical && sameBits(Z, Zfirst[static_cast<std::size_t>(i)]);
            fresh.openingVelocities(w, U, Up);
            identical = identical && sameBits(Up, Ufirst[static_cast<std::size_t>(i)]);
        }
        std::printf("    %-8s fresh and warm models bit-identical over %d frequencies: %s\n", backName(back), steps,
                    identical ? "yes" : "no");
        CHECK(identical);
    }
}

TEST_CASE("open back switch independence: rear load below f_switch/2 within 0.1 dB of a 10 kHz-switch reference",
          "[cavity][openback][lowfreq]") {
    const Air air = makeAir(20.0);
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const CabinetConfig c = oneDriver(back);
        const cavity::CavityModel cur(c, air, cavity::CavityOptions{});
        // Reference: switch far above f_switch/2, so the rear load below it is the modal model with unit weights.
        cavity::CavityOptions ref;
        ref.switchHz = 10000.0;
        ref.maxModes = 100000;
        const cavity::CavityModel modal(c, air, ref);
        const double fHalf = cur.switchFrequency() / 2.0;
        std::vector<cplx> Zc, Zr;
        double worstDb = 0.0, worstRel = 0.0, worstF = 0.0;
        const int steps = 120;
        for (int i = 0; i <= steps; ++i) {
            const double f = 20.0 * std::pow(fHalf / 20.0, static_cast<double>(i) / steps);
            cur.rearImpedance(kTwoPi * f, Zc);
            modal.rearImpedance(kTwoPi * f, Zr);
            const double db = std::abs(20.0 * std::log10(std::abs(Zc[0]) / std::abs(Zr[0])));
            const double rel = std::abs(Zc[0] - Zr[0]) / std::abs(Zr[0]);
            if (db > worstDb) {
                worstDb = db;
                worstF = f;
            }
            worstRel = std::max(worstRel, rel);
        }
        std::printf("    %-8s f_switch/2 = %.1f Hz: worst | |Z| dB | %.3f dB at %.1f Hz; worst |dZ|/|Z| %.3f %%\n",
                    backName(back), fHalf, worstDb, worstF, 100.0 * worstRel);
        CHECK(worstDb <= 0.1);
    }
}

TEST_CASE("open back dipole: below f_open the patch flows sum to the driver rear volume velocity, residual O(f^2)",
          "[cavity][openback][dipole]") {
    // Volume balance (MODEL §5.5): U_drv − Σ U_patch = jωC·p̄, the compression of the cavity. Below f_open the openings are
    // the only sink, so p̄ is set by the patch inertance M_eff and the residual is ε ≈ −ω²·C·M_eff: second order in ω.
    // The criterion is that scaling. MODEL §16 has no absolute dipole row, so the levels are printed and not asserted.
    const Air air = makeAir(20.0);
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const CabinetConfig c = oneDriver(back);
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        const std::vector<cplx> U(1, cplx{1.0, 0.0});
        std::vector<cplx> Up;
        double devLo = 0.0, devHi = 0.0;
        for (const double f : {20.0, 30.0, 40.0}) {
            cav.openingVelocities(kTwoPi * f, U, Up);
            cplx sumOut{0.0, 0.0};
            for (const cplx& u : Up) sumOut += u;
            const double dev = std::abs(sumOut - U[0]) / std::abs(U[0]);
            std::printf("    %-8s %4.0f Hz: |sum of patch flows - U| / |U| = %.4f %%\n", backName(back), f, 100.0 * dev);
            if (f == 20.0) devLo = dev;
            if (f == 40.0) devHi = dev;
        }
        // Log-slope over one octave, 20 → 40 Hz: 2 for the ω² law; a first-order leak would give 1.
        const double slope = std::log(devHi / devLo) / std::log(2.0);
        std::printf("    %-8s log-slope 20 -> 40 Hz = %.3f (expect 2)\n", backName(back), slope);
        CHECK(slope >= 1.8);
        CHECK(slope <= 2.2);
    }
}

TEST_CASE("open back continuity: no extra 1/24-octave step of |v| inside f_switch/sqrt(2) ... f_switch*sqrt(2) beyond the neighbouring octaves plus 1 dB",
          "[cavity][openback][continuity]") {
    // The convention of test_causal_continuum (closed box): the largest step in the band may exceed the largest step in the
    // octaves beside it by at most 1 dB. The literal wording of MODEL §5.4 is the next case.
    const Air air = makeAir(20.0);
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const CabinetConfig c = oneDriver(back);
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        const driver::DerivedTS ts = driver::deriveTS(c.speaker, air);
        const double fs = cav.switchFrequency();
        double inside = 0.0, beside = 0.0;
        bandSteps(cav, c, ts, fs, inside, beside);
        std::printf("    %-8s f_switch %8.1f Hz: largest 1/24-oct step inside %.3f dB, neighbouring octaves %.3f dB\n",
                    backName(back), fs, inside, beside);
        CHECK(inside <= beside + 1.0);
    }
}

TEST_CASE("open back continuity: largest 1/24-octave step of |v| inside f_switch/sqrt(2) ... f_switch*sqrt(2) is at most 1 dB (MODEL 5.4 wording)",
          "[cavity][openback][continuity][!shouldfail]") {
    // MODEL §5.4: "the driver velocity response has no step > 1 dB across the crossover". Not met for either back type, and
    // not met by the closed box of test_causal_continuum either (its inside-band step is printed there). The 10 kHz-switch
    // reference is the modal model with no crossover in the band: its own step in the band is printed for comparison, so the
    // step can be compared with the natural modal structure of the response.
    cavity::CavityOptions ref;
    ref.switchHz = 10000.0;
    ref.maxModes = 100000;
    const Air air = makeAir(20.0);
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const CabinetConfig c = oneDriver(back);
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        const cavity::CavityModel modal(c, air, ref);
        const driver::DerivedTS ts = driver::deriveTS(c.speaker, air);
        const double fs = cav.switchFrequency();
        double inside = 0.0, beside = 0.0, refInside = 0.0, refBeside = 0.0;
        bandSteps(cav, c, ts, fs, inside, beside);
        bandSteps(modal, c, ts, fs, refInside, refBeside);
        std::printf("    %-8s f_switch %8.1f Hz: largest 1/24-oct step inside %.3f dB; 10 kHz-switch reference inside %.3f dB\n",
                    backName(back), fs, inside, refInside);
        CHECK(inside <= 1.0);
    }
}

TEST_CASE("open back causality: driver velocity has no pre-onset energy above -80 dB (nfft 65536), Open and HalfOpen",
          "[cavity][openback][causal]") {
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const OpenSpectra& sp = cachedOpenSpectra(back);
        const double e1 = preOnsetDb(sp.vel, 65536, 16, 64);
        const double e2 = preOnsetDb(sp.vel, 65536, 64, 256);
        std::printf("    %-8s v: [16,64) %7.1f dB  [64,256) %7.1f dB\n", backName(back), e1, e2);
        CHECK(std::max(e1, e2) <= -80.0);
    }
}

// The inverse line 1/(S^2 Z11 + 1) is the closed-box case of test_causal_continuum, extended to the open backs. Only the
// [16,64) window is asserted: at nfft 65536 the [64,256) window of an open back carries circular-wrap energy from the
// lightly damped cavity pole. Measured with the same chain at nfft 65536 and 262144, that window falls by about 12 dB per
// 4x longer period, while [16,64) does not move. It is printed, not asserted.
TEST_CASE("open back causality: 1/(S^2 Z11 + 1) has no pre-onset energy above -80 dB in [16,64) (nfft 65536)",
          "[cavity][openback][causal][!shouldfail]") {
    for (const BackType back : {BackType::Open, BackType::HalfOpen}) {
        const OpenSpectra& sp = cachedOpenSpectra(back);
        const double e1 = preOnsetDb(sp.inv, 65536, 16, 64);
        const double e2 = preOnsetDb(sp.inv, 65536, 64, 256);
        std::printf("    %-8s 1/(S^2 Z11 + 1): [16,64) %7.1f dB  [64,256) %7.1f dB (period-aliased, not asserted)\n",
                    backName(back), e1, e2);
        CHECK(e1 <= -80.0);
    }
}
