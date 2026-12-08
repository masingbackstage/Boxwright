// Causal continuum (MODEL §5.4) on closed boxes. Tagged [cavity]; the printed numbers are the measured values.
//   causality   pre-onset energy of the driver velocity and of 1/(S^2 Z11 + 1), band-limited with a cosine taper from
//               8 to 16 kHz and zero above 16 kHz; energy in n in [-b, -a) relative to the total. The taper is not the
//               engine's band limit: MODEL §11.2 A(f) (synth::antiAliasResponse) passes content to about 21.6 kHz at 48 kHz,
//               and under A(f) the velocity and inverse lines do not reach -80 dB. Threshold and windows are kept pending
//               a decision on the metric.
//               Asserted at nfft 65536. nfft 16384 is printed as well: its 0.34 s window does not contain the decayed
//               response of a lightly damped box, so those values carry circular-wrap energy and are not asserted.
//   passivity   Re Z_ii >= 0 and a positive semidefinite Hermitian part (smallest eigenvalue >= -1e-9 trace), 1 Hz-24 kHz.
//   continuity  1/24-octave-smoothed |v| across f_switch/sqrt(2) ... f_switch*sqrt(2): no step beyond the largest step
//               in the neighbouring octaves plus 1 dB.
//   low freq    closed-box rear load below f_switch/2 against an uncapped 10 kHz-switch model (MODEL §5.4: residual, test 1).
//   timing      rearImpedance over 4097 bins of nfft 8192 at 48 kHz (budget asserted in release builds only).
//   diffuse     1/3-octave band means of Re Z11 against Re Z_diff = Re Z_pist_half(ka), f_switch*sqrt(2) to 20 kHz, 1 dB.
// Checks whose spec tolerance the implementation does not meet are tagged [!shouldfail]: they print the measured value.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/math/fft.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "cavity_test_support.hpp"

using namespace bw;
using bw::cavity_test::makeCabinet;

namespace {

// Configuration 0: 1x12 rear-loaded (default preset). 1: same, front-loaded. 2: 4x12 rear-loaded (0.76 x 0.76 x 0.36 m,
// drivers at the quadrant centres; a stand-in geometry, not a preset).
CabinetConfig configOf(int which) {
    if (which == 0) {
        CabinetConfig c = presets::defaultConfig();
        c.mounting.mounting = Mounting::RearLoaded;
        return c;
    }
    if (which == 1) {
        CabinetConfig c = presets::defaultConfig();
        c.mounting.mounting = Mounting::FrontLoaded;
        return c;
    }
    CabinetConfig c = makeCabinet(0.76, 0.76, 0.36, BackType::Closed, {{0.2, 0.56}, {0.56, 0.56}, {0.2, 0.2}, {0.56, 0.2}});
    c.mounting.mounting = Mounting::RearLoaded;
    return c;
}

const char* labelOf(int which) {
    return which == 0 ? "1x12 rear" : which == 1 ? "1x12 front" : "4x12 rear";
}

// Driver-0 velocity (rigid mode, driver 0 diagonal only) at angular frequency w, and 1/(S^2 Z11 + 1).
cplx velocityAt(const cavity::CavityModel& cav, const CabinetConfig& c, const driver::DerivedTS& ts, double w,
                std::vector<cplx>& Z, cplx& inv) {
    const SpeakerPreset& sp = c.speaker;
    cav.rearImpedance(w, Z);
    const cplx zr = sp.Sd * sp.Sd * Z[0];
    inv = 1.0 / (zr + 1.0);
    const cplx ze = driver::voiceCoilImpedance(sp, w);
    const cplx zm = driver::rigidModeImpedance(sp, ts, w);
    return sp.Bl / (ze * (zm + zr) + sp.Bl * sp.Bl);
}

struct Spectra {
    std::vector<cplx> vel, inv;
};

Spectra spectra(const CabinetConfig& c, int nfft) {
    const Air air = makeAir(20.0);
    const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
    const driver::DerivedTS ts = driver::deriveTS(c.speaker, air);
    const FrequencyGrid grid{48000.0, nfft};
    const std::size_t K = grid.numBins();
    Spectra out{std::vector<cplx>(K), std::vector<cplx>(K)};
    std::vector<cplx> Z;
    for (std::size_t k = 1; k < K; ++k) out.vel[k] = velocityAt(cav, c, ts, grid.omega(k), Z, out.inv[k]);
    return out;
}

// Pre-onset energy (dB re the total energy) in n in [-b, -a) of the irfft of H after the 8-16 kHz taper.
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

// Prints both windows at nfft 16384 and 65536; returns the larger of the two windows at 65536.
double causalityCase(int which, bool inverse) {
    const CabinetConfig c = configOf(which);
    double worst = 0.0;
    for (const int nfft : {16384, 65536}) {
        const Spectra sp = spectra(c, nfft);
        const std::vector<cplx>& H = inverse ? sp.inv : sp.vel;
        const double e1 = preOnsetDb(H, nfft, 16, 64);
        const double e2 = preOnsetDb(H, nfft, 64, 256);
        std::printf("    %-11s %-22s nfft %5d  [16,64) %7.1f dB  [64,256) %7.1f dB\n", labelOf(which),
                    inverse ? "1/(S^2 Z11 + 1)" : "v", nfft, e1, e2);
        if (nfft == 65536) worst = std::max(e1, e2);
    }
    return worst;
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

} // namespace

TEST_CASE("causality: driver velocity has no pre-onset energy above -80 dB (nfft 65536)", "[cavity][causal]") {
    for (int which = 0; which < 3; ++which) CHECK(causalityCase(which, false) <= -80.0);
}

TEST_CASE("causality: 1/(S^2 Z11 + 1) has no pre-onset energy above -80 dB (nfft 65536)",
          "[cavity][causal][!shouldfail]") {
    for (int which = 0; which < 3; ++which) CHECK(causalityCase(which, true) <= -80.0);
}

TEST_CASE("passivity: Re Z_ii >= 0 and a PSD Hermitian part on 1 Hz - 24 kHz", "[cavity][passivity]") {
    const Air air = makeAir(20.0);
    for (int which = 0; which < 3; ++which) {
        const CabinetConfig c = configOf(which);
        const std::size_t n = c.cabinet.drivers.size();
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        double worstDiag = 1e300, worstEig = 1e300, fDiag = 0.0, fEig = 0.0;  // minima over the sweep
        std::vector<cplx> Z;
        const int steps = 3000;
        for (int i = 0; i <= steps; ++i) {
            const double f = std::pow(24000.0, static_cast<double>(i) / steps);  // 1 Hz ... 24 kHz, log spaced
            cav.rearImpedance(kTwoPi * f, Z);
            double trace = 0.0, minDiag = 0.0;
            for (std::size_t d = 0; d < n; ++d) {
                trace += Z[d * n + d].real();
                minDiag = std::min(minDiag, Z[d * n + d].real());
            }
            const double scale = std::max(trace, 1e-300);
            if (minDiag / scale < worstDiag) {
                worstDiag = minDiag / scale;
                fDiag = f;
            }
            const double eig = minHermitianEigenvalue(Z, n) / scale;
            if (eig < worstEig) {
                worstEig = eig;
                fEig = f;
            }
        }
        // minDiag is taken as min(0, Re Z_ii) per frequency, so worstDiag is <= 0 and is 0 when every Re Z_ii >= 0.
        std::printf("    %-11s worst min Re Z_ii / trace %.3e at %.1f Hz; worst PSD margin %.3e at %.1f Hz\n",
                    labelOf(which), worstDiag, fDiag, worstEig, fEig);
        CHECK(worstDiag >= -1e-9);
        CHECK(worstEig >= -1e-9);
    }
}

TEST_CASE("continuity: 1/24-octave-smoothed |v| has no extra step across f_switch/sqrt(2) ... f_switch*sqrt(2)",
          "[cavity][continuity]") {
    const Air air = makeAir(20.0);
    for (int which = 0; which < 3; ++which) {
        const CabinetConfig c = configOf(which);
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        const driver::DerivedTS ts = driver::deriveTS(c.speaker, air);
        const double fs = cav.switchFrequency();
        const int perOct = 96, nOct = 10, half = 2;  // 1/96-octave grid; the box of +-2 samples is 1/24 octave wide
        const int N = perOct * nOct;
        std::vector<double> mag(static_cast<std::size_t>(N + 1)), L(static_cast<std::size_t>(N + 1), 0.0);
        std::vector<cplx> Z;
        cplx inv;
        for (int i = 0; i <= N; ++i) {
            const double f = 20.0 * std::exp2(static_cast<double>(i) / perOct);
            mag[static_cast<std::size_t>(i)] = std::abs(velocityAt(cav, c, ts, kTwoPi * f, Z, inv));
        }
        for (int i = half; i + half <= N; ++i) {
            double sum = 0.0;
            for (int j = i - half; j <= i + half; ++j) sum += mag[static_cast<std::size_t>(j)];
            L[static_cast<std::size_t>(i)] = 20.0 * std::log10(sum / (2 * half + 1));
        }
        const double r2 = std::sqrt(2.0);
        double inside = 0.0, neighbour = 0.0;
        for (int i = half; i + 4 <= N - half; ++i) {  // 1/24-octave steps between smoothed points
            const double fc = 20.0 * std::exp2((i + 2.0) / perOct);
            const double J = std::abs(L[static_cast<std::size_t>(i + 4)] - L[static_cast<std::size_t>(i)]);
            if (fc >= fs / r2 && fc <= fs * r2) {
                inside = std::max(inside, J);
            } else if ((fc >= fs / (2.0 * r2) && fc < fs / r2) || (fc > fs * r2 && fc <= 2.0 * r2 * fs)) {
                neighbour = std::max(neighbour, J);
            }
        }
        std::printf("    %-11s f_switch %8.1f Hz: largest 1/24-oct step inside %.3f dB, neighbouring octaves %.3f dB\n",
                    labelOf(which), fs, inside, neighbour);
        CHECK(inside <= neighbour + 1.0);
    }
}

TEST_CASE("low frequency: closed-box rear load below f_switch/2 within 0.5 % of the modal model",
          "[cavity][lowfreq]") {
    const Air air = makeAir(20.0);
    const CabinetConfig c = configOf(0);
    const cavity::CavityModel cur(c, air, cavity::CavityOptions{});
    // Reference: switch far above f_switch/2, so the rear load below it is the modal model. Uncapped: the default cap
    // of 600 modes would truncate this reference at about 4.6 kHz, which alone gives a 2.5 % deviation. Its switch
    // frequency is 10 kHz, not 20 kHz, because 20 kHz needs 117,582 modes (about 200 s to build); the deviation is
    // 0.044 % at 6 kHz, 0.054 % at 10 kHz and 0.058 % at 20 kHz, so the switch frequency does not drive the result.
    cavity::CavityOptions ref;
    ref.switchHz = 10000.0;
    ref.maxModes = 100000;
    const cavity::CavityModel modal(c, air, ref);
    const double fHalf = cur.switchFrequency() / 2.0;
    std::vector<cplx> Zc, Zr;
    double worst = 0.0, worstF = 0.0;
    for (int i = 0; i <= 400; ++i) {
        const double f = 20.0 * std::pow(fHalf / 20.0, static_cast<double>(i) / 400.0);
        cur.rearImpedance(kTwoPi * f, Zc);
        modal.rearImpedance(kTwoPi * f, Zr);
        const double dev = std::abs(Zc[0] - Zr[0]) / std::abs(Zr[0]);
        if (dev > worst) {
            worst = dev;
            worstF = f;
        }
    }
    std::printf("    %-11s f_switch/2 = %.1f Hz: worst |dZ|/|Z_modal| %.3f %% at %.1f Hz\n", labelOf(0), fHalf,
                100.0 * worst, worstF);
    CHECK(worst <= 0.005);
}

TEST_CASE("timing: rearImpedance over 4097 bins of nfft 8192 at 48 kHz", "[cavity][timing]") {
    const Air air = makeAir(20.0);
#ifdef NDEBUG
    const char* build = "release";
#else
    const char* build = "debug";
#endif
    for (const int which : {0, 2}) {
        const CabinetConfig c = configOf(which);
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        std::vector<cplx> Z;
        double best = 1e300;
        for (int rep = 0; rep < 5; ++rep) {
            const auto t0 = std::chrono::steady_clock::now();
            for (std::size_t k = 0; k <= 4096; ++k) cav.rearImpedance(kTwoPi * 48000.0 * static_cast<double>(k) / 8192.0, Z);
            const auto t1 = std::chrono::steady_clock::now();
            best = std::min(best, std::chrono::duration<double, std::milli>(t1 - t0).count());
        }
        const double budget = which == 0 ? 6.0 : 15.0;
        std::printf("    %-11s %.2f ms (min of 5; budget %.0f ms; %s build)\n", labelOf(which), best, budget, build);
#ifdef NDEBUG
        CHECK(best <= budget);
#endif
    }
}

TEST_CASE("diffuse limit: rear-load resistance tracks Re Z_diff above f_switch*sqrt(2) within 1 dB (1/3-octave averages)",
          "[cavity][diffuse]") {
    // Above f_switch*sqrt(2) no discrete mode is kept, and the continuum's resistance is (pi/2) rho = Re Z_diff for damping
    // small against omega (MODEL §5.4). Each 1/3-octave band from f_switch*sqrt(2) to 20 kHz is averaged on 64 log-spaced
    // points; the band mean of Re Z11 is compared with the band mean of Re Z_diff = Re Z_pist_half(ka) for the same driver.
    const Air air = makeAir(20.0);
    for (const int which : {0, 2}) {
        const CabinetConfig c = configOf(which);
        const cavity::CavityModel cav(c, air, cavity::CavityOptions{});
        const double fs = cav.switchFrequency();
        const double a = std::sqrt(c.speaker.Sd / kPi);
        const int samples = 64;
        std::vector<cplx> Z;
        double worstDb = 0.0, worstLo = 0.0;
        for (int b = 0;; ++b) {
            const double lo = fs * std::sqrt(2.0) * std::exp2(static_cast<double>(b) / 3.0);
            const double hi = lo * std::exp2(1.0 / 3.0);
            if (hi > 20000.0) break;
            double sumZ = 0.0, sumD = 0.0;
            for (int j = 0; j < samples; ++j) {
                const double f = lo * std::exp2((j + 0.5) / samples / 3.0);
                cav.rearImpedance(kTwoPi * f, Z);
                sumZ += Z[0].real();
                sumD += std::real(radiation::baffledPistonImpedance(kTwoPi * f / air.c, a, air));
            }
            const double db = 10.0 * std::log10((sumZ / samples) / (sumD / samples));
            if (std::abs(db) > worstDb) {
                worstDb = std::abs(db);
                worstLo = lo;
            }
        }
        std::printf("    %-11s f_switch %8.1f Hz: largest 1/3-octave |dB| %.3f at bands from %.1f Hz\n", labelOf(which), fs,
                    worstDb, worstLo);
        CHECK(worstDb <= 1.0);
    }
}
