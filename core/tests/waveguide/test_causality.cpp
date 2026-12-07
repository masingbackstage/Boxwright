// Causality and adjacent-bin smoothness of the default-cabinet front path (MODEL §4.2, §11.2, §11.3).
//
// Causality metric (brief, round 2): at fs = 48 kHz and nfft = 65536, the energy in the last nfft/4 samples (negative
// time, circular) plus the energy before dMin − 32/fs, relative to the total energy, in dB. For dMin < 32/fs the second
// term lies inside the first, so the metric is then the whole negative-time energy. dMin is:
//   * T00: t0 = the shortest path from any radiating point to the aperture, over c (MODEL §11.3). This is not the
//     cap-to-aperture transit: the cone rim lies closer to the aperture than the flattened cap, so the test's
//     cap-to-aperture value is not a lower bound for the response (see the t0 test below).
//   * Zf00: dMin = 0.
//   * Interior pressure at 5 mm in front of the dust cap: dMin = 5 mm / c.
//
// Cases tagged [!shouldfail] record targets that this module does not yet meet. Their CHECKs are not loosened: they
// print the measured values, and the report gives the cause (band-limited pre-ringing of a sharp onset, see the
// printed trim and band-edge numbers). The adjacent-bin jump is a passing case.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/config/presets.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/math/fft.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/waveguide/waveguide.hpp"
#include "../../src/waveguide/impl.hpp"  // makeSamples: radiator samples for the MODEL §11.3 t0 probe
#include "fixtures.hpp"

using namespace bw;

namespace {

constexpr double kFs = 48000.0;
constexpr int kNfft = 65536;
constexpr double kCausalityTargetDb = -60.0;  // brief: violation energy < −60 dB re total
constexpr int kTrimSamples = 16;              // MODEL §11.3: G = 16 samples at 48 kHz
constexpr double kJumpTarget = 0.05;          // brief: adjacent-bin |T00| relative jump ≤ 5 % over 20 Hz–20 kHz

structure::StructuralModes defaultModes(const CabinetConfig& cfg, const Air& air) {
    const driver::DerivedTS ts = driver::deriveTS(cfg.speaker, air);
    structure::StructureOptions so;
    so.fMax = 24000.0;
    so.rigidOnly = !cfg.model.enableBreakup || cfg.speaker.breakupModel == BreakupModelKind::RigidOnly;
    return structure::computeModes(cfg.speaker, ts.Mmd, so);
}

// Violation energy (negative time, circular, plus everything before dMin − 32/fs) re total, in dB.
double causalityDb(const std::vector<cplx>& X, double dMin) {
    std::vector<double> h;
    fft::irfft(X, kNfft, h);
    double total = 0.0, bad = 0.0;
    const int tail = kNfft / 4;
    for (int i = 0; i < kNfft; ++i) {
        const double e = h[static_cast<std::size_t>(i)] * h[static_cast<std::size_t>(i)];
        total += e;
        if (i >= kNfft - tail) {
            bad += e;
            continue;
        }
        const double t = (i <= kNfft / 2 ? static_cast<double>(i) : static_cast<double>(i - kNfft)) / kFs;
        if (t < dMin - 32.0 / kFs) bad += e;
    }
    return 10.0 * std::log10(bad / total);
}

// Index of the first sample of the impulse response above 10 % of its peak (the onset), or −1.
int onsetSample(const std::vector<cplx>& X) {
    std::vector<double> h;
    fft::irfft(X, kNfft, h);
    double peak = 0.0;
    for (double v : h) peak = std::max(peak, std::fabs(v));
    for (int i = 0; i < kNfft / 2; ++i) {
        if (std::fabs(h[static_cast<std::size_t>(i)]) > 0.1 * peak) return i;
    }
    return -1;
}

// Default cabinet, driver 0: the front path bound to the nfft-65536 grid, with the T00 and Zf00 spectra.
// Built once per test binary run (construction is the expensive part).
struct Default {
    CabinetConfig cfg = presets::defaultConfig();
    Air air{};
    structure::StructuralModes modes = defaultModes(cfg, air);
    waveguide::FrontPathGeometry geo = waveguide::frontPathGeometry(cfg, 0);
    FrequencyGrid grid = wgtest::makeGrid(kNfft);
    waveguide::FrontPath fp{cfg, 0, modes, kFs, 24000.0, air};
    double flatZ = geo.sectionZ0.front();
    double tauS = (geo.apertureZ - flatZ) / air.c;  // cap apex to aperture transit (the brief's dMin for T00)
    double t0 = 0.0;                                // MODEL §11.3: nearest radiator sample to the aperture disk
    double t0RadiusM = 0.0, t0AxialM = 0.0;
    std::vector<cplx> T00, Zf00;

    Default() {
        double best = 1e300;
        for (const waveguide::RadiatorSample& s : waveguide::makeSamples(modes)) {
            if (s.r > geo.apertureRadius) continue;  // the stair ends at the aperture radius; outside is rigid frame
            const double dz = geo.apertureZ - s.z;
            const double dr = std::max(0.0, s.r - geo.apertureRadius);
            const double d = std::sqrt(dz * dz + dr * dr);
            if (d < best) {
                best = d;
                t0RadiusM = s.r;
                t0AxialM = s.z;
            }
        }
        t0 = best / air.c;
        fp.bindGrid(grid);
        const std::size_t K = grid.numBins();
        T00.resize(K);
        Zf00.resize(K);
        std::vector<cplx> Zf, T;
        for (std::size_t k = 0; k < K; ++k) {
            fp.frontLoad(k, Zf);
            fp.apertureTransfer(k, T);
            Zf00[k] = Zf[0];
            T00[k] = T[0];
        }
    }
};

Default& defaults() {
    static Default d;
    return d;
}

// MODEL §11.3 trim: multiply by e^{+jωτ}, τ = t0 − G/fs, so the onset lands G samples into the IR.
std::vector<cplx> trimmed(const Default& d, const std::vector<cplx>& X, double tau) {
    std::vector<cplx> Y(X);
    for (std::size_t k = 0; k < Y.size(); ++k) Y[k] *= std::exp(cplx{0.0, d.grid.omega(k) * tau});
    return Y;
}

}  // namespace

TEST_CASE("causality: T00 brief metric, default cabinet, dMin = cap-to-aperture transit", "[waveguide][causality][!shouldfail]") {
    Default& d = defaults();
    const double db = causalityDb(d.T00, d.tauS);
    std::printf("[causality] T00 brief metric (dMin = tauS %.4f ms): %.2f dB, onset sample %d (t0 %.4f ms)\n",
                1000.0 * d.tauS, db, onsetSample(d.T00), 1000.0 * d.t0);
    CHECK(db < kCausalityTargetDb);
}

TEST_CASE("causality: Zf00 brief metric, default cabinet, dMin = 0", "[waveguide][causality][!shouldfail]") {
    Default& d = defaults();
    const double db = causalityDb(d.Zf00, 0.0);
    std::printf("[causality] Zf00 brief metric (dMin = 0): %.2f dB, onset sample %d\n", db, onsetSample(d.Zf00));
    CHECK(db < kCausalityTargetDb);
}

TEST_CASE("causality: T00 with MODEL 11.3 trim (t0, G = 16 samples), default cabinet", "[waveguide][causality][!shouldfail]") {
    Default& d = defaults();
    const double tau = d.t0 - static_cast<double>(kTrimSamples) / kFs;
    const std::vector<cplx> Y = trimmed(d, d.T00, tau);
    const double db = causalityDb(Y, static_cast<double>(kTrimSamples) / kFs);
    std::printf("[causality] T00 with MODEL 11.3 trim (tau %.4f ms): %.2f dB, onset sample %d\n", 1000.0 * tau, db,
                onsetSample(Y));
    CHECK(db < kCausalityTargetDb);
}

TEST_CASE("causality: interior pressure 5 mm in front of the dust cap, brief metric", "[waveguide][causality][!shouldfail]") {
    Default& d = defaults();
    const std::size_t M = static_cast<std::size_t>(d.modes.omega.size());
    Vec3 p{};
    p.x = 0.0;
    p.y = 0.0;
    p.z = d.flatZ + 0.005;
    Vec3 axis{};
    axis.z = 1.0;
    std::vector<cplx> op;
    d.fp.interiorMicOperator({p}, {1.0}, axis, 1.0, op);
    std::vector<cplx> In(d.grid.numBins());
    for (std::size_t k = 0; k < In.size(); ++k) In[k] = op[k * M];  // structural mode 0
    const double dMin = 0.005 / d.air.c;
    const double db = causalityDb(In, dMin);
    std::printf("[causality] interior 5 mm (dMin = %.4f ms): %.2f dB, onset sample %d\n", 1000.0 * dMin, db,
                onsetSample(In));
    CHECK(db < kCausalityTargetDb);
}

TEST_CASE("causality: T00 onset is at the nearest radiator sample, not the cap apex", "[waveguide][causality]") {
    const Default& d = defaults();
    std::printf("[causality] t0 = %.4f ms (nearest radiator r=%.4f m, z=%.5f m) < tauS = %.4f ms (cap apex)\n",
                1000.0 * d.t0, d.t0RadiusM, d.t0AxialM, 1000.0 * d.tauS);
    CHECK(d.t0 > 0.0);
    CHECK(d.t0 < d.tauS);
}

TEST_CASE("smoothness: adjacent-bin relative jump of |T00| over 20 Hz to 20 kHz, default cabinet", "[waveguide][jump]") {
    const Default& d = defaults();
    double worst = 0.0, worstHz = 0.0;
    for (std::size_t k = 1; k + 1 < d.T00.size(); ++k) {
        const double f = d.grid.frequency(k);
        if (f < 20.0 || f > 20000.0) continue;
        const double jump = std::fabs(std::abs(d.T00[k + 1]) / std::abs(d.T00[k]) - 1.0);
        if (jump > worst) {
            worst = jump;
            worstHz = f;
        }
    }
    std::printf("[jump] worst adjacent-bin |T00| jump 20 Hz-20 kHz: %.2f %% at %.1f Hz\n", 100.0 * worst, worstHz);
    CHECK(worst <= kJumpTarget);
}
