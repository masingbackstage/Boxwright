// Anchor interpolation (MODEL §4.2): the exact solve is evaluated at f_j = j·Δf_a and interpolated to the bins with a
// Kaiser-windowed sinc after the transit delay is removed. Accuracy is measured against the exact solve on every bin
// (reference: Δf_a = fs/nfft, so each bin is an anchor). The image of the interpolation error is measured in the time
// domain on Zf00/(jω+ε) and T00, in the windows around ±T_p, T_p = 1/Δf_a.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "boxwright/driver/driver.hpp"
#include "boxwright/math/fft.hpp"
#include "boxwright/waveguide/waveguide.hpp"
#include "fixtures.hpp"

using namespace bw;

namespace {

constexpr int kNfft = 8192;      // bin spacing 5.859 Hz, time span 170.7 ms: the replica at T_p = 50 ms is resolved
constexpr double kFs = 48000.0;  // Hz

// Transfers of one front path on bins 0 … nfft/2.
struct Series {
    std::vector<cplx> zf00, t00, zf11, t01;
};

Series evaluate(const waveguide::FrontPath& fp, std::size_t bins) {
    Series s;
    s.zf00.resize(bins);
    s.t00.resize(bins);
    s.zf11.resize(bins);
    s.t01.resize(bins);
    const std::size_t M = static_cast<std::size_t>(fp.numStructuralModes());
    std::vector<cplx> Zf, T;
    for (std::size_t k = 0; k < bins; ++k) {
        fp.frontLoad(k, Zf);
        fp.apertureTransfer(k, T);
        s.zf00[k] = Zf[0];
        s.zf11[k] = Zf[M + 1];
        s.t00[k] = T[0];
        s.t01[k] = T[1];
    }
    return s;
}

// Exact per-bin reference and default-spacing interpolation for the 12-inch rear-loaded fixture with M = 3 structural
// modes (piston and two breakup columns). Computed once; the tests below share it.
struct Study {
    FrequencyGrid grid;
    CabinetConfig cabinet;
    structure::StructuralModes modes;
    Air air;
    Series exact, interp;
    double epsilon = 0.0;  // 1/s, ε = R_ms/(2 M_md) (MODEL §4.2 image test)
};

const Study& study() {
    static const Study s = [] {
        Study st;
        st.grid = wgtest::makeGrid(kNfft);
        st.air = Air{};
        st.cabinet = wgtest::driver12(Mounting::RearLoaded, 0.018, 0.005);
        st.modes = wgtest::syntheticModes(st.cabinet, 3, 64);
        const std::size_t bins = st.grid.numBins();
        waveguide::WaveguideOptions ref;
        ref.anchorSpacingHz = st.grid.sampleRate / kNfft;  // every bin is an anchor: the exact per-bin solve
        st.exact = evaluate(waveguide::FrontPath(st.cabinet, 0, st.modes, st.grid, st.air, ref), bins);
        st.interp = evaluate(waveguide::FrontPath(st.cabinet, 0, st.modes, st.grid, st.air), bins);
        st.epsilon = st.cabinet.speaker.Rms / (2.0 * driver::deriveTS(st.cabinet.speaker, st.air).Mmd);
        return st;
    }();
    return s;
}

// Divides a transfer by (jω + ε), the form that is finite and nonzero at DC (MODEL §4.2 image test).
std::vector<cplx> divideByJwPlusEps(const std::vector<cplx>& X, const FrequencyGrid& g, double eps) {
    std::vector<cplx> Y(X.size());
    for (std::size_t k = 0; k < X.size(); ++k) Y[k] = X[k] / cplx{eps, g.omega(k)};
    return Y;
}

struct Replica {
    double windowDb = 0.0;   // windows |t ∓ T_p| < T_p/2 (replicas of the main response)
    double outsideDb = 0.0;  // everything outside |t| < T_p/2 (replicas and their tails)
};

// Energy of the interpolation error in the time domain, relative to the energy of the exact impulse response (dB).
Replica replicaEnergy(const std::vector<cplx>& exact, const std::vector<cplx>& interp, double anchorHz) {
    std::vector<cplx> err(exact.size());
    for (std::size_t k = 0; k < exact.size(); ++k) err[k] = interp[k] - exact[k];
    std::vector<double> h, r;
    fft::irfft(exact, kNfft, h);
    fft::irfft(err, kNfft, r);
    const int n = kNfft;
    const int tp = static_cast<int>(std::lround(kFs / anchorHz));  // T_p in samples
    auto circ = [n](int a, int b) {
        const int d = std::abs(a - b) % n;
        return std::min(d, n - d);
    };
    double eh = 0.0, ew = 0.0, eo = 0.0;
    for (int i = 0; i < n; ++i) {
        const double hi = h[static_cast<std::size_t>(i)];
        const double ri = r[static_cast<std::size_t>(i)];
        eh += hi * hi;
        if (circ(i, tp) < tp / 2 || circ(i, n - tp) < tp / 2) ew += ri * ri;
        if (circ(i, 0) >= tp / 2) eo += ri * ri;
    }
    return {10.0 * std::log10(ew / eh), 10.0 * std::log10(eo / eh)};
}

}  // namespace

TEST_CASE("Anchor interpolation error below 16 kHz, default spacing (< 0.1 dB, 1 deg)",
          "[waveguide][anchors][accuracy]") {
    // MODEL §4.2 and §16: interpolation error against the exact solve, 20 Hz – 16 kHz, Zf00, T00 and two breakup columns.
    const Study& s = study();
    const wgtest::LevelPhase zf00 = wgtest::levelPhaseWorst(s.grid, s.interp.zf00, s.exact.zf00, 20.0, 16000.0);
    const wgtest::LevelPhase t00 = wgtest::levelPhaseWorst(s.grid, s.interp.t00, s.exact.t00, 20.0, 16000.0);
    const wgtest::LevelPhase zf11 = wgtest::levelPhaseWorst(s.grid, s.interp.zf11, s.exact.zf11, 20.0, 16000.0);
    const wgtest::LevelPhase t01 = wgtest::levelPhaseWorst(s.grid, s.interp.t01, s.exact.t01, 20.0, 16000.0);
    std::printf("[anchors %.0f Hz] Zf00 %.4f dB %.4f deg | T00 %.4f dB %.4f deg | Zf11 %.4f dB %.4f deg | "
                "T01 %.4f dB %.4f deg\n",
                waveguide::WaveguideOptions{}.anchorSpacingHz, zf00.dB, zf00.deg, t00.dB, t00.deg, zf11.dB, zf11.deg,
                t01.dB, t01.deg);
    CHECK(zf00.dB < 0.1);
    CHECK(zf00.deg < 1.0);
    CHECK(t00.dB < 0.1);
    CHECK(t00.deg < 1.0);
    CHECK(zf11.dB < 0.1);
    CHECK(zf11.deg < 1.0);
    CHECK(t01.dB < 0.1);
    CHECK(t01.deg < 1.0);
}

TEST_CASE("Anchor replica energy at +/-T_p below -80 dB (Zf00/(jw+eps) and T00)", "[waveguide][anchors][image]") {
    // MODEL §4.2: interpolating at spacing Δf_a creates replicas of the residual at t = ±1/Δf_a; their energy must be
    // below −80 dB re the transfer's own energy. ε = R_ms/(2 M_md) from the driver (DerivedTS).
    const Study& s = study();
    const double spacing = waveguide::WaveguideOptions{}.anchorSpacingHz;
    const Replica z = replicaEnergy(divideByJwPlusEps(s.exact.zf00, s.grid, s.epsilon),
                                    divideByJwPlusEps(s.interp.zf00, s.grid, s.epsilon), spacing);
    const Replica t = replicaEnergy(s.exact.t00, s.interp.t00, spacing);
    std::printf("[image %.0f Hz, T_p %.1f ms, eps %.2f 1/s] Zf00/(jw+eps): windows %.2f dB, outside %.2f dB | "
                "T00: windows %.2f dB, outside %.2f dB\n",
                spacing, 1000.0 / spacing, s.epsilon, z.windowDb, z.outsideDb, t.windowDb, t.outsideDb);
    CHECK(z.windowDb < -80.0);
    CHECK(t.windowDb < -80.0);
}

TEST_CASE("Anchor spacing sweep, accuracy and replica energy (report only)", "[.wgsweep]") {
    // Hidden: prints the table used to choose the default Δf_a (20 Hz).
    const Study& s = study();
    std::printf("spacing  Zf00 dB   deg | T00 dB    deg | Zf11 dB   deg | T01 dB    deg | "
                "replica Zf00 win/out dB | replica T00 win/out dB\n");
    for (double sp : {10.0, 20.0, 30.0, 40.0, 60.0, 80.0}) {
        waveguide::WaveguideOptions opt;
        opt.anchorSpacingHz = sp;
        const Series a = evaluate(waveguide::FrontPath(s.cabinet, 0, s.modes, s.grid, s.air, opt), s.grid.numBins());
        const wgtest::LevelPhase zf00 = wgtest::levelPhaseWorst(s.grid, a.zf00, s.exact.zf00, 20.0, 16000.0);
        const wgtest::LevelPhase t00 = wgtest::levelPhaseWorst(s.grid, a.t00, s.exact.t00, 20.0, 16000.0);
        const wgtest::LevelPhase zf11 = wgtest::levelPhaseWorst(s.grid, a.zf11, s.exact.zf11, 20.0, 16000.0);
        const wgtest::LevelPhase t01 = wgtest::levelPhaseWorst(s.grid, a.t01, s.exact.t01, 20.0, 16000.0);
        const Replica rz = replicaEnergy(divideByJwPlusEps(s.exact.zf00, s.grid, s.epsilon),
                                         divideByJwPlusEps(a.zf00, s.grid, s.epsilon), sp);
        const Replica rt = replicaEnergy(s.exact.t00, a.t00, sp);
        std::printf("%6.0f  %7.4f %6.3f | %7.4f %6.3f | %7.4f %6.3f | %7.4f %6.3f | %8.2f %8.2f | %8.2f %8.2f\n", sp,
                    zf00.dB, zf00.deg, t00.dB, t00.deg, zf11.dB, zf11.deg, t01.dB, t01.deg, rz.windowDb, rz.outsideDb,
                    rt.windowDb, rt.outsideDb);
    }
}
