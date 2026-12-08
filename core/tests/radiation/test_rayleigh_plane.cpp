// Close-mic cross paths at the radiation level (MODEL §8.1, §15 item 27). A waveguide mouth is fed by the disc-averaged
// Rayleigh field of the other drivers, evaluated on the mouth plane itself. These tests pin the on-plane limit
// d -> 0+ that this relies on, the rules that refuse points on a disc or behind a plane, the termination of the ring
// construction on the plane, and the onset bound of §11.3. The printed numbers are the §15 item 27 measurements.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"

using namespace bw;

namespace {

// Stated before the run (MODEL §16 rows for these tests):
constexpr double kAperture = 0.14;       // m, aperture radius of the generic 12-inch (MODEL §15 cut-on estimate)
constexpr double kDeltaFront = 1.0e-3;   // m, the "just in front" distance of the continuity test
constexpr double kContinuityDb = 0.5;    // dB, |20 log10(|P_on|/|P_front|)| bound below 500 Hz
constexpr double kContinuityRel = 0.06;  // complex relative error bound below 500 Hz (≈ 0.5 dB)

// Six-point Gauss–Legendre nodes and weights on [-1, 1] (standard table).
constexpr double kGlX[6] = {-0.9324695142, -0.6612093865, -0.2386191861, 0.2386191861, 0.6612093865, 0.9324695142};
constexpr double kGlW[6] = {0.1713244924, 0.3607615730, 0.4679139346, 0.4679139346, 0.3607615730, 0.1713244924};

// Disc-average nodes on the plane z = z0 of the disc centred at (x0, y0): radial Gauss-Legendre (6) × 12 azimuths.
// The weights sum to 1, so Σ w_q p(x_q) is the average of p over the disc (the plane-mode projection, MODEL §8.1).
std::vector<radiation::FieldPoint> discNodes(double x0, double y0, double z0, double a, std::vector<double>& w) {
    std::vector<radiation::FieldPoint> pts;
    w.clear();
    for (int k = 0; k < 6; ++k) {
        const double r = 0.5 * a * (1.0 + kGlX[k]);
        for (int l = 0; l < 12; ++l) {
            const double phi = 2.0 * std::numbers::pi * l / 12.0;
            pts.push_back(radiation::FieldPoint{Vec3{x0 + r * std::cos(phi), y0 + r * std::sin(phi), z0}, Vec3{0, 0, -1}});
            w.push_back(kGlW[k] * 0.5 * (1.0 + kGlX[k]) / 12.0);
        }
    }
    return pts;
}

// Uniform piston (profile 0 is the unit shape, so the volume velocity per unit U_0 is πa²).
radiation::PlanarAperture pistonAt(double x, double y, double z, double a) {
    radiation::PlanarAperture ap;
    ap.centre = Vec3{x, y, z};
    ap.radius = a;
    ap.profiles.emplace_back([](double) { return 1.0; });
    return ap;
}

// Profile-0 mouth spectrum of a piston at the given points (alpha = 1: pure pressure).
std::vector<cplx> mouthSpectrum(const radiation::PlanarAperture& ap, const std::vector<radiation::FieldPoint>& pts,
                                const std::vector<double>& w, const FrequencyGrid& grid, const Air& air) {
    return radiation::radiateApertureToMic(ap, pts, w, 1.0, grid, air).output[0];
}

bool allFinite(const std::vector<cplx>& v) {
    for (const cplx& z : v)
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return false;
    return true;
}

} // namespace

TEST_CASE("radiation: the on-plane limit of the Rayleigh integral is continuous with the front field below 500 Hz",
          "[radiation][closemic][continuity]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = makeAir();
    const double a = kAperture;
    const double spacing = 2.5 * a;  // coplanar discs, lateral gap 0.5a: every mouth point is off the source disc
    const auto src = pistonAt(spacing, 0.0, 0.0, a);
    std::vector<double> w;
    const auto onPlane = discNodes(0.0, 0.0, 0.0, a, w);
    const auto front = discNodes(0.0, 0.0, kDeltaFront, a, w);
    const auto pOn = mouthSpectrum(src, onPlane, w, grid, air);
    const auto pFront = mouthSpectrum(src, front, w, grid, air);
    REQUIRE(allFinite(pOn));
    REQUIRE(allFinite(pFront));

    double worstDb = 0.0, worstRel = 0.0, atDb = 0.0, atRel = 0.0;
    for (std::size_t k = 1; k < grid.numBins(); ++k) {
        const double f = grid.frequency(k);
        if (f < 20.0 || f > 500.0) continue;
        // The cross path's value just behind the plane: the on-plane transfer carried inward by δ (MODEL §8.1).
        const cplx behind = pOn[k] * std::polar(1.0, -grid.omega(k) * kDeltaFront / air.c);
        const double db = std::abs(20.0 * std::log10(std::abs(pOn[k]) / std::abs(pFront[k])));
        const double rel = std::abs(behind - pFront[k]) / std::abs(pFront[k]);
        if (db > worstDb) { worstDb = db; atDb = f; }
        if (rel > worstRel) { worstRel = rel; atRel = f; }
    }
    std::printf("[closemic] continuity 20-500 Hz: max |dB| %.4f dB (at %.1f Hz), max complex rel %.5f (at %.1f Hz), "
                "bound %.2f dB / %.3f\n",
                worstDb, atDb, worstRel, atRel, kContinuityDb, kContinuityRel);
    CHECK(worstDb <= kContinuityDb);
    CHECK(worstRel <= kContinuityRel);
}

TEST_CASE("radiation: on-plane points off the disc terminate; on the disc or behind the plane they are refused",
          "[radiation][closemic]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = makeAir();
    const auto ap = pistonAt(0.0, 0.0, 0.0, kAperture);
    // Just outside the rim: the uncapped ring candidate has zero path spread here, and the rings must still end.
    for (const double rho : {kAperture * (1.0 + 1e-9), 1.5 * kAperture, 3.0 * kAperture}) {
        const auto s = radiation::radiateAperture(ap, radiation::FieldPoint{Vec3{rho, 0.0, 0.0}, Vec3{0, 0, -1}}, grid, air);
        CHECK(allFinite(s.pressure[0]));
        CHECK(allFinite(s.gradient[0]));
    }
    CHECK_THROWS_AS(radiation::radiateAperture(ap, radiation::FieldPoint{Vec3{0.5 * kAperture, 0.0, 0.0}, Vec3{0, 0, -1}}, grid, air),
                    std::invalid_argument);
    CHECK_THROWS_AS(radiation::radiateAperture(ap, radiation::FieldPoint{Vec3{0.3, 0.0, -0.01}, Vec3{0, 0, -1}}, grid, air),
                    std::invalid_argument);
}

TEST_CASE("radiation: the earliest cross-path delay is not earlier than the disc-to-disc distance (onset bound, MODEL 11.3)",
          "[radiation][closemic]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = makeAir();
    const double spacing = 2.5 * kAperture;
    const auto src = pistonAt(spacing, 0.0, 0.0, kAperture);
    std::vector<double> w;
    const auto onPlane = discNodes(0.0, 0.0, 0.0, kAperture, w);
    const auto out = radiation::radiateApertureToMic(src, onPlane, w, 1.0, grid, air);
    const double gap = spacing - 2.0 * kAperture;                    // lateral gap between the coplanar discs, m
    const double lambdaMin = air.c / (0.5 * grid.sampleRate);        // λ at fs/2, the patch rule of MODEL §8.1
    std::printf("[closemic] onset: minDelay %.4f ms, disc-to-disc gap / c %.4f ms\n", 1e3 * out.minDelay,
                1e3 * gap / air.c);
    CHECK(out.minDelay * air.c >= gap - 0.125 * lambdaMin);
    CHECK(out.minDelay * air.c <= gap + 0.5 * kAperture);
}

TEST_CASE("radiation: plane-mode error and cross-path level at the close mic (MODEL 15 item 27)",
          "[radiation][closemic][measure]") {
    // Driver centres of the default 2x12 layout (the cabinet placement code), all on the baffle plane.
    CabinetConfig c = presets::defaultConfig();
    const ExternalSize s = defaultCabinetSize(Layout::L2x12);
    c.cabinet.layout = Layout::L2x12;
    c.cabinet.width = s.width;
    c.cabinet.height = s.height;
    c.cabinet.depth = s.depth;
    c.cabinet.drivers.clear();
    applyLayout(c);
    REQUIRE(c.cabinet.drivers.size() == 2);
    const auto& d0 = c.cabinet.drivers[0];
    const auto& d1 = c.cabinet.drivers[1];
    const double spacing = std::hypot(d1.x - d0.x, d1.y - d0.y);
    std::printf("[closemic] 2x12 layout: centre spacing %.4f m, disc gap %.4f m (a = %.2f m)\n", spacing,
                spacing - 2.0 * kAperture, kAperture);

    const FrequencyGrid grid{48000.0, 8192};
    const Air air = makeAir();
    std::vector<double> w;
    const auto onDisc0 = discNodes(d0.x, d0.y, 0.0, kAperture, w);
    const auto src1 = pistonAt(d1.x, d1.y, 0.0, kAperture);
    const auto x10 = mouthSpectrum(src1, onDisc0, w, grid, air);  // driver 1 at the mouth of driver 0
    REQUIRE(allFinite(x10));
    const double bands[] = {100.0, 250.0, 500.0, 1000.0, 2000.0};
    for (const double f : bands) {
        const std::size_t k = static_cast<std::size_t>(std::lround(f * grid.nfft / grid.sampleRate));
        const double kw = grid.omega(k) / air.c;
        const double zPiston = std::abs(radiation::baffledPistonImpedance(kw, kAperture, air));
        const double pPerVolume = std::abs(x10[k]) / (std::numbers::pi * kAperture * kAperture);
        std::printf("[closemic] 2x12 driver 1 at mouth 0, %6.0f Hz: |p/Q_1| %.4e Pa s/m3, |Z_0| %.4e, level %+.2f dB\n", f,
                    pPerVolume, zPiston, 20.0 * std::log10(pPerVolume / zPiston));
        CHECK(std::isfinite(pPerVolume));
    }

    // Quadrature convergence of the mouth disc average (MODEL §8.1): the 6 × 12 rule against a fine midpoint rule
    // (24 radial × 24 azimuthal midpoints) on the same disc. Tolerance stated before the run: 0.1 dB below 500 Hz.
    constexpr double kQuadDb = 0.1;
    constexpr double kQuadRel = 0.0116;  // ≈ 0.1 dB as an amplitude ratio
    std::vector<radiation::FieldPoint> fineP;
    std::vector<double> fineW;
    constexpr int kNr = 24, kNa = 24;
    for (int i = 0; i < kNr; ++i) {
        const double r = (i + 0.5) * kAperture / kNr;
        const double wr = 2.0 * r * (kAperture / kNr) / (kAperture * kAperture) / kNa;
        for (int l = 0; l < kNa; ++l) {
            const double phi = 2.0 * std::numbers::pi * (l + 0.5) / kNa;
            fineP.push_back(radiation::FieldPoint{Vec3{d0.x + r * std::cos(phi), d0.y + r * std::sin(phi), 0.0}, Vec3{0, 0, -1}});
            fineW.push_back(wr);
        }
    }
    const auto xFine = mouthSpectrum(src1, fineP, fineW, grid, air);
    double worstQdb = 0.0, worstQrel = 0.0;
    for (const double f : {100.0, 250.0, 500.0}) {
        const std::size_t k = static_cast<std::size_t>(std::lround(f * grid.nfft / grid.sampleRate));
        const double db = std::abs(20.0 * std::log10(std::abs(x10[k]) / std::abs(xFine[k])));
        const double rel = std::abs(x10[k] - xFine[k]) / std::abs(xFine[k]);
        worstQdb = std::max(worstQdb, db);
        worstQrel = std::max(worstQrel, rel);
        std::printf("[closemic] quadrature 6x12 vs 24x24 at %5.0f Hz: %.5f dB, complex rel %.6f\n", f, db, rel);
    }
    CHECK(worstQdb <= kQuadDb);
    CHECK(worstQrel <= kQuadRel);

    // On-axis non-uniformity of the mouth field: the mouth centre against the disc average (the plane-mode error).
    const std::vector<radiation::FieldPoint> centre{radiation::FieldPoint{Vec3{d0.x, d0.y, 0.0}, Vec3{0, 0, -1}}};
    const std::vector<double> wc{1.0};
    const auto pAxis = mouthSpectrum(src1, centre, wc, grid, air);
    for (const double f : bands) {
        const std::size_t k = static_cast<std::size_t>(std::lround(f * grid.nfft / grid.sampleRate));
        const double nu = std::abs(pAxis[k] - x10[k]) / std::abs(x10[k]);
        std::printf("[closemic] 2x12 on-axis vs disc average at %6.0f Hz: |p_axis - p_avg| / |p_avg| = %.4f (%.2f %%)\n", f,
                    nu, 100.0 * nu);
    }
}
