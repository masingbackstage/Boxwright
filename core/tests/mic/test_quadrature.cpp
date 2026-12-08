// Diaphragm averaging (MODEL §10): exactness and convergence of the product rule (Gauss–Legendre in ρ/a, uniform in the
// azimuth) that replaced the 7-point rule. Tag [mic][quadrature]. Each test states its bound in a comment above the check.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"
#include "boxwright/math/fft.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/mic/mic.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/radiation.hpp"

using namespace bw;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

// The duct radius R only sets κ_m = α_m / R, i.e. the range of x = κ a the modes reach. 0.12 m is a test value, not the
// default: the default cutout radius is 0.141 m (cabinet_config.hpp). The closed forms hold for any R.
constexpr double kDuctRadius = 0.12;  // m
// The default capsule radius (MODEL §10), a 9 mm diaphragm.
constexpr double kCapsule = 0.009;    // m
// N_b cap of MODEL §4.2: the number of duct modes the solver retains (waveguideMaxModes, default 24).
const int kRetainedModes = ModelOptions{}.waveguideMaxModes;

// The first `count` positive zeros α_m of J1 (MODEL §4.2), by a sign scan at step 0.02 and bisection on the radiation
// module's J1. The zeros are about π apart, so the scan cannot step over one.
std::vector<double> besselJ1Zeros(int count) {
    std::vector<double> zeros;
    const double step = 0.02;
    double fPrev = radiation::besselJ1(step);
    for (double x = 2.0 * step; static_cast<int>(zeros.size()) < count; x += step) {
        const double f = radiation::besselJ1(x);
        if ((fPrev < 0.0) != (f < 0.0)) {
            double lo = x - step, hi = x, fLo = fPrev;
            for (int it = 0; it < 100; ++it) {
                const double mid = 0.5 * (lo + hi);
                const double fMid = radiation::besselJ1(mid);
                if ((fMid < 0.0) == (fLo < 0.0)) {
                    lo = mid;
                    fLo = fMid;
                } else {
                    hi = mid;
                }
            }
            zeros.push_back(0.5 * (lo + hi));
        }
        fPrev = f;
    }
    return zeros;
}

// A disk centred at `centre` with its normal along −z, i.e. parallel to the duct aperture (the duct axis is the z axis).
mic::Pose discPose(const Vec3& centre) {
    mic::Pose pose;
    pose.position = centre;
    pose.axis = {0.0, 0.0, -1.0};
    return pose;
}

// Quadrature average of the duct mode ψ(r) = J0(κ r), r the lateral distance from the duct axis (MODEL §4.2, §10).
double diskAverageOfJ0(const std::vector<mic::QuadPoint>& q, double kappa) {
    double avg = 0.0;
    for (const auto& pt : q) {
        const double r = std::hypot(pt.position.x, pt.position.y);
        avg += pt.weight * radiation::besselJ0(kappa * r);
    }
    return avg;
}

// 1/6-octave levels in dB for n = −20..24 (centres 1000·2^(n/6), 99 Hz … 16 kHz): 10 log10 of the mean |H|² over the DFT
// bins within ±1/12 octave of the centre, from the IR zero-padded to 16384 samples at 48 kHz (bin width 2.93 Hz).
std::vector<double> bandLevelsDb(const std::vector<float>& ir) {
    constexpr std::size_t N = 16384;
    std::vector<double> x(N, 0.0);
    for (std::size_t i = 0; i < ir.size() && i < N; ++i) x[i] = static_cast<double>(ir[i]);
    std::vector<cplx> X;
    fft::rfft(x, X);
    const double df = 48000.0 / static_cast<double>(N);
    std::vector<double> levels;
    for (int n = -20; n <= 24; ++n) {
        const double fc = 1000.0 * std::pow(2.0, n / 6.0);
        const double lo = fc / std::pow(2.0, 1.0 / 12.0), hi = fc * std::pow(2.0, 1.0 / 12.0);
        double sum = 0.0;
        std::size_t count = 0;
        for (std::size_t k = 0; k < X.size(); ++k) {
            const double f = static_cast<double>(k) * df;
            if (f >= lo && f < hi) {
                sum += std::norm(X[k]);
                ++count;
            }
        }
        levels.push_back(10.0 * std::log10(sum / static_cast<double>(std::max<std::size_t>(count, 1)) + 1e-300));
    }
    return levels;
}

// Default configuration with the layout's external size and driver placement (as in test_engine_closemic.cpp).
CabinetConfig layoutConfig(Layout layout) {
    CabinetConfig c = presets::defaultConfig();
    const ExternalSize s = defaultCabinetSize(layout);
    c.cabinet.layout = layout;
    c.cabinet.width = s.width;
    c.cabinet.height = s.height;
    c.cabinet.depth = s.depth;
    c.cabinet.drivers.clear();
    applyLayout(c);
    return c;
}

} // namespace

TEST_CASE("Quadrature: default rule has nr*nphi points, unit weight and exact disk moments", "[mic][quadrature]") {
    // Bounds: the weights sum to 1 within 1e-13. The first version of this check used 1e-15, which is below the rounding
    // floor of a 192-term sum (worst case (n−1)·u·Σ|w| ≈ 2e-14 with u = 2^-53); the run gave 0.99999999999999611, a deviation
    // of 3.9e-15, consistent with that floor. The bound was revised on that analysis, not to match the result. The disk
    // moments of total degree up to 7 agree with the closed forms within 1e-12 relative (the x^7 moment within 1e-12·a^7
    // absolute, its exact value being zero). The
    // rule is exact there: the radial exactness degree is 2·12 − 2 = 22 and the azimuthal one is 16 − 1 = 15, both ≥ 7.
    const double a = kCapsule;
    const auto q = mic::diaphragmQuadrature(discPose({0.10, -0.20, 0.05}), a);
    REQUIRE(q.size() == static_cast<std::size_t>(constants::kCapsuleRadialNodes * constants::kCapsuleAzimuthNodes));

    double w0 = 0.0, x6 = 0.0, x4y2 = 0.0, x2y4 = 0.0, x7 = 0.0;
    for (const auto& pt : q) {
        const double x = pt.position.x - 0.10, y = pt.position.y + 0.20;
        w0 += pt.weight;
        x6 += pt.weight * x * x * x * x * x * x;
        x4y2 += pt.weight * x * x * x * x * y * y;
        x2y4 += pt.weight * x * x * y * y * y * y;
        x7 += pt.weight * x * x * x * x * x * x * x;
    }
    REQUIRE_THAT(w0, WithinAbs(1.0, 1e-13));
    // Disk averages over radius a: <ρ^6> = a^6/4, <cos^6> = 5/16, <cos^4 sin^2> = 1/16, <cos^2 sin^4> = 1/16.
    REQUIRE_THAT(x6, WithinRel(5.0 * a * a * a * a * a * a / 64.0, 1e-12));
    REQUIRE_THAT(x4y2, WithinRel(a * a * a * a * a * a / 64.0, 1e-12));
    REQUIRE_THAT(x2y4, WithinRel(a * a * a * a * a * a / 64.0, 1e-12));
    REQUIRE_THAT(x7, WithinAbs(0.0, 1e-12 * a * a * a * a * a * a * a));
}

TEST_CASE("Quadrature: Bessel helpers and duct eigenvalues agree with published values", "[mic][quadrature]") {
    // Bounds, stated before the run: J0(1) and J1(1) within 1e-12 of the published values. The first zero of J1 is
    // 3.8317059702 (Abramowitz & Stegun 9.5), checked within 1e-9. The 24th zero is checked against the McMahon expansion
    // j_{1,m} ≈ β − 3/(8β) + 0.0234/β³ with β = (m + 1/4)π, which gives 76.178699 with an error of order 1e-8, within 1e-6.
    CHECK_THAT(radiation::besselJ0(1.0), WithinAbs(0.7651976865579666, 1e-12));
    CHECK_THAT(radiation::besselJ1(1.0), WithinAbs(0.4400505857449335, 1e-12));

    const auto zeros = besselJ1Zeros(kRetainedModes);
    REQUIRE(zeros.size() == static_cast<std::size_t>(kRetainedModes));
    CHECK_THAT(zeros.front(), WithinAbs(3.8317059702, 1e-9));
    CHECK_THAT(zeros.back(), WithinAbs(76.178699, 1e-6));
}

TEST_CASE("Quadrature: on-axis average of each retained duct mode equals 2 J1(x)/x", "[mic][quadrature]") {
    // Bound, stated before the run: |average − 2 J1(x)/x| ≤ 1e-7 for every retained mode m = 1..N_b (N_b = 24). With R = 0.12 m
    // and a = 9 mm, x = α_m a / R runs from 0.29 to 5.71. The disk average of a duct mode over a disk centred on the axis is
    // exactly 2 J1(x)/x, so the only error is the quadrature's.
    const auto zeros = besselJ1Zeros(kRetainedModes);
    const auto q = mic::diaphragmQuadrature(discPose({0.0, 0.0, 0.0}), kCapsule);
    double worst = 0.0, worstX = 0.0;
    for (const double alpha : zeros) {
        const double kappa = alpha / kDuctRadius;
        const double x = kappa * kCapsule;
        const double dev = std::abs(diskAverageOfJ0(q, kappa) - 2.0 * radiation::besselJ1(x) / x);
        if (dev > worst) {
            worst = dev;
            worstX = x;
        }
    }
    INFO("worst |average - 2 J1(x)/x| over modes 1.." << kRetainedModes << " = " << worst << " at x = " << worstX);
    REQUIRE(worst <= 1e-7);
}

TEST_CASE("Quadrature: on-axis average equals 2 J1(x)/x for x up to 16 (radial order)", "[mic][quadrature]") {
    // Bound, stated before the run: |average − 2 J1(x)/x| ≤ 1e-7 for x = 0.5, 1.0, …, 16. The range is set by the duct
    // modes: the largest x = α_24 a / R is 5.7 for the 9 mm capsule and 15.8 for a 25 mm one. The 12-node radial rule has
    // truncation error ∝ J_24(x/2) (a 12-node Gauss–Legendre check outside the test gave 1.5e-16 at x = 5.7, 2.3e-13 at 12.7,
    // 1.8e-10 at 16, 1.6e-8 at 20 and 2.9e-7 at 24). Above x ≈ 20 the radial order of 12 is not converged to 1e-7, which
    // no retained mode reaches for capsules up to 25 mm, so the check stops at 16.
    const auto q = mic::diaphragmQuadrature(discPose({0.0, 0.0, 0.0}), kCapsule);
    double worst = 0.0, worstX = 0.0;
    for (int i = 1; i <= 32; ++i) {
        const double x = 0.5 * static_cast<double>(i);
        const double kappa = x / kCapsule;
        const double dev = std::abs(diskAverageOfJ0(q, kappa) - 2.0 * radiation::besselJ1(x) / x);
        if (dev > worst) {
            worst = dev;
            worstX = x;
        }
    }
    INFO("worst |average - 2 J1(x)/x| for x <= 16 = " << worst << " at x = " << worstX);
    REQUIRE(worst <= 1e-7);
}

TEST_CASE("Quadrature: off-axis disk average equals J0(kappa d) 2 J1(x)/x for every retained mode", "[mic][quadrature]") {
    // Bound, stated before the run: |average − J0(κd) · 2 J1(κa)/(κa)| ≤ 1e-5 for every retained mode, with the disk centred
    // d = 30 mm and d = 60 mm off the duct axis. The closed form follows from J0(κ|x|) = (1/2π) ∫ e^{iκ x·u} dθ and the
    // plane-wave identity: the disk average of e^{iκ y·u} is 2 J1(κa)/(κa) and the azimuthal mean of e^{iκ c·u} is J0(κd).
    // Equally spaced azimuths alias the azimuthal integral with error of order J_16(κa) J_16(κd); J_16(κa) ≤ 1e-6 for
    // κa ≤ 5.7, so the aliasing is far below the bound.
    const auto zeros = besselJ1Zeros(kRetainedModes);
    for (const double d : {0.03, 0.06}) {
        const auto q = mic::diaphragmQuadrature(discPose({d, 0.0, 0.0}), kCapsule);
        double worst = 0.0, worstX = 0.0;
        for (const double alpha : zeros) {
            const double kappa = alpha / kDuctRadius;
            const double x = kappa * kCapsule;
            const double exact = radiation::besselJ0(kappa * d) * 2.0 * radiation::besselJ1(x) / x;
            const double dev = std::abs(diskAverageOfJ0(q, kappa) - exact);
            if (dev > worst) {
                worst = dev;
                worstX = x;
            }
        }
        INFO("offset " << d << " m: worst deviation " << worst << " at x = " << worstX);
        REQUIRE(worst <= 1e-5);
    }
}

TEST_CASE("Quadrature: a 1 mm capsule is unchanged from the 7-point rule", "[mic][quadrature]") {
    // Bound, stated before the run: |product rule − 7-point rule| ≤ 1e-5 on the disk average of every retained mode, with
    // a = 1 mm, so x ≤ α_24 a / R = 0.635. The 7-point rule (centre weight 1/4, six points of weight 1/8 on the ring of radius
    // sqrt(2/3)·a) has an on-axis error of 1.2e-5·x^6 (series estimate), 7.8e-7 at x = 0.635 (the x^8 term takes off about 1e-8), so the two rules agree to
    // well inside the bound for this capsule.
    const double a = 0.001;
    const auto zeros = besselJ1Zeros(kRetainedModes);
    const auto q = mic::diaphragmQuadrature(discPose({0.0, 0.0, 0.0}), a);
    double worst = 0.0;
    for (const double alpha : zeros) {
        const double kappa = alpha / kDuctRadius;
        const double sevenPoint = 0.25 + 0.75 * radiation::besselJ0(std::sqrt(2.0 / 3.0) * kappa * a);
        worst = std::max(worst, std::abs(diskAverageOfJ0(q, kappa) - sevenPoint));
    }
    INFO("worst |product rule - 7-point rule| = " << worst);
    REQUIRE(worst <= 1e-5);
}

TEST_CASE("Quadrature: doubling both orders changes the 1/6-octave levels by at most 0.2 dB", "[mic][quadrature]") {
    // Convergence criterion (MODEL §10), stated before the run: for each reference case, the 1/6-octave levels at the
    // default orders (12 radial, 16 azimuthal) and at the doubled orders (24, 32) differ by at most 0.2 dB in every band
    // from 99 Hz to 16 kHz. Cases, all on the 1x12 with the dust-cap reference: the capsule on the dust cap (0 cm) and
    // 2 cm in front of it, on axis; then both again with the capsule laterally offset, by 30 mm at 0 cm and 50 mm at 2 cm.
    struct Case {
        double distance;
        double offsetX;
    };
    const Case cases[] = {{0.0, 0.0}, {0.02, 0.0}, {0.0, 0.03}, {0.02, 0.05}};
    for (const Case& c : cases) {
        CabinetConfig lo = layoutConfig(Layout::L1x12);
        lo.mic.reference = MicReference::DustCap;
        lo.mic.distance = c.distance;
        lo.mic.offsetX = c.offsetX;
        CabinetConfig hi = lo;
        hi.model.capsuleRadialNodes = 2 * lo.model.capsuleRadialNodes;
        hi.model.capsuleAzimuthNodes = 2 * lo.model.capsuleAzimuthNodes;

        IrEngine engLo, engHi;
        const auto a = bandLevelsDb(engLo.generate(lo, RenderSpec{}).ir);
        const auto b = bandLevelsDb(engHi.generate(hi, RenderSpec{}).ir);
        double worst = 0.0, worstFc = 0.0;
        for (std::size_t n = 0; n < a.size(); ++n) {
            const double dev = std::abs(a[n] - b[n]);
            if (dev > worst) {
                worst = dev;
                worstFc = 1000.0 * std::pow(2.0, (static_cast<int>(n) - 20) / 6.0);
            }
        }
        INFO("distance " << c.distance << " m, lateral offset " << c.offsetX << " m: worst band " << worstFc << " Hz, "
                         << worst << " dB");
        REQUIRE(worst <= 0.2);
    }
}
