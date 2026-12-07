// Rayleigh integral from a planar aperture (MODEL §8.1–8.2) and the point-source gradient, checked against
// MODEL §16 tests 3 and 4 and against the discretisation's own convergence, determinism and cost.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "boxwright/math/grid.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"

namespace {

using bw::Air;
using bw::FrequencyGrid;
using bw::Vec3;
using bw::cplx;
using bw::radiation::ApertureSpectra;
using bw::radiation::FieldPoint;
using bw::radiation::PlanarAperture;
using bw::radiation::RayleighOptions;

// Rigid flat piston with uniform unit normal velocity, centred on the origin in the z = 0 plane.
PlanarAperture uniformPiston(double a) {
    PlanarAperture ap;
    ap.centre = {0.0, 0.0, 0.0};
    ap.radius = a;
    ap.profiles.push_back([](double) { return 1.0; });
    return ap;
}

double dB(double ratio) { return 20.0 * std::log10(ratio); }

std::size_t binAt(const FrequencyGrid& grid, double hz) {
    return static_cast<std::size_t>(std::lround(hz * grid.nfft / grid.sampleRate));
}

// Largest deviation, in dB, between two aperture results over bins with f in [fLo, fHi].
double maxDbDifference(const ApertureSpectra& A, const ApertureSpectra& B, const FrequencyGrid& grid,
                       double fLo, double fHi) {
    double worst = 0.0;
    for (std::size_t k = 1; k <= static_cast<std::size_t>(grid.nfft / 2); ++k) {
        const double f = grid.frequency(k);
        if (f < fLo || f > fHi) continue;
        for (std::size_t p = 0; p < A.pressure.size(); ++p) {
            worst = std::max(worst, std::abs(dB(std::abs(A.pressure[p][k]) / std::abs(B.pressure[p][k]))));
            worst = std::max(worst, std::abs(dB(std::abs(A.gradient[p][k]) / std::abs(B.gradient[p][k]))));
        }
    }
    return worst;
}

} // namespace

TEST_CASE("Rigid piston on axis matches 2 rho c v |sin(k/2 (sqrt(z^2+a^2) - z))| to 0.2 dB",
          "[radiation][validation][test3]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const double a = 0.1;
    const PlanarAperture ap = uniformPiston(a);
    const double distances[] = {0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.00, 2.00};
    const double frequencies[] = {100, 200, 500, 1000, 2000, 5000, 10000, 15000, 20000};
    for (double z : distances) {
        const auto spec = bw::radiation::radiateAperture(ap, FieldPoint{{0.0, 0.0, z}, {0.0, 0.0, -1.0}}, grid, air);
        for (double f : frequencies) {
            const std::size_t k = binAt(grid, f);
            const double kw = grid.omega(k) / air.c;
            const double exact = 2.0 * air.rhoC() * std::abs(std::sin(0.5 * kw * (std::sqrt(z * z + a * a) - z)));
            const double measured = std::abs(spec.pressure[0][k]);
            const double err = std::abs(dB(measured / exact));
            INFO("z = " << z << " m, f = " << f << " Hz, |p| = " << measured << ", closed form = " << exact);
            CHECK(err < 0.2);
        }
    }
}

TEST_CASE("Rigid piston far-field directivity 2 J1(ka sin t)/(ka sin t) to 0.3 dB at r = 50a",
          "[radiation][validation][test3]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const double a = 0.1;
    const double r = 50.0 * a;
    const PlanarAperture ap = uniformPiston(a);
    const double frequencies[] = {1000, 2000, 5000, 10000, 15000, 20000};
    // Every zero of J1 that can occur for ka sin t <= ka(20 kHz) ~ 36.6 (Abramowitz & Stegun Table 9.5).
    const double nullsX[] = {3.8317, 7.0156, 10.1735, 13.3237, 16.4706, 19.6159,
                             22.7601, 25.9037, 29.0468, 32.1897, 35.3323, 38.4741};
    const auto onAxis = bw::radiation::radiateAperture(ap, FieldPoint{{0.0, 0.0, r}, {0.0, 0.0, -1.0}}, grid, air);
    for (int deg = 1; deg <= 80; ++deg) {
        const double th = deg * bw::kPi / 180.0;
        const Vec3 x{r * std::sin(th), 0.0, r * std::cos(th)};
        const auto spec = bw::radiation::radiateAperture(ap, FieldPoint{x, {0.0, 0.0, -1.0}}, grid, air);
        for (double f : frequencies) {
            const std::size_t k = binAt(grid, f);
            const double ka = grid.omega(k) / air.c * a;
            const double arg = ka * std::sin(th);
            const double D = std::abs(2.0 * bw::radiation::besselJ1(arg) / arg);
            // Exclude directions within ±1° of a null of the pattern, as MODEL §16 test 3 specifies.
            bool nearNull = false;
            for (double xn : nullsX) {
                if (xn / ka <= 1.0) {
                    const double thNull = std::asin(xn / ka) * 180.0 / bw::kPi;
                    if (std::abs(deg - thNull) <= 1.0) nearNull = true;
                }
            }
            if (nearNull) continue;
            const double ratio = std::abs(spec.pressure[0][k]) / std::abs(onAxis.pressure[0][k]);
            const double err = std::abs(dB(ratio / D));
            INFO("theta = " << deg << " deg, f = " << f << " Hz, pattern = " << D << ", measured = " << ratio);
            CHECK(err < 0.3);
        }
    }
}

TEST_CASE("Point source proximity: figure-8 and cardioid responses to 0.1 dB at r = 1, 5, 10, 30 cm",
          "[radiation][validation][test4]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const Vec3 source{0.0, 0.0, 0.0};
    for (double r : {0.01, 0.05, 0.10, 0.30}) {
        // The capsule faces the source: its axis points from the capsule towards the source.
        const FieldPoint fp{{0.0, 0.0, r}, {0.0, 0.0, -1.0}};
        std::vector<cplx> p, g;
        bw::radiation::pointSourceSpectra(source, 2.0, fp, grid, air, p, g);
        for (std::size_t k = 1; k <= static_cast<std::size_t>(grid.nfft / 2); ++k) {
            const double f = grid.frequency(k);
            if (f < 20.0 || f > 20000.0) continue;
            const double kr = grid.omega(k) / air.c * r;
            const double figure8Ref = std::sqrt(1.0 + 1.0 / (kr * kr));
            const double figure8Err = std::abs(dB(std::abs(g[k] / p[k]) / figure8Ref));
            CHECK(figure8Err < 0.1);
            const cplx mic = 0.5 * p[k] + 0.5 * g[k];  // α = ½, output = αp + (1−α)g
            const double cardioidRef = std::abs(0.5 + 0.5 * (1.0 + 1.0 / (bw::kJ * kr)));
            const double cardioidErr = std::abs(dB(std::abs(mic) / std::abs(p[k]) / cardioidRef));
            CHECK(cardioidErr < 0.1);
        }
    }
}

TEST_CASE("1 mm aperture reaches the point-source pressure and gradient", "[radiation][validation][test4]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const double a = 0.001;
    const double S = bw::kPi * a * a;  // volume velocity of the aperture per unit normal velocity
    const PlanarAperture ap = uniformPiston(a);
    for (double z : {0.01, 0.05, 0.10}) {
        const FieldPoint fp{{0.0, 0.0, z}, {0.0, 0.0, -1.0}};
        const auto spec = bw::radiation::radiateAperture(ap, fp, grid, air);
        std::vector<cplx> p, g;
        bw::radiation::pointSourceSpectra(Vec3{0.0, 0.0, 0.0}, 2.0, fp, grid, air, p, g);
        double worstP = 0.0;
        double worstG = 0.0;
        for (std::size_t k = 1; k <= static_cast<std::size_t>(grid.nfft / 2); ++k) {
            const double f = grid.frequency(k);
            if (f < 100.0 || f > 20000.0) continue;
            worstP = std::max(worstP, std::abs(dB(std::abs(spec.pressure[0][k]) / (S * std::abs(p[k])))));
            worstG = std::max(worstG, std::abs(dB(std::abs(spec.gradient[0][k]) / (S * std::abs(g[k])))));
        }
        INFO("z = " << z << " m, worst |dB| pressure = " << worstP << ", gradient = " << worstG);
        CHECK(worstP < 0.1);
        CHECK(worstG < 0.1);
    }
}

TEST_CASE("Off-axis result converges when the patch path error halves and the ring count doubles",
          "[radiation][convergence]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const PlanarAperture ap = uniformPiston(0.14);
    // Field point 2 cm off-axis; the tilted capsule axis gives the gradient an azimuthal dependence.
    const FieldPoint fp{{0.02, 0.0, 0.10}, Vec3{0.3, 0.0, -1.0}.normalized()};
    const RayleighOptions coarse{};
    RayleighOptions fine;
    fine.maxPatchPathError = 0.0625;
    fine.minRings = 48;
    const auto A = bw::radiation::radiateAperture(ap, fp, grid, air, coarse);
    const auto B = bw::radiation::radiateAperture(ap, fp, grid, air, fine);
    const double worst = maxDbDifference(A, B, grid, 20.0, 20000.0);
    INFO("worst change over 20 Hz - 20 kHz = " << worst << " dB");
    CHECK(worst < 0.05);
}

TEST_CASE("Aperture spectra are bit-identical across runs", "[radiation][determinism]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    PlanarAperture ap = uniformPiston(0.05);
    ap.profiles.push_back([](double r) { return 1.0 - 4.0 * r * r; });
    const FieldPoint fp{{0.01, -0.02, 0.07}, Vec3{0.2, 0.1, -1.0}.normalized()};
    const auto A = bw::radiation::radiateAperture(ap, fp, grid, air);
    const auto B = bw::radiation::radiateAperture(ap, fp, grid, air);
    bool identical = A.pressure.size() == B.pressure.size() && A.minDelay == B.minDelay;
    for (std::size_t p = 0; identical && p < A.pressure.size(); ++p) {
        identical = A.pressure[p] == B.pressure[p] && A.gradient[p] == B.gradient[p];
    }
    CHECK(identical);
}

TEST_CASE("Pressure at DC is zero and gradient at DC is finite", "[radiation]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const auto spec = bw::radiation::radiateAperture(uniformPiston(0.05), FieldPoint{{0.0, 0.0, 0.2}, {0.0, 0.0, -1.0}},
                                                     grid, air);
    CHECK(spec.pressure[0][0] == cplx{0.0, 0.0});
    CHECK(std::isfinite(spec.gradient[0][0].real()));
    CHECK(std::isfinite(spec.gradient[0][0].imag()));
    // Exact DC gradient of the uniform disc on the axis, m̂ = −ẑ (m̂·R⃗ = −d):
    //   g(0) = −(ρc/2π) ∫ 2πr dr (m̂·R̂)/R² = ρc (1 − d/√(d²+a²)),  which tends to ρc a²/(2d²) for a ≪ d.
    const double a = 0.05;
    const double d = 0.2;
    const double exact = air.rhoC() * (1.0 - d / std::sqrt(d * d + a * a));
    CHECK(std::abs(spec.gradient[0][0].real() - exact) < 1e-6 * exact);
    CHECK(std::abs(spec.gradient[0][0].imag()) < 1e-9 * exact);
}

TEST_CASE("Performance: a = 0.14 m, six profiles, field point 2 cm off-axis, fs 48 kHz, nfft 8192",
          "[radiation][performance]") {
    const FrequencyGrid grid{48000.0, 8192};
    const Air air = bw::makeAir(20.0);
    const double a = 0.14;
    PlanarAperture ap;
    ap.centre = {0.0, 0.0, 0.0};
    ap.radius = a;
    ap.profiles.push_back([](double) { return 1.0; });
    ap.profiles.push_back([a](double r) { return 1.0 - (r / a) * (r / a); });
    ap.profiles.push_back([a](double r) { return std::cos(0.5 * bw::kPi * r / a); });
    ap.profiles.push_back([a](double r) { return r / a; });
    ap.profiles.push_back([a](double r) { return std::exp(-4.0 * (r / a) * (r / a)); });
    ap.profiles.push_back([a](double r) { return (r / a) * (r / a) - 0.5; });
    const FieldPoint fp{{0.02, 0.0, 0.10}, {0.0, 0.0, -1.0}};

    using clock = std::chrono::steady_clock;
    std::vector<double> times;
    for (int run = 0; run < 5; ++run) {
        const auto t0 = clock::now();
        const auto spec = bw::radiation::radiateAperture(ap, fp, grid, air);
        const auto t1 = clock::now();
        times.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
        CHECK(spec.pressure.size() == 6);
    }
    std::sort(times.begin(), times.end());
    const double median = times[times.size() / 2];
    std::printf("[performance] radiateAperture: median %.2f ms (min %.2f, max %.2f) over %zu runs\n", median,
                times.front(), times.back(), times.size());
    // Timing is reported, not asserted: CI runners are shared and a wall-clock bound would flake. The engine's
    // per-layer budget is measured by `cabgen bench` and reported in the phase reports (MODEL §12.2).
}
