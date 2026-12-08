// Slanted box against the rectangular box and against its own geometry (MODEL §5.6, §16 rows 26 and 28a). Tolerances are
// those of §16, stated before the run.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

namespace {

// The 4×12 external size and driver placement of the layout defaults (as in test_engine_closemic.cpp), with the slant set.
bw::CabinetConfig layoutConfig(bw::Layout layout, double slantDeg) {
    bw::CabinetConfig c = bw::presets::defaultConfig();
    const bw::ExternalSize s = bw::defaultCabinetSize(layout);
    c.cabinet.layout = layout;
    c.cabinet.width = s.width;
    c.cabinet.height = s.height;
    c.cabinet.depth = s.depth;
    c.cabinet.drivers.clear();
    c.cabinet.slantAngleDeg = slantDeg;
    bw::applyLayout(c);
    return c;
}

struct Band {
    double centre = 0.0;  // Hz, nominal ISO 266 centre
    double db = 0.0;      // 10 log10 of the mean |Z|² over the band, dB re 1 (Pa·s/m³)²
};

// 1/3-octave power averages (MODEL §16 row 26) at the nominal ISO 266 centres inside [lo, hi]. Band centre c spans
// [c·2^(−1/6), c·2^(1/6)] clipped to [lo, hi]; the power is the mean of |Z|² over the grid points inside the band.
std::vector<Band> thirdOctaveBands(const std::vector<double>& f, const std::vector<double>& power, double lo, double hi) {
    static const double kCentres[] = {40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630,
                                      800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000};
    std::vector<Band> out;
    const double half = std::pow(2.0, 1.0 / 6.0);
    for (const double centre : kCentres) {
        if (centre < lo || centre > hi) continue;
        const double f1 = std::max(lo, centre / half);
        const double f2 = std::min(hi, centre * half);
        double sum = 0.0;
        std::size_t n = 0;
        for (std::size_t i = 0; i < f.size(); ++i) {
            if (f[i] >= f1 && f[i] <= f2) {
                sum += power[i];
                ++n;
            }
        }
        if (n == 0) continue;  // not reached on the grid used here (about 200 points per band)
        out.push_back({centre, 10.0 * std::log10(sum / static_cast<double>(n))});
    }
    return out;
}

} // namespace

// MODEL §16 row 26. With θ = 0 the prism branch (§5.6.2–§5.6.4) must reproduce the rectangular box of §5.2–§5.4: same
// configuration (4×12 defaults, closed back, four drivers), same options, 40 Hz to f_s√2 on a log grid of 4000 points.
// Pass: every 1/3-octave band of |Z11| and of |Z12| agrees within 0.3 dB, and max|Z12 − Z12ref| ≤ 1e-2·max|Z11ref|.
TEST_CASE("test 26: slanted box at theta = 0 matches the rectangular CavityModel in the rear impedance",
          "[slant][validation][test26][cavity]") {
    const bw::Air air;
    const bw::cavity::CavityOptions opt;
    const bw::cavity::CavityModel rect(layoutConfig(bw::Layout::L4x12, 0.0), air, opt);
    const bw::cavity::CavityModel prism(layoutConfig(bw::Layout::L4x12Slant, 0.0), air, opt);
    REQUIRE(rect.numDrivers() == 4);
    REQUIRE(prism.numDrivers() == 4);
    const double fs = rect.switchFrequency();
    REQUIRE_THAT(prism.switchFrequency(), Catch::Matchers::WithinRel(fs, 1e-12));
    const double lo = 40.0;
    const double hi = fs * std::numbers::sqrt2;
    constexpr std::size_t kPoints = 4000;

    std::vector<double> f(kPoints), p11r(kPoints), p12r(kPoints), p11p(kPoints), p12p(kPoints);
    std::vector<bw::cplx> z11r(kPoints), z12r(kPoints), z11p(kPoints), z12p(kPoints);
    std::vector<bw::cplx> Zr, Zp;
    for (std::size_t i = 0; i < kPoints; ++i) {
        f[i] = lo * std::pow(hi / lo, static_cast<double>(i) / static_cast<double>(kPoints - 1));
        const double omega = 2.0 * std::numbers::pi * f[i];
        rect.rearImpedance(omega, Zr);
        prism.rearImpedance(omega, Zp);
        REQUIRE(Zr.size() == 16);
        REQUIRE(Zp.size() == 16);
        z11r[i] = Zr[0];
        z12r[i] = Zr[1];
        z11p[i] = Zp[0];
        z12p[i] = Zp[1];
        p11r[i] = std::norm(Zr[0]);
        p12r[i] = std::norm(Zr[1]);
        p11p[i] = std::norm(Zp[0]);
        p12p[i] = std::norm(Zp[1]);
    }

    const std::vector<Band> b11r = thirdOctaveBands(f, p11r, lo, hi);
    const std::vector<Band> b11p = thirdOctaveBands(f, p11p, lo, hi);
    const std::vector<Band> b12r = thirdOctaveBands(f, p12r, lo, hi);
    const std::vector<Band> b12p = thirdOctaveBands(f, p12p, lo, hi);
    REQUIRE(b11r.size() == b11p.size());
    REQUIRE(b12r.size() == b12p.size());
    REQUIRE(b11r.size() >= 15);

    double worstBand = 0.0;
    for (std::size_t b = 0; b < b11r.size(); ++b) {
        const double d11 = std::abs(b11p[b].db - b11r[b].db);
        const double d12 = std::abs(b12p[b].db - b12r[b].db);
        worstBand = std::max({worstBand, d11, d12});
        std::printf("[test26] band %8.1f Hz  |Z11| rect %7.2f dB prism %7.2f dB (diff %.3f)  |Z12| rect %7.2f dB prism %7.2f dB (diff %.3f)\n",
                    b11r[b].centre, b11r[b].db, b11p[b].db, d11, b12r[b].db, b12p[b].db, d12);
        CHECK(d11 <= 0.3);
        CHECK(d12 <= 0.3);
    }

    double max12 = 0.0, max11ref = 0.0;
    for (std::size_t i = 0; i < kPoints; ++i) {
        max12 = std::max(max12, std::abs(z12p[i] - z12r[i]));
        max11ref = std::max(max11ref, std::abs(z11r[i]));
    }
    const double ratio = max12 / max11ref;
    std::printf("[test26] worst band difference %.4f dB; max|Z12 - Z12ref| / max|Z11ref| = %.3e (bound 1e-2)\n", worstBand, ratio);
    CHECK(max12 <= 1e-2 * max11ref);
}

// MODEL §16 row 28(a). The volume of the slanted box is V_box = L_x·A_Ω, with A_Ω from the rectangle-minus-triangle formula of
// §5.6.1, and it equals L_x times the shoelace area of the pentagon Q1…Q5, both to 1e-12 relative. The vertices and A_Ω are
// written here from the formulas of §5.6.1, independently of the cross-section code.
TEST_CASE("test 28a: slanted box volume equals Lx times A_Omega and Lx times the shoelace area at theta = 30 degrees",
          "[slant][validation][test28][cavity]") {
    const double thetaDeg = 30.0;
    const double theta = thetaDeg * std::numbers::pi / 180.0;
    const bw::CabinetConfig c = layoutConfig(bw::Layout::L4x12Slant, thetaDeg);
    const double W = c.cabinet.width, H = c.cabinet.height, D = c.cabinet.depth;
    const double tw = c.cabinet.wallThickness, tb = c.cabinet.baffleThickness, tBack = c.cabinet.backThickness;

    // Internal dimensions (§5.6.1): Lx = W − 2tw, Ly = H − 2tw, Lz = D − tb − t_back; the hinge vertex and the top-corner height.
    const double Lx = W - 2.0 * tw;
    const double Ly = H - 2.0 * tw;
    const double Lz = D - tb - tBack;
    const double Ly2 = 0.5 * H - tw - tb * std::tan(0.5 * theta);
    const double h3 = (0.5 * H - tw) * std::tan(theta) + tb * (1.0 / std::cos(theta) - 1.0);
    REQUIRE(Ly2 > 0.0);
    REQUIRE(Lz > h3);

    const double aOmega = Ly * Lz - 0.5 * (Ly - Ly2) * h3;

    // Shoelace area of Q1…Q5 = (0,0), (Ly2,0), (Ly,h3), (Ly,Lz), (0,Lz), counter-clockwise (§5.6.1, internal frame).
    const double qy[5] = {0.0, Ly2, Ly, Ly, 0.0};
    const double qz[5] = {0.0, 0.0, h3, Lz, Lz};
    double twiceArea = 0.0;
    for (std::size_t i = 0; i < 5; ++i) {
        const std::size_t j = (i + 1) % 5;
        twiceArea += qy[i] * qz[j] - qy[j] * qz[i];
    }
    const double aShoelace = 0.5 * twiceArea;

    const bw::cavity::InternalGeometry g = bw::cavity::internalGeometry(c);
    std::printf("[test28a] Lx %.9f Ly %.9f Lz %.9f Ly2 %.9f h3 %.9f  A_Omega formula %.12e  shoelace %.12e  Vbox %.12e\n",
                Lx, Ly, Lz, Ly2, h3, aOmega, aShoelace, g.Vbox);
    CHECK_THAT(g.Lx, Catch::Matchers::WithinRel(Lx, 1e-12));
    CHECK_THAT(g.Ly, Catch::Matchers::WithinRel(Ly, 1e-12));
    CHECK_THAT(g.Lz, Catch::Matchers::WithinRel(Lz, 1e-12));
    CHECK_THAT(g.crossSectionArea, Catch::Matchers::WithinRel(aOmega, 1e-12));
    CHECK_THAT(g.Vbox, Catch::Matchers::WithinRel(Lx * aOmega, 1e-12));
    CHECK_THAT(aShoelace, Catch::Matchers::WithinRel(aOmega, 1e-12));
    CHECK_THAT(g.Vbox, Catch::Matchers::WithinRel(Lx * aShoelace, 1e-12));
}
