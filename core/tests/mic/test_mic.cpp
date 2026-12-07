// Microphone module tests: placement, diaphragm averaging, capsule response, first-order pattern, and
// MODEL §16 validation test 4 (proximity effect). Tag [mic]; test 4 is also tagged [validation][test4].
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/mic/mic.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/radiation/radiation.hpp"

using namespace bw;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

constexpr double kDeg = std::numbers::pi / 180.0;

void requireNear(const Vec3& v, const Vec3& e, double tol) {
    REQUIRE_THAT(v.x, WithinAbs(e.x, tol));
    REQUIRE_THAT(v.y, WithinAbs(e.y, tol));
    REQUIRE_THAT(v.z, WithinAbs(e.z, tol));
}

double toDb(cplx z) { return 20.0 * std::log10(std::abs(z)); }

// Unit-amplitude point monopole at the origin: outgoing wave e^{-jkR}/R (MODEL §0).
cplx monopole(double k, double R) { return std::exp(-kJ * (k * R)) / R; }

} // namespace

// ---------------------------------------------------------------- placement (MODEL §10) ----------------

TEST_CASE("Pose: position is driver centre + offsets + (reference plane + distance)", "[mic]") {
    MicConfig cfg;
    cfg.offsetX = 0.03;
    cfg.offsetY = -0.01;
    cfg.distance = 0.02;
    const auto pose = mic::computePose(cfg, Vec3{0.10, -0.05, 0.0}, -0.012);
    requireNear(pose.position, {0.13, -0.06, 0.008}, 1e-15);
}

TEST_CASE("Pose: untilted mic looks along -z for any offset or azimuth", "[mic]") {
    MicConfig cfg;
    cfg.offsetX = 0.05;
    cfg.tiltAzimuthDeg = 37.0;  // irrelevant at zero tilt
    const auto pose = mic::computePose(cfg, Vec3{}, 0.0);
    requireNear(pose.axis, {0.0, 0.0, -1.0}, 1e-15);
}

TEST_CASE("Pose: 30 degree tilt with +x offset leans the front toward the cone centre", "[mic]") {
    MicConfig cfg;
    cfg.offsetX = 0.05;
    cfg.tiltDeg = 30.0;  // azimuth 0 (default)
    const auto pose = mic::computePose(cfg, Vec3{}, 0.0);
    REQUIRE(pose.axis.x < 0.0);  // toward the cone centre at x = 0
    requireNear(pose.axis, {-0.5, 0.0, -std::cos(30.0 * kDeg)}, 1e-15);
}

TEST_CASE("Pose: tilt azimuth rotates counter-clockwise about +z", "[mic]") {
    MicConfig cfg;
    cfg.offsetX = 0.05;
    cfg.tiltDeg = 30.0;
    const double cz = -std::cos(30.0 * kDeg);

    // (-1, 0) turned counter-clockwise by 90 degrees is (0, -1).
    cfg.tiltAzimuthDeg = 90.0;
    requireNear(mic::computePose(cfg, Vec3{}, 0.0).axis, {0.0, -0.5, cz}, 1e-15);

    // 180 degrees: the front points straight away from the cone centre.
    cfg.tiltAzimuthDeg = 180.0;
    requireNear(mic::computePose(cfg, Vec3{}, 0.0).axis, {0.5, 0.0, cz}, 1e-15);
}

TEST_CASE("Pose: zero offset defaults the tilt direction to -x", "[mic]") {
    MicConfig cfg;
    cfg.tiltDeg = 20.0;
    const double s = std::sin(20.0 * kDeg), c = std::cos(20.0 * kDeg);
    requireNear(mic::computePose(cfg, Vec3{}, 0.0).axis, {-s, 0.0, -c}, 1e-15);
    cfg.tiltAzimuthDeg = 90.0;
    requireNear(mic::computePose(cfg, Vec3{}, 0.0).axis, {0.0, -s, -c}, 1e-15);
}

TEST_CASE("Pose: azimuth 0 always aims the front at the cone centre", "[mic]") {
    MicConfig cfg;
    cfg.tiltDeg = 20.0;
    const double s = std::sin(20.0 * kDeg), c = std::cos(20.0 * kDeg);

    // Mic at +y of the cone centre: the centre lies in -y.
    cfg.offsetY = 0.05;
    requireNear(mic::computePose(cfg, Vec3{}, 0.0).axis, {0.0, -s, -c}, 1e-15);

    // Mic at (-0.03, +0.04): the direction to the centre is (0.6, -0.8), so the offset length is not assumed 1.
    cfg.offsetX = -0.03;
    cfg.offsetY = 0.04;
    requireNear(mic::computePose(cfg, Vec3{}, 0.0).axis, {0.6 * s, -0.8 * s, -c}, 1e-15);
}

TEST_CASE("Pose: axis is unit length over a grid of configurations", "[mic]") {
    const double offsets[3][2] = {{0.0, 0.0}, {0.05, 0.0}, {-0.02, 0.03}};
    for (double tilt : {0.0, 5.0, 30.0, 60.0, 89.0, 150.0}) {
        for (double azimuth : {-135.0, 0.0, 45.0, 200.0}) {
            for (const auto& off : offsets) {
                MicConfig cfg;
                cfg.offsetX = off[0];
                cfg.offsetY = off[1];
                cfg.tiltDeg = tilt;
                cfg.tiltAzimuthDeg = azimuth;
                const auto pose = mic::computePose(cfg, Vec3{}, 0.0);
                REQUIRE_THAT(pose.axis.norm(), WithinAbs(1.0, 1e-14));
            }
        }
    }
}

// ---------------------------------------------------------------- diaphragm quadrature (MODEL §10) -----

TEST_CASE("Quadrature: 7 points, weights sum to 1, exact disk moments", "[mic]") {
    const double a = 0.009;
    mic::Pose pose;
    pose.position = {0.10, -0.20, 0.05};
    pose.axis = {0.0, 0.0, -1.0};  // untilted: the disk lies in the xy plane
    const auto q = mic::diaphragmQuadrature(pose, a);
    REQUIRE(q.size() == 7u);

    double w0 = 0.0, wx2 = 0.0, wx2y2 = 0.0, wx3 = 0.0, wx4 = 0.0;
    for (const auto& pt : q) {
        const double x = pt.position.x - pose.position.x;
        const double y = pt.position.y - pose.position.y;
        w0 += pt.weight;
        wx2 += pt.weight * x * x;
        wx2y2 += pt.weight * x * x * y * y;
        wx3 += pt.weight * x * x * x;
        wx4 += pt.weight * x * x * x * x;
    }
    REQUIRE_THAT(w0, WithinAbs(1.0, 1e-15));
    // Disk averages over radius a: <x^2> = a^2/4, <x^2 y^2> = a^4/24, <x^4> = a^4/8, odd moments vanish.
    REQUIRE_THAT(wx2, WithinRel(a * a / 4.0, 1e-12));
    REQUIRE_THAT(wx2y2, WithinRel(a * a * a * a / 24.0, 1e-12));
    REQUIRE_THAT(wx4, WithinRel(a * a * a * a / 8.0, 1e-12));
    REQUIRE_THAT(wx3, WithinAbs(0.0, 1e-12 * a * a * a));
}

TEST_CASE("Quadrature: tilted pose has in-plane points, correct radii and 60 degree spacing", "[mic]") {
    const double a = 0.009;
    MicConfig cfg;
    cfg.offsetX = 0.05;
    cfg.offsetY = 0.02;
    cfg.distance = 0.02;
    cfg.tiltDeg = 30.0;
    cfg.tiltAzimuthDeg = 40.0;
    const auto pose = mic::computePose(cfg, Vec3{0.1, 0.0, 0.0}, 0.0);
    const auto q = mic::diaphragmQuadrature(pose, a);
    REQUIRE(q.size() == 7u);

    const double ringRadius = std::sqrt(2.0 / 3.0) * a;
    // Centre point: the capsule centre itself, weight 1/4. Ring points: weight 1/8 each, radius sqrt(2/3)·a.
    REQUIRE((q[0].position - pose.position).norm() < 1e-15);
    REQUIRE_THAT(q[0].weight, WithinAbs(0.25, 1e-15));
    for (std::size_t i = 1; i < q.size(); ++i) {
        const Vec3 d = q[i].position - pose.position;
        REQUIRE_THAT(q[i].weight, WithinAbs(0.125, 1e-15));
        REQUIRE_THAT(d.dot(pose.axis), WithinAbs(0.0, 1e-15));  // in the plane perpendicular to the axis
        REQUIRE_THAT(d.norm(), WithinRel(ringRadius, 1e-12));
    }
    // Consecutive ring points are 60 degrees apart, so their dot product is r^2 cos 60 = r^2 / 2.
    for (std::size_t i = 1; i <= 6; ++i) {
        const Vec3 di = q[i].position - pose.position;
        const Vec3 dn = q[1 + (i % 6)].position - pose.position;
        REQUIRE_THAT(di.dot(dn), WithinRel(0.5 * ringRadius * ringRadius, 1e-10));
    }

    // Rotation-invariant moments in an in-plane frame chosen by the test, not by the library. Radial moments:
    // <rho^2> = a^2/2, <rho^4> = a^4/3. Frame moments: <s^2> = a^2/4, <s^2 t^2> = a^4/24.
    const Vec3 u1 = pose.axis.cross(Vec3{0.3, 1.0, 0.2}).normalized();
    const Vec3 u2 = pose.axis.cross(u1);
    double rho2 = 0.0, rho4 = 0.0, s2 = 0.0, s2t2 = 0.0;
    for (const auto& pt : q) {
        const Vec3 d = pt.position - pose.position;
        const double r2 = d.dot(d);
        const double s = d.dot(u1), t = d.dot(u2);
        rho2 += pt.weight * r2;
        rho4 += pt.weight * r2 * r2;
        s2 += pt.weight * s * s;
        s2t2 += pt.weight * s * s * t * t;
    }
    REQUIRE_THAT(rho2, WithinRel(a * a / 2.0, 1e-12));
    REQUIRE_THAT(rho4, WithinRel(a * a * a * a / 3.0, 1e-12));
    REQUIRE_THAT(s2, WithinRel(a * a / 4.0, 1e-12));
    REQUIRE_THAT(s2t2, WithinRel(a * a * a * a / 24.0, 1e-12));
}

TEST_CASE("Quadrature: zero or negative capsule radius gives one point of weight 1", "[mic]") {
    mic::Pose pose;
    pose.position = {0.1, 0.2, 0.3};
    pose.axis = {0.0, 0.0, -1.0};
    for (double a : {0.0, -0.001}) {
        const auto q = mic::diaphragmQuadrature(pose, a);
        REQUIRE(q.size() == 1u);
        REQUIRE(q[0].weight == 1.0);
        requireNear(q[0].position, pose.position, 0.0);
    }
}

TEST_CASE("Quadrature: plane-wave average matches the exact disk average for ka sin(theta) <= 2", "[mic]") {
    // Disk of radius a in the plane perpendicular to the axis (-z). A plane wave with wavevector
    // k(sin th, 0, cos th) has in-plane phase k sin(th) x across the disk, whose exact disk average is
    // 2 J1(x)/x with x = k a sin(th).
    const double a = 0.009;
    mic::Pose pose;
    pose.position = {0.0, 0.0, 0.0};
    pose.axis = {0.0, 0.0, -1.0};
    const auto quad = mic::diaphragmQuadrature(pose, a);
    REQUIRE(quad.size() == 7u);

    double worstDb = 0.0;
    for (double deg : {10.0, 30.0, 45.0, 60.0, 80.0, 90.0}) {
        const double sinT = std::sin(deg * kDeg), cosT = std::cos(deg * kDeg);
        for (int i = 1; i <= 40; ++i) {
            const double x = 0.05 * static_cast<double>(i);  // ka sin(th) from 0.05 to 2.0
            const double k = x / (a * sinT);
            cplx average{0.0, 0.0};
            for (const auto& q : quad) {
                const Vec3 d = q.position - pose.position;
                const cplx phase = std::exp(-kJ * (k * (sinT * d.x + cosT * d.z)));  // e^{-j k.x}
                average += q.weight * phase;
            }
            const double exact = 2.0 * radiation::besselJ1(x) / x;
            worstDb = std::max(worstDb, std::abs(toDb(average) - 20.0 * std::log10(exact)));
        }
    }
    INFO("worst deviation over ka sin(th) <= 2 [dB] = " << worstDb);
    REQUIRE(worstDb < 0.1);
}

// ---------------------------------------------------------------- capsule response (MODEL §10) ---------

TEST_CASE("Capsule: resonance gain is exact with the skirts disabled", "[mic]") {
    for (double gainDb : {-6.0, 4.0, 10.0}) {
        MicModel m;
        m.lowCornerHz = 0.0;   // no HP
        m.highCornerHz = 0.0;  // no LP
        m.resonanceHz = 6000.0;
        m.resonanceQ = 1.5;
        m.resonanceGainDb = gainDb;
        const cplx S = mic::capsuleResponse(m, m.resonanceHz);
        REQUIRE_THAT(toDb(S), WithinAbs(gainDb, 1e-9));
        REQUIRE_THAT(S.imag(), WithinAbs(0.0, 1e-12));  // the RBJ peak is real and positive at f_d
    }
}

TEST_CASE("Capsule: flat when peak and skirts are disabled, and S(0) = 0", "[mic]") {
    MicModel flat;
    flat.lowCornerHz = 0.0;
    flat.highCornerHz = 0.0;
    flat.resonanceGainDb = 0.0;
    for (double f : {20.0, 1000.0, 6000.0, 20000.0}) {
        REQUIRE(mic::capsuleResponse(flat, f) == cplx{1.0, 0.0});
    }
    REQUIRE(std::abs(mic::capsuleResponse(flat, 0.0)) == 0.0);

    const MicModel defaults{};
    REQUIRE(std::abs(mic::capsuleResponse(defaults, 0.0)) == 0.0);

    MicModel noHp = flat;
    noHp.resonanceGainDb = 4.0;  // peak on, HP off: the header still forces S(0) = 0
    REQUIRE(std::abs(mic::capsuleResponse(noHp, 0.0)) == 0.0);
}

TEST_CASE("Capsule: -3 dB at each second-order corner", "[mic]") {
    const double minus3 = 20.0 * std::log10(1.0 / std::numbers::sqrt2);  // Q = 1/sqrt(2): |H(j w0)| = Q
    MicModel hp;
    hp.resonanceGainDb = 0.0;
    hp.highCornerHz = 0.0;
    hp.lowCornerHz = 50.0;
    REQUIRE_THAT(toDb(mic::capsuleResponse(hp, 50.0)), WithinAbs(minus3, 1e-9));

    MicModel lp;
    lp.resonanceGainDb = 0.0;
    lp.lowCornerHz = 0.0;
    lp.highCornerHz = 15000.0;
    REQUIRE_THAT(toDb(mic::capsuleResponse(lp, 15000.0)), WithinAbs(minus3, 1e-9));
}

TEST_CASE("Capsule: HP2 and LP2 magnitudes follow the Butterworth law", "[mic]") {
    // With Q = 1/sqrt(2) and x = f/f_corner: |HP2|^2 = x^4/(1+x^4) and |LP2|^2 = 1/(1+x^4). This is checked
    // against the closed form, not against the complex expression the implementation uses.
    MicModel m;
    m.resonanceGainDb = 0.0;
    m.lowCornerHz = 50.0;
    m.highCornerHz = 15000.0;
    for (double f : {5.0, 20.0, 50.0, 200.0, 1000.0, 6000.0, 15000.0, 20000.0}) {
        const double xl = f / 50.0, xh = f / 15000.0;
        const double hp = xl * xl / std::sqrt(1.0 + xl * xl * xl * xl);
        const double lp = 1.0 / std::sqrt(1.0 + xh * xh * xh * xh);
        REQUIRE_THAT(std::abs(mic::capsuleResponse(m, f)), WithinRel(hp * lp, 1e-12));
    }
}

TEST_CASE("Capsule: RBJ peaking section follows its magnitude law", "[mic]") {
    // RBJ analog peak, A = 10^(G/40): |H|^2 = [d^2 + (A w0 w/Q)^2] / [d^2 + (w0 w/(A Q))^2], d = w0^2 - w^2.
    MicModel m;
    m.lowCornerHz = 0.0;
    m.highCornerHz = 0.0;
    m.resonanceHz = 6000.0;
    m.resonanceQ = 1.5;
    m.resonanceGainDb = 4.0;
    const double A = std::pow(10.0, 4.0 / 40.0);
    const double w0 = kTwoPi * 6000.0, Q = 1.5;
    for (double f : {100.0, 1000.0, 4000.0, 5500.0, 6000.0, 6500.0, 9000.0, 15000.0, 20000.0}) {
        const double w = kTwoPi * f;
        const double d = w0 * w0 - w * w;
        const double up = A * w0 * w / Q;
        const double down = w0 * w / (A * Q);
        const double magnitude = std::sqrt((d * d + up * up) / (d * d + down * down));
        REQUIRE_THAT(std::abs(mic::capsuleResponse(m, f)), WithinRel(magnitude, 1e-12));
    }
}

TEST_CASE("Capsule: default sections multiply: |S| = |HP2| |peak| |LP2|", "[mic]") {
    const MicModel m{};  // HP 50 Hz, peak 6 kHz / Q 1.5 / +4 dB, LP 15 kHz
    const double A = std::pow(10.0, m.resonanceGainDb / 40.0);
    const double w0 = kTwoPi * m.resonanceHz, Q = m.resonanceQ;
    for (double f : {20.0, 200.0, 2500.0, 6000.0, 9000.0, 16000.0}) {
        const double w = kTwoPi * f;
        const double xl = f / m.lowCornerHz, xh = f / m.highCornerHz;
        const double hp = xl * xl / std::sqrt(1.0 + xl * xl * xl * xl);
        const double lp = 1.0 / std::sqrt(1.0 + xh * xh * xh * xh);
        const double d = w0 * w0 - w * w;
        const double up = A * w0 * w / Q, down = w0 * w / (A * Q);
        const double peak = std::sqrt((d * d + up * up) / (d * d + down * down));
        REQUIRE_THAT(std::abs(mic::capsuleResponse(m, f)), WithinRel(hp * peak * lp, 1e-12));
    }
}

// ---------------------------------------------------------------- first-order pattern (MODEL §10) ------

TEST_CASE("Pattern: first-order response to a plane wave is alpha + (1 - alpha) cos(theta)", "[mic]") {
    // A plane wave from the unit direction s (mic -> source) has p = e^{+jk s.x} and grad p = jk s p. Then
    // (1/jk) m.grad p = (m.s) p = cos(theta) p, with theta measured from the axis m (MODEL §8.2, §10).
    // This checks the sign convention of the gradient term independently of the spherical-wave formula.
    const MicConfig cfg{};  // untilted: the axis is -z, so the wave sources sit around it
    const auto pose = mic::computePose(cfg, Vec3{}, 0.0);
    const cplx p{1.0, 0.0};  // field at the capsule (amplitude irrelevant)
    for (double deg : {0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0}) {
        const double th = deg * kDeg;
        const Vec3 s{std::sin(th), 0.0, -std::cos(th)};
        const cplx g = pose.axis.dot(s) * p;
        for (double alpha : {0.0, 0.25, 0.5, 1.0}) {
            MicModel m;
            m.pattern = alpha;
            const cplx expected = (alpha + (1.0 - alpha) * std::cos(th)) * p;
            REQUIRE(std::abs(mic::combine(m, p, g) - expected) < 1e-12);
        }
    }
}

// ---------------------------------------------------------------- MODEL §16 test 4 -----------------------

TEST_CASE("Proximity effect matches the point-source gradient (MODEL 16 test 4)",
          "[mic][validation][test4]") {
    const Air air = makeAir(20.0);
    const double dbTol = 0.1;
    const double gradTol = 1e-5;
    const int nf = 256;  // log-spaced, 20 Hz to 20 kHz

    MicModel figure8;
    figure8.pattern = 0.0;  // alpha = 0
    MicModel cardioid;
    cardioid.pattern = 0.5;  // alpha = 0.5

    for (double r : {0.01, 0.05, 0.10, 0.30}) {
        // Point source at the origin; the mic sits r away on +z and its axis points back at the source.
        MicConfig cfg;
        cfg.distance = r;
        const mic::Pose pose = mic::computePose(cfg, Vec3{0.0, 0.0, 0.0}, 0.0);
        // Same construction as the engine, with a zero capsule radius: a single quadrature point of weight 1.
        const auto quad = mic::diaphragmQuadrature(pose, 0.0);
        REQUIRE(quad.size() == 1u);
        const Vec3 x = quad[0].position;
        const double R = x.norm();
        REQUIRE_THAT(R, WithinAbs(r, 1e-15));
        const Vec3 Rhat = x * (1.0 / R);
        REQUIRE((pose.axis + Rhat).norm() < 1e-12);  // m = -R: the mic faces the source

        double worstGradRel = 0.0, worstFig8Db = 0.0, worstCardDb = 0.0;
        for (int i = 0; i < nf; ++i) {
            const double f = 20.0 * std::pow(1000.0, static_cast<double>(i) / static_cast<double>(nf - 1));
            const double k = kTwoPi * f / air.c;
            const double kr = k * R;

            const cplx p = monopole(k, R);
            // MODEL §8.2: (1/jk) m.grad p = -p (1 + 1/(jkR)) (m.Rhat).
            const double mDotR = pose.axis.dot(Rhat);
            const cplx g = -p * (1.0 + 1.0 / (kJ * kr)) * mDotR;

            // Independent check of that formula: central difference of the monopole along m at step 1e-6 R.
            const double h = 1e-6 * R;
            const Vec3 xp = x + pose.axis * h;
            const Vec3 xm = x - pose.axis * h;
            const double alongStep = (xp - xm).dot(pose.axis);  // = 2h
            const cplx dpAlong = (monopole(k, xp.norm()) - monopole(k, xm.norm())) / alongStep;
            const cplx gFD = dpAlong / (kJ * k);
            worstGradRel = std::max(worstGradRel, std::abs(gFD - g) / std::abs(g));

            // Pattern combination of the (single-point) quadrature field, against MODEL §16 test 4.
            const cplx gFig8 = mic::combine(figure8, p, g);
            const cplx gCard = mic::combine(cardioid, p, g);
            const double refFig8 = std::sqrt(1.0 + 1.0 / (kr * kr));
            const double refCard = std::abs(0.5 + 0.5 * (1.0 + 1.0 / (kJ * kr)));
            worstFig8Db = std::max(worstFig8Db, std::abs(20.0 * std::log10(std::abs(gFig8 / p) / refFig8)));
            worstCardDb = std::max(worstCardDb, std::abs(20.0 * std::log10(std::abs(gCard / p) / refCard)));
        }
        INFO("mic distance r = " << r << " m; worst figure-8 " << worstFig8Db << " dB, cardioid "
                                 << worstCardDb << " dB, gradient rel. error " << worstGradRel);
        REQUIRE(worstGradRel < gradTol);
        REQUIRE(worstFig8Db < dbTol);
        REQUIRE(worstCardDb < dbTol);
    }
}
