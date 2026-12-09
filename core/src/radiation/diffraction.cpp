// Cabinet edge diffraction (MODEL.md §8.4, §8.5): Biot–Tolstoy–Medwin (BTM) edge-source model, Svensson,
// Fred & Vanderkooy (1999, JASA 106(5)), evaluated as delay histograms.
//
// β (MODEL §8.4) is frequency independent, so every edge integral is a sum of impulses at delays
// τ = (m+l)/c. Each impulse is placed with a Kaiser-windowed-sinc fractional-delay kernel at 2× the grid
// rate (the same band-limited scheme as MODEL §8.1) and the spectrum is one real FFT per histogram,
// read on the grid bins k = 0..nfft/2. Convention e^{+jωt}: an impulse at delay τ has spectrum e^{−jωτ}.
// The histograms are circular with length 2·nfft; a delay that wraps lands on the same grid bins, since
// e^{−jω_k τ} is periodic in τ with period nfft/fs, so wrapping adds no error to the spectrum.
#include "boxwright/radiation/diffraction.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

#include "boxwright/math/fft.hpp"

namespace bw::radiation {
namespace {

// ---------------------------------------------------------------- discretisation parameters (not physics)
// Fractional-delay kernel: Kaiser window of half-width kHalfTaps at 2× the grid rate. The taps used are
// ±(kHalfTaps + 1), so the truncated kernel is continuous (its sinc vanishes at the window edge, see kernelTap).
// With the internal Nyquist at fs and the grid band ending at fs/2, the Kaiser transition band lies above the grid
// band. This kernel does not band-limit the grid IR at fs/2: the spectrum is cut there, which leaves precursor
// ringing (see the [rear] causality check in the test file).
constexpr int kHalfTaps = 16;
// Kaiser β = 0.1102·(A − 8.7) for an 80 dB stop-band (Kaiser 1974).
constexpr double kKaiserBeta = 7.857;
// Automatic edge step: λ_min/4 at fs/2, floored at 2 mm (MODEL §8.4 / DiffractionOptions).
constexpr double kMinAutoEdgeStep = 0.002;
// Second-order (rear) cost is ∝ points², so each edge carries at most this many points (MODEL §8.5).
constexpr int kRearPointsPerEdge = 32;
// Tolerance for angles of points that lie on a face (θ computed from atan2 can land at −ε instead of 0).
constexpr double kAngleEps = 1e-9;
// Physical normalisation of the BTM edge source. MODEL §8.4 as written (prefactor −ν/4π) gives, in its
// stationary-phase limit, exactly 4π × Keller's GTD wedge coefficient, with both referred to a unit free monopole
// e^{−jkR}/(4πR) (MODEL §8.1). The extra 1/(4π) here restores that free-field convention. It deviates from the
// literal §8.4 prefactor and is checked independently against Keller's coefficient (test [analytic][gtd]).
constexpr double kFreeFieldSourceNorm = 1.0 / (4.0 * kPi);

// Reciprocal tables for the power series below, tabulated at compile time so the series loops multiply instead of
// dividing (the taps and the bins dominate the cost). Entries k < 64 cover every series used here: the I0 series
// converges in ~20 terms for x ≤ β, the J1 series in ~36 terms for |x| ≤ 16.
template <int Offset>
struct ReciprocalProduct {
    double v[64];  // v[k] = 1 / (k·(k + Offset))
    constexpr ReciprocalProduct() : v{} {
        for (int k = 1; k < 64; ++k) v[k] = 1.0 / (static_cast<double>(k) * static_cast<double>(k + Offset));
    }
};
constexpr ReciprocalProduct<0> kInvSquare{};   // 1/k²       (I0 series)
constexpr ReciprocalProduct<1> kInvProduct{};  // 1/(k(k+1)) (J1 series)

// Modified Bessel I0 by its power series (x ≤ β here, so the series converges in ~20 terms).
double besselI0(double x) {
    double sum = 1.0, term = 1.0;
    const double q = 0.25 * x * x;
    for (int k = 1; k < 64; ++k) {
        term *= q * kInvSquare.v[k];
        sum += term;
        if (term < 1e-17 * sum) break;
    }
    return sum;
}

// Taps of the band-limited fractional-delay kernel of one impulse, j = −(kHalfTaps + 1) … kHalfTaps + 1 (internal-rate
// samples): tap_j = sinc(u)·Kaiser(u)/I0(β) at u = j − frac. The window half-width is kHalfTaps + 1 so the outermost tap
// (|u| ≤ kHalfTaps + ½) lies inside it. Since sin(π(j − frac)) = −(−1)^j sin(π frac), the caller passes sPi = sin(π frac).
// The Kaiser I0 series of all taps runs in lock step over a fixed number of terms (no data-dependent exits, so the loops
// vectorise). This returns the same doubles as the early-exit besselI0 for every tap: for arguments x ≤ kKaiserBeta the
// early-exit series has stopped by about the 22nd term, and every later term is below 1e-17 of the sum, under half an ulp,
// so adding them changes nothing. A tap with arg ≤ 0 lies outside the window and is exactly zero.
constexpr int kSeriesTerms = 24;
constexpr int kTapCount = 2 * (kHalfTaps + 1) + 1;

void kernelTaps(double frac, double sPi, double i0Beta, double (&out)[kTapCount]) {
    constexpr double kWindowHalf = kHalfTaps + 1.0;
    double q[kTapCount], sum[kTapCount], term[kTapCount], sinc[kTapCount];
    for (int t = 0; t < kTapCount; ++t) {
        const int j = t - (kHalfTaps + 1);
        const double u = static_cast<double>(j) - frac;
        const double x = u / kWindowHalf;
        const double arg = 1.0 - x * x;
        const double xi = kKaiserBeta * std::sqrt(arg > 0.0 ? arg : 0.0);  // the series argument of besselI0
        q[t] = 0.25 * xi * xi;
        sum[t] = 1.0;
        term[t] = 1.0;
        sinc[t] = 1.0;
        if (std::abs(u) >= 1e-12) sinc[t] = (((j & 1) == 0) ? -sPi : sPi) / (kPi * u);
    }
    for (int k = 1; k <= kSeriesTerms; ++k) {
        const double inv = kInvSquare.v[k];
        for (int t = 0; t < kTapCount; ++t) {
            term[t] *= q[t] * inv;
            sum[t] += term[t];
        }
    }
    for (int t = 0; t < kTapCount; ++t) {
        const int j = t - (kHalfTaps + 1);
        const double u = static_cast<double>(j) - frac;
        const double x = u / kWindowHalf;
        const double arg = 1.0 - x * x;
        out[t] = arg > 0.0 ? sinc[t] * sum[t] / i0Beta : 0.0;
    }
}

int cellCount(double length, double step) {
    return std::max(1, static_cast<int>(std::ceil(length / step)));
}

// Automatic step λ_min/4 at fs/2 (= c/(2·fs)), floored at 2 mm. An explicit maxEdgeStep > 0 is used as given.
// Nyquist-in-z argument: the edge-point phase e^{−jk(m+l)} changes by at most 2k·Δz per step, so Δz = λ/4 at
// fs/2 keeps the uniform sum free of images inside the grid band (MODEL §8.4). It depends on the sample rate only.
double edgeStep(double sampleRate, const Air& air, const DiffractionOptions& opt) {
    if (opt.maxEdgeStep > 0.0) return opt.maxEdgeStep;
    const double lambdaMin = air.c / (0.5 * sampleRate);
    return std::max(0.25 * lambdaMin, kMinAutoEdgeStep);
}

// J1 at every grid bin for the grazing directivity (MODEL §6.2, §8.4). For |x| ≤ 16 the power series
// Σ(−1)^m (x/2)^{2m+1}/(m!(m+1)!) has largest term ≈ 2·10⁵, i.e. absolute rounding ≈ 1e-10 at the top of the range
// and far less at the low bins. Above 16 the periodic trapezoid rule on J1(x) = (1/2π)∫₀^{2π} cos(θ − x sinθ) dθ
// with N = ⌈1.5|x|⌉ + 30 nodes: the aliasing error is J_{N−1}(x) plus smaller aliases, below 1e-13 for these N
// (Debye bound). The node angles and their sines depend only on N, so they are tabulated once per N and shared by
// all bins with that N. The directivity is checked against radiation::besselJ1 in test [directivity].
class BesselJ1 {
public:
    double operator()(double x) {
        const double ax = std::abs(x);
        if (ax <= 16.0) {
            const double h = 0.5 * x, q = -h * h;
            double term = h, sum = h;
            for (int m = 1; m < 64; ++m) {
                term *= q * kInvProduct.v[m];
                sum += term;
                if (std::abs(term) < 1e-18) break;
            }
            return sum;
        }
        const auto N = static_cast<std::size_t>(std::ceil(1.5 * ax)) + 30;
        if (theta_.size() <= N) {
            theta_.resize(N + 1);
            sinTheta_.resize(N + 1);
        }
        if (theta_[N].empty()) {
            theta_[N].resize(N);
            sinTheta_[N].resize(N);
            for (std::size_t i = 0; i < N; ++i) {
                const double th = kTwoPi * static_cast<double>(i) / static_cast<double>(N);
                theta_[N][i] = th;
                sinTheta_[N][i] = std::sin(th);
            }
        }
        const std::vector<double>& th = theta_[N];
        const std::vector<double>& sn = sinTheta_[N];
        double s = 0.0;
        for (std::size_t i = 0; i < N; ++i) s += std::cos(th[i] - x * sn[i]);
        return s / static_cast<double>(N);
    }

private:
    std::vector<std::vector<double>> theta_, sinTheta_;
};

// Grazing directivity of a baffled piston of radius a (MODEL §6.2, §8.4): 2J1(ka)/(ka), → 1 as ka → 0.
double grazingDirectivity(double x, BesselJ1& j1) { return x < 1e-8 ? 1.0 : 2.0 * j1(x) / x; }

// ---------------------------------------------------------------- edge geometry -------------------------
// Local frame of one wedge (MODEL §8.4). inA is the unit in-face direction of face A that starts at the edge (⊥ edge),
// and side = n_A is the air-side normal of face A, which is the sweep direction at θ = 0⁺. The exterior angle is measured
// from inA through side. For a right-angle box edge (θ_W = 3π/2, perpendicular faces) inA = −n_B exactly, as before. A general
// wedge (the hinge and top edge of the slanted box, §5.6.6(b)) has the ray of face B at cosθ_W·inA + sinθ_W·n_A, and n_B ⊥ that
// ray, which gives inA = (n_B + cosθ_W·n_A)/sinθ_W.
struct EdgeFrame {
    Vec3 origin, dir;        // edge start, unit direction along the edge
    Vec3 inA, side;          // unit in-face direction of face A and air-side normal of face A, ⊥ edge, mutually ⊥
    double length = 0.0;
    double nu = 0.0;         // ν = π/θ_W (MODEL §8.4)
};

EdgeFrame makeFrame(const Wedge& w) {
    EdgeFrame f;
    const Vec3 d = w.end - w.start;
    f.length = d.norm();
    f.dir = d * (1.0 / f.length);
    f.origin = w.start;
    f.side = w.faceNormalA;
    if (w.faceNormalA.dot(w.faceNormalB) == 0.0) {
        f.inA = w.faceNormalB * -1.0;  // perpendicular faces: exact box form
    } else {
        const double c = std::cos(w.exteriorAngle), s = std::sin(w.exteriorAngle);
        f.inA = (w.faceNormalB + w.faceNormalA * c) * (1.0 / s);
    }
    f.nu = kPi / w.exteriorAngle;
    return f;
}

// Position of a point relative to an edge (MODEL §8.4 notation): z along the edge from its start, r the
// perpendicular distance from the edge line, θ the exterior angle measured from face A through the
// exterior region (0 on face A, θ_W on face B; the solid box lies at θ ∈ (θ_W, 2π)).
struct EdgeCoords {
    double z = 0.0, r = 0.0, theta = 0.0;
};

EdgeCoords locate(const EdgeFrame& f, const Vec3& q) {
    const Vec3 w = q - f.origin;
    const double X = w.dot(f.inA);
    const double Y = w.dot(f.side);  // the box form −w·inB of the old frame, bit for bit (inB = −n_A)
    double th = std::atan2(Y, X);
    if (th < 0.0) th = (th > -kAngleEps) ? 0.0 : th + kTwoPi;
    return {w.dot(f.dir), std::hypot(X, Y), th};
}

// The four terms of β: sin(ν(π±θ_S±θ_R)) and cos(ν(π±θ_S±θ_R)). Fixed per (edge, source, receiver).
struct AngleTerms {
    double s[4] = {0, 0, 0, 0};
    double c[4] = {0, 0, 0, 0};
};

AngleTerms makeAngleTerms(double nu, double thS, double thR) {
    const double a[4] = {kPi + thS + thR, kPi + thS - thR, kPi - thS + thR, kPi - thS - thR};
    AngleTerms t;
    for (int i = 0; i < 4; ++i) {
        t.s[i] = std::sin(nu * a[i]);
        t.c[i] = std::cos(nu * a[i]);
    }
    return t;
}

// β(z) of MODEL §8.4 at one point of an edge. m = |source − edge point|, l = |edge point − receiver|,
// dS = z − z_S and dR = z − z_R (along-edge offsets), rS, rR perpendicular distances of source / receiver.
//   η = arccosh[(m l + dS·dR)/(rS rR)],  β = Σ_{±±} sin(ν(π±θS±θR)) / (cosh(νη) − cos(ν(π±θS±θR))).
double betaAt(double nu, const AngleTerms& t, double m, double l, double dS, double dR, double rS, double rR) {
    double A = (m * l + dS * dR) / (rS * rR);
    if (A < 1.0) A = 1.0;  // rounding guard: arccosh domain
    const double ch = std::cosh(nu * std::acosh(A));
    double beta = 0.0;
    for (int i = 0; i < 4; ++i) beta += t.s[i] / (ch - t.c[i]);
    return beta;
}

// Real FFT of one time-domain sequence on a grid of nfft points. Element i of `seq` is the absolute internal sample
// base + i; it goes to sample m mod 2·nfft of the internal buffer, so the grid-independent sequence is folded onto the
// grid. The DFT of the folded buffer is the DTFT of the unfolded sequence at the grid frequencies (e^{−j2πk(m+2nfft)/2nfft}
// = e^{−j2πkm/2nfft}), so folding is exact. The internal FFT of length 2·nfft has the grid's bin spacing; bins k = 0..nfft/2.
void foldTransform(const std::vector<double>& seq, long long base, std::size_t n, std::size_t nBins, std::vector<cplx>& out) {
    std::vector<double> buf(n, 0.0);
    const auto N = static_cast<long long>(n);
    for (std::size_t i = 0; i < seq.size(); ++i) {
        long long m = (base + static_cast<long long>(i)) % N;
        if (m < 0) m += N;
        buf[static_cast<std::size_t>(m)] += seq[i];
    }
    std::vector<cplx> X;
    fft::rfft(buf, X);
    out.assign(X.begin(), X.begin() + static_cast<std::ptrdiff_t>(nBins));
}

// Adds one front edge's first-order BTM contribution (MODEL §8.4) for source S and field point fp, scaled by the weight
// of the field point (the capsule quadrature weight in the summed form; 1 for a single point).
// Weight per edge point: w = −(ν/4π) β Δz/(m l), delay (m+l)/c. The integration runs over the whole edge
// with the midpoint rule on uniform cells; the integrand is smooth (its only structure, the earliest-arrival
// point where τ is stationary, gives an integrable 1/√(t−τ*) onset that the z-sum resolves without
// refinement; see the convergence test).
// The impulses go to the sequences P, A, B of EdgeDiffractionSum::Impl (see the Impl comment below).
template <class Acc>
void accumulateFrontEdge(const Wedge& w, const Vec3& source, const FieldPoint& fp, double step, double c, double weight,
                         Acc& H) {
    const EdgeFrame f = makeFrame(w);
    const EdgeCoords cs = locate(f, source);
    const EdgeCoords cr = locate(f, fp.position);
    const AngleTerms t = makeAngleTerms(f.nu, cs.theta, cr.theta);
    const int n = cellCount(f.length, step);
    const double dz = f.length / n;
    for (int i = 0; i < n; ++i) {
        const double z = (i + 0.5) * dz;
        const double dS = z - cs.z;
        const double dR = z - cr.z;
        const double m = std::sqrt(cs.r * cs.r + dS * dS);
        const double l = std::sqrt(cr.r * cr.r + dR * dR);
        const double beta = betaAt(f.nu, t, m, l, dS, dR, cs.r, cr.r);
        const double wt = weight * (-(f.nu / (4.0 * kPi)) * kFreeFieldSourceNorm * beta * dz / (m * l));
        const Vec3 P = f.origin + f.dir * z;
        // Gradient approximation (MODEL §8.2 form): β is treated as independent of the receiver position, so
        // the receiver factor is that of a point at the edge point. Exact as kl → ∞.
        const double mdl = fp.axis.dot(fp.position - P) / l;  // m̂·l̂ with l̂ edge point → receiver
        H.add((m + l) / c, wt, -wt * mdl, -wt * mdl / l);
    }
}

// Second-order edge-to-edge term for a back edge (w1) and the parallel front edge (w2) on the same side face.
// Path: source S (on the back face) → edge 1 point Q1 → edge 2 point Q2 → field point R. Each diffraction is
// a first-order BTM kernel; the spreading 1/r12 between Q1 and Q2 is counted once, in the second kernel's
// m = r12 (stage 1 contributes only its emission 1/m_S, MODEL §8.5). Both stages have ν = π/θ_W and each
// carries −ν/4π, so the product carries (+)(ν/4π)². The source normalisation enters once here, not once per stage:
// per stage would put the rear level about 22 dB below the free monopole (open point, see the report). The factor
// ½ is the task specification's "standard ½ factor for both edges on the same plane face". It is not derived here
// and is checked only by the low-frequency rear level in test [rear]. `weight` scales the term as in accumulateFrontEdge.
template <class Acc>
void accumulateEdgePair(const Wedge& w1, const Wedge& w2, const Vec3& source, const FieldPoint& fp, double step,
                        double c, double weight, Acc& H) {
    const EdgeFrame g1 = makeFrame(w1);
    const EdgeFrame g2 = makeFrame(w2);
    const double nu = g1.nu;
    const int n1 = std::min(kRearPointsPerEdge, cellCount(g1.length, step));
    const int n2 = std::min(kRearPointsPerEdge, cellCount(g2.length, step));
    const double d1 = g1.length / n1;
    const double d2 = g2.length / n2;

    const EdgeCoords cS1 = locate(g1, source);      // source relative to edge 1
    const EdgeCoords cR2 = locate(g2, fp.position);  // field point relative to edge 2

    std::vector<Vec3> Q1(static_cast<std::size_t>(n1)), Q2(static_cast<std::size_t>(n2));
    std::vector<EdgeCoords> c1Q2(static_cast<std::size_t>(n2)), c2Q1(static_cast<std::size_t>(n1));
    std::vector<AngleTerms> t1(static_cast<std::size_t>(n2)), t2(static_cast<std::size_t>(n1));
    for (int j = 0; j < n2; ++j) {
        const auto js = static_cast<std::size_t>(j);
        Q2[js] = g2.origin + g2.dir * ((j + 0.5) * d2);
        c1Q2[js] = locate(g1, Q2[js]);
        t1[js] = makeAngleTerms(nu, cS1.theta, c1Q2[js].theta);
    }
    for (int i = 0; i < n1; ++i) {
        const auto is = static_cast<std::size_t>(i);
        Q1[is] = g1.origin + g1.dir * ((i + 0.5) * d1);
        c2Q1[is] = locate(g2, Q1[is]);
        t2[is] = makeAngleTerms(nu, c2Q1[is].theta, cR2.theta);
    }

    // Two BTM stages (ν/4π each); the source's free-field normalisation enters once.
    const double k0 = nu / (4.0 * kPi);
    for (int i = 0; i < n1; ++i) {
        const auto is = static_cast<std::size_t>(i);
        const double z1 = (i + 0.5) * d1;
        const double mS = (Q1[is] - source).norm();
        for (int j = 0; j < n2; ++j) {
            const auto js = static_cast<std::size_t>(j);
            const double z2 = (j + 0.5) * d2;
            const double r12 = (Q2[js] - Q1[is]).norm();
            const Vec3 toR = fp.position - Q2[js];
            const double l2 = toR.norm();
            // Stage 1 (edge 1): m = |S − Q1|, l = |Q1 − Q2| (receiver = Q2).
            const double beta1 = betaAt(nu, t1[js], mS, r12, z1 - cS1.z, z1 - c1Q2[js].z, cS1.r, c1Q2[js].r);
            // Stage 2 (edge 2): m = |Q1 − Q2| (source = Q1), l = |Q2 − R|.
            const double beta2 = betaAt(nu, t2[is], r12, l2, z2 - c2Q1[is].z, z2 - cR2.z, c2Q1[is].r, cR2.r);
            const double wt = weight * (0.5 * kFreeFieldSourceNorm * k0 * k0 * beta1 * beta2 * d1 * d2 / (mS * r12 * l2));
            const double mdl = fp.axis.dot(toR) / l2;
            H.add((mS + r12 + l2) / c, wt, -wt * mdl, -wt * mdl / l2);
        }
    }
}

// Writes pressure and gradient from the three spectra: p = jωρ0 G P, g = G (jωρ0 A + ρ0 c B).
// The gradient's (1/jk) = c/(jω) factor turns the B term into ρ0 c B, finite at ω → 0 (MODEL §8.2). G is the grazing
// directivity of MODEL §8.4: a function of frequency and aperture radius only, so it is evaluated once per bin for a
// whole sum of field points, not once per point.
void assembleSpectra(const std::vector<cplx>& P, const std::vector<cplx>& A, const std::vector<cplx>& B,
                     const FrequencyGrid& grid, const Air& air, double apertureRadius, std::vector<cplx>& pressure,
                     std::vector<cplx>& gradient) {
    const std::size_t nb = grid.numBins();
    pressure.assign(nb, cplx{});
    gradient.assign(nb, cplx{});
    BesselJ1 j1;
    for (std::size_t k = 0; k < nb; ++k) {
        const double w = grid.omega(k);
        const double G = apertureRadius > 0.0 ? grazingDirectivity(w * apertureRadius / air.c, j1) : 1.0;
        const cplx jw = kJ * (w * air.rho);  // jωρ0
        pressure[k] = G * (jw * P[k]);
        gradient[k] = G * (jw * A[k] + air.rhoC() * B[k]);
    }
}

} // namespace

// ---------------------------------------------------------------- summed edge terms ----------------------
// Time-domain state of EdgeDiffractionSum (MODEL §8.4, §8.5). Each impulse of a term deposits its kernel taps into three
// sequences: P (weights w → pressure transfer Σ w e^{−jωτ}), A (weights −w·(m̂·l̂), the gradient's leading term) and B
// (weights −w·(m̂·l̂)/l, the 1/(jkl) term, multiplied by c/(jω) per bin). The sequences are indexed by absolute internal
// sample (internal rate 2·fs) and hold nothing that depends on the grid: β is frequency independent (MODEL §8.4), so the
// deposits of every field point and capsule weight can be summed here and the grid applied once, on each pass.
struct EdgeDiffractionSum::Impl {
    Air air;
    double sampleRate = 0.0;
    double step = 0.0;     // edge cell size (MODEL §8.4): from the sample rate, air and options only
    double fsInt = 0.0;    // internal rate 2·fs
    double i0Beta = 0.0;   // I0(β) of the Kaiser window
    long long base = 0;    // absolute internal sample of element 0 of the sequences
    std::vector<double> p, a, b;
    bool hasFront = false, hasRear = false;

    // Makes the sequences cover the absolute internal samples [lo, hi] (zeros are added on either side as needed).
    void cover(long long lo, long long hi) {
        if (p.empty()) {
            base = lo;
            p.assign(static_cast<std::size_t>(hi - lo + 1), 0.0);
            a = p;
            b = p;
            return;
        }
        if (lo < base) {
            // Grow towards the front by at least the current length, so that impulses arriving earlier and earlier cost
            // O(log n) moves of the sequences rather than one move each. Zeros added at the front leave the sums unchanged.
            const long long grow = std::max(base - lo, static_cast<long long>(p.size()));
            const auto g = static_cast<std::size_t>(grow);
            p.insert(p.begin(), g, 0.0);
            a.insert(a.begin(), g, 0.0);
            b.insert(b.begin(), g, 0.0);
            base -= grow;
        }
        const auto need = static_cast<std::size_t>(hi - base + 1);
        if (need > p.size()) {
            p.resize(need, 0.0);
            a.resize(need, 0.0);
            b.resize(need, 0.0);
        }
    }

    // One impulse at delay tau (s) with weights (wp, wa, wb). The taps are the band-limited fractional-delay kernel
    // (kernelTaps, MODEL §8.1 scheme) at 2× the grid rate; taps j = ±(kHalfTaps + 1) keep the truncated kernel continuous.
    void add(double tau, double wp, double wa, double wb) {
        const double d = tau * fsInt;                        // delay in internal-rate samples
        const long long i0 = std::llround(d);
        const double frac = d - static_cast<double>(i0);
        const double sPi = std::sin(kPi * frac);  // shared by all taps of this impulse (see kernelTaps)
        cover(i0 - (kHalfTaps + 1), i0 + (kHalfTaps + 1));
        double tap[kTapCount];
        kernelTaps(frac, sPi, i0Beta, tap);
        for (int t = 0; t < kTapCount; ++t) {
            const auto q = static_cast<std::size_t>(i0 + (t - (kHalfTaps + 1)) - base);
            p[q] += wp * tap[t];
            a[q] += wa * tap[t];
            b[q] += wb * tap[t];
        }
    }
};

EdgeDiffractionSum::EdgeDiffractionSum(double sampleRate, const Air& air, const DiffractionOptions& opt)
    : impl_(std::make_unique<Impl>()) {
    if (!(sampleRate > 0.0)) throw std::invalid_argument("EdgeDiffractionSum: sampleRate must be positive");
    impl_->air = air;
    impl_->sampleRate = sampleRate;
    impl_->step = edgeStep(sampleRate, air, opt);
    impl_->fsInt = 2.0 * sampleRate;
    impl_->i0Beta = besselI0(kKaiserBeta);
}

EdgeDiffractionSum::~EdgeDiffractionSum() = default;
EdgeDiffractionSum::EdgeDiffractionSum(EdgeDiffractionSum&& other) noexcept = default;
EdgeDiffractionSum& EdgeDiffractionSum::operator=(EdgeDiffractionSum&& other) noexcept = default;

void EdgeDiffractionSum::addFrontEdges(const std::vector<Wedge>& edges, const Vec3& source, const FieldPoint& fp,
                                       double weight) {
    if (impl_->hasRear) throw std::logic_error("EdgeDiffractionSum: a front-edge term cannot be added to a rear sum");
    impl_->hasFront = true;
    for (const Wedge& w : edges) accumulateFrontEdge(w, source, fp, impl_->step, impl_->air.c, weight, *impl_);
}

void EdgeDiffractionSum::addFrontBox(const BoxShape& box, const Vec3& source, const FieldPoint& fp, double weight) {
    std::vector<Wedge> front;  // E1–E4
    for (const Wedge& w : boxEdges(box))
        if (w.start.z == 0.0 && w.end.z == 0.0) front.push_back(w);
    addFrontEdges(front, source, fp, weight);
}

void EdgeDiffractionSum::addRear(const BoxShape& box, const Vec3& source, const FieldPoint& fp, double weight) {
    if (impl_->hasFront) throw std::logic_error("EdgeDiffractionSum: the rear term cannot be added to a front-edge sum");
    impl_->hasRear = true;
    const std::vector<Wedge> edges = boxEdges(box);
    for (const Wedge& back : edges) {
        if (!(back.start.z == -box.depth && back.end.z == -box.depth)) continue;
        // The side face shared by this back edge: the face normal that is not ±z.
        const Vec3 side = std::abs(back.faceNormalA.z) < 0.5 ? back.faceNormalA : back.faceNormalB;
        for (const Wedge& front : edges) {
            if (!(front.start.z == 0.0 && front.end.z == 0.0)) continue;
            const bool onSameFace = front.faceNormalA.dot(side) > 0.5 || front.faceNormalB.dot(side) > 0.5;
            if (onSameFace) accumulateEdgePair(back, front, source, fp, impl_->step, impl_->air.c, weight, *impl_);
        }
    }
}

void EdgeDiffractionSum::spectra(const FrequencyGrid& grid, double apertureRadius, std::vector<cplx>& pressure,
                                 std::vector<cplx>& gradient) const {
    if (grid.sampleRate != impl_->sampleRate)
        throw std::invalid_argument("EdgeDiffractionSum::spectra: the grid's sample rate differs from the sum's");
    const std::size_t n = 2 * static_cast<std::size_t>(grid.nfft);
    const std::size_t nBins = grid.numBins();
    std::vector<cplx> P, A, B;
    foldTransform(impl_->p, impl_->base, n, nBins, P);
    foldTransform(impl_->a, impl_->base, n, nBins, A);
    foldTransform(impl_->b, impl_->base, n, nBins, B);
    assembleSpectra(P, A, B, grid, impl_->air, apertureRadius, pressure, gradient);
}

std::vector<Wedge> boxEdges(const BoxShape& box) {
    const double W = box.width, H = box.height, D = box.depth;
    const double theta = 1.5 * kPi;  // exterior angle of a 90° box edge (MODEL §8.4)
    const Vec3 fr{0, 0, 1}, bk{0, 0, -1}, bo{0, -1, 0}, to{0, 1, 0}, le{-1, 0, 0}, ri{1, 0, 0};
    return {
        // Front face z = 0 (normal +z): E1–E4.
        Wedge{Vec3{0, 0, 0}, Vec3{W, 0, 0}, fr, bo, theta},
        Wedge{Vec3{0, H, 0}, Vec3{W, H, 0}, fr, to, theta},
        Wedge{Vec3{0, 0, 0}, Vec3{0, H, 0}, fr, le, theta},
        Wedge{Vec3{W, 0, 0}, Vec3{W, H, 0}, fr, ri, theta},
        // Back face z = −D (normal −z): E5–E8.
        Wedge{Vec3{0, 0, -D}, Vec3{W, 0, -D}, bk, bo, theta},
        Wedge{Vec3{0, H, -D}, Vec3{W, H, -D}, bk, to, theta},
        Wedge{Vec3{0, 0, -D}, Vec3{0, H, -D}, bk, le, theta},
        Wedge{Vec3{W, 0, -D}, Vec3{W, H, -D}, bk, ri, theta},
        // Side edges joining back and front faces: E9–E12.
        Wedge{Vec3{0, 0, -D}, Vec3{0, 0, 0}, le, bo, theta},
        Wedge{Vec3{W, 0, -D}, Vec3{W, 0, 0}, ri, bo, theta},
        Wedge{Vec3{0, H, -D}, Vec3{0, H, 0}, le, to, theta},
        Wedge{Vec3{W, H, -D}, Vec3{W, H, 0}, ri, to, theta},
    };
}

// The single-point forms are one-term sums (weight 1): the same kernel, fold and grazing factor as the summed path.
void frontEdgeDiffraction(const std::vector<Wedge>& edges, const Vec3& source, double apertureRadius,
                          const FieldPoint& fp, const FrequencyGrid& grid, const Air& air, std::vector<cplx>& pressure,
                          std::vector<cplx>& gradient, const DiffractionOptions& opt) {
    EdgeDiffractionSum sum(grid.sampleRate, air, opt);
    sum.addFrontEdges(edges, source, fp, 1.0);
    sum.spectra(grid, apertureRadius, pressure, gradient);
}

void frontEdgeDiffraction(const BoxShape& box, const Vec3& source, double apertureRadius, const FieldPoint& fp,
                          const FrequencyGrid& grid, const Air& air, std::vector<cplx>& pressure,
                          std::vector<cplx>& gradient, const DiffractionOptions& opt) {
    EdgeDiffractionSum sum(grid.sampleRate, air, opt);
    sum.addFrontBox(box, source, fp, 1.0);
    sum.spectra(grid, apertureRadius, pressure, gradient);
}

std::vector<Wedge> slantedFrontEdges(double width, double height, double theta) {
    const double W = width, H = height;
    const double zTop = -0.5 * H * std::tan(theta);                 // front edge of the top, MODEL §5.6.1
    const Vec3 fr{0, 0, 1}, bo{0, -1, 0}, to{0, 1, 0}, le{-1, 0, 0}, ri{1, 0, 0};
    const Vec3 up{0, std::sin(theta), std::cos(theta)};             // n̂_u of the upper baffle, MODEL §5.6.1
    const double box = 1.5 * kPi;                                   // 90° box edges (MODEL §8.4)
    std::vector<Wedge> out = {
        Wedge{Vec3{0, 0, 0}, Vec3{W, 0, 0}, fr, bo, box},                  // bottom front
        Wedge{Vec3{0, 0, 0}, Vec3{0, 0.5 * H, 0}, fr, le, box},            // side, lower part, x = 0
        Wedge{Vec3{W, 0, 0}, Vec3{W, 0.5 * H, 0}, fr, ri, box},            // side, lower part, x = W
    };
    // Hinge (MODEL §8.4 table): a flat baffle at θ = 0 has no edge (β ≡ 0, row 30a), so it is omitted there.
    if (theta > 0.0) out.push_back(Wedge{Vec3{0, 0.5 * H, 0}, Vec3{W, 0.5 * H, 0}, fr, up, kPi + theta});
    out.push_back(Wedge{Vec3{0, 0.5 * H, 0}, Vec3{0, H, zTop}, up, le, box});       // side, upper part, x = 0
    out.push_back(Wedge{Vec3{W, 0.5 * H, 0}, Vec3{W, H, zTop}, up, ri, box});       // side, upper part, x = W
    out.push_back(Wedge{Vec3{0, H, zTop}, Vec3{W, H, zTop}, up, to, 1.5 * kPi - theta});  // top front
    return out;
}

double btmCoefficient(double nu, double thetaS, double thetaR, double eta) {
    // β of MODEL §8.4 with its four angle terms a = π ± θ_S ± θ_R; ch = cosh(νη) is common to them.
    const double a[4] = {kPi + thetaS + thetaR, kPi + thetaS - thetaR, kPi - thetaS + thetaR, kPi - thetaS - thetaR};
    const double ch = std::cosh(nu * eta);
    double beta = 0.0;
    for (const double ai : a) beta += std::sin(nu * ai) / (ch - std::cos(nu * ai));
    return beta;
}

void rearToFrontDiffraction(const BoxShape& box, const Vec3& source, const FieldPoint& fp,
                            const FrequencyGrid& grid, const Air& air, std::vector<cplx>& pressure,
                            std::vector<cplx>& gradient, const DiffractionOptions& opt) {
    EdgeDiffractionSum sum(grid.sampleRate, air, opt);
    sum.addRear(box, source, fp, 1.0);
    sum.spectra(grid, 0.0, pressure, gradient);  // point source: no piston directivity
}

} // namespace bw::radiation
