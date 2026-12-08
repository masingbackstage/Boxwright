// FrontPath: absolute anchors of the exact per-frequency solve (MODEL §4.2), kernel binding, accessors, the interior
// microphone operator and the front-cavity diagnostic (MODEL §4.4).
//
// Duct-mode counts (MODEL §4.2): one count per section, N_s = clamp(p_s + extraEvanescent, 3, Nmax), with p_s the
// propagating modes of that section at f_max (setSectionCounts). The counts do not depend on frequency.
//
// Anchors sit at f_j = j·Δf_a (absolute, independent of the grid). Every anchor is one exact solve with these counts,
// and a single anchor set covers the whole band: no bin sees a count change, so the kernel never straddles a jump.
// (An earlier version split the band at each duct cutoff; the exact solution jumped there, 3.8 dB in T00 between
// adjacent bins at 6381 Hz on the default cabinet, and no interpolant reproduces a jump.)
//
// Bins are interpolated with a Kaiser-windowed sinc of L taps (MODEL §4.2 names a complex cubic; a cubic's replica at
// ±1/Δf_a is −41 dB, which breaks the −80 dB image bound of §4.2, so a windowed sinc is used; see kaiserSinc). The kernel
// reproduces every anchor exactly. The transit delay τ_s = (z_ap − z_flat)/c is removed before interpolation and
// restored per bin, so the kernel sees a time-compact function.
//
// DC: the front load vanishes at DC (mass-like, Zf ∝ jω, MODEL §4.4). The aperture transfer does not vanish: a
// rigid cone displaces S_d per unit velocity, so T(0) is the finite limit. It is taken as Re T(f_lo) with
// f_lo = 1 Hz. T is real at DC for the incompressible duct, and a zero forced at DC would leave a 1/t tail in the
// impulse response (measured: about −40 dB in 5–80 ms).
#include "impl.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace bw::waveguide {

namespace {

// Frequency at which the DC limit of the aperture transfer is evaluated (numerical choice, see header).
constexpr double kLowFrequencyHz = 1.0;

// Modified Bessel I0(x), power series (deterministic, converges for the β used here).
double besselI0(double x) {
    double sum = 1.0, term = 1.0;
    const double q = 0.25 * x * x;
    for (int k = 1; k < 500; ++k) {
        term *= q / (static_cast<double>(k) * static_cast<double>(k));
        sum += term;
        if (term < 1e-17 * sum) break;
    }
    return sum;
}

// Kaiser-windowed sinc κ(x) for |x| < halfWidth (anchor units). κ(0) = 1 and κ(n) = 0 exactly at nonzero integers,
// so the interpolant reproduces every anchor. The window sets the replica level: |κ̃(1/Δf_a)| / |κ̃(0)| is −93 dB for
// L = 12, β = 8 (measured, see the image test), against −41 dB for a complex cubic (MODEL §4.2 image bound −80 dB).
double kaiserSinc(double x, double halfWidth, double beta, double i0Beta) {
    const double u = x / halfWidth;
    if (std::fabs(u) >= 1.0) return 0.0;
    if (x == std::nearbyint(x)) return x == 0.0 ? 1.0 : 0.0;
    const double sinc = std::sin(kPi * x) / (kPi * x);
    return sinc * besselI0(beta * std::sqrt(1.0 - u * u)) / i0Beta;
}

// MODEL §4.2 duct-mode count per section, frequency-independent: N_s = clamp(p_s + extraEvanescent, 3, Nmax), where p_s
// is the number of propagating modes of section s at f_max (α_m < k_max·R_s; α_0 = 0 always propagates). The counts
// are then made non-decreasing toward the aperture by a sweep from the aperture to the cap, N_s = min(N_s, N_{s+1}), so
// that every junction has back count ≤ front count. Natural counts grow with radius, so on an expanding stair the sweep
// changes nothing. At a contracting step the wide back section keeps no more modes than its narrow front neighbour;
// that is the one approximation of this rule (the default cabinet has no contracting step).
void setSectionCounts(FrontPath::Impl& I, double fMax) {
    const int S = static_cast<int>(I.wall.sections.size());
    const double kMax = kTwoPi * fMax / I.air.c;
    I.secN.assign(static_cast<std::size_t>(S), 0);
    for (int s = 0; s < S; ++s) {
        const double x = kMax * I.wall.sections[static_cast<std::size_t>(s)].R;
        int prop = 0;
        for (int m = 0; m < I.Nmax; ++m) {
            if (I.alpha[static_cast<std::size_t>(m)] < x) ++prop;
        }
        I.secN[static_cast<std::size_t>(s)] = modeCount(prop, I.opt.extraEvanescent, I.Nmax);
    }
    for (int s = S - 2; s >= 0; --s) {
        const std::size_t si = static_cast<std::size_t>(s);
        I.secN[si] = std::min(I.secN[si], I.secN[si + 1]);
    }
}

// Kernel interpolation at bin k of an anchor series A (zf or t): Σ_t w_t·A[j_t], where a negative index takes the
// conjugate of A[−j] (Hermitian symmetry X(−f) = X(f)* of real impulse responses, MODEL §4.2).
CMat interpolate(const std::vector<CMat>& A, const FrontPath::Impl& I, std::size_t k) {
    const std::size_t L = static_cast<std::size_t>(I.taps);
    CMat acc = CMat::Zero(A[0].rows(), A[0].cols());
    for (std::size_t t = 0; t < L; ++t) {
        const double wt = I.tapW[k * L + t];
        if (wt == 0.0) continue;
        const int j = I.tap0[k] + static_cast<int>(t);
        if (j >= 0) {
            acc += wt * A[static_cast<std::size_t>(j)];
        } else {
            acc += wt * A[static_cast<std::size_t>(-j)].conjugate();
        }
    }
    return acc;
}

// Kernel interpolation of one scalar entry (p, q) of an anchor series at bin k.
cplx interpolateEntry(const std::vector<CMat>& A, const FrontPath::Impl& I, std::size_t k, Eigen::Index p,
                      Eigen::Index q) {
    const std::size_t L = static_cast<std::size_t>(I.taps);
    cplx acc{};
    for (std::size_t t = 0; t < L; ++t) {
        const double wt = I.tapW[k * L + t];
        if (wt == 0.0) continue;
        const int j = I.tap0[k] + static_cast<int>(t);
        const cplx v = j >= 0 ? A[static_cast<std::size_t>(j)](p, q)
                              : std::conj(A[static_cast<std::size_t>(-j)](p, q));
        acc += wt * v;
    }
    return acc;
}

// Exact solves at every anchor j = 0…anchorMax (MODEL §4.2). The DC anchor is the front-load zero and the aperture
// limit Re T(f_lo); the others carry the transit-delay removal e^{+jω_j τ_s}.
void computeAnchors(FrontPath::Impl& I) {
    const Eigen::Index M = static_cast<Eigen::Index>(I.M);
    const Eigen::Index Nap = static_cast<Eigen::Index>(I.secN.back());
    const std::size_t NA = static_cast<std::size_t>(I.anchorMax) + 1;
    I.zf.assign(NA, CMat::Zero(M, M));
    I.t.assign(NA, CMat::Zero(Nap, M));
    if (M == 0) return;
    // Anchor j writes only zf[j] and t[j] and reads only the immutable setup (I is not modified by solveAtOmega), so the
    // anchors are independent: any executor gives the same values (WaveguideOptions::parallelFor).
    const auto solveAnchor = [&I](int j) {
        const std::size_t ji = static_cast<std::size_t>(j);
        if (j == 0) {
            BinSolution lo;
            solveAtOmega(I, kTwoPi * kLowFrequencyHz, lo, nullptr, true);
            I.t[ji] = lo.T.real().cast<cplx>();
            return;
        }
        const double omega = kTwoPi * I.anchorHz * static_cast<double>(j);
        BinSolution st;
        solveAtOmega(I, omega, st, nullptr, true);
        const cplx rot = std::exp(kJ * (omega * I.tauS));
        I.zf[ji] = st.Zf * rot;
        I.t[ji] = st.T * rot;
    };
    if (I.opt.parallelFor) {
        I.opt.parallelFor(I.anchorMax + 1, solveAnchor);
    } else {
        for (int j = 0; j <= I.anchorMax; ++j) solveAnchor(j);
    }
}

// MODEL §4.4 front-cavity resonance: lowest frequency where Im Z^f_00 crosses from mass-like (+) to compliance-like
// (−), by linear interpolation between bins (on the bound grid, restored to the physical delay). 0 if none in band.
double cavityResonance(const FrontPath::Impl& I) {
    if (I.M < 1 || !I.bound) return 0.0;
    const std::size_t nb = I.grid.numBins();
    double prevIm = 0.0, prevF = 0.0;
    bool have = false;
    for (std::size_t k = 1; k < nb; ++k) {
        const cplx z = interpolateEntry(I.zf, I, k, 0, 0) * std::exp(-kJ * (I.grid.omega(k) * I.tauS));
        const double im = z.imag();
        const double f = I.grid.frequency(k);
        if (have && prevIm > 0.0 && im <= 0.0) {
            const double t = prevIm / (prevIm - im);
            return prevF + t * (f - prevF);
        }
        prevIm = im;
        prevF = f;
        have = true;
    }
    return 0.0;
}

}  // namespace

FrontPath::FrontPath(const CabinetConfig& c, int driverIndex, const structure::StructuralModes& modes,
                     double sampleRate, double fMax, const Air& air, const WaveguideOptions& opt)
    : impl_(std::make_unique<Impl>()) {
    Impl& I = *impl_;
    I.opt = opt;
    I.air = air;
    I.grid.sampleRate = sampleRate;
    I.M = static_cast<int>(modes.omega.size());
    // Duct modes: the Bessel-zero table holds kMaxZeroIndex+1 entries. maxModes is the cap; the MODEL §4.2 floor of 3
    // modes yields to it (maxModes = 1 is the single plane-mode reference used by the cylinder test).
    I.Nmax = std::clamp(opt.maxModes, 1, detail::kMaxZeroIndex + 1);
    const Mounting mounting = mountingOf(c, driverIndex);
    I.wall = buildWall(c, mounting, std::max(4, opt.sections));

    I.geom.mounting = mounting;
    I.geom.apertureZ = I.wall.apertureZ;
    I.geom.apertureRadius = I.wall.apertureR;
    I.geom.baffleFrontZ = I.wall.baffleFrontZ;
    for (const Section& s : I.wall.sections) {
        I.geom.sectionZ0.push_back(s.z0);
        I.geom.sectionZ1.push_back(s.z1);
        I.geom.sectionRadius.push_back(s.R);
    }

    I.alpha.resize(static_cast<std::size_t>(I.Nmax));
    I.J0alpha.resize(static_cast<std::size_t>(I.Nmax));
    for (int m = 0; m < I.Nmax; ++m) {
        const std::size_t i = static_cast<std::size_t>(m);
        I.alpha[i] = detail::besselJ1Zero(m);
        double j0 = 0.0, j1 = 0.0;
        detail::besselJ0J1(I.alpha[i], j0, j1);
        I.J0alpha[i] = j0;
    }

    setSectionCounts(I, fMax);
    buildPlanes(I, makeSamples(modes));

    I.anchorHz = opt.anchorSpacingHz > 0.0 ? opt.anchorSpacingHz : 20.0;
    int L = std::max(2, opt.kernelTaps);
    L += L % 2;  // even, so the window is centred between two anchors on average
    I.taps = L;
    I.beta = opt.kernelBeta;
    I.i0Beta = besselI0(I.beta);
    I.tauS = (I.wall.apertureZ - I.wall.flatZ) / air.c;
    I.anchorFmax = fMax;
    I.anchorMax = static_cast<int>(std::ceil(fMax / I.anchorHz)) + L / 2 + 1;
    computeAnchors(I);
}

FrontPath::FrontPath(const CabinetConfig& c, int driverIndex, const structure::StructuralModes& modes,
                     const FrequencyGrid& grid, const Air& air, const WaveguideOptions& opt)
    : FrontPath(c, driverIndex, modes, grid.sampleRate, 0.5 * grid.sampleRate, air, opt) {
    bindGrid(grid);
}

FrontPath::~FrontPath() = default;
FrontPath::FrontPath(FrontPath&&) noexcept = default;
FrontPath& FrontPath::operator=(FrontPath&&) noexcept = default;

void FrontPath::bindGrid(const FrequencyGrid& grid) {
    Impl& I = *impl_;
    if (0.5 * grid.sampleRate > I.anchorFmax * (1.0 + 1e-12)) {
        throw std::invalid_argument("FrontPath::bindGrid: grid Nyquist exceeds the anchored fMax");
    }
    I.grid = grid;
    const std::size_t K = grid.numBins();
    const std::size_t L = static_cast<std::size_t>(I.taps);
    I.tap0.assign(K, 0);
    I.tapW.assign(K * L, 0.0);
    for (std::size_t k = 0; k < K; ++k) {
        const double x = grid.frequency(k) / I.anchorHz;  // bin position in anchor units
        const int centre = static_cast<int>(std::floor(x));
        const int first = centre - I.taps / 2 + 1;       // taps first … first+L−1, all within |x − j| < L/2
        if (first < -I.anchorMax || first + I.taps - 1 > I.anchorMax) {
            throw std::logic_error("FrontPath::bindGrid: kernel tap outside the anchored band");
        }
        I.tap0[k] = first;
        for (std::size_t t = 0; t < L; ++t) {
            const double d = x - static_cast<double>(first + static_cast<int>(t));
            I.tapW[k * L + t] = kaiserSinc(d, 0.5 * static_cast<double>(I.taps), I.beta, I.i0Beta);
        }
    }
    I.bound = true;
    I.cavityHz = cavityResonance(I);
}

const FrontPathGeometry& FrontPath::geometry() const { return impl_->geom; }

int FrontPath::numStructuralModes() const { return impl_->M; }

int FrontPath::numApertureModes() const { return impl_->secN.back(); }

void FrontPath::frontLoad(std::size_t k, std::vector<cplx>& Zf) const {
    const Impl& I = *impl_;
    const std::size_t M = static_cast<std::size_t>(I.M);
    Zf.assign(M * M, cplx{});
    if (k == 0 || M == 0 || !I.bound) return;  // Zf(0) = 0 exactly (mass-like load)
    const CMat Z = interpolate(I.zf, I, k) * std::exp(-kJ * (I.grid.omega(k) * I.tauS));
    for (std::size_t p = 0; p < M; ++p) {
        for (std::size_t q = 0; q < M; ++q) Zf[p * M + q] = Z(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q));
    }
}

void FrontPath::apertureTransfer(std::size_t k, std::vector<cplx>& T) const {
    const Impl& I = *impl_;
    const std::size_t Na = static_cast<std::size_t>(I.secN.back());
    const std::size_t M = static_cast<std::size_t>(I.M);
    T.assign(Na * M, cplx{});
    if (M == 0 || !I.bound) return;
    // T(0) is the DC limit Re T(f_lo) (see header); the restore factor is 1 at DC.
    const CMat Tk = interpolate(I.t, I, k) * std::exp(-kJ * (I.grid.omega(k) * I.tauS));
    for (std::size_t p = 0; p < Na; ++p) {
        for (std::size_t q = 0; q < M; ++q) T[p * M + q] = Tk(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q));
    }
}

std::vector<std::function<double(double)>> FrontPath::apertureProfiles() const {
    const Impl& I = *impl_;
    const double a = I.wall.apertureR;
    std::vector<std::function<double(double)>> out;
    const int Na = I.secN.back();
    for (int m = 0; m < Na; ++m) {
        const double al = I.alpha[static_cast<std::size_t>(m)];
        const double j0a = I.J0alpha[static_cast<std::size_t>(m)];
        out.push_back([al, j0a, a](double r) {
            double j0 = 0.0, j1 = 0.0;
            detail::besselJ0J1(al * r / a, j0, j1);
            return j0 / j0a;
        });
    }
    return out;
}

bool FrontPath::interiorField(std::size_t k, const Vec3& pLocal, const Vec3& axisLocal,
                              std::vector<cplx>& pressure, std::vector<cplx>& gradient) const {
    return solveInterior(*impl_, k, pLocal, axisLocal, pressure, gradient);
}

FrontPath::InteriorAnchors FrontPath::interiorMicAnchors(const std::vector<Vec3>& pts, const std::vector<double>& w,
                                                        const Vec3& axisLocal, double alpha) const {
    const Impl& I = *impl_;
    InteriorAnchors A;
    A.M = static_cast<std::size_t>(I.M);
    A.numAnchors = static_cast<std::size_t>(I.anchorMax) + 1;
    const std::size_t Q = std::min(pts.size(), w.size());
    if (A.M == 0 || Q == 0) return A;
    const std::size_t M = A.M, NA = A.numAnchors;

    // One solve per anchor; all points are evaluated from the same back-face state. The combined vector per anchor is
    // c_j[n] = Σ_q w_q (α p_q[n] + (1 − α) g_q[n]), which the kernel interpolates like any anchor value. Anchors are
    // independent and each writes only its own slots, so any executor gives the same values.
    A.c.assign(NA * M, cplx{});
    std::vector<unsigned char> inside(NA * Q, 0);
    // Only the sections that contain a point need their back-face state (evaluateInterior reads no other section).
    std::vector<unsigned char> keep(I.wall.sections.size(), 0);
    for (std::size_t q = 0; q < Q; ++q) {
        const int s = sectionIndexOf(I, pts[q]);
        if (s >= 0) keep[static_cast<std::size_t>(s)] = 1;
    }
    auto solveAnchor = [&](int ji) {
        const std::size_t j = static_cast<std::size_t>(ji);
        const double omega = j == 0 ? kTwoPi * kLowFrequencyHz : kTwoPi * I.anchorHz * static_cast<double>(j);
        BinSolution st;
        std::vector<cplx> pr, gr;
        solveAtOmega(I, omega, st, &keep, false);
        for (std::size_t q = 0; q < Q; ++q) {
            if (!evaluateInterior(I, omega, st, pts[q], axisLocal, pr, gr)) continue;
            inside[j * Q + q] = 1;
            for (std::size_t m = 0; m < M; ++m) A.c[j * M + m] += w[q] * (alpha * pr[m] + (1.0 - alpha) * gr[m]);
        }
    };
    if (I.opt.parallelFor) {
        I.opt.parallelFor(static_cast<int>(NA), solveAnchor);
    } else {
        for (std::size_t j = 0; j < NA; ++j) solveAnchor(static_cast<int>(j));
    }
    bool contributes = false;  // some point is inside the stair-case with a nonzero weight
    for (std::size_t q = 0; q < Q; ++q) {
        bool in = false;
        for (std::size_t j = 0; j < NA && !in; ++j) in = inside[j * Q + q] != 0;
        if (!in)
            A.outside.push_back(q);
        else if (w[q] != 0.0)
            contributes = true;
    }
    // No point contributes (all outside the stair-case, or all with zero weight): the operator built from the capsule is
    // all zero, which prints silence. Refuse it (MODEL §8.1) instead of returning a silent IR.
    if (Q > 0 && !contributes)
        throw std::invalid_argument(
            "interiorMicAnchors: no capsule point with nonzero weight lies inside the waveguide (MODEL 8.1)");
    return A;
}

void FrontPath::interiorMicOperator(const InteriorAnchors& A, std::vector<cplx>& op) const {
    const Impl& I = *impl_;
    const std::size_t M = static_cast<std::size_t>(I.M);
    const std::size_t L = static_cast<std::size_t>(I.taps);
    const std::size_t K = I.bound ? I.grid.numBins() : 0;
    op.assign(K * M, cplx{});
    if (!I.bound || M == 0 || A.M != M || A.c.empty()) return;
    // Bin 0 is zero (no field at DC); bins k ≥ 1 interpolate the anchors with the bound kernel.
    for (std::size_t k = 1; k < K; ++k) {
        for (std::size_t t = 0; t < L; ++t) {
            const double wt = I.tapW[k * L + t];
            if (wt == 0.0) continue;
            const int j = I.tap0[k] + static_cast<int>(t);
            const std::size_t ia = static_cast<std::size_t>(j >= 0 ? j : -j);
            for (std::size_t m = 0; m < M; ++m) {
                const cplx v = A.c[ia * M + m];
                op[k * M + m] += wt * (j >= 0 ? v : std::conj(v));
            }
        }
    }
}

std::vector<std::size_t> FrontPath::interiorMicOperator(const std::vector<Vec3>& pts, const std::vector<double>& w,
                                                        const Vec3& axisLocal, double alpha, std::vector<cplx>& op) const {
    const std::size_t K = impl_->bound ? impl_->grid.numBins() : 0;
    if (!impl_->bound || impl_->M == 0 || pts.empty()) {
        op.assign(K * static_cast<std::size_t>(impl_->M), cplx{});
        return {};
    }
    const InteriorAnchors A = interiorMicAnchors(pts, w, axisLocal, alpha);
    interiorMicOperator(A, op);
    return A.outside;
}

double FrontPath::frontCavityResonanceHz() const { return impl_->cavityHz; }

}  // namespace bw::waveguide
