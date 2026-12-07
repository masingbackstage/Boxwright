// FrontPath: absolute anchors of the exact per-frequency solve (MODEL §4.2), kernel binding, accessors, the interior
// microphone operator and the front-cavity diagnostic (MODEL §4.4).
//
// Anchors sit at f_j = j·Δf_a (absolute, independent of the grid). Every anchor is an exact solve. Bins are
// interpolated with a Kaiser-windowed sinc of L taps (MODEL §4.2 names a complex cubic; a cubic's replica at ±1/Δf_a
// is −41 dB, which breaks the −80 dB image bound of §4.2, so a windowed sinc is used; see kaiserSinc). The kernel
// reproduces every anchor exactly. The transit delay τ_s = (z_ap − z_flat)/c is removed before interpolation and
// restored per bin, so the kernel sees a time-compact function.
//
// Duct-mode count (MODEL §4.2: propagating modes plus extraEvanescent, capped at Nmax). The count steps at each duct
// cutoff α_m c/(2π R_max), and the exact solution jumps there (measured on the default cabinet: 3.8 dB in T00 between
// adjacent 5.9 Hz bins at 6381 Hz, where the count goes 9 → 10). No kernel reproduces a jump. Anchors are therefore
// grouped in constant-count segments: each segment's anchors are solved with the segment's count, and a bin uses only
// the anchors of its own segment. The segment's anchors extend a few taps past its edges, where its count-N solution
// is smooth.
//
// DC: the front load vanishes at DC (mass-like, Zf ∝ jω, MODEL §4.4). The aperture transfer does not vanish: a
// rigid cone displaces S_d per unit velocity, so T(0) is the finite limit. It is taken as Re T(f_lo) with
// f_lo = 1 Hz. T is real at DC for the incompressible duct, and a zero forced at DC would leave a 1/t tail in the
// impulse response (measured: about −40 dB in 5–80 ms).
#include "impl.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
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

// Kernel interpolation at bin k from the anchors of its segment (negative taps: Hermitian conjugate, X(−f) = X(f)*).
// `zf` selects the front-load anchors, otherwise the aperture-transfer anchors.
CMat interpolateAnchors(const FrontPath::Impl& I, std::size_t k, bool zf) {
    const AnchorSegment& g = I.segs[static_cast<std::size_t>(I.binSeg[k])];
    const std::vector<CMat>& A = zf ? g.zf : g.t;
    const std::size_t L = static_cast<std::size_t>(I.taps);
    CMat acc = CMat::Zero(A[0].rows(), A[0].cols());
    for (std::size_t t = 0; t < L; ++t) {
        const double wt = I.tapW[k * L + t];
        if (wt == 0.0) continue;
        const int j = I.tap0[k] + static_cast<int>(t);
        if (j >= 0) {
            acc += wt * A[static_cast<std::size_t>(j - g.j0)];
        } else {
            acc += wt * A[static_cast<std::size_t>(-j - g.j0)].conjugate();
        }
    }
    return acc;
}

// Kernel interpolation of one scalar entry (p, q) at bin k.
cplx interpolateEntry(const FrontPath::Impl& I, std::size_t k, bool zf, Eigen::Index p, Eigen::Index q) {
    const AnchorSegment& g = I.segs[static_cast<std::size_t>(I.binSeg[k])];
    const std::vector<CMat>& A = zf ? g.zf : g.t;
    const std::size_t L = static_cast<std::size_t>(I.taps);
    cplx acc{};
    for (std::size_t t = 0; t < L; ++t) {
        const double wt = I.tapW[k * L + t];
        if (wt == 0.0) continue;
        const int j = I.tap0[k] + static_cast<int>(t);
        const cplx v = j >= 0 ? A[static_cast<std::size_t>(j - g.j0)](p, q)
                              : std::conj(A[static_cast<std::size_t>(-j - g.j0)](p, q));
        acc += wt * v;
    }
    return acc;
}

// Constant-count segments of the MODEL §4.2 rule. With p propagating modes (α_0 = 0 always counts), the rule gives
// N_b = clamp(p + extraEvanescent, 3, Nmax) for f in (B_{p−1}, B_p], B_m = α_m c/(2π R_max); the last segment is
// open-ended. Consecutive segments with equal count are merged. The anchor range of each segment covers its bins plus
// the kernel taps on either side; negative indices are needed only by the segment that holds DC.
void buildSegments(FrontPath::Impl& I) {
    double Rmax = 0.0;
    for (const Section& s : I.wall.sections) Rmax = std::max(Rmax, s.R);
    I.segs.clear();
    double lo = 0.0;
    for (int p = 1; p <= I.Nmax; ++p) {
        const bool last = p == I.Nmax;
        const double hi = last ? std::numeric_limits<double>::infinity()
                               : I.alpha[static_cast<std::size_t>(p)] * I.air.c / (kTwoPi * Rmax);
        const int N = modeCount(p, I.opt.extraEvanescent, I.Nmax);
        if (I.segs.empty() || I.segs.back().N != N) {
            AnchorSegment g;
            g.fLo = lo;
            g.N = N;
            I.segs.push_back(g);
        }
        I.segs.back().fHi = hi;
        lo = hi;
    }
    const double df = I.anchorHz;
    const double halfTaps = 0.5 * static_cast<double>(I.taps);
    for (AnchorSegment& g : I.segs) {
        const double jLo = std::floor(g.fLo / df) - halfTaps;
        const double jHi = std::isinf(g.fHi) ? static_cast<double>(I.anchorMax)
                                             : std::ceil(g.fHi / df) + halfTaps + 1.0;
        g.j0 = std::max(0, static_cast<int>(jLo));
        g.j1 = std::min(I.anchorMax, static_cast<int>(jHi));
    }
    // Segments that start above the anchored band hold no bin and need no anchors.
    I.segs.erase(std::remove_if(I.segs.begin(), I.segs.end(), [](const AnchorSegment& g) { return g.j0 > g.j1; }),
                 I.segs.end());
}

// Inverse of each contracting junction block, once per duct-mode count of the segments. The block depends on the
// geometry and N only, so the per-anchor solve reuses it instead of inverting it at every anchor (solver.cpp).
void inverseJunctions(FrontPath::Impl& I) {
    I.contractingInv.assign(static_cast<std::size_t>(I.Nmax) + 1, {});
    for (const AnchorSegment& g : I.segs) {
        std::vector<CMat>& inv = I.contractingInv[static_cast<std::size_t>(g.N)];
        if (!inv.empty()) continue;
        inv.resize(I.planes.size());
        for (std::size_t p = 0; p < I.planes.size(); ++p) {
            if (!I.planes[p].expanding) inv[p] = I.planes[p].M.topLeftCorner(g.N, g.N).inverse();
        }
    }
}

// Exact solves at every anchor of every segment (MODEL §4.2), each with its segment's count. The DC anchor is the
// front-load zero and the aperture limit Re T(f_lo).
void computeAnchors(FrontPath::Impl& I) {
    const Eigen::Index M = static_cast<Eigen::Index>(I.M);
    const Eigen::Index Na = static_cast<Eigen::Index>(I.Nmax);
    for (AnchorSegment& g : I.segs) {
        const std::size_t n = static_cast<std::size_t>(g.j1 - g.j0 + 1);
        g.zf.assign(n, CMat::Zero(M, M));
        g.t.assign(n, CMat::Zero(Na, M));
        if (M == 0) continue;
        for (std::size_t i = 0; i < n; ++i) {
            const int j = g.j0 + static_cast<int>(i);
            if (j == 0) {
                BinSolution lo;
                solveAtOmega(I, kTwoPi * kLowFrequencyHz, g.N, lo, false);
                g.t[i] = lo.T.real().cast<cplx>();
                continue;
            }
            const double omega = kTwoPi * I.anchorHz * static_cast<double>(j);
            BinSolution st;
            solveAtOmega(I, omega, g.N, st, false);
            const cplx rot = std::exp(kJ * (omega * I.tauS));
            g.zf[i] = st.Zf * rot;
            g.t[i] = st.T * rot;
        }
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
        const cplx z = interpolateEntry(I, k, true, 0, 0) * std::exp(-kJ * (I.grid.omega(k) * I.tauS));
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
    buildSegments(I);
    inverseJunctions(I);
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
    I.binSeg.assign(K, 0);
    I.tapW.assign(K * L, 0.0);
    for (std::size_t k = 0; k < K; ++k) {
        // The bin's segment is the one with the MODEL §4.2 count at this bin (the same rule that built the segments).
        // DC has no propagating mode (α_0 = 0 is not below k·R_max = 0), so its count is the rule's floor, which no
        // segment carries. Bin 0 takes the first segment: its kernel weight on the DC anchor is 1, and that anchor is
        // the aperture limit (the same value the first segment's count gives at 1 Hz).
        const int N = modesAtBin(I, k);
        std::size_t s = 0;
        while (s < I.segs.size() && I.segs[s].N != N) ++s;
        if (s == I.segs.size()) {
            if (k != 0) throw std::logic_error("FrontPath::bindGrid: bin count has no anchor segment");
            s = 0;
        }
        I.binSeg[k] = static_cast<int>(s);
        const AnchorSegment& g = I.segs[s];

        const double x = grid.frequency(k) / I.anchorHz;  // bin position in anchor units
        const int centre = static_cast<int>(std::floor(x));
        const int first = centre - I.taps / 2 + 1;       // taps first … first+L−1, all within |x − j| < L/2
        I.tap0[k] = first;
        for (int j = first; j < first + I.taps; ++j) {
            const int idx = j >= 0 ? j : -j;
            if (idx < g.j0 || idx > g.j1 || (j < 0 && g.j0 != 0)) {
                throw std::logic_error("FrontPath::bindGrid: kernel tap outside the anchors of its segment");
            }
        }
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

int FrontPath::numApertureModes() const { return impl_->Nmax; }

void FrontPath::frontLoad(std::size_t k, std::vector<cplx>& Zf) const {
    const Impl& I = *impl_;
    const std::size_t M = static_cast<std::size_t>(I.M);
    Zf.assign(M * M, cplx{});
    if (k == 0 || M == 0 || !I.bound) return;  // Zf(0) = 0 exactly (mass-like load)
    const CMat Z = interpolateAnchors(I, k, true) * std::exp(-kJ * (I.grid.omega(k) * I.tauS));
    for (std::size_t p = 0; p < M; ++p) {
        for (std::size_t q = 0; q < M; ++q) Zf[p * M + q] = Z(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q));
    }
}

void FrontPath::apertureTransfer(std::size_t k, std::vector<cplx>& T) const {
    const Impl& I = *impl_;
    const std::size_t Na = static_cast<std::size_t>(I.Nmax);
    const std::size_t M = static_cast<std::size_t>(I.M);
    T.assign(Na * M, cplx{});
    if (M == 0 || !I.bound) return;
    // T(0) is the DC limit Re T(f_lo) (see header); the restore factor is 1 at DC.
    const CMat Tk = interpolateAnchors(I, k, false) * std::exp(-kJ * (I.grid.omega(k) * I.tauS));
    for (std::size_t p = 0; p < Na; ++p) {
        for (std::size_t q = 0; q < M; ++q) T[p * M + q] = Tk(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q));
    }
}

std::vector<std::function<double(double)>> FrontPath::apertureProfiles() const {
    const Impl& I = *impl_;
    const double a = I.wall.apertureR;
    std::vector<std::function<double(double)>> out;
    for (int m = 0; m < I.Nmax; ++m) {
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

std::vector<std::size_t> FrontPath::interiorMicOperator(const std::vector<Vec3>& pts, const std::vector<double>& w,
                                                        const Vec3& axisLocal, double alpha, std::vector<cplx>& op) const {
    const Impl& I = *impl_;
    const std::size_t M = static_cast<std::size_t>(I.M);
    const std::size_t L = static_cast<std::size_t>(I.taps);
    const std::size_t K = I.bound ? I.grid.numBins() : 0;
    op.assign(K * M, cplx{});
    std::vector<std::size_t> outside;
    if (!I.bound || M == 0 || pts.empty()) return outside;
    const std::size_t Q = std::min(pts.size(), w.size());

    // One solve per anchor of every segment; all points are evaluated from the same back-face state. The combined
    // vector per anchor is c_j[n] = Σ_q w_q (α p_q[n] + (1 − α) g_q[n]), which the kernel interpolates like any value.
    std::vector<std::vector<cplx>> c(I.segs.size());
    std::vector<bool> inside(Q, false);
    std::vector<cplx> pr, gr;
    for (std::size_t s = 0; s < I.segs.size(); ++s) {
        const AnchorSegment& g = I.segs[s];
        const std::size_t n = static_cast<std::size_t>(g.j1 - g.j0 + 1);
        c[s].assign(n * M, cplx{});
        for (std::size_t i = 0; i < n; ++i) {
            const int j = g.j0 + static_cast<int>(i);
            const double omega = j == 0 ? kTwoPi * kLowFrequencyHz : kTwoPi * I.anchorHz * static_cast<double>(j);
            BinSolution st;
            solveAtOmega(I, omega, g.N, st, true);
            for (std::size_t q = 0; q < Q; ++q) {
                if (!evaluateInterior(I, omega, st, pts[q], axisLocal, pr, gr)) continue;
                inside[q] = true;
                for (std::size_t m = 0; m < M; ++m) c[s][i * M + m] += w[q] * (alpha * pr[m] + (1.0 - alpha) * gr[m]);
            }
        }
    }
    for (std::size_t q = 0; q < Q; ++q) {
        if (!inside[q]) outside.push_back(q);
    }

    // Bin 0 is zero (no field at DC); bins k ≥ 1 interpolate their segment's anchors with the bound kernel.
    for (std::size_t k = 1; k < K; ++k) {
        const std::size_t s = static_cast<std::size_t>(I.binSeg[k]);
        const AnchorSegment& g = I.segs[s];
        for (std::size_t t = 0; t < L; ++t) {
            const double wt = I.tapW[k * L + t];
            if (wt == 0.0) continue;
            const int j = I.tap0[k] + static_cast<int>(t);
            const std::size_t ia = static_cast<std::size_t>((j >= 0 ? j : -j) - g.j0);
            for (std::size_t m = 0; m < M; ++m) {
                const cplx v = c[s][ia * M + m];
                op[k * M + m] += wt * (j >= 0 ? v : std::conj(v));
            }
        }
    }
    return outside;
}

double FrontPath::frontCavityResonanceHz() const { return impl_->cavityHz; }

}  // namespace bw::waveguide
