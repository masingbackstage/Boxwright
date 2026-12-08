// Breakup fit (MODEL §3.5): parameter mapping, objective, Levenberg–Marquardt in log-parameter space with
// deterministic starts, result, modal table and report. The forward model is in forward.cpp.
#include "boxwright/fit/fit.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "boxwright/driver/driver.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/structure/structure.hpp"

namespace bw::fit {
namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
// Objective grid. The 1/6-octave window of MODEL §3.5 is ±1/12 octave, which is kSmoothHalfWidth grid points at
// kPerOctave points per octave. Both curves are smoothed on this grid with the same window support.
constexpr int kPerOctave = 48;
constexpr int kSmoothHalfWidth = 4;
constexpr double kFdStep = 1e-3;              // forward-difference step in ln(parameter)
constexpr double kPenaltyDb = 100.0;          // residual of an infeasible parameter set (MODEL §3.2 bounds, M_md)
constexpr double kStallTolerance = 1e-6;      // relative cost reduction that counts as a stall
constexpr int kStallLimit = 2;                // consecutive stalls that end a run
constexpr int kDampingTries = 30;             // λ increases per iteration before the run stops
constexpr double kStartOffset = 0.35;         // ln offset of the deterministic starts (factor 1.42)
constexpr std::size_t kMinPointsInBand = 24;  // objective points that must carry data in the band
constexpr double kMinShapeNormal = 1e-2;      // |N_r| below which the radial shape is not recovered from the normal
constexpr int kSimpsonPanels = 256;           // panels of the neck-to-dust-cap arc length (even)
// ISO 266 nominal 1/3-octave centres, for the report only.
constexpr double kThirdOctaveHz[] = {100,  125,  160,  200,  250,  315,  400,  500,  630,  800,  1000, 1250,
                                     1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000, 12500};

struct ParamInfo {
    const char* name;
    const char* unit;
    double lo, hi;  // search bounds, SI (constants.hpp)
    double shift;   // the optimiser works on ln(value + shift)
};

const ParamInfo& info(Param p) {
    using namespace constants;
    static const ParamInfo table[] = {
        {"cone.youngsModulus", "Pa", kFitConeYoungsMinPa, kFitConeYoungsMaxPa, 0.0},
        {"cone.density", "kg/m^3", kFitConeDensityMin, kFitConeDensityMax, 0.0},
        {"cone.thickness", "m", kFitThicknessMin, kFitThicknessMax, 0.0},
        {"cone.lossFactor", "-", kFitConeLossMin, kFitConeLossMax, 0.0},
        {"dustCap.youngsModulus", "Pa", kFitDustCapYoungsMinPa, kFitDustCapYoungsMaxPa, 0.0},
        {"dustCap.density", "kg/m^3", kFitDustCapDensityMin, kFitDustCapDensityMax, 0.0},
        {"dustCap.thickness", "m", kFitThicknessMin, kFitThicknessMax, 0.0},
        {"dustCap.lossFactor", "-", kFitConeLossMin, kFitConeLossMax, 0.0},
        {"surround.youngsModulus", "Pa", kFitSurroundYoungsMinPa, kFitSurroundYoungsMaxPa, 0.0},
        {"surround.density", "kg/m^3", kFitSurroundDensityMin, kFitSurroundDensityMax, 0.0},
        {"surround.thickness", "m", kFitThicknessMin, kFitThicknessMax, 0.0},
        {"surround.lossFactor", "-", kFitSurroundLossMin, kFitSurroundLossMax, 0.0},
        {"geometry.flare", "-", kFitFlareMin, kFitFlareMax, kFitFlareShift},
        {"surroundStiffnessFraction", "-", kFitSurroundFractionMin, kFitSurroundFractionMax, 0.0},
    };
    return table[static_cast<int>(p)];
}

double getParam(const SpeakerPreset& sp, Param p) {
    switch (p) {
        case Param::ConeYoungsModulus: return sp.cone.youngsModulus;
        case Param::ConeDensity: return sp.cone.density;
        case Param::ConeThickness: return sp.cone.thickness;
        case Param::ConeLossFactor: return sp.cone.lossFactor;
        case Param::DustCapYoungsModulus: return sp.dustCap.youngsModulus;
        case Param::DustCapDensity: return sp.dustCap.density;
        case Param::DustCapThickness: return sp.dustCap.thickness;
        case Param::DustCapLossFactor: return sp.dustCap.lossFactor;
        case Param::SurroundYoungsModulus: return sp.surround.youngsModulus;
        case Param::SurroundDensity: return sp.surround.density;
        case Param::SurroundThickness: return sp.surround.thickness;
        case Param::SurroundLossFactor: return sp.surround.lossFactor;
        case Param::Flare: return sp.geometry.flare;
        case Param::SurroundStiffnessFraction: return sp.surroundStiffnessFraction;
    }
    return 0.0;
}

void setParam(SpeakerPreset& sp, Param p, double v) {
    switch (p) {
        case Param::ConeYoungsModulus: sp.cone.youngsModulus = v; break;
        case Param::ConeDensity: sp.cone.density = v; break;
        case Param::ConeThickness: sp.cone.thickness = v; break;
        case Param::ConeLossFactor: sp.cone.lossFactor = v; break;
        case Param::DustCapYoungsModulus: sp.dustCap.youngsModulus = v; break;
        case Param::DustCapDensity: sp.dustCap.density = v; break;
        case Param::DustCapThickness: sp.dustCap.thickness = v; break;
        case Param::DustCapLossFactor: sp.dustCap.lossFactor = v; break;
        case Param::SurroundYoungsModulus: sp.surround.youngsModulus = v; break;
        case Param::SurroundDensity: sp.surround.density = v; break;
        case Param::SurroundThickness: sp.surround.thickness = v; break;
        case Param::SurroundLossFactor: sp.surround.lossFactor = v; break;
        case Param::Flare: sp.geometry.flare = v; break;
        case Param::SurroundStiffnessFraction: sp.surroundStiffnessFraction = v; break;
    }
}

// 1/6-octave power average on the uniform log grid (MODEL §3.5): out[i] = 10·log10 of the mean of 10^(L/10) over the
// valid points within ±kSmoothHalfWidth of i. The same operator and the same validity mask serve model and data.
void smoothSixth(const std::vector<double>& db, const std::vector<unsigned char>& valid, std::vector<double>& out) {
    const std::size_t N = db.size();
    out.assign(N, kNaN);
    for (std::size_t i = 0; i < N; ++i) {
        const std::size_t lo = i >= static_cast<std::size_t>(kSmoothHalfWidth) ? i - kSmoothHalfWidth : 0;
        const std::size_t hi = std::min(N - 1, i + static_cast<std::size_t>(kSmoothHalfWidth));
        double sum = 0.0;
        int count = 0;
        for (std::size_t j = lo; j <= hi; ++j) {
            if (!valid[j]) continue;
            sum += std::pow(10.0, db[j] / 10.0);
            ++count;
        }
        if (count > 0) out[i] = 10.0 * std::log10(sum / static_cast<double>(count));
    }
}

// Measured level at frequency f by linear interpolation in log f; false outside the measured range.
bool measuredAt(const Measurement& m, double f, double& levelDb) {
    if (f < m.frequency.front() || f > m.frequency.back()) return false;
    const auto it = std::lower_bound(m.frequency.begin(), m.frequency.end(), f);
    if (it == m.frequency.begin()) {
        levelDb = m.levelDb.front();
        return true;
    }
    const std::size_t hi = static_cast<std::size_t>(it - m.frequency.begin());
    const std::size_t lo = hi - 1;
    const double u =
        (std::log(f) - std::log(m.frequency[lo])) / (std::log(m.frequency[hi]) - std::log(m.frequency[lo]));
    levelDb = m.levelDb[lo] + u * (m.levelDb[hi] - m.levelDb[lo]);
    return true;
}

// The objective grid and the data on it, fixed for one fit.
struct Setup {
    double df = 0.0;                       // FFT bin spacing, Hz
    std::size_t kLo = 0, kHi = 0;          // FFT bins that cover the grid
    std::vector<double> gridHz;            // log-uniform, kPerOctave points per octave
    std::vector<unsigned char> measValid;  // grid points inside the measured range (the window support)
    std::vector<double> measSmoothed;      // smoothed measured curve (valid points only)
    std::vector<std::size_t> fit;          // grid indices in the objective band that carry data
    std::size_t measuredOutside = 0;       // measured points outside the objective band (not fitted)
};

Setup buildSetup(const Measurement& m, const FitOptions& o) {
    Setup s;
    // The grid extends by the window half-width on each side, so every band point has a complete window in the grid.
    const double halfWindowOctaves = static_cast<double>(kSmoothHalfWidth) / kPerOctave;
    const double fLo = o.bandLowHz * std::exp2(-halfWindowOctaves);
    const double fHi = o.bandHighHz * std::exp2(halfWindowOctaves);
    const double nyquist = 0.5 * o.sampleRate;
    // The anti-alias passband of the sampling chain (MODEL §11.2) bounds the band the model is trusted in.
    if (fHi > constants::kAntiAliasPassbandFraction * nyquist)
        throw std::invalid_argument("fitBreakup: the band (with its smoothing margin) must stay below " +
                                    std::to_string(constants::kAntiAliasPassbandFraction) +
                                    " x Nyquist (MODEL 11.2); raise the sample rate or lower bandHighHz");
    s.df = o.sampleRate / o.nfft;
    s.kLo = static_cast<std::size_t>(std::floor(fLo / s.df));
    s.kHi = static_cast<std::size_t>(std::ceil(fHi / s.df)) + 1;
    if (s.kLo < 1 || s.kHi > static_cast<std::size_t>(o.nfft / 2))
        throw std::invalid_argument("fitBreakup: the fit band does not fit the forward grid (nfft too small)");

    const std::size_t N = static_cast<std::size_t>(std::floor(kPerOctave * std::log2(fHi / fLo))) + 1;
    s.gridHz.resize(N);
    s.measValid.assign(N, 0);
    std::vector<double> measDb(N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        s.gridHz[i] = fLo * std::exp2(static_cast<double>(i) / kPerOctave);
        double level = 0.0;
        if (measuredAt(m, s.gridHz[i], level)) {
            measDb[i] = level;
            s.measValid[i] = 1;
        }
    }
    smoothSixth(measDb, s.measValid, s.measSmoothed);

    const double bandLo = o.bandLowHz * (1.0 - 1e-9);
    const double bandHi = o.bandHighHz * (1.0 + 1e-9);
    for (std::size_t i = 0; i < N; ++i) {
        const double f = s.gridHz[i];
        if (f >= bandLo && f <= bandHi && s.measValid[i] && std::isfinite(s.measSmoothed[i])) s.fit.push_back(i);
    }
    for (double f : m.frequency)
        if (f < bandLo || f > bandHi) ++s.measuredOutside;
    if (s.fit.size() < kMinPointsInBand)
        throw std::runtime_error("the curve covers too little of the fit band (" + std::to_string(o.bandLowHz) + "-" +
                                 std::to_string(o.bandHighHz) + " Hz): " + std::to_string(s.fit.size()) +
                                 " objective points, at least " + std::to_string(kMinPointsInBand) + " are needed");
    return s;
}

// Everything one evaluation needs. x is ln(value + shift) for the free parameters, in the order of opt.free.
struct Problem {
    SpeakerPreset start;
    Condition cond;
    FitOptions opt;
    Setup setup;
    std::vector<double> x0;   // start, ln(value + shift)
    std::vector<double> xlo;  // ln(lower bound + shift)
    std::vector<double> xhi;  // ln(upper bound + shift)
};

SpeakerPreset presetAt(const Problem& P, const std::vector<double>& x) {
    SpeakerPreset sp = P.start;
    for (std::size_t j = 0; j < P.opt.free.size(); ++j)
        setParam(sp, P.opt.free[j], std::exp(x[j]) - info(P.opt.free[j]).shift);
    return sp;
}

struct Evaluation {
    std::vector<double> residual;  // objective residuals (dB), then the weak prior terms
    double rmsDb = kNaN;           // RMS of the objective residuals (prior excluded)
    bool feasible = false;
    std::vector<std::string> warnings;
};

Evaluation evaluate(const Problem& P, const std::vector<double>& x) {
    const std::size_t nFit = P.setup.fit.size();
    const std::size_t nPar = x.size();
    Evaluation ev;
    ev.residual.assign(nFit + nPar, kPenaltyDb);
    std::vector<double> bins;
    try {
        bins = driverAloneLevelDb(presetAt(P, x), P.cond, P.opt, P.setup.kLo, P.setup.kHi, &ev.warnings);
    } catch (const std::exception& e) {
        ev.warnings.push_back(std::string("forward model rejected a parameter set: ") + e.what());
        return ev;
    }
    // A shell heavier than M_md leaves no voice-coil mass ≥ 0 that gives M_md (MODEL §3.2): infeasible.
    for (const std::string& w : ev.warnings)
        if (w.find("shell mass exceeds M_md") != std::string::npos) return ev;
    for (double v : bins)
        if (!std::isfinite(v)) return ev;

    const Setup& S = P.setup;
    const std::size_t N = S.gridHz.size();
    std::vector<double> gridDb(N);
    for (std::size_t i = 0; i < N; ++i) {
        const double pos = S.gridHz[i] / S.df;
        const std::size_t k0 = static_cast<std::size_t>(std::floor(pos));
        const double t = pos - static_cast<double>(k0);
        const std::size_t j = k0 - S.kLo;
        gridDb[i] = (1.0 - t) * bins[j] + t * bins[j + 1];  // linear between FFT bins
    }
    // Same operator and window support as the measured curve, so the smoothing acts identically on both.
    std::vector<double> smoothedModel;
    smoothSixth(gridDb, S.measValid, smoothedModel);

    double sumSq = 0.0;
    for (std::size_t j = 0; j < nFit; ++j) {
        const std::size_t i = S.fit[j];
        const double r = smoothedModel[i] - S.measSmoothed[i];
        ev.residual[j] = r;
        sumSq += r * r;
    }
    ev.rmsDb = std::sqrt(sumSq / static_cast<double>(nFit));
    // Weak prior toward the input preset (MODEL §3.5): a residual per unit ln-deviation.
    for (std::size_t j = 0; j < nPar; ++j) ev.residual[nFit + j] = P.opt.priorWeight * (x[j] - P.x0[j]);
    ev.feasible = true;
    return ev;
}

double sumSquares(const std::vector<double>& r) {
    double s = 0.0;
    for (double v : r) s += v * v;
    return s;
}

// Gaussian elimination with partial pivoting on the dense n×n system A·x = b; the solution replaces b.
// Returns false for a singular or non-finite system.
bool solveDense(std::vector<double>& A, std::vector<double>& b, std::size_t n) {
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = col;
        for (std::size_t r = col + 1; r < n; ++r)
            if (std::abs(A[r * n + col]) > std::abs(A[piv * n + col])) piv = r;
        if (!(std::abs(A[piv * n + col]) > 0.0) || !std::isfinite(A[piv * n + col])) return false;
        if (piv != col) {
            for (std::size_t c = 0; c < n; ++c) std::swap(A[col * n + c], A[piv * n + c]);
            std::swap(b[col], b[piv]);
        }
        for (std::size_t r = col + 1; r < n; ++r) {
            const double f = A[r * n + col] / A[col * n + col];
            if (f == 0.0) continue;
            for (std::size_t c = col; c < n; ++c) A[r * n + c] -= f * A[col * n + c];
            b[r] -= f * b[col];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        double s = b[i];
        for (std::size_t c = i + 1; c < n; ++c) s -= A[i * n + c] * b[c];
        b[i] = s / A[i * n + i];
    }
    return true;
}

struct RunResult {
    std::vector<double> x0;  // the start of this run (ln values)
    std::vector<double> x;   // the final point (ln values)
    Evaluation ev;           // evaluation at x
    double cost = 0.0;       // sum of squares of ev.residual
    int iterations = 0;      // accepted Levenberg–Marquardt steps
    bool converged = false;  // stopped on the cost criterion, not on the iteration limit
    int evaluations = 0;     // forward-model evaluations of this run
};

// Levenberg–Marquardt with Marquardt scaling (λ·diag(JᵀJ)) and forward differences in ln-parameters. Steps are
// projected on the bounds. A step is accepted only if it is feasible and lowers the cost.
RunResult levenbergMarquardt(const Problem& P, std::vector<double> x, int startIndex) {
    const std::size_t nPar = x.size();
    RunResult out;
    out.x0 = x;
    Evaluation cur = evaluate(P, x);
    ++out.evaluations;
    double cost = sumSquares(cur.residual);
    double lambda = 1e-3;
    int stalls = 0;
    int done = 0;
    while (done < P.opt.maxIterations) {
        const std::size_t R = cur.residual.size();
        std::vector<double> J(R * nPar, 0.0);
        for (std::size_t j = 0; j < nPar; ++j) {
            double h = kFdStep;
            if (x[j] + h > P.xhi[j]) h = -kFdStep;
            std::vector<double> xp = x;
            xp[j] += h;
            Evaluation ep = evaluate(P, xp);
            ++out.evaluations;
            if (!ep.feasible) {  // the step left the feasible set: difference the other way
                h = -h;
                xp = x;
                xp[j] += h;
                ep = evaluate(P, xp);
                ++out.evaluations;
            }
            for (std::size_t i = 0; i < R; ++i) J[i * nPar + j] = (ep.residual[i] - cur.residual[i]) / h;
        }
        std::vector<double> A(nPar * nPar, 0.0), g(nPar, 0.0);
        for (std::size_t i = 0; i < R; ++i)
            for (std::size_t a = 0; a < nPar; ++a) {
                const double ja = J[i * nPar + a];
                g[a] += ja * cur.residual[i];
                for (std::size_t b = 0; b < nPar; ++b) A[a * nPar + b] += ja * J[i * nPar + b];
            }

        bool accepted = false;
        double rel = 0.0;
        for (int tries = 0; tries < kDampingTries && !accepted; ++tries) {
            std::vector<double> M = A;
            for (std::size_t a = 0; a < nPar; ++a) M[a * nPar + a] += lambda * (A[a * nPar + a] + 1e-12);
            std::vector<double> step(nPar);
            for (std::size_t a = 0; a < nPar; ++a) step[a] = -g[a];
            if (!solveDense(M, step, nPar)) {
                lambda *= 10.0;
                continue;
            }
            std::vector<double> xt(nPar);
            for (std::size_t a = 0; a < nPar; ++a) xt[a] = std::clamp(x[a] + step[a], P.xlo[a], P.xhi[a]);
            Evaluation trial = evaluate(P, xt);
            ++out.evaluations;
            const double tc = sumSquares(trial.residual);
            if (trial.feasible && tc < cost) {
                rel = (cost - tc) / cost;
                x = xt;
                cur = std::move(trial);
                cost = tc;
                lambda = std::max(lambda / 3.0, 1e-9);
                accepted = true;
            } else {
                lambda *= 4.0;
            }
        }
        if (!accepted) {  // no descent within the damping range: a minimum to the optimiser's resolution
            out.converged = true;
            break;
        }
        ++done;
        stalls = rel < kStallTolerance ? stalls + 1 : 0;
        if (P.opt.progress) {
            std::ostringstream line;
            line << "start " << (startIndex + 1) << ", iteration " << done << ": RMS " << std::fixed
                 << std::setprecision(3) << cur.rmsDb << " dB, cost " << std::setprecision(4) << cost
                 << ", forward evaluations " << out.evaluations;
            P.opt.progress(line.str());
        }
        if (stalls >= kStallLimit) {
            out.converged = true;
            break;
        }
    }
    out.x = x;
    out.ev = std::move(cur);
    out.cost = cost;
    out.iterations = done;
    return out;
}

std::string todayUtc() {
    const auto today = std::chrono::floor<std::chrono::days>(std::chrono::system_clock::now());
    const std::chrono::year_month_day ymd{today};
    std::ostringstream s;
    s << std::setfill('0') << std::setw(4) << static_cast<int>(ymd.year()) << '-' << std::setw(2)
      << static_cast<unsigned>(ymd.month()) << '-' << std::setw(2) << static_cast<unsigned>(ymd.day());
    return s.str();
}

// Arc length of the cone profile from radius a to b (MODEL §3.1: z = −h_c·u^(1+κ), u = (r_o − r)/(r_o − r_vc)).
// The derivative is analytic and Simpson's rule integrates it, so the length matches the mesh to O(h²).
double coneArcLength(const ConeGeometry& g, double a, double b) {
    const double span = g.outerRadius - g.neckRadius;
    const auto integrand = [&g, span](double r) {
        const double u = (g.outerRadius - r) / span;
        const double dzdr = g.depth * (1.0 + g.flare) * std::pow(u, g.flare) / span;
        return std::sqrt(1.0 + dzdr * dzdr);
    };
    const double h = (b - a) / kSimpsonPanels;
    double sum = integrand(a) + integrand(b);
    for (int i = 1; i < kSimpsonPanels; ++i) sum += integrand(a + i * h) * ((i % 2) ? 4.0 : 2.0);
    return sum * h / 3.0;
}

// §3.3 modal table of the fitted breakup modes (n ≥ 1). The structure module reads a table on the front samples'
// meridian coordinate (structure.cpp sampledFields): s = 0 at the neck (its value is the neck displacement), the cap
// carries the value at its base J, and the outer samples follow by arc length. The nodes here are written on the same
// meridian: the neck (s = 0, axial = neckDisp), J (the first outer sample's shape, since the table path carries the
// cap by its base), and every outer front sample. The outer arc length is a chord sum from J; the engine normalises
// by the full mesh length, which adds the remainder of the last element (about 0.1 %), so the table round trip is
// accurate to that order and not exact. The radial component comes from the forward normal:
//   normal = w·N_r + u·N_z,  N = (N_r, N_z) = (−dz/ds, dr/ds)  (the convention of speaker_mesh.cpp).
// Where |N_r| < kMinShapeNormal the normal does not constrain w, so w is set to zero there.
std::vector<ModalEntry> modalTableOf(const SpeakerPreset& sp, const structure::StructuralModes& modes) {
    std::vector<ModalEntry> table;
    const std::size_t S = modes.r.size();
    const std::size_t M = modes.omega.size();
    const ConeGeometry& g = sp.geometry;
    if (M < 2 || S < 3 || modes.axialDisp.size() < M || modes.normalDisp.size() < M) return table;
    // Outer front samples (cone and surround). Dust-cap samples (r < r_dc) take the base value in the table path.
    std::vector<std::size_t> outer;
    for (std::size_t i = 0; i < S; ++i)
        if (modes.r[i] >= g.dustCapRadius) outer.push_back(i);
    if (outer.size() < 2) return table;

    // Meridian arc length: from the neck through J, then along the outer samples. Normalised to 1 at the last sample.
    const double arcJ = coneArcLength(g, g.neckRadius, g.dustCapRadius);
    std::vector<double> sOuter(outer.size(), 0.0);
    double acc = arcJ;
    double px = g.dustCapRadius, pz = structure::coneSurfaceZ(g, g.dustCapRadius);
    for (std::size_t q = 0; q < outer.size(); ++q) {
        const std::size_t i = outer[q];
        acc += std::hypot(modes.r[i] - px, modes.z[i] - pz);
        px = modes.r[i];
        pz = modes.z[i];
        sOuter[q] = acc;
    }
    const double total = acc;
    const double sJ = arcJ / total;

    // z-component of the unit tangent along increasing s (central differences, one-sided at the ends).
    std::vector<double> tz(outer.size(), 0.0);
    for (std::size_t q = 0; q < outer.size(); ++q) {
        const std::size_t a = q == 0 ? 0 : q - 1;
        const std::size_t b = q + 1 >= outer.size() ? outer.size() - 1 : q + 1;
        const double dr = modes.r[outer[b]] - modes.r[outer[a]];
        const double dz = modes.z[outer[b]] - modes.z[outer[a]];
        const double len = std::hypot(dr, dz);
        tz[q] = len > 0.0 ? dz / len : 0.0;
    }

    for (std::size_t n = 1; n < M; ++n) {
        ModalEntry e;
        e.frequency = modes.omega[n] / kTwoPi;
        e.lossFactor = modes.lossFactor[n];
        e.modalMass = modes.modalMass[n];
        e.nodalCircles = -1;
        std::vector<double> radialOuter(outer.size(), 0.0);
        for (std::size_t q = 0; q < outer.size(); ++q) {
            const std::size_t i = outer[q];
            const double Nr = -tz[q];
            if (std::abs(Nr) >= kMinShapeNormal)
                radialOuter[q] = (modes.normalDisp[n][i] - modes.axialDisp[n][i] * modes.normalZ[i]) / Nr;
        }
        e.s.push_back(0.0);
        e.axial.push_back(modes.neckDisp[n]);
        e.radial.push_back(radialOuter[0]);
        e.s.push_back(sJ);
        e.axial.push_back(modes.axialDisp[n][outer[0]]);
        e.radial.push_back(radialOuter[0]);
        for (std::size_t q = 0; q < outer.size(); ++q) {
            e.s.push_back(sOuter[q] / total);
            e.axial.push_back(modes.axialDisp[n][outer[q]]);
            e.radial.push_back(radialOuter[q]);
        }
        table.push_back(std::move(e));
    }
    return table;
}

std::string num(double v, int precision, bool fixed = true) {
    std::ostringstream s;
    if (fixed) s << std::fixed;
    s << std::setprecision(precision) << v;
    return s.str();
}

std::string padRight(const std::string& text, std::size_t width) {
    return text.size() >= width ? text : text + std::string(width - text.size(), ' ');
}

std::string padLeft(const std::string& text, std::size_t width) {
    return text.size() >= width ? text : std::string(width - text.size(), ' ') + text;
}

} // namespace

const char* paramName(Param p) { return info(p).name; }
const char* paramUnit(Param p) { return info(p).unit; }

std::vector<Param> defaultFreeParams() {
    return {Param::ConeYoungsModulus,        Param::ConeDensity,          Param::ConeThickness,
            Param::ConeLossFactor,           Param::DustCapYoungsModulus, Param::DustCapLossFactor,
            Param::SurroundYoungsModulus,    Param::SurroundLossFactor,   Param::Flare,
            Param::SurroundStiffnessFraction};
}

FitResult fitBreakup(const SpeakerPreset& start, const Measurement& meas, const Condition& c, const FitOptions& o) {
    if (o.free.empty()) throw std::invalid_argument("fitBreakup: no free parameters");
    for (std::size_t i = 0; i < o.free.size(); ++i)
        for (std::size_t j = i + 1; j < o.free.size(); ++j)
            if (o.free[i] == o.free[j]) throw std::invalid_argument("fitBreakup: a parameter is listed twice");
    if (o.starts < 1) throw std::invalid_argument("fitBreakup: starts must be at least 1");
    if (o.maxIterations < 1) throw std::invalid_argument("fitBreakup: maxIterations must be at least 1");
    if (!(o.priorWeight >= 0.0)) throw std::invalid_argument("fitBreakup: priorWeight must be non-negative");
    if (!(o.bandLowHz > 0.0) || !(o.bandHighHz > o.bandLowHz))
        throw std::invalid_argument("fitBreakup: the band must satisfy 0 < bandLowHz < bandHighHz");
    if (!(o.sampleRate > 0.0) || o.nfft < 16 || (o.nfft & (o.nfft - 1)) != 0)
        throw std::invalid_argument("fitBreakup: sampleRate must be positive and nfft a power of two >= 16");
    if (!(c.volts > 0.0) || !(c.distance > 0.0))
        throw std::invalid_argument("fitBreakup: drive voltage and distance must be positive");
    if (meas.frequency.size() != meas.levelDb.size() || meas.frequency.size() < 2)
        throw std::invalid_argument("fitBreakup: the measurement needs at least two frequency/level pairs");
    if (!(start.Bl > 0.0) || !(start.Mms > 0.0) || !(start.Cms > 0.0) || !(start.Sd > 0.0))
        throw std::invalid_argument("fitBreakup: the speaker preset needs positive Bl, Mms, Cms and Sd");

    Problem P;
    P.start = start;
    std::vector<std::string> notes;
    if (P.start.breakupModel != BreakupModelKind::ShellFE) {
        // The fit adjusts the ShellFE material parameters, so any other input is fitted as ShellFE (and says so).
        notes.push_back("input breakupModel is not shell-fe; the fit uses the shell-fe breakup model");
        P.start.breakupModel = BreakupModelKind::ShellFE;
    }
    P.cond = c;
    P.opt = o;
    P.setup = buildSetup(meas, o);

    FitResult result;
    result.params = o.free;
    result.warnings = notes;
    const std::size_t nPar = o.free.size();
    for (std::size_t j = 0; j < nPar; ++j) {
        const ParamInfo& pi = info(o.free[j]);
        double v = getParam(start, o.free[j]);
        if (!std::isfinite(v) || v < pi.lo || v > pi.hi) {
            const double clamped = std::isfinite(v) ? std::clamp(v, pi.lo, pi.hi) : pi.lo;
            result.warnings.push_back(std::string(pi.name) + " = " + num(v, 6, false) +
                                      " is outside the search bounds; the start is clamped to " +
                                      num(clamped, 6, false));
            v = clamped;
            setParam(P.start, o.free[j], v);
        }
        P.x0.push_back(std::log(v + pi.shift));
        P.xlo.push_back(std::log(pi.lo + pi.shift));
        P.xhi.push_back(std::log(pi.hi + pi.shift));
    }

    // Deterministic starts: start 0 is the input preset; start s > 0 offsets each parameter by ±kStartOffset in ln,
    // the sign alternating by parameter and by start, clamped to the bounds.
    std::vector<RunResult> runs;
    int evaluations = 0;
    for (int s = 0; s < o.starts; ++s) {
        std::vector<double> xs(nPar);
        for (std::size_t j = 0; j < nPar; ++j) {
            const bool plus = ((j + static_cast<std::size_t>(s)) % 2) == 0;
            const double offset = s == 0 ? 0.0 : (plus ? kStartOffset : -kStartOffset);
            xs[j] = std::clamp(P.x0[j] + offset, P.xlo[j], P.xhi[j]);
        }
        runs.push_back(levenbergMarquardt(P, xs, s));
        evaluations += runs.back().evaluations;
    }

    // The winner is the lowest total cost (objective plus prior), the first of equal cost (deterministic).
    std::size_t best = 0;
    for (std::size_t s = 1; s < runs.size(); ++s)
        if (runs[s].cost < runs[best].cost) best = s;
    const RunResult& win = runs[best];
    if (!win.ev.feasible)
        throw std::runtime_error("fitBreakup: no start reached a feasible parameter set (the shell model rejects "
                                 "every point tried); check the speaker preset and the measured curve");

    result.winningStart = static_cast<int>(best);
    result.evaluations = evaluations;
    result.iterations = win.iterations;
    result.converged = win.converged;
    result.rmsDb = win.ev.rmsDb;
    result.pointsFitted = P.setup.fit.size();
    result.pointsOutsideBand = P.setup.measuredOutside;
    for (const RunResult& r : runs) result.startRmsDb.push_back(r.ev.rmsDb);
    for (std::size_t j = 0; j < nPar; ++j) {
        result.values.push_back(std::exp(win.x[j]) - info(o.free[j]).shift);
        result.startValues.push_back(std::exp(win.x0[j]) - info(o.free[j]).shift);
    }
    result.warnings.insert(result.warnings.end(), win.ev.warnings.begin(), win.ev.warnings.end());

    // Level difference over 500 Hz–1 kHz (reported, not fitted) and the 1/3-octave residuals, on the fitted points.
    double levelSum = 0.0;
    std::size_t levelCount = 0;
    for (std::size_t j = 0; j < P.setup.fit.size(); ++j) {
        const double f = P.setup.gridHz[P.setup.fit[j]];
        if (f >= 500.0 && f <= 1000.0) {
            levelSum += win.ev.residual[j];
            ++levelCount;
        }
    }
    result.levelDifferenceDb = levelCount > 0 ? levelSum / static_cast<double>(levelCount) : kNaN;
    for (double centre : kThirdOctaveHz) {
        if (centre < o.bandLowHz * 0.999 || centre > o.bandHighHz * 1.001) continue;
        const double lo = centre * std::exp2(-1.0 / 6.0), hi = centre * std::exp2(1.0 / 6.0);
        double sum = 0.0;
        std::size_t count = 0;
        for (std::size_t j = 0; j < P.setup.fit.size(); ++j) {
            const double f = P.setup.gridHz[P.setup.fit[j]];
            if (f >= lo && f <= hi) {
                sum += win.ev.residual[j];
                ++count;
            }
        }
        if (count > 0) result.bands.push_back(BandResidual{centre, sum / static_cast<double>(count)});
    }

    // Output preset: fitted materials, generic = false, provenance, voice-coil mass derived from M_md (voiceCoilMass < 0).
    SpeakerPreset fitted = presetAt(P, win.x);
    fitted.generic = false;
    fitted.voiceCoilMass = -1.0;
    const std::string date = o.date.empty() ? todayUtc() : o.date;
    fitted.provenance =
        (o.source.empty() ? std::string("digitized on-axis curve") : o.source) + ", breakup fit " + date;
    if (o.emitModalTable) {
        const Air air = makeAir();
        const driver::DerivedTS ts = driver::deriveTS(fitted, air);
        structure::StructureOptions so;
        so.fMax = std::min(0.5 * o.sampleRate, constants::kStructureFMaxCapHz);
        so.elementsPerBendingWavelength = o.elementsPerBendingWavelength;
        const structure::StructuralModes modes = structure::computeModes(fitted, ts.Mmd, so);
        result.modalTable = modalTableOf(fitted, modes);
        if (result.modalTable.empty()) {
            result.warnings.push_back("modal table: the shell model has no breakup modes below the structure fMax");
        } else {
            // The table is carried next to the fitted shell model, which stays the active breakup model. The table
            // is an approximation of the FE modes (§3.3 convention, see modalTableOf), so the engine must not replace
            // the fitted physics with it by default: switch breakupModel to modal-table by hand to use the table.
            fitted.modalTable = result.modalTable;
            result.warnings.push_back("modal table is written next to the active shell-fe model; it is approximate and "
                                      "is used only when breakupModel is set to modal-table");
        }
    }
    result.preset = fitted;
    return result;
}

const char* limitationText() {
    return "Limitation (MODEL section 15, item 9): Fitted breakup parameters are effective values (magnitude-only "
           "data is non-unique).";
}

std::string formatReport(const FitResult& r, const Condition& c, const FitOptions& o) {
    std::string out;
    const auto line = [&out](const std::string& text) {
        out += text;
        out += '\n';
    };
    line("breakup fit (MODEL section 3.5)");
    line("  condition        " + std::string(c.baffle == Baffle::IEC ? "IEC 1.65 x 1.35 m baffle" : "infinite baffle") +
         ", " + num(c.distance, 3) + " m on axis, " + num(c.volts, 3) + " V");
    line("  objective band   " + num(o.bandLowHz, 0) + " to " + num(o.bandHighHz, 0) +
         " Hz, 1/6-octave smoothed, " + std::to_string(r.pointsFitted) + " points (" +
         std::to_string(r.pointsOutsideBand) + " measured points outside the band, not fitted)");
    line("  forward grid     " + num(o.sampleRate, 0) + " Hz sample rate, nfft " + std::to_string(o.nfft) +
         ", waveguide anchors every " + num(o.waveguide.anchorSpacingHz, 0) + " Hz");
    line("parameters (start -> fitted; search bounds)");
    for (std::size_t j = 0; j < r.params.size(); ++j) {
        const ParamInfo& pi = info(r.params[j]);
        line("  " + padRight(pi.name, 26) + padLeft(num(r.startValues[j], 6, false), 14) + " -> " +
             padLeft(num(r.values[j], 6, false), 14) + "  " + std::string(pi.unit) + "  [" +
             num(pi.lo, 6, false) + ", " + num(pi.hi, 6, false) + "]");
    }
    line("result");
    line("  RMS residual     " + num(r.rmsDb, 3) + " dB (1/6-octave smoothed, prior excluded)");
    const std::string levelText =
        std::isfinite(r.levelDifferenceDb) ? num(r.levelDifferenceDb, 2) + " dB" : std::string("n/a");
    line("  level 500 Hz to 1 kHz   " + levelText + " (model minus measured; reported, not fitted)");
    std::string perStart;
    for (double v : r.startRmsDb) perStart += " " + num(v, 3);
    line("  winning start    " + std::to_string(r.winningStart + 1) + " of " + std::to_string(r.startRmsDb.size()) +
         " (RMS per start:" + perStart + " dB)");
    line("  iterations       " + std::to_string(r.iterations) +
         (r.converged ? " (converged)" : " (iteration limit)") + ", forward evaluations " +
         std::to_string(r.evaluations));
    line("per 1/3-octave residual (model minus measured)");
    for (const BandResidual& b : r.bands) {
        const std::string sign = b.residualDb >= 0.0 ? "+" : "";
        line("  " + padLeft(num(b.centreHz, 0), 6) + " Hz  " + padLeft(sign + num(b.residualDb, 2), 7) + " dB");
    }
    line("output");
    line("  generic          false");
    line("  provenance       " + r.preset.provenance);
    line("  voice-coil mass  derived so that shell + voice coil = M_md (voiceCoilMass < 0)");
    line("  breakup model    shell-fe (MODEL section 3.2), the fitted model");
    if (!r.modalTable.empty())
        line("  modal table      " + std::to_string(r.modalTable.size()) +
             " modes written (MODEL section 3.3, approximate, not active)");
    for (const std::string& w : r.warnings) line("warning: " + w);
    line(limitationText());
    return out;
}

} // namespace bw::fit
