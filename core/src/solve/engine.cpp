// IrEngine: assembles the sub-models and solves the coupled system per frequency (MODEL.md §6),
// then hands the finished spectrum to synth (MODEL §11). Geometry enters only through the sub-models;
// nothing here shapes the response after the solve (constraint test 7).
#include "boxwright/engine.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <memory>
#include <functional>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/json.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/linalg.hpp"
#include "boxwright/mic/mic.hpp"
#include "boxwright/panel/coupling.hpp"
#include "boxwright/panel/radiation.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/synth/synth.hpp"
#include "boxwright/waveguide/waveguide.hpp"

namespace bw {

namespace {

uint64_t fnv1a(const std::string& s, uint64_t h = 1469598103934665603ULL) {
    for (unsigned char ch : s) {
        h ^= ch;
        h *= 1099511628211ULL;
    }
    return h;
}

uint64_t hashJson(const nlohmann::json& j, uint64_t seed = 1469598103934665603ULL) { return fnv1a(j.dump(), seed); }

uint64_t hashDoubles(const double* v, std::size_t n, uint64_t h) {
    for (std::size_t i = 0; i < n; ++i) {
        const double d = v[i];
        unsigned char b[sizeof(double)];
        std::memcpy(b, &d, sizeof(double));
        for (unsigned char ch : b) {
            h ^= ch;
            h *= 1099511628211ULL;
        }
    }
    return h;
}
uint64_t hashDoubles(std::initializer_list<double> v, uint64_t h) { return hashDoubles(v.begin(), v.size(), h); }
uint64_t hashDoubles(const std::vector<double>& v, uint64_t h) { return hashDoubles(v.data(), v.size(), h); }

synth::NormMode toNorm(Normalization n) {
    switch (n) {
    case Normalization::Peak: return synth::NormMode::Peak;
    case Normalization::Loudness: return synth::NormMode::Loudness;
    default: return synth::NormMode::None;
    }
}

// Plane tolerance (m) for the microphone against the aperture planes: heights come from differences of the cabinet
// geometry, so a capsule placed at a baffle plane reaches it only up to rounding.
constexpr double kMicPlaneTol = 1e-9;
// Mouth-disc quadrature of the cross path (MODEL §8.1): radial Gauss–Legendre × uniform azimuth.
constexpr int kMouthRadial = 6;
constexpr int kMouthAzimuth = 12;

// Gauss–Legendre nodes and weights on [−1, 1] (Newton iteration on P_n; deterministic, no tables).
void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& wt) {
    x.assign(static_cast<std::size_t>(n), 0.0);
    wt.assign(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double dp = 1.0;
        for (int iter = 0; iter < 100; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            dp = n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / dp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        x[static_cast<std::size_t>(i)] = z;
        wt[static_cast<std::size_t>(i)] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
}

// Frame of one driver (MODEL §5.6.1, §5.6.3, §5.6.6(a)): the outer centre C on the baffle and R = [x̂ t̂ n̂], n̂ the driver's
// axis. The aperture centre is A = C + s·n̂ with s = apertureZ − baffleFrontZ, as the planar code always had it. A driver on the
// tilted plane of the slanted box has n̂ = (0, sinθ, cosθ) and t̂ = (0, cosθ, −sinθ); every other driver has n̂ = ẑ, t̂ = ŷ and
// C = (x, y, 0), and then every transform below reduces to the identity on the coordinates the planar code used.
struct DriverFrame {
    Vec3 C, x, t, n;  // outer centre and the columns of R = [x̂ t̂ n̂]
    double s = 0.0;   // aperture centre offset along n̂, m

    Vec3 aperture() const { return C + n * s; }
    // Coordinates relative to the aperture centre in the driver's frame: x_ℓ = R^T(x − A), so z_ℓ = 0 is the aperture plane.
    Vec3 apertureLocal(const Vec3& p) const {
        const Vec3 v = p - C;
        return Vec3{v.dot(x), v.dot(t), v.dot(n) - s};
    }
    Vec3 localDir(const Vec3& v) const { return Vec3{v.dot(x), v.dot(t), v.dot(n)}; }
    Vec3 globalPoint(const Vec3& q) const { return C + x * q.x + t * q.y + n * q.z; }  // q in the frame origin C
    Vec3 globalDir(const Vec3& v) const { return x * v.x + t * v.y + n * v.z; }
};

// Points on the disc of radius a in the mouth plane of driver `frame`, with weights summing to 1: Σ_q w_q p(y_q) is the
// average of p over the disc, the plane-mode projection of the mouth field (MODEL §8.1). The disc is spanned by the
// driver's x̂ and t̂ about its aperture centre. Radial nodes carry the r dr measure.
void mouthQuadrature(const DriverFrame& frame, double a, std::vector<Vec3>& pts, std::vector<double>& w) {
    std::vector<double> x, wt;
    gaussLegendre(kMouthRadial, x, wt);
    pts.clear();
    w.clear();
    const Vec3 A = frame.aperture();
    for (int k = 0; k < kMouthRadial; ++k) {
        const std::size_t kk = static_cast<std::size_t>(k);
        const double r = 0.5 * a * (1.0 + x[kk]);
        const double radialW = 0.5 * a * wt[kk] * r;  // ∫ f(r) r dr ≈ Σ radialW · f(r)
        for (int l = 0; l < kMouthAzimuth; ++l) {
            const double phi = kTwoPi * static_cast<double>(l) / kMouthAzimuth;
            pts.push_back(A + frame.x * (r * std::cos(phi)) + frame.t * (r * std::sin(phi)));
            w.push_back(radialW * 2.0 / (a * a * kMouthAzimuth));
        }
    }
}

// Cosine below which a cross-plane factor is taken as zero (MODEL §5.6.6(c)). Apertures in one plane have c = 0 in exact
// arithmetic and only a rounding error of order 1e-17 in floating point, which must not switch a half-space factor off.
constexpr double kCosTol = 1e-12;

// Front mutual impedance between the apertures of drivers i and j (MODEL §5.6.6(c)): the §6.2 form with the in-plane factors
// of each aperture, c_i = n̂_i·û and c_j = n̂_j·(−û), û the unit vector from the outer centre of i toward that of j. For
// coplanar drivers c = 0 and this is exactly mutualPistonImpedance (§6.2).
cplx frontMutualImpedance(const DriverFrame& fi, const DriverFrame& fj, double ai, double aj, double k, const Air& air) {
    const Vec3 sep = fj.C - fi.C;
    const double d = sep.norm();
    const Vec3 u = sep * (1.0 / d);
    double ci = fi.n.dot(u);
    double cj = fj.n.dot(u * -1.0);
    if (std::abs(ci) < kCosTol) ci = 0.0;
    if (std::abs(cj) < kCosTol) cj = 0.0;
    return radiation::crossPlaneMutualImpedance(k, ai, aj, ci, cj, d, air);
}

// Per-driver radiation transfer to the microphone (all diaphragm quadrature points already summed with
// weights and pattern-combined: H contribution = Σ_m U_ap,m · mic[m]).
struct DriverRadiation {
    bool interior = false;                       // mic inside this driver's front waveguide
    std::vector<std::vector<cplx>> apertureMic;  // [m][k] mic output per unit aperture modal velocity
    std::vector<cplx> diffractionMic;            // [k] mic output per unit aperture volume velocity
    std::vector<cplx> interiorOp;                // interior case: [k·M + n] mic output per unit modal velocity
    double minDelay = 1e9;
    // Cross paths into this waveguide, set on the driver whose waveguide holds the capsule (MODEL §8.1):
    //   crossMouth[j][m][k]: pressure at this mouth per unit aperture velocity of profile m of driver j (disc average);
    //   crossWeight[q] = w_q (α + (1−α) m̂·ẑ) and crossDelay[q] = (z_mouth − z_q)/c for each capsule point in the waveguide.
    std::vector<std::vector<std::vector<cplx>>> crossMouth;
    std::vector<double> crossWeight, crossDelay;
    // Constant depth (MODEL §8.1): when every capsule point sits at one delay, the inward sum collapses to one phasor,
    // crossSingleWeight · e^{−jω crossSingleDelay}. The per-bin cost is then O(1), not O(capsule points).
    bool crossSingle = false;
    double crossSingleWeight = 0.0, crossSingleDelay = 0.0;
};

struct RearRadiation {
    std::vector<std::vector<cplx>> patchMic;     // [patch][k] mic output per unit outward volume velocity (MODEL §8.5)
};

// Structural modal reduction of one front path on one grid (MODEL §6.1). Per bin, the cone-mode system
// (Z_0 + diag(in-vacuo modal impedances) + Z^f) A = [φ_vc, q] is solved once and kept as the scalars of the
// reduced driver equations and as aperture-space vectors T·A. It depends on the speaker, the front path and the
// grid only, so cavity, mic, amp and wiring changes never repeat it (MODEL §12.1: L1 layer).
// Worker threads for the per-bin modal reduction (ARCHITECTURE §4.2: a small fixed pool, bins partitioned).
constexpr unsigned kReductionThreads = 4;
constexpr bool kReuseEvenBins = true;

// Executor for the waveguide's independent anchor solves (WaveguideOptions::parallelFor). The module creates no
// threads (AGENTS.md); this small fixed pool does, with an interleaved partition. It captures nothing, so a cached
// FrontPath may keep it. Every index writes its own slot, so the result does not depend on the thread count.
void anchorPool(int count, const std::function<void(int)>& body) {
    const unsigned hw = std::thread::hardware_concurrency();
    const int T = static_cast<int>(std::clamp(hw == 0 ? 1u : hw, 1u, kReductionThreads));
    if (T == 1 || count < 2) {
        for (int i = 0; i < count; ++i) body(i);
        return;
    }
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t)
        pool.emplace_back([&body, count, T, t] {
            for (int i = t; i < count; i += T) body(i);
        });
    for (auto& th : pool) th.join();
}

struct ModalReduction {
    int nfft = 0, M = 0, Nap = 0;
    bool keepA = false;                       // full modal vectors kept (needed for an interior mic)
    std::vector<cplx> alpha, alphaP, b, c;    // [k]: q·A_φ, φ·A_q, q·A_q, φ·A_φ
    std::vector<cplx> tPhi, tQ;               // [k·Nap + m]: (T A_φ)_m, (T A_q)_m
    std::vector<cplx> aPhi, aQ;               // [k·M + n] when keepA
    std::vector<unsigned char> ok;            // 0: singular bin
};

void reduceBins(const waveguide::FrontPath& fp, const structure::StructuralModes& modes, const SpeakerPreset& sp,
                const driver::DerivedTS& ts, const FrequencyGrid& grid, ModalReduction& R, std::size_t k0,
                std::size_t k1, std::size_t step, std::size_t offset) {
    const int M = R.M, Nap = R.Nap;
    std::vector<cplx> Zf, Zmod, rhs, T;
    for (std::size_t k = k0 + offset; k < k1; k += step) {
        if (k == 0) { R.ok[0] = 0; continue; }
        const double w = grid.omega(k);
        fp.frontLoad(k, Zf);
        Zmod.assign(Zf.begin(), Zf.begin() + static_cast<std::ptrdiff_t>(M) * M);
        Zmod[0] += driver::rigidModeImpedance(sp, ts, w);
        for (int n = 1; n < M; ++n)
            Zmod[n * M + n] += modes.modalMass[n] *
                               (kJ * w + modes.omega[n] * modes.omega[n] * cplx{1.0, modes.lossFactor[n]} / (kJ * w));
        rhs.assign(static_cast<std::size_t>(M) * 2, cplx{});
        for (int n = 0; n < M; ++n) {
            rhs[n * 2 + 0] = modes.neckDisp[n];
            rhs[n * 2 + 1] = modes.volumeDisp[n];
        }
        if (!linalg::solve(Zmod, M, rhs, 2)) { R.ok[k] = 0; continue; }
        cplx al{}, alp{}, bb{}, cc{};
        for (int n = 0; n < M; ++n) {
            const cplx ap = rhs[n * 2 + 0], aq = rhs[n * 2 + 1];
            al += modes.volumeDisp[n] * ap;
            alp += modes.neckDisp[n] * aq;
            bb += modes.volumeDisp[n] * aq;
            cc += modes.neckDisp[n] * ap;
            if (R.keepA) {
                R.aPhi[k * M + n] = ap;
                R.aQ[k * M + n] = aq;
            }
        }
        R.alpha[k] = al; R.alphaP[k] = alp; R.b[k] = bb; R.c[k] = cc;
        fp.apertureTransfer(k, T);
        for (int m = 0; m < Nap; ++m) {
            cplx sp_{}, sq{};
            for (int n = 0; n < M; ++n) {
                sp_ += T[m * M + n] * rhs[n * 2 + 0];
                sq += T[m * M + n] * rhs[n * 2 + 1];
            }
            R.tPhi[k * Nap + m] = sp_;
            R.tQ[k * Nap + m] = sq;
        }
        R.ok[k] = 1;
    }
}

// Builds the reduction for `grid`. If `prev` holds the same front path on the grid of half the size, its bins are
// the even bins of the new grid (identical frequencies, identical arithmetic) and are copied; only odd bins are
// solved. Bins are independent, so they are split across up to `threads` workers without changing any result
// (MODEL §11.5).
std::shared_ptr<ModalReduction> buildReduction(const waveguide::FrontPath& fp, const structure::StructuralModes& modes,
                                               const SpeakerPreset& sp, const driver::DerivedTS& ts,
                                               const FrequencyGrid& grid, bool keepA, const ModalReduction* prev,
                                               int threads) {
    auto R = std::make_shared<ModalReduction>();
    const std::size_t K = grid.numBins();
    R->nfft = static_cast<int>(2 * (K - 1));
    R->M = fp.numStructuralModes();
    R->Nap = fp.numApertureModes();
    R->keepA = keepA;
    R->alpha.assign(K, {}); R->alphaP.assign(K, {}); R->b.assign(K, {}); R->c.assign(K, {});
    R->tPhi.assign(K * R->Nap, {}); R->tQ.assign(K * R->Nap, {});
    if (keepA) { R->aPhi.assign(K * R->M, {}); R->aQ.assign(K * R->M, {}); }
    R->ok.assign(K, 0);
    std::size_t step = 1;
    // Reuse is exact because the front path's value at a frequency does not depend on the grid it is bound to
    // (absolute waveguide anchors, MODEL §4.2): bin 2j of the doubled grid has bit-identical frequency and inputs.
    if (kReuseEvenBins && prev && prev->nfft * 2 == R->nfft && prev->M == R->M && prev->Nap == R->Nap && (prev->keepA || !keepA)) {
        const int M = R->M, Nap = R->Nap;
        for (std::size_t j = 0; 2 * j < K; ++j) {
            const std::size_t k = 2 * j;
            R->alpha[k] = prev->alpha[j]; R->alphaP[k] = prev->alphaP[j]; R->b[k] = prev->b[j]; R->c[k] = prev->c[j];
            R->ok[k] = prev->ok[j];
            for (int m = 0; m < Nap; ++m) { R->tPhi[k * Nap + m] = prev->tPhi[j * Nap + m]; R->tQ[k * Nap + m] = prev->tQ[j * Nap + m]; }
            if (keepA)
                for (int n = 0; n < M; ++n) { R->aPhi[k * M + n] = prev->aPhi[j * M + n]; R->aQ[k * M + n] = prev->aQ[j * M + n]; }
        }
        step = 2;  // odd bins only
    }
    const std::size_t offset = step == 2 ? 1 : 0;
    // Interleaved partition (bin k → worker (k/step) mod T) balances the cost, which grows with frequency.
    const int T = std::max(1, threads);
    if (T == 1) {
        reduceBins(fp, modes, sp, ts, grid, *R, 0, K, step, offset);
    } else {
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] {
                reduceBins(fp, modes, sp, ts, grid, *R, 0, K, step * static_cast<std::size_t>(T),
                           offset + step * static_cast<std::size_t>(t));
            });
        for (auto& th : pool) th.join();
    }
    return R;
}

// Per-grid cache: one entry per N_fft under one base key (the layer's inputs without the grid). The aliasing loop
// visits N_fft = 4N, 8N, … on every generate (MODEL §11.4) and always starts from 4N, so a regeneration that
// changes only a later layer finds every grid of the loop here. Entries are pure functions of (base, N_fft), so a
// hit returns exactly what a cold engine would compute: the output does not depend on cache history (§11.5).
template <typename T>
struct GridCache {
    uint64_t base = 0;
    std::map<int, std::shared_ptr<T>> byNfft;
    std::shared_ptr<T> find(uint64_t b, int nfft) const {
        if (b != base) return nullptr;
        const auto it = byNfft.find(nfft);
        return it == byNfft.end() ? nullptr : it->second;
    }
    void put(uint64_t b, int nfft, std::shared_ptr<T> v) {
        if (b != base) {
            byNfft.clear();
            base = b;
        }
        byNfft[nfft] = std::move(v);
    }
};

template <typename T>
struct CacheSlot {
    uint64_t key = 0;
    std::shared_ptr<T> value;
};

// Wall name for the diagnostics (MODEL §9.0).
const char* wallName(panel::WallId w) {
    switch (w) {
    case panel::WallId::Baffle: return "baffle";
    case panel::WallId::Back: return "back";
    case panel::WallId::Left: return "left";
    case panel::WallId::Right: return "right";
    case panel::WallId::Bottom: return "bottom";
    case panel::WallId::Top: return "top";
    }
    return "wall";
}

} // namespace

struct IrEngine::Impl {
    const std::atomic<bool>* cancel = nullptr;  // IrEngine::setCancelFlag
    CacheSlot<structure::StructuralModes> modes;
    CacheSlot<std::vector<std::shared_ptr<waveguide::FrontPath>>> fronts;
    CacheSlot<cavity::CavityModel> cav;
    GridCache<std::vector<cplx>> rearZ;  // Z^rear on the grid, [k·Nd² + i·Nd + j] (L2 × grid)
    GridCache<std::vector<std::shared_ptr<ModalReduction>>> red;  // per driver (shared between equal front paths)
    int frontsBoundNfft = 0;  // grid the cached FrontPaths are currently bound to
    struct Radiation {
        std::vector<DriverRadiation> drivers;
        RearRadiation rear;
        std::vector<std::string> warnings;  // re-emitted on every hit, once per generate
        int duct = -1;                      // driver whose waveguide holds the capsule (MODEL §8.1), or −1
    };
    GridCache<Radiation> rad;  // L3 × grid
    // Panel layers (MODEL §9.6): the wall geometry on the grid (plate modes, S, I, Z_a, G_n) and the mode transfers per
    // microphone pose and grid. Each entry is a pure function of its key (§11.5).
    GridCache<panel::PanelCoupling> panelCoupling;
    GridCache<panel::PanelTransfer> panelTransfer;
    // L3 interior anchor solves (grid-independent), keyed by exactly their inputs: the front path (L1 key and the
    // driver's mounting) and the capsule points in that driver's local frame. A cabinet edit that moves the driver and
    // the mic together (width, layout spacing) therefore hits. Bounded: entries are pure functions of their keys, so
    // which ones were evicted never changes an output (MODEL §11.5).
    std::map<uint64_t, std::shared_ptr<waveguide::FrontPath::InteriorAnchors>> interior;
    static constexpr std::size_t kInteriorEntries = 8;
    std::vector<cplx> lastH, lastZin;
    int lastNfft = 0;
};

uint64_t hashConfig(const CabinetConfig& c, const RenderSpec& spec) {
    nlohmann::json j = c;
    return hashDoubles({spec.sampleRate, static_cast<double>(spec.irLength)}, hashJson(j));
}

IrEngine::IrEngine() : impl_(new Impl) {}
IrEngine::~IrEngine() { delete impl_; }

std::vector<cplx> IrEngine::lastSpectrum() const { return impl_->lastH; }
std::vector<cplx> IrEngine::lastInputImpedance() const { return impl_->lastZin; }
int IrEngine::lastFftSize() const { return impl_->lastNfft; }
void IrEngine::setCancelFlag(const std::atomic<bool>* flag) noexcept { impl_->cancel = flag; }

IrResult IrEngine::generate(const CabinetConfig& configIn, const RenderSpec& spec) {
    const auto tStart = std::chrono::steady_clock::now();
    IrResult result;
    result.configHash = hashConfig(configIn, spec);

    CabinetConfig cfg = configIn;
    // Stage timing for the diagnostics (MODEL §12 budget table); not part of any numeric path.
    auto tMark = std::chrono::steady_clock::now();
    auto stage = [&](const char* name) {
        const auto now = std::chrono::steady_clock::now();
        const double ms = std::chrono::duration<double, std::milli>(now - tMark).count();
        tMark = now;
        auto& v = result.diag.stageMs;
        bool found = false;
        for (auto& st : v)
            if (!found && st.stage == name) { st.ms += ms; found = true; }
        if (!found) v.push_back({name, ms});
        // Cancellation point. Every stage stores its cache entries whole before it is marked here, so throwing leaves
        // each cache a pure function of its key (MODEL §11.5).
        if (impl_->cancel && impl_->cancel->load(std::memory_order_relaxed)) throw GenerationCancelled();
    };
    applyLayout(cfg);
    {
        auto errs = validate(cfg);
        if (!errs.empty()) {
            std::string msg = "invalid configuration:";
            for (auto& e : errs) msg += "\n  " + e;
            throw std::invalid_argument(msg);
        }
    }
    if (spec.irLength < 64 || spec.irLength > 65536) throw std::invalid_argument("irLength out of range");

    const Air air = makeAir(cfg.environment.temperatureC, cfg.environment.staticPressure);
    const SpeakerPreset& sp = cfg.speaker;
    const driver::DerivedTS ts = driver::deriveTS(sp, air);
    for (auto& w : ts.warnings) result.diag.warnings.push_back(w);
    const int Nd = static_cast<int>(cfg.cabinet.drivers.size());
    const double fs = spec.sampleRate;

    // Sub-config hashes for the cache layers (MODEL §12.1).
    nlohmann::json jall = cfg;
    const uint64_t hSpeaker = hashJson(jall["speaker"]);
    const uint64_t hEnv = hashJson(jall["environment"]);
    const uint64_t hModel = hashJson(jall["model"]);
    const uint64_t hCab = hashJson(jall["cabinet"]);
    const uint64_t hMount = hashJson(jall["mounting"]);
    const uint64_t hMic = hashJson(jall["mic"]);

    // ---------------- L0: structural modes ----------------
    // Keyed by exactly what computeModes reads (MODEL §12.1): the speaker, the rate (f_max), rigid-only, and M_md,
    // which depends on the air through the free-air load (driver::deriveTS), so a temperature change re-solves.
    const bool rigidOnly = !cfg.model.enableBreakup || sp.breakupModel == BreakupModelKind::RigidOnly;
    const uint64_t l0Key = hashDoubles({fs, rigidOnly ? 1.0 : 0.0, ts.Mmd}, hSpeaker);
    {
        const uint64_t key = l0Key;
        if (!impl_->modes.value || impl_->modes.key != key) {
            structure::StructureOptions so;
            so.fMax = std::min(fs / 2.0, 24000.0);
            so.rigidOnly = rigidOnly;
            impl_->modes.value = std::make_shared<structure::StructuralModes>(structure::computeModes(sp, ts.Mmd, so));
            impl_->modes.key = key;
        }
    }
    const structure::StructuralModes& modes = *impl_->modes.value;
    stage("setup + structure (L0)");
    for (auto& w : modes.warnings) result.diag.warnings.push_back(w);
    const int M = static_cast<int>(modes.omega.size());
    for (int n = 1; n < M; ++n) result.diag.coneModesHz.push_back(modes.omega[n] / kTwoPi);

    // ---------------- L2: cavity ----------------
    // The continuum's upper limit Ω_max = 2π·fs (MODEL §5.4) makes the cavity layer depend on the rate.
    const uint64_t cavKey = hashDoubles({spec.sampleRate}, hCab ^ (hMount * 7) ^ (hSpeaker * 13) ^ (hEnv * 17) ^ (hModel * 19));
    {
        const uint64_t key = cavKey;
        if (!impl_->cav.value || impl_->cav.key != key) {
            cavity::CavityOptions co;
            co.switchHz = cfg.model.cavitySwitchHz;
            co.maxModes = cfg.model.maxCavityModes;
            co.patchesX = cfg.model.openingPatchesX;
            co.patchesY = cfg.model.openingPatchesY;
            co.enableModes = cfg.model.enableCavityModes;
            co.sampleRateHz = spec.sampleRate;
            impl_->cav.value = std::make_shared<cavity::CavityModel>(cfg, air, co);
            impl_->cav.key = key;
        }
    }
    const cavity::CavityModel& cav = *impl_->cav.value;
    stage("cavity (L2)");
    result.diag.compliance = cav.compliance();
    result.diag.netVolume = cav.geometry().Vnet;
    for (auto& m : cav.lowestModes(11))
        if (m.nx + m.ny + m.nz > 0) result.diag.lowestCavityModes.push_back({m.nx, m.ny, m.nz, m.frequency});

    const bool openBack = cfg.cabinet.backType != BackType::Closed;
    const int P = openBack ? static_cast<int>(cav.openingPatches().size()) : 0;

    // ---------------- grid loop (aliasing control, MODEL §11.4) ----------------
    int nfft = synth::initialFftSize(spec.irLength);
    const int nfftMax = synth::maxFftSize(spec.irLength, fs);
    std::vector<cplx> H;
    synth::SynthResult sres;
    double bulkDelay = 0;
    std::vector<cplx> Zin;  // amp load per bin (diagnostics)
    // Panels (MODEL §9): enablePanels, cleared when the wall geometry is rejected (the walls are then rigid for this call).
    bool panelsOn = cfg.model.enablePanels;
    bool micBehindWarned = false;                   // one warning per call for the microphone placement
    std::shared_ptr<panel::PanelCoupling> pcFinal;  // the coupling of the final grid (diagnostics)
    std::vector<cplx> dZAll;                        // ΔZ of every bin of the current grid, N×N each (diagnostics)
    double panelWallSum = 0.0, panelDrvSum = 0.0;   // Σ P_wall and Σ P_drv over the bins of the current grid (MODEL §9.5)

    // Frames of every driver of the cabinet (MODEL §5.6.1, §5.6.6(a)). A driver on the tilted plane of a slanted box (y ≥ H/2) has
    // n̂ = (0, sinθ, cosθ), t̂ = (0, cosθ, −sinθ) and its outer centre on that plane; every other driver is planar, with
    // C = (x, y, 0), n̂ = ẑ and t̂ = ŷ, and then the frame is the identity on the cabinet axes. The aperture offset
    // s = apertureZ − baffleFrontZ is the planar code's own offset.
    const auto buildFrames = [&cfg](const auto& fronts) {
        const std::size_t count = cfg.cabinet.drivers.size();
        std::vector<DriverFrame> out(count);
        const bool tilted = cfg.cabinet.layout == Layout::L4x12Slant;
        const double hinge = 0.5 * cfg.cabinet.height;  // y_j = H/2 (MODEL §5.6.1)
        const double th = cfg.cabinet.slantAngleDeg * kPi / 180.0;
        for (std::size_t i = 0; i < count; ++i) {
            const auto& d = cfg.cabinet.drivers[i];
            DriverFrame f;
            f.x = Vec3{1.0, 0.0, 0.0};
            f.t = Vec3{0.0, 1.0, 0.0};
            f.n = Vec3{0.0, 0.0, 1.0};
            f.C = Vec3{d.x, d.y, 0.0};
            if (tilted && d.y >= hinge) {
                f.n = Vec3{0.0, std::sin(th), std::cos(th)};
                f.t = Vec3{0.0, std::cos(th), -std::sin(th)};
                f.C = Vec3{d.x, d.y, -(d.y - hinge) * std::tan(th)};  // z_out(y) of §5.6.1
            }
            const auto& g = fronts[i]->geometry();
            f.s = g.apertureZ - g.baffleFrontZ;
            out[i] = f;
        }
        return out;
    };

    // Exterior edge sums (MODEL §8.4, §8.5). The capsule quadrature enters them in the time domain, so each exterior driver and
    // each back-face patch is deposited once per render, on its first L3 miss. Every aliasing pass then only folds and transforms
    // the sum (EdgeDiffractionSum::spectra). Their inputs (driver centres, slanted outline, opening patches, quadrature, pose)
    // do not depend on nfft, so one set serves the whole aliasing loop.
    std::vector<std::unique_ptr<radiation::EdgeDiffractionSum>> frontSums;  // one per driver
    std::vector<std::unique_ptr<radiation::EdgeDiffractionSum>> rearSums;   // one per back-face opening patch
    int singularBins = 0;
    for (;;) {
        FrequencyGrid grid{fs, nfft};
        const std::size_t K = grid.numBins();

        // ---------------- L1: front paths ----------------
        // Keyed by exactly what the front paths read (MODEL §12.1): the structural modes (L0), the mounting section,
        // the air, the baffle thickness, each driver's effective mounting and the waveguide discretisation. Not the
        // whole cabinet: a width, depth or lining change must not re-solve the waveguide and the modal reduction.
        std::vector<double> l1Fields{fs, cfg.cabinet.baffleThickness, static_cast<double>(cfg.model.waveguideSections),
                                     static_cast<double>(cfg.model.waveguideMaxModes), static_cast<double>(Nd)};
        for (int i = 0; i < Nd; ++i) l1Fields.push_back(effectiveMounting(cfg, i) == Mounting::RearLoaded ? 1.0 : 0.0);
        const uint64_t l1Base = hashDoubles(l1Fields, l0Key ^ (hMount * 3) ^ (hEnv * 5) ^ (hSpeaker * 7));
        {
            // Anchors are absolute in frequency (MODEL §4.2), so one solve serves every grid of the aliasing loop and
            // every IR length; only the cheap re-interpolation (bindGrid) follows the grid.
            if (!impl_->fronts.value || impl_->fronts.key != l1Base) {
                auto v = std::make_shared<std::vector<std::shared_ptr<waveguide::FrontPath>>>();
                waveguide::WaveguideOptions wo;
                wo.sections = cfg.model.waveguideSections;
                wo.maxModes = cfg.model.waveguideMaxModes;
                wo.parallelFor = anchorPool;
                // Drivers with the same effective mounting share one FrontPath (identical geometry).
                std::shared_ptr<waveguide::FrontPath> byMount[2];
                for (int i = 0; i < Nd; ++i) {
                    const int mi = effectiveMounting(cfg, i) == Mounting::RearLoaded ? 1 : 0;
                    if (!byMount[mi])
                        byMount[mi] = std::make_shared<waveguide::FrontPath>(cfg, i, modes, fs, fs / 2.0, air, wo);
                    v->push_back(byMount[mi]);
                }
                impl_->fronts.value = v;
                impl_->fronts.key = l1Base;
                impl_->frontsBoundNfft = 0;
            }
            if (impl_->frontsBoundNfft != nfft) {
                const auto& fv = *impl_->fronts.value;
                for (int i = 0; i < Nd; ++i) {
                    bool seen = false;
                    for (int j = 0; j < i; ++j) seen = seen || fv[j] == fv[i];
                    if (!seen) fv[i]->bindGrid(grid);
                }
                impl_->frontsBoundNfft = nfft;
            }
        }
        const auto& fronts = *impl_->fronts.value;
        stage("waveguide (L1)");
        // Driver frames (MODEL §5.6.6(a)), from the front geometry of this pass.
        const std::vector<DriverFrame> frames = buildFrames(fronts);
        // Microphone pose in the cabinet frame (MODEL §10). The reference plane comes from the front path of the reference
        // speaker, so it needs L1. The driver radiation (L3) and the panel transfers (L2b) both take the pose from here. The
        // pose is built in the referenced driver's frame (offsets along its axis, §10) and mapped to the cabinet frame.
        const auto micPoseNow = [&]() {
            const int si = std::clamp(cfg.mic.speakerIndex, 0, Nd - 1);
            const auto& g0 = fronts[si]->geometry();
            double refZ = 0.0;
            switch (cfg.mic.reference) {
            case MicReference::DustCap: refZ = modes.dustCapApexZ - g0.baffleFrontZ; break;
            case MicReference::ConeRim: refZ = g0.apertureZ - g0.baffleFrontZ; break;
            case MicReference::BafflePlane: refZ = 0.0; break;
            }
            const DriverFrame& fr = frames[static_cast<std::size_t>(si)];
            mic::Pose out = mic::computePose(cfg.mic, Vec3{0.0, 0.0, 0.0}, refZ);
            out.position = fr.globalPoint(out.position);
            out.axis = fr.globalDir(out.axis);
            return out;
        };

        std::shared_ptr<Impl::Radiation> radHit;
        std::shared_ptr<std::vector<std::shared_ptr<ModalReduction>>> redHit;
        std::shared_ptr<std::vector<cplx>> rearHit;

        // ---------------- L3: radiation to the mic ----------------
        const radiation::BoxShape box{cfg.cabinet.width, cfg.cabinet.height, cfg.cabinet.depth};
        // Front outline of the slanted box (MODEL §5.6.6(b)): its wedges replace the box's front edges in the diffraction of
        // every driver. The slant is in radians for the wedge geometry.
        const bool slanted = cfg.cabinet.layout == Layout::L4x12Slant;
        const std::vector<radiation::Wedge> slantEdges =
            slanted ? radiation::slantedFrontEdges(cfg.cabinet.width, cfg.cabinet.height, cfg.cabinet.slantAngleDeg * kPi / 180.0)
                    : std::vector<radiation::Wedge>{};
        {
            const uint64_t radBase = hashDoubles({fs},
                                                 hMic ^ (hCab * 3) ^ (hMount * 5) ^ (hSpeaker * 7) ^ (hEnv * 11) ^ (hModel * 13));
            radHit = impl_->rad.find(radBase, nfft);
            if (!radHit) {
                auto radAll = std::make_shared<Impl::Radiation>();
                radAll->drivers.resize(Nd);
                frontSums.resize(static_cast<std::size_t>(Nd));
                auto* radv = &radAll->drivers;
                // Reference plane (MODEL §10): local z → cabinet z is z_cab = z_local − baffleFrontZ (micPoseNow).
                const mic::Pose pose = micPoseNow();
                const auto quad = mic::diaphragmQuadrature(pose, cfg.mic.model.capsuleRadius,
                                                           cfg.model.capsuleRadialNodes, cfg.model.capsuleAzimuthNodes);
                const double alpha = cfg.mic.model.pattern;

                // The capsule's waveguide (MODEL §4.2, §8.1, §5.6.6(a)): it is inside a driver's front waveguide when it lies on or
                // behind that driver's aperture plane and within the aperture radius, both measured in that driver's frame. The
                // apertures are disjoint, so at most one driver qualifies; `duct` is that driver or −1.
                int duct = -1;
                for (int i = 0; i < Nd && duct < 0; ++i) {
                    const Vec3 loc = frames[static_cast<std::size_t>(i)].apertureLocal(pose.position);
                    const bool onOrBehind = loc.z <= kMicPlaneTol;
                    if (onOrBehind && std::hypot(loc.x, loc.y) < fronts[i]->geometry().apertureRadius) duct = i;
                }
                radAll->duct = duct;
                for (int i = 0; i < Nd; ++i) {
                    DriverRadiation& dr = (*radv)[i];
                    const auto& gi = fronts[i]->geometry();
                    const DriverFrame& fi = frames[static_cast<std::size_t>(i)];
                    // The capsule's axis in this driver's frame: the waveguide and the Rayleigh integral are evaluated there.
                    const Vec3 axisLocal = fi.localDir(pose.axis);
                    const int Nap = fronts[i]->numApertureModes();
                    dr.interior = i == duct;
                    if (dr.interior) {
                        // Interior field (MODEL §4.2 item 3): diaphragm quadrature and pattern combined into one
                        // modal operator per bin; the local frame shares the cabinet axes (z offset only).
                        // Capsule points in the waveguide's own frame (MODEL §4.2): lateral offsets from the driver axis and the axial
                        // coordinate on the waveguide's z convention (z_local = z_cab + baffleFrontZ for a planar baffle).
                        std::vector<Vec3> lp;
                        std::vector<double> lw;
                        for (const auto& qp : quad) {
                            Vec3 wp = fi.localDir(qp.position - fi.C);
                            wp.z += gi.baffleFrontZ;
                            lp.push_back(wp);
                            lw.push_back(qp.weight);
                        }
                        // The anchor solves do not depend on the grid (MODEL §4.2): once per mic position, then bound
                        // to each grid of the aliasing loop.
                        // Axis-normal disc inside one section (MODEL §10): the closed form needs the centre and the radius only, so the
                        // key carries them instead of the quadrature points. The tag after α (1 quadrature, 2 closed form) keeps the two
                        // key spaces disjoint whatever the later entries are.
                        Vec3 centreLocal = fi.localDir(pose.position - fi.C);
                        centreLocal.z += gi.baffleFrontZ;
                        const double capRadius = cfg.mic.model.capsuleRadius;
                        const bool closedDisc = fronts[i]->discClosedFormApplies(centreLocal, capRadius, axisLocal);
                        std::vector<double> ik{effectiveMounting(cfg, i) == Mounting::RearLoaded ? 1.0 : 0.0,
                                               axisLocal.x, axisLocal.y, axisLocal.z, alpha, closedDisc ? 2.0 : 1.0};
                        if (closedDisc) {
                            ik.insert(ik.end(), {centreLocal.x, centreLocal.y, centreLocal.z, capRadius});
                        } else {
                            for (std::size_t q = 0; q < lp.size(); ++q) {
                                ik.push_back(lp[q].x);
                                ik.push_back(lp[q].y);
                                ik.push_back(lp[q].z);
                                ik.push_back(lw[q]);
                            }
                        }
                        const uint64_t intKey = hashDoubles(ik, l1Base);
                        std::shared_ptr<waveguide::FrontPath::InteriorAnchors> ia;
                        if (auto it = impl_->interior.find(intKey); it != impl_->interior.end()) ia = it->second;
                        if (!ia) {
                            ia = std::make_shared<waveguide::FrontPath::InteriorAnchors>(
                                closedDisc ? fronts[i]->interiorDiscAnchors(centreLocal, capRadius, axisLocal, alpha)
                                           : fronts[i]->interiorMicAnchors(lp, lw, axisLocal, alpha));
                            if (impl_->interior.size() >= Impl::kInteriorEntries) impl_->interior.clear();
                            impl_->interior[intKey] = ia;
                        }
                        fronts[i]->interiorMicOperator(*ia, dr.interiorOp);
                        const auto& outside = ia->outside;
                        if (!outside.empty())
                            radAll->warnings.push_back(std::to_string(outside.size()) +
                                                           " capsule quadrature points lie outside the waveguide and were "
                                                           "left out of the interior field");
                        // Onset lower bound (MODEL §11.3): no sound reaches a capsule point before the shortest
                        // straight path from the moving/radiating floor of the stair-case. Every section floor at
                        // z = sectionZ0[s] (annulus between the neighbouring radii; the first section is a disk)
                        // is a candidate; including the rigid steps only lowers the bound, which keeps it safe.
                        {
                            const auto& z0 = gi.sectionZ0;
                            const auto& rs = gi.sectionRadius;
                            double dmin = 1e9;
                            for (const auto& q : lp) {
                                const double rq = std::hypot(q.x, q.y);
                                for (std::size_t s = 0; s < z0.size() && s < rs.size(); ++s) {
                                    const double rIn = s == 0 ? 0.0 : std::min(rs[s - 1], rs[s]);
                                    const double rOut = s == 0 ? rs[0] : std::max(rs[s - 1], rs[s]);
                                    const double dr_ = rq < rIn ? rIn - rq : (rq > rOut ? rq - rOut : 0.0);
                                    dmin = std::min(dmin, std::hypot(q.z - z0[s], dr_));
                                }
                            }
                            dr.minDelay = dmin < 1e8 ? dmin / air.c : 0.0;
                        }
                        // Cross paths (MODEL §8.1, §5.6.6(a)): every other driver reaches this capsule only through this mouth. Capsule
                        // points outside the waveguide are left out, as in the interior field. The inward carry runs along this
                        // driver's axis, so the depth below the mouth and the axis projection are taken in its frame.
                        std::vector<char> inside(quad.size(), 1);
                        for (const std::size_t q : outside) inside[q] = 0;
                        const double axisZ = axisLocal.normalized().z;
                        dr.crossWeight.clear();
                        dr.crossDelay.clear();
                        double minDepth = 1e9, maxDepth = -1e9;  // shallowest and deepest capsule point below the mouth, m
                        for (std::size_t q = 0; q < quad.size(); ++q) {
                            if (!inside[q]) continue;
                            const double depth = std::max(0.0, -fi.apertureLocal(quad[q].position).z);
                            dr.crossWeight.push_back(quad[q].weight * (alpha + (1.0 - alpha) * axisZ));
                            dr.crossDelay.push_back(depth / air.c);
                            minDepth = std::min(minDepth, depth);
                            maxDepth = std::max(maxDepth, depth);
                        }
                        if (minDepth > 1e8) minDepth = 0.0;
                        // Constant depth (MODEL §8.1): an axis-normal disc parallel to the mouth puts every point at one delay, so the
                        // weights add up to one phasor. A spread above a picometre keeps the per-point sum.
                        dr.crossSingle = !dr.crossWeight.empty() && maxDepth - minDepth <= 1e-12;
                        if (dr.crossSingle) {
                            dr.crossSingleWeight = 0.0;
                            for (const double wq : dr.crossWeight) dr.crossSingleWeight += wq;
                            dr.crossSingleDelay = 0.5 * (minDepth + maxDepth) / air.c;
                        }
                        // The disc of this driver's mouth (MODEL §8.1), shared by every other driver's cross path.
                        std::vector<Vec3> disc;
                        std::vector<double> discW;
                        mouthQuadrature(fi, gi.apertureRadius, disc, discW);
                        dr.crossMouth.assign(static_cast<std::size_t>(Nd), {});
                        for (int j = 0; j < Nd; ++j) {
                            if (j == i) continue;
                            const auto& gj = fronts[j]->geometry();
                            const DriverFrame& fj = frames[static_cast<std::size_t>(j)];
                            // Driver j radiates into the half-space in front of its own plane only (MODEL §5.6.6(a), §8.1). Its path
                            // reaches this mouth only if the mouth centre lies on or in front of that plane; otherwise it is omitted.
                            if (fj.apertureLocal(fi.aperture()).z < -kMicPlaneTol) {
                                radAll->warnings.push_back("the aperture of driver " + std::to_string(j) +
                                                           " lies in front of the mouth of driver " + std::to_string(i) +
                                                           ": its path into that waveguide is omitted (MODEL §8.1, §15)");
                                continue;
                            }
                            // The mouth points in driver j's frame. A point behind plane j has no field from j and is left out of the
                            // disc average (MODEL §5.6.6(a)); a point in front of it, or on it, is taken at the on-plane limit z = max(z, 0)
                            // of MODEL §8.1. For coplanar drivers every point is on the plane and none is left out.
                            const Vec3 mouthAxis = fj.localDir(fi.n * -1.0);
                            std::vector<radiation::FieldPoint> mouthPts;
                            std::vector<double> mouthW;
                            for (std::size_t q = 0; q < disc.size(); ++q) {
                                Vec3 L = fj.apertureLocal(disc[q]);
                                if (L.z < -kMicPlaneTol) continue;
                                L.z = std::max(L.z, 0.0);
                                mouthPts.push_back(radiation::FieldPoint{L, mouthAxis});
                                mouthW.push_back(discW[q]);
                            }
                            if (mouthPts.size() < disc.size())
                                radAll->warnings.push_back("part of the mouth of driver " + std::to_string(i) +
                                                           " lies behind the aperture plane of driver " + std::to_string(j) +
                                                           ": those points carry no field from driver " + std::to_string(j) +
                                                           " (MODEL §5.6.6(a))");
                            if (mouthPts.empty()) continue;
                            radiation::PlanarAperture apj;
                            apj.centre = Vec3{0.0, 0.0, 0.0};  // the aperture plane of driver j in its own frame (§5.6.6(a))
                            apj.radius = gj.apertureRadius;
                            apj.profiles = fronts[j]->apertureProfiles();
                            dr.crossMouth[static_cast<std::size_t>(j)] =
                                radiation::radiateApertureToMic(apj, mouthPts, mouthW, 1.0, grid, air).output;
                            // Onset (MODEL §11.3): the shortest cross path runs from disc j to the mouth and then inward to the
                            // shallowest capsule point. For parallel planes the plane separation d and the lateral gap g between the
                            // discs give sqrt(d² + g²); for tilted planes a point of either disc lies within its radius of the centre,
                            // so the centre distance less both radii is the bound. Every cross path is at least this long.
                            const Vec3 sep = fi.aperture() - fj.aperture();
                            double pathLb = 0.0;
                            if (std::abs(fi.n.dot(fj.n)) > 1.0 - kCosTol) {
                                const double dPlane = std::max(0.0, fj.n.dot(sep));
                                const Vec3 lat = sep - fj.n * fj.n.dot(sep);
                                const double gap = std::max(0.0, lat.norm() - gi.apertureRadius - gj.apertureRadius);
                                pathLb = std::hypot(dPlane, gap);
                            } else {
                                pathLb = std::max(0.0, sep.norm() - gi.apertureRadius - gj.apertureRadius);
                            }
                            dr.minDelay = std::min(dr.minDelay, (pathLb + minDepth) / air.c);
                        }
                        continue;
                    }
                    // A capsule held by another waveguide is reached only through that mouth (MODEL §8.1): no direct path.
                    if (duct >= 0) continue;
                    // Zero placeholders keep the field sum's indexing when the direct path is omitted below.
                    dr.apertureMic.assign(Nap, std::vector<cplx>(K, cplx{}));
                    dr.diffractionMic.assign(K, cplx{});
                    if (fi.apertureLocal(pose.position).z < -kMicPlaneTol) {
                        // Behind this driver's plane outside every waveguide: the baffle shields the capsule from this
                        // driver's field, so no direct path exists (MODEL §8.1).
                        radAll->warnings.push_back("capsule lies behind the baffle plane of driver " + std::to_string(i) +
                                                   " outside every waveguide: that driver's field cannot reach it and is "
                                                   "not modelled");
                        continue;
                    }
                    // The Rayleigh integral runs in the driver's own frame, where the aperture is the disc z = 0 with normal +z and
                    // its centre at the origin (MODEL §5.6.6(a)). The cabinet-frame points feed the edge diffraction of §8.4.
                    radiation::PlanarAperture ap;
                    ap.centre = Vec3{0.0, 0.0, 0.0};
                    ap.radius = gi.apertureRadius;
                    ap.profiles = fronts[i]->apertureProfiles();
                    // Diaphragm quadrature and the first-order pattern share one set of delay histograms
                    // (MODEL §8.1–§8.2, §10): output = Σ_q w_q (α p_q + (1−α) g_q) per aperture profile.
                    std::vector<radiation::FieldPoint> fps;       // cabinet frame, for the diffraction
                    std::vector<radiation::FieldPoint> fpsLocal;  // driver frame, for the Rayleigh integral
                    std::vector<double> fw;
                    for (const auto& qp : quad) {
                        fps.push_back(radiation::FieldPoint{qp.position, pose.axis});
                        fpsLocal.push_back(radiation::FieldPoint{fi.apertureLocal(qp.position), axisLocal});
                        fw.push_back(qp.weight);
                    }
                    const auto spectra = radiation::radiateApertureToMic(ap, fpsLocal, fw, alpha, grid, air);
                    dr.minDelay = std::min(dr.minDelay, spectra.minDelay);
                    dr.apertureMic.assign(Nap, std::vector<cplx>(K, cplx{}));
                    for (int m = 0; m < Nap && m < static_cast<int>(spectra.output.size()); ++m)
                        dr.apertureMic[m] = spectra.output[m];
                    dr.diffractionMic.assign(K, cplx{});
                    if (cfg.model.enableDiffraction) {
                        // Σ_q w_q (α p_q + (1−α) g_q) (MODEL §10), taken in the time domain: this driver's sum holds every capsule
                        // point with its weight and is deposited once per render (frontSums). The source is the driver's centre on the
                        // front face (its outer centre C; z = 0 for a planar baffle). The edges are the box's front edges (§8.4) for a
                        // planar cabinet and the front outline of §5.6.6(b) for the slanted one. The grazing weight is the planar piston
                        // directivity that §8.4 states for every driver; spectra() applies it once per bin, not once per point.
                        auto& sum = frontSums[static_cast<std::size_t>(i)];
                        if (!sum) {
                            sum = std::make_unique<radiation::EdgeDiffractionSum>(fs, air);
                            for (std::size_t q = 0; q < fps.size(); ++q) {
                                if (slanted)
                                    sum->addFrontEdges(slantEdges, fi.C, fps[q], fw[q]);
                                else
                                    sum->addFrontBox(box, fi.C, fps[q], fw[q]);
                            }
                        }
                        std::vector<cplx> pd, gd;
                        sum->spectra(grid, gi.apertureRadius, pd, gd);
                        for (std::size_t k = 0; k < K; ++k)
                            dr.diffractionMic[k] = alpha * pd[k] + (1.0 - alpha) * gd[k];
                    }
                }
                // Rear radiation (open / half-open), MODEL §8.5.
                RearRadiation* rr = &radAll->rear;
                if (openBack) {
                    const auto& patches = cav.openingPatches();
                    rr->patchMic.assign(P, std::vector<cplx>(K, cplx{}));
                    rearSums.resize(static_cast<std::size_t>(P));
                    for (int p = 0; p < P; ++p) {
                        // Σ_q w_q (α p_q + (1−α) g_q) per patch, summed in the time domain (MODEL §8.5, §10). A point source on the back
                        // face has no piston directivity, so the spectra are taken with apertureRadius 0.
                        auto& sum = rearSums[static_cast<std::size_t>(p)];
                        if (!sum) {
                            sum = std::make_unique<radiation::EdgeDiffractionSum>(fs, air);
                            for (const auto& qp : quad)
                                sum->addRear(box, patches[p].centre, radiation::FieldPoint{qp.position, pose.axis}, qp.weight);
                        }
                        std::vector<cplx> pd, gd;
                        sum->spectra(grid, 0.0, pd, gd);
                        for (std::size_t k = 0; k < K; ++k)
                            rr->patchMic[p][k] = alpha * pd[k] + (1.0 - alpha) * gd[k];
                    }
                }
                impl_->rad.put(radBase, nfft, radAll);
                radHit = radAll;
            }
            for (const auto& w : radHit->warnings)
                if (std::find(result.diag.warnings.begin(), result.diag.warnings.end(), w) == result.diag.warnings.end())
                    result.diag.warnings.push_back(w);
        }
        const auto& rad = radHit->drivers;
        stage("radiation (L3)");

        // ---------------- structural modal reduction (L1-level cache, see ModalReduction) ----------------
        {
            bool keepA = false;
            for (const auto& dr : rad) keepA = keepA || dr.interior;
            const uint64_t redBase = hashDoubles({keepA ? 1.0 : 0.0}, l1Base);
            redHit = impl_->red.find(redBase, nfft);
            if (!redHit) {
                const auto half = impl_->red.find(redBase, nfft / 2);
                auto v = std::make_shared<std::vector<std::shared_ptr<ModalReduction>>>(Nd);
                const unsigned hw = std::thread::hardware_concurrency();
                const int threads = static_cast<int>(std::clamp(hw == 0 ? 1u : hw, 1u, kReductionThreads));
                for (int i = 0; i < Nd; ++i) {
                    for (int j = 0; j < i; ++j)
                        if (fronts[j] == fronts[i]) (*v)[i] = (*v)[j];
                    if ((*v)[i]) continue;
                    const ModalReduction* prev = half ? (*half)[i].get() : nullptr;
                    (*v)[i] = buildReduction(*fronts[i], modes, sp, ts, grid, keepA, prev, threads);
                }
                impl_->red.put(redBase, nfft, v);
                redHit = v;
            }
        }
        const auto& reds = *redHit;
        stage("modal reduction (L1)");
        const RearRadiation& rear = radHit->rear;

        bulkDelay = 1e9;
        for (const auto& dr : rad) bulkDelay = std::min(bulkDelay, dr.minDelay);
        if (bulkDelay > 1.0) bulkDelay = 0.0;

        // ---------------- L4: per-frequency coupled solve (MODEL §6) ----------------
        H.assign(K, cplx{});
        Zin.assign(K, cplx{});
        const WiringKind wiring = resolveWiring(cfg);
        std::vector<cplx> Zac(Nd * Nd), Mmat, Zdrv(Nd * Nd), tmp;
        std::vector<cplx> alphaV(Nd), alphaPV(Nd), bV(Nd), cV(Nd);
        std::vector<cplx> Q(Nd), Prs(Nd), Urear(Nd), Upatch, Ze(Nd);
        // Panel scratch for this grid (MODEL §9.2, §9.5); used only with panels on.
        panel::BinSolution bs;
        std::vector<cplx> Zcorr, Xcorr, Umouth, xi;
        const std::size_t Ndz = static_cast<std::size_t>(Nd);
        const std::size_t NdSq = Ndz * Ndz;
        if (panelsOn) dZAll.assign(K * NdSq, cplx{});
        panelWallSum = 0.0;
        panelDrvSum = 0.0;

        // ---------------- L2b: panels (MODEL §9.2, §9.6) ----------------
        // The geometry layer (plate modes, S, I, Z_a and G_n on this grid) is keyed by the cavity layer's key, which holds
        // every cabinet, mounting, speaker, environment and model field that the walls and the cavity read, and the rate.
        // The per-bin solve is not cached. A rejected wall geometry (a cutout that does not fit the baffle, for instance)
        // leaves the walls rigid, as without panels, and is reported.
        std::shared_ptr<panel::PanelCoupling> pcHit;
        std::shared_ptr<panel::PanelTransfer> ptHit;
        bool panelField = false;  // the panel radiates to the microphone on this grid (MODEL §9.4)
        if (panelsOn) {
            try {
                pcHit = impl_->panelCoupling.find(cavKey, nfft);
                if (!pcHit) {
                    pcHit = std::make_shared<panel::PanelCoupling>(cfg, cav, air, grid);
                    impl_->panelCoupling.put(cavKey, nfft, pcHit);
                }
            } catch (const std::invalid_argument& e) {
                panelsOn = false;
                result.diag.warnings.push_back(std::string("panels: wall geometry rejected (") + e.what() +
                                               "); the walls are rigid");
            }
        }
        if (panelsOn) {
            pcFinal = pcHit;
            // The exterior radiation of §9.4 applies in front of the baffle plane. A microphone behind it lies inside the
            // cabinet: the walls still load the cavity, the panel field is left out, and that is reported.
            const mic::Pose pose = micPoseNow();
            if (pose.position.z > 0.0) {
                const auto quad = mic::diaphragmQuadrature(pose, cfg.mic.model.capsuleRadius,
                                                           cfg.model.capsuleRadialNodes, cfg.model.capsuleAzimuthNodes);
                panel::MicPose mp;
                mp.alpha = cfg.mic.model.pattern;
                std::vector<double> key;  // the transfers are a function of the coupling (cavKey) and of these numbers
                for (const auto& qp : quad) {
                    mp.points.push_back(radiation::FieldPoint{qp.position, pose.axis});
                    mp.weights.push_back(qp.weight);
                    key.insert(key.end(), {qp.position.x, qp.position.y, qp.position.z, pose.axis.x, pose.axis.y, pose.axis.z,
                                           qp.weight});
                }
                key.push_back(mp.alpha);
                const uint64_t tBase = hashDoubles(key, cavKey);
                ptHit = impl_->panelTransfer.find(tBase, nfft);
                if (!ptHit) {
                    ptHit = std::make_shared<panel::PanelTransfer>(panel::computePanelTransfer(*pcHit, cfg, mp, air));
                    impl_->panelTransfer.put(tBase, nfft, ptHit);
                }
                panelField = true;
            } else if (!micBehindWarned) {
                micBehindWarned = true;
                result.diag.warnings.push_back("panels: the microphone is behind the baffle plane (z = " +
                                               std::to_string(pose.position.z * 1e3) +
                                               " mm); the panel field of MODEL §9.4 is not evaluated");
            }
        }
        stage("panels (L2b)");

        // Per-bin rear record (cached per grid): Z^rear (Nd×Nd), then for open/half-open backs the patch transfer X (P×Nd,
        // MODEL §5.5) from the same port evaluation, so the emission below does not evaluate the port network again.
        const std::size_t rearD = static_cast<std::size_t>(Nd) * static_cast<std::size_t>(Nd);
        const std::size_t rearStride = rearD + (openBack ? static_cast<std::size_t>(P) * static_cast<std::size_t>(Nd) : 0);
        // Rear impedance on this grid (depends on the cavity layer and the grid only). With panels it is formed per bin with
        // the mouth correction (below), so the uncorrected grid is not built.
        if (!panelsOn) {
            const uint64_t base = hashDoubles({fs}, cavKey);
            rearHit = impl_->rearZ.find(base, nfft);
            if (!rearHit) {
                auto v = std::make_shared<std::vector<cplx>>(K * rearStride, cplx{});
                const std::size_t D = rearStride;  // per-bin stride of the record
                // Even bins of a doubled grid are the bins of the half grid at bit-identical frequencies; the cavity
                // model is evaluated at absolute frequencies, so the copy is exact (same rule as the modal reduction).
                std::size_t step = 1;
                const auto prev = impl_->rearZ.find(base, nfft / 2);
                if (kReuseEvenBins && prev) {
                    for (std::size_t j = 1; 2 * j < K; ++j)
                        std::copy(prev->begin() + static_cast<std::ptrdiff_t>(j * D),
                                  prev->begin() + static_cast<std::ptrdiff_t>((j + 1) * D),
                                  v->begin() + static_cast<std::ptrdiff_t>(2 * j * D));
                    step = 2;
                }
                const std::size_t first = 1;  // bin 0 stays zero; with step 2 the odd bins 1, 3, 5 … remain
                // Interleaved partition over a small fixed pool (ARCHITECTURE §4.2). CavityModel::rearImpedance is
                // const with no shared mutable state; every bin writes its own slot, so the result is identical for
                // any thread count.
                const unsigned hw = std::thread::hardware_concurrency();
                const std::size_t T = std::clamp(hw == 0 ? 1u : hw, 1u, kReductionThreads);
                auto work = [&](std::size_t t) {
                    std::vector<cplx> Zr, Xr;
                    for (std::size_t k = first + step * t; k < K; k += step * T) {
                        cav.rearImpedance(grid.omega(k), Zr, Xr);
                        std::copy(Zr.begin(), Zr.end(), v->begin() + static_cast<std::ptrdiff_t>(k * D));
                        if (openBack) std::copy(Xr.begin(), Xr.end(), v->begin() + static_cast<std::ptrdiff_t>(k * D + rearD));
                    }
                };
                if (T == 1) {
                    work(0);
                } else {
                    std::vector<std::thread> pool;
                    for (std::size_t t = 0; t < T; ++t) pool.emplace_back(work, t);
                    for (auto& th : pool) th.join();
                }
                impl_->rearZ.put(base, nfft, v);
                rearHit = v;
            }
        }
        const std::vector<cplx>* rearZp = rearHit.get();  // null with panels: the mouth correction is formed per bin below
        stage("cavity on grid (L2)");

        // A bin whose linear systems are singular or non-finite is left at H = 0 and counted (MODEL §6;
        // no exceptions in the per-frequency loop). It only happens for degenerate inputs.
        int badBins = 0;
        for (std::size_t k = 1; k < K; ++k) {
            // With panels the bin loop is long (MODEL §9.6): a cancellation point every 64 bins. Nothing cached changes here.
            if (panelsOn && (k & 63u) == 0 && impl_->cancel && impl_->cancel->load(std::memory_order_relaxed))
                throw GenerationCancelled();
            const double w = grid.omega(k);
            const double f = grid.frequency(k);
            const double kw = w / air.c;
            const cplx ze = driver::voiceCoilImpedance(sp, w);
            const cplx zs = driver::sourceImpedance(cfg.amp, w);

            // Per-driver modal reduction (cached, see ModalReduction).
            bool binOk = true;
            for (int i = 0; i < Nd; ++i) {
                const ModalReduction& R = *reds[i];
                if (!R.ok[k]) { binOk = false; break; }
                alphaV[i] = R.alpha[k];
                alphaPV[i] = R.alphaP[k];
                bV[i] = R.b[k];
                cV[i] = R.c[k];
            }
            if (!binOk) {
                ++badBins;
                continue;
            }

            // Acoustic coupling matrix Z^ac = Z^fm + Z^rear (MODEL §6.1–6.2). With panels the rear impedance of this bin carries
            // the wall mouth correction ΔZ (MODEL §9.2), added before the duct.
            const cplx* Zrear = nullptr;
            if (panelsOn) {
                pcHit->solveBin(static_cast<int>(k), bs);
                cav.rearImpedanceWithMouthCorrection(w, bs.dZ, Zcorr, Xcorr);
                std::copy(bs.dZ.begin(), bs.dZ.end(), dZAll.begin() + static_cast<std::ptrdiff_t>(k * NdSq));
                Zrear = Zcorr.data();
            } else {
                Zrear = rearZp->data() + k * rearStride;
            }
            for (int i = 0; i < Nd; ++i)
                for (int j = 0; j < Nd; ++j) {
                    cplx z = Zrear[i * Nd + j];
                    if (i != j)
                        z += frontMutualImpedance(frames[static_cast<std::size_t>(i)], frames[static_cast<std::size_t>(j)],
                                                  fronts[i]->geometry().apertureRadius, fronts[j]->geometry().apertureRadius,
                                                  kw, air);
                    Zac[i * Nd + j] = z;
                }

            // Mmat = 1 + diag(b) Zac ; X = Mmat^{-1} diag(Bl α)
            Mmat.assign(static_cast<std::size_t>(Nd) * Nd, cplx{});
            for (int i = 0; i < Nd; ++i)
                for (int j = 0; j < Nd; ++j) Mmat[i * Nd + j] = (i == j ? 1.0 : 0.0) + bV[i] * Zac[i * Nd + j];
            tmp.assign(static_cast<std::size_t>(Nd) * Nd, cplx{});
            for (int i = 0; i < Nd; ++i) tmp[i * Nd + i] = sp.Bl * alphaV[i];
            std::vector<cplx> Mcopy = Mmat;
            if (!linalg::solve(Mcopy, Nd, tmp, Nd)) {
                ++badBins;
                continue;
            }
            // tmp = X (Nd×Nd): Q = X I
            for (int i = 0; i < Nd; ++i)
                for (int j = 0; j < Nd; ++j) {
                    cplx s{};
                    for (int l = 0; l < Nd; ++l) s += Zac[i * Nd + l] * tmp[l * Nd + j];
                    Zdrv[i * Nd + j] = -sp.Bl * alphaPV[i] * s + (i == j ? ze + sp.Bl * sp.Bl * cV[i] : cplx{});
                }
            const driver::NetworkSolution net = driver::solveNetwork(Zdrv, Nd, wiring, zs);
            if (!net.solved) {
                ++badBins;
                continue;
            }
            Zin[k] = net.inputImpedance;
            for (int i = 0; i < Nd; ++i) {
                cplx s{};
                for (int j = 0; j < Nd; ++j) s += tmp[i * Nd + j] * net.currents[j];
                Q[i] = s;
            }
            for (int i = 0; i < Nd; ++i) {
                cplx s{};
                for (int j = 0; j < Nd; ++j) s += Zac[i * Nd + j] * Q[j];
                Prs[i] = s;  // net pressure opposing forward motion
            }

            // Panel wall velocities (MODEL §9.2): the mouth volume velocities U of the duct, then ξ = X U. Their radiated power
            // and the driver front power give this bin's terms of the panel share (MODEL §9.5).
            if (panelsOn) {
                cav.mouthVolumeVelocities(w, bs.dZ, Q, Umouth);
                const std::size_t Mp = static_cast<std::size_t>(pcHit->numCoupledModes());
                xi.assign(Mp, cplx{});
                for (std::size_t m = 0; m < Mp; ++m)
                    for (std::size_t j = 0; j < Ndz; ++j) xi[m] += bs.X[m * Ndz + j] * Umouth[j];
                const std::vector<double> Pw = panel::wallRadiatedPower(*pcHit, static_cast<int>(k), xi);
                for (const double p : Pw) panelWallSum += p;
                for (int i = 0; i < Nd; ++i) {
                    const cplx zPist = radiation::baffledPistonImpedance(w / air.c, fronts[i]->geometry().apertureRadius, air);
                    panelDrvSum += 0.5 * zPist.real() * std::norm(Q[i]);
                }
            }

            // Field at the microphone.
            cplx h{};
            // Cross paths (MODEL §8.1): the other drivers' aperture velocities, summed at the mouth of the waveguide that
            // holds the capsule, then carried inward to the capsule points below.
            cplx mouthSum{};
            const int duct = radHit->duct;
            for (int i = 0; i < Nd; ++i) {
                // Modal velocities a = A(Bl I φ_vc − q P_i); aperture velocities U = T a.
                const ModalReduction& R = *reds[i];
                const cplx BlI = sp.Bl * net.currents[i];
                const DriverRadiation& dr = rad[i];
                if (dr.interior) {
                    std::vector<cplx> a(M);
                    for (int n = 0; n < M; ++n) a[n] = BlI * R.aPhi[k * M + n] - Prs[i] * R.aQ[k * M + n];
                    cplx hm{};
                    for (int n = 0; n < M; ++n) hm += dr.interiorOp[k * M + n] * a[n];
                    h += hm;
                    continue;
                }
                const int Nap = R.Nap;
                cplx uAp0{};
                for (int m = 0; m < Nap; ++m) {
                    const cplx um = BlI * R.tPhi[k * Nap + m] - Prs[i] * R.tQ[k * Nap + m];
                    if (m == 0) uAp0 = um;
                    if (duct >= 0) {
                        if (!rad[duct].crossMouth[i].empty()) mouthSum += um * rad[duct].crossMouth[i][m][k];
                    } else {
                        h += um * dr.apertureMic[m][k];
                    }
                }
                if (duct < 0 && cfg.model.enableDiffraction) {
                    const double ra = fronts[i]->geometry().apertureRadius;
                    h += uAp0 * (kPi * ra * ra) * dr.diffractionMic[k];
                }
            }
            if (duct >= 0) {
                // Inward propagation of the mouth pressure to each capsule point: e^{−jωΔ/c} (MODEL §8.1), summed with the
                // capsule's pattern weights.
                const DriverRadiation& dd = rad[duct];
                cplx g{};
                if (dd.crossSingle) {
                    g = dd.crossSingleWeight * std::polar(1.0, -w * dd.crossSingleDelay);
                } else {
                    for (std::size_t q = 0; q < dd.crossWeight.size(); ++q)
                        g += dd.crossWeight[q] * std::polar(1.0, -w * dd.crossDelay[q]);
                }
                h += mouthSum * g;
            }
            // Grille transmission at this bin (MODEL §8.6), 1 without a grille. It multiplies the driver field here and the
            // baffle paths of the panels below, and nothing else.
            cplx grilleT{1.0, 0.0};
            if (cfg.cabinet.grilleCloth) {
                // MODEL §8.6: limp porous sheet, normal incidence, applied to the front field only.
                const cplx Zg = 1.0 / (1.0 / cfg.cabinet.grilleFlowResistance + 1.0 / (kJ * w * cfg.cabinet.grilleSurfaceMass));
                grilleT = 1.0 / (1.0 + Zg / (2.0 * air.rhoC()));
                h *= grilleT;
            }
            if (openBack) {
                for (int i = 0; i < Nd; ++i) Urear[i] = -Q[i];
                // X of this bin was computed with its Z^rear (same ω and network, MODEL §5.5): no second port evaluation.
                // With panels X comes from this bin's corrected evaluation; ΔZ does not enter the patch block (§9.2).
                const cplx* Xk = panelsOn ? (Xcorr.empty() ? nullptr : Xcorr.data()) : rearZp->data() + k * rearStride + rearD;
                cav.patchVelocities(Xk, Urear, Upatch);
                // Rear emission (MODEL §8.5): patch volume velocities of the port network, each to the microphone.
                for (int p = 0; p < P && p < static_cast<int>(Upatch.size()); ++p) h += Upatch[p] * rear.patchMic[p][k];
            }
            // Panel field (MODEL §9.4): Σ_k jω ξ_k T_k, the grille on the baffle paths only; the same microphone response.
            if (panelField) h += panel::panelPressureAtBin(*ptHit, static_cast<int>(k), w, xi, grilleT);
            H[k] = h * mic::capsuleResponse(cfg.mic.model, f);
        }
        H[0] = cplx{};
        stage("coupled solve (L4)");

        synth::SynthOptions so;
        so.sampleRate = fs;
        so.irLength = spec.irLength;
        so.trimBulkDelay = cfg.output.trimBulkDelay;
        so.bulkDelaySeconds = bulkDelay;
        so.normalization = toNorm(cfg.output.normalization);
        so.referenceGain = constants::kOutputReferenceGain;
        singularBins = badBins;
        sres = synth::synthesize(H, nfft, so);
        stage("synthesis");
        if (sres.aliasingOk || nfft >= nfftMax) break;
        nfft *= 2;
    }

    // ---------------- diagnostics (MODEL §13) ----------------
    Diagnostics& d = result.diag;
    d.bulkDelaySeconds = bulkDelay;
    d.nfftUsed = nfft;
    d.tailResidualDb = sres.tailResidualDb;
    d.truncatedEnergyDb = sres.truncatedEnergyDb;
    d.appliedGain = sres.appliedGain;
    if (!sres.aliasingOk) d.warnings.push_back("time-aliasing residual above threshold at maximum FFT size");
    if (singularBins > 0)
        d.warnings.push_back(std::to_string(singularBins) + " frequency bins had a singular coupled system and were set to zero");
    d.frontCavityHz = impl_->fronts.value->empty() ? 0.0 : (*impl_->fronts.value)[0]->frontCavityResonanceHz();
    // Panels (MODEL §9.5): the panel share of the radiated power over the bins of the final grid, and the three lowest
    // uncoupled plate frequencies of each wall.
    d.panelsActive = panelsOn;
    if (panelsOn) {
        const double total = panelWallSum + panelDrvSum;
        d.panelFraction = total > 0.0 ? panelWallSum / total : 0.0;
        for (std::size_t wi = 0; wi < pcFinal->plates().size(); ++wi) {
            const panel::PlateModes& pm = pcFinal->plates()[wi];
            Diagnostics::PlateSummary ps;
            ps.wall = wallName(pcFinal->walls()[wi].wall);
            for (int m = 0; m < std::min(3, pm.numModes()); ++m) ps.lowestHz.push_back(pm.frequency(m));
            d.plates.push_back(std::move(ps));
        }
    }

    // Log-spaced curves (≈ 1/24 octave) sampled from the bins.
    {
        const FrequencyGrid grid{fs, nfft};
        const double fMaxCurve = std::min(fs / 2.0, 22000.0);
        for (double f = 20.0; f <= fMaxCurve; f *= std::pow(2.0, 1.0 / 24.0)) {
            const std::size_t k = std::min<std::size_t>(grid.numBins() - 1, static_cast<std::size_t>(std::llround(f * nfft / fs)));
            const cplx hv = H[k] * sres.appliedGain;
            d.response.push_back({grid.frequency(k), 20.0 * std::log10(std::abs(hv) + 1e-30), std::arg(hv)});
            d.impedance.push_back({grid.frequency(k), std::abs(Zin[k]), std::arg(Zin[k])});
        }
    }
    // System resonance f_c and Q_tc (MODEL §13): poles of the rigid-mode (n = 0) equation of driver 0
    // with its box loading — Z_mech = Z_0 + Z^f_00 + q0² Σ_j Z^ac_0j (identical drivers moving in phase).
    // Between two bins bracketing the zero of X = Im Z_mech the load is locally mass + stiffness, so
    // X(ω) = ωM − K/ω is solved exactly from the two samples; then f_c = √(K/M)/2π, Q_mc = ω_c M / R_m,
    // Q_ec = ω_c M (R_e + R_s,eff) / (Bl)², with R_s,eff the share of the amp resistance seen by one driver.
    {
        const FrequencyGrid grid{fs, nfft};
        const auto& front0 = *(*impl_->fronts.value)[0];
        const std::vector<DriverFrame> frames = buildFrames(*impl_->fronts.value);
        const double q0 = modes.volumeDisp[0];
        auto zmech = [&](std::size_t k) {
            const double w = grid.omega(k);
            const double kw = w / air.c;
            std::vector<cplx> Zr, Zf;
            if (panelsOn) {
                // The same mouth correction as the coupled solve of this bin (MODEL §9.2).
                const std::size_t NdSq = static_cast<std::size_t>(Nd) * static_cast<std::size_t>(Nd);
                const auto first = dZAll.begin() + static_cast<std::ptrdiff_t>(k * NdSq);
                const std::vector<cplx> dZk(first, first + static_cast<std::ptrdiff_t>(NdSq));
                cav.rearImpedanceWithMouthCorrection(w, dZk, Zr);
            } else {
                cav.rearImpedance(w, Zr);
            }
            front0.frontLoad(k, Zf);
            cplx zac = Zr[0];
            for (int j = 1; j < Nd; ++j) {
                zac += Zr[j] + frontMutualImpedance(frames[0], frames[static_cast<std::size_t>(j)],
                                                    front0.geometry().apertureRadius,
                                                    (*impl_->fronts.value)[j]->geometry().apertureRadius, kw, air);
            }
            return driver::rigidModeImpedance(sp, ts, w) + Zf[0] + q0 * q0 * zac;
        };
        const std::size_t kMax = std::min<std::size_t>(grid.numBins() - 1,
                                                        static_cast<std::size_t>(std::ceil(600.0 * nfft / fs)));
        cplx zPrev = zmech(1);
        for (std::size_t k = 2; k <= kMax; ++k) {
            const cplx z = zmech(k);
            if (zPrev.imag() < 0.0 && z.imag() >= 0.0) {
                const double w1 = grid.omega(k - 1), w2 = grid.omega(k);
                const double X1 = zPrev.imag(), X2 = z.imag();
                // [w1 −1/w1; w2 −1/w2] [M; K] = [X1; X2]
                const double det = -w1 / w2 + w2 / w1;
                const double Mt = (-X1 / w2 + X2 / w1) / det;
                const double Kt = (w1 * X2 - w2 * X1) / det;
                if (Mt > 0 && Kt > 0) {
                    const double wc = std::sqrt(Kt / Mt);
                    const double t = (wc - w1) / (w2 - w1);
                    const double Rm = (1.0 - t) * zPrev.real() + t * z.real();
                    double rsShare = cfg.amp.outputResistance;
                    switch (resolveWiring(cfg)) {
                    case WiringKind::Parallel: rsShare *= Nd; break;
                    case WiringKind::Series: rsShare /= Nd; break;
                    default: break;  // 2s2p: each driver sees R_s
                    }
                    const double Qmc = wc * Mt / Rm;
                    const double Qec = wc * Mt * (sp.Re + rsShare) / (sp.Bl * sp.Bl);
                    d.fc = wc / kTwoPi;
                    d.movingMass = Mt;
                    d.Qtc = Qmc * Qec / (Qmc + Qec);
                }
                break;
            }
            zPrev = z;
        }
    }

    stage("diagnostics");
    impl_->lastH = H;
    impl_->lastZin = Zin;
    impl_->lastNfft = nfft;
    result.ir = std::move(sres.ir);
    d.generateMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tStart).count();
    return result;
}

} // namespace bw
