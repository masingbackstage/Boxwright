// IrEngine: assembles the sub-models and solves the coupled system per frequency (MODEL.md §6),
// then hands the finished spectrum to synth (MODEL §11). Geometry enters only through the sub-models;
// nothing here shapes the response after the solve (constraint test 7).
#include "boxwright/engine.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/json.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/linalg.hpp"
#include "boxwright/mic/mic.hpp"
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

uint64_t hashDoubles(std::initializer_list<double> v, uint64_t h) {
    for (double d : v) {
        unsigned char b[sizeof(double)];
        std::memcpy(b, &d, sizeof(double));
        for (unsigned char ch : b) {
            h ^= ch;
            h *= 1099511628211ULL;
        }
    }
    return h;
}

synth::NormMode toNorm(Normalization n) {
    switch (n) {
    case Normalization::Peak: return synth::NormMode::Peak;
    case Normalization::Loudness: return synth::NormMode::Loudness;
    default: return synth::NormMode::None;
    }
}

// Per-driver radiation transfer to the microphone (all diaphragm quadrature points already summed with
// weights and pattern-combined: H contribution = Σ_m U_ap,m · mic[m]).
struct DriverRadiation {
    bool interior = false;                       // mic inside this driver's front waveguide
    std::vector<std::vector<cplx>> apertureMic;  // [m][k] mic output per unit aperture modal velocity
    std::vector<cplx> diffractionMic;            // [k] mic output per unit aperture volume velocity
    std::vector<radiation::FieldPoint> localPoints;  // interior case: points in local speaker frame
    std::vector<double> localWeights;
    double minDelay = 1e9;
};

struct RearRadiation {
    std::vector<std::vector<cplx>> patchMic;     // [patch][k] mic output per unit outward volume velocity
    std::vector<std::vector<cplx>> fallbackMic;  // [driver][k] statistical rear emission (above f_open)
    double openingFraction = 0;                  // diffuse-field coherent amplitude factor sqrt(τ_o)
    double fOpen = 0;
};

template <typename T>
struct CacheSlot {
    uint64_t key = 0;
    std::shared_ptr<T> value;
};

} // namespace

struct IrEngine::Impl {
    CacheSlot<structure::StructuralModes> modes;
    CacheSlot<std::vector<std::shared_ptr<waveguide::FrontPath>>> fronts;
    CacheSlot<cavity::CavityModel> cav;
    CacheSlot<std::vector<DriverRadiation>> rad;
    CacheSlot<RearRadiation> rear;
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

IrResult IrEngine::generate(const CabinetConfig& configIn, const RenderSpec& spec) {
    const auto tStart = std::chrono::steady_clock::now();
    IrResult result;
    result.configHash = hashConfig(configIn, spec);

    CabinetConfig cfg = configIn;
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
    {
        const uint64_t key = hashDoubles({fs}, hSpeaker ^ (hModel * 31));
        if (!impl_->modes.value || impl_->modes.key != key) {
            structure::StructureOptions so;
            so.fMax = std::min(fs / 2.0, 24000.0);
            so.rigidOnly = !cfg.model.enableBreakup || sp.breakupModel == BreakupModelKind::RigidOnly;
            impl_->modes.value = std::make_shared<structure::StructuralModes>(structure::computeModes(sp, ts.Mmd, so));
            impl_->modes.key = key;
        }
    }
    const structure::StructuralModes& modes = *impl_->modes.value;
    for (auto& w : modes.warnings) result.diag.warnings.push_back(w);
    const int M = static_cast<int>(modes.omega.size());
    for (int n = 1; n < M; ++n) result.diag.coneModesHz.push_back(modes.omega[n] / kTwoPi);

    // ---------------- L2: cavity ----------------
    {
        const uint64_t key = hCab ^ (hMount * 7) ^ (hSpeaker * 13) ^ (hEnv * 17) ^ (hModel * 19);
        if (!impl_->cav.value || impl_->cav.key != key) {
            cavity::CavityOptions co;
            co.switchHz = cfg.model.cavitySwitchHz;
            co.maxModes = cfg.model.maxCavityModes;
            co.patchesX = cfg.model.openingPatchesX;
            co.patchesY = cfg.model.openingPatchesY;
            co.enableModes = cfg.model.enableCavityModes;
            impl_->cav.value = std::make_shared<cavity::CavityModel>(cfg, air, co);
            impl_->cav.key = key;
        }
    }
    const cavity::CavityModel& cav = *impl_->cav.value;
    result.diag.compliance = cav.compliance();
    result.diag.netVolume = cav.geometry().Vnet;
    for (auto& m : cav.lowestModes(11))
        if (m.nx + m.ny + m.nz > 0) result.diag.lowestCavityModes.push_back({m.nx, m.ny, m.nz, m.frequency});

    const bool openBack = cfg.cabinet.backType != BackType::Closed;
    const int P = openBack ? static_cast<int>(cav.openingPatches().size()) : 0;

    // ---------------- grid loop (aliasing control, MODEL §11.4) ----------------
    int nfft = synth::initialFftSize(spec.irLength);
    const int nfftMax = synth::maxFftSize(spec.irLength);
    std::vector<cplx> H;
    synth::SynthResult sres;
    double bulkDelay = 0;
    std::vector<cplx> Zin;  // amp load per bin (diagnostics)

    int singularBins = 0;
    for (;;) {
        FrequencyGrid grid{fs, nfft};
        const std::size_t K = grid.numBins();

        // ---------------- L1: front paths ----------------
        {
            const uint64_t key = hashDoubles({fs, static_cast<double>(nfft)},
                                             hMount ^ (hSpeaker * 3) ^ (hEnv * 5) ^ (hModel * 11) ^ (hCab * 23));
            if (!impl_->fronts.value || impl_->fronts.key != key) {
                auto v = std::make_shared<std::vector<std::shared_ptr<waveguide::FrontPath>>>();
                waveguide::WaveguideOptions wo;
                wo.sections = cfg.model.waveguideSections;
                wo.maxModes = cfg.model.waveguideMaxModes;
                wo.decimation = cfg.model.waveguideDecimation;
                // Drivers with the same effective mounting share one FrontPath (identical geometry).
                std::shared_ptr<waveguide::FrontPath> byMount[2];
                for (int i = 0; i < Nd; ++i) {
                    const int mi = effectiveMounting(cfg, i) == Mounting::RearLoaded ? 1 : 0;
                    if (!byMount[mi]) byMount[mi] = std::make_shared<waveguide::FrontPath>(cfg, i, modes, grid, air, wo);
                    v->push_back(byMount[mi]);
                }
                impl_->fronts.value = v;
                impl_->fronts.key = key;
            }
        }
        const auto& fronts = *impl_->fronts.value;

        // ---------------- L3: radiation to the mic ----------------
        const radiation::BoxShape box{cfg.cabinet.width, cfg.cabinet.height, cfg.cabinet.depth};
        {
            const uint64_t key = hashDoubles({fs, static_cast<double>(nfft)},
                                             hMic ^ (hCab * 3) ^ (hMount * 5) ^ (hSpeaker * 7) ^ (hEnv * 11) ^ (hModel * 13));
            if (!impl_->rad.value || impl_->rad.key != key) {
                auto radv = std::make_shared<std::vector<DriverRadiation>>(Nd);
                const int si = std::clamp(cfg.mic.speakerIndex, 0, Nd - 1);
                const auto& g0 = fronts[si]->geometry();
                // Reference plane (MODEL §10): local z → cabinet z is z_cab = z_local − baffleFrontZ.
                double refZ = 0.0;
                switch (cfg.mic.reference) {
                case MicReference::DustCap: refZ = modes.dustCapApexZ - g0.baffleFrontZ; break;
                case MicReference::ConeRim: refZ = g0.apertureZ - g0.baffleFrontZ; break;
                case MicReference::BafflePlane: refZ = 0.0; break;
                }
                const Vec3 dc{cfg.cabinet.drivers[si].x, cfg.cabinet.drivers[si].y, 0.0};
                const mic::Pose pose = mic::computePose(cfg.mic, dc, refZ);
                const auto quad = mic::diaphragmQuadrature(pose, cfg.mic.model.capsuleRadius);
                const double alpha = cfg.mic.model.pattern;

                for (int i = 0; i < Nd; ++i) {
                    DriverRadiation& dr = (*radv)[i];
                    const auto& gi = fronts[i]->geometry();
                    const Vec3 centre{cfg.cabinet.drivers[i].x, cfg.cabinet.drivers[i].y, gi.apertureZ - gi.baffleFrontZ};
                    const int Nap = fronts[i]->numApertureModes();
                    // Interior case: the capsule centre lies behind this driver's aperture plane.
                    const Vec3 rel = pose.position - Vec3{centre.x, centre.y, 0.0};
                    const double rr = std::hypot(rel.x, rel.y);
                    dr.interior = pose.position.z < centre.z && rr < gi.apertureRadius;
                    if (dr.interior) {
                        for (const auto& qp : quad) {
                            radiation::FieldPoint lp;
                            lp.position = Vec3{qp.position.x - centre.x, qp.position.y - centre.y,
                                               qp.position.z + gi.baffleFrontZ};
                            lp.axis = pose.axis;
                            dr.localPoints.push_back(lp);
                            dr.localWeights.push_back(qp.weight);
                        }
                        dr.minDelay = 0.0;
                        continue;
                    }
                    radiation::PlanarAperture ap;
                    ap.centre = centre;
                    ap.radius = gi.apertureRadius;
                    ap.profiles = fronts[i]->apertureProfiles();
                    // Diaphragm quadrature and the first-order pattern share one set of delay histograms
                    // (MODEL §8.1–§8.2, §10): output = Σ_q w_q (α p_q + (1−α) g_q) per aperture profile.
                    std::vector<radiation::FieldPoint> fps;
                    std::vector<double> fw;
                    for (const auto& qp : quad) {
                        fps.push_back(radiation::FieldPoint{qp.position, pose.axis});
                        fw.push_back(qp.weight);
                    }
                    const auto spectra = radiation::radiateApertureToMic(ap, fps, fw, alpha, grid, air);
                    dr.minDelay = std::min(dr.minDelay, spectra.minDelay);
                    dr.apertureMic.assign(Nap, std::vector<cplx>(K, cplx{}));
                    for (int m = 0; m < Nap && m < static_cast<int>(spectra.output.size()); ++m)
                        dr.apertureMic[m] = spectra.output[m];
                    dr.diffractionMic.assign(K, cplx{});
                    if (cfg.model.enableDiffraction) {
                        for (std::size_t q = 0; q < fps.size(); ++q) {
                            std::vector<cplx> pd, gd;
                            radiation::frontEdgeDiffraction(box, Vec3{centre.x, centre.y, 0.0}, gi.apertureRadius,
                                                            fps[q], grid, air, pd, gd);
                            for (std::size_t k = 0; k < K; ++k)
                                dr.diffractionMic[k] += fw[q] * (alpha * pd[k] + (1.0 - alpha) * gd[k]);
                        }
                    }
                }
                // Rear radiation (open / half-open), MODEL §8.5.
                auto rr = std::make_shared<RearRadiation>();
                if (openBack) {
                    const auto& patches = cav.openingPatches();
                    rr->patchMic.assign(P, std::vector<cplx>(K, cplx{}));
                    double pmax = 0, Sopen = 0;
                    for (const auto& pt : patches) {
                        pmax = std::max({pmax, pt.width, pt.height});
                        Sopen += pt.width * pt.height;
                    }
                    rr->fOpen = pmax > 0 ? air.c / (4.0 * pmax) : 0.0;
                    for (int p = 0; p < P; ++p) {
                        for (const auto& qp : quad) {
                            radiation::FieldPoint fp{qp.position, pose.axis};
                            std::vector<cplx> pd, gd;
                            radiation::rearToFrontDiffraction(box, patches[p].centre, fp, grid, air, pd, gd);
                            for (std::size_t k = 0; k < K; ++k)
                                rr->patchMic[p][k] += qp.weight * (alpha * pd[k] + (1.0 - alpha) * gd[k]);
                        }
                    }
                    // Above f_open the rear field is statistical (MODEL §5.4/§8.5): each driver's rear volume
                    // velocity leaves through the opening with the diffuse-field energy fraction
                    // τ_o = S_o / (S_o + Σ α_w S_w), represented coherently by its square root, emitted at
                    // the opening point nearest to the driver.
                    const auto& gcav = cav.geometry();
                    const double wallAbs = constants::kBareWoodAbsorption * (gcav.surfaceArea - Sopen);
                    rr->openingFraction = std::sqrt(Sopen / (Sopen + std::max(wallAbs, 1e-9)));
                    rr->fallbackMic.assign(Nd, std::vector<cplx>(K, cplx{}));
                    for (int i = 0; i < Nd; ++i) {
                        int best = 0;
                        double bd = 1e9;
                        for (int p = 0; p < P; ++p) {
                            const double d = std::hypot(patches[p].centre.x - cfg.cabinet.drivers[i].x,
                                                        patches[p].centre.y - cfg.cabinet.drivers[i].y);
                            if (d < bd) { bd = d; best = p; }
                        }
                        rr->fallbackMic[i] = P > 0 ? rr->patchMic[best] : std::vector<cplx>(K, cplx{});
                    }
                }
                impl_->rad.value = radv;
                impl_->rear.value = rr;
                impl_->rad.key = key;
            }
        }
        const auto& rad = *impl_->rad.value;
        const RearRadiation& rear = *impl_->rear.value;

        bulkDelay = 1e9;
        for (const auto& dr : rad) bulkDelay = std::min(bulkDelay, dr.minDelay);
        if (bulkDelay > 1.0) bulkDelay = 0.0;

        // ---------------- L4: per-frequency coupled solve (MODEL §6) ----------------
        H.assign(K, cplx{});
        Zin.assign(K, cplx{});
        const WiringKind wiring = resolveWiring(cfg);
        std::vector<cplx> Zf, Zmod, rhs, T, Zrear, Zac(Nd * Nd), Mmat, Zdrv(Nd * Nd), tmp;
        std::vector<cplx> alphaV(Nd), alphaPV(Nd), bV(Nd), cV(Nd);
        std::vector<std::vector<cplx>> Aphi(Nd), Aq(Nd);
        std::vector<cplx> Q(Nd), Prs(Nd), Urear(Nd), Upatch, Ze(Nd);
        std::vector<cplx> pint, gint;
        const std::vector<double>& phiVc = modes.neckDisp;
        const std::vector<double>& qv = modes.volumeDisp;

        // A bin whose linear systems are singular or non-finite is left at H = 0 and counted (MODEL §6;
        // no exceptions in the per-frequency loop). It only happens for degenerate inputs.
        int badBins = 0;
        for (std::size_t k = 1; k < K; ++k) {
            const double w = grid.omega(k);
            const double f = grid.frequency(k);
            const double kw = w / air.c;
            const cplx ze = driver::voiceCoilImpedance(sp, w);
            const cplx zs = driver::sourceImpedance(cfg.amp, w);

            // Per-driver modal reduction.
            bool binOk = true;
            for (int i = 0; i < Nd && binOk; ++i) {
                fronts[i]->frontLoad(k, Zf);
                Zmod.assign(static_cast<std::size_t>(M) * M, cplx{});
                for (int a = 0; a < M; ++a)
                    for (int b = 0; b < M; ++b) Zmod[a * M + b] = Zf[a * M + b];
                Zmod[0] += driver::rigidModeImpedance(sp, ts, w);
                for (int n = 1; n < M; ++n)
                    Zmod[n * M + n] += modes.modalMass[n] *
                                       (kJ * w + modes.omega[n] * modes.omega[n] * cplx{1.0, modes.lossFactor[n]} / (kJ * w));
                rhs.assign(static_cast<std::size_t>(M) * 2, cplx{});
                for (int n = 0; n < M; ++n) {
                    rhs[n * 2 + 0] = phiVc[n];
                    rhs[n * 2 + 1] = qv[n];
                }
                if (!linalg::solve(Zmod, M, rhs, 2)) {
                    binOk = false;
                    break;
                }
                Aphi[i].resize(M);
                Aq[i].resize(M);
                cplx al{}, alp{}, bb{}, cc{};
                for (int n = 0; n < M; ++n) {
                    Aphi[i][n] = rhs[n * 2 + 0];
                    Aq[i][n] = rhs[n * 2 + 1];
                    al += qv[n] * Aphi[i][n];
                    alp += phiVc[n] * Aq[i][n];
                    bb += qv[n] * Aq[i][n];
                    cc += phiVc[n] * Aphi[i][n];
                }
                alphaV[i] = al;
                alphaPV[i] = alp;
                bV[i] = bb;
                cV[i] = cc;
            }
            if (!binOk) {
                ++badBins;
                continue;
            }

            // Acoustic coupling matrix Z^ac = Z^fm + Z^rear (MODEL §6.1–6.2).
            cav.rearImpedance(w, Zrear);
            for (int i = 0; i < Nd; ++i)
                for (int j = 0; j < Nd; ++j) {
                    cplx z = Zrear[i * Nd + j];
                    if (i != j) {
                        const double d = std::hypot(cfg.cabinet.drivers[i].x - cfg.cabinet.drivers[j].x,
                                                    cfg.cabinet.drivers[i].y - cfg.cabinet.drivers[j].y);
                        z += radiation::mutualPistonImpedance(kw, fronts[i]->geometry().apertureRadius,
                                                              fronts[j]->geometry().apertureRadius, d, air);
                    }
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

            // Field at the microphone.
            cplx h{};
            for (int i = 0; i < Nd; ++i) {
                // Modal velocities a = A(Bl I φ_vc − q P_i).
                std::vector<cplx> a(M);
                for (int n = 0; n < M; ++n) a[n] = sp.Bl * net.currents[i] * Aphi[i][n] - Prs[i] * Aq[i][n];
                const DriverRadiation& dr = rad[i];
                if (dr.interior) {
                    for (std::size_t qi = 0; qi < dr.localPoints.size(); ++qi) {
                        if (!fronts[i]->interiorField(k, dr.localPoints[qi].position, dr.localPoints[qi].axis, pint, gint))
                            continue;
                        cplx ps{}, gs{};
                        for (int n = 0; n < M; ++n) {
                            ps += pint[n] * a[n];
                            gs += gint[n] * a[n];
                        }
                        h += dr.localWeights[qi] * mic::combine(cfg.mic.model, ps, gs);
                    }
                    continue;
                }
                fronts[i]->apertureTransfer(k, T);
                const int Nap = fronts[i]->numApertureModes();
                cplx uAp0{};
                for (int m = 0; m < Nap; ++m) {
                    cplx um{};
                    for (int n = 0; n < M; ++n) um += T[m * M + n] * a[n];
                    if (m == 0) uAp0 = um;
                    h += um * dr.apertureMic[m][k];
                }
                if (cfg.model.enableDiffraction) {
                    const double ra = fronts[i]->geometry().apertureRadius;
                    h += uAp0 * (kPi * ra * ra) * dr.diffractionMic[k];
                }
            }
            if (cfg.cabinet.grilleCloth) {
                // MODEL §8.6: limp porous sheet, normal incidence, applied to the front field only.
                const cplx Zg = 1.0 / (1.0 / cfg.cabinet.grilleFlowResistance + 1.0 / (kJ * w * cfg.cabinet.grilleSurfaceMass));
                h *= 1.0 / (1.0 + Zg / (2.0 * air.rhoC()));
            }
            if (openBack) {
                for (int i = 0; i < Nd; ++i) Urear[i] = -Q[i];
                cav.openingVelocities(w, Urear, Upatch);
                // Blend patch model → statistical rear emission over half an octave around f_open.
                double wStat = 0.0;
                if (rear.fOpen > 0) {
                    const double x = std::log2(f / rear.fOpen);
                    wStat = std::clamp(x + 0.5, 0.0, 1.0);
                }
                cplx hr{};
                if (wStat < 1.0)
                    for (int p = 0; p < P && p < static_cast<int>(Upatch.size()); ++p) hr += (1.0 - wStat) * Upatch[p] * rear.patchMic[p][k];
                if (wStat > 0.0)
                    for (int i = 0; i < Nd; ++i) hr += wStat * rear.openingFraction * Urear[i] * rear.fallbackMic[i][k];
                h += hr;
            }
            H[k] = h * mic::capsuleResponse(cfg.mic.model, f);
        }
        H[0] = cplx{};

        synth::SynthOptions so;
        so.sampleRate = fs;
        so.irLength = spec.irLength;
        so.trimBulkDelay = cfg.output.trimBulkDelay;
        so.bulkDelaySeconds = bulkDelay;
        so.normalization = toNorm(cfg.output.normalization);
        so.referenceGain = constants::kOutputReferenceGain;
        singularBins = badBins;
        sres = synth::synthesize(H, nfft, so);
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
        const double q0 = modes.volumeDisp[0];
        auto zmech = [&](std::size_t k) {
            const double w = grid.omega(k);
            const double kw = w / air.c;
            std::vector<cplx> Zr, Zf;
            cav.rearImpedance(w, Zr);
            front0.frontLoad(k, Zf);
            cplx zac = Zr[0];
            for (int j = 1; j < Nd; ++j) {
                const double dd = std::hypot(cfg.cabinet.drivers[0].x - cfg.cabinet.drivers[j].x,
                                             cfg.cabinet.drivers[0].y - cfg.cabinet.drivers[j].y);
                zac += Zr[j] + radiation::mutualPistonImpedance(kw, front0.geometry().apertureRadius,
                                                                (*impl_->fronts.value)[j]->geometry().apertureRadius,
                                                                dd, air);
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

    impl_->lastH = H;
    impl_->lastZin = Zin;
    impl_->lastNfft = nfft;
    result.ir = std::move(sres.ir);
    d.generateMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tStart).count();
    return result;
}

} // namespace bw
