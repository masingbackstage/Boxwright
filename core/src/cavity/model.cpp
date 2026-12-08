// CavityModel: construction (all frequency-independent precomputation) and public accessors (MODEL §5).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/cavity/detail.hpp"
#include "impl.hpp"
#include "prism.hpp"

namespace bw::cavity {

namespace {
// Λ_n = Π 1/ε with ε_0 = 1, ε_{n>0} = 2 (MODEL §5.2).
double normOf(int nx, int ny, int nz) {
    return (nx == 0 ? 1.0 : 0.5) * (ny == 0 ? 1.0 : 0.5) * (nz == 0 ? 1.0 : 0.5);
}

// Continuum tables (MODEL §5.4, §5.5), every back type, over every port pair (drivers and opening patches). Edges e_k
// lie on a 1/3-octave grid from ω_lo = 2π f_s/√2, where r = 0, to Ω_max = 2π f_sample. Within each panel h = r·ρ_ab is
// linear in ω'. The Lorentzian kernel integrates in closed form over a linear panel (atan and log), so the continuum is
// an analytic function of s: causal by construction, with no quadrature nodes that depend on the bin frequency.
void buildContinuum(CavityModel::Impl& s, double sampleRateHz) {
    if (!(sampleRateHz > 0.0)) throw std::invalid_argument("cavity: sample rate must be positive");
    const std::size_t NP = static_cast<std::size_t>(s.nPort);
    const std::size_t npairs = NP * (NP + 1) / 2;
    const double perOct = constants::kContinuumPanelsPerOctave;
    const double e0 = kTwoPi * s.fSwitch / std::sqrt(2.0);  // r = 0 at and below f_s/√2 (MODEL §5.4)
    const double omegaMax = kTwoPi * sampleRateHz;
    s.omegaMax = omegaMax;
    s.contEdge.clear();
    s.contDecay.clear();
    s.contP.clear();
    s.contQ.clear();
    s.contTail.assign(npairs, 0.0);
    s.contStatic.assign(npairs, 0.0);
    const double octaves = std::log2(omegaMax / e0);
    if (!(octaves > 0.0)) return;  // crossover above the sampled band: r(Ω_max) = 0, so no continuum and no tail
    const std::size_t P = static_cast<std::size_t>(std::max(1.0, std::ceil(perOct * octaves)));
    for (std::size_t k = 0; k < P; ++k) s.contEdge.push_back(e0 * std::exp2(static_cast<double>(k) / perOct));
    s.contEdge.push_back(omegaMax);

    // h = r·ρ at every edge (ρ over every port pair, MODEL §5.4, §5.5).
    std::vector<std::vector<double>> h(P + 1, std::vector<double>(npairs, 0.0));
    std::vector<double> rho;
    for (std::size_t k = 0; k <= P; ++k) {
        const double f = s.contEdge[k] / kTwoPi;
        s.diffuseResistances(f, rho);
        const double r = s.crossoverWeight(f);
        for (std::size_t t = 0; t < npairs; ++t) h[k][t] = r * rho[t];
    }

    // Panel damping δ_k = c·S_w·Re β/V_box (MODEL §5.3, wall-averaged), at the geometric centre of the panel. S_w is the
    // wall area: the opening is a port, not an absorbing wall, so its area is removed (§5.5).
    const double sWall = s.geo.surfaceArea - s.openArea;
    for (std::size_t k = 0; k < P; ++k) {
        const double fMid = std::sqrt(s.contEdge[k] * s.contEdge[k + 1]) / kTwoPi;
        const double dk = s.opt.enableLosses ? s.air.c * sWall * s.reBeta(fMid) / s.geo.Vbox : 0.0;
        s.contDecay.push_back(std::max(dk, constants::kContinuumDampingFloorRel * kTwoPi * fMid));
    }

    // Linear coefficients h = p + q·ω' on each panel, and the static mass ∫ r ρ/ω'² dω' (MODEL §5.4 residual).
    s.contP.assign(npairs * P, 0.0);
    s.contQ.assign(npairs * P, 0.0);
    for (std::size_t t = 0; t < npairs; ++t) {
        double stat = 0.0;
        for (std::size_t k = 0; k < P; ++k) {
            const double eLo = s.contEdge[k], eHi = s.contEdge[k + 1];
            const double q = (h[k + 1][t] - h[k][t]) / (eHi - eLo);
            const double p = h[k][t] - q * eLo;
            s.contP[k * npairs + t] = p;
            s.contQ[k * npairs + t] = q;
            // ∫_lo^hi (p + q·ω')/ω'² dω' = p(1/lo − 1/hi) + q·ln(hi/lo).
            stat += p * (1.0 / eLo - 1.0 / eHi) + q * std::log(eHi / eLo);
        }
        // Constant ρ above Ω_max (MODEL §5.4): the tail mass h(Ω_max)/Ω_max; its static part is the same value.
        s.contTail[t] = h[P][t] / omegaMax;
        s.contStatic[t] = stat + s.contTail[t];
    }
}
} // namespace

CavityModel::CavityModel(const CabinetConfig& c, const Air& air, const CavityOptions& opt)
    : impl_(nullptr) {
    // Build into a local owner first, so that a throw below does not leak.
    std::unique_ptr<Impl> up(new Impl);
    Impl& s = *up;
    s.air = air;
    s.opt = opt;
    // Slanted box (MODEL §5.6): closed back only (§5.6.7(i)); the opening patches of §5.5 are not built on the prism.
    const bool slanted = c.cabinet.layout == Layout::L4x12Slant;
    if (slanted && c.cabinet.backType != BackType::Closed)
        throw std::invalid_argument("cavity: the slanted cabinet needs a closed back (MODEL §5.6.7(i))");
    s.slanted = slanted;
    s.geo = internalGeometry(c);
    const Cabinet& cab = c.cabinet;
    const InternalGeometry& g = s.geo;
    if (!(g.Lx > 0.0 && g.Ly > 0.0 && g.Lz > 0.0))
        throw std::invalid_argument("cavity: internal dimensions must be positive");
    if (!(g.Vnet > 0.0))
        throw std::invalid_argument("cavity: net volume (box minus drivers and bracing) must be positive");
    const double c0 = air.c, rho = air.rho, rc2 = air.rhoC2();

    // ---- Driver rear faces (MODEL §5.1, §4.3) -------------------------------------------------------
    s.nDrv = static_cast<int>(cab.drivers.size());
    const int N = s.nDrv;
    if (N > 0 && !(c.speaker.Sd > 0.0)) throw std::invalid_argument("cavity: speaker Sd must be positive");
    s.drvA = N > 0 ? std::sqrt(c.speaker.Sd / kPi) : 0.0;
    // Rear faces: on the plane z' = 0 for the rectangle; on their own planes of §5.6.3 for the slanted box.
    std::vector<prism::RearFrame> frames;
    for (const DriverPlacement& d : cab.drivers) {
        if (slanted) {
            frames.push_back(prism::rearFrame(c, d));
            s.drvX.push_back(frames.back().x);
            s.drvY.push_back(frames.back().y);
        } else {
            // Cabinet frame → internal frame: x' = x − t_w, y' = y − t_w (MODEL §5.1).
            s.drvX.push_back(d.x - cab.wallThickness);
            s.drvY.push_back(d.y - cab.wallThickness);
        }
        // Effective mounting: per-driver override, else the cabinet-wide setting (MODEL §4.3).
        const Mounting m = d.mountingOverride.value_or(c.mounting.mounting);
        s.frontLoaded.push_back(m == Mounting::FrontLoaded);
    }
    s.drvDist.assign(static_cast<std::size_t>(N) * N, 0.0);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            double& dij = s.drvDist[static_cast<std::size_t>(i) * N + j];
            if (slanted) {  // 3-D distance between rear-face centres (MODEL §5.6.5)
                const double dx = frames[i].x - frames[j].x, dy = frames[i].y - frames[j].y, dz = frames[i].z - frames[j].z;
                dij = std::sqrt(dx * dx + dy * dy + dz * dz);
            } else {
                dij = std::hypot(s.drvX[i] - s.drvX[j], s.drvY[i] - s.drvY[j]);
            }
        }
    if (slanted) {
        // Each rear disk lies in Ω and inside the box in x (MODEL §5.6.3, §5.6.7(v)).
        const SlantSection sec = slantSection(c);
        for (const prism::RearFrame& f : frames) {
            const bool inX = f.x - s.drvA >= -1e-12 && f.x + s.drvA <= g.Lx + 1e-12;
            if (!inX || !rearDiskInsideSection(sec, f.y, f.z, f.ty, f.tz, s.drvA))
                throw std::invalid_argument("cavity: a driver's rear disk is not inside the slanted cross-section (MODEL §5.6.7(v))");
        }
    }
    s.ductLength = cab.baffleThickness;
    s.ductRadius = c.mounting.cutoutRadius;
    const bool anyFront = std::any_of(s.frontLoaded.begin(), s.frontLoaded.end(), [](bool b) { return b; });
    if (anyFront && !(s.ductRadius > 0.0))
        throw std::invalid_argument("cavity: cutout radius must be positive for front-loaded drivers");

    // ---- Lining and fill (MODEL §5.3) --------------------------------------------------------------
    s.lined = cab.liningThickness > 0.0 && cab.liningFlowResistivity > 0.0 && cab.liningCoverage > 0.0;
    s.liningD = cab.liningThickness;
    s.sigma = cab.liningFlowResistivity;
    s.coverage = std::clamp(cab.liningCoverage, 0.0, 1.0);
    s.fillPhi = std::clamp(cab.fillFraction, 0.0, 1.0);

    // ---- Opening patches on the back face (MODEL §5.5) ---------------------------------------------
    if (cab.backType != BackType::Closed) {
        double x1 = 0.0, x2 = g.Lx, y1 = 0.0, y2 = g.Ly;  // fully open back: whole internal back face
        if (cab.backType == BackType::HalfOpen) {
            s.neckLength = std::max(0.0, cab.backThickness);
            // Rectangle centred at (W/2, openingCenterY), converted to the internal frame.
            const double xc = 0.5 * g.Lx;
            const double yc = cab.openingCenterY - cab.wallThickness;
            x1 = std::clamp(xc - 0.5 * cab.openingWidth, 0.0, g.Lx);
            x2 = std::clamp(xc + 0.5 * cab.openingWidth, 0.0, g.Lx);
            y1 = std::clamp(yc - 0.5 * cab.openingHeight, 0.0, g.Ly);
            y2 = std::clamp(yc + 0.5 * cab.openingHeight, 0.0, g.Ly);
        }
        const double w = x2 - x1, h = y2 - y1;
        if (w > 0.0 && h > 0.0) {
            const int px = std::max(1, opt.patchesX), py = std::max(1, opt.patchesY);
            s.patchW = w / px;
            s.patchH = h / py;
            s.nPatch = px * py;
            s.openArea = w * h;
            for (int j = 0; j < py; ++j) {
                for (int i = 0; i < px; ++i) {
                    const double xi = x1 + (i + 0.5) * s.patchW;
                    const double yj = y1 + (j + 0.5) * s.patchH;
                    s.patchX.push_back(xi);
                    s.patchY.push_back(yj);
                    // Cabinet frame; the back outer face is at z = −depth (MODEL §0).
                    s.patches.push_back(OpeningPatch{Vec3{xi + cab.wallThickness, yj + cab.wallThickness, -cab.depth},
                                                     s.patchW, s.patchH});
                }
            }
        }
    }
    const int P = s.nPatch;
    s.patchDist.assign(static_cast<std::size_t>(P) * P, 0.0);
    for (int p = 0; p < P; ++p)
        for (int q = 0; q < P; ++q)
            s.patchDist[static_cast<std::size_t>(p) * P + q] =
                std::hypot(s.patchX[p] - s.patchX[q], s.patchY[p] - s.patchY[q]);
    s.nPort = N + P;

    // ---- Switch frequency (MODEL §5.4) -------------------------------------------------------------
    if (opt.switchHz > 0.0) {
        s.fSwitch = opt.switchHz;
    } else {
        // N(f_switch) = 150 modes in the box: f = (150·3c³/(4π V))^{1/3}, clamped (task brief).
        const double fModal = std::cbrt(tuning::kSwitchModeCount * 3.0 * c0 * c0 * c0 / (4.0 * kPi * g.Vbox));
        s.fSwitch = std::clamp(fModal, tuning::kSwitchMinHz, tuning::kSwitchMaxHz);
    }
    // ---- Retained modes (MODEL §5.2, §5.4) ---------------------------------------------------------
    // Modes above √2·f_switch carry no modal weight (r = 1 there), so they are not retained and the continuum takes
    // over. The same for every back type: openings are ports of the same network (§5.5), not a separate model.
    s.hasContinuum = opt.enableModes;
    const double fTrunc = std::sqrt(2.0) * s.fSwitch;
    // Slanted box (MODEL §5.6.2): the cross-section modes below κ_max = 2πf_1/c. The same mesh gives the rear-face quadrature.
    prism::CrossModes cross;
    if (slanted) cross = prism::buildCrossModes(c, c0, fTrunc, opt.enableModes);
    std::vector<ModeIndex> cand;
    if (opt.enableModes) {
        cand = slanted ? prism::enumeratePrismModes(cross, g.Lx, c0, fTrunc) : enumerateModes(g.Lx, g.Ly, g.Lz, c0, fTrunc);
    } else {
        ModeIndex zero;  // (0,0,0) only: lumped compliance (test 1a)
        zero.crossMode = slanted ? 0 : -1;
        cand.push_back(zero);
    }
    const std::size_t keep = static_cast<std::size_t>(std::max(1, opt.maxModes));
    if (cand.size() > keep) cand.resize(keep);  // keep the lowest
    const int M = static_cast<int>(cand.size());
    s.nModes1 = M - 1;
    s.modeInfo.reserve(cand.size());
    for (const ModeIndex& m : cand) {
        const double dec = slanted
            ? s.decayPrism(m.nx, cross.boundary[static_cast<std::size_t>(m.crossMode)], m.nx == 0 && m.crossMode == 0,
                           m.frequency)
            : s.decay(m.nx, m.ny, m.nz, m.frequency);
        s.modeInfo.push_back(ModeInfo{m.nx, m.ny, m.nz, m.frequency, dec, m.crossMode});
        s.omegaN.push_back(kTwoPi * m.frequency);
        s.lambdaN.push_back(normOf(m.nx, m.ny, m.nz));
        s.modeWeight.push_back(1.0 - s.crossoverWeight(m.frequency));
    }
    for (int n = 1; n < M; ++n) {  // contiguous per-mode constants for the modal sums (index n−1)
        s.modeWn2.push_back(s.omegaN[n] * s.omegaN[n]);
        s.modeTwoDelta.push_back(2.0 * s.modeInfo[n].decay);
        s.modeWt.push_back(s.modeWeight[n]);
    }

    // Disk quadrature sized to the largest in-plane wavenumber times the disk radius (MODEL §5.2 item 3). For the slanted box
    // the in-plane wavenumber is (n_x π/L_x, κ_m) (§5.6.2).
    double kMaxA = 0.0;
    for (const ModeInfo& m : s.modeInfo) {
        const double kx = m.nx * kPi / g.Lx;
        const double ky = slanted ? cross.kappa[static_cast<std::size_t>(m.crossMode)] : m.ny * kPi / g.Ly;
        kMaxA = std::max(kMaxA, std::hypot(kx, ky) * s.drvA);
    }
    const int nr = detail::diskRadialNodes(kMaxA);
    const int nt = detail::diskAzimuthNodes(kMaxA);

    // Mode shapes at every port: drivers (disk means at z' = 0), patches (exact means at z' = L_z).
    const int NP = s.nPort;
    std::vector<double> psi(static_cast<std::size_t>(M) * NP, 0.0);
    if (slanted) {
        // Slanted box (MODEL §5.6.3): Ψ̄ is the disk mean of cos(n_x π x'/L_x)·Φ_m over each rear face, with Φ_m from the FE
        // interpolant. A closed back has no patches (§5.6.7(i)), so the ports are the drivers alone.
        std::vector<prism::DiskSamples> disks;
        disks.reserve(static_cast<std::size_t>(N));
        for (int i = 0; i < N; ++i) disks.push_back(prism::sampleRearDisk(cross, frames[i], s.drvA, nr, nt));
        std::vector<std::vector<std::vector<double>>> phiAt(cross.phi.size());  // [m][driver][disk point]
        for (std::size_t mm = 0; mm < cross.phi.size(); ++mm)
            for (int i = 0; i < N; ++i) phiAt[mm].push_back(prism::sampleNodal(cross, cross.phi[mm], disks[i]));
        for (int n = 0; n < M; ++n) {
            const ModeInfo& m = s.modeInfo[n];
            const auto mm = static_cast<std::size_t>(m.crossMode);
            for (int i = 0; i < N; ++i)
                psi[static_cast<std::size_t>(n) * NP + i] = prism::diskMeanMode(disks[i], phiAt[mm][i], m.nx, g.Lx);
        }
    } else {
        for (int n = 0; n < M; ++n) {
            const ModeInfo& m = s.modeInfo[n];
            for (int i = 0; i < N; ++i)
                psi[static_cast<std::size_t>(n) * NP + i] =
                    detail::diskMeanCosineMode(m.nx, m.ny, g.Lx, g.Ly, s.drvX[i], s.drvY[i], s.drvA, nr, nt);
            const double zSign = (m.nz % 2 == 0) ? 1.0 : -1.0;  // cos(n_z·π·L_z/L_z) = (−1)^{n_z}
            for (int p = 0; p < P; ++p) {
                const double x1 = s.patchX[p] - 0.5 * s.patchW, x2 = s.patchX[p] + 0.5 * s.patchW;
                const double y1 = s.patchY[p] - 0.5 * s.patchH, y2 = s.patchY[p] + 0.5 * s.patchH;
                psi[static_cast<std::size_t>(n) * NP + N + p] = detail::meanCos1D(m.nx, g.Lx, x1, x2) *
                                                                 detail::meanCos1D(m.ny, g.Ly, y1, y2) * zSign;
            }
        }
    }

    // Pair products ψ̄_a ψ̄_b / Λ_n for every unordered port pair and non-zero mode (MODEL §5.2, §5.5).
    const std::size_t npairs = static_cast<std::size_t>(NP) * (NP + 1) / 2;
    s.psiBar = psi;  // kept for the panel coupling (MODEL §9.2); same values as the pair products below
    s.pairData.assign(npairs * static_cast<std::size_t>(s.nModes1), 0.0);
    for (int a = 0; a < NP; ++a) {
        for (int b = a; b < NP; ++b) {
            const std::size_t t = s.tri(a, b);
            for (int n = 1; n < M; ++n)
                s.pairData[static_cast<std::size_t>(n - 1) * npairs + t] =
                    psi[static_cast<std::size_t>(n) * NP + a] * psi[static_cast<std::size_t>(n) * NP + b] /
                    s.lambdaN[n];
        }
    }

    if (s.hasContinuum) buildContinuum(s, opt.sampleRateHz);

    // Truncation residual mass M_res (MODEL §5.2, §5.5) for every port pair: the modes above f_trunc add, at low
    // frequency, the local near-field (half-space) mass of each port minus the part the kept modes and the continuum
    // already represent. Drivers (baffle) and opening patches (back panel) both get it: the patch's outside radiation
    // impedance (§5.5) does not contain the cavity-side near field. Self term: low-frequency mass of a baffled piston
    // 8ρ/(3π²a), with the equal-area radius for a rectangular patch; mutual: ρ/(2πd), where for a driver and a patch
    // on opposite walls d is the 3-D distance across the cavity (L_z between the two planes).
    const int NPt = s.nPort;
    s.resMass.assign(static_cast<std::size_t>(NPt) * NPt, 0.0);
    const double kV = rc2 / g.Vbox;  // ρc²/V with the modal volume V = V_box
    const double patchA = s.nPatch > 0 ? std::sqrt(s.patchW * s.patchH / kPi) : 0.0;
    for (int i = 0; i < NPt; ++i) {
        for (int j = i; j < NPt; ++j) {
            const bool di = i < N, dj = j < N;
            const std::size_t t = s.tri(i, j);
            double S = 0.0;  // (ρc²/V) Σ_{n≠0 kept} w_n ψ̄_i ψ̄_j / (Λ_n ω_n²), w_n = modal weight (MODEL §5.4)
            for (int n = 1; n < M; ++n)
                S += s.modeWeight[n] * s.pairData[static_cast<std::size_t>(n - 1) * npairs + t] /
                     (s.omegaN[n] * s.omegaN[n]);
            S *= kV;
            // Continuum static mass ∫ r ρ/ω'² dω' including the tail (MODEL §5.4 residual); zero without it.
            if (s.hasContinuum) S += s.contStatic[t];
            double mres = 0.0;
            if (i == j) {
                mres = std::max(0.0, 8.0 * rho / (3.0 * kPi * kPi * (di ? s.drvA : patchA)) - S);
            } else {
                double d = 0.0;
                if (di && dj) {
                    d = s.drvDist[static_cast<std::size_t>(i) * N + j];
                } else if (!di && !dj) {
                    d = s.patchDist[static_cast<std::size_t>(i - N) * s.nPatch + (j - N)];
                } else {  // driver i on the baffle (z' = 0), patch j on the back panel (z' = L_z)
                    const double dx = s.drvX[i] - s.patchX[j - N], dy = s.drvY[i] - s.patchY[j - N];
                    d = std::sqrt(dx * dx + dy * dy + g.Lz * g.Lz);
                }
                if (d > 0.0) mres = std::max(0.0, rho / (2.0 * kPi * d) - S);
            }
            s.resMass[static_cast<std::size_t>(i) * NPt + j] = mres;
            s.resMass[static_cast<std::size_t>(j) * NPt + i] = mres;
        }
    }

    impl_ = up.release();
}

CavityModel::~CavityModel() { delete impl_; }

CavityModel::CavityModel(CavityModel&& other) noexcept : impl_(other.impl_) { other.impl_ = nullptr; }

CavityModel& CavityModel::operator=(CavityModel&& other) noexcept {
    if (this != &other) {
        delete impl_;
        impl_ = other.impl_;
        other.impl_ = nullptr;
    }
    return *this;
}

int CavityModel::numDrivers() const { return impl_->nDrv; }

const InternalGeometry& CavityModel::geometry() const { return impl_->geo; }

const std::vector<ModeInfo>& CavityModel::modes() const { return impl_->modeInfo; }

double CavityModel::compliance() const {
    // C_ab = V_eff(ω→0)/(ρc²), with F(0) = 1 (MODEL §5.3). Equals V_net/(ρc²) when there is no fill.
    const Impl& s = *impl_;
    return s.geo.Vnet * (1.0 + s.fillPhi * (s.air.gamma - 1.0)) / s.air.rhoC2();
}

double CavityModel::switchFrequency() const { return impl_->fSwitch; }

const std::vector<OpeningPatch>& CavityModel::openingPatches() const { return impl_->patches; }

std::vector<ModeInfo> CavityModel::lowestModes(int n) const {
    std::vector<ModeInfo> out;
    if (n <= 0) return out;
    const Impl& s = *impl_;
    if (s.slanted) {
        // Slanted box (MODEL §5.6.2): the cross-section modes are computed only below f_1, so the list is the retained set.
        const std::size_t take = std::min(s.modeInfo.size(), static_cast<std::size_t>(n));
        out.assign(s.modeInfo.begin(), s.modeInfo.begin() + static_cast<std::ptrdiff_t>(take));
        return out;
    }
    // Analytic list, independent of the retained set: grow the frequency bound until it holds n modes.
    double fMax = std::max(2.0 * s.fSwitch, 1.0);
    std::vector<ModeIndex> cand;
    for (int guard = 0; guard < 64; ++guard) {
        cand = enumerateModes(s.geo.Lx, s.geo.Ly, s.geo.Lz, s.air.c, fMax);
        if (static_cast<int>(cand.size()) >= n) break;
        fMax *= 2.0;
    }
    const std::size_t take = std::min(cand.size(), static_cast<std::size_t>(n));
    for (std::size_t k = 0; k < take; ++k) {
        const ModeIndex& m = cand[k];
        out.push_back(ModeInfo{m.nx, m.ny, m.nz, m.frequency, s.decay(m.nx, m.ny, m.nz, m.frequency)});
    }
    return out;
}

} // namespace bw::cavity
