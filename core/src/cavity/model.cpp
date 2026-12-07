// CavityModel: construction (all frequency-independent precomputation) and public accessors (MODEL §5).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/cavity/detail.hpp"
#include "impl.hpp"

namespace bw::cavity {

namespace {
// Λ_n = Π 1/ε with ε_0 = 1, ε_{n>0} = 2 (MODEL §5.2).
double normOf(int nx, int ny, int nz) {
    return (nx == 0 ? 1.0 : 0.5) * (ny == 0 ? 1.0 : 0.5) * (nz == 0 ? 1.0 : 0.5);
}
} // namespace

CavityModel::CavityModel(const CabinetConfig& c, const Air& air, const CavityOptions& opt)
    : impl_(nullptr) {
    // Build into a local owner first, so that a throw below does not leak.
    std::unique_ptr<Impl> up(new Impl);
    Impl& s = *up;
    s.air = air;
    s.opt = opt;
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
    for (const DriverPlacement& d : cab.drivers) {
        // Cabinet frame → internal frame: x' = x − t_w, y' = y − t_w (MODEL §5.1).
        s.drvX.push_back(d.x - cab.wallThickness);
        s.drvY.push_back(d.y - cab.wallThickness);
        // Effective mounting: per-driver override, else the cabinet-wide setting (MODEL §4.3).
        const Mounting m = d.mountingOverride.value_or(c.mounting.mounting);
        s.frontLoaded.push_back(m == Mounting::FrontLoaded);
    }
    s.drvDist.assign(static_cast<std::size_t>(N) * N, 0.0);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            s.drvDist[static_cast<std::size_t>(i) * N + j] =
                std::hypot(s.drvX[i] - s.drvX[j], s.drvY[i] - s.drvY[j]);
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

    // ---- Switch frequency and blend (MODEL §5.4, §5.5) ---------------------------------------------
    if (opt.switchHz > 0.0) {
        s.fSwitch = opt.switchHz;
    } else {
        // N(f_switch) = 150 modes in the box: f = (150·3c³/(4π V))^{1/3}, clamped (task brief).
        const double fModal = std::cbrt(tuning::kSwitchModeCount * 3.0 * c0 * c0 * c0 / (4.0 * kPi * g.Vbox));
        s.fSwitch = std::clamp(fModal, tuning::kSwitchMinHz, tuning::kSwitchMaxHz);
    }
    s.fOpen = P > 0 ? c0 / (4.0 * std::max(s.patchW, s.patchH))
                    : std::numeric_limits<double>::infinity();
    s.fBlend = P > 0 ? std::min(s.fSwitch, s.fOpen) : s.fSwitch;

    // ---- Retained modes (MODEL §5.2) ---------------------------------------------------------------
    const double fTrunc = tuning::kTruncationFactor * s.fSwitch;
    std::vector<ModeIndex> cand;
    if (opt.enableModes) cand = enumerateModes(g.Lx, g.Ly, g.Lz, c0, fTrunc);
    else cand.push_back(ModeIndex{});  // (0,0,0) only: lumped compliance (test 1a)
    const std::size_t keep = static_cast<std::size_t>(std::max(1, opt.maxModes));
    if (cand.size() > keep) cand.resize(keep);  // keep the lowest
    const int M = static_cast<int>(cand.size());
    s.nModes1 = M - 1;
    s.modeInfo.reserve(cand.size());
    for (const ModeIndex& m : cand) {
        s.modeInfo.push_back(ModeInfo{m.nx, m.ny, m.nz, m.frequency,
                                      s.decay(m.nx, m.ny, m.nz, m.frequency)});
        s.omegaN.push_back(kTwoPi * m.frequency);
        s.lambdaN.push_back(normOf(m.nx, m.ny, m.nz));
    }

    // Disk quadrature sized to the largest in-plane wavenumber times the disk radius (MODEL §5.2 item 3).
    double kMaxA = 0.0;
    for (const ModeInfo& m : s.modeInfo) {
        const double kx = m.nx * kPi / g.Lx, ky = m.ny * kPi / g.Ly;
        kMaxA = std::max(kMaxA, std::hypot(kx, ky) * s.drvA);
    }
    const int nr = detail::diskRadialNodes(kMaxA);
    const int nt = detail::diskAzimuthNodes(kMaxA);

    // Mode shapes at every port: drivers (disk means at z' = 0), patches (exact means at z' = L_z).
    const int NP = s.nPort;
    std::vector<double> psi(static_cast<std::size_t>(M) * NP, 0.0);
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

    // Pair products ψ̄_a ψ̄_b / Λ_n for every unordered port pair and non-zero mode (MODEL §5.2, §5.5).
    const std::size_t npairs = static_cast<std::size_t>(NP) * (NP + 1) / 2;
    s.pairData.assign(npairs * static_cast<std::size_t>(s.nModes1), 0.0);
    for (int a = 0; a < NP; ++a) {
        for (int b = a; b < NP; ++b) {
            const std::size_t t = s.tri(a, b);
            for (int n = 1; n < M; ++n)
                s.pairData[t * s.nModes1 + (n - 1)] =
                    psi[static_cast<std::size_t>(n) * NP + a] * psi[static_cast<std::size_t>(n) * NP + b] /
                    s.lambdaN[n];
        }
    }

    // Truncation residual mass M_res (MODEL §5.2) for every port pair on the SAME wall: the modes above f_trunc
    // add, at low frequency, the local near-field (half-space) mass of each port minus the part the kept modes
    // already represent. Drivers (baffle) and opening patches (back panel) both get it: the patch's outside
    // radiation impedance (§5.5) does not contain the cavity-side near field. Self term: low-frequency mass of a
    // baffled piston 8ρ/(3π²a), with the equal-area radius for a rectangular patch; mutual: ρ/(2πd). Pairs on
    // opposite walls (driver–patch, separated by L_z) converge in the kept modal sum and get none.
    const int NPt = s.nPort;
    s.resMass.assign(static_cast<std::size_t>(NPt) * NPt, 0.0);
    const double kV = rc2 / g.Vbox;  // ρc²/V with the modal volume V = V_box
    const double patchA = s.nPatch > 0 ? std::sqrt(s.patchW * s.patchH / kPi) : 0.0;
    for (int i = 0; i < NPt; ++i) {
        for (int j = i; j < NPt; ++j) {
            const bool di = i < N, dj = j < N;
            if (di != dj) continue;  // opposite walls
            const std::size_t t = s.tri(i, j);
            double S = 0.0;  // (ρc²/V) Σ_{n≠0 kept} ψ̄_i ψ̄_j / (Λ_n ω_n²)
            for (int n = 1; n < M; ++n) S += s.pairData[t * s.nModes1 + (n - 1)] / (s.omegaN[n] * s.omegaN[n]);
            S *= kV;
            double mres = 0.0;
            if (i == j) {
                mres = std::max(0.0, 8.0 * rho / (3.0 * kPi * kPi * (di ? s.drvA : patchA)) - S);
            } else {
                const double d = di ? s.drvDist[static_cast<std::size_t>(i) * N + j]
                                    : s.patchDist[static_cast<std::size_t>(i - N) * s.nPatch + (j - N)];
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
