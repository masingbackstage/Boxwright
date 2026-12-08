// Panel coupling interface of the cavity (MODEL §9.2): the modal Green's functions of the coupling set, the rear
// impedance with the wall mouth correction ΔZ inserted at the mouth, and the mouth volume velocities that drive the
// cavity. The arithmetic follows rearImpedance() step for step, so that ΔZ = 0 gives the same impedance exactly.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/math/linalg.hpp"
#include "impl.hpp"

namespace bw::cavity {

namespace {

// n = 0 term of §5.3 on the complex V_eff, the same expression as the n = 0 term of portMatrix(). Fill enters only here.
cplx zeroModeGreen(const CavityModel::Impl& s, double w) {
    const double omegaR = kTwoPi * tuning::kFillRelaxationHz;
    const double xf = w / omegaR;
    const double fDen = 1.0 + xf * xf;
    const cplx F{1.0 / fDen, -xf / fDen};  // 1/(1 + jx)
    const double cFill = s.fillPhi * (s.air.gamma - 1.0);
    const cplx veff{s.geo.Vnet * (1.0 + cFill * F.real()), s.geo.Vnet * cFill * F.imag()};
    const double delta0 = s.modeInfo[0].decay;
    return s.air.rhoC2() / (veff * cplx{2.0 * delta0, w});  // ρc²/(V_eff (2δ_0 + jω))
}

// Duct two-port coefficients of §4.3 per driver: C_i = j sin(kL)/Z_0, D_i = cos kL for front-loaded drivers and
// C = 0, D = 1 for rear-loaded ones, as applyDucts() forms them.
void ductCoefficients(const CavityModel::Impl& s, double w, std::vector<cplx>& C, std::vector<cplx>& D) {
    const int N = s.nDrv;
    C.assign(static_cast<std::size_t>(N), cplx{});
    D.assign(static_cast<std::size_t>(N), cplx{1.0, 0.0});
    if (std::none_of(s.frontLoaded.begin(), s.frontLoaded.end(), [](bool b) { return b; })) return;
    const double kL = (w / s.air.c) * s.ductLength;
    const double sn = std::sin(kL), cs = std::cos(kL);
    const double z0 = s.air.rhoC() / (kPi * s.ductRadius * s.ductRadius);
    for (int i = 0; i < N; ++i) {
        if (!s.frontLoaded[static_cast<std::size_t>(i)]) continue;
        C[static_cast<std::size_t>(i)] = kJ * (sn / z0);
        D[static_cast<std::size_t>(i)] = cs;
    }
}

// Adds the mouth correction ΔZ (N×N, row-major) to Z. An empty ΔZ means no correction.
void addMouthCorrection(std::vector<cplx>& Z, const std::vector<cplx>& dZ) {
    if (dZ.empty()) return;
    if (dZ.size() != Z.size()) throw std::invalid_argument("mouth correction must be N x N");
    for (std::size_t k = 0; k < Z.size(); ++k) Z[k] += dZ[k];
}

} // namespace

CouplingData CavityModel::couplingData(double fMaxHz) const {
    const Impl& s = *impl_;
    CouplingData out;
    out.geometry = s.geo;
    out.numDrivers = s.nDrv;
    const int M = static_cast<int>(s.modeInfo.size());
    const std::size_t NP = static_cast<std::size_t>(s.nPort);
    for (int n = 0; n < M; ++n) {
        const ModeInfo& mi = s.modeInfo[static_cast<std::size_t>(n)];
        if (n > 0 && mi.frequency > fMaxHz) break;  // modeInfo is sorted by frequency
        CouplingMode m;
        m.nx = mi.nx;
        m.ny = mi.ny;
        m.nz = mi.nz;
        m.frequency = mi.frequency;
        m.decay = mi.decay;
        m.weight = s.modeWeight[static_cast<std::size_t>(n)];
        m.lambda = s.lambdaN[static_cast<std::size_t>(n)];
        m.psiBar.assign(static_cast<std::size_t>(s.nDrv), 0.0);
        for (int i = 0; i < s.nDrv; ++i)
            m.psiBar[static_cast<std::size_t>(i)] = s.psiBar[static_cast<std::size_t>(n) * NP + static_cast<std::size_t>(i)];
        out.modes.push_back(std::move(m));
    }
    return out;
}

void CavityModel::modalGreen(double omega, double fMaxHz, std::vector<cplx>& G) const {
    const Impl& s = *impl_;
    const double w = std::max(omega, tuning::kMinOmega);
    const std::size_t M = s.modeInfo.size();
    std::size_t count = 1;  // n = 0 always
    while (count < M && s.modeInfo[count].frequency <= fMaxHz) ++count;
    G.assign(count, cplx{});
    G[0] = zeroModeGreen(s, w);
    const double kV = s.air.rhoC2() / s.geo.Vbox;  // ρc²/V_box, §5.3 (modal terms use V_box)
    const double w2 = w * w;
    for (std::size_t n = 1; n < count; ++n) {
        const std::size_t m = n - 1;  // modeWn2 / modeTwoDelta / modeWt are indexed from n = 1
        const double a = s.modeWn2[m] - w2;      // ω_n² − ω²
        const double b = s.modeTwoDelta[m] * w;  // 2δ_n ω
        const double inv = s.modeWt[m] / (a * a + b * b);
        // w_n = jω·modeWt/(a + jb) = (ωb + jωa)·modeWt/(a² + b²), the weight of portMatrix() (MODEL §5.2, §5.4).
        const cplx wn{w * b * inv, w * a * inv};
        G[n] = kV * wn / s.lambdaN[n];
    }
}

void CavityModel::rearImpedanceWithMouthCorrection(double omega, const std::vector<cplx>& dZ,
                                                   std::vector<cplx>& Z) const {
    const Impl& s = *impl_;
    const int N = s.nDrv;
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    if (N == 0) return;
    const double w = std::max(omega, tuning::kMinOmega);
    if (s.nPatch == 0) {
        // Closed box: modal sum, residual, continuum (rearImpedance), then the mouth correction, then the duct.
        s.modalCavity(w, Z);
        if (s.closedCont) s.addContinuum(w, Z);
        addMouthCorrection(Z, dZ);
        s.applyDucts(w, Z);
        return;
    }
    // Open/half-open back: the port model's driver block takes ΔZ before the duct and the opening blend (MODEL §5.5).
    const double t = s.blendWeight(w / kTwoPi);
    std::vector<cplx> zModal, zDiffuse;
    if (t < 1.0) {
        s.modalCavity(w, zModal);
        addMouthCorrection(zModal, dZ);
        s.applyDucts(w, zModal);
    }
    if (t > 0.0) s.diffuseDrivers(w, zDiffuse);
    for (std::size_t k = 0; k < Z.size(); ++k) {
        if (t <= 0.0) Z[k] = zModal[k];
        else if (t >= 1.0) Z[k] = zDiffuse[k];
        else Z[k] = (1.0 - t) * zModal[k] + t * zDiffuse[k];
    }
}

void CavityModel::mouthVolumeVelocities(double omega, const std::vector<cplx>& dZ, const std::vector<cplx>& Q,
                                        std::vector<cplx>& U) const {
    const Impl& s = *impl_;
    const int N = s.nDrv;
    const std::size_t n = static_cast<std::size_t>(N);
    U.assign(n, cplx{});
    if (N == 0 || Q.size() < n) return;
    const double w = std::max(omega, tuning::kMinOmega);
    const double t = s.nPatch == 0 ? 0.0 : s.blendWeight(w / kTwoPi);  // openings only (MODEL §5.5)
    std::vector<cplx> uModal(n, cplx{});
    if (t < 1.0) {
        std::vector<cplx> Zm;  // mouth impedance before the duct, as rearImpedanceWithMouthCorrection() forms it
        s.modalCavity(w, Zm);
        if (s.closedCont) s.addContinuum(w, Zm);
        addMouthCorrection(Zm, dZ);
        std::vector<cplx> C, D;
        ductCoefficients(s, w, C, D);
        // M2 = C·Z_mouth + D (MODEL §4.3, §9.2); U_modal = M2⁻¹(−Q). The duct already forms this inverse in applyDucts().
        std::vector<cplx> M2(n * n, cplx{});
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                M2[i * n + j] = C[i] * Zm[i * n + j] + (i == j ? D[i] : cplx{});
        if (linalg::invert(M2, N)) {
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) uModal[i] += M2[i * n + j] * (-Q[j]);
        } else {
            for (std::size_t i = 0; i < n; ++i) uModal[i] = -Q[i];  // singular duct: the cavity impedance is unchanged there too
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        const cplx diffuse = -Q[i];  // diffuse drivers carry no duct (rearImpedance)
        U[i] = t >= 1.0 ? diffuse : (t <= 0.0 ? uModal[i] : (1.0 - t) * uModal[i] + t * diffuse);
    }
}

} // namespace bw::cavity
