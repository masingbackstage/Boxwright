// Per-frequency evaluation of the cavity (MODEL §5.2–§5.5, §4.3): modal/port Green's function, truncation
// residual, opening patches, diffuse load above f_switch, duct two-ports, and the log-linear blend.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/math/linalg.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "impl.hpp"

namespace bw::cavity {

void CavityModel::Impl::portMatrix(double omega, std::vector<cplx>& G) const {
    const int NP = nPort, M1 = nModes1;
    G.assign(static_cast<std::size_t>(NP) * NP, cplx{});

    // Mode weights w_n = jω / (ω_n² − ω² + 2jδ_nω), MODEL §5.2 (e^{jωt}).
    std::vector<cplx> w(static_cast<std::size_t>(M1));
    for (int n = 1; n <= M1; ++n) {
        const double wn = omegaN[n];
        const double dn = modeInfo[n].decay;
        w[n - 1] = kJ * omega / cplx{wn * wn - omega * omega, 2.0 * dn * omega};
    }

    // n = 0 term: lumped compliance on V_eff, (ρc²/V_eff)/(jω + 2δ_0). Fill enters only here (MODEL §5.3);
    // the complex V_eff = V_net[1 + φ(γ−1)F(ω)], F = 1/(1 + jω/ω_r) with ω_r = 2π·150 Hz.
    const double omegaR = kTwoPi * tuning::kFillRelaxationHz;
    const cplx F = 1.0 / cplx{1.0, omega / omegaR};
    const cplx veff = geo.Vnet * (1.0 + fillPhi * (air.gamma - 1.0) * F);
    const double delta0 = modeInfo[0].decay;
    const cplx g0 = (air.rhoC2() / veff) / (kJ * omega + 2.0 * delta0);

    // Modal sum n ≥ 1 on the net-of-fill modal volume V_box (MODEL §5.3: modal terms use V_box).
    const double kV = air.rhoC2() / geo.Vbox;
    for (int a = 0; a < NP; ++a) {
        for (int b = a; b < NP; ++b) {
            const double* pd = pairData.data() + tri(a, b) * static_cast<std::size_t>(M1);
            double re = 0.0, im = 0.0;
            for (int n = 0; n < M1; ++n) {
                re += pd[n] * w[n].real();
                im += pd[n] * w[n].imag();
            }
            const cplx g = g0 + kV * cplx{re, im};
            G[static_cast<std::size_t>(a) * NP + b] = g;
            G[static_cast<std::size_t>(b) * NP + a] = g;  // reciprocity: Z_ij = Z_ji by construction
        }
    }

    // Truncation residual (MODEL §5.2): Z_res = jω M_res for port pairs on the same wall.
    if (opt.enableResidual) {
        for (int i = 0; i < NP; ++i)
            for (int j = 0; j < NP; ++j)
                G[static_cast<std::size_t>(i) * NP + j] += kJ * omega * resMass[static_cast<std::size_t>(i) * NP + j];
    }
}

bool CavityModel::Impl::patchTransfer(double omega, const std::vector<cplx>& G, std::vector<cplx>& X) const {
    const int N = nDrv, P = nPatch, NP = nPort;
    const double k = omega / air.c;
    // Self radiation of a patch: baffled piston of equal area (MODEL §5.5); mutual: jωρe^{−jkd}/(2πd).
    // Both are documented approximations for the back plane (see the report).
    const cplx self = radiation::baffledRectImpedance(k, patchW, patchH, air) +
                      kJ * omega * air.rho * neckLength / (patchW * patchH);
    std::vector<cplx> A(static_cast<std::size_t>(P) * P), B(static_cast<std::size_t>(P) * N);
    for (int p = 0; p < P; ++p) {
        for (int q = 0; q < P; ++q) {
            cplx z = G[static_cast<std::size_t>(N + p) * NP + (N + q)];
            if (p == q) {
                z += self;
            } else {
                const double d = patchDist[static_cast<std::size_t>(p) * P + q];
                z += kJ * omega * air.rho * std::exp(-kJ * (k * d)) / (kTwoPi * d);
            }
            A[static_cast<std::size_t>(p) * P + q] = z;
        }
        for (int i = 0; i < N; ++i) B[static_cast<std::size_t>(p) * N + i] = G[static_cast<std::size_t>(N + p) * NP + i];
    }
    if (!linalg::solve(A, P, B, N)) return false;  // B now holds (G_pp + Z_rad)⁻¹ G_pd
    X = std::move(B);
    return true;
}

void CavityModel::Impl::modalCavity(double omega, std::vector<cplx>& Z) const {
    const int N = nDrv, NP = nPort;
    std::vector<cplx> G;
    portMatrix(omega, G);
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    std::vector<cplx> X;
    const bool ok = nPatch == 0 || patchTransfer(omega, G, X);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            cplx z = G[static_cast<std::size_t>(i) * NP + j];
            // Eliminate the opening patches: Z_rear = G_dd − G_dp (G_pp + Z_rad)⁻¹ G_pd (MODEL §5.5).
            // If the patch system were singular the openings are dropped (closed-back result).
            if (nPatch > 0 && ok)
                for (int p = 0; p < nPatch; ++p)
                    z -= G[static_cast<std::size_t>(i) * NP + (N + p)] * X[static_cast<std::size_t>(p) * N + j];
            Z[static_cast<std::size_t>(i) * N + j] = z;
        }
    }
}

void CavityModel::Impl::diffuseDrivers(double omega, std::vector<cplx>& Z) const {
    const int N = nDrv;
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    const double k = omega / air.c;
    const double f = omega / kTwoPi;
    const double rc = air.rhoC();
    const double S = geo.surfaceArea;
    // ᾱ: area-weighted random-incidence absorption; the opening counts α = 1 (MODEL §5.4, §5.5).
    const double alphaW = wallAlpha(f);
    const double alphaBar = std::clamp(alphaW + (1.0 - alphaW) * openArea / S, 1e-6, 1.0);
    // Reverberant term R_rev = 4ρc(1−ᾱ)/(ᾱ S_tot) (MODEL §5.4).
    const double rRev = 4.0 * rc * (1.0 - alphaBar) / (alphaBar * S);
    const cplx piston = radiation::baffledPistonImpedance(k, drvA, air);
    // Front-loaded drivers keep only the duct's series mass above f_switch (MODEL §4.3).
    const cplx ductMass = ductRadius > 0.0
                              ? kJ * omega * air.rho * ductLength / (kPi * ductRadius * ductRadius)
                              : cplx{};
    for (int i = 0; i < N; ++i) {
        Z[static_cast<std::size_t>(i) * N + i] = piston + rRev + (frontLoaded[i] ? ductMass : cplx{});
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            const double d = drvDist[static_cast<std::size_t>(i) * N + j];
            Z[static_cast<std::size_t>(i) * N + j] =
                d > 0.0 ? radiation::mutualPistonImpedance(k, drvA, drvA, d, air) : piston;
        }
    }
}

void CavityModel::Impl::applyDucts(double omega, std::vector<cplx>& Z) const {
    const int N = nDrv;
    if (std::none_of(frontLoaded.begin(), frontLoaded.end(), [](bool b) { return b; })) return;
    // Plane-wave duct of length t_b and radius a_cut between cone rear and cavity port (MODEL §4.3):
    // [p1; U1] = [cos kL, jZ0 sin kL; j sin kL/Z0, cos kL] [p2; U2], Z0 = ρc/(π a_cut²).
    const double kL = (omega / air.c) * ductLength;
    const double sn = std::sin(kL), cs = std::cos(kL);
    const double z0 = air.rhoC() / (kPi * ductRadius * ductRadius);
    std::vector<cplx> A(N), B(N), C(N), D(N);
    for (int i = 0; i < N; ++i) {
        if (frontLoaded[i]) {
            A[i] = cs;
            B[i] = kJ * z0 * sn;
            C[i] = kJ * (sn / z0);
            D[i] = cs;
        } else {
            A[i] = 1.0;  // rear-loaded: the cone's back is in the cavity
            B[i] = 0.0;
            C[i] = 0.0;
            D[i] = 1.0;
        }
    }
    // Z_rear = (A Z + B)(C Z + D)⁻¹ with diagonal A, B, C, D (MODEL §4.3).
    std::vector<cplx> M1(static_cast<std::size_t>(N) * N), M2(static_cast<std::size_t>(N) * N);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            const std::size_t ij = static_cast<std::size_t>(i) * N + j;
            M1[ij] = A[i] * Z[ij] + (i == j ? B[i] : cplx{});
            M2[ij] = C[i] * Z[ij] + (i == j ? D[i] : cplx{});
        }
    }
    if (!linalg::invert(M2, N)) return;  // singular two-port: leave the cavity impedance unchanged
    std::vector<cplx> out(static_cast<std::size_t>(N) * N, cplx{});
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k < N; ++k)
                out[static_cast<std::size_t>(i) * N + j] +=
                    M1[static_cast<std::size_t>(i) * N + k] * M2[static_cast<std::size_t>(k) * N + j];
    Z = std::move(out);
}

// ---------------------------------------------------------------- public API -----------------------------

void CavityModel::rearImpedance(double omega, std::vector<cplx>& Z) const {
    const Impl& s = *impl_;
    const int N = s.nDrv;
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    if (N == 0) return;
    const double w = std::max(omega, tuning::kMinOmega);
    const double t = s.blendWeight(w / kTwoPi);  // 0: modal/port model, 1: diffuse load (MODEL §5.4)
    std::vector<cplx> zModal, zDiffuse;
    if (t < 1.0) {
        s.modalCavity(w, zModal);
        s.applyDucts(w, zModal);
    }
    if (t > 0.0) s.diffuseDrivers(w, zDiffuse);
    for (std::size_t k = 0; k < Z.size(); ++k) {
        if (t <= 0.0) Z[k] = zModal[k];
        else if (t >= 1.0) Z[k] = zDiffuse[k];
        else Z[k] = (1.0 - t) * zModal[k] + t * zDiffuse[k];
    }
}

void CavityModel::openingVelocities(double omega, const std::vector<cplx>& U, std::vector<cplx>& Upatch) const {
    const Impl& s = *impl_;
    Upatch.assign(static_cast<std::size_t>(s.nPatch), cplx{});
    if (s.nPatch == 0 || s.nDrv == 0 || U.size() < static_cast<std::size_t>(s.nDrv)) return;
    const double w = std::max(omega, tuning::kMinOmega);
    const double t = s.blendWeight(w / kTwoPi);
    if (t >= 1.0) return;  // diffuse regime: openings carry no modelled outflow, the engine uses direct rear radiation
    std::vector<cplx> G, X;
    s.portMatrix(w, G);
    if (!s.patchTransfer(w, G, X)) return;
    for (int p = 0; p < s.nPatch; ++p) {
        cplx u{};
        for (int i = 0; i < s.nDrv; ++i) u += X[static_cast<std::size_t>(p) * s.nDrv + i] * U[i];
        Upatch[p] = (1.0 - t) * u;  // outward volume velocity of patch p, faded out across the blend
    }
}

} // namespace bw::cavity
