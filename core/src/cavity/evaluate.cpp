// Per-frequency evaluation of the cavity (MODEL §5.2–§5.5, §4.3): modal/port Green's function, truncation
// residual, causal continuum above f_switch/√2 (closed boxes), opening patches, duct two-ports, and the
// log-linear blend (openings only).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "boxwright/cavity/cavity.hpp"
#include "boxwright/math/linalg.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "impl.hpp"

namespace bw::cavity {

namespace {

// Complex products, quotients and elementary functions in real arithmetic. std::complex operator* and operator/ call
// library routines (__muldc3, __divdc3) that test for NaN and infinity, and std::atan(complex) costs about four times
// the real form below. The modal sums and the continuum evaluate these per bin and per panel, where they dominate the
// cost. Results agree with the std:: versions up to rounding.
cplx mulR(cplx a, cplx b) {
    return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

// a / b = a·conj(b)/|b|².
cplx divR(cplx a, cplx b) {
    const double d = b.real() * b.real() + b.imag() * b.imag();
    return {(a.real() * b.real() + a.imag() * b.imag()) / d, (a.imag() * b.real() - a.real() * b.imag()) / d};
}

// Principal logarithm of x + jy = ½ ln(x²+y²) + j·arg. Same branch as std::log.
cplx logPrincipal(double x, double y) { return {0.5 * std::log(x * x + y * y), std::atan2(y, x)}; }

// Principal arctangent of x + jy in real form: Re = ½ atan2(2x, 1 − x² − y²), Im = ¼ ln[(x² + (1+y)²)/(x² + (1−y)²)].
// Same branch as std::atan. The continuum calls it with x > 0 (argument e/β with Re β > 0), where it is continuous
// along the ray of the integration (MODEL §5.4).
cplx atanPrincipal(double x, double y) {
    return {0.5 * std::atan2(2.0 * x, 1.0 - x * x - y * y),
            0.25 * std::log((x * x + (1.0 + y) * (1.0 + y)) / (x * x + (1.0 - y) * (1.0 - y)))};
}

// Principal square root (Re ≥ 0), written to avoid cancellation when x < 0. Used for β = √(s² + 2δs) (MODEL §5.4).
cplx sqrtPrincipal(double x, double y) {
    const double r = std::sqrt(x * x + y * y);
    if (x >= 0.0) {
        const double t = std::sqrt(0.5 * (r + x));
        return {t, t > 0.0 ? 0.5 * y / t : 0.0};
    }
    const double t = std::sqrt(0.5 * (r - x));  // > 0: r > |x| unless y = 0, and then r = |x|
    return {0.5 * std::fabs(y) / t, y < 0.0 ? -t : t};
}

}  // namespace

void CavityModel::Impl::portMatrix(double omega, std::vector<cplx>& G) const {
    const int NP = nPort;
    const std::size_t M1 = static_cast<std::size_t>(nModes1);
    const std::size_t npairs = static_cast<std::size_t>(NP) * (NP + 1) / 2;
    G.assign(static_cast<std::size_t>(NP) * NP, cplx{});

    // n = 0 term: lumped compliance on V_eff, (ρc²/V_eff)/(jω + 2δ_0). Fill enters only here (MODEL §5.3): the complex
    // V_eff = V_net[1 + φ(γ−1)F(ω)] with F = 1/(1 + jω/ω_r) and ω_r = 2π·150 Hz.
    const double omegaR = kTwoPi * tuning::kFillRelaxationHz;
    const double xf = omega / omegaR;
    const double fDen = 1.0 + xf * xf;
    const cplx F{1.0 / fDen, -xf / fDen};  // 1/(1 + jx) = (1 − jx)/(1 + x²)
    const double cFill = fillPhi * (air.gamma - 1.0);
    const cplx veff{geo.Vnet * (1.0 + cFill * F.real()), geo.Vnet * cFill * F.imag()};
    const double delta0 = modeInfo[0].decay;
    const cplx g0 = divR(divR(cplx{air.rhoC2(), 0.0}, veff), cplx{2.0 * delta0, omega});

    // Modal sum n ≥ 1 on the net-of-fill modal volume V_box (MODEL §5.3: modal terms use V_box). Mode weights are
    // w_n = jω/(ω_n² − ω² + 2jδ_nω) (MODEL §5.2, e^{jωt}) times the closed-box weight 1 − r(f_n) (MODEL §5.4).
    // Modes are taken eight at a time: the weights of a block come from one loop over contiguous per-mode arrays, which
    // the compiler vectorises (the divisions dominate), and the pair products are mode-major, so the block updates all
    // pairs. The summation order is fixed, so results are reproducible; they differ from a one-mode-at-a-time sum only
    // by rounding.
    const double w2 = omega * omega;
    auto weight = [&](std::size_t m, double& wr, double& wi) {
        const double a = modeWn2[m] - w2;          // ω_n² − ω²
        const double b = modeTwoDelta[m] * omega;  // 2δ_n·ω
        const double inv = modeWt[m] / (a * a + b * b);
        wr = omega * b * inv;  // Re w_n
        wi = omega * a * inv;  // Im w_n
    };
    std::vector<double> acc(2 * npairs, 0.0);  // real parts, then imaginary parts, per pair
    double* accRe = acc.data();
    double* accIm = acc.data() + npairs;
    std::size_t m = 0;
    for (; m + 8 <= M1; m += 8) {
        double wr[8], wi[8];
        for (std::size_t j = 0; j < 8; ++j) weight(m + j, wr[j], wi[j]);
        const double* r[8];  // pair rows of modes m … m+7
        for (std::size_t j = 0; j < 8; ++j) r[j] = pairData.data() + (m + j) * npairs;
        for (std::size_t t = 0; t < npairs; ++t) {
            accRe[t] += ((r[0][t] * wr[0] + r[1][t] * wr[1]) + (r[2][t] * wr[2] + r[3][t] * wr[3])) +
                        ((r[4][t] * wr[4] + r[5][t] * wr[5]) + (r[6][t] * wr[6] + r[7][t] * wr[7]));
            accIm[t] += ((r[0][t] * wi[0] + r[1][t] * wi[1]) + (r[2][t] * wi[2] + r[3][t] * wi[3])) +
                        ((r[4][t] * wi[4] + r[5][t] * wi[5]) + (r[6][t] * wi[6] + r[7][t] * wi[7]));
        }
    }
    for (; m < M1; ++m) {  // fewer than four modes left
        double wr = 0.0, wi = 0.0;
        weight(m, wr, wi);
        const double* p = pairData.data() + m * npairs;
        for (std::size_t t = 0; t < npairs; ++t) {
            accRe[t] += p[t] * wr;
            accIm[t] += p[t] * wi;
        }
    }

    const double kV = air.rhoC2() / geo.Vbox;
    for (int a = 0; a < NP; ++a) {
        for (int b = a; b < NP; ++b) {
            const std::size_t t = tri(a, b);
            const cplx g = g0 + kV * cplx{accRe[t], accIm[t]};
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
    if (nPatch == 0) {
        // Closed box: the port matrix is the driver matrix (NP = N), so it is written straight into Z.
        portMatrix(omega, Z);
        return;
    }
    std::vector<cplx> G;
    portMatrix(omega, G);
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    std::vector<cplx> X;
    const bool ok = patchTransfer(omega, G, X);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            cplx z = G[static_cast<std::size_t>(i) * NP + j];
            // Eliminate the opening patches: Z_rear = G_dd − G_dp (G_pp + Z_rad)⁻¹ G_pd (MODEL §5.5).
            // If the patch system were singular the openings are dropped (closed-back result).
            if (ok)
                for (int p = 0; p < nPatch; ++p)
                    z -= mulR(G[static_cast<std::size_t>(i) * NP + (N + p)], X[static_cast<std::size_t>(p) * N + j]);
            Z[static_cast<std::size_t>(i) * N + j] = z;
        }
    }
}

void CavityModel::Impl::diffuseDrivers(double omega, std::vector<cplx>& Z) const {
    const int N = nDrv;
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    const double k = omega / air.c;
    // Z^diff_ii = Z^pist_half(ka) and Z^diff_i≠j = mutual baffled-piston impedance (MODEL §5.4). There is no
    // reverberant term: the frequency-averaged power a source feeds into a reverberant box equals its half-space
    // power, so absorption (ᾱ) does not enter the resistance at all.
    const cplx piston = radiation::baffledPistonImpedance(k, drvA, air);
    // Front-loaded drivers keep only the duct's series mass above f_switch (MODEL §4.3).
    const cplx ductMass = ductRadius > 0.0
                              ? kJ * omega * air.rho * ductLength / (kPi * ductRadius * ductRadius)
                              : cplx{};
    for (int i = 0; i < N; ++i) {
        Z[static_cast<std::size_t>(i) * N + i] = piston + (frontLoaded[i] ? ductMass : cplx{});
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

void CavityModel::Impl::diffuseResistances(double f, std::vector<double>& rho) const {
    const int N = nDrv;
    rho.assign(static_cast<std::size_t>(N) * (N + 1) / 2, 0.0);
    const double k = kTwoPi * f / air.c;
    const cplx piston = radiation::baffledPistonImpedance(k, drvA, air);
    for (int a = 0; a < N; ++a) {
        for (int b = a; b < N; ++b) {
            const double d = drvDist[static_cast<std::size_t>(a) * N + b];
            const cplx z = a == b ? piston
                                  : (d > 0.0 ? radiation::mutualPistonImpedance(k, drvA, drvA, d, air) : piston);
            rho[tri(a, b)] = (2.0 / kPi) * z.real();  // ρ_ij = (2/π) Re Z^diff_ij (MODEL §5.4)
        }
    }
}

void CavityModel::Impl::addContinuum(double omega, std::vector<cplx>& Z) const {
    const int N = nDrv;
    const std::size_t P = contDecay.size();
    const double omega2 = omega * omega;
    // The continuum exists only for closed boxes (nPort = N), so the pair index tri(a, b) is the running index of the
    // loops below: a outer, b ≥ a inner.
    // Constant ρ above Ω_max (MODEL §5.4): exact-mass tail s·ρ(Ω_max)/Ω_max on the upper triangle, s = jω.
    std::size_t t = 0;
    for (int a = 0; a < N; ++a)
        for (int b = a; b < N; ++b, ++t) Z[static_cast<std::size_t>(a) * N + b] += cplx{0.0, omega * contTail[t]};
    if (P > 0) {
        // Panel k contributes p·I0 + q·I1 with I0 = ∫ s/(x²+β²) dx and I1 = ∫ x·s/(x²+β²) dx over [e_k, e_{k+1}],
        // β² = s² + 2δ_k s, principal root (Re β > 0). Closed forms: I0 = (s/β)[atan(e/β)] and I1 = (s/2)[ln(e²+β²)],
        // continuous along ω' for δ > 0 (MODEL §5.4). s² + 2δs = −ω² + 2jδω is formed directly. Lower-edge terms are
        // reused while δ is unchanged.
        cplx binv{}, aLo{}, lLo{};
        for (std::size_t k = 0; k < P; ++k) {
            const double dk = contDecay[k];
            const double eLo = contEdge[k], eHi = contEdge[k + 1];
            if (k == 0 || dk != contDecay[k - 1]) {
                const cplx beta = sqrtPrincipal(-omega2, 2.0 * dk * omega);
                const double nb = beta.real() * beta.real() + beta.imag() * beta.imag();
                binv = {beta.real() / nb, -beta.imag() / nb};  // 1/β = conj(β)/|β|²
                aLo = atanPrincipal(eLo * binv.real(), eLo * binv.imag());
                lLo = logPrincipal(eLo * eLo - omega2, 2.0 * dk * omega);
            }
            const cplx aHi = atanPrincipal(eHi * binv.real(), eHi * binv.imag());
            const cplx lHi = logPrincipal(eHi * eHi - omega2, 2.0 * dk * omega);
            // s/β = jω/β and s/2 = jω/2 (multiplication by s = jω is (x + jy)·jω = −ωy + jωx).
            const cplx sOverBeta{-omega * binv.imag(), omega * binv.real()};
            const cplx dA = aHi - aLo, dL = lHi - lLo;
            const cplx I0 = mulR(sOverBeta, dA);
            const cplx I1{-0.5 * omega * dL.imag(), 0.5 * omega * dL.real()};
            std::size_t tp = 0;
            for (int a = 0; a < N; ++a)
                for (int b = a; b < N; ++b, ++tp)
                    Z[static_cast<std::size_t>(a) * N + b] += contP[tp * P + k] * I0 + contQ[tp * P + k] * I1;
            aLo = aHi;
            lLo = lHi;
        }
    }
    // Symmetric by construction: the modal part is symmetric and the continuum was added to the upper triangle.
    for (int a = 0; a < N; ++a)
        for (int b = a + 1; b < N; ++b) Z[static_cast<std::size_t>(b) * N + a] = Z[static_cast<std::size_t>(a) * N + b];
}

// ---------------------------------------------------------------- public API -----------------------------

void CavityModel::rearImpedance(double omega, std::vector<cplx>& Z) const {
    const Impl& s = *impl_;
    const int N = s.nDrv;
    Z.assign(static_cast<std::size_t>(N) * N, cplx{});
    if (N == 0) return;
    const double w = std::max(omega, tuning::kMinOmega);
    if (s.nPatch == 0) {
        // Closed box (MODEL §5.2, §5.4): modal sum with weights (1 − r), residual mass, and the causal continuum
        // above f_switch/√2. There is no blend for closed boxes; the duct two-port acts on the total (§4.3).
        s.modalCavity(w, Z);
        if (s.closedCont) s.addContinuum(w, Z);
        s.applyDucts(w, Z);
        return;
    }
    const double t = s.blendWeight(w / kTwoPi);  // openings only: 0 = port model, 1 = diffuse load (MODEL §5.5)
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
        for (int i = 0; i < s.nDrv; ++i) u += mulR(X[static_cast<std::size_t>(p) * s.nDrv + i], U[i]);
        Upatch[p] = (1.0 - t) * u;  // outward volume velocity of patch p, faded out across the blend
    }
}

} // namespace bw::cavity
