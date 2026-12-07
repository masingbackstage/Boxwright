// Exact multimodal solve at one angular frequency (MODEL §4.2).
//
// Affine impedance relations P = Z·U + Q at the front face of each section, marched backward from the aperture
// (Zorumski termination), then the flows are marched forward from the flattened cap, whose flow is the radiator
// source Src_0. Each section s carries its own duct-mode count N_s (frequency-independent, frontpath.cpp). Junction
// relations at plane p (junction.cpp; M = projection of the wide modes on the narrow disk, narrow = P side):
//   expanding  (back narrow):   P_narrow = M·P_wide,  U_wide = Mᵀ·U_narrow + Src_wide   (M is N_{p−1}×N_p)
//   contracting (front narrow): P_narrow = M·P_wide,  U_wide = Mᵀ·U_narrow              (M is square, N equal)
// The forward pass never needs M⁻¹ for the expanding steps: each plane's pressure comes from the back-face relation.
#include "impl.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace bw::waveguide {

namespace {

// Row scaling: diag(s)·X (row m multiplied by s[m]).
CMat scaleRows(const std::vector<cplx>& s, const CMat& X) {
    CMat R = X;
    for (int m = 0; m < R.rows(); ++m) R.row(m) *= s[static_cast<std::size_t>(m)];
    return R;
}

// Per-section modal quantities at the frequency (MODEL §4.2): k_m, Z_c,m = ρω/(k_m S), and the trig terms of the
// uniform section of length L. Only the plane mode carries the Kirchhoff visco-thermal correction (see report).
struct SectionModes {
    std::vector<cplx> C, Sn, Zc;  // cos(k_m L), sin(k_m L), Z_c,m
};

void sectionModes(const FrontPath::Impl& I, double k, double omega, double R, double L, int N, SectionModes& out) {
    const Air& air = I.air;
    const double S = kPi * R * R;
    // Visco-thermal wall loss, plane mode (MODEL §4.2 Kirchhoff wide-duct correction):
    // δ_v = sqrt(2μ/(ρω)); k_0 = k(1 + (1−j)·δ_v(1+(γ−1)/√Pr)/(2R)).
    const double deltaV = std::sqrt(2.0 * air.mu / (air.rho * omega));
    const double eps = deltaV * (1.0 + (air.gamma - 1.0) / std::sqrt(air.prandtl)) / (2.0 * R);
    out.C.assign(static_cast<std::size_t>(N), cplx{});
    out.Sn.assign(static_cast<std::size_t>(N), cplx{});
    out.Zc.assign(static_cast<std::size_t>(N), cplx{});
    for (int m = 0; m < N; ++m) {
        const double x = I.alpha[static_cast<std::size_t>(m)] / R;
        cplx km;
        if (k * k > x * x) {
            km = cplx{std::sqrt(k * k - x * x), 0.0};   // propagating (Im k = 0 branch)
        } else {
            km = cplx{0.0, -std::sqrt(x * x - k * k)};  // evanescent: Im k < 0 decays toward the listener
        }
        if (m == 0) km *= cplx{1.0, 0.0} + cplx{1.0, -1.0} * eps;  // k_0 ← k_0(1 + (1−j)ε)
        const cplx arg = km * L;
        out.C[static_cast<std::size_t>(m)] = std::cos(arg);
        out.Sn[static_cast<std::size_t>(m)] = std::sin(arg);
        out.Zc[static_cast<std::size_t>(m)] = cplx{air.rho * omega, 0.0} / (km * S);
    }
}

// Back-face relation of a uniform section from its front-face relation (MODEL §4.2, transfer matrix):
//   G = jSZ_c⁻¹·Z_f + C,  H = C·Z_f + jZ_c·S,  Z_b = H·G⁻¹,  Q_b = C·Q_f − Z_b·(jSZ_c⁻¹·Q_f).
void backRelation(const SectionModes& sm, const CMat& Zf, const CMat& Qf, CMat& Zb, CMat& Qb) {
    const int N = static_cast<int>(sm.C.size());
    const cplx j{0.0, 1.0};
    std::vector<cplx> jSZi(static_cast<std::size_t>(N)), jZS(static_cast<std::size_t>(N));
    const std::vector<cplx>& C = sm.C;
    for (int m = 0; m < N; ++m) {
        const std::size_t i = static_cast<std::size_t>(m);
        jSZi[i] = j * sm.Sn[i] / sm.Zc[i];
        jZS[i] = j * sm.Zc[i] * sm.Sn[i];
    }
    CMat G = scaleRows(jSZi, Zf);
    CMat H = scaleRows(C, Zf);
    for (int m = 0; m < N; ++m) {
        G(m, m) += C[static_cast<std::size_t>(m)];
        H(m, m) += jZS[static_cast<std::size_t>(m)];
    }
    // Zb = H·G⁻¹ via the transposed system Gᵀ·Zbᵀ = Hᵀ (partial-pivot LU, deterministic).
    Zb = G.transpose().partialPivLu().solve(H.transpose()).transpose();
    // noalias: the products write into existing storage (no temporaries); the arithmetic is unchanged.
    Qb = scaleRows(C, Qf);
    Qb.noalias() -= Zb * scaleRows(jSZi, Qf);
}

// Index of the stair-case section containing a point (−1 if outside).
int findSection(const FrontPath::Impl& I, const Vec3& pLocal) {
    const double r = std::hypot(pLocal.x, pLocal.y);
    for (std::size_t i = 0; i < I.wall.sections.size(); ++i) {
        const Section& sec = I.wall.sections[i];
        if (sec.z1 > sec.z0 && pLocal.z >= sec.z0 && pLocal.z <= sec.z1 && r <= sec.R) return static_cast<int>(i);
    }
    return -1;
}

}  // namespace

void solveAtOmega(const FrontPath::Impl& I, double omega, BinSolution& out, bool wantState) {
    const int S = static_cast<int>(I.wall.sections.size());
    const std::size_t Ss = static_cast<std::size_t>(S);
    const int M = I.M;
    const int Nap = I.secN.back();  // aperture count: the front section's count (MODEL §4.2)
    const double k = omega / I.air.c;
    out.N = Nap;
    out.Zf = CMat::Zero(M, M);
    out.T = CMat::Zero(Nap, M);
    out.Pback.clear();
    out.Ubk.clear();
    if (!(k > 0.0)) return;  // DC is handled by the caller (MODEL §4.2: Zf(0)=0, T(0) the limit)

    // Termination: Zorumski modal radiation impedance of the aperture, Z_ap = (ρc/S_ap)·Ẑ(k·a) (MODEL §4.2).
    const double a = I.wall.apertureR;
    const double Sap = kPi * a * a;
    std::vector<cplx> zr;
    zorumskiImpedance(k * a, Nap, zr);
    CMat Zap(Nap, Nap);
    for (int p = 0; p < Nap; ++p) {
        for (int q = 0; q < Nap; ++q) {
            Zap(p, q) = cplx{I.air.rhoC() / Sap, 0.0} * zr[static_cast<std::size_t>(p) * Nap + q];
        }
    }

    // Back-march: back-face relations (Zb_s, Qb_s) of every section, from the aperture toward the cap. The front-face
    // relation of section s is supplied by the junction at plane s+1 (or by the aperture for the last section).
    std::vector<SectionModes> modes(Ss);
    std::vector<CMat> Zb(Ss), Qb(Ss);
    CMat Zf = Zap;
    CMat Qf = CMat::Zero(Nap, M);
    for (int s = S - 1; s >= 0; --s) {
        const std::size_t si = static_cast<std::size_t>(s);
        const Section& sec = I.wall.sections[si];
        sectionModes(I, k, omega, sec.R, sec.z1 - sec.z0, I.secN[si], modes[si]);
        backRelation(modes[si], Zf, Qf, Zb[si], Qb[si]);
        if (s == 0) break;
        // Junction at plane s: relation at the front face of section s−1 from the back face of section s (wide).
        const Junction& J = I.planes[si];
        if (J.expanding) {
            // P_narrow = M·P_wide and U_wide = Mᵀ·U_narrow + Src, with M of size N_{s−1}×N_s.
            const CMat& A = J.M;
            CMat Qsrc = Qb[si];
            if (J.hasSource) Qsrc += Zb[si] * J.Src;
            Zf.noalias() = A * Zb[si] * A.transpose();
            Qf.noalias() = A * Qsrc;
        } else {
            // Contracting: P_narrow = M·P_wide (narrow = section s), so P_wide = M⁻¹·P_narrow, U_narrow = M⁻ᵀ·U_wide.
            Zf.noalias() = J.Minv * Zb[si] * J.Minv.transpose();
            Qf.noalias() = J.Minv * Qb[si];
        }
    }

    // Forward pass: cap flow U_0 = Src_0; pressure from the back-face relation; then the section transfer.
    CMat Ub = I.planes[0].Src;
    CMat Pb = Zb[0] * Ub + Qb[0];
    if (wantState) {
        out.Pback.resize(Ss);
        out.Ubk.resize(Ss);
    }
    for (int s = 0; s < S; ++s) {
        const std::size_t si = static_cast<std::size_t>(s);
        if (wantState) {
            out.Pback[si] = Pb;
            out.Ubk[si] = Ub;
        }
        // Fluid force on the structure: F = −Σ_p Srcᵀ_p P_p with P_p the wide-side (back-face) pressure.
        const Junction& Jsrc = I.planes[si];
        if (Jsrc.hasSource) out.Zf.noalias() += Jsrc.Src.transpose() * Pb;

        // Uniform-section transfer from the back face to the front face (direct form, no inverse).
        const SectionModes& sm = modes[si];
        const std::size_t Ns = sm.C.size();
        std::vector<cplx> jSZi(Ns);
        for (std::size_t m = 0; m < Ns; ++m) jSZi[m] = cplx{0.0, 1.0} * sm.Sn[m] / sm.Zc[m];
        const CMat Uf = scaleRows(sm.C, Ub) - scaleRows(jSZi, Pb);
        if (s + 1 == S) {
            // Aperture plane: U_S is the total flow; velocity amplitudes V = U/S_ap (aperture transfer T).
            for (int p = 0; p < Nap; ++p) {
                for (int q = 0; q < M; ++q) out.T(p, q) = Uf(p, q) / Sap;
            }
            break;
        }
        // Junction at plane s+1: flow into the wide side, then the back-face pressure from its relation.
        const Junction& J = I.planes[si + 1];
        if (J.expanding) {
            CMat Unext = J.M.transpose() * Uf;
            if (J.hasSource) Unext += J.Src;
            Ub = std::move(Unext);
        } else {
            Ub.noalias() = J.Minv.transpose() * Uf;
        }
        Pb.noalias() = Zb[si + 1] * Ub;
        Pb += Qb[si + 1];
    }
}

void solveBin(const FrontPath::Impl& I, std::size_t bin, BinSolution& out, bool wantState) {
    solveAtOmega(I, I.grid.omega(bin), out, wantState);
}

// Interior field (MODEL §4.2 item 3). Inside section s at depth ζ = z − z0 the modal state follows from the
// back-face state (P_b, U_b) by the direct transfer; dp/dz = −j(ρω/S)·U holds for every mode of the section.
bool evaluateInterior(const FrontPath::Impl& I, double omega, const BinSolution& st, const Vec3& pLocal,
                      const Vec3& axisLocal, std::vector<cplx>& pressure, std::vector<cplx>& gradient) {
    const std::size_t M = static_cast<std::size_t>(I.M);
    pressure.assign(M, cplx{});
    gradient.assign(M, cplx{});
    const int s = findSection(I, pLocal);
    if (s < 0 || st.Pback.empty()) return false;
    const std::size_t si = static_cast<std::size_t>(s);
    const double r = std::hypot(pLocal.x, pLocal.y);
    const int N = I.secN[si];
    const double k = omega / I.air.c;
    const Section& sec = I.wall.sections[si];
    SectionModes sm;
    sectionModes(I, k, omega, sec.R, std::clamp(pLocal.z - sec.z0, 0.0, sec.z1 - sec.z0), N, sm);

    // Modal pressure and flow at depth ζ, and dp/dz = −j(ρω/S)·U (per section area S).
    const CMat& P0 = st.Pback[si];
    const CMat& U0 = st.Ubk[si];
    std::vector<cplx> jZS(static_cast<std::size_t>(N)), jSZi(static_cast<std::size_t>(N));
    for (std::size_t m = 0; m < static_cast<std::size_t>(N); ++m) {
        jZS[m] = cplx{0.0, 1.0} * sm.Zc[m] * sm.Sn[m];
        jSZi[m] = cplx{0.0, 1.0} * sm.Sn[m] / sm.Zc[m];
    }
    const CMat Pz = scaleRows(sm.C, P0) - scaleRows(jZS, U0);
    const CMat Uz = scaleRows(sm.C, U0) - scaleRows(jSZi, P0);
    const double S = kPi * sec.R * sec.R;
    const CMat dPz = cplx{0.0, -1.0} * (I.air.rho * omega / S) * Uz;

    // Radial mode shapes and their derivatives: ψ_m = J0(α_m r/R)/J0(α_m), ψ'_m = −(α_m/R)J1(α_m r/R)/J0(α_m).
    std::vector<double> psi(static_cast<std::size_t>(N)), dpsi(static_cast<std::size_t>(N));
    for (int m = 0; m < N; ++m) {
        const std::size_t i = static_cast<std::size_t>(m);
        const double al = I.alpha[i];
        double j0 = 0.0, j1 = 0.0;
        detail::besselJ0J1(al * r / sec.R, j0, j1);
        psi[i] = j0 / I.J0alpha[i];
        dpsi[i] = -(al / sec.R) * j1 / I.J0alpha[i];
    }

    // m̂·∇p for an axisymmetric field: (m_x x + m_y y)/r · ∂p/∂r + m_z · ∂p/∂z; g = (1/(jk)) m̂·∇p.
    const double an = std::sqrt(axisLocal.x * axisLocal.x + axisLocal.y * axisLocal.y + axisLocal.z * axisLocal.z);
    const double mx = an > 0 ? axisLocal.x / an : 0.0, my = an > 0 ? axisLocal.y / an : 0.0;
    const double mz = an > 0 ? axisLocal.z / an : 1.0;
    for (std::size_t j = 0; j < M; ++j) {
        cplx p{}, dpdr{}, dpdz{};
        for (int m = 0; m < N; ++m) {
            const std::size_t i = static_cast<std::size_t>(m);
            p += Pz(m, static_cast<Eigen::Index>(j)) * psi[i];
            dpdr += Pz(m, static_cast<Eigen::Index>(j)) * dpsi[i];
            dpdz += dPz(m, static_cast<Eigen::Index>(j)) * psi[i];
        }
        const double radial = r > 0.0 ? (mx * pLocal.x + my * pLocal.y) / r : 0.0;
        pressure[j] = p;
        gradient[j] = (radial * dpdr + mz * dpdz) / (cplx{0.0, 1.0} * k);
    }
    return true;
}

bool solveInterior(const FrontPath::Impl& I, std::size_t bin, const Vec3& pLocal, const Vec3& axisLocal,
                   std::vector<cplx>& pressure, std::vector<cplx>& gradient) {
    const std::size_t M = static_cast<std::size_t>(I.M);
    pressure.assign(M, cplx{});
    gradient.assign(M, cplx{});
    if (bin == 0) return false;  // no field at DC (k = 0)
    if (findSection(I, pLocal) < 0) return false;
    BinSolution st;
    solveBin(I, bin, st, true);
    return evaluateInterior(I, I.grid.omega(bin), st, pLocal, axisLocal, pressure, gradient);
}

}  // namespace bw::waveguide
