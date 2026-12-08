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
#include <stdexcept>
#include <utility>

namespace bw::waveguide {

namespace {

// Row scaling: diag(s)·X (row m multiplied by s[m]).
CMat scaleRows(const std::vector<cplx>& s, const CMat& X) {
    CMat R = X;
    for (int m = 0; m < R.rows(); ++m) R.row(m) *= s[static_cast<std::size_t>(m)];
    return R;
}

// Products of complex states with the real junction and source matrices (MODEL §4.2: the Galerkin projections of real
// Bessel modes are real). A complex product with a real factor is two real products, one per part of the state: half the
// real multiplications of the complex product, with the same sums (the imaginary part of the real factor is zero).
CMat realTimes(const RMat& A, const CMat& X) {  // A·X
    const RMat Xr = X.real(), Xi = X.imag();
    CMat Y(A.rows(), X.cols());
    Y.real().noalias() = A * Xr;
    Y.imag().noalias() = A * Xi;
    return Y;
}
CMat realTransposedTimes(const RMat& A, const CMat& X) {  // Aᵀ·X
    const RMat Xr = X.real(), Xi = X.imag();
    CMat Y(A.cols(), X.cols());
    Y.real().noalias() = A.transpose() * Xr;
    Y.imag().noalias() = A.transpose() * Xi;
    return Y;
}
CMat timesReal(const CMat& X, const RMat& B) {  // X·B
    const RMat Xr = X.real(), Xi = X.imag();
    CMat Y(X.rows(), B.cols());
    Y.real().noalias() = Xr * B;
    Y.imag().noalias() = Xi * B;
    return Y;
}
CMat timesRealTransposed(const CMat& X, const RMat& A) {  // X·Aᵀ
    const RMat Xr = X.real(), Xi = X.imag();
    CMat Y(X.rows(), A.rows());
    Y.real().noalias() = Xr * A.transpose();
    Y.imag().noalias() = Xi * A.transpose();
    return Y;
}
// out += Aᵀ·X, accumulated in place (the force sum Zf = Σ_p Src_pᵀ·P_p).
void addRealTransposedTimes(CMat& out, const RMat& A, const CMat& X) {
    const RMat Xr = X.real(), Xi = X.imag();
    out.real().noalias() += A.transpose() * Xr;
    out.imag().noalias() += A.transpose() * Xi;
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
        const std::size_t i = static_cast<std::size_t>(m);
        const double x = I.alpha[i] / R;
        if (m == 0) {
            // Plane mode: k_0 = k(1 + (1−j)ε) is complex (Kirchhoff correction), so the complex trig is needed.
            const cplx km = cplx{k, 0.0} * (cplx{1.0, 0.0} + cplx{1.0, -1.0} * eps);
            const cplx arg = km * L;
            out.C[i] = std::cos(arg);
            out.Sn[i] = std::sin(arg);
            out.Zc[i] = cplx{air.rho * omega, 0.0} / (km * S);
        } else if (k * k > x * x) {
            // Propagating: k_m real, cos(k_m L) and sin(k_m L) are real functions.
            const double km = std::sqrt(k * k - x * x);  // Im k = 0 branch
            out.C[i] = cplx{std::cos(km * L), 0.0};
            out.Sn[i] = cplx{std::sin(km * L), 0.0};
            out.Zc[i] = cplx{air.rho * omega, 0.0} / (cplx{km, 0.0} * S);
        } else {
            // Evanescent: k_m = −jq (Im k < 0 decays toward the listener), so cos(−jqL) = cosh(qL) and
            // sin(−jqL) = −j·sinh(qL) exactly.
            const double q = std::sqrt(x * x - k * k);
            out.C[i] = cplx{std::cosh(q * L), 0.0};
            out.Sn[i] = cplx{0.0, -std::sinh(q * L)};
            out.Zc[i] = cplx{air.rho * omega, 0.0} / (cplx{0.0, -q} * S);
        }
    }
}

// Back-face impedance of a uniform section from its front-face impedance (MODEL §4.2, transfer matrix):
//   G = jSZ_c⁻¹·Z_f + C,  H = C·Z_f + jZ_c·S,  Z_b = H·G⁻¹.
void backImpedance(const SectionModes& sm, const CMat& Zf, CMat& Zb) {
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
}

// Back-face flow of a uniform section from its front-face flow (MODEL §4.2): Q_b = C·Q_f − Z_b·(jSZ_c⁻¹·Q_f).
// Q_f = 0 gives Q_b = 0 exactly; the back-march uses this to skip the source recursion above the first source plane.
void backAffine(const SectionModes& sm, const CMat& Zb, const CMat& Qf, CMat& Qb) {
    const int N = static_cast<int>(sm.C.size());
    const cplx j{0.0, 1.0};
    std::vector<cplx> jSZi(static_cast<std::size_t>(N));
    for (int m = 0; m < N; ++m) {
        const std::size_t i = static_cast<std::size_t>(m);
        jSZi[i] = j * sm.Sn[i] / sm.Zc[i];
    }
    // noalias: the products write into existing storage (no temporaries); the arithmetic is unchanged.
    Qb = scaleRows(sm.C, Qf);
    Qb.noalias() -= Zb * scaleRows(jSZi, Qf);
}

// Index of the stair-case section containing a point (−1 if outside).
int findSection(const FrontPath::Impl& I, const Vec3& pLocal) {
    const double r = std::hypot(pLocal.x, pLocal.y);
    for (std::size_t i = 0; i < I.wall.sections.size(); ++i) {
        const Section& sec = I.wall.sections[i];
        // Face tolerance, relative to the section length: a point on or within 1e-6 of a section's length beyond a face
        // belongs to that section. Neighbouring sections share their faces, and the aperture face is where a capsule
        // plane is placed, but a pose is transformed to the local frame and back, so the same face can land one ulp
        // outside every section and an exact test leaves the point in none (the cone-rim close mic at 0 cm, D1). The
        // tolerance stays far above that rounding, far below any physical length, and above the 1 nm on-plane admission
        // of the engine (MODEL §8.1) for every section longer than 1 mm.
        constexpr double kFaceRelTol = 1.0e-6;
        const double tz = kFaceRelTol * (sec.z1 - sec.z0);
        if (sec.z1 > sec.z0 && pLocal.z >= sec.z0 - tz && pLocal.z <= sec.z1 + tz && r <= sec.R * (1.0 + kFaceRelTol))
            return static_cast<int>(i);
    }
    return -1;
}

}  // namespace

int sectionIndexOf(const FrontPath::Impl& I, const Vec3& pLocal) { return findSection(I, pLocal); }

void solveAtOmega(const FrontPath::Impl& I, double omega, BinSolution& out, const std::vector<unsigned char>* keep,
                  bool wantFront) {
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
    // Qf is exactly zero until a source plane has been passed on the way back: `affine` marks that first plane. Above
    // it the source recursion is exactly zero and is skipped (no arithmetic changes: products with zero are zero).
    bool affine = false;
    for (int s = S - 1; s >= 0; --s) {
        const std::size_t si = static_cast<std::size_t>(s);
        const Section& sec = I.wall.sections[si];
        sectionModes(I, k, omega, sec.R, sec.z1 - sec.z0, I.secN[si], modes[si]);
        backImpedance(modes[si], Zf, Zb[si]);
        if (affine) {
            backAffine(modes[si], Zb[si], Qf, Qb[si]);
        } else {
            Qb[si] = CMat::Zero(I.secN[si], M);
        }
        if (s == 0) break;
        // Junction at plane s: relation at the front face of section s−1 from the back face of section s (wide).
        const Junction& J = I.planes[si];
        if (J.expanding) {
            // P_narrow = M·P_wide and U_wide = Mᵀ·U_narrow + Src, with M of size N_{s−1}×N_s.
            const RMat& A = J.M;
            if (affine || J.hasSource) {
                CMat Qsrc = Qb[si];
                if (J.hasSource) Qsrc += timesReal(Zb[si], J.Src);
                Qf = realTimes(A, Qsrc);
                affine = true;
            }
            Zf = timesRealTransposed(realTimes(A, Zb[si]), A);
        } else {
            // Contracting: P_narrow = M·P_wide (narrow = section s), so P_wide = M⁻¹·P_narrow, U_narrow = M⁻ᵀ·U_wide.
            Zf = timesRealTransposed(realTimes(J.Minv, Zb[si]), J.Minv);
            if (affine) Qf = realTimes(J.Minv, Qb[si]);
        }
    }

    // Forward pass: cap flow U_0 = Src_0; pressure from the back-face relation; then the section transfer.
    CMat Ub = I.planes[0].Src.cast<cplx>();
    CMat Pb = Zb[0] * Ub + Qb[0];
    if (keep != nullptr) {
        out.Pback.resize(Ss);
        out.Ubk.resize(Ss);
    }
    for (int s = 0; s < S; ++s) {
        const std::size_t si = static_cast<std::size_t>(s);
        if (keep != nullptr && (*keep)[si] != 0) {
            out.Pback[si] = Pb;
            out.Ubk[si] = Ub;
        }
        // Fluid force on the structure: F = −Σ_p Srcᵀ_p P_p with P_p the wide-side (back-face) pressure.
        const Junction& Jsrc = I.planes[si];
        if (wantFront && Jsrc.hasSource) addRealTransposedTimes(out.Zf, Jsrc.Src, Pb);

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
            CMat Unext = realTransposedTimes(J.M, Uf);
            if (J.hasSource) Unext.real() += J.Src;  // the source is real: it enters the real part only
            Ub = std::move(Unext);
        } else {
            Ub = realTransposedTimes(J.Minv, Uf);
        }
        Pb.noalias() = Zb[si + 1] * Ub;
        Pb += Qb[si + 1];
    }
}

void solveBin(const FrontPath::Impl& I, std::size_t bin, BinSolution& out, const std::vector<unsigned char>* keep,
              bool wantFront) {
    solveAtOmega(I, I.grid.omega(bin), out, keep, wantFront);
}

// Interior field (MODEL §4.2 item 3). Inside section s at depth ζ = z − z0 the modal state follows from the
// back-face state (P_b, U_b) by the direct transfer; dp/dz = −j(ρω/S)·U holds for every mode of the section.
bool evaluateInterior(const FrontPath::Impl& I, double omega, const BinSolution& st, const Vec3& pLocal,
                      const Vec3& axisLocal, std::vector<cplx>& pressure, std::vector<cplx>& gradient,
                      const std::vector<double>* modeWeight) {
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
    // Disc average (MODEL §10): a weight per duct mode scales ψ_m in the modal sums below, so the axial terms become
    // Σ_m weight_m ψ_m(ρ_c) · (modal coefficient). The radial term keeps the unweighted dψ_m: the closed form is used only
    // for axis-normal discs (interiorDiscAnchors), where its factor (m_x x + m_y y)/r is exactly zero.
    if (modeWeight != nullptr) {
        if (modeWeight->size() < static_cast<std::size_t>(N))
            throw std::logic_error("evaluateInterior: the mode weights must cover every duct mode of the section");
        for (std::size_t m = 0; m < static_cast<std::size_t>(N); ++m) psi[m] *= (*modeWeight)[m];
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
    const int s = findSection(I, pLocal);
    if (s < 0) return false;
    // evaluateInterior reads the back-face state of the point's own section only, so only that one is stored.
    std::vector<unsigned char> keep(I.wall.sections.size(), 0);
    keep[static_cast<std::size_t>(s)] = 1;
    BinSolution st;
    solveBin(I, bin, st, &keep, false);  // the interior field needs no front load
    return evaluateInterior(I, I.grid.omega(bin), st, pLocal, axisLocal, pressure, gradient);
}

}  // namespace bw::waveguide
