// Junctions between stair-case sections and radiator source projections (MODEL §4.2, steps 2–3).
//
// Galerkin mode matching on the common (narrow) disk of two sections with orthonormal duct modes
// (1/S)∫ψ_mψ_n dS = δ_mn. Continuity of pressure on the narrow disk and of volume flow through the
// narrow disk; the annulus of the wide face is a rigid wall (frame/baffle) or, for a cone tread, a
// velocity source (MODEL §4.2: v_ax dA = v_⊥ dS).
#include "impl.hpp"

#include <cmath>
#include <stdexcept>

namespace bw::waveguide {

// Projection G(n,m) = (1/S_n) ∫_{disk R_n} ψ^{R_n}_n(r) ψ^{R_w}_m(r) dS, with ψ^R_m(r) = J0(α_m r/R)/J0(α_m).
// Substituting x = r/R_n and using Lommel's integral ∫_0^1 x J0(a x)J0(b x)dx = [aJ1(a)J0(b) − bJ0(a)J1(b)]/(a²−b²)
// with J1(α_n) = 0 gives (MODEL §4.2):
//     G(n,m) = 2β J1(β) / (J0(α_m)(β² − α_n²)),   β = α_m R_n / R_w.
// Special cases: n = 0 (α_0 = 0) gives 2J1(β)/(β J0(α_m)); m = 0, n ≥ 1 gives 0 (orthogonality on the disk);
// β = α_n (equal radii, n = m) is removable with limit J0(α_n)/J0(α_m) = 1.
double junctionProjection(double Rn, double Rw, int n, int m) {
    const double an = detail::besselJ1Zero(n);
    const double am = detail::besselJ1Zero(m);
    double j0m = 0.0, j1m = 0.0;
    detail::besselJ0J1(am, j0m, j1m);
    const double beta = am * Rn / Rw;  // argument of the wide mode on the narrow disk
    double j0b = 0.0, j1b = 0.0;
    detail::besselJ0J1(beta, j0b, j1b);
    if (n == 0) {
        // α_0 = 0: ∫_0^1 x J0(βx) dx = J1(β)/β, with the β → 0 limit 1/2.
        const double ratio = (beta < 1e-12) ? 0.5 : j1b / beta;
        return 2.0 * ratio / j0m;
    }
    const double d = beta * beta - an * an;
    if (std::abs(d) < 1e-12 * an * an) {
        // Removable singularity: 2βJ1(β)/(β²−α_n²) → J0(α_n) as β → α_n (since J1'(α_n) = J0(α_n)).
        double j0n = 0.0, j1n = 0.0;
        detail::besselJ0J1(an, j0n, j1n);
        return j0n / j0m;
    }
    return 2.0 * beta * j1b / (j0m * d);
}

namespace {

// Duct mode m of a section of radius R at radius r: ψ_m(r) = J0(α_m r/R)/J0(α_m).
double modeValue(const FrontPath::Impl& I, int m, double R, double r) {
    double j0 = 0.0, j1 = 0.0;
    detail::besselJ0J1(I.alpha[static_cast<std::size_t>(m)] * r / R, j0, j1);
    return j0 / I.J0alpha[static_cast<std::size_t>(m)];
}

}  // namespace

// Builds planes 0..S (S sections). Plane 0: back face of section 0 (cap side, source only). Plane p in 1..S−1:
// junction between sections p−1 and p. Plane S: aperture (no junction, no source). Section p has I.secN[p] modes,
// so the source and junction blocks of plane p are sized by the counts of the sections they touch (MODEL §4.2).
//
// Radiator samples: a sample at radius r lies on the tread of the first plane p whose section radius satisfies
// r ≤ R_p (annulus (R_{p−1}, R_p]); its volume rate Q_j·ψ^{(p)}_m(r) is injected into section p (the wide side of
// an expanding step). The radiator region is monotone in radius (MODEL §4.1: the recess widens toward the
// listener), so all radiator steps are expanding. Samples outside the stair (r > R_max) are dropped: they
// belong to a rigid frame, not to the stair (documented in geometry.cpp).
void buildPlanes(FrontPath::Impl& I, const std::vector<RadiatorSample>& samples) {
    const int S = static_cast<int>(I.wall.sections.size());
    const int M = I.M;
    I.planes.assign(static_cast<std::size_t>(S + 1), Junction{});
    auto R = [&](int p) { return I.wall.sections[static_cast<std::size_t>(p)].R; };
    auto N = [&](int p) { return I.secN[static_cast<std::size_t>(p)]; };

    for (int p = 0; p < S; ++p) I.planes[static_cast<std::size_t>(p)].Src = CMat::Zero(N(p), M);
    I.planes[static_cast<std::size_t>(S)].Src = CMat::Zero(0, M);

    for (int p = 1; p < S; ++p) {
        Junction& J = I.planes[static_cast<std::size_t>(p)];
        J.hasJunction = true;
        const double rb = R(p - 1), rf = R(p);
        const int nb = N(p - 1), nf = N(p);
        J.expanding = rf >= rb;
        if (std::abs(rf - rb) <= 1e-12 * rf) {
            // Equal radii: identity projection (orthonormal modes). The counts are equal by construction.
            if (nb != nf) throw std::logic_error("buildPlanes: equal radii with unequal duct-mode counts");
            J.M = CMat::Identity(nf, nf);
            continue;
        }
        if (J.expanding) {
            // Narrow back section p−1 (rows, nb modes), wide front section p (columns, nf modes). Rectangular: the
            // count sweep (frontpath.cpp) keeps nb ≤ nf.
            J.M = CMat::Zero(nb, nf);
            for (int n = 0; n < nb; ++n) {
                for (int m = 0; m < nf; ++m) J.M(n, m) = cplx{junctionProjection(rb, rf, n, m), 0.0};
            }
        } else {
            // Narrow front section p (rows), wide back section p−1 (columns). The count sweep gives equal counts.
            if (nb != nf) throw std::logic_error("buildPlanes: contracting junction with unequal duct-mode counts");
            J.M = CMat::Zero(nf, nf);
            for (int n = 0; n < nf; ++n) {
                for (int m = 0; m < nf; ++m) J.M(n, m) = cplx{junctionProjection(rf, rb, n, m), 0.0};
            }
            J.Minv = J.M.inverse();
        }
    }

    for (const RadiatorSample& s : samples) {
        if (s.r > R(S - 1)) continue;  // outside the stair: rigid frame, not a radiator tread
        int p = S - 1;
        for (int q = 0; q < S; ++q) {
            if (s.r <= R(q)) {
                p = q;
                break;
            }
        }
        Junction& J = I.planes[static_cast<std::size_t>(p)];
        if (p > 0 && !J.expanding) continue;  // contracting steps carry no radiator (see geometry.cpp)
        J.hasSource = true;
        for (int m = 0; m < N(p); ++m) {
            const double psi = modeValue(I, m, R(p), s.r);
            for (int j = 0; j < M; ++j) {
                J.Src(m, j) += cplx{s.Q[static_cast<std::size_t>(j)] * psi, 0.0};
            }
        }
    }
}

}  // namespace bw::waveguide
