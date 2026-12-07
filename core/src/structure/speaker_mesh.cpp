// Speaker meridian → FE mesh and front-surface samples (MODEL §3.1–§3.2). See speaker_mesh.hpp for the layout.
#include "speaker_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace bw::structure::detail {
namespace {

using Point = std::pair<double, double>;  // (r, z)
constexpr int kFine = 4096;               // fine polyline for arc-length parametrisation (deterministic)

double dist(const Point& a, const Point& b) { return std::hypot(b.first - a.first, b.second - a.second); }

// Cone meridian from radius rStart (τ=0) to rEnd (τ=1), z = z_cone(r) (structure.hpp, MODEL §3.1).
struct ConeCurve {
    const ConeGeometry* g;
    double rStart, rEnd;
    Point operator()(double tau) const {
        const double r = rStart + tau * (rEnd - rStart);
        return {r, coneSurfaceZ(*g, r)};
    }
};

// Surround half-roll: half-ellipse from the rim (τ=0) to the outer edge (τ=1), radial semi-axis w_s/2,
// axial semi-axis h_sur, bulging forward (MODEL §3.1; the roll is meshed as straight frustum elements).
struct RollCurve {
    double rm, a, h;
    Point operator()(double tau) const {
        const double phi = std::numbers::pi * (1.0 - tau);
        return {rm + a * std::cos(phi), h * std::sin(phi)};
    }
};

template <class Curve>
double curveLength(const Curve& p) {
    double total = 0.0;
    Point prev = p(0.0);
    for (int i = 1; i <= kFine; ++i) {
        const Point cur = p(static_cast<double>(i) / kFine);
        total += dist(prev, cur);
        prev = cur;
    }
    return total;
}

// τ_0..τ_N at equal arc-length fractions of the curve (node placement with equal element lengths).
template <class Curve>
std::vector<double> equalArcParams(const Curve& p, int N) {
    std::vector<double> cum(kFine + 1, 0.0);
    Point prev = p(0.0);
    for (int i = 1; i <= kFine; ++i) {
        const Point cur = p(static_cast<double>(i) / kFine);
        cum[static_cast<std::size_t>(i)] = cum[static_cast<std::size_t>(i - 1)] + dist(prev, cur);
        prev = cur;
    }
    const double total = cum[kFine];
    std::vector<double> tau(static_cast<std::size_t>(N) + 1, 0.0);
    int j = 0;
    for (int k = 0; k <= N; ++k) {
        const double target = total * static_cast<double>(k) / static_cast<double>(N);
        while (j < kFine - 1 && cum[static_cast<std::size_t>(j + 1)] < target) ++j;
        const std::size_t js = static_cast<std::size_t>(j);
        const double span = cum[js + 1] - cum[js];
        const double f = span > 0.0 ? (target - cum[js]) / span : 0.0;
        tau[static_cast<std::size_t>(k)] = (static_cast<double>(j) + f) / kFine;
    }
    tau.front() = 0.0;
    tau.back() = 1.0;
    return tau;
}

int countFor(double length, double h, int minN) {
    const int n = static_cast<int>(std::ceil(length / h - 1e-9));
    return std::max(minN, n);
}

fe::Material toFe(const ShellMaterial& m) {
    fe::Material f;
    f.E = m.youngsModulus;
    f.rho = m.density;
    f.t = m.thickness;
    f.nu = m.poisson;
    f.eta = m.lossFactor;
    return f;
}

} // namespace

double flexuralWavelength(const ShellMaterial& m, double omega) {
    // Thin-plate flexural dispersion: k⁴ = ρtω²/D, D = Et³/(12(1−ν²)) (MODEL §3.2 mesh rule).
    const double D = m.youngsModulus * std::pow(m.thickness, 3) / (12.0 * (1.0 - m.poisson * m.poisson));
    const double rhoT = m.density * m.thickness;
    return 2.0 * std::numbers::pi * std::pow(D / rhoT, 0.25) / std::sqrt(omega);
}

SpeakerMesh buildSpeakerMesh(const SpeakerPreset& sp, const StructureOptions& opt) {
    const ConeGeometry& g = sp.geometry;
    SpeakerMesh out;
    fe::Mesh& mesh = out.mesh;
    const double rvc = g.neckRadius, ro = g.outerRadius, hc = g.depth;
    const double rdc = g.dustCapRadius, hdc = g.dustCapHeight;
    const double ws = g.surroundWidth, hs = g.surroundHeight;
    const double rs = ro + ws;

    // Junction J: the cap base lies on the cone at r_dc (structure.hpp). The apex is hdc in front of J.
    const double zJ = coneSurfaceZ(g, rdc);
    const double zApex = zJ + hdc;
    out.junctionZ = zJ;
    out.apexZ = zApex;

    // Dust cap: sphere through the apex and the base circle. A zero-height cap degenerates to a flat disc.
    const bool flatCap = hdc <= 1e-9;
    const double Rs = flatCap ? 0.0 : (rdc * rdc + hdc * hdc) / (2.0 * hdc);
    const double thetaB = flatCap ? 0.0 : std::atan2(rdc, Rs - hdc);  // sinθ_b = r_dc/R_s, cosθ_b = (R_s−h)/R_s

    const double aS = 0.5 * ws, rm = ro + aS;
    const ConeCurve outerC{&g, rdc, ro};
    const ConeCurve innerC{&g, rdc, rvc};
    const RollCurve roll{rm, aS, hs};

    // Element counts (MODEL §3.2): h ≤ λ_b(ω*)/elementsPerBendingWavelength, with ω* = 2π·1.5·fMax.
    const double omegaStar = 2.0 * std::numbers::pi * 1.5 * opt.fMax;
    const double epw = static_cast<double>(std::max(1, opt.elementsPerBendingWavelength));
    const double Lcap = flatCap ? rdc : Rs * thetaB;
    const double Lout = curveLength(outerC);
    const double Lin = curveLength(innerC);
    const double Lsur = curveLength(roll);
    const double hCap = flexuralWavelength(sp.dustCap, omegaStar) / epw;
    const double hCone = flexuralWavelength(sp.cone, omegaStar) / epw;
    const double hSur = flexuralWavelength(sp.surround, omegaStar) / epw;

    // Order of regions in this array: 0 cap, 1 outer cone, 2 inner cone (under the cap), 3 surround.
    const double L[4] = {Lcap, Lout, Lin, Lsur};
    const double h[4] = {hCap, hCone, hCone, hSur};
    const int minN[4] = {2, 2, 2, 6};
    int N[4];
    int total = 0;
    for (int i = 0; i < 4; ++i) {
        N[i] = countFor(L[i], h[i], minN[i]);
        total += N[i];
    }
    // Total ≥ minElements: refine the region with the coarsest elements until met (deterministic).
    while (total < opt.minElements) {
        int best = 0;
        for (int i = 1; i < 4; ++i) {
            if (L[i] / N[i] > L[best] / N[best]) best = i;
        }
        ++N[best];
        ++total;
    }

    // ---- nodes ---------------------------------------------------------------------------------------
    auto addNode = [&mesh](double r, double z) {
        mesh.r.push_back(r);
        mesh.z.push_back(z);
        return static_cast<int>(mesh.r.size()) - 1;
    };
    std::vector<int> capIdx, outIdx, surIdx, inIdx;
    capIdx.push_back(addNode(0.0, zApex));  // apex
    for (int k = 1; k <= N[0]; ++k) {
        if (k == N[0]) {
            capIdx.push_back(addNode(rdc, zJ));  // J (shared with the cone)
        } else if (flatCap) {
            capIdx.push_back(addNode(rdc * k / N[0], zJ));
        } else {
            const double th = thetaB * k / N[0];
            capIdx.push_back(addNode(Rs * std::sin(th), (zApex - Rs) + Rs * std::cos(th)));
        }
    }
    outIdx.push_back(capIdx.back());  // J starts the outer cone
    {
        const std::vector<double> tau = equalArcParams(outerC, N[1]);
        for (int k = 1; k <= N[1]; ++k) {
            if (k == N[1]) {
                outIdx.push_back(addNode(ro, 0.0));  // rim: cone–surround joint
            } else {
                const Point p = outerC(tau[static_cast<std::size_t>(k)]);
                outIdx.push_back(addNode(p.first, p.second));
            }
        }
    }
    surIdx.push_back(outIdx.back());  // rim starts the roll
    {
        const std::vector<double> tau = equalArcParams(roll, N[3]);
        for (int k = 1; k <= N[3]; ++k) {
            if (k == N[3]) {
                surIdx.push_back(addNode(rs, 0.0));  // outer edge (clamped to the frame)
            } else {
                const Point p = roll(tau[static_cast<std::size_t>(k)]);
                surIdx.push_back(addNode(p.first, p.second));
            }
        }
    }
    inIdx.push_back(capIdx.back());  // J starts the inner cone under the cap
    {
        const std::vector<double> tau = equalArcParams(innerC, N[2]);
        for (int k = 1; k <= N[2]; ++k) {
            if (k == N[2]) {
                inIdx.push_back(addNode(rvc, -hc));  // neck
            } else {
                const Point p = innerC(tau[static_cast<std::size_t>(k)]);
                inIdx.push_back(addNode(p.first, p.second));
            }
        }
    }

    // ---- elements: front (cap, outer cone, surround) in outward order, then the inner cone (structure only)
    auto addElem = [&mesh](int a, int b, int region, char front) {
        mesh.a.push_back(a);
        mesh.b.push_back(b);
        mesh.region.push_back(region);
        mesh.front.push_back(front);
    };
    for (int k = 0; k < N[0]; ++k) addElem(capIdx[k], capIdx[k + 1], 0, 1);
    for (int k = 0; k < N[1]; ++k) addElem(outIdx[k], outIdx[k + 1], 1, 1);
    for (int k = 0; k < N[3]; ++k) addElem(surIdx[k], surIdx[k + 1], 2, 1);
    for (int k = 0; k < N[2]; ++k) addElem(inIdx[k], inIdx[k + 1], 1, 0);
    mesh.materials = {toFe(sp.dustCap), toFe(sp.cone), toFe(sp.surround)};
    mesh.apex = capIdx.front();
    mesh.outer = surIdx.back();
    mesh.neck = inIdx.back();

    // ---- meridian arc lengths (sums of element lengths, so sArc is consistent with the mesh) -------------
    const std::size_t nCapE = static_cast<std::size_t>(N[0]);
    const std::size_t nOutE = static_cast<std::size_t>(N[1]);
    const std::size_t nSurE = static_cast<std::size_t>(N[3]);
    const std::size_t firstOut = nCapE, firstSur = nCapE + nOutE;
    const std::size_t firstIn = firstSur + nSurE;
    for (std::size_t e = firstIn; e < mesh.a.size(); ++e) {
        out.lengthIn += elementGeometry(mesh, static_cast<int>(e)).L;
    }
    for (std::size_t e = firstOut; e < firstSur; ++e) {
        out.lengthOut += elementGeometry(mesh, static_cast<int>(e)).L;
    }
    for (std::size_t e = firstSur; e < firstIn; ++e) {
        out.lengthSur += elementGeometry(mesh, static_cast<int>(e)).L;
    }
    for (std::size_t e = 0; e < nCapE; ++e) {
        out.lengthCap += elementGeometry(mesh, static_cast<int>(e)).L;
    }
    out.lengthTotal = out.lengthIn + out.lengthOut + out.lengthSur;

    // ---- front-surface Gauss samples (MODEL §3.4: dS, normals, axial/normal displacement fields) --------
    // s runs neck → outer edge along the inner cone (up to J), outer cone and roll. The cap is carried by its
    // base J (a rigid translation of the dome with the cone), so every cap sample takes s_J = lengthIn/lengthTotal.
    const double sJ = out.lengthIn / out.lengthTotal;
    const double sigmaOf[3] = {sp.dustCap.density * sp.dustCap.thickness,
                               sp.cone.density * sp.cone.thickness,
                               sp.surround.density * sp.surround.thickness};
    // Region ids in the mesh: 0 cap, 1 cone (outer part is front; the inner part is not), 2 surround.
    double arcCum = 0.0;  // running arc length from J along the outer cone and then the roll
    for (std::size_t e = 0; e < firstIn; ++e) {
        if (!mesh.front[e]) continue;
        const int ei = static_cast<int>(e);
        const fe::ElementGeometry geo = fe::elementGeometry(mesh, ei);
        const int region = mesh.region[e];
        const double arcStart = (region == 0) ? 0.0 : out.lengthIn + arcCum;
        const std::size_t a = static_cast<std::size_t>(mesh.a[e]);
        const std::size_t b = static_cast<std::size_t>(mesh.b[e]);
        for (int q = 0; q < fe::kGaussPoints; ++q) {
            const double xi = fe::kGaussXi[q];
            FrontSample smp;
            smp.r = mesh.r[a] + (mesh.r[b] - mesh.r[a]) * xi;
            smp.z = mesh.z[a] + (mesh.z[b] - mesh.z[a]) * xi;
            smp.dS = 2.0 * std::numbers::pi * smp.r * fe::kGaussWeight[q] * geo.L;
            smp.tr = geo.c;
            smp.tz = geo.s;
            smp.nr = -geo.s;  // forward normal = left of the outward traversal
            smp.nz = geo.c;
            smp.sArc = (region == 0) ? sJ : (arcStart + xi * geo.L) / out.lengthTotal;
            smp.region = region;
            smp.element = ei;
            smp.xi = xi;
            smp.sigma = sigmaOf[region];
            out.samples.push_back(smp);
        }
        if (region != 0) arcCum += geo.L;  // outer cone, then roll: continues the arc count from J
    }
    return out;
}

} // namespace bw::structure::detail
