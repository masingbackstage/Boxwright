// Slanted box (MODEL §5.6): cross-section modes, rear-face frames and quadrature, prism mode list. See prism.hpp.
#include "prism.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "boxwright/cavity/detail.hpp"
#include "boxwright/math/types.hpp"

namespace bw::cavity::prism {

RearFrame rearFrame(const CabinetConfig& c, const DriverPlacement& d) {
    const Cabinet& cab = c.cabinet;
    const double tw = cab.wallThickness, tb = cab.baffleThickness, hinge = 0.5 * cab.height;
    // Lower half: the vertical plane, n̂ = ẑ, t̂ = ŷ, outer centre on z = 0. Upper half: the tilted plane of §5.6.1, whose
    // outer centre is at z_out(y) = −(y − H/2)·tanθ.
    double nY = 0.0, nZ = 1.0, tY = 1.0, tZ = 0.0, zOut = 0.0;
    if (d.y >= hinge) {
        const double th = cab.slantAngleDeg * kPi / 180.0;
        nY = std::sin(th);
        nZ = std::cos(th);
        tY = std::cos(th);
        tZ = -std::sin(th);
        zOut = -(d.y - hinge) * std::tan(th);
    }
    // C_in = C − t_b·n̂ (§5.6.3), then the internal frame of §5.1: x' = x − t_w, y' = y − t_w, z' = −(z + t_b). Since the
    // z' axis points into the box, the z component of t̂ changes sign.
    const double yIn = d.y - tb * nY, zIn = zOut - tb * nZ;
    RearFrame f;
    f.x = d.x - tw;
    f.y = yIn - tw;
    f.z = -(zIn + tb);
    f.ty = tY;
    f.tz = -tZ;
    return f;
}

CrossModes buildCrossModes(const CabinetConfig& c, double c0, double fTrunc, bool solve) {
    CrossModes cm;
    cm.section = slantSection(c);
    // Element edge h ≤ λ₁/10 with λ₁ = c/f₁ (MODEL §5.6.2). λ₁/5 left a κ error of 5.8e-4 near 2.8 kHz, which moved the
    // high-Q rear-impedance peaks by 3.4e-2 of max|Z11| against the rectangle at θ = 0 (§16 row 26). The mesh also carries the
    // rear-face points.
    cm.mesh = buildSectionMesh(cm.section, c0 / (10.0 * fTrunc));
    const std::size_t nNodes = cm.mesh.nodes.size();
    if (!solve) {
        cm.kappa.assign(1, 0.0);
        cm.phi.assign(1, std::vector<double>(nNodes, 1.0));
    } else {
        const double kappaMax = kTwoPi * fTrunc / c0;  // κ_max = 2πf₁/c (MODEL §5.6.2)
        const CrossSectionModes sol = solveCrossSection(cm.mesh, cm.section.area, kappaMax);
        if (sol.kappa.empty() || !(sol.kappa[0] <= 1e-6 * kappaMax))
            throw std::runtime_error("cavity: the cross-section has no constant mode (MODEL §5.6.2)");
        cm.kappa = sol.kappa;
        cm.phi = sol.phi;
        // The constant mode is exactly Φ_0 = 1 with κ_0 = 0 (MODEL §5.6.2): its computed value differs only by round-off, and
        // this keeps the zero mode of the prism identical to the zero mode of the rectangle.
        cm.kappa[0] = 0.0;
        cm.phi[0].assign(nNodes, 1.0);
    }
    cm.boundary.resize(cm.kappa.size());
    for (std::size_t m = 0; m < cm.kappa.size(); ++m) cm.boundary[m] = boundarySquaredIntegral(cm.mesh, cm.phi[m]);
    return cm;
}

std::vector<ModeIndex> enumeratePrismModes(const CrossModes& cm, double Lx, double c0, double fMax) {
    std::vector<ModeIndex> out;
    for (std::size_t m = 0; m < cm.kappa.size(); ++m) {
        for (int nx = 0;; ++nx) {
            // f = (c/2π)·√(κ_m² + (n_xπ/L_x)²) increases with n_x, so the scan stops at the first mode at or above f_max.
            const double kx = nx * kPi / Lx;
            const double f = c0 / kTwoPi * std::sqrt(cm.kappa[m] * cm.kappa[m] + kx * kx);
            const bool zero = nx == 0 && m == 0;
            if (!zero && !(f < fMax)) break;
            out.push_back(ModeIndex{nx, 0, 0, f, static_cast<int>(m)});
        }
    }
    std::sort(out.begin(), out.end(), [](const ModeIndex& p, const ModeIndex& q) {
        if (p.frequency != q.frequency) return p.frequency < q.frequency;
        if (p.nx != q.nx) return p.nx < q.nx;
        return p.crossMode < q.crossMode;
    });
    return out;
}

DiskSamples sampleRearDisk(const CrossModes& cm, const RearFrame& f, double a, int nr, int nt) {
    DiskSamples ds;
    std::vector<double> s, w;
    detail::gaussLegendre(nr, s, w);
    const double perPoint = kTwoPi / nt / (kPi * a * a);  // azimuth step times 1/(πa²), the disk mean of §5.2
    for (int q = 0; q < nr; ++q) {
        // r ∈ [0, a] from [−1, 1]; the polar Jacobian contributes r.
        const double r = 0.5 * a * (s[q] + 1.0);
        const double wr = 0.5 * a * w[q] * r;
        for (int t = 0; t < nt; ++t) {
            // P(r, φ) = C_in + r cosφ x̂ + r sinφ t̂ (MODEL §5.6.3): x̂ is the x' axis, t̂ lies in the (y', z') plane.
            const double th = kTwoPi * t / nt;
            const double sn = std::sin(th);
            SectionPoint p;
            if (!locateInSection(cm.mesh, f.y + r * sn * f.ty, f.z + r * sn * f.tz, p))
                throw std::invalid_argument("cavity: a rear-disk point lies outside the cross-section (MODEL §5.6.7(v))");
            ds.x.push_back(f.x + r * std::cos(th));
            ds.w.push_back(wr * perPoint);
            ds.at.push_back(p);
        }
    }
    return ds;
}

std::vector<double> sampleNodal(const CrossModes& cm, const std::vector<double>& nodal, const DiskSamples& ds) {
    std::vector<double> v(ds.at.size());
    for (std::size_t q = 0; q < ds.at.size(); ++q) v[q] = sectionValue(cm.mesh, nodal, ds.at[q]);
    return v;
}

double diskMeanMode(const DiskSamples& ds, const std::vector<double>& values, int nx, double Lx) {
    const double kx = nx * kPi / Lx;
    double acc = 0.0;
    for (std::size_t q = 0; q < ds.w.size(); ++q) acc += ds.w[q] * std::cos(kx * ds.x[q]) * values[q];
    return acc;
}

} // namespace bw::cavity::prism
