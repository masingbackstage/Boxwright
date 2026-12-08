// Modal model of the radiator (MODEL.md §3.2 ShellFE, §3.3 ModalTable, rigid-only). Output conventions are
// documented in structure.hpp; the FE set-up (static split, voice-coil mass) is in radiator.cpp.
#include "boxwright/structure/structure.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

#include "radiator.hpp"
#include "shell_fe.hpp"
#include "speaker_mesh.hpp"

namespace bw::structure {
namespace {

constexpr double kTwoPi = 2.0 * std::numbers::pi;

// One mode evaluated on the front samples, per unit modal coordinate (structure.hpp scaling).
struct ModeFields {
    double omega = 0.0;
    double eta = 0.0;
    double modalMass = 1.0;
    double neckDisp = 0.0;
    std::vector<double> axial;   // D_z per sample, m
    std::vector<double> radial;  // D_r per sample, m
};

std::string percentText(double relative) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.2f %%", 100.0 * relative);
    return buf;
}

// Forward normal displacement D·n (MODEL §3.4 normalDisp).
double normalOf(const detail::FrontSample& s, double axial, double radial) {
    return radial * s.nr + axial * s.nz;
}

// Modal volume displacement q = Σ normalDisp·dS over the front surface (m³ per unit coordinate, MODEL §3.4).
double volumeOf(const std::vector<detail::FrontSample>& smp, const ModeFields& m) {
    double q = 0.0;
    for (std::size_t i = 0; i < smp.size(); ++i) q += normalOf(smp[i], m.axial[i], m.radial[i]) * smp[i].dS;
    return q;
}

// Mass inner product Σ σ·dS·(D_a·D_b) on the front surface, σ = ρt of the region. The area weighting used for
// the Gram–Schmidt of parametric families (MODEL §3.3).
double massProduct(const std::vector<detail::FrontSample>& smp, const ModeFields& a, const ModeFields& b) {
    double sum = 0.0;
    for (std::size_t i = 0; i < smp.size(); ++i) {
        sum += smp[i].sigma * smp[i].dS * (a.axial[i] * b.axial[i] + a.radial[i] * b.radial[i]);
    }
    return sum;
}

void scaleFields(ModeFields& m, double k) {
    for (double& v : m.axial) v *= k;
    for (double& v : m.radial) v *= k;
    m.neckDisp *= k;
}

// Sign convention for n ≥ 1: q_n ≥ 0. Flipping a whole mode changes no physics (the modal coordinate absorbs it).
void orientPositive(ModeFields& m, const std::vector<detail::FrontSample>& smp) {
    if (volumeOf(smp, m) < 0.0) scaleFields(m, -1.0);
}

// Copy scaled to unit mass product (basis vectors for the Gram–Schmidt step).
ModeFields withUnitMassProduct(const ModeFields& m, const std::vector<detail::FrontSample>& smp) {
    ModeFields u = m;
    const double nrm = std::sqrt(massProduct(smp, m, m));
    if (nrm > 0.0) scaleFields(u, 1.0 / nrm);
    return u;
}

void appendMode(StructuralModes& out, const std::vector<detail::FrontSample>& smp, const ModeFields& m) {
    out.omega.push_back(m.omega);
    out.lossFactor.push_back(m.eta);
    out.modalMass.push_back(m.modalMass);
    out.neckDisp.push_back(m.neckDisp);
    out.volumeDisp.push_back(volumeOf(smp, m));
    std::vector<double> normal(smp.size());
    for (std::size_t i = 0; i < smp.size(); ++i) normal[i] = normalOf(smp[i], m.axial[i], m.radial[i]);
    out.normalDisp.push_back(std::move(normal));
    out.axialDisp.push_back(m.axial);
}

// Suspension mode (MODEL §3.4, n = 0): cap and cone move with the voice coil, the surround tapers linearly from
// the rim (1) to the frame (0), no radial motion. Modal mass M_md by definition.
ModeFields rigidMode(const SpeakerPreset& sp, const std::vector<detail::FrontSample>& smp, double Mmd) {
    const ConeGeometry& g = sp.geometry;
    ModeFields m;
    m.omega = 1.0 / std::sqrt(Mmd * sp.Cms);
    m.modalMass = Mmd;
    m.neckDisp = 1.0;
    m.axial.assign(smp.size(), 1.0);
    m.radial.assign(smp.size(), 0.0);
    if (g.surroundWidth > 0.0) {
        for (std::size_t i = 0; i < smp.size(); ++i) {
            if (smp[i].region == 2) {
                m.axial[i] = std::clamp(1.0 - (smp[i].r - g.outerRadius) / g.surroundWidth, 0.0, 1.0);
            }
        }
    }
    return m;
}

// FE mode fields from a global DOF vector: the element displacement (u along the meridian, w along the forward
// normal) rotated to the global frame, D = u·t + w·n (MODEL §3.4).
ModeFields feFields(const fe::Mesh& mesh, const std::vector<detail::FrontSample>& smp,
                    const std::vector<double>& dof) {
    ModeFields m;
    m.axial.resize(smp.size());
    m.radial.resize(smp.size());
    for (std::size_t i = 0; i < smp.size(); ++i) {
        double u = 0.0, w = 0.0;
        fe::elementDisplacement(mesh, smp[i].element, smp[i].xi, dof, u, w);
        m.radial[i] = u * smp[i].tr + w * smp[i].nr;
        m.axial[i] = u * smp[i].tz + w * smp[i].nz;
    }
    m.neckDisp = dof[3 * static_cast<std::size_t>(mesh.neck) + 1];
    return m;
}

// Linear interpolation on a strictly increasing abscissa, clamped at both ends.
double interpLinear(const std::vector<double>& xs, const std::vector<double>& ys, double x) {
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    const std::size_t j = static_cast<std::size_t>(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin());
    const double t = (x - xs[j - 1]) / (xs[j] - xs[j - 1]);
    return ys[j - 1] + t * (ys[j] - ys[j - 1]);
}

bool validSampledEntry(const ModalEntry& e) {
    if (e.s.size() < 2 || e.axial.size() != e.s.size() || e.radial.size() != e.s.size()) return false;
    for (std::size_t i = 1; i < e.s.size(); ++i) {
        if (!(e.s[i] > e.s[i - 1])) return false;
    }
    return true;
}

// Tabulated shape (MODEL §3.3): linear interpolation in s on the front samples. The cap takes the value at its
// base J (sArc is set there in speaker_mesh.cpp). The neck value is the table at s = 0.
ModeFields sampledFields(const ModalEntry& e, const std::vector<detail::FrontSample>& smp) {
    ModeFields m;
    m.axial.resize(smp.size());
    m.radial.resize(smp.size());
    for (std::size_t i = 0; i < smp.size(); ++i) {
        m.axial[i] = interpLinear(e.s, e.axial, smp[i].sArc);
        m.radial[i] = interpLinear(e.s, e.radial, smp[i].sArc);
    }
    m.neckDisp = interpLinear(e.s, e.axial, 0.0);
    return m;
}

// Parametric family with n nodal circles (MODEL §3.3): axial cos(nπs) with s the meridian coordinate
// (neck 0 … outer edge 1), so the neck value is 1 and the shape has n zeros. No radial motion.
ModeFields cosineFamily(int n, const std::vector<detail::FrontSample>& smp) {
    ModeFields m;
    m.axial.resize(smp.size());
    m.radial.assign(smp.size(), 0.0);
    for (std::size_t i = 0; i < smp.size(); ++i) {
        m.axial[i] = std::cos(static_cast<double>(n) * std::numbers::pi * smp[i].sArc);
    }
    m.neckDisp = 1.0;
    return m;
}

// Removes the components along the basis (unit mass products), two passes for stability (MODEL §3.3).
void orthogonalise(ModeFields& m, const std::vector<detail::FrontSample>& smp, const std::vector<ModeFields>& basis) {
    for (int pass = 0; pass < 2; ++pass) {
        for (const ModeFields& b : basis) {
            const double c = massProduct(smp, m, b);
            for (std::size_t i = 0; i < smp.size(); ++i) {
                m.axial[i] -= c * b.axial[i];
                m.radial[i] -= c * b.radial[i];
            }
            m.neckDisp -= c * b.neckDisp;
        }
    }
}

// Explicit modal table (MODEL §3.3). The rigid mode is mode 0; table modes follow in ascending frequency and
// are dropped above 1.5·fMax. Sampled shapes are output as u/√m_n (unit modal mass); parametric families are
// orthogonalised against the earlier modes and normalised (the table's m_n is then irrelevant to the output).
void tableModes(const SpeakerPreset& sp, const detail::SpeakerMesh& sm, const ModeFields& rigid, double omegaMax,
                StructuralModes& out) {
    const std::vector<detail::FrontSample>& smp = sm.samples;
    std::vector<ModeFields> basis{withUnitMassProduct(rigid, smp)};
    std::vector<std::size_t> order(sp.modalTable.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&sp](std::size_t a, std::size_t b) {
        return sp.modalTable[a].frequency < sp.modalTable[b].frequency;
    });
    for (const std::size_t idx : order) {
        const ModalEntry& e = sp.modalTable[idx];
        if (!(e.frequency > 0.0) || kTwoPi * e.frequency > omegaMax) continue;  // above 1.5·fMax
        ModeFields m;
        if (e.nodalCircles >= 1) {
            m = cosineFamily(e.nodalCircles, smp);
            orthogonalise(m, smp, basis);
            const double nrm = std::sqrt(massProduct(smp, m, m));
            if (!(nrm > 1e-9)) {
                out.warnings.push_back("table mode with nodal circles lies in the span of earlier modes; skipped");
                continue;
            }
            scaleFields(m, 1.0 / nrm);
        } else {
            if (!validSampledEntry(e)) {
                out.warnings.push_back("table entry with a malformed sampled shape; skipped");
                continue;
            }
            if (!(e.modalMass > 0.0)) {
                out.warnings.push_back("table entry without a positive modal mass; skipped");
                continue;
            }
            m = sampledFields(e, smp);
            scaleFields(m, 1.0 / std::sqrt(e.modalMass));
        }
        m.modalMass = 1.0;
        m.omega = kTwoPi * e.frequency;
        m.eta = e.lossFactor;
        orientPositive(m, smp);
        appendMode(out, smp, m);
        // Keep the basis orthonormal. A sampled shape is output as given, but it need not be orthogonal to the rigid
        // mode, so only its Gram–Schmidt remainder enters the basis; projecting a later family onto the raw sampled
        // shape would leave a residual against the rigid mode (MODEL §3.3).
        const double norm2 = massProduct(smp, m, m);
        ModeFields q = m;
        orthogonalise(q, smp, basis);
        if (massProduct(smp, q, q) > 1e-20 * norm2) basis.push_back(withUnitMassProduct(q, smp));
    }
}

// FE modes (MODEL §3.2): static split and voice-coil mass from radiator.cpp, then the constrained eigenproblem
// K φ = ω² M φ up to 1.5·fMax. Mode 0 is the suspension mode: scaled to unit axial voice-coil displacement with
// modal mass M_md (its loss is R_ms, so η_0 = 0 here). Modes n ≥ 1 are mass-normalised.
void feModes(const detail::RadiatorModel& rad, const SpeakerPreset& sp, double Mmd, double omegaMax,
             const std::vector<detail::FrontSample>& smp, StructuralModes& out) {
    fe::ShellSystem sys(rad.speaker.mesh, rad.bc);
    const fe::ModalSolution sol = sys.solve(rad.voiceCoilMass, omegaMax);
    if (sol.omega.empty()) {
        out.warnings.push_back("no constrained FE eigenpair below 1.5 fMax: rigid mode only");
        appendMode(out, smp, rigidMode(sp, smp, Mmd));
        return;
    }
    // Domain of the suspension-mode assumption (MODEL §3.2, consistency with T/S): the FE rigid-body mode must land at
    // ω0 = 1/sqrt(M_md C_ms) in vacuo. If the lowest constrained mode is far from ω0 it is a bending mode of a flexible
    // shell, not the piston: mode 0 is then misidentified, and its normalisation to unit neck displacement gives a volume
    // displacement and modal coupling that are not the piston's (a flat disc of the generic material at the shipped
    // bending stiffness has mode 0 at 41.8 Hz, not 99.8 Hz, and q0 = 20.15 S_d). That is outside the model, so the input
    // is refused, not returned.
    const double omega0 = 1.0 / std::sqrt(Mmd * sp.Cms);
    const double dev = sol.omega[0] / omega0 - 1.0;
    if (!(std::abs(dev) <= detail::kSuspensionModeMaxRelative)) {
        char msg[512];
        std::snprintf(msg, sizeof msg,
                      "structure: the lowest constrained FE mode is at %.1f Hz, %s from the suspension frequency %.1f Hz "
                      "of M_md and C_ms; the radiator is too flexible for the rigid-piston suspension model, so mode 0 is "
                      "not the suspension mode. Stiffen the cone, dust cap or surround.",
                      sol.omega[0] / kTwoPi, percentText(dev).c_str(), omega0 / kTwoPi);
        throw std::invalid_argument(msg);
    }
    for (std::size_t k = 0; k < sol.omega.size(); ++k) {
        ModeFields m = feFields(rad.speaker.mesh, smp, sol.dof[k]);
        if (k == 0) {
            if (std::abs(m.neckDisp) < 1e-12) {
                out.warnings.push_back("suspension mode has no axial voice-coil motion; not scaled");
            } else {
                scaleFields(m, 1.0 / m.neckDisp);
                m.neckDisp = 1.0;
            }
            m.omega = sol.omega[0];
            m.eta = 0.0;
            m.modalMass = Mmd;
        } else {
            m.omega = sol.omega[k];
            m.eta = sol.lossFactor[k];
            m.modalMass = 1.0;
            orientPositive(m, smp);
        }
        appendMode(out, smp, m);
    }
}

// Projected area of the radiating surface (cap + visible cone + half the surround by arc length) against S_d.
// For a surface element, nz·dS = 2πr·dr, so the sum is the projection onto the baffle plane (MODEL §3.1).
double effectiveProjectedArea(const detail::SpeakerMesh& sm) {
    const double sHalf = (sm.lengthIn + sm.lengthOut + 0.5 * sm.lengthSur) / sm.lengthTotal;
    double area = 0.0;
    for (const detail::FrontSample& s : sm.samples) {
        if (s.region != 2 || s.sArc <= sHalf) area += s.nz * s.dS;
    }
    return area;
}

} // namespace

double coneSurfaceZ(const ConeGeometry& g, double r) {
    const double span = g.outerRadius - g.neckRadius;
    double u = span > 0.0 ? (g.outerRadius - r) / span : 0.0;
    u = std::clamp(u, 0.0, 1.0);
    return -g.depth * std::pow(u, 1.0 + g.flare);  // MODEL §3.1: z = −h_c·u^(1+κ)
}

double dustCapApexZ(const ConeGeometry& g) {
    return coneSurfaceZ(g, g.dustCapRadius) + g.dustCapHeight;
}

double recessVolume(const ConeGeometry& g) {
    // V = −∫_0^{r_s} z_front(r)·2πr dr: the solid between the radiating surface and the plane z = 0. The roll lies
    // above z = 0, so it reduces V.
    const double rdc = g.dustCapRadius, ro = g.outerRadius, ws = g.surroundWidth;
    const double hdc = g.dustCapHeight, hs = g.surroundHeight;
    const double zJ = coneSurfaceZ(g, rdc);
    constexpr int kN = 2000;  // composite Simpson panels per piece (even; the integrands are smooth)
    auto simpson = [](double a, double b, int n, auto&& f) {
        const double h = (b - a) / n;
        double sum = f(a) + f(b);
        for (int i = 1; i < n; ++i) sum += (i % 2 ? 4.0 : 2.0) * f(a + i * h);
        return sum * h / 3.0;
    };
    // Dust cap: sphere through the apex and the base circle (r_dc, z_J), as in speaker_mesh.cpp.
    const double Rs = hdc > 1e-9 ? (rdc * rdc + hdc * hdc) / (2.0 * hdc) : 0.0;
    const double zc = zJ + hdc - Rs;
    auto capZ = [&](double r) { return hdc > 1e-9 ? zc + std::sqrt(std::max(0.0, Rs * Rs - r * r)) : zJ; };
    const double iCap = simpson(0.0, rdc, kN, [&](double r) { return capZ(r) * r; });
    const double iCone = simpson(rdc, ro, kN, [&](double r) { return coneSurfaceZ(g, r) * r; });
    // Roll: r = r_m + a·cosφ, z = h·sinφ, φ from π (rim) to 0 (outer edge): ∫ z·r dr = ∫_0^π h·a·sin²φ·r dφ.
    const double a = 0.5 * ws, rm = ro + a;
    const double iSur = a > 0.0 ? simpson(0.0, std::numbers::pi, kN, [&](double phi) {
        return hs * a * std::sin(phi) * std::sin(phi) * (rm + a * std::cos(phi));
    }) : 0.0;
    return -kTwoPi * (iCap + iCone + iSur);
}

StructuralModes computeModes(const SpeakerPreset& sp, double Mmd, const StructureOptions& opt) {
    StructuralModes out;
    const ConeGeometry& g = sp.geometry;
    const double omegaMax = kTwoPi * 1.5 * opt.fMax;
    const bool useFe = !opt.rigidOnly && sp.breakupModel == BreakupModelKind::ShellFE;

    detail::RadiatorModel rad;
    if (useFe) rad = detail::buildRadiator(sp, Mmd, opt);
    const detail::SpeakerMesh sm = useFe ? rad.speaker : detail::buildSpeakerMesh(sp, opt);
    const std::vector<detail::FrontSample>& smp = sm.samples;

    out.rimRadius = g.outerRadius;
    out.outerRadius = g.outerRadius + g.surroundWidth;
    out.dustCapApexZ = sm.apexZ;
    out.neckZ = coneSurfaceZ(g, g.neckRadius);
    for (const detail::FrontSample& s : smp) {
        out.r.push_back(s.r);
        out.z.push_back(s.z);
        out.dS.push_back(s.dS);
        out.normalZ.push_back(s.nz);
    }

    if (useFe) {
        out.warnings = rad.warnings;
        feModes(rad, sp, Mmd, omegaMax, smp, out);
    } else {
        const ModeFields rigid = rigidMode(sp, smp, Mmd);
        appendMode(out, smp, rigid);
        if (!opt.rigidOnly && sp.breakupModel == BreakupModelKind::ModalTable) {
            tableModes(sp, sm, rigid, omegaMax, out);
        }
    }

    // Consistency warnings (MODEL §3.1, §3.2): mode-0 volume displacement against S_d, and the geometric area.
    if (!out.volumeDisp.empty()) {
        const double rel = out.volumeDisp[0] / sp.Sd - 1.0;
        if (std::abs(rel) > detail::kConsistencyWarnRelative) {
            out.warnings.push_back("|q_0/S_d - 1| = " + percentText(rel) + " exceeds 5 %");
        }
    }
    const double relArea = effectiveProjectedArea(sm) / sp.Sd - 1.0;
    if (std::abs(relArea) > detail::kConsistencyWarnRelative) {
        out.warnings.push_back("radiating area (cap + cone + half surround) differs from S_d by " +
                               percentText(relArea));
    }
    return out;
}

} // namespace bw::structure
