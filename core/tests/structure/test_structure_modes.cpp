// Generic 12-inch preset through the full ShellFE path (MODEL §3.2), the rigid-only and ModalTable paths (§3.3),
// determinism and timing. Tagged [structure] with [generic], [rigid], [table], [determinism], [timing].
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <string>
#include <vector>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/structure/structure.hpp"
#include "../../src/structure/radiator.hpp"
#include "../../src/structure/shell_fe.hpp"
#include "../../src/structure/speaker_mesh.hpp"

namespace bws = bw::structure;
namespace det = bw::structure::detail;
namespace fe = bw::structure::fe;

namespace {

constexpr double kTwoPi = 2.0 * std::numbers::pi;

// Diaphragm mass M_md = M_ms − 2·M_air,free (MODEL §2.1), M_air,free = ρ0·π a²·δ, δ = c·a, a = sqrt(S_d/π).
double diaphragmMass(const bw::SpeakerPreset& sp) {
    const double a = std::sqrt(sp.Sd / std::numbers::pi);
    const double rho = bw::makeAir().rho;
    const double airFree = rho * std::numbers::pi * a * a * bw::constants::kFreeAirLoadEndCorrection * a;
    return sp.Mms - 2.0 * airFree;
}

bool identical(const bws::StructuralModes& a, const bws::StructuralModes& b) {
    return a.omega == b.omega && a.lossFactor == b.lossFactor && a.modalMass == b.modalMass &&
           a.neckDisp == b.neckDisp && a.volumeDisp == b.volumeDisp && a.r == b.r && a.z == b.z &&
           a.dS == b.dS && a.normalZ == b.normalZ && a.normalDisp == b.normalDisp &&
           a.axialDisp == b.axialDisp && a.warnings == b.warnings && a.rimRadius == b.rimRadius &&
           a.outerRadius == b.outerRadius && a.dustCapApexZ == b.dustCapApexZ && a.neckZ == b.neckZ;
}

void printWarnings(const bws::StructuralModes& m) {
    if (m.warnings.empty()) std::printf("  warnings: none\n");
    for (const std::string& w : m.warnings) std::printf("  warning: %s\n", w.c_str());
}

} // namespace

TEST_CASE("generic: mode 0 is the suspension mode at 1/(2pi sqrt(M_md C_ms)) within 2 %", "[structure][generic]") {
    const bw::SpeakerPreset sp;
    const double Mmd = diaphragmMass(sp);
    const bws::StructuralModes m = bws::computeModes(sp, Mmd, bws::StructureOptions{});
    REQUIRE(!m.omega.empty());
    const double ref = 1.0 / std::sqrt(Mmd * sp.Cms);
    const double err = m.omega[0] / ref - 1.0;
    std::printf("generic preset: M_md = %.5f kg, mode 0 = %.3f Hz, reference %.3f Hz, error %+.3f %%\n", Mmd,
                m.omega[0] / kTwoPi, ref / kTwoPi, 100.0 * err);
    printWarnings(m);
    REQUIRE(std::abs(err) < 0.02);
}

TEST_CASE("generic: static neck stiffness equals 1/C_ms within 0.1 %", "[structure][generic]") {
    const bw::SpeakerPreset sp;
    const double Mmd = diaphragmMass(sp);
    const det::RadiatorModel rad = det::buildRadiator(sp, Mmd, bws::StructureOptions{});
    const fe::ShellSystem sys(rad.speaker.mesh, rad.bc);
    const double compliance = sys.neckCompliance();
    std::printf("generic preset: static compliance %.6e m/N, C_ms %.6e m/N, k_su %.3f N/m, k_sp %.3f N/m\n",
                compliance, sp.Cms, rad.bc.outerSpring, rad.bc.neckSpring);
    REQUIRE(std::abs(compliance / sp.Cms - 1.0) < 1e-3);
}

TEST_CASE("generic: volume displacement of mode 0 matches S_d within 5 %", "[structure][generic]") {
    const bw::SpeakerPreset sp;
    const bws::StructuralModes m = bws::computeModes(sp, diaphragmMass(sp), bws::StructureOptions{});
    REQUIRE(!m.volumeDisp.empty());
    const double ratio = m.volumeDisp[0] / sp.Sd;
    std::printf("generic preset: q_0 = %.6e m^3, S_d = %.6e m^2, q_0/S_d = %.4f\n", m.volumeDisp[0], sp.Sd, ratio);
    REQUIRE(std::abs(ratio - 1.0) < 0.05);
}

TEST_CASE("generic: breakup modes are printed and the first cone-dominated one lies in 0.5-6 kHz", "[structure][generic]") {
    const bw::SpeakerPreset sp;
    const bws::StructuralModes m = bws::computeModes(sp, diaphragmMass(sp), bws::StructureOptions{});
    REQUIRE(m.omega.size() >= 2);
    std::printf("generic preset breakup modes (FE, f_max = 24 kHz):\n");
    std::printf("   n      f [Hz]      eta_n     m_n [kg]     q_n [m^3]   neck[m/unit]\n");
    for (std::size_t n = 0; n < std::min<std::size_t>(9, m.omega.size()); ++n) {
        std::printf("  %2zu  %10.1f  %9.4f  %10.3e  %12.4e  %12.4e\n", n, m.omega[n] / kTwoPi, m.lossFactor[n],
                    m.modalMass[n], m.volumeDisp[n], m.neckDisp[n]);
    }
    printWarnings(m);
    // The lowest non-rigid mode of a guitar speaker can be the surround's own roll mode (here ≈ 350 Hz, close to a
    // pinned–pinned estimate for the roll arc); cone breakup is the first mode whose normal-displacement energy
    // lies mostly on the cone + cap (samples inside the cone–surround joint radius).
    double fCone = 0.0;
    for (std::size_t n = 1; n < m.omega.size() && fCone == 0.0; ++n) {
        double inner = 0.0, total = 0.0;
        for (std::size_t i = 0; i < m.dS.size(); ++i) {
            const double e = m.dS[i] * m.normalDisp[n][i] * m.normalDisp[n][i];
            total += e;
            if (m.r[i] <= m.rimRadius) inner += e;
        }
        if (total > 0.0 && inner / total > 0.5) fCone = m.omega[n] / kTwoPi;
    }
    std::printf("first non-rigid mode %.1f Hz; first cone-dominated mode %.1f Hz\n", m.omega[1] / kTwoPi, fCone);
    REQUIRE(fCone >= 500.0);
    REQUIRE(fCone <= 6000.0);
}

TEST_CASE("generic: FE modes are M-orthonormal and the apex satisfies the symmetry conditions", "[structure][generic]") {
    const bw::SpeakerPreset sp;
    const bws::StructureOptions opt;
    const double Mmd = diaphragmMass(sp);
    const det::RadiatorModel rad = det::buildRadiator(sp, Mmd, opt);
    fe::ShellSystem sys(rad.speaker.mesh, rad.bc);
    const fe::ModalSolution sol = sys.solve(rad.voiceCoilMass, kTwoPi * 1.5 * opt.fMax);
    REQUIRE(sol.omega.size() >= 2);
    double worst = 0.0;
    for (std::size_t i = 0; i < sol.omega.size(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const double inner = sys.massInner(sol.dof[i], sol.dof[j], rad.voiceCoilMass);
            worst = std::max(worst, std::abs(inner - (i == j ? 1.0 : 0.0)));
        }
    }
    std::printf("generic preset: max |phi_m^T M phi_n - delta_mn| over %zu modes = %.3e\n", sol.omega.size(), worst);
    REQUIRE(worst < 1e-9);
    const std::size_t apexDr = 3 * static_cast<std::size_t>(rad.speaker.mesh.apex);
    for (const std::vector<double>& phi : sol.dof) {
        REQUIRE(phi[apexDr] == 0.0);
        REQUIRE(phi[apexDr + 2] == 0.0);
    }
}

TEST_CASE("rigid: rigid-only path returns the suspension mode alone", "[structure][rigid]") {
    const bw::SpeakerPreset sp;
    const double Mmd = diaphragmMass(sp);
    bws::StructureOptions opt;
    opt.rigidOnly = true;
    const bws::StructuralModes m = bws::computeModes(sp, Mmd, opt);
    REQUIRE(m.omega.size() == 1);
    REQUIRE(m.omega[0] == 1.0 / std::sqrt(Mmd * sp.Cms));
    REQUIRE(m.neckDisp[0] == 1.0);
    REQUIRE(m.modalMass[0] == Mmd);
    REQUIRE(std::abs(m.volumeDisp[0] / sp.Sd - 1.0) < 0.05);
}

TEST_CASE("table: ModalTable without entries reproduces the rigid-only path bit for bit", "[structure][table]") {
    bw::SpeakerPreset tableSp;
    tableSp.breakupModel = bw::BreakupModelKind::ModalTable;
    bw::SpeakerPreset rigidSp;
    rigidSp.breakupModel = bw::BreakupModelKind::RigidOnly;
    const double Mmd = diaphragmMass(tableSp);
    const bws::StructureOptions opt;
    REQUIRE(identical(bws::computeModes(tableSp, Mmd, opt), bws::computeModes(rigidSp, Mmd, opt)));
}

TEST_CASE("table: sampled and parametric entries give unit modal mass and orthogonal shapes", "[structure][table]") {
    bw::SpeakerPreset sp;
    sp.breakupModel = bw::BreakupModelKind::ModalTable;
    bw::ModalEntry sampled;
    sampled.frequency = 1500.0;
    sampled.lossFactor = 0.05;
    sampled.modalMass = 0.004;
    sampled.s = {0.0, 0.5, 1.0};
    sampled.axial = {1.0, 1.0, 1.0};
    sampled.radial = {0.0, 0.0, 0.0};
    bw::ModalEntry family;
    family.frequency = 2500.0;
    family.lossFactor = 0.08;
    family.modalMass = 0.002;
    family.nodalCircles = 1;
    sp.modalTable = {family, sampled};  // out of frequency order on purpose: the output must be sorted

    const bws::StructuralModes m = bws::computeModes(sp, diaphragmMass(sp), bws::StructureOptions{});
    REQUIRE(m.omega.size() == 3);
    REQUIRE(std::abs(m.omega[1] / (kTwoPi * 1500.0) - 1.0) < 1e-12);
    REQUIRE(std::abs(m.omega[2] / (kTwoPi * 2500.0) - 1.0) < 1e-12);
    REQUIRE(m.modalMass[1] == 1.0);
    REQUIRE(m.modalMass[2] == 1.0);

    // Sampled shape u = 1 everywhere: q = Σ nz·dS / sqrt(m_n).
    double sumNzDs = 0.0;
    for (std::size_t i = 0; i < m.normalZ.size(); ++i) sumNzDs += m.normalZ[i] * m.dS[i];
    REQUIRE(std::abs(m.volumeDisp[1] / (sumNzDs / std::sqrt(sampled.modalMass)) - 1.0) < 1e-9);

    // Area-weighted orthogonality of the parametric family to the suspension mode and the sampled mode, and
    // its unit mass product (MODEL §3.3).
    const det::SpeakerMesh sm = det::buildSpeakerMesh(sp, bws::StructureOptions{});
    REQUIRE(sm.samples.size() == m.axialDisp[0].size());
    double dotRigid = 0.0, dotSampled = 0.0, normFamily = 0.0;
    for (std::size_t i = 0; i < sm.samples.size(); ++i) {
        const double w = sm.samples[i].sigma * sm.samples[i].dS;
        const double f = m.axialDisp[2][i];
        dotRigid += w * m.axialDisp[0][i] * f;
        dotSampled += w * m.axialDisp[1][i] * f;
        normFamily += w * f * f;
    }
    std::printf("table: family·rigid = %.3e, family·sampled = %.3e, |family|^2 = %.12f\n", dotRigid, dotSampled,
                normFamily);
    REQUIRE(std::abs(dotRigid) < 1e-9);
    REQUIRE(std::abs(dotSampled) < 1e-9);
    REQUIRE(std::abs(normFamily - 1.0) < 1e-9);
}

TEST_CASE("determinism: computeModes is bit-identical across runs", "[structure][determinism]") {
    const bw::SpeakerPreset sp;
    const double Mmd = diaphragmMass(sp);
    const bws::StructuralModes a = bws::computeModes(sp, Mmd, bws::StructureOptions{});
    const bws::StructuralModes b = bws::computeModes(sp, Mmd, bws::StructureOptions{});
    REQUIRE(identical(a, b));
}

TEST_CASE("timing: computeModes wall time for the generic preset (target < 5 ms in Release)",
          "[structure][timing]") {
    const bw::SpeakerPreset sp;
    const double Mmd = diaphragmMass(sp);
    const bws::StructureOptions opt;
    const det::SpeakerMesh sm = det::buildSpeakerMesh(sp, opt);
    double best = 1e30;
    for (int rep = 0; rep < 3; ++rep) {
        const auto t0 = std::chrono::steady_clock::now();
        const bws::StructuralModes m = bws::computeModes(sp, Mmd, opt);
        const auto t1 = std::chrono::steady_clock::now();
        REQUIRE(!m.omega.empty());
        best = std::min(best, std::chrono::duration<double, std::milli>(t1 - t0).count());
    }
    const std::size_t dofs = 3 * sm.mesh.r.size();
    std::printf("computeModes: best of 3 = %.2f ms; %zu elements, %zu nodes, %zu DOF (before constraints)\n", best,
                sm.mesh.a.size(), sm.mesh.r.size(), dofs);
    if (best >= 5.0) WARN("computeModes took " << best << " ms; the 5 ms target is not met");
}
