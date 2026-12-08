// Driver-alone forward model of the breakup fit (MODEL §3.5). The composition is the engine's per-bin reduction
// (MODEL §6.1, solve/engine.cpp reduceBins and the coupled solve) for ONE driver in a front-loaded mount, with the
// rear face as an equal-area baffled piston (§5.5 self term). Only existing module functions are called.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/fit/fit.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/linalg.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/waveguide/waveguide.hpp"

namespace bw::fit {

std::vector<double> driverAloneLevelDb(const SpeakerPreset& spIn, const Condition& c, const FitOptions& o,
                                       std::size_t kLo, std::size_t kHi, std::vector<std::string>* warnings) {
    // The breakup model of this forward model is always ShellFE: the fit adjusts its material parameters, and
    // structure::computeModes builds no breakup modes for RigidOnly or ModalTable (structure.cpp), so the input's
    // breakupModel is overridden on a copy.
    SpeakerPreset sp = spIn;
    sp.breakupModel = BreakupModelKind::ShellFE;
    if (kLo < 1 || kHi < kLo) throw std::invalid_argument("driverAloneLevelDb: bins must satisfy 1 <= kLo <= kHi");
    if (!(c.volts > 0.0) || !(c.distance > 0.0))
        throw std::invalid_argument("driverAloneLevelDb: drive voltage and distance must be positive");
    const FrequencyGrid grid{o.sampleRate, o.nfft};
    if (kHi > grid.numBins() - 1) throw std::invalid_argument("driverAloneLevelDb: kHi is beyond the Nyquist bin");
    // Front-loaded aperture at the surround top (MODEL §4.1): the radiator must lie below it. A dust-cap apex above h_sur
    // would put the radiator bands above the aperture plane, which is not a duct; the waveguide does not check this and
    // would build the sections without an error, so the input is refused here.
    if (structure::dustCapApexZ(sp.geometry) > sp.geometry.surroundHeight)
        throw std::invalid_argument("driverAloneLevelDb: the dust-cap apex lies above the surround top, so the front-loaded "
                                    "aperture would lie inside the radiator");
    const double nyquist = 0.5 * o.sampleRate;
    const Air air = makeAir();
    const driver::DerivedTS ts = driver::deriveTS(sp, air);

    // One driver, front-loaded mount (aperture at h_sur, MODEL §4.1). The amplifier is an ideal voltage source, so
    // the drive voltage is the terminal voltage (MODEL §2.3 with R_s = 0).
    CabinetConfig cfg;
    cfg.speaker = sp;
    cfg.mounting.mounting = Mounting::FrontLoaded;
    cfg.amp.outputResistance = 0.0;
    cfg.amp.outputInductance = 0.0;

    // Structure and waveguide fMax follow the engine rule (solve/engine.cpp): waveguide fMax = Nyquist, structure
    // fMax = min(Nyquist, 24 kHz) (MODEL §3.2).
    structure::StructureOptions so;
    so.fMax = std::min(nyquist, constants::kStructureFMaxCapHz);
    so.elementsPerBendingWavelength = o.elementsPerBendingWavelength;
    structure::StructuralModes modes = structure::computeModes(sp, ts.Mmd, so);
    if (!o.includeBreakupModes) {
        // Reduced configuration (fit.hpp): the rigid mode only. Cutting every per-mode array to its first entry leaves
        // M = 1, so the front load has no breakup rows or columns and the forward model is the rigid-piston composition.
        modes.omega.resize(1);
        modes.lossFactor.resize(1);
        modes.modalMass.resize(1);
        modes.neckDisp.resize(1);
        modes.volumeDisp.resize(1);
        modes.normalDisp.resize(1);
        modes.axialDisp.resize(1);
    }
    waveguide::FrontPath fp(cfg, 0, modes, o.sampleRate, nyquist, air, o.waveguide);
    fp.bindGrid(grid);
    if (warnings) {
        warnings->insert(warnings->end(), ts.warnings.begin(), ts.warnings.end());
        warnings->insert(warnings->end(), modes.warnings.begin(), modes.warnings.end());
    }

    // Driver position: centre of the IEC baffle, or the origin for an infinite baffle (no diffraction, no position).
    const bool iec = c.baffle == Baffle::IEC;
    const double xd = iec ? 0.5 * constants::kIecBaffleWidth : 0.0;
    const double yd = iec ? 0.5 * constants::kIecBaffleHeight : 0.0;
    const waveguide::FrontPathGeometry& geo = fp.geometry();
    radiation::PlanarAperture ap;
    ap.centre = Vec3{xd, yd, geo.apertureZ - geo.baffleFrontZ};  // aperture height above the baffle front plane
    ap.radius = geo.apertureRadius;
    ap.profiles = fp.apertureProfiles();
    // On-axis reference point at `distance` from the baffle front plane. alpha = 1: a pressure microphone, the
    // convention of a datasheet curve (the capsule response of MODEL §10 is not part of the reference).
    const radiation::FieldPoint pt{Vec3{xd, yd, c.distance}, Vec3{0.0, 0.0, -1.0}};
    const radiation::MicApertureSpectra mic = radiation::radiateApertureToMic(ap, {pt}, {1.0}, 1.0, grid, air);
    std::vector<cplx> diff;
    if (iec) {
        // Edge diffraction of the front baffle (MODEL §8.4). The source is the driver centre on the baffle plane,
        // as in the engine (solve/engine.cpp).
        const radiation::BoxShape box{constants::kIecBaffleWidth, constants::kIecBaffleHeight,
                                      constants::kIecBaffleThickness};
        std::vector<cplx> gradient;
        radiation::frontEdgeDiffraction(box, Vec3{xd, yd, 0.0}, geo.apertureRadius, pt, grid, air, diff, gradient);
    }

    const int M = fp.numStructuralModes();
    const int Nap = fp.numApertureModes();
    const double Bl = sp.Bl;
    const double aRear = ts.pistonRadius;                  // equal-area rear piston, MODEL §5.5
    const double apertureArea = kPi * geo.apertureRadius * geo.apertureRadius;

    std::vector<double> levels;
    levels.reserve(kHi - kLo + 1);
    std::vector<cplx> Zf, T, A, X;
    std::vector<cplx> tPhi(static_cast<std::size_t>(Nap)), tQ(static_cast<std::size_t>(Nap));
    for (std::size_t k = kLo; k <= kHi; ++k) {
        const double w = grid.omega(k);
        // Modal impedance (MODEL §6.1): front load + rigid mode (T/S, §3.4 n = 0) + breakup modes (§3.4 n ≥ 1).
        fp.frontLoad(k, Zf);
        A.assign(Zf.begin(), Zf.begin() + static_cast<std::ptrdiff_t>(M) * M);
        A[0] += driver::rigidModeImpedance(sp, ts, w);
        for (int n = 1; n < M; ++n)
            A[static_cast<std::size_t>(n) * M + n] +=
                modes.modalMass[n] * (kJ * w + modes.omega[n] * modes.omega[n] * cplx{1.0, modes.lossFactor[n]} / (kJ * w));
        // Right-hand sides: the voice-coil shape φ and the volume-displacement vector q. Solution columns: A⁻¹φ, A⁻¹q.
        X.assign(static_cast<std::size_t>(2 * M), cplx{});
        for (int n = 0; n < M; ++n) {
            X[2 * static_cast<std::size_t>(n)] = modes.neckDisp[n];
            X[2 * static_cast<std::size_t>(n) + 1] = modes.volumeDisp[n];
        }
        if (!linalg::solve(A, M, X, 2)) {
            levels.push_back(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        cplx alpha{}, alphaP{}, b{}, cc{};
        for (int n = 0; n < M; ++n) {
            const cplx aPhi = X[2 * static_cast<std::size_t>(n)];
            const cplx aQ = X[2 * static_cast<std::size_t>(n) + 1];
            alpha += modes.volumeDisp[n] * aPhi;   // q·A⁻¹φ
            alphaP += modes.neckDisp[n] * aQ;      // φ·A⁻¹q
            b += modes.volumeDisp[n] * aQ;         // q·A⁻¹q
            cc += modes.neckDisp[n] * aPhi;        // φ·A⁻¹φ
        }
        // Aperture modal velocities per unit modal drive: U = T·a (MODEL §4.2).
        fp.apertureTransfer(k, T);
        for (int m = 0; m < Nap; ++m) {
            cplx sPhi{}, sQ{};
            for (int n = 0; n < M; ++n) {
                const cplx t = T[static_cast<std::size_t>(m) * M + n];
                sPhi += t * X[2 * static_cast<std::size_t>(n)];
                sQ += t * X[2 * static_cast<std::size_t>(n) + 1];
            }
            tPhi[static_cast<std::size_t>(m)] = sPhi;
            tQ[static_cast<std::size_t>(m)] = sQ;
        }

        // Electrical side (MODEL §6.1 with one driver, Z_ac = rear self impedance): the Sherman–Morrison form of the
        // engine's Z_drv for a scalar rear load Z_r on the total volume velocity.
        const cplx zRear = radiation::baffledPistonImpedance(w / air.c, aRear, air);
        const cplx ze = driver::voiceCoilImpedance(sp, w);
        const cplx zs = driver::sourceImpedance(cfg.amp, w);
        const cplx zdrv = ze + Bl * Bl * cc - Bl * alphaP * zRear * (Bl * alpha) / (1.0 + b * zRear);
        const driver::NetworkSolution net = driver::solveNetwork(std::vector<cplx>{zdrv}, 1, WiringKind::Auto, zs);
        if (!net.solved) {
            levels.push_back(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        const cplx I = c.volts * net.currents[0];          // A, for the drive voltage
        const cplx BlI = Bl * I;
        const cplx Q = Bl * alpha * I / (1.0 + b * zRear);  // front volume velocity (MODEL §6.1)
        const cplx P = zRear * Q;                           // rear pressure on the cone, Pa

        // Field: Σ_m U_m · (radiation of aperture mode m to the point) (MODEL §8.1), plus the edge diffraction of the
        // aperture's volume velocity U_0 · πa² (MODEL §8.4).
        cplx h{};
        cplx u0{};
        for (int m = 0; m < Nap && m < static_cast<int>(mic.output.size()); ++m) {
            const cplx um = BlI * tPhi[static_cast<std::size_t>(m)] - P * tQ[static_cast<std::size_t>(m)];
            if (m == 0) u0 = um;
            h += um * mic.output[static_cast<std::size_t>(m)][k];
        }
        if (iec) h += u0 * apertureArea * diff[k];
        const double mag = std::abs(h);
        levels.push_back(mag > 0.0 ? 20.0 * std::log10(mag / constants::kReferencePressurePa) : -300.0);
    }
    return levels;
}

} // namespace bw::fit
