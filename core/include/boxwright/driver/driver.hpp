#pragma once
// Driver electro-mechanical lumped part (MODEL.md §2) and the electrical wiring network (§6.3).
#include <string>
#include <vector>
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/math/types.hpp"
#include "boxwright/physics/air.hpp"

namespace bw::driver {

struct DerivedTS {
    double fs = 0, Qms = 0, Qes = 0, Qts = 0, Vas = 0;  // Hz, –, –, –, m³
    double omegaS = 0;               // rad/s
    double pistonRadius = 0;         // a = sqrt(Sd/π), m
    double airLoadFreePerSide = 0;   // M_air,free (kg), MODEL §2.1
    double Mmd = 0;                  // diaphragm-only moving mass, kg
    std::vector<std::string> warnings;  // datasheet mismatch > 5 %, non-physical values…
};

// MODEL §2.1. Warns (does not throw) if datasheet fs/Qes/Qms/Vas differ from derived by > 5 %.
DerivedTS deriveTS(const SpeakerPreset& sp, const Air& air);

// MODEL §2.2: LR-2 or Wright voice-coil (blocked) impedance Z_e(ω), Ω.
cplx voiceCoilImpedance(const SpeakerPreset& sp, double omega);

// MODEL §2.3: amplifier source impedance Z_s(ω), Ω.
cplx sourceImpedance(const AmpConfig& amp, double omega);

// MODEL §3.4 n=0: rigid-mode in-vacuo mechanical impedance Z_0 = jωM_md + R_ms + 1/(jωC_ms), kg/s.
// At ω = 0 the compliance term diverges; the function returns the finite sentinel 1e30 (kg/s) instead of
// NaN. Callers that divide by Z_0 + … then get the DC limit Z_in = Z_e(0) = Re without special-casing.
cplx rigidModeImpedance(const SpeakerPreset& sp, const DerivedTS& ts, double omega);

// Single rigid-piston driver input impedance (Ω) given the TOTAL external acoustic load on the
// piston Z_a,tot (front + rear, Pa·s/m³, referred to volume velocity Q = S_d·v):
//   Z_in = Z_e + (Bl)² / (Z_0 + S_d² Z_a,tot)
// Used by test 5 and as a reference for the full solver.
cplx rigidInputImpedance(const SpeakerPreset& sp, const DerivedTS& ts, double omega, cplx acousticLoad);

// Electrical network (MODEL §6.3). Given the N×N driver impedance matrix Zdrv (row-major, V = Zdrv·I,
// V_i/I_i = voltage/current at driver i's terminals), the source impedance and the topology, returns
// the driver currents I (A) per 1 V of source open-circuit voltage E, and the total impedance seen
// by the amplifier (Ω), (1 − Zs·I_src)/I_src. That impedance does not depend on Zs; Zs only scales I.
//  Parallel: all drivers across the same pair of terminals.
//  Series: one loop; every driver carries the source current.
//  SeriesParallel: N even and ≥ 4; pairs {0,1}, {2,3}, … each in series, the N/2 pairs in parallel.
//  Auto is accepted only for n = 1 (one driver has one topology); the caller resolves it from the
//  layout otherwise.
// Malformed arguments (n < 1, Zdrv not n×n, Auto with n > 1, SeriesParallel with odd n or n < 4)
// throw std::invalid_argument: they are caller bugs, checked once per call before any arithmetic.
// A singular or non-finite system is reported through `solved`, not by throwing, because this is
// called once per frequency.
struct NetworkSolution {
    std::vector<cplx> currents;   // I_i per volt
    cplx inputImpedance;          // load seen by the amp (excluding Z_s)
    bool solved = false;          // false: singular or non-finite; currents and inputImpedance are NaN
};
NetworkSolution solveNetwork(const std::vector<cplx>& Zdrv, int n, WiringKind kind, cplx Zs);

} // namespace bw::driver
