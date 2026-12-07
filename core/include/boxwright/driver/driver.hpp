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
cplx rigidModeImpedance(const SpeakerPreset& sp, const DerivedTS& ts, double omega);

// Single rigid-piston driver input impedance (Ω) given the TOTAL external acoustic load on the
// piston Z_a,tot (front + rear, Pa·s/m³, referred to volume velocity Q = S_d·v):
//   Z_in = Z_e + (Bl)² / (Z_0 + S_d² Z_a,tot)
// Used by test 5 and as a reference for the full solver.
cplx rigidInputImpedance(const SpeakerPreset& sp, const DerivedTS& ts, double omega, cplx acousticLoad);

// Electrical network (MODEL §6.3). Given the N×N driver impedance matrix Zdrv (row-major, V = Zdrv·I,
// V_i/I_i = voltage/current at driver i's terminals), the source impedance and the topology, returns
// the driver currents I (A) per 1 V of source open-circuit voltage E, and the total impedance seen
// by the amplifier (Ω).
//  Parallel: all drivers across the same node. Series: one loop. SeriesParallel (N = 4 only):
//  drivers {0,1} in series, {2,3} in series, the two strings in parallel. Generalizes to even N as
//  N/2 parallel strings of 2 when N is even and > 2.
struct NetworkSolution {
    std::vector<cplx> currents;   // I_i per volt
    cplx inputImpedance;          // load seen by the amp (excluding Z_s)
};
NetworkSolution solveNetwork(const std::vector<cplx>& Zdrv, int n, WiringKind kind, cplx Zs);

} // namespace bw::driver
