# Boxwright — Delivery plan

Status: **Phase 0 draft for review.** Implementation starts after MODEL.md and ARCHITECTURE.md are approved.

## How the work is run

- **Implementers:** a swarm of `claude-haiku-5-5` agents at **max** effort (Claude Agent provider, via T3 delegation), each in its **own git worktree/branch**, one bounded task per agent with an exact file-ownership list, interfaces fixed up front, and the acceptance tests named.
- **Lead (this session, Opus):** writes the skeleton and the shared headers/interfaces before each wave, reviews every branch against MODEL.md (physics review, not just "tests pass"), merges, runs the full test suite + CI, writes the phase report. Branches that fake physics (filters on finished IRs, curve lookups, tolerance-widening to make a test pass) are rejected and re-briefed.
- **Gate per phase:** all phase tests green on Linux and Windows CI → phase report (implemented / test results / ms per regeneration / convolution CPU % / deviations) → tag a pre-release so you can test it on your machines.
- Waves inside a phase run in parallel; ≤ 6 agents at a time.

## Phase 1 — Core MVP + cabgen (tests 1, 3, 5, 6, 7)

Lead first: repo skeleton, CMake layering (`bw_math`, `bw_config`, `bw_driver`, `bw_cavity`, `bw_radiation`, `bw_solve`, `bw_synth`, `bw_io`), `CabinetConfig` + `constants.hpp` stubs, the `IrEngine` contract, CI for Linux + Windows building `/core` + tests.

| Agent | Task | Owns | Done when |
|---|---|---|---|
| 1A | Config + JSON + schema v1 + constants/materials with sources | `config/`, `physics/` | round-trip tests, every constant has unit + source |
| 1B | Driver: T/S derivation & consistency checks, LR-2 & Wright, amp source, rigid-mode (n=0) mobility, single-driver electrical solve | `driver/` | test 5 (free air) |
| 1C | Cavity n=0 + lumped losses + open-back port (single patch for now), rear residual mass | `cavity/` | test 1a/1b |
| 1D | Radiation: delay-histogram Rayleigh (flat aperture rings), gradient histograms, fractional-delay kernel | `radiation/` | test 3 |
| 1E | Synth: grid, IRFFT (pocketfft), trim, fade, aliasing loop, normalization; WAV writer | `synth/`, `io/` | test 6 (with a synthetic spectrum) |
| 1F | cabgen CLI (render/info/bench) + test 7 (layering probe + scan) | `cli/`, `tests/constraint/` | test 7, `cabgen render` writes a WAV |

Lead integrates `solve/` (MODEL §6 restricted to rigid mode, single driver, flat piston aperture) → end-to-end tests 1, 5, 6 through the engine.

## Phase 2 — Plugin shell (test 9) → **first test release (v0.2.0)**

| Agent | Task |
|---|---|
| 2A | `/dsp` convolver: FIR head + UPOLS tail, slot/crossfade, SPSC queues; unit tests vs direct convolution; RT-safety tests (allocation hook) |
| 2B | Plugin: APVTS parameters, ParamMapper, IR worker with coalescing/rate-limit, offline path, state + versioning, export IR |
| 2C | Minimal WebView UI: controls bound by relays, magnitude plot with ghost trace, impedance plot, IR plot, diagnostics list |
| 2D | CI: pluginval (Linux xvfb + Windows), offline-bounce determinism host in `/tools`, rtsan preset; `release.yml` producing the Linux tar.gz and Windows zip |

## Phase 3 — Real physics (tests 2, 4, 8) + 3D view → v0.3.0

| Agent | Task |
|---|---|
| 3A | Axisymmetric shell FE (cone/cap/surround), modal extraction, T/S consistency; modal-table alternative |
| 3B | `fit-breakup` tool (LM, multi-start, provenance) |
| 3C | Full cavity modal sum: disk averaging, cross terms, Miki lining, fill, $f_{switch}$ diffuse blend, multi-patch openings; test 2 |
| 3D | Multimodal front waveguide (stepped sections, mode matching, Zorumski tables, interior field), rear duct; test 8 |
| 3E | Multi-driver layouts + wiring network + front mutual radiation; BTM edge diffraction (1st order front, 2nd order rear) |
| 3F | Mic models (first-order, capsule, diaphragm averaging); test 4 |
| 3G | Three.js 3D cabinet view with draggable mic and reference plane; full parameter UI; A/B snapshots |

Lead: full MODEL §6 solver with breakup modes + waveguide loads; performance pass to hit < 30 ms on typical edits.

## Phase 4 — Panels, slant, presets, polish → v0.4.0

Panels (plates, materials, tolex, two-way cavity coupling, panel radiation); slant 4×12 (trapezoidal-prism cavity via 2-D FE cross-section modes × cosine across the width); preset library (generic presets labelled "generic / approximated"; real-product presets only with a cited datasheet); UI polish.

## Phase 5 — Calibration harness → v0.5.0

`cabgen calibrate`: align a measured IR with the generated one, per-band (1/3-octave) magnitude error + group-delay error, report; an optimizer over damping/loss parameters only (η, lining σ, $M_{air,free}$ factor, joint stiffness), never correction EQ.

## Risks

| Risk | Mitigation |
|---|---|
| Haiku agents mis-derive physics (signs, conventions, normalizations) | Interfaces + conventions in shared headers written by the lead; every sub-model ships with its analytic test; lead reviews equations line by line against MODEL.md |
| 30 ms budget on waveguide/open-back changes | Cache layers, decimated waveguide grid, bin-parallel solve; measured and reported per phase |
| WebView on Linux hosts | Fallback rule in ARCHITECTURE §4.5 |
| JUCE licence tier | Decision needed from you before v0.2.0 (ARCHITECTURE §7) |
| Private repo → release downloads need GitHub login | Make the repo or just the releases public when you want, or use `gh release download` |
