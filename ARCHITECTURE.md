# Boxwright — Architecture

Status: **Phase 0 draft for review.**

## 1. Repository layout

```
/core                 libboxwright_core: pure C++20, no JUCE, deterministic
  include/boxwright/
    config/           CabinetConfig, SpeakerPreset, MicConfig, … + JSON (de)serialization, schema version
    physics/          constants.hpp (air, materials, mic/grille/tolex data, each with units + source)
    driver/           T/S derivation & checks, voice-coil models, amp source, wiring network
    structure/        axisymmetric shell FE (cone/cap/surround), modal tables
    waveguide/        multimodal front path, rear duct, Zorumski radiation-impedance tables
    cavity/           rectangular modal Green's function, lining/fill, diffuse load, opening ports
    radiation/        delay-histogram Rayleigh, gradient, BTM edge diffraction, grille
    mic/              first-order + capsule models, diaphragm averaging
    solve/            per-frequency coupled solver (MODEL §6), cache layers L0–L4
    synth/            grid, IRFFT, trim, fade, normalization — sees only spectra, never geometry
    io/               WAV writer (16/24/32f), CSV reader
    engine.hpp        IrEngine::generate(const CabinetConfig&, RenderSpec) -> IrResult
  src/…  tests/…      (Catch2 v3)
/dsp                  libboxwright_dsp: zero-latency non-uniform partitioned convolver + crossfader, no JUCE
/cli                  cabgen: render | info | fit-breakup | bench | calibrate (phase 5)
/plugin               JUCE 8 wrapper: processor, APVTS mapping, IR worker, WebView editor
  web/                UI (HTML/JS, Three.js vendored, no CDN), bundled via juce_add_binary_data
/presets              speaker/mic/material presets (JSON, each with provenance)
/tools                pluginval runner, offline-bounce determinism host, RT-safety harness
/.github/workflows    ci.yml (build + tests + pluginval), release.yml (tag → artifacts)
MODEL.md ARCHITECTURE.md PLAN.md
```

Third-party (all fetched with CMake `FetchContent` at pinned tags/commits, licences recorded in `THIRD_PARTY.md`):

| Library | Use | Licence |
|---|---|---|
| JUCE 8.0.x | plugin only | Starter/Indie/Pro EULA or AGPLv3 (see §7) |
| pocketfft (C++ header) | core FFTs | BSD-3 |
| PFFFT | dsp convolver FFT (SIMD) | BSD-like (FFTPACK) |
| nlohmann/json | config/presets | MIT |
| Eigen 3.4 | small dense LU / eigen-solve in core | MPL-2 |
| Catch2 v3 | tests | BSL-1.0 |
| CLI11 | cabgen args | BSD-3 |
| Three.js (vendored file) | 3D view & plots | MIT |

## 2. Core API

```cpp
namespace bw {
struct RenderSpec { double sampleRate; int irLength; bool trimBulkDelay; Normalization norm; };
struct IrResult {
  std::vector<float> ir;                 // length irLength
  Diagnostics diag;                      // fc, Qtc, front-cavity f, mode list, Z(f), |H|(f), Nfft used, tail residual, timings
  uint64_t configHash;                   // hash of (config, spec) — used by the plugin to know an IR is current
};
class IrEngine {                         // one per worker thread; owns cache layers L0–L4 (MODEL §12)
 public:
  IrResult generate(const CabinetConfig&, const RenderSpec&);
};
}
```

`CabinetConfig` is a plain typed struct (SI units) with nested `Cabinet`, `Mounting`, `Speaker` (full preset data, not a name), `Amp`, `Wiring`, `Mic`, `Output`. It is the only thing the plugin edits. JSON form is versioned (`"schemaVersion": 1`) with an upgrade chain `migrate_v1_to_v2(...)`.

**Constraint enforcement (test 7).** CMake targets are layered: `bw_synth` links only `bw_math`; it cannot include `cavity/`, `waveguide/`, `config/`. The only public entry of `bw_synth` takes a complex spectrum + a scalar delay + options. A configure-time check fails if `bw_synth` sources include any geometry header.

## 3. cabgen CLI

```
cabgen render  cab.json -o out.wav [--rate 48000] [--length 2048] [--format f32|s24] [--no-trim] [--norm none|peak|loudness]
cabgen info    cab.json            # diagnostics: fc, Qtc, modes, front-cavity f, timings
cabgen fit-breakup --speaker spk.json --curve fr.csv --baffle iec|infinite --distance 1 --volts 2.83 -o fitted.json
cabgen bench   cab.json            # regeneration time per cache layer, 100 runs, median/p95
cabgen calibrate measured.wav cab.json   # phase 5
```

## 4. Plugin

### 4.1 Processor

- `AudioProcessorValueTreeState` holds every physical parameter (automatable). Non-scalar state — custom speaker preset data, custom driver positions, A/B snapshots — lives in a child `ValueTree` of the same state, saved with `stateVersion` and migrated on load.
- `ParamMapper`: APVTS snapshot → `CabinetConfig` (unit conversion cm→m etc. happens only here).
- Bus layouts: mono→mono, stereo→stereo (dual mono, the same IR on both channels) and mono→stereo (channel 0 is convolved and copied to both outputs; the IR is one mono response, so this is routing, not a stereo cabinet).

### 4.2 IR worker (never on the audio thread)

```
param change (listener, any thread) ──► atomic<uint64_t> requestedGen++ ; cv.notify
worker thread loop:
   wait until requestedGen != builtGen
   rate-limit: if lastStart < 40 ms ago, sleep the remainder (≤ 25 regenerations/s while dragging)
   snapshot APVTS → CabinetConfig (latest wins; intermediate states are skipped)
   IrEngine::generate(...)                                   (may use a small fixed thread pool, bins partitioned)
   convolver.prepareSlot(ir)  → allocates + FFT-partitions on the worker
   publish slot via SPSC queue (lock-free), builtGen = gen
   post diagnostics to the editor (message thread, async)
```

Retired slots come back to the worker through a second SPSC queue and are freed there: no allocation or free on the audio thread.

### 4.3 Convolution and crossfade (`/dsp`)

Own convolver instead of `juce::dsp::Convolution`, because offline bounces must be bit-identical: JUCE's convolution swaps IRs when its internal background loader finishes, so the swap point in a bounce depends on wall-clock timing. Ours swaps at a block boundary decided by the audio thread.

- **Zero latency:** direct-form FIR head of $B$ taps ($B=128$) + uniformly partitioned overlap-save tail (partition $B$, FFT $2B$, frequency-domain delay line) for taps $B..N$. Reported latency 0. Cost for an 8192-tap IR at 48 kHz ≈ a standard IR loader.
- **Crossfade:** audio thread holds `active` and, during a swap, `incoming` slots; both run and are mixed with an equal-gain linear ramp over 1024 samples (≈ 21 ms @ 48 kHz; correlated signals, so linear is right). A slot arriving mid-fade is held (latest wins) and starts when the current fade ends.
- Each slot is fully pre-allocated for the maximum block size given in `prepareToPlay`.

### 4.4 Sample rate and offline rendering

- `prepareToPlay(rate)`: never waits for the engine (a host stalls while it runs, and a cold build at 96 kHz takes many seconds; pluginval times out at 30 s). If the worker's cache holds the IR for the request it is queued at once; otherwise the request goes to the worker ahead of the build spacing, a running build of another configuration is cancelled (`IrEngine::setCancelFlag`, stops at the next stage boundary), and the wet path is silent until the IR is installed with its fade-in.
- **Offline** (`isNonRealtime()`): at the start of each block, if the parameter generation differs from the installed IR's generation, the audio thread computes the IR synchronously (allowed: non-realtime) and starts the crossfade from this block. Results depend only on the parameter values at block boundaries → deterministic bounces.

### 4.5 UI

JUCE 8 `WebBrowserComponent` with a `ResourceProvider` serving the bundled `web/` assets (no network). Parameters bound with JUCE's `WebSliderRelay` / `WebComboBoxRelay` / `WebToggleButtonRelay` + `WebSliderParameterAttachment` etc., so host automation and UI stay in sync through APVTS. Plot/diagnostic data is pushed as JSON events (≤ 30 Hz). Three.js renders the cabinet (dimensions, drivers, cutouts, mounting, open back, mic with draggable gizmo and the distance reference plane).

Platform notes: Windows uses WebView2 (statically linked loader, `JUCE_USE_WIN_WEBVIEW2_WITH_STATIC_LINKING=1`; the Evergreen runtime ships with Win10/11). Linux requires `libwebkit2gtk-4.1` + GTK3 at runtime (documented in the release notes). **Fallback rule:** if the WebView fails in a major host (crash, no input, black view on Linux in Reaper/Bitwig, or Windows hosts that block WebView2's user-data folder), switch that platform to a native JUCE + OpenGL editor driven by the same diagnostics model, and record why in this file.

### 4.6 Export IR

Button → background render with the current config at a chosen rate (host or 44.1–96 kHz), length 1024–8192, 24-bit or 32-bit float mono WAV, through the core `io/` writer (same bits as `cabgen render`).

## 5. Threading summary

| Thread | Does | Never does |
|---|---|---|
| Audio | convolution, crossfade, slot pickup (SPSC pop), offline synchronous generate | allocate, free, lock, wait (in realtime mode) |
| IR worker | config snapshot, generate, slot prepare, retire old slots | touch audio buffers |
| Message | UI, WebView events, export dialog | heavy compute |

## 6. Build and release

- CMake ≥ 3.25, presets: `dev` (Debug + tests), `release`, `rtsan` (clang, `-fsanitize=realtime`).
- Flags: `-ffp-contract=off`, no fast-math in `/core`; MSVC `/fp:precise`, static CRT (`/MT`) for the release builds so no VC++ redistributable is needed.
- GitHub Actions:
  - `ci.yml` on push/PR: Linux (ubuntu-22.04, gcc 12 + clang), Windows (windows-2022, MSVC) — build, core tests, dsp tests, pluginval strictness 5 (Linux under xvfb), offline-bounce determinism check. macOS build-only job (AU/VST3, unsigned) kept green but not released until requested.
  - `release.yml` on tag `v*`: builds Release, runs tests + pluginval, packages:
    - `Boxwright-<ver>-linux-x86_64.tar.gz`: `Boxwright.vst3/`, `Boxwright` (standalone), `cabgen`, `README-linux.txt` (install path `~/.vst3`, webkit2gtk-4.1 dependency)
    - `Boxwright-<ver>-windows-x64.zip`: `Boxwright.vst3/`, `Boxwright.exe` (standalone), `cabgen.exe`, `README-windows.txt` (`C:\Program Files\Common Files\VST3`)
    - attaches them to a GitHub Release (draft for pre-releases).
  - Ubuntu 22.04 base → glibc 2.35 floor, runs on any current distro.
- Note: the GitHub repo is currently **private**, so release downloads require a GitHub login with access to the repo on each test machine (or `gh release download`).

## 7. Licensing

**Decision (2026-12-07): the whole project, including the JUCE 8 plugin, is released under AGPLv3** (`LICENSE`). Background below.

- **VST3 SDK:** MIT since VST 3.8 (Oct 2025). No separate Steinberg agreement needed; keep the licence notice; the VST logo is optional and has its own trademark rules.
- **JUCE 8** is dual-licensed: AGPLv3, or the JUCE 8 EULA tiers — **Starter** (free, ≤ $20k annual revenue/funding, no splash screen since JUCE 8), **Indie** (≤ $300k, $40/month or $800 perpetual), **Pro** (no limit). Verify the current figures on juce.com before release; they're from the JUCE 8 launch.
  - Releasing closed-source/free for personal testing or small sales: **Starter** applies (individual, under $20k).
  - Releasing the source publicly: **AGPLv3** for the whole plugin is the simplest; the `/core` and `/dsp` libraries don't link JUCE and can carry a permissive licence of your choice.
- **iPlug2** (permissive, zlib-style) also has a WebView UI, but its Linux/VST3 support is still limited and its CMake path is newer and less tested. Linux VST3 is a hard requirement here, so JUCE stays. The JUCE-free core keeps the option open: porting means rewriting only `/plugin`.
