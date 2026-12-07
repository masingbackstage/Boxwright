# Boxwright plugin — parameter and UI bridge contract

Normative for `/plugin` (C++, APVTS + `ParamMapper`) and `/plugin/web` (UI). Both sides use exactly these IDs.
UI units are the units in the table; `ParamMapper` converts to SI (`CabinetConfig`, `core/include/boxwright/config/cabinet_config.hpp`) and is the **only** place that does so. Defaults equal `bw::presets::defaultConfig()` converted to UI units (the plugin asserts this in a unit test).

Parameter version: `stateVersion = 1`. IDs are stable forever; new parameters are appended, never renamed.

## 1. Automatable parameters (APVTS)

Float = `AudioParameterFloat` (range, step 0 unless given). Choice = `AudioParameterChoice` (index order is part of the contract). Bool = `AudioParameterBool`.

| ID | Type | Range / choices | UI unit | Maps to |
|---|---|---|---|---|
| `layout` | Choice | 1x12, 2x12, 4x12, 4x12 oversized, Custom | – | `cabinet.layout` (on change: `defaultCabinetSize` + `applyLayout`, see §3) |
| `width` | Float | 25 – 120 | cm | `cabinet.width` |
| `height` | Float | 25 – 100 | cm | `cabinet.height` |
| `depth` | Float | 15 – 60 | cm | `cabinet.depth` |
| `wallThickness` | Float | 9 – 30 | mm | `cabinet.wallThickness` |
| `baffleThickness` | Float | 9 – 30 | mm | `cabinet.baffleThickness` |
| `backThickness` | Float | 6 – 25 | mm | `cabinet.backThickness` |
| `backType` | Choice | Closed, Open, Half-open | – | `cabinet.backType` |
| `openingHeight` | Float | 2 – 100 | % of internal back height | `cabinet.openingHeight` (width = full internal width; centre at the top of the back, like a typical half-open panel) |
| `liningThickness` | Float | 0 – 50 | mm | `cabinet.liningThickness` |
| `liningCoverage` | Float | 0 – 100 | % | `cabinet.liningCoverage` |
| `fillFraction` | Float | 0 – 100 | % | `cabinet.fillFraction` |
| `grilleCloth` | Bool | | – | `cabinet.grilleCloth` |
| `mounting` | Choice | Front-loaded, Rear-loaded | – | `mounting.mounting` |
| `cutoutDiameter` | Float | 24 – 32 | cm | `mounting.cutoutRadius` (/2) |
| `edgeProfile` | Choice | Square, Chamfer, Roundover | – | `mounting.edgeProfile` |
| `edgeSize` | Float | 0 – 15 | mm | `mounting.edgeSize` |
| `speaker` | Choice | built-in speakers in `presets::builtinSpeakers()` order, then "Custom" | – | `speaker` (whole preset; "Custom" = the preset stored in the state tree, §2) |
| `wiring` | Choice | Auto, Parallel, Series, Series-parallel | – | `wiring.kind` |
| `ampOutputResistance` | Float | 0 – 50, `NormalisableRange::setSkewForCentre(2.0)` (2 Ω at mid travel) | Ω | `amp.outputResistance` |
| `mic` | Choice | built-in mics in `presets::builtinMics()` order | – | `mic.model` |
| `micSpeaker` | Choice | 1, 2, 3, 4 (clamped to the driver count) | – | `mic.speakerIndex` |
| `micOffsetX` | Float | −20 – 20 | cm | `mic.offsetX` |
| `micOffsetY` | Float | −20 – 20 | cm | `mic.offsetY` |
| `micDistance` | Float | 0 – 100 | cm | `mic.distance` |
| `micReference` | Choice | Dust cap, Cone rim, Baffle plane | – | `mic.reference` |
| `micTilt` | Float | 0 – 90 | deg | `mic.tiltDeg` |
| `micTiltAzimuth` | Float | −180 – 180 | deg | `mic.tiltAzimuthDeg` |
| `irLength` | Choice | 1024, 2048, 4096, 8192 | samples | `RenderSpec::irLength` (not part of `CabinetConfig`) |
| `normalization` | Choice | None (physical), Peak, Loudness | – | `output.normalization` |
| `trimDelay` | Bool | | – | `output.trimBulkDelay` |
| `outputGain` | Float | −24 – +24 | dB | post-convolution gain in the processor (not physics; not part of the IR) |
| `mix` | Float | 0 – 100 | % | dry/wet in the processor |
| `bypass` | Bool | | – | host bypass parameter |

Not automatable (state tree only): temperature (°C, default 20), static pressure, model options (`ModelOptions`), custom driver positions (layout Custom), custom speaker preset data, A/B snapshots.

## 2. State

`getStateInformation` writes one XML: the APVTS tree plus child `Extra` with attributes `stateVersion`, `customSpeakerJson` (the full `SpeakerPreset` as JSON via the core `config/json` writer), `customDriversJson`, `environmentJson`, `modelOptionsJson`. Loading an older `stateVersion` runs the migration chain; unknown future versions load what they can and log a warning.

## 3. Layout switching

When `layout` changes (from the UI or host), the processor **does not** silently rewrite `width/height/depth`: the UI offers "use typical size" which sets them via the parameters (so the host sees ordinary parameter changes). Driver placements follow `applyLayout` on the current size. A config that fails `bw::validate` is not generated; the errors go to the UI (`status` event) and the last valid IR stays active.

## 4. UI bridge (JUCE `WebBrowserComponent` ↔ JS)

Parameters are bound with JUCE relays: `WebSliderRelay` for Float, `WebComboBoxRelay` for Choice, `WebToggleButtonRelay` for Bool, all named by the parameter ID. The UI uses JUCE's `juce/index.js` helpers (`getSliderState(id)`, `getComboBoxState(id)`, `getToggleState(id)`), vendored by JUCE into the resource bundle.

Events C++ → JS (`emitEventIfBrowserIsVisible`, JSON payloads, at most 30 per second each):

| Event | Payload |
|---|---|
| `diagnostics` | Phases `ph` in **degrees**; `{ generation, generateMs, fc, Qtc, frontCavityHz, openingResonanceHz, netVolumeL, complianceM3PerPa, bulkDelayMs, nfft, tailResidualDb, truncatedEnergyDb, appliedGainDb, cavityModes:[{nx,ny,nz,f}], coneModesHz:[...], response:[{f,db,ph}], impedance:[{f,ohm,ph}], warnings:[...] }` |
| `ir` | `{ generation, sampleRate, samples:[...] }` (decimated to ≤ 2048 points for display) |
| `geometry` | `{ width, height, depth, wall, baffle, back, backType, openingWidth, openingHeight, openingCenterY, cutoutRadius, mounting, drivers:[{x,y,coneRadius,depth,apexZ}], mic:{x,y,z,axis:[x,y,z]} }` lengths in metres, cabinet frame (MODEL §0); `backType` ∈ `"closed"|"open"|"halfOpen"`, `mounting` ∈ `"front"|"rear"` (names, not indices); `apexZ` = dust-cap apex z (negative: behind the baffle front plane) — for the 3D view |
| `status` | `{ state: "idle"|"generating"|"invalid", errors:[...], speakerName, speakerProvenance, micName, generic:true|false }` |

Native functions JS → C++ (`withNativeFunction`):

| Function | Arguments | Result |
|---|---|---|
| `exportIr` | `{ sampleRate, length, format: "wav24"|"wav32f" }` | opens a save dialog; `{ ok, path, error }` |
| `useTypicalSize` | `{}` | sets width/height/depth parameters from `defaultCabinetSize(layout)` |
| `requestState` | `{}` | re-emits `diagnostics`, `ir`, `geometry`, `status` |
| `setMicPosition` | `{ offsetX, offsetY, distance }` (cm) | sets the three parameters as one gesture (3D gizmo drag) |

The UI must also run in a plain browser (`plugin/web/index.html` served by any static server, e.g. `python3 -m http.server` — ES modules do not load from `file://`) with a mock backend (`mock.js`) that provides the same relays/events with canned data, so it can be developed and screenshotted without a host.

Plugin shell obligations: serve JUCE 8's own `index.js` and `check_native_interop.js` (from `juce_gui_extra/native/javascript/`) at `juce/` next to `index.html`, plus every file under `plugin/web/` except `tests/`, `docs/`, `package.json`.

Note on the default mic (rear-loaded, 2 cm in front of the dust cap): the capsule then sits inside the cutout, behind the baffle front plane. That is the interior case of MODEL §4.2/§8.1 and is intended, not a UI bug.
