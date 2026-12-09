# Boxwright plugin — parameter and UI bridge contract

Normative for `/plugin` (C++, APVTS + `ParamMapper`) and `/plugin/web` (UI). Both sides use exactly these IDs.
UI units are the units in the table; `ParamMapper` converts to SI (`CabinetConfig`, `core/include/boxwright/config/cabinet_config.hpp`) and is the **only** place that does so. Defaults equal `bw::presets::defaultConfig()` converted to UI units (the plugin asserts this in a unit test).

Parameter version: `stateVersion = 4` (version 2 adds the A/B snapshots of §5; version 3 adds the slanted layout and the panel parameters of §1, and the program index of §2; version 4 appends the V30-style speaker to the speaker choice of §1, after Custom). IDs are stable forever; new parameters are appended, never renamed.

## 1. Automatable parameters (APVTS)

Float = `AudioParameterFloat` (range, step 0 unless given). Choice = `AudioParameterChoice` (index order is part of the contract). Bool = `AudioParameterBool`.

| ID | Type | Range / choices | UI unit | Maps to |
|---|---|---|---|---|
| `layout` | Choice | 1x12, 2x12, 4x12, 4x12 oversized, Custom, 4x12 slanted (index 5, appended in version 3) | – | `cabinet.layout` (on change: `defaultCabinetSize` + `applyLayout`, see §3) |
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
| `speaker` | Choice | built-in speakers in `presets::builtinSpeakers()` order, with "Custom" at index 3 and the speakers after the first three appended after it (the V30-style speaker is index 4, from version 4) | – | `speaker` (whole preset; "Custom" = the preset stored in the state tree, §2) |
| `wiring` | Choice | Auto, Parallel, Series, Series-parallel | – | `wiring.kind` |
| `ampOutputResistance` | Float | 0 – 50, `NormalisableRange::setSkewForCentre(2.0)` (2 Ω at mid travel) | Ω | `amp.outputResistance` |
| `mic` | Choice | built-in mics in `presets::builtinMics()` order: dynamic cardioid (57-style), ribbon figure-8, small-diaphragm condenser, large-diaphragm condenser, 421-style dynamic cardioid | – | `mic.model` |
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
| `slantAngle` | Float | 0 – 89.9, default 0 | deg | `cabinet.slantAngleDeg`, sent to the core for layout 4x12 slanted (index 5) only; every other layout gets 0 (see the note below the table) |
| `enablePanels` | Bool | default off | – | `model.enablePanels` (panel vibration, MODEL §9). It overrides `enablePanels` in `modelOptionsJson` (§2) |
| `panelMaterial` | Choice | Birch plywood, Poplar plywood, Medium-density fibreboard (MDF), Pine, solid softwood (the order of `bw::panelMaterials()`), default Birch plywood | – | `cabinet.materialId` |
| `tolex` | Bool | default on | – | `cabinet.tolex` |
| `panelBoundary` | Choice | Simply supported, Clamped, default Simply supported | – | `cabinet.panelBoundary` (MODEL §9.1), used with `enablePanels` |

Choice parameters are stored as indices in the saved state (§2), so appending a choice does not change a saved sound. Host automation and the §5 snapshots store the normalised value instead, which for a choice is the index divided by (count − 1). Appending a choice therefore changes which choice a stored normalised value selects. The `mic` list has five choices; it had three before the large-diaphragm and 421-style mics were appended, so a normalised 1.0 that selected the small-diaphragm condenser (index 2 of 3) now selects the 421-style dynamic (index 4 of 5). Automation and snapshots recorded against three mics are affected. `plugin/web/README.md` lists the decision that is open.

**Slanted layout and panels.** The slant angle is a parameter whatever the layout, so it is saved and automated like the others. The core accepts a nonzero angle only for the slanted layout, so `ParamMapper` sends the angle for that layout and 0 for the others. The page shows the angle control for every layout and says in its help text that only the slanted layout uses it. The slanted layout needs a closed back and no panels. The core refuses the other combinations with a message in `status` (§4): `layout 4x12-slant needs a closed back` and `layout 4x12-slant does not support panels`. The slanted layout and the other layouts share the same mapping, so the slant preset (`generic-4x12-slant-closed`, program 8) reproduces its angle exactly on load. Panel vibration makes regeneration much slower (measured with `cabgen render` at 48 kHz, 4096 samples, mic at 0 cm: 1x12 closed 3 s → 12 s, 4x12 closed 9 s → 98 s), and the page warns about this next to the switch.

Not automatable (state tree only): temperature (°C, default 20), static pressure, model options (`ModelOptions`), custom driver positions (layout Custom), custom speaker preset data, A/B snapshots (§5).

## 2. State

`getStateInformation` writes one XML: the APVTS tree plus child `Extra` with attributes `stateVersion`, `customSpeakerJson` (the full `SpeakerPreset` as JSON via the core `config/json` writer), `customDriversJson`, `environmentJson`, `modelOptionsJson`, and `activeSnapshot` (`A` or `B`; the attribute is absent when no slot is active), and `program` (the 0-based index of the preset last loaded, §4; the attribute is absent when none is loaded). `Extra` also has one child `Snapshot` per filled slot (§5): attributes `slot` (`A` or `B`), `customSpeakerJson`, `customDriversJson`, `environmentJson`, `modelOptionsJson` (the same strings as the main `Extra`), and one child `Param` per snapshot parameter with attributes `id` and `value` (the normalised value as a JSON number, §5). Version 2 added the `Snapshot` children and `activeSnapshot`. Version 1 has neither and loads with both slots empty, with no warning. Version 3 added the `program` attribute and the five parameters of §1 that follow `bypass`. Version 4 added no attribute: the speaker choice gained the V30-style entry after Custom, and a state keeps the index it stored, so it loads the same speaker (§5 for snapshots). A state with no entry for one of those parameters loads it at its default, not at the value it had before the load. A state of version 2 or older has no `program`, so no preset is shown as loaded. A `program` that is not the index of a preset in the list is dropped with a warning. Older builds ignore the entries they do not know, and log a warning for an unknown snapshot parameter. Loading an older `stateVersion` runs the migration chain; unknown future versions load what they can and log a warning.

## 3. Layout switching

When `layout` changes (from the UI or host), the processor **does not** silently rewrite `width/height/depth`: the UI offers "use typical size" which sets them via the parameters (so the host sees ordinary parameter changes). Driver placements follow `applyLayout` on the current size. A config that fails `bw::validate` is not generated; the errors go to the UI (`status` event) and the last valid IR stays active.

## 4. UI bridge (JUCE `WebBrowserComponent` ↔ JS)

Parameters are bound with JUCE relays: `WebSliderRelay` for Float, `WebComboBoxRelay` for Choice, `WebToggleButtonRelay` for Bool, all named by the parameter ID. The UI uses JUCE's `juce/index.js` helpers (`getSliderState(id)`, `getComboBoxState(id)`, `getToggleState(id)`), vendored by JUCE into the resource bundle.

Events C++ → JS (`emitEventIfBrowserIsVisible`, JSON payloads, at most 30 per second each):

| Event | Payload |
|---|---|
| `diagnostics` | Phases `ph` in **degrees**; `{ generation, generateMs, fc, Qtc, frontCavityHz, openingResonanceHz, netVolumeL, complianceM3PerPa, bulkDelayMs, nfft, tailResidualDb, truncatedEnergyDb, appliedGainDb, cavityModes:[{nx,ny,nz,f}], coneModesHz:[...], response:[{f,db,ph}], impedance:[{f,ohm,ph}], warnings:[...] }` |
| `ir` | `{ generation, sampleRate, samples:[...] }` (decimated to ≤ 2048 points for display) |
| `geometry` | `{ width, height, depth, wall, baffle, back, backType, openingWidth, openingHeight, openingCenterY, cutoutRadius, mounting, slantAngle, hingeY, drivers:[{x,y,coneRadius,depth,apexZ,frontZ,tilt}], mic:{x,y,z,axis:[x,y,z]} }` lengths in metres, cabinet frame (MODEL §0); `backType` ∈ `"closed"|"open"|"halfOpen"`, `mounting` ∈ `"front"|"rear"` (names, not indices); `apexZ` = dust-cap apex z (negative: behind the baffle front plane) — for the 3D view. `slantAngle` (degrees) is 0 unless the layout is 4x12 slanted, and `hingeY` (m) is H/2, the height about which the upper front plane tilts. `frontZ` (m) is the z of the driver's front-plane centre, and `tilt` (degrees, toward +y) is the tilt of its axis from the cabinet's z axis; both are 0 on a flat baffle. The page places the driver group at (x, y, frontZ) and tilts it by `tilt`. The mic is in the same frame as the drivers. |
| `status` | `{ state: "idle"|"generating"|"invalid", errors:[...], speakerName, speakerProvenance, micName, generic:true|false }` |
| `snapshots` | `{ active: "A"|"B"|null, filled: { A: bool, B: bool }, differs: bool }`; sent when it changes, and in reply to `requestState` (§5) |
| `presets` | `{ presets: [{ id, name, provenance, note, generic, layout, backType, widthCm, heightCm, depthCm, speakerName }], loaded }`: the programs in order, program 0 the default configuration and then the cabinet presets in `presets::builtinCabinets()` order. `layout` is `1x12`, `2x12`, `4x12`, `4x12-oversized` or `4x12-slant`, `backType` is `closed`, `open` or `halfOpen`, and the sizes are cm to 0.1. `loaded` is the index of the preset last loaded, or -1 when none is (at start-up, and after a state load that holds no program, §2). Sent in reply to `requestState`, after `loadPreset`, and after a state load. |

Native functions JS → C++ (`withNativeFunction`):

| Function | Arguments | Result |
|---|---|---|
| `exportIr` | `{ sampleRate, length, format: "wav24"|"wav32f" }` | opens a save dialog; `{ ok, path, error }` |
| `useTypicalSize` | `{}` | sets width/height/depth parameters from `defaultCabinetSize(layout)` |
| `requestState` | `{}` | re-emits `diagnostics`, `ir`, `geometry`, `status`, `snapshots` |
| `setMicPosition` | `{ offsetX, offsetY, distance }` (cm) | sets the three parameters as one gesture (3D gizmo drag) |
| `storeSnapshot` | `{ slot: "A"\|"B" }` | copies the current settings into the slot and makes it active (§5); `{ ok, slot, error }` |
| `recallSnapshot` | `{ slot: "A"\|"B" }` | applies the slot: its parameters as one gesture each, then its Extra settings (§5); `{ ok, slot, error }`, refused for an empty slot |
| `toggleSnapshot` | `{}` | recalls the other slot (§5); `{ ok, slot, error }`, where `slot` is the slot recalled |
| `loadPreset` | `{ index }`: the 0-based index in the `presets` list | `{ ok, index, error }`. Loads the cabinet group of that preset as one gesture, as a snapshot recall does. The group is the 25 parameters from `layout` to `ampOutputResistance`, then `slantAngle` to `panelBoundary`. The mic and the output are not changed. The environment and model options return to their defaults, and the custom speaker is kept. An index the list does not hold is refused with `Unknown cabinet preset.` |

**Programs.** Program 0 is the default configuration (`presets::defaultConfig()`, "Default (1x12 closed, generic / approximated)"); programs 1 to 8 are the eight built-in cabinet presets in `builtinCabinets()` order, and program 8 is the 4x12 slanted cabinet. `getNumPrograms` is their number, `getProgramName` gives a name, and `setCurrentProgram` loads the program through `loadPreset`. A host also sets the program when it restores a state, so `setCurrentProgram` does nothing for the index already reported; loading it again would undo the restored sound. `getCurrentProgram` is the loaded index, or 0 when none is loaded, which is why program 0 is the default sound and not a cabinet preset: every cabinet preset can be selected from a fresh instance. `changeProgramName` is not supported. The program index is saved in the state as the `program` attribute (§2), so a restored state reports the program it was loaded from. A state with none reports program 0, and the `presets` event reports `loaded` as -1.

The UI must also run in a plain browser (`plugin/web/index.html` served by any static server, e.g. `python3 -m http.server` — ES modules do not load from `file://`) with a mock backend (`mock.js`) that provides the same relays/events with canned data, so it can be developed and screenshotted without a host.

Plugin shell obligations: serve JUCE 8's own `index.js` and `check_native_interop.js` (from `juce_gui_extra/native/javascript/`) at `juce/` next to `index.html`, plus every file under `plugin/web/` except `tests/`, `docs/`, `package.json`.

Note on the default mic (rear-loaded, 2 cm in front of the dust cap): the capsule then sits inside the cutout, behind the baffle front plane. That is the interior case of MODEL §4.2/§8.1 and is intended, not a UI bug.

## 5. A/B snapshots

Two slots, A and B, each hold one snapshot of the sound. The host keeps both, saves them in the state (§2), and tells the page what they hold through the `snapshots` event (§4). The page keeps no copy of its own.

**What a snapshot holds.** The 36 parameters of §1 that shape the IR, stored as normalised values (0–1, the host's scale: the APVTS normalised value, `getValue()`; a choice as index ÷ (count − 1); a toggle as 0 or 1). It also holds the four Extra settings of §2 (`customSpeakerJson`, `customDriversJson`, `environmentJson`, `modelOptionsJson`) as the same strings. The three parameters left out are output and monitoring controls, not part of the IR:

| Parameter | Why it is not in a snapshot |
|---|---|
| `mix` | dry/wet in the processor (§1), not part of the IR |
| `outputGain` | post-convolution gain in the processor (§1), not part of the IR |
| `bypass` | host bypass (§1), not a sound setting |

**Operations.** All of them run on the message thread. The audio thread never reads the slots, and nothing on the audio path allocates, frees or locks because of them.

- *Store* (`storeSnapshot`) copies the current settings into the slot and makes the slot active. It builds nothing and changes no parameter.
- *Recall* (`recallSnapshot`) sets each of the 36 parameters to its stored value, one gesture per parameter as `setMicPosition` does, then sets the four Extra settings to the stored ones, through the same fields a state load sets, so the engine configuration follows them. The slot becomes active. The whole change makes one IR request, so the worker coalesces it into one build; a recall that changes nothing makes no request. An empty slot is refused.
- *Toggle* (`toggleSnapshot`) recalls the other slot: with A active, B; with B active, A; with none active, A if A holds a snapshot or if neither does, and B otherwise. An empty target is refused.

Only *store* writes a slot, so *recall* and *toggle* never store anything. They do not store the edits they replace either: changes made since the active slot was stored are discarded. `differs` tells the page when that is the case.

Replies are `{ ok, slot, error }`. `slot` names the slot the operation was for (the slot recalled, for a toggle), and `error` is empty when `ok` is true. A slot name other than `A` or `B` is refused with `ok` false, an empty `slot` and the error `Unknown snapshot slot.`

**Differs.** `differs` is true when a slot is active and the current settings do not match it. When no slot is active, `differs` is false. A parameter matches when its normalised value is within 1e-5 of the stored one, because the host stores 32-bit floats and a recall can land one rounding step away. The Extra settings match only when their strings are identical. Changing a parameter after a store or recall makes `differs` true, and it clears when the settings match again or when another store, recall or toggle makes a slot active.

**Persistence.** Snapshots are saved in the state as described in §2. Each value is written as a JSON number: the 32-bit float widened to a double and written in the shortest text that reads back as that double. Reading it gives back the same float, exactly. The text does not depend on the locale.

**Loading.** Unknown or corrupt snapshot data does not stop a load. The rest loads, and each problem is logged as a warning with the `Boxwright: ` prefix:
- an unknown slot name: that snapshot is ignored;
- a slot given twice: the first is kept;
- an unknown parameter ID, or one this section leaves out (`mix`, `outputGain`, `bypass`): ignored;
- a parameter given twice in one snapshot: the first is kept;
- a value that is not a number (not JSON, or not a JSON number): the default is used;
- a value outside 0–1: clamped;
- a parameter missing from a snapshot: the default is used. A version 2 bank is not reported for the five version 3 parameters (§1), which keep their defaults, and a version 3 bank missing one of them is reported once, with the count;
- a version 2 bank's `layout` value, stored as index ÷ 4, is converted to index ÷ 5 so that the same layout is recalled (see *Choices after an append*);
- a version 3 bank's `speaker` value, stored as index ÷ 3, is converted to index ÷ 4 so that the same speaker is recalled (see *Choices after an append*);
- an Extra string that the Extra parser reports errors for: kept as it is, and logged;
- an `activeSnapshot` that does not name a filled slot: no slot is active.

A state with `stateVersion` 0 or 1 has no snapshots. Both slots load empty, with no warning.

**Page.** The panel shows each slot as `empty`, `stored`, `active`, or `changed` (the active slot whose settings have moved). It sends the three natives and redraws from the `snapshots` event, not from the replies. The mock (`plugin/web/mock.js`) follows these rules with normalised values, but it has no Extra settings, so its snapshots hold the 36 parameters only.

**Choices after an append.** A choice is stored as its normalised value, index ÷ (count − 1). Appending a choice makes a stored value select a different one: a snapshot that held a normalised 1.0 for `mic` (the small-diaphragm condenser, index 2 of 3, before the mic list grew to five) now recalls the 421-style dynamic (index 4 of 5). Version 3 appended the slanted layout to `layout`, so its scale changed from index ÷ 4 to index ÷ 5. Loading a version 2 bank converts its `layout` values (see *Loading*), so a stored layout is recalled unchanged. The Extra settings and the state's own indices (§2) are not affected. Version 4 appended the V30-style speaker after Custom. Custom keeps index 3, so a saved state (which stores the index itself, §2) names the same speaker after the append. The speaker's scale changed from index ÷ 3 to index ÷ 4 (four to five choices), so loading a version 3 bank converts its `speaker` values. Host automation records normalised values and is not converted: an automated speaker value recorded before version 4 selects a different speaker afterwards (a value of 1.0, Custom before, now selects the V30-style speaker). Whether snapshots should store indices instead, with a `stateVersion` bump, is an open decision; see `plugin/web/README.md`.
