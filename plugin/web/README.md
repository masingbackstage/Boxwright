# Boxwright plugin UI (`plugin/web`)

The front end of the Boxwright plugin. It is a static HTML, CSS and ES-module UI that runs in the plugin's JUCE 8 WebView, and in a plain browser against a mock backend. There is no build step, and the page makes no network requests at run time. Three.js 0.170.0 is vendored in `vendor/three/`.

## Run in a browser (mock backend)

```sh
cd plugin/web
python3 -m http.server 8000
# open http://localhost:8000/
```

Chromium does not load ES modules from `file://` (it blocks them as cross-origin requests), so opening `index.html` from disk shows a banner and no controls are bound. PARAMS.md §4 expects the page to open from disk; this is a deviation, listed under open issues.

With no host present, the page uses `mock.js`, and the top bar shows **MOCK BACKEND**. The mock's diagnostics, IR and geometry are canned. They are illustrative only: the mock computes no acoustics.

## Files

| File | Role |
|---|---|
| `index.html`, `style.css` | Layout and the dark theme (colours are tokens on `:root`). |
| `main.js` | Boot: the bridge, the panels, the host events, then `requestState`. |
| `bridge.js` | The only host-facing module (see the mapping below). |
| `mock.js` | The mock backend, used when there is no host. |
| `params.js` | The 34 automatable parameters (PARAMS.md §1): IDs, types, ranges, choices, units, defaults. |
| `mapping.js` | Pure helpers: value mapping, formatting, input parsing, gizmo geometry. No DOM, so Node can test it. |
| `snapshot-model.js` | Pure rules for the A/B snapshots (PARAMS.md §5): the slot states, the toggle target, the difference test and the panel text. No DOM. |
| `snapshots.js` | The A/B panel: the store, recall and toggle buttons, the slot states, and the status and error lines. |
| `controls.js`, `dom.js` | The controls, in six groups (Cabinet, Back / lining, Mounting, Speaker, Mic, Output), bound to the bridge's states. Each validation message is shown under the control it concerns. |
| `presets-panel.js` | The cabinet preset list: the `presets` event, the `loadPreset` native and the failure line. |
| `view-model.js` | Pure helpers for the page's text: which control a validation message concerns, how it reads, the build line, and the preset summary and list. No DOM. |
| `mock-presets.js` | The mock's cabinet presets. Generated from `presets/cabinets/` by `plugin/tools/gen_mock_presets.py`; do not edit by hand. |
| `plots.js` | Canvas 2D plots: Response, Impedance, IR. |
| `view3d.js` | The Three.js cabinet and the microphone gizmo. |
| `diagnostics.js` | The status line, the "generic / approximated" badge and the diagnostics numbers. |
| `export.js` | The Export IR section (`exportIr`). |
| `vendor/three/` | Three.js 0.170.0 (MIT). See `PROVENANCE.md` there. |
| `tests/` | `mapping.test.mjs`, `params-contract.test.mjs`, `preset-contract.test.mjs`, `snapshots.test.mjs` and `view-model.test.mjs` (Node), `ui-smoke.mjs` (browser). |
| `docs/` | Screenshots from the browser check. |

## Bridge to JUCE

`bridge.js` imports `./juce/index.js` when `window.__JUCE__` exists. Otherwise it imports `mock.js`. Both expose the same API, so the panels do not know which one they use. The mock's state objects (`MockSliderState`, `MockComboBoxState`, `MockToggleState`) use the method names of JUCE's helper objects in `juce/index.js`.

| UI (`bridge.js`) | JUCE (PARAMS.md §4) |
|---|---|
| `getSliderState(id)` for Float | `WebSliderRelay` named `id` |
| `getComboBoxState(id)` for Choice | `WebComboBoxRelay` named `id` |
| `getToggleState(id)` for Bool | `WebToggleButtonRelay` named `id` |
| events `diagnostics`, `ir`, `geometry`, `status`, `presets`, `snapshots` | `backend.addEventListener(name)`; C++ `emitEventIfBrowserIsVisible`, JSON payloads |
| native functions `exportIr`, `useTypicalSize`, `requestState`, `setMicPosition`, `storeSnapshot`, `recallSnapshot`, `toggleSnapshot`, `loadPreset` | `getNativeFunction(name)`; C++ `withNativeFunction` |

The shell must:
- serve `juce/index.js` at `./juce/index.js`, and `juce/check_native_interop.js` beside it (`index.js` imports it);
- register the native functions with the arguments and results given in PARAMS.md §4;
- name the parameter relays by the IDs in PARAMS.md §1.

The JUCE branch of `bridge.js` has not been run, because there is no host here. Its imports were checked by reading JUCE 8.0.7's `juce/index.js` (from a JUCE checkout on this machine, not from this repository): `getSliderState`, `getComboBoxState`, `getToggleState` and `getNativeFunction` are exported there, and `index.js` imports `./check_native_interop.js`. The listener token `[eventId, id]` and `removeEventListener` were checked in JUCE's `juce_WebBrowserComponent.cpp`.

## Layout

The 3D view is top left, the plots are below it, and the controls scroll on the right, with the Export IR section at the foot of that column. The diagnostics panel is collapsed by default. Its summary line still shows the status and the "generic / approximated" badge. In headless Chromium the page does not scroll at 1100 × 720 (3D view 752 × 337 px) or at the 900 × 600 minimum (3D view 552 × 263 px). The smoke run covers 1100 × 720 only; the minimum size was checked separately.

## 3D view and microphone

- Drag the capsule to move the microphone in the baffle plane. The offsets sent are in cm from the selected cone centre (`micOffsetX`, `micOffsetY`).
- Drag the amber handle, or hold Shift and drag the capsule, to change the distance (`micDistance`).
- A drag sends `setMicPosition({ offsetX, offsetY, distance })` at most once per 33 ms, and once more on release. The local position is kept until the host echoes a new geometry.
- On empty canvas the camera orbits (OrbitControls). The gizmo's grab runs first, in the capture phase, so a grab never starts an orbit.

## Verification

Run in `plugin/web`:

```sh
npm test
# node --test: 67 tests. The mapping helpers, the PARAMS.md contract, the cabinet presets against their JSON files,
# the snapshot rules and the view-model helpers

PLAYWRIGHT_CORE=/path/to/playwright-core/index.mjs CHROME_PATH=/path/to/chrome npm run smoke -- <outDir>
# headless Chromium with software WebGL 2: 11 browser checks; writes main-view.png,
# half-open-4x12-mic-moved.png and ui-smoke-report.json to <outDir>; exit 1 on any failure
```

The browser checks cover: all 34 parameters bound; the mock label; the 3D view and the plot drawing pixels; diagnostics populated at start-up; a slider drag changing the mock's state; a gizmo plane drag sending `setMicPosition` in cm, consistent with the geometry; the distance handle; the 4×12 layout reported invalid at the default size and valid after "Use typical size"; the half-open configuration regenerating; and no console errors or warnings.

The smoke checks do not cover the snapshot panel or the preset list. The snapshot rules and the panel's text are covered by `tests/snapshots.test.mjs`, and the mock's snapshot behaviour is covered there too. The preset data is checked against `presets/cabinets/` by `tests/preset-contract.test.mjs`, and the validation wording and the build line by `tests/view-model.test.mjs`.

To regenerate `mock-presets.js` after a change to a cabinet JSON file, run `python3 -I plugin/tools/gen_mock_presets.py . plugin/web/mock-presets.js` from the repository root, then `npm test`.

ES2020 syntax was checked with acorn (`ecmaVersion: 2020`) on every module and test. That check script is not in the repository.

## Not verified

- WebKitGTK 4.1 (Linux), WebView2 (Windows) and WKWebView (macOS). Only headless Chromium was run.
- The JUCE branch of `bridge.js` (there is no host).
- The snapshot panel inside a real WebView, and the three snapshot natives through the host. The C++ tests cover the processor side only (`plugin/tests`, tagged `[snapshot]`).
- Acoustic results. The mock computes none.
- The preset list, the validation list and the build line in a browser. ui-smoke was not run after they changed; their logic is covered by the Node tests.
- `loadPreset` and the `presets` event through the host. The C++ tests (`plugin/tests/test_presets.cpp`, tagged `[plugin][preset]`) cover the processor side.

## Open issues

1. **`ampOutputResistance` skew (PARAMS.md §1 conflict).** PARAMS.md says "0 – 50, skew so 0.1–2 is half the travel". A power skew over 0–50 cannot do that: with skew 0.2, which `params.js` uses, 0.1–2 covers about 24% of the travel, and no skew gets above about 25%. The UI reads start, end and skew from the host, so it cannot follow a custom mapping. Needs a decision on the host side (a different mapping, or a different sentence). The contract test checks only the min and max.
2. **Default position of the microphone.** The default is rear-loaded, with the dust-cap reference and `micDistance` 2 cm. In the mock's default geometry the capsule sits behind the baffle, at z = −0.05 m, inside the box. The gizmo still grabs it through the cone. The defaults are unchanged; whether they should change is a C++ question.
3. **Opening position.** PARAMS.md §1 places the opening at the top centre of the back. The geometry payload has no opening position, so the view hangs the opening from the top edge across the full internal width.
4. **Display constants in the 3D view.** The payload has no cone positions, so cones are drawn at a display depth. The gasket (6 mm), dust dome (12 mm), neck radius (38 mm) and flange ratio (1.12) are display constants, not model values.
5. **Unpinned payload types.** PARAMS.md does not fix the types of `mounting` and `backType` in the geometry payload. Both names and zero-based indices are accepted; the mock sends names.
6. **Phase unit.** The `ph` fields are read as degrees. PARAMS.md does not say.
7. **`file://`.** ES modules do not load from disk in Chromium. The banner says so and the page must be served. This departs from PARAMS.md §4.
8. **Three.js version.** 0.170.0 is vendored; 0.187.0 has no self-contained minified build (see `vendor/three/PROVENANCE.md`).
9. **WebGL 2.** The 3D view needs it. Without it, the view shows a note and the plots and controls still work.
10. **Mock stand-ins.** The mock's `exportIr` returns a mock path and writes nothing. Its `useTypicalSize` uses its own size table; the host uses `defaultCabinetSize(layout)`. Its speaker and microphone names are the host's (`tests/params-contract.test.mjs` checks them against the preset files), but its computed values are canned.
11. **Screenshot scale.** In `docs/half-open-4x12-mic-moved.png` the moved capsule is small in the frame, so the gizmo is hard to see at that scale.
12. **Snapshots in the mock.** The mock's A/B snapshots hold the 31 sound parameters only, not the four Extra settings, so a recall in the mock does not change the environment or the model options. The host does both (PARAMS.md §5).
13. **Snapshots and automation after an append (PARAMS.md §1, §5).** A choice is stored as index ÷ (count − 1) in snapshots and in host automation. The mic list grew from three to five, so a stored normalised 1.0 (the small-diaphragm condenser) now selects the 421-style dynamic. Saved state keeps indices and is not affected. Decision needed: store choice indices in snapshots (a `stateVersion` bump with a migration), or accept and document the shift.
14. **Program index (PARAMS.md §4, Programs).** `getCurrentProgram` returns 0 for "none", so a host cannot select preset 0 before a preset is loaded, or after a state load. The loaded index is not saved in the state. Decision needed: what `getCurrentProgram` reports for none, and whether to save the loaded index.
15. **Mock cutout rules (validation).** The mock's two cutout checks are not the host's. The mock wants 1 cm of material inside every edge and 1 cm more than 2 × radius between drivers; the host (`core/src/config/layouts.cpp`) wants `wallThickness` to every edge and 2 × radius between centres. The mock's wording for these two cases differs from the host's too. Not changed here, because ui-smoke, which depends on them, has not been run.
16. **Mock `loadPreset` scope.** The mock's `loadPreset` sets the cabinet group only. The host also clears the environment and model options (`BoxwrightProcessor::loadPreset`). The mock holds neither (item 12).
17. **Validation wording.** `readableError` labels field paths and converts only `(got N m)` values to mm or cm. Metre values elsewhere stay in SI, for example `internal width W - 2*wallThickness = 0.010 m must exceed 0.02 m` and the cutout messages (`radius 0.141 m`).
18. **Preset sources.** The 4×12 oversized preset has no listing: its size is the layout default (800 × 820 × 380 mm), a placeholder. The back type of the two 1×12 cabinets and of the 2×12 half-open combo is assumed. See `presets/cabinets/README.md`.
19. **Screenshots.** The files in `docs/` predate the preset list and the validation list, and were not regenerated.
