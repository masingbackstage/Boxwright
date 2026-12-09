// mock.js: browser-only stand-in for the plugin host. Used when window.__JUCE__ is absent.
//
// It implements the same objects as JUCE's juce/index.js (SliderState, ComboBoxState, ToggleState,
// ListenerList, backend addEventListener tokens, native functions returning Promises) and the same
// asynchronous start-up handshake, so the UI is exercised the way it runs in the plugin.
//
// Everything numeric here is CANNED DISPLAY DATA for development and screenshots. Nothing in the UI
// computes acoustics; this file is the only place that synthesises curves, and it says so in the
// payloads' provenance ("mock"). The payload shapes follow plugin/PARAMS.md §4 exactly.

import { PARAMS, PARAM_BY_ID, MOCK_TYPICAL_SIZE_CM } from "./params.js";
import {
  clamp,
  driverFrame,
  frameDirection,
  framePoint,
  normalisedToScaled,
  scaledToNormalised,
  slantedFront,
} from "./mapping.js";
import { SNAPSHOT_EXCLUDED_IDS, SNAPSHOT_SLOTS, soundDiffers, toggleTarget } from "./snapshot-model.js";
import { MOCK_PRESETS } from "./mock-presets.js";

// ---------------------------------------------------------------- JUCE-shaped objects ---------------
class ListenerList {
  constructor() {
    this.listeners = new Map();
    this.nextId = 0;
  }
  addListener(fn) {
    const id = this.nextId++;
    this.listeners.set(id, fn);
    return id;
  }
  removeListener(id) {
    this.listeners.delete(id);
  }
  callListeners(payload) {
    for (const fn of [...this.listeners.values()]) fn(payload);
  }
}

// Mirrors SliderState in juce/index.js: scaled value stored locally, normalised via `properties`.
class MockSliderState {
  constructor(backend, name) {
    this.backend = backend;
    this.name = name;
    this.identifier = "__juce__slider" + name;
    this.scaledValue = 0;
    this.properties = { start: 0, end: 1, skew: 1, name: "", label: "", numSteps: 100, interval: 0, parameterIndex: -1 };
    this.valueChangedEvent = new ListenerList();
    this.propertiesChangedEvent = new ListenerList();
  }
  getScaledValue() {
    return this.scaledValue;
  }
  getNormalisedValue() {
    return scaledToNormalised(this.scaledValue, this.properties);
  }
  setNormalisedValue(newValue) {
    this.scaledValue = normalisedToScaled(newValue, this.properties);
    this.backend.hostSet(this.name, this.scaledValue);
  }
  sliderDragStarted() {
    this.backend.log.push({ call: "sliderDragStarted", id: this.name });
  }
  sliderDragEnded() {
    this.backend.log.push({ call: "sliderDragEnded", id: this.name });
  }
}

// Mirrors ComboBoxState: the value is normalised (index / (choices − 1)) as in juce/index.js.
class MockComboBoxState {
  constructor(backend, name) {
    this.backend = backend;
    this.name = name;
    this.identifier = "__juce__comboBox" + name;
    this.value = 0.0;
    this.properties = { name: "", parameterIndex: -1, choices: [] };
    this.valueChangedEvent = new ListenerList();
    this.propertiesChangedEvent = new ListenerList();
  }
  getChoiceIndex() {
    return Math.round(this.value * (this.properties.choices.length - 1));
  }
  setChoiceIndex(index) {
    const n = this.properties.choices.length;
    this.value = n > 1 ? index / (n - 1) : 0.0;
    this.backend.hostSet(this.name, index);
  }
}

// Mirrors ToggleState.
class MockToggleState {
  constructor(backend, name) {
    this.backend = backend;
    this.name = name;
    this.identifier = "__juce__toggle" + name;
    this.value = false;
    this.properties = { name: "", parameterIndex: -1 };
    this.valueChangedEvent = new ListenerList();
    this.propertiesChangedEvent = new ListenerList();
  }
  getValue() {
    return this.value;
  }
  setValue(newValue) {
    this.value = !!newValue;
    this.backend.hostSet(this.name, this.value);
  }
}

// ---------------------------------------------------------------- canned physics-shaped data (mock only)
const C_AIR = 343; // m/s, display constant
const RHO_C2 = 1.2 * C_AIR * C_AIR; // Pa per m³ scale for compliance
const GASKET = 0.006; // t_g, display
const DUST_DOME = 0.012; // display
const CONE_DEPTH = 0.058; // h_c, generic 12" preset (ConeGeometry::depth)
const CONE_RADIUS = 0.123; // generic 12" outer radius (ConeGeometry::outerRadius)
const DRIVER_SPACING = 0.31; // layouts: 0.31 m centre spacing
const TRAVEL_FS = 80; // generic 12" f_s, Hz
const TS = { Re: 6.2, Le: 0.25e-3, Bl: 13.3, Mms: 0.0285, Cms: 1.38872e-4, Rms: 2.0, Vas: 0.056 };

// The host's layoutName() and backTypeName() strings (plugin/src/EventPayloads.cpp). Speaker and mic names come from params.js.
// Indexed by the layout choice (PARAMS.md §1); index 4 is Custom, and index 5 is the slanted 4x12 (appended in version 3).
const LAYOUT_NAMES = ["1x12", "2x12", "4x12", "4x12-oversized", "custom", "4x12-slant"];
const SLANT_LAYOUT = "4x12 slanted"; // the layout choice's label in params.js, the one that takes a slant angle
const BACK_NAMES = ["closed", "open", "halfOpen"];

function complex(re, im) {
  return { re, im };
}
function cdiv(a, b) {
  const d = b.re * b.re + b.im * b.im;
  return complex((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
}
function cmul(a, b) {
  return complex(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
function cadd(a, b) {
  return complex(a.re + b.re, a.im + b.im);
}

function logSpace(lo, hi, n) {
  const out = [];
  for (let i = 0; i < n; i++) out.push(lo * Math.pow(hi / lo, i / (n - 1)));
  return out;
}

// The slot a snapshot native was called with ({ slot: "A" | "B" }), or null for anything else.
function slotArgument(args) {
  const slot = args && typeof args === "object" ? args.slot : undefined;
  return SNAPSHOT_SLOTS.includes(slot) ? slot : null;
}

// ---------------------------------------------------------------- the mock backend -------------------
export function createMockBackend() {
  const states = { sliders: new Map(), combos: new Map(), toggles: new Map() };
  const listeners = new Map(); // eventId → ListenerList
  const model = {};
  const log = [];
  // What the mirrored JUCE state objects call: the host side of the mock (their log and their writes).
  const host = { log, hostSet };
  let generation = 0;
  let lastDiagnostics = null;
  let lastIr = null;
  let regenTimer = 0;
  let pendingGenTimer = 0;
  let lastStatusState = "idle";
  // A/B snapshots (PARAMS.md §5, the section below). The bank holds normalised values, as the host's does.
  const snapshotIds = PARAMS.map((spec) => spec.id).filter((id) => !SNAPSHOT_EXCLUDED_IDS.includes(id));
  const bank = { active: null, slots: { A: null, B: null } };
  let lastSnapshotJson = "";
  let loadedPreset = null; // the preset last loaded; null until one is (the host reports -1, PARAMS.md §4)

  for (const spec of PARAMS) {
    if (spec.type === "float") model[spec.id] = spec.def;
    else if (spec.type === "choice") model[spec.id] = spec.def;
    else model[spec.id] = !!spec.def;
  }

  // ------------------------------------------------ host side: dispatch and state updates
  function dispatch(eventId, payload) {
    const list = listeners.get(eventId);
    if (list) list.callListeners(payload);
  }
  function emit(eventId, payload) {
    setTimeout(() => dispatch(eventId, payload), 0);
  }

  function choicesOf(spec) {
    return spec.choices ?? spec.mockChoices ?? [];
  }

  function propertiesFor(spec) {
    if (spec.type === "float") {
      return { start: spec.min, end: spec.max, skew: spec.skew ?? 1, name: spec.label, label: spec.unit ?? "", numSteps: 101, interval: 0, parameterIndex: PARAMS.indexOf(spec) };
    }
    if (spec.type === "choice") {
      return { name: spec.label, parameterIndex: PARAMS.indexOf(spec), choices: choicesOf(spec).slice() };
    }
    return { name: spec.label, parameterIndex: PARAMS.indexOf(spec) };
  }

  // Current host value → what the JS state should hold (normalised values are derived by the state).
  function refreshState(id) {
    const spec = PARAM_BY_ID.get(id);
    if (!spec) return;
    if (spec.type === "float" && states.sliders.has(id)) {
      const s = states.sliders.get(id);
      s.scaledValue = model[id];
      s.valueChangedEvent.callListeners();
    } else if (spec.type === "choice" && states.combos.has(id)) {
      const s = states.combos.get(id);
      const n = s.properties.choices.length;
      s.value = n > 1 ? model[id] / (n - 1) : 0;
      s.valueChangedEvent.callListeners();
    } else if (spec.type === "bool" && states.toggles.has(id)) {
      const s = states.toggles.get(id);
      s.value = model[id];
      s.valueChangedEvent.callListeners();
    }
  }

  // Sets a parameter in the mock's model, clamped to its range, with no echo and no event.
  function assign(id, value) {
    const spec = PARAM_BY_ID.get(id);
    if (!spec) return;
    if (spec.type === "float") model[id] = clamp(Number(value), spec.min, spec.max);
    else if (spec.type === "choice") model[id] = clamp(Math.round(Number(value)), 0, choicesOf(spec).length - 1);
    else model[id] = !!value;
  }

  // Host-side setter used by the UI (through states) and by native functions. Clamps to the range.
  function hostSet(id, value) {
    assign(id, value);
    // Echo to the JS states asynchronously, like the host's valueChanged after an APVTS change.
    setTimeout(() => refreshState(id), 0);
    onModelChanged(id);
    emitSnapshots();
  }

  function initialUpdate(id) {
    const spec = PARAM_BY_ID.get(id);
    if (!spec) return;
    if (spec.type === "float") {
      const s = states.sliders.get(id);
      s.properties = propertiesFor(spec);
      s.propertiesChangedEvent.callListeners();
      s.scaledValue = model[id];
      s.valueChangedEvent.callListeners();
    } else if (spec.type === "choice") {
      const s = states.combos.get(id);
      s.properties = propertiesFor(spec);
      s.propertiesChangedEvent.callListeners();
      const n = s.properties.choices.length;
      s.value = n > 1 ? model[id] / (n - 1) : 0;
      s.valueChangedEvent.callListeners();
    } else {
      const s = states.toggles.get(id);
      s.properties = propertiesFor(spec);
      s.propertiesChangedEvent.callListeners();
      s.value = model[id];
      s.valueChangedEvent.callListeners();
    }
  }

  function ensureState(id) {
    const spec = PARAM_BY_ID.get(id);
    if (!spec) throw new Error(`unknown parameter ${id}`);
    if (spec.type === "float") {
      if (!states.sliders.has(id)) {
        states.sliders.set(id, new MockSliderState(host, id));
        setTimeout(() => initialUpdate(id), 0); // the host answers requestInitialUpdate asynchronously
      }
      return states.sliders.get(id);
    }
    if (spec.type === "choice") {
      if (!states.combos.has(id)) {
        states.combos.set(id, new MockComboBoxState(host, id));
        setTimeout(() => initialUpdate(id), 0);
      }
      return states.combos.get(id);
    }
    if (!states.toggles.has(id)) {
      states.toggles.set(id, new MockToggleState(host, id));
      setTimeout(() => initialUpdate(id), 0);
    }
    return states.toggles.get(id);
  }

  // ------------------------------------------------ geometry-affecting changes
  const GEOMETRY_IDS = new Set([
    "layout", "width", "height", "depth", "wallThickness", "baffleThickness", "backThickness", "backType",
    "openingHeight", "cutoutDiameter", "mounting", "micSpeaker", "micOffsetX", "micOffsetY", "micDistance",
    "micReference", "micTilt", "micTiltAzimuth", "slantAngle",
  ]);

  function onModelChanged(id) {
    if (GEOMETRY_IDS.has(id)) emit("geometry", geometryPayload());
    // Debounce regeneration: a drag produces many changes, one regeneration at the end (≤ 4 per second).
    clearTimeout(regenTimer);
    regenTimer = setTimeout(regenerate, 250);
  }

  // ------------------------------------------------ derived payloads (canned)
  function layoutCount(layout) {
    return { "1x12": 1, "2x12": 2, "4x12": 4, "4x12 oversized": 4, "4x12 slanted": 4, Custom: 1 }[layout] ?? 1;
  }

  function driverCentres(layout, W, H) {
    const s = DRIVER_SPACING;
    switch (layoutCount(layout)) {
      case 2:
        return [[W / 2 - s / 2, H / 2], [W / 2 + s / 2, H / 2]];
      case 4:
        return [[W / 2 - s / 2, H / 2 + s / 2], [W / 2 + s / 2, H / 2 + s / 2], [W / 2 - s / 2, H / 2 - s / 2], [W / 2 + s / 2, H / 2 - s / 2]];
      default:
        return [[W / 2, H / 2]];
    }
  }

  function dims() {
    const layout = choicesOf(PARAM_BY_ID.get("layout"))[model.layout];
    const W = model.width / 100, H = model.height / 100, D = model.depth / 100;
    const tw = model.wallThickness / 1000, tb = model.baffleThickness / 1000, tback = model.backThickness / 1000;
    const cutoutR = model.cutoutDiameter / 200;
    const rear = model.mounting === 1;
    const rimZ = rear ? -(tb + GASKET) : GASKET;
    // The host sends the slant angle for the slanted layout only (PARAMS.md §1), so the other layouts have 0 here.
    // Drivers above the hinge (H/2) sit in the tilted front plane, by the rule in EventPayloads.cpp (slantedFront).
    const slantDeg = layout === SLANT_LAYOUT ? model.slantAngle : 0;
    const hingeY = H / 2;
    const drivers = driverCentres(layout, W, H).map(([x, y]) => {
      const front = slantedFront({ y, hingeY, slantDeg });
      return { x, y, coneRadius: CONE_RADIUS, depth: CONE_DEPTH, frontZ: front.frontZ, tilt: front.tilt };
    });
    return { layout, W, H, D, tw, tb, tback, cutoutR, rear, rimZ, drivers, slantDeg, hingeY };
  }

  function geometryPayload() {
    const d = dims();
    const k = clamp(Math.round(model.micSpeaker), 0, d.drivers.length - 1);
    const drv = d.drivers[k];
    const ox = model.micOffsetX / 100, oy = model.micOffsetY / 100;
    const apex = d.rimZ - CONE_DEPTH + DUST_DOME;
    const refZ = [apex, d.rimZ, 0][model.micReference] ?? apex;
    // The microphone is built in its driver's front plane, as the host builds it (EventPayloads.cpp, geometryPayload): the
    // offsets and the distance are in that frame, and the result is mapped to the cabinet frame. On a flat baffle the frame
    // is the identity, so the position is (drv.x + ox, drv.y + oy, refZ + distance).
    const frame = driverFrame(drv);
    // Tilt: 0 = axis along the driver's axis (toward the baffle); azimuth 0 = tilted toward the cone centre.
    const theta = (model.micTilt * Math.PI) / 180;
    const phi = (model.micTiltAzimuth * Math.PI) / 180;
    const len = Math.hypot(ox, oy);
    // With no offset there is no direction toward the cone centre; the host leans toward -x then (core/src/mic/mic.cpp, computePose).
    const ux = len > 0 ? -ox / len : -1, uy = len > 0 ? -oy / len : 0;
    const rx = Math.cos(phi) * ux - Math.sin(phi) * uy;
    const ry = Math.sin(phi) * ux + Math.cos(phi) * uy;
    const localAxis = [Math.sin(theta) * rx, Math.sin(theta) * ry, -Math.cos(theta)];
    const position = framePoint(frame, [ox, oy, refZ + model.micDistance / 100]);
    const axis = frameDirection(frame, localAxis);
    return {
      width: d.W, height: d.H, depth: d.D, wall: d.tw, baffle: d.tb, back: d.tback,
      backType: choicesOf(PARAM_BY_ID.get("backType"))[model.backType],
      openingHeight: (model.openingHeight / 100) * (d.H - 2 * d.tw),
      cutoutRadius: d.cutoutR,
      mounting: choicesOf(PARAM_BY_ID.get("mounting"))[model.mounting],
      slantAngle: d.slantDeg,
      hingeY: d.hingeY,
      drivers: d.drivers,
      mic: { x: position[0], y: position[1], z: position[2], axis },
    };
  }

  function validationErrors() {
    const d = dims();
    const errors = [];
    const iw = d.W - 2 * d.tw, ih = d.H - 2 * d.tw, id = d.D - d.tb - d.tback;
    // The wording follows the host's (core/src/config/layouts.cpp), so view-model.js can put each message under its control.
    const MIN_INTERNAL = 0.02; // m, kMinInternal in layouts.cpp
    if (iw <= MIN_INTERNAL) errors.push(`internal width W - 2*wallThickness = ${iw.toFixed(3)} m must exceed 0.02 m`);
    if (ih <= MIN_INTERNAL) errors.push(`internal height H - 2*wallThickness = ${ih.toFixed(3)} m must exceed 0.02 m`);
    if (id <= MIN_INTERNAL) errors.push(`internal depth D - baffleThickness - backThickness = ${id.toFixed(3)} m must exceed 0.02 m`);
    const margin = 0.01;
    const fits = d.drivers.every((c) => c.x - d.cutoutR - margin >= 0 && c.x + d.cutoutR + margin <= d.W && c.y - d.cutoutR - margin >= 0 && c.y + d.cutoutR + margin <= d.H);
    if (!fits) errors.push(`driver cutout (radius ${d.cutoutR.toFixed(3)} m) must lie on the baffle, at least 1 cm inside every edge`);
    if (d.drivers.length > 1 && DRIVER_SPACING < 2 * d.cutoutR + 0.01) errors.push(`driver 1 cutout overlaps driver 2: centre distance ${DRIVER_SPACING.toFixed(3)} m is less than 2 x cutout radius`);
    // The slanted layout's rules (core/src/config/layouts.cpp, validate(); MODEL §5.6.7): a closed back, and no panels.
    // The wording is the host's, so view-model.js can put each message under its control.
    if (d.layout === SLANT_LAYOUT && model.backType !== 0) {
      errors.push("layout 4x12-slant needs a closed back: open and half-open backs are not built on the prism (MODEL §5.6.7(i))");
    }
    if (d.layout === SLANT_LAYOUT && model.enablePanels) errors.push("layout 4x12-slant does not support panels (MODEL §5.6.7(ii))");
    return errors;
  }

  // Provenance by speaker choice index (PARAMS.md §1): the three built-ins, Custom at index 3, then the V30-style speaker.
  const SPEAKER_PROVENANCE = [
    "generic / approximated",
    "generic / approximated",
    "generic / approximated",
    "custom (unverified)",
    "fitted to Celestion chart T3903 (visual digitization)",
  ];

  function statusPayload(state) {
    const errors = validationErrors();
    const speakers = choicesOf(PARAM_BY_ID.get("speaker"));
    const mics = choicesOf(PARAM_BY_ID.get("mic"));
    const speakerIdx = clamp(model.speaker, 0, speakers.length - 1);
    const micIdx = clamp(model.mic, 0, mics.length - 1);
    return {
      state: state ?? (errors.length ? "invalid" : "idle"),
      errors,
      speakerName: speakers[speakerIdx],
      speakerProvenance: SPEAKER_PROVENANCE[speakerIdx],
      micName: mics[micIdx],
      generic: true,
    };
  }

  function responseAndImpedance() {
    const d = dims();
    const fc = TRAVEL_FS * Math.sqrt(1 + TS.Vas / Math.max(1e-4, netVolume(d)));
    const Qtc = 0.47 * Math.sqrt(1 + TS.Vas / Math.max(1e-4, netVolume(d)));
    const freqs = logSpace(20, 24000, 256);
    const response = freqs.map((f) => {
      const x = f / fc;
      const hp = cdiv(complex(-x * x, 0), complex(1 - x * x, x / Qtc));
      const lp = cdiv(complex(1, 0), complex(1 - (f / 5000) ** 2, (f / 5000) / 0.7));
      const presence = 4 * Math.exp(-0.5 * (Math.log2(f / 6000) / 0.35) ** 2);
      const h = cmul(hp, lp);
      const db = 20 * Math.log10(Math.hypot(h.re, h.im) + 1e-12) + presence;
      const ph = (Math.atan2(h.im, h.re) * 180) / Math.PI;
      return { f, db: Math.round(db * 100) / 100, ph: Math.round(ph * 10) / 10 };
    });
    const zFreqs = logSpace(20, 20000, 200);
    const impedance = zFreqs.map((f) => {
      const w = 2 * Math.PI * f;
      const jwLe = complex(TS.Re, w * TS.Le);
      const motional = cdiv(complex(TS.Bl * TS.Bl, 0), complex(TS.Rms, w * TS.Mms - 1 / (w * TS.Cms)));
      const z = cadd(jwLe, motional);
      return { f, ohm: Math.round(Math.hypot(z.re, z.im) * 100) / 100, ph: Math.round(((Math.atan2(z.im, z.re) * 180) / Math.PI) * 10) / 10 };
    });
    return { fc, Qtc, response, impedance };
  }

  function netVolume(d) {
    const iw = d.W - 2 * d.tw, ih = d.H - 2 * d.tw, id = d.D - d.tb - d.tback;
    const gross = iw * ih * id;
    return Math.max(0, gross - 0.0015) * (1 - model.fillFraction / 100); // m³; displacement 1.5 L (preset)
  }

  function diagnosticsPayload(gen) {
    const d = dims();
    const { fc, Qtc, response, impedance } = responseAndImpedance();
    const Vb = netVolume(d);
    const open = model.backType !== 0;
    const iw = d.W - 2 * d.tw, ih = d.H - 2 * d.tw, id = d.D - d.tb - d.tback;
    const cavityModes = [];
    for (let nx = 0; nx <= 2; nx++) for (let ny = 0; ny <= 2; ny++) for (let nz = 0; nz <= 2; nz++) {
      if (nx + ny + nz === 0) continue;
      const f = (C_AIR / 2) * Math.sqrt((nx / iw) ** 2 + (ny / ih) ** 2 + (nz / id) ** 2);
      cavityModes.push({ nx, ny, nz, f: Math.round(f * 10) / 10 });
    }
    cavityModes.sort((a, b) => a.f - b.f);
    const nmodes = cavityModes.slice(0, 10);
    const normIdx = model.normalization;
    const warnings = [];
    if (!d.rear) warnings.push("Front-loaded: rear duct uses the plane-wave limit (mock).");
    if (model.wallThickness < 12) warnings.push("Thin walls: panel terms are not modelled before phase 4 (mock).");
    warnings.push("Generic speaker preset: values are approximated (mock).");
    return {
      generation: gen,
      generateMs: 14.2 + (model.irLength === 8192 ? 6 : 0),
      fc: Math.round(fc * 10) / 10,
      Qtc: Math.round(Qtc * 100) / 100,
      frontCavityHz: Math.round(C_AIR / (4 * Math.max(0.01, d.tb + GASKET)) * 10) / 10,
      openingResonanceHz: open ? Math.round((C_AIR / (2 * Math.PI)) * Math.sqrt(1 / Math.max(1e-6, Vb)) * 10) / 10 : null,
      netVolumeL: Math.round(Vb * 1000 * 10) / 10,
      complianceM3PerPa: Vb / RHO_C2,
      bulkDelayMs: Math.round(((model.micDistance / 100 + d.tb) / C_AIR) * 1000 * 100) / 100,
      nfft: model.irLength * 4,
      tailResidualDb: -62 - normIdx,
      truncatedEnergyDb: -71,
      appliedGainDb: [0, 2.3, 4.1][normIdx] ?? 0,
      cavityModes: nmodes,
      coneModesHz: [1840, 3390, 5180, 7620],
      response,
      impedance,
      warnings,
    };
  }

  function irPayload(gen) {
    const length = [1024, 2048, 4096, 8192][model.irLength] ?? 2048;
    const sampleRate = 48000;
    const fr = TRAVEL_FS * 1.4;
    const tau = (model.backType === 0 ? 0.004 : 0.008);
    const full = new Float32Array(length);
    for (let n = 0; n < length; n++) {
      const t = n / sampleRate;
      full[n] = t <= 0 ? 0 : 0.9 * Math.exp(-t / tau) * Math.sin(2 * Math.PI * fr * t) + (n === 12 ? 0.5 : 0);
    }
    const step = Math.max(1, Math.round(length / 2048));
    const samples = [];
    for (let n = 0; n < length; n += step) samples.push(Math.round(full[n] * 1e6) / 1e6);
    return { generation: gen, sampleRate, samples };
  }

  // ------------------------------------------------ regeneration (debounced; fake latency)
  function regenerate() {
    const errors = validationErrors();
    if (errors.length) {
      emit("status", statusPayload("invalid"));
      return; // the last valid IR stays active, as in PARAMS.md §3
    }
    emit("status", statusPayload("generating"));
    lastStatusState = "generating";
    clearTimeout(pendingGenTimer);
    pendingGenTimer = setTimeout(() => {
      generation++;
      lastDiagnostics = diagnosticsPayload(generation);
      lastIr = irPayload(generation);
      dispatch("diagnostics", lastDiagnostics);
      dispatch("ir", lastIr);
      lastStatusState = "idle";
      dispatch("status", statusPayload("idle"));
    }, 350);
  }

  // ------------------------------------------------ A/B snapshots (PARAMS.md §5)
  // The host stores normalised values, and so does the mock, so soundDiffers() compares like with like. The mock has no
  // Extra settings, so a snapshot holds the 36 parameters only. mix, outputGain and bypass are never stored or recalled.
  function normalisedOf(spec, value) {
    if (spec.type === "float") return scaledToNormalised(value, { start: spec.min, end: spec.max, skew: spec.skew ?? 1 });
    if (spec.type === "choice") {
      const n = choicesOf(spec).length;
      return n > 1 ? value / (n - 1) : 0;
    }
    return value ? 1 : 0;
  }

  function plainOf(spec, norm) {
    if (spec.type === "float") return normalisedToScaled(norm, { start: spec.min, end: spec.max, skew: spec.skew ?? 1 });
    if (spec.type === "choice") {
      const top = Math.max(0, choicesOf(spec).length - 1);
      return clamp(Math.round(norm * top), 0, top);
    }
    return norm >= 0.5;
  }

  function currentNormalised() {
    const out = {};
    for (const id of snapshotIds) out[id] = normalisedOf(PARAM_BY_ID.get(id), model[id]);
    return out;
  }

  function snapshotPayload() {
    const differs = bank.active !== null && soundDiffers(currentNormalised(), bank.slots[bank.active].values);
    return { active: bank.active, filled: { A: bank.slots.A !== null, B: bank.slots.B !== null }, differs };
  }

  // The `snapshots` event goes out when its content changes, as the host sends it; a snapshot operation always sends it.
  function emitSnapshots(force = false) {
    const payload = snapshotPayload();
    const json = JSON.stringify(payload);
    if (!force && json === lastSnapshotJson) return;
    lastSnapshotJson = json;
    emit("snapshots", payload);
  }

  function scheduleRegenerate() {
    clearTimeout(regenTimer);
    regenTimer = setTimeout(regenerate, 250);
  }

  // Recall: every snapshot parameter is set, then one regeneration covers the whole change. A recall that changes
  // nothing schedules none, as the host's unchanged request does not rebuild (PARAMS.md §5).
  function applySnapshot(slot) {
    const stored = bank.slots[slot].values;
    // A value within tolerance is the same setting (PARAMS.md §5), so a recall that moves nothing schedules nothing.
    const changed = soundDiffers(currentNormalised(), stored);
    for (const id of snapshotIds) model[id] = plainOf(PARAM_BY_ID.get(id), stored[id]);
    bank.active = slot;
    for (const id of snapshotIds) setTimeout(() => refreshState(id), 0);
    if (changed) {
      emit("geometry", geometryPayload());
      scheduleRegenerate();
    }
  }

  // ------------------------------------------------ cabinet presets (PARAMS.md §4: loadPreset and presets)
  function presetsPayload() {
    const speakers = choicesOf(PARAM_BY_ID.get("speaker"));
    return {
      presets: MOCK_PRESETS.map((p) => ({
        id: p.id,
        name: p.name,
        provenance: p.provenance,
        note: p.note,
        generic: p.generic,
        layout: LAYOUT_NAMES[p.values.layout],
        backType: BACK_NAMES[p.values.backType],
        widthCm: p.values.width,
        heightCm: p.values.height,
        depthCm: p.values.depth,
        speakerName: speakers[p.values.speaker],
      })),
      loaded: loadedPreset ?? -1,
    };
  }

  // ------------------------------------------------ native functions (JS → host)
  const natives = {
    exportIr(args) {
      const errors = validationErrors();
      if (errors.length) return { ok: false, path: "", error: errors[0] };
      const format = args && args.format === "wav32f" ? "32f" : "24";
      const rate = args && Number.isFinite(args.sampleRate) && args.sampleRate > 0 ? args.sampleRate : 48000;
      const length = args && Number.isFinite(args.length) ? args.length : 2048;
      return { ok: true, path: `mock-export/Boxwright-${length}smp-${rate}Hz-${format}.wav (mock: nothing written)`, error: "" };
    },
    useTypicalSize() {
      const layout = choicesOf(PARAM_BY_ID.get("layout"))[model.layout];
      const [w, h, dpt] = MOCK_TYPICAL_SIZE_CM[layout] ?? MOCK_TYPICAL_SIZE_CM["1x12"];
      hostSet("width", w);
      hostSet("height", h);
      hostSet("depth", dpt);
      return { ok: true };
    },
    requestState() {
      emit("geometry", geometryPayload());
      emit("status", statusPayload(lastStatusState === "generating" ? "generating" : undefined));
      emit("presets", presetsPayload());
      emitSnapshots(true);
      if (lastDiagnostics) dispatch("diagnostics", lastDiagnostics);
      if (lastIr) dispatch("ir", lastIr);
      // The plugin generates an IR when it starts; the mock does the same when it has none yet.
      if (!lastIr) regenerate();
      return { ok: true };
    },
    // A preset is one change for the host: every cabinet value is set, the geometry goes out once and one regeneration
    // covers it. The mock sets the cabinet group only; the host also clears the environment and model options (PARAMS.md §4).
    loadPreset(args) {
      const index = args && Number.isInteger(args.index) ? args.index : -1;
      if (index < 0 || index >= MOCK_PRESETS.length) return { ok: false, index, error: "Unknown cabinet preset." };
      for (const [id, value] of Object.entries(MOCK_PRESETS[index].values)) {
        assign(id, value);
        setTimeout(() => refreshState(id), 0);
      }
      loadedPreset = index;
      log.push({ call: "loadPreset", index });
      emit("geometry", geometryPayload());
      emit("presets", presetsPayload());
      scheduleRegenerate();
      emitSnapshots();
      return { ok: true, index, error: "" };
    },
    setMicPosition(args) {
      // One gesture in the host: the three parameters are set together, then the geometry is sent once.
      const { offsetX, offsetY, distance } = args ?? {};
      model.micOffsetX = clamp(Number(offsetX), -20, 20);
      model.micOffsetY = clamp(Number(offsetY), -20, 20);
      model.micDistance = clamp(Number(distance), 0, 100);
      for (const id of ["micOffsetX", "micOffsetY", "micDistance"]) setTimeout(() => refreshState(id), 0);
      log.push({ call: "setMicPosition", args: { offsetX: model.micOffsetX, offsetY: model.micOffsetY, distance: model.micDistance } });
      emitSnapshots();
      emit("geometry", geometryPayload());
      clearTimeout(regenTimer);
      regenTimer = setTimeout(regenerate, 250);
      return { ok: true };
    },
    // Replies are { ok, slot, error } (PARAMS.md §4). A store makes its slot active; a recall or toggle sets the slot's
    // values and makes it active. None of them stores anything implicitly.
    storeSnapshot(args) {
      const slot = slotArgument(args);
      if (!slot) return { ok: false, slot: "", error: "Unknown snapshot slot." };
      bank.slots[slot] = { values: currentNormalised() };
      bank.active = slot;
      log.push({ call: "storeSnapshot", slot });
      emitSnapshots(true);
      return { ok: true, slot, error: "" };
    },
    recallSnapshot(args) {
      const slot = slotArgument(args);
      if (!slot) return { ok: false, slot: "", error: "Unknown snapshot slot." };
      if (!bank.slots[slot]) return { ok: false, slot, error: `Slot ${slot} is empty; store the current settings there first.` };
      applySnapshot(slot);
      log.push({ call: "recallSnapshot", slot });
      emitSnapshots(true);
      return { ok: true, slot, error: "" };
    },
    toggleSnapshot() {
      const target = toggleTarget(snapshotPayload());
      if (!bank.slots[target]) return { ok: false, slot: target, error: `Slot ${target} is empty; store the current settings there first.` };
      applySnapshot(target);
      log.push({ call: "toggleSnapshot", slot: target });
      emitSnapshots(true);
      return { ok: true, slot: target, error: "" };
    },
  };

  // ------------------------------------------------ the public surface
  const api = {
    getSliderState(id) {
      return ensureState(id);
    },
    getComboBoxState(id) {
      return ensureState(id);
    },
    getToggleState(id) {
      return ensureState(id);
    },
    getNativeFunction(name) {
      if (!(name in natives)) console.warn(`Creating native function binding for '${name}', which is unknown to the mock backend`);
      return (...args) =>
        new Promise((resolve, reject) => {
          setTimeout(() => {
            try {
              if (!(name in natives)) throw new Error(`unknown native function ${name}`);
              resolve(natives[name](...args));
            } catch (err) {
              reject(err);
            }
          }, 0);
        });
    },
    addEventListener(eventId, fn) {
      if (!listeners.has(eventId)) listeners.set(eventId, new ListenerList());
      const id = listeners.get(eventId).addListener(fn);
      return [eventId, id];
    },
    removeEventListener([eventId, id]) {
      if (listeners.has(eventId)) listeners.get(eventId).removeListener(id);
    },
    // Test and screenshot helpers. Exposed as window.__BOXWRIGHT_MOCK__ only when the mock is active.
    debug: {
      log,
      get: (id) => model[id],
      set: (id, value) => hostSet(id, value),
      payloads: () => ({ geometry: geometryPayload(), status: statusPayload(), diagnostics: lastDiagnostics, ir: lastIr }),
      generation: () => generation,
      snapshots: () => snapshotPayload(),
      hostSet,
    },
  };
  return api;
}
