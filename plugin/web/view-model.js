// view-model.js: pure helpers for the panels that sit beside the controls: which control a validation message
// is about, how the message reads, the build line, and the preset list. No DOM, no bridge, so tests/view-model.test.mjs
// runs them in Node. Nothing here computes acoustics; the host's messages and numbers are only rearranged.

// The field paths that the host's validation messages start with (core/src/config/layouts.cpp, validate()), and the
// controls each one concerns. An exact path gives a readable label, which replaces the path in the message.
// A prefix (for example "mic") maps the controls of a whole block and leaves the message as the host wrote it.
const FIELDS = {
  "cabinet.width": { label: "Width", controls: ["width"] },
  "cabinet.height": { label: "Height", controls: ["height"] },
  "cabinet.depth": { label: "Depth", controls: ["depth"] },
  "cabinet.wallThickness": { label: "Wall thickness", controls: ["wallThickness"] },
  "cabinet.baffleThickness": { label: "Baffle thickness", controls: ["baffleThickness"] },
  "cabinet.backThickness": { label: "Back thickness", controls: ["backThickness"] },
  "cabinet.liningThickness": { label: "Lining thickness", controls: ["liningThickness"] },
  "cabinet.liningCoverage": { label: "Lining coverage", controls: ["liningCoverage"] },
  "cabinet.fillFraction": { label: "Fill", controls: ["fillFraction"] },
  "cabinet.materialId": { label: "Panel material", controls: ["panelMaterial"] },
  "cabinet.slantAngleDeg": { label: "Slant angle", controls: ["slantAngle"] },
  "mounting.cutoutRadius": { label: "Cutout radius", controls: ["cutoutDiameter"] },
  "mounting.edgeSize": { label: "Edge size", controls: ["edgeSize"] },
  "amp.outputResistance": { label: "Amp output resistance", controls: ["ampOutputResistance"] },
  "mic.speakerIndex": { label: "Mic driver", controls: ["micSpeaker"] },
  "mic.distance": { label: "Mic distance", controls: ["micDistance"] },
  amp: { controls: ["ampOutputResistance"] },
  mic: { controls: ["mic"] },
  speaker: { controls: ["speaker"] },
  environment: { controls: [] },
  model: { controls: [] },
};

// Messages without a field path, matched by their wording (the host's text, or the mock's text in the same form).
const PATTERNS = [
  { test: /^internal width\b/, controls: ["width", "wallThickness"] },
  { test: /^internal height\b/, controls: ["height", "wallThickness"] },
  { test: /^internal depth\b/, controls: ["depth", "baffleThickness", "backThickness"] },
  { test: /^a half-open back needs openingWidth and openingHeight/, controls: ["openingHeight"] },
  { test: /^cabinet has no drivers/, controls: ["layout"] },
  { test: /^layout 4x12-slant needs a closed back\b/, controls: ["backType"] },
  { test: /^layout 4x12-slant does not support panels\b/, controls: ["enablePanels"] },
  { test: /cutout/i, controls: ["cutoutDiameter"] },
];

// The leading field path of a message ("cabinet.width" in "cabinet.width must be > 0"), or "".
function pathOf(message) {
  const match = /^[A-Za-z]+(?:\.[A-Za-z0-9]+)*/.exec(String(message));
  return match ? match[0] : "";
}

// The table entry for a path: an exact one, else the longest prefix block ("mic" for "mic.model.pattern").
function entryFor(path) {
  if (!path) return null;
  if (Object.prototype.hasOwnProperty.call(FIELDS, path)) return { key: path, prefix: false, ...FIELDS[path] };
  let best = null;
  for (const key of Object.keys(FIELDS)) {
    if (path.startsWith(key + ".") && (best === null || key.length > best.length)) best = key;
  }
  return best === null ? null : { key: best, prefix: true, ...FIELDS[best] };
}

// The control ids (PARAMS.md §1) a validation message is about. [] when it concerns no single control.
export function controlsForError(message) {
  const entry = entryFor(pathOf(message));
  if (entry) return entry.controls;
  const pattern = PATTERNS.find((p) => p.test.test(String(message)));
  return pattern ? pattern.controls : [];
}

// "(got 0.018 m)" reads better as millimetres, and "(got 0.5 m)" as centimetres.
const GOT_METRES = /\(got (-?\d+(?:\.\d+)?(?:e[-+]?\d+)?) m\)/;

function metresText(value) {
  if (!Number.isFinite(value)) return String(value);
  const trimmed = (x) => String(Number(x.toPrecision(4)));
  return Math.abs(value) < 0.1 ? `${trimmed(value * 1000)} mm` : `${trimmed(value * 100)} cm`;
}

// A validation message as the page shows it: the field path becomes its label ("Wall thickness must be > 0"),
// and a value in metres is written in mm or cm. Messages without a label are only given the unit change.
export function readableError(message) {
  const text = String(message);
  const entry = entryFor(pathOf(text));
  const labelled = entry !== null && !entry.prefix && entry.label !== undefined;
  const readable = labelled ? entry.label + text.slice(entry.key.length) : text;
  return readable.replace(GOT_METRES, (_, value) => `(got ${metresText(Number(value))})`);
}

// HH:MM:SS of a Date, in local time (the page shows when the last build finished).
export function formatClock(date) {
  const pad = (n) => String(n).padStart(2, "0");
  return `${pad(date.getHours())}:${pad(date.getMinutes())}:${pad(date.getSeconds())}`;
}

// The build line in the page header. `builtAt` is a Date for the last finished build, or null.
export function buildLine({ state, generation, generateMs, builtAt }) {
  if (state === "generating") return "Generating…";
  const invalid = state === "invalid";
  if (!builtAt) return invalid ? "Settings invalid, nothing built yet" : "Not built yet";
  const ms = Number.isFinite(generateMs) ? `${generateMs.toFixed(1)} ms` : "— ms";
  const last = `Last build ${formatClock(builtAt)} · #${generation ?? "—"} · ${ms}`;
  return invalid ? `Settings invalid; ${last.charAt(0).toLowerCase()}${last.slice(1)}` : last;
}

const LAYOUT_LABEL = { "1x12": "1x12", "2x12": "2x12", "4x12": "4x12", "4x12-oversized": "4x12 oversized", "4x12-slant": "4x12 slanted", custom: "Custom" };
const BACK_LABEL = { closed: "Closed back", open: "Open back", halfOpen: "Half-open back" };

const centimetres = (x) => (Number.isFinite(x) ? String(Math.round(x * 10) / 10) : "—");

// One line for a cabinet preset: "1x12 · Closed back · 50 × 47 × 29 cm · Generic 12" ceramic guitar speaker".
export function presetSummary(preset) {
  const size = [preset.widthCm, preset.heightCm, preset.depthCm].map(centimetres).join(" × ");
  return [
    LAYOUT_LABEL[preset.layout] ?? preset.layout,
    BACK_LABEL[preset.backType] ?? preset.backType,
    `${size} cm`,
    preset.speakerName,
  ].join(" · ");
}

// The options of the preset list. `loaded` is the index the host reports (-1 for none), and the first option stands
// for "none", so the list always has something selected.
export function presetOptions(presets, loaded) {
  const options = presets.map((preset, i) => ({ value: String(i), label: preset.name, disabled: false }));
  if (!(Number.isInteger(loaded) && loaded >= 0 && loaded < presets.length)) {
    options.unshift({ value: "-1", label: "Choose a cabinet preset…", disabled: true });
  }
  return options;
}
