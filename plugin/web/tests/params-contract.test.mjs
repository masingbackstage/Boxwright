// Contract tests: params.js and the UI sources against plugin/PARAMS.md, which is normative.
//   Section 1 (the parameter table): IDs, types, numeric ranges, units and choice lists.
//   Section 4 (the bridge): the event names and native function names, and the calls the UI and the mock make.
//   Section 5 (A/B snapshots): the parameters a snapshot leaves out, as snapshot-model.js excludes them.
// Run with: node --test tests/params-contract.test.mjs (Node 20, no browser).
//
// Not asserted, on purpose: section 1 says `ampOutputResistance` has a skew "so 0.1-2 is half the travel".
// A power skew over 0-50 cannot do that (about 24% of the travel at best), so only its min and max are
// checked. README.md lists this as an open contract issue.

import { test } from "node:test";
import assert from "node:assert/strict";
import { readdirSync, readFileSync } from "node:fs";
import { GROUPS, PARAMS } from "../params.js";
import { SNAPSHOT_EXCLUDED_IDS } from "../snapshot-model.js";

const WEB = new URL("../", import.meta.url);
const read = (relative) => readFileSync(new URL(relative, import.meta.url), "utf8");
const PARAMS_MD = read("../../PARAMS.md");

// The slice of PARAMS.md from one heading up to another (or to the end).
function section(from, to) {
  const start = PARAMS_MD.indexOf(from);
  assert.ok(start >= 0, `PARAMS.md heading not found: ${from}`);
  const end = to ? PARAMS_MD.indexOf(to, start + from.length) : -1;
  return PARAMS_MD.slice(start, end > 0 ? end : undefined);
}

// Markdown table rows as arrays of trimmed cells. Header and separator rows are returned too; callers filter.
function tableRows(text) {
  return text
    .split("\n")
    .filter((line) => line.startsWith("|") && !/^\|\s*-/.test(line))
    .map((line) => line.slice(1, line.lastIndexOf("|")).split("|").map((cell) => cell.trim()));
}

// `name` in a table cell, or null.
const backticked = (cell) => /^`([A-Za-z]+)`$/.exec(cell)?.[1] ?? null;

const TYPE = { Float: "float", Choice: "choice", Bool: "bool" };

// "25 – 120", "−20 – 20", "−24 – +24": two numbers around an en dash, U+2212 for minus. A comma starts a note.
function numericRange(cell) {
  const head = cell.split(",")[0].replace(/−/g, "-").replace(/\+/g, "").trim();
  const match = /^(-?\d+(?:\.\d+)?)\s*–\s*(-?\d+(?:\.\d+)?)$/.exec(head);
  return match ? [Number(match[1]), Number(match[2])] : null;
}

// "1x12, 2x12, 4x12" → names. The notes are not part of any name: "(clamped to the driver count)", "(index 5, appended in
// version 3)" and a trailing ", default X".
function choiceList(cell) {
  return cell
    .split(", default ")[0]
    .replace(/ \(clamped to the driver count\)$/, "")
    .replace(/ \(index \d+, appended in version \d+\)$/, "")
    .split(", ");
}

// The table writes "deg" and "% of internal back height"; params.js uses the display symbols.
function unitOf(cell) {
  const base = cell.split(" of ")[0];
  return base === "deg" ? "°" : base;
}

const specOf = (id) => {
  const spec = PARAMS.find((p) => p.id === id);
  assert.ok(spec, `params.js has no entry for ${id}`);
  return spec;
};

const PARAM_ROWS = tableRows(section("## 1. Automatable parameters", "## 2. State"))
  .filter((row) => backticked(row[0]) !== null)
  .map(([id, type, range, unit]) => ({ id: backticked(id), type, range, unit }));

test("section 1 and params.js list the same 39 parameters, each once", () => {
  assert.equal(PARAM_ROWS.length, 39, "rows in PARAMS.md section 1");
  assert.equal(PARAMS.length, 39, "entries in params.js");
  assert.equal(new Set(PARAMS.map((p) => p.id)).size, PARAMS.length, "duplicate IDs in params.js");
  assert.deepEqual(PARAMS.map((p) => p.id).sort(), PARAM_ROWS.map((r) => r.id).sort());
});

test("every parameter has the type section 1 gives it", () => {
  for (const row of PARAM_ROWS) {
    assert.equal(specOf(row.id).type, TYPE[row.type], `${row.id}: type`);
  }
});

test("float ranges match section 1 (min and max)", () => {
  for (const row of PARAM_ROWS.filter((r) => r.type === "Float")) {
    const range = numericRange(row.range);
    assert.ok(range, `${row.id}: "${row.range}" is not a numeric range`);
    assert.deepEqual([specOf(row.id).min, specOf(row.id).max], range, `${row.id}: min and max`);
  }
});

test("float units match section 1", () => {
  for (const row of PARAM_ROWS.filter((r) => r.type === "Float")) {
    assert.equal(specOf(row.id).unit, unitOf(row.unit), `${row.id}: unit`);
  }
});

test("choice lists match section 1; host-supplied lists are checked by shape, and the panel materials by name", () => {
  for (const row of PARAM_ROWS.filter((r) => r.type === "Choice")) {
    const spec = specOf(row.id);
    if (row.range.startsWith("built-in")) {
      // The host supplies these names (presets::builtinSpeakers / builtinMics). params.js mirrors them as mockChoices.
      assert.ok(Array.isArray(spec.mockChoices) && spec.mockChoices.length >= 2, `${row.id}: mockChoices`);
      if (row.range.endsWith('then "Custom"')) {
        assert.equal(spec.mockChoices[spec.mockChoices.length - 1], "Custom", `${row.id}: last choice`);
      }
      // The speaker has Custom at index 3 and a built-in appended after it (PARAMS.md §1), so Custom is not last.
      if (row.range.includes('"Custom" at index 3')) {
        assert.equal(spec.mockChoices[3], "Custom", `${row.id}: Custom at index 3`);
      }
      continue;
    }
    if (row.id === "panelMaterial") {
      // The host's names (bw::panelMaterials()). Section 1 writes "Pine, solid softwood" with a comma inside one name, so the
      // list is compared as text; each name is then found in materials.cpp, in the same order.
      const listed = row.range.split(", default ")[0].replace(/ \(the order of .*\)$/, "");
      assert.equal(spec.mockChoices.join(", "), listed, `${row.id}: names in section 1 order`);
      const cpp = read("../../../core/src/config/materials.cpp");
      const at = spec.mockChoices.map((name) => cpp.indexOf(`"${name}"`));
      assert.ok(at.every((i, k) => i >= 0 && (k === 0 || i > at[k - 1])), `${row.id}: names in materials.cpp order`);
      continue;
    }
    assert.deepEqual(spec.choices, choiceList(row.range), `${row.id}: choices`);
  }
});

// A bool's section 1 range is empty, or "default on" or "default off", and params.js must have that default.
test("bool parameters: section 1 gives no range, or the default that params.js must have", () => {
  for (const row of PARAM_ROWS.filter((r) => r.type === "Bool")) {
    const spec = specOf(row.id);
    assert.equal(spec.type, "bool", `${row.id}: type`);
    if (row.range === "") continue;
    assert.match(row.range, /^default (on|off)$/, `${row.id}: section 1 range "${row.range}"`);
    assert.equal(spec.def, row.range === "default on", `${row.id}: default`);
  }
});

test("section 4 event and native names are the ones the UI uses and the mock implements", () => {
  const bridge = section("## 4. UI bridge", "## 5. ");
  const [eventsPart, nativesPart] = bridge.split("Native functions JS");
  assert.ok(nativesPart, "section 4 native function table not found");
  const events = [...new Set(tableRows(eventsPart).map((r) => backticked(r[0])).filter(Boolean))].sort();
  const natives = [...new Set(tableRows(nativesPart).map((r) => backticked(r[0])).filter(Boolean))].sort();
  assert.deepEqual(events, ["diagnostics", "geometry", "ir", "presets", "snapshots", "status"]);
  assert.deepEqual(natives, ["exportIr", "loadPreset", "recallSnapshot", "requestState", "setMicPosition", "storeSnapshot", "toggleSnapshot", "useTypicalSize"]);

  // The UI sources: every .js file in plugin/web (vendor/ is a directory and is skipped).
  const ui = readdirSync(WEB)
    .filter((file) => file.endsWith(".js"))
    .map((file) => readFileSync(new URL(file, WEB), "utf8"))
    .join("\n");
  const unique = (xs) => [...new Set(xs)].sort();
  const called = unique([...ui.matchAll(/nativeFunction\("(\w+)"\)/g)].map((m) => m[1]));
  const subscribed = unique([...ui.matchAll(/onEvent\("(\w+)"/g)].map((m) => m[1]));
  assert.deepEqual(called, natives, "native functions the UI calls");
  assert.deepEqual(subscribed, events, "events the UI subscribes to");

  const mock = read("../mock.js");
  for (const name of natives) {
    assert.match(mock, new RegExp(`\\b${name}\\s*\\(`), `mock.js implements ${name}`);
  }
  for (const name of events) {
    assert.match(mock, new RegExp(`(emit|dispatch)\\("${name}"`), `mock.js sends ${name}`);
  }
});

test("section 5: the parameters a snapshot leaves out are the ones snapshot-model.js excludes", () => {
  const text = section("## 5. A/B snapshots");
  const excluded = tableRows(text).map((row) => backticked(row[0])).filter(Boolean).sort();
  assert.deepEqual(excluded, [...SNAPSHOT_EXCLUDED_IDS].sort(), "excluded parameters in PARAMS.md section 5");
  assert.equal(PARAM_ROWS.length - excluded.length, 36, "parameters a snapshot holds");
  assert.match(text, /36 parameters/, "section 5 states the count");
});

test("the bridge uses the JUCE state helpers named in section 4", () => {
  const bridge = read("../bridge.js");
  for (const helper of ["getSliderState", "getComboBoxState", "getToggleState"]) {
    assert.match(bridge, new RegExp(helper), `bridge.js uses ${helper}`);
  }
});

test("setMicPosition sends the three cm fields section 4 names", () => {
  const mock = read("../mock.js");
  const setMic = mock.slice(mock.indexOf("setMicPosition(args)"));
  for (const field of ["offsetX", "offsetY", "distance"]) {
    assert.match(setMic.slice(0, 400), new RegExp(field), `mock.js reads ${field}`);
  }
});

// The mock's speaker and mic names are the host's: the names in presets/ (the cabinet files carry the speaker, the mic
// files their own name), in the order builtinSpeakers() and builtinMics() give.
test("speaker and mic choices are the host's names, read from the preset files", () => {
  const micNames = ["dynamic-cardioid-generic", "ribbon-fig8-generic", "sdc-generic", "large-diaphragm-condenser-generic", "dynamic-421-style-generic"]
    .map((file) => JSON.parse(read(`../../../presets/mics/${file}.json`)).name);
  const mic = specOf("mic");
  assert.deepEqual(mic.mockChoices, micNames, "mic choices, in builtinMics() order");

  const speakerNames = new Map();
  for (const file of readdirSync(new URL("../../../presets/cabinets/", import.meta.url))) {
    if (!file.endsWith(".json")) continue;
    const speaker = JSON.parse(read(`../../../presets/cabinets/${file}`)).speaker;
    speakerNames.set(speaker.id, speaker.name);
  }
  const speaker = specOf("speaker");
  const fittedName = JSON.parse(read("../../../presets/speakers/v30-style-fitted.json")).name;
  assert.deepEqual(
    speaker.mockChoices,
    [speakerNames.get("generic-12-ceramic"), speakerNames.get("generic-12-alnico"), speakerNames.get("generic-12-highpower"), "Custom", fittedName],
    "speaker choices: the built-ins, Custom at index 3, then the built-ins appended after it",
  );
});

// The page shows the panel parameters in their own section (params.js GROUPS), in PARAMS.md section 1 order.
test("the panel parameters form the panels group, in section 1 order", () => {
  assert.ok(GROUPS.some((g) => g.id === "panels"), "params.js has a panels group");
  const panels = PARAMS.filter((p) => p.group === "panels").map((p) => p.id);
  const sectionOrder = PARAM_ROWS.map((r) => r.id).filter((id) => panels.includes(id));
  assert.deepEqual(panels, ["enablePanels", "panelMaterial", "tolex", "panelBoundary"]);
  assert.deepEqual(panels, sectionOrder, "the same order as section 1");
});
