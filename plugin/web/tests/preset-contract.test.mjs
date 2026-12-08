// Contract tests: the cabinet presets the mock offers (mock-presets.js) against the JSON files they come from
// (presets/cabinets/) and against the parameters they set (params.js, which mirrors PARAMS.md section 1).
// Run with: node --test tests/preset-contract.test.mjs (Node 20, no browser).
//
// mock-presets.js was converted from the JSON once, by plugin/tools/gen_mock_presets.py. This test converts the JSON
// again, with the same tables, and compares every value, so an edit made on one side only fails here. The C++ side
// (builtinCabinets(), the JSON files, the processor's loadPreset) is checked by the core and plugin tests.

import { test } from "node:test";
import assert from "node:assert/strict";
import { readdirSync, readFileSync } from "node:fs";
import { PARAMS } from "../params.js";
import { MOCK_PRESETS } from "../mock-presets.js";

const REPO = new URL("../../../", import.meta.url);
const text = (relative) => readFileSync(new URL(relative, REPO), "utf8");
const fileOf = (id) => JSON.parse(text(`presets/cabinets/${id}.json`));

// Program 0 is presets::defaultConfig(), not a file: the cabinet presets are the rest, each with a JSON file.
const CABINET_PRESETS = MOCK_PRESETS.filter((p) => p.id !== "default");
// The choice names params.js shows: section 1 lists them, and the host's names are the mock's mockChoices for speaker, mic and material.
const namesOf = (spec) => spec.choices ?? spec.mockChoices;

// The order of builtinCabinets() in core/src/config/presets.cpp: one makeCabinet("<id>", ...) call per preset.
const BUILTIN_ORDER = [...text("core/src/config/presets.cpp").matchAll(/makeCabinet\("([\w-]+)"/g)].map((m) => m[1]);

// The tables of plugin/tools/gen_mock_presets.py: JSON names to the indices the page sends.
const LAYOUT = { "1x12": 0, "2x12": 1, "4x12": 2, "4x12-oversized": 3, "4x12-slant": 5 };
const BACK = { closed: 0, open: 1, "half-open": 2 };
const MOUNT = { "front-loaded": 0, "rear-loaded": 1 };
const EDGE = { square: 0, chamfer: 1, roundover: 2 };
const SPEAKER = { "generic-12-ceramic": 0, "generic-12-alnico": 1, "generic-12-highpower": 2 };
const WIRING = { auto: 0, parallel: 1, series: 2, "series-parallel": 3 };
const PANEL_MATERIAL = { birch_ply: 0, poplar_ply: 1, mdf: 2, pine: 3 }; // gen_mock_presets.py; core/src/config/materials.cpp
const PANEL_BOUNDARY = { "simply-supported": 0, clamped: 1 }; // gen_mock_presets.py; core/src/config/json.cpp

// The choice names params.js shows for each JSON name (the choice lists of PARAMS.md section 1).
const CHOICE_NAME = {
  layout: { "1x12": "1x12", "2x12": "2x12", "4x12": "4x12", "4x12-oversized": "4x12 oversized", "4x12-slant": "4x12 slanted" },
  backType: { closed: "Closed", open: "Open", "half-open": "Half-open" },
  mounting: { "front-loaded": "Front-loaded", "rear-loaded": "Rear-loaded" },
  edgeProfile: { square: "Square", chamfer: "Chamfer", roundover: "Roundover" },
  wiring: { auto: "Auto", parallel: "Parallel", series: "Series", "series-parallel": "Series-parallel" },
  panelMaterial: { birch_ply: "Birch plywood", poplar_ply: "Poplar plywood", mdf: "Medium-density fibreboard (MDF)", pine: "Pine, solid softwood" },
  panelBoundary: { "simply-supported": "Simply supported", clamped: "Clamped" },
};

// The 25 parameters a preset sets: the cabinet group, from layout to panelBoundary (PARAMS.md section 4, loadPreset).
const PRESET_IDS = [
  "layout", "width", "height", "depth", "wallThickness", "baffleThickness", "backThickness", "backType", "openingHeight",
  "liningThickness", "liningCoverage", "fillFraction", "grilleCloth", "mounting", "cutoutDiameter", "edgeProfile",
  "edgeSize", "speaker", "wiring", "ampOutputResistance", "slantAngle", "enablePanels", "panelMaterial", "tolex", "panelBoundary",
];

// The generator rounds each converted number to six decimal places.
const TOLERANCE = 1e-6;
function assertSame(actual, expected, label) {
  if (typeof expected === "number") assert.ok(Math.abs(actual - expected) < TOLERANCE, `${label}: ${actual} is not ${expected}`);
  else assert.equal(actual, expected, label);
}

// The cabinet group of one JSON file, in UI units, as the generator writes it.
function expectedValues(file) {
  const { cabinet: c, mounting: m, speaker: s, wiring: w, amp: a, model } = file;
  const back = BACK[c.backType];
  // The UI's openingHeight is a percentage of the internal back height (PARAMS.md section 1, MODEL section 5.5).
  // A closed or open back has no opening, so it keeps the default of 20.
  const opening = back === BACK["half-open"] ? (100 * c.openingHeight) / (c.height - 2 * c.wallThickness) : 20;
  return {
    layout: LAYOUT[c.layout],
    width: 100 * c.width,
    height: 100 * c.height,
    depth: 100 * c.depth,
    wallThickness: 1000 * c.wallThickness,
    baffleThickness: 1000 * c.baffleThickness,
    backThickness: 1000 * c.backThickness,
    backType: back,
    openingHeight: opening,
    liningThickness: 1000 * c.liningThickness,
    liningCoverage: 100 * c.liningCoverage,
    fillFraction: 100 * c.fillFraction,
    grilleCloth: c.grilleCloth,
    mounting: MOUNT[m.mounting],
    cutoutDiameter: 200 * m.cutoutRadius,
    edgeProfile: EDGE[m.edgeProfile],
    edgeSize: 1000 * m.edgeSize,
    speaker: SPEAKER[s.id],
    wiring: WIRING[w.kind],
    ampOutputResistance: a.outputResistance,
    slantAngle: c.slantAngleDeg,
    enablePanels: model.enablePanels,
    panelMaterial: PANEL_MATERIAL[c.materialId],
    tolex: c.tolex,
    panelBoundary: PANEL_BOUNDARY[c.panelBoundary],
  };
}

test("the mock offers program 0, then the eight cabinet presets in builtinCabinets() order, one JSON file each", () => {
  assert.equal(BUILTIN_ORDER.length, 8, "makeCabinet calls in presets.cpp");
  assert.deepEqual(
    MOCK_PRESETS.map((p) => p.id),
    ["default", ...BUILTIN_ORDER],
  );
  const files = readdirSync(new URL("presets/cabinets/", REPO))
    .filter((f) => f.endsWith(".json"))
    .map((f) => f.slice(0, -".json".length))
    .sort();
  assert.deepEqual(files, [...BUILTIN_ORDER].sort());
});

test("each cabinet preset has the identity, provenance and note of its JSON file", () => {
  for (const mock of CABINET_PRESETS) {
    const { preset } = fileOf(mock.id);
    assert.equal(preset.id, mock.id, `${mock.id}: id in the file`);
    assert.equal(mock.name, preset.name, `${mock.id}: name`);
    assert.equal(mock.provenance, preset.provenance, `${mock.id}: provenance`);
    assert.equal(mock.note, preset.note, `${mock.id}: note`);
    assert.equal(mock.generic, true, `${mock.id}: generic`);
    assert.equal(preset.generic, true, `${mock.id}: generic in the file`);
  }
});

test("each cabinet preset's values are the JSON file's values in UI units", () => {
  for (const mock of CABINET_PRESETS) {
    const expected = expectedValues(fileOf(mock.id));
    assert.deepEqual(Object.keys(mock.values).sort(), [...PRESET_IDS].sort(), `${mock.id}: the 25 preset parameters`);
    for (const id of PRESET_IDS) assertSame(mock.values[id], expected[id], `${mock.id}: ${id}`);
  }
});

test("every preset value is a parameter of params.js, inside its range or on one of its choices", () => {
  for (const mock of MOCK_PRESETS) {
    for (const [id, value] of Object.entries(mock.values)) {
      const spec = PARAMS.find((p) => p.id === id);
      assert.ok(spec, `${mock.id}: ${id} is a parameter in params.js`);
      if (spec.type === "float") {
        assert.ok(value >= spec.min && value <= spec.max, `${mock.id}: ${id} = ${value} is outside ${spec.min}..${spec.max}`);
      } else if (spec.type === "choice") {
        const count = (spec.choices ?? spec.mockChoices).length;
        assert.ok(
          Number.isInteger(value) && value >= 0 && value < count,
          `${mock.id}: ${id} = ${value} is not one of ${count} choices`,
        );
      } else {
        assert.equal(spec.type, "bool", `${id}: type`);
        assert.equal(typeof value, "boolean", `${mock.id}: ${id} is a boolean`);
      }
    }
  }
});

test("each choice index names the choice the JSON file names, and the speaker is the one it names", () => {
  const specOf = (id) => PARAMS.find((p) => p.id === id);
  for (const mock of CABINET_PRESETS) {
    const file = fileOf(mock.id);
    const named = {
      layout: file.cabinet.layout,
      backType: file.cabinet.backType,
      mounting: file.mounting.mounting,
      edgeProfile: file.mounting.edgeProfile,
      wiring: file.wiring.kind,
      panelMaterial: file.cabinet.materialId,
      panelBoundary: file.cabinet.panelBoundary,
    };
    for (const [id, name] of Object.entries(named)) {
      assert.equal(namesOf(specOf(id))[mock.values[id]], CHOICE_NAME[id][name], `${mock.id}: ${id}`);
    }
    assert.equal(specOf("speaker").mockChoices[mock.values.speaker], file.speaker.name, `${mock.id}: speaker name`);
  }
});

test("the half-open preset's opening is 30 % of the internal back height, as its note says", () => {
  const half = MOCK_PRESETS.find((p) => p.id === "generic-2x12-half-open-combo");
  assertSame(half.values.openingHeight, 30, "openingHeight");
  assert.match(half.note, /30 %/);
});

test("program 0 is the default configuration: its 25 values are the defaults params.js gives each parameter", () => {
  const program = MOCK_PRESETS[0];
  assert.equal(program.id, "default");
  assert.equal(program.provenance, "bw::presets::defaultConfig()");
  assert.equal(program.note, "");
  assert.equal(program.generic, true);
  assert.deepEqual(Object.keys(program.values).sort(), [...PRESET_IDS].sort(), "default: the 25 preset parameters");
  assert.equal(program.values.layout, 0, "default: the 1x12 layout");
  assert.equal(program.values.backType, 0, "default: a closed back");
  for (const id of PRESET_IDS) {
    assert.equal(program.values[id], PARAMS.find((p) => p.id === id).def, `default: ${id} is the params.js default`);
  }
});

test("the slanted preset is the 4x12 slanted layout at 15 degrees, with panels off", () => {
  const slanted = CABINET_PRESETS.find((p) => p.id === "generic-4x12-slant-closed");
  assert.equal(slanted.values.layout, 5, "layout index 5");
  assert.equal(slanted.values.slantAngle, 15, "slant angle in degrees");
  assert.equal(slanted.values.enablePanels, false, "panels off");
});
