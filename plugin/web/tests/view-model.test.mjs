// Tests for view-model.js: which control a validation message concerns, how the message reads, the build line, the
// cabinet preset summary and the preset list. Run with: node --test tests/view-model.test.mjs (Node 20, no browser).
// The validation messages are the host's (core/src/config/layouts.cpp, validate()), written as the host writes them.

import { test } from "node:test";
import assert from "node:assert/strict";
import { buildLine, controlsForError, formatClock, presetOptions, presetSummary, readableError } from "../view-model.js";

test("controlsForError: a field path names the control it concerns", () => {
  assert.deepEqual(controlsForError("cabinet.width must be > 0 (got 0 m)"), ["width"]);
  assert.deepEqual(controlsForError("cabinet.wallThickness must be > 0 (got 0 m)"), ["wallThickness"]);
  assert.deepEqual(controlsForError("cabinet.liningCoverage must lie in [0, 1] (got 1.5)"), ["liningCoverage"]);
  assert.deepEqual(controlsForError("mounting.cutoutRadius must be > 0 (got 0 m)"), ["cutoutDiameter"]);
  assert.deepEqual(controlsForError("mounting.edgeSize must be >= 0 (got -0.001 m)"), ["edgeSize"]);
  assert.deepEqual(controlsForError("amp.outputResistance must be >= 0 (got -1 ohm)"), ["ampOutputResistance"]);
  assert.deepEqual(controlsForError("mic.distance must be >= 0 (got -0.01 m)"), ["micDistance"]);
  assert.deepEqual(controlsForError("cabinet.materialId must name a known material"), ["panelMaterial"]);
  assert.deepEqual(controlsForError("cabinet.slantAngleDeg must lie in [0, 90) degrees (got 95)"), ["slantAngle"]);
});

test("controlsForError: the slanted layout's messages name the back, the panels and the angle", () => {
  assert.deepEqual(
    controlsForError("layout 4x12-slant needs a closed back: open and half-open backs are not built on the prism (MODEL §5.6.7(i))"),
    ["backType"],
  );
  assert.deepEqual(controlsForError("layout 4x12-slant does not support panels (MODEL §5.6.7(ii))"), ["enablePanels"]);
  assert.deepEqual(controlsForError("cabinet.slantAngleDeg applies only to layout 4x12-slant (got 15)"), ["slantAngle"]);
});

test("controlsForError: a block prefix names the block's control, and an unknown path names none", () => {
  assert.deepEqual(controlsForError("speaker.Re must be > 0 (got 0 ohm)"), ["speaker"]);
  assert.deepEqual(controlsForError("mic.model.pattern must lie in [0, 1]"), ["mic"]);
  assert.deepEqual(controlsForError("environment.temperatureC must be > -273"), []);
  assert.deepEqual(controlsForError("cabinet.unknownField must name a known material"), []);
  assert.deepEqual(controlsForError("something the page does not know"), []);
  assert.deepEqual(controlsForError(""), []);
});

test("controlsForError: a message without a field path is matched by its wording", () => {
  assert.deepEqual(controlsForError("internal width W - 2*wallThickness = 0.010 m must exceed 0.02 m"), ["width", "wallThickness"]);
  assert.deepEqual(controlsForError("internal height H - 2*wallThickness = 0.010 m must exceed 0.02 m"), ["height", "wallThickness"]);
  assert.deepEqual(controlsForError("internal depth D - baffleThickness - back panel = 0.010 m must exceed 0.02 m"), [
    "depth",
    "baffleThickness",
    "backThickness",
  ]);
  assert.deepEqual(controlsForError("a half-open back needs openingWidth and openingHeight > 0 (got 0 m)"), ["openingHeight"]);
  assert.deepEqual(controlsForError("cabinet has no drivers: apply a layout or list the driver positions"), ["layout"]);
});

test("controlsForError: the host's cutout messages name the cutout", () => {
  assert.deepEqual(
    controlsForError("driver 0 cutout (centre 0.2, 0.3 m, radius 0.141 m) leaves less than wallThickness 0.018 m to the baffle edge"),
    ["cutoutDiameter"],
  );
  assert.deepEqual(
    controlsForError(
      "driver 0 is rear-loaded but cutoutRadius 0.1 m is below 0.9 x cone outerRadius (0.11 m): the cone must pass through the cutout",
    ),
    ["cutoutDiameter"],
  );
  assert.deepEqual(controlsForError("driver 0 and driver 1 cutouts overlap (centre distance 0.2 m < 2 x cutoutRadius)"), ["cutoutDiameter"]);
});

test("readableError: the field path becomes its label, and a value in metres is written in mm or cm", () => {
  assert.equal(readableError("cabinet.width must be > 0 (got 0 m)"), "Width must be > 0 (got 0 mm)");
  assert.equal(readableError("cabinet.wallThickness must be > 0 (got 0.018 m)"), "Wall thickness must be > 0 (got 18 mm)");
  assert.equal(readableError("mounting.cutoutRadius must be > 0 (got -0.5 m)"), "Cutout radius must be > 0 (got -50 cm)");
  assert.equal(readableError("mic.distance must be >= 0 (got 0.0234567 m)"), "Mic distance must be >= 0 (got 23.46 mm)");
  assert.equal(readableError("cabinet.liningCoverage must lie in [0, 1] (got 1.5)"), "Lining coverage must lie in [0, 1] (got 1.5)");
});

test("readableError: a message with no label keeps the host's wording", () => {
  // Metres outside a "(got ...)" value are not converted yet (an open issue in plugin/web/README.md).
  const internal = "internal width W - 2*wallThickness = 0.010 m must exceed 0.02 m";
  assert.equal(readableError(internal), internal);
  // A block prefix labels nothing: the path stays as the host wrote it.
  const prefixOnly = "speaker.Re must be > 0 (got 0 ohm)";
  assert.equal(readableError(prefixOnly), prefixOnly);
});

test("formatClock: HH:MM:SS with leading zeros", () => {
  assert.equal(formatClock(new Date(2026, 11, 8, 9, 5, 7)), "09:05:07");
  assert.equal(formatClock(new Date(2026, 11, 8, 23, 59, 0)), "23:59:00");
});

test("buildLine: the header text for each build state", () => {
  const at = new Date(2026, 11, 8, 9, 5, 7);
  assert.equal(buildLine({ state: "idle", builtAt: null, generation: null, generateMs: NaN }), "Not built yet");
  assert.equal(buildLine({ state: "invalid", builtAt: null, generation: null, generateMs: NaN }), "Settings invalid, nothing built yet");
  assert.equal(buildLine({ state: "generating", builtAt: at, generation: 13, generateMs: 9 }), "Generating…");
  assert.equal(buildLine({ state: "idle", builtAt: at, generation: 14, generateMs: 14.2 }), "Last build 09:05:07 · #14 · 14.2 ms");
  assert.equal(
    buildLine({ state: "invalid", builtAt: at, generation: 14, generateMs: 14.2 }),
    "Settings invalid; last build 09:05:07 · #14 · 14.2 ms",
  );
});

test("buildLine: missing numbers show a dash", () => {
  const at = new Date(2026, 11, 8, 9, 5, 7);
  assert.equal(buildLine({ state: "idle", builtAt: at, generation: undefined, generateMs: NaN }), "Last build 09:05:07 · #— · — ms");
});

test("presetSummary: layout, back, size in cm and speaker", () => {
  const preset = {
    layout: "4x12-oversized",
    backType: "closed",
    widthCm: 80,
    heightCm: 82,
    depthCm: 38,
    speakerName: 'Generic 12" high-power guitar speaker',
  };
  assert.equal(presetSummary(preset), '4x12 oversized · Closed back · 80 × 82 × 38 cm · Generic 12" high-power guitar speaker');
});

test("presetSummary: the slanted layout reads 4x12 slanted", () => {
  assert.equal(
    presetSummary({ layout: "4x12-slant", backType: "closed", widthCm: 77, heightCm: 75.5, depthCm: 36.5, speakerName: "Generic 12\" high-power guitar speaker" }),
    '4x12 slanted · Closed back · 77 × 75.5 × 36.5 cm · Generic 12" high-power guitar speaker',
  );
});

test("presetSummary: fractional sizes, a custom layout, and missing values", () => {
  assert.equal(
    presetSummary({ layout: "2x12", backType: "halfOpen", widthCm: 70.4, heightCm: 56.6, depthCm: 26.2, speakerName: "alnico" }),
    "2x12 · Half-open back · 70.4 × 56.6 × 26.2 cm · alnico",
  );
  assert.equal(
    presetSummary({ layout: "custom", backType: "open", widthCm: NaN, heightCm: 50, speakerName: "x" }),
    "Custom · Open back · — × 50 × — cm · x",
  );
});

test("presetOptions: a placeholder until a preset is loaded", () => {
  const presets = [{ name: "First" }, { name: "Second" }];
  assert.deepEqual(presetOptions(presets, -1), [
    { value: "-1", label: "Choose a cabinet preset…", disabled: true },
    { value: "0", label: "First", disabled: false },
    { value: "1", label: "Second", disabled: false },
  ]);
  assert.deepEqual(presetOptions(presets, 5).map((o) => o.value), ["-1", "0", "1"], "an index the list does not hold counts as none");
  assert.deepEqual(presetOptions(presets, 1).map((o) => o.value), ["0", "1"], "no placeholder once a preset is loaded");
  assert.deepEqual(presetOptions([], -1).map((o) => o.value), ["-1"]);
});
