// Unit tests for mapping.js: value mapping, display text, input parsing, payload parsing and the mic-gizmo
// coordinate math. Node 20, no browser: `node --test tests/mapping.test.mjs`.
// Test names are ASCII only (ctest-style filters on Windows mangle other characters).

import { test } from "node:test";
import assert from "node:assert/strict";
import {
  clamp,
  closestLineParam,
  distanceAfterMove,
  dot,
  formatDb,
  formatFrequency,
  formatValue,
  logFrequencyFromPosition,
  logPosition,
  micDriverIndex,
  micOffsetsCmFromWorld,
  normalisedToScaled,
  parseBackType,
  parseMounting,
  parseNumber,
  rayPointAtZ,
  scaledToNormalised,
} from "../mapping.js";

const near = (actual, expected, tol = 1e-9) => assert.ok(Math.abs(actual - expected) <= tol, `${actual} != ${expected}`);

test("clamp limits a value to the closed interval", () => {
  assert.equal(clamp(-1, 0, 10), 0);
  assert.equal(clamp(11, 0, 10), 10);
  assert.equal(clamp(4, 0, 10), 4);
});

test("scaledToNormalised follows JUCE for a linear range", () => {
  const props = { start: 25, end: 120, skew: 1 };
  near(scaledToNormalised(25, props), 0);
  near(scaledToNormalised(120, props), 1);
  near(scaledToNormalised(72.5, props), 0.5);
});

test("scaledToNormalised and normalisedToScaled invert each other for a skewed range", () => {
  // ampOutputResistance: 0-50 with skew 0.2 (params.js); the UI and the host share this mapping.
  const props = { start: 0, end: 50, skew: 0.2 };
  near(normalisedToScaled(0.5, props), 1.5625, 1e-9); // 0.5^5 * 50
  for (const value of [0, 0.1, 2, 17.5, 50]) {
    near(normalisedToScaled(scaledToNormalised(value, props), props), value, 1e-9);
  }
});

test("scaledToNormalised treats a degenerate range as zero and clamps out-of-range input", () => {
  assert.equal(scaledToNormalised(5, { start: 3, end: 3, skew: 1 }), 0);
  near(scaledToNormalised(-10, { start: 0, end: 50, skew: 1 }), 0);
  near(scaledToNormalised(80, { start: 0, end: 50, skew: 1 }), 1);
});

test("formatValue shows the decimals and unit, with a gap unless the spec sets none", () => {
  assert.equal(formatValue({ unit: "cm", decimals: 1 }, 51), "51.0 cm");
  assert.equal(formatValue({ unit: "°", unitGap: "", decimals: 1 }, 0), "0.0°");
  assert.equal(formatValue({ decimals: 0 }, 99.6), "100");
});

test("formatValue signs positive gains and never prints a negative zero", () => {
  assert.equal(formatValue({ unit: "dB", decimals: 1, signed: true }, 3), "+3.0 dB");
  assert.equal(formatValue({ unit: "dB", decimals: 1, signed: true }, -0.04), "0.0 dB");
  assert.equal(formatValue({ unit: "dB", decimals: 1, signed: true }, -2.5), "-2.5 dB");
  assert.equal(formatValue({ unit: "cm", decimals: 1 }, NaN), "—");
});

test("parseNumber accepts a decimal comma, a Unicode minus and a unit suffix", () => {
  assert.equal(parseNumber("51,5"), 51.5);
  assert.equal(parseNumber("−20"), -20);
  assert.equal(parseNumber(" 12.5 cm "), 12.5);
  assert.equal(parseNumber("1e3"), 1000);
  assert.equal(parseNumber(7), 7);
  assert.ok(Number.isNaN(parseNumber("abc")));
});

test("parseMounting accepts a choice name or a zero-based index", () => {
  assert.equal(parseMounting("Rear-loaded"), "rear");
  assert.equal(parseMounting(1), "rear");
  assert.equal(parseMounting("Front-loaded"), "front");
  assert.equal(parseMounting(0), "front");
  assert.equal(parseMounting(undefined), "front");
});

test("parseBackType accepts a choice name or a zero-based index", () => {
  assert.equal(parseBackType("Half-open"), "half");
  assert.equal(parseBackType(2), "half");
  assert.equal(parseBackType("Open"), "open");
  assert.equal(parseBackType(1), "open");
  assert.equal(parseBackType("Closed"), "closed");
  assert.equal(parseBackType(undefined), "closed");
});

test("micDriverIndex clamps the choice to the number of drivers", () => {
  assert.equal(micDriverIndex(3, 2), 1);
  assert.equal(micDriverIndex(-1, 4), 0);
  assert.equal(micDriverIndex(2.4, 4), 2);
  assert.equal(micDriverIndex(2, 0), 0);
});

test("micOffsetsCmFromWorld converts metres to centimetres from the driver centre", () => {
  const { offsetX, offsetY } = micOffsetsCmFromWorld(0.3, 0.2, { x: 0.25, y: 0.23 });
  near(offsetX, 5, 1e-9);
  near(offsetY, -3, 1e-9);
});

test("closestLineParam finds the crossing parameter of a line and a ray", () => {
  // The ray runs along +x at z = 1; the line runs along +z through x = 0.5. They meet at z = 1.
  near(closestLineParam([0, 0, 1], [1, 0, 0], [0.5, 0, 0], [0, 0, 1]), 1);
});

test("closestLineParam returns null for parallel lines", () => {
  assert.equal(closestLineParam([0, 0, 0], [0, 0, 1], [1, 0, 0], [0, 0, 1]), null);
});

test("rayPointAtZ returns the hit point on a plane in front of the ray origin", () => {
  const hit = rayPointAtZ([0, 0, 1], [0, 0, -1], -0.05);
  near(hit[0], 0);
  near(hit[1], 0);
  near(hit[2], -0.05);
});

test("rayPointAtZ returns null for a ray parallel to the plane or pointing away from it", () => {
  assert.equal(rayPointAtZ([0, 0, 0], [1, 0, 0], 0.1), null);
  assert.equal(rayPointAtZ([0, 0, 1], [0, 0, 1], 0), null);
});

test("distanceAfterMove changes the distance by the z change in centimetres and clamps it", () => {
  near(distanceAfterMove(2, -0.05, -0.04, 100), 3, 1e-9);
  assert.equal(distanceAfterMove(99, 0, 0.05, 100), 100);
  assert.equal(distanceAfterMove(1, 0, -0.05, 100), 0);
});

test("dot multiplies and sums three components", () => {
  assert.equal(dot([1, 2, 3], [4, 5, 6]), 32);
});

test("logPosition maps 20 Hz to 0 and 20 kHz to 1 on a log axis", () => {
  near(logPosition(20, 20, 20000), 0);
  near(logPosition(20000, 20, 20000), 1);
  near(logPosition(Math.sqrt(20 * 20000), 20, 20000), 0.5, 1e-12);
});

test("logFrequencyFromPosition inverts logPosition", () => {
  for (const p of [0, 0.25, 0.5, 0.9, 1]) {
    near(logPosition(logFrequencyFromPosition(p, 20, 20000), 20, 20000), p, 1e-12);
  }
});

test("formatFrequency uses Hz below 1 kHz and kHz above", () => {
  assert.equal(formatFrequency(20), "20.0 Hz");
  assert.equal(formatFrequency(46.66), "46.7 Hz");
  assert.equal(formatFrequency(118.6), "119 Hz");
  assert.equal(formatFrequency(1000), "1 kHz");
  assert.equal(formatFrequency(2500), "2.5 kHz");
  assert.equal(formatFrequency(10000), "10 kHz");
  assert.equal(formatFrequency(20000), "20 kHz");
  assert.equal(formatFrequency(NaN), "—");
});

test("formatDb keeps the sign and never prints a negative zero", () => {
  assert.equal(formatDb(-0.04), "0.0 dB");
  assert.equal(formatDb(-0.1), "-0.1 dB");
  assert.equal(formatDb(3.14159, 2), "3.14 dB");
});
