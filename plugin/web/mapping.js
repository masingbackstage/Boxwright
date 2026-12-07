// Pure helpers: value mapping, display formatting, input parsing, payload parsing and the mic-gizmo
// coordinate math. No DOM, no THREE, no bridge, so tests/mapping.test.mjs can run them in Node.
// Nothing here computes acoustics. The only arithmetic is unit conversion and gizmo geometry.

export function clamp(v, lo, hi) {
  return Math.min(hi, Math.max(lo, v));
}

// JUCE's NormalisableRange (juce_gui_extra/native/javascript/index.js, SliderState): the host sends
// scaled values, the controls work in normalised [0, 1]. These two functions mirror
// getNormalisedValue() and normalisedToScaledValue() exactly, so typed input lands on the same value
// the host would compute for a dragged slider.
export function scaledToNormalised(value, props) {
  const span = props.end - props.start;
  if (!(span > 0)) return 0;
  const skew = props.skew > 0 ? props.skew : 1;
  return Math.pow(clamp((value - props.start) / span, 0, 1), skew);
}

export function normalisedToScaled(norm, props) {
  const skew = props.skew > 0 ? props.skew : 1;
  return Math.pow(clamp(norm, 0, 1), 1 / skew) * (props.end - props.start) + props.start;
}

// Display string for a float parameter, e.g. "51.0 cm", "+0.0 dB", "0.10 Ω", "0.0°".
export function formatValue(spec, value) {
  if (!Number.isFinite(value)) return "—";
  const decimals = spec.decimals ?? 1;
  let text = value.toFixed(decimals);
  if (Object.is(Number(text), -0)) text = (0).toFixed(decimals);
  if (spec.signed && value > 0) text = "+" + text;
  if (!spec.unit) return text;
  return text + (spec.unitGap ?? " ") + spec.unit;
}

// Accepts "51", "51.5", "51,5" (decimal comma), "−20" (Unicode minus) and values with a unit suffix.
// Returns NaN when nothing numeric is present.
export function parseNumber(text) {
  if (typeof text !== "string") return Number(text);
  const normalised = text.replace(/−/g, "-").replace(",", ".");
  const match = normalised.match(/[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?/i);
  return match ? parseFloat(match[0]) : NaN;
}

// Mounting arrives as a choice name ("Rear-loaded") or as the zero-based choice index (0 = front).
// PARAMS.md does not pin the payload type, so both are accepted.
export function parseMounting(value) {
  if (typeof value === "number") return value === 1 ? "rear" : "front";
  return /rear/i.test(String(value ?? "")) ? "rear" : "front";
}

// Back type arrives as a choice name ("Half-open") or as the zero-based choice index (0 Closed, 1 Open, 2 Half-open).
export function parseBackType(value) {
  if (typeof value === "number") return ["closed", "open", "half"][value] ?? "closed";
  const text = String(value ?? "");
  if (/half/i.test(text)) return "half";
  if (/open/i.test(text)) return "open";
  return "closed";
}

// The micSpeaker choice index (0-based) clamped to the number of drivers, as the host does.
export function micDriverIndex(choiceIndex, driverCount) {
  if (!(driverCount > 0)) return 0;
  return clamp(Math.round(choiceIndex), 0, driverCount - 1);
}

// World (cabinet-frame, metres) position of the mic → micOffsetX/Y in cm relative to the selected
// cone centre. This is the metres→cm conversion the gizmo sends through setMicPosition.
export function micOffsetsCmFromWorld(worldX, worldY, driver) {
  return {
    offsetX: (worldX - driver.x) * 100,
    offsetY: (worldY - driver.y) * 100,
  };
}

// Parameter s of the point on the line {p + s·e} closest to the ray {o + t·d}, for a unit ray
// direction d and a unit line direction e. Used by the distance handle: the handle slides along the
// baffle normal, and s is the new z of the mic. Returns null for (nearly) parallel lines.
export function closestLineParam(origin, dir, linePoint, lineDir) {
  const w0 = [origin[0] - linePoint[0], origin[1] - linePoint[1], origin[2] - linePoint[2]];
  const a = dot(dir, dir);
  const b = dot(dir, lineDir);
  const c = dot(lineDir, lineDir);
  const dd = dot(dir, w0);
  const ee = dot(lineDir, w0);
  const denom = a * c - b * b;
  if (Math.abs(denom) < 1e-9) return null;
  return (a * ee - b * dd) / denom;
}

// Point where the ray o + t·d meets the plane z = zPlane, or null if the ray is parallel to it.
export function rayPointAtZ(origin, dir, zPlane) {
  if (Math.abs(dir[2]) < 1e-9) return null;
  const t = (zPlane - origin[2]) / dir[2];
  if (t < 0) return null;
  return [origin[0] + t * dir[0], origin[1] + t * dir[1], origin[2] + t * dir[2]];
}

// Distance (cm) after the mic moved from zOld to zNew (metres) along the baffle normal. The
// reference plane does not move with the mic, so the distance changes by exactly the z change.
export function distanceAfterMove(distanceCm, zOldM, zNewM, maxCm) {
  return clamp(distanceCm + (zNewM - zOldM) * 100, 0, maxCm);
}

export function dot(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// Frequency ↔ position on a log axis, shared by the response and impedance plots.
export function logPosition(freq, fMin, fMax) {
  return (Math.log10(freq) - Math.log10(fMin)) / (Math.log10(fMax) - Math.log10(fMin));
}

export function logFrequencyFromPosition(pos, fMin, fMax) {
  return Math.pow(10, Math.log10(fMin) + pos * (Math.log10(fMax) - Math.log10(fMin)));
}

// dB text without a negative zero: a value that rounds to 0.0 prints as "0.0 dB", as formatValue does.
export function formatDb(db, decimals = 1) {
  const text = db.toFixed(decimals);
  return (Object.is(Number(text), -0) ? (0).toFixed(decimals) : text) + " dB";
}

export function formatFrequency(hz) {
  if (!Number.isFinite(hz)) return "—";
  if (hz >= 1000) {
    const k = hz / 1000;
    return (k >= 10 ? k.toFixed(1) : k.toFixed(2)).replace(/\.?0+$/, "") + " kHz";
  }
  return (hz >= 100 ? hz.toFixed(0) : hz.toFixed(1)) + " Hz";
}
