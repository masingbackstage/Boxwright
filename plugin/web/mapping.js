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

// Point where the ray o + t·d meets the plane through `point` with normal `normal`, or null when the ray is (nearly)
// parallel to the plane or the plane is behind the ray origin. With normal (0, 0, 1) this is rayPointAtZ.
export function rayPointOnPlane(origin, dir, point, normal) {
  const denom = dot(dir, normal);
  if (Math.abs(denom) < 1e-9) return null;
  const t = dot([point[0] - origin[0], point[1] - origin[1], point[2] - origin[2]], normal) / denom;
  if (t < 0) return null;
  return [origin[0] + t * dir[0], origin[1] + t * dir[1], origin[2] + t * dir[2]];
}

// The front plane of a driver on the slanted layout (MODEL §5.6.1; plugin/src/EventPayloads.cpp, driverPlaneOf). Above the
// hinge at y = hingeY the baffle leans back by slantDeg: a driver there sits at frontZ = −(y − hingeY)·tan θ, and its axis
// is tilted by tilt = θ toward +y. Every other driver is on the flat baffle (frontZ 0, tilt 0), and so is every driver when
// slantDeg is 0.
export function slantedFront({ y, hingeY, slantDeg }) {
  if (!(slantDeg > 0) || !(y >= hingeY)) return { frontZ: 0, tilt: 0 };
  const theta = (slantDeg * Math.PI) / 180;
  return { frontZ: -(y - hingeY) * Math.tan(theta), tilt: slantDeg };
}

// The front plane of a driver in cabinet coordinates (EventPayloads.cpp, DriverPlane): the centre (x, y, frontZ), the unit
// vector "across" = (0, cos θ, −sin θ) in the plane and the unit axis n = (0, sin θ, cos θ), with θ = tilt. A flat driver
// has the identity frame (across = ŷ, n = ẑ). The x axis is the cabinet's x axis in every frame.
export function driverFrame({ x, y, frontZ = 0, tilt = 0 }) {
  const theta = (tilt * Math.PI) / 180;
  const s = Math.sin(theta);
  const c = Math.cos(theta);
  return { centre: [x, y, frontZ], across: [0, c, 0 - s], axis: [0, s, c] };
}

// A point given by offsets [x, across, axis] (metres) in a driver's frame, in cabinet coordinates (EventPayloads.cpp, planePoint).
export function framePoint(frame, [qx, qy, qz]) {
  return [
    frame.centre[0] + qx,
    frame.centre[1] + frame.across[1] * qy + frame.axis[1] * qz,
    frame.centre[2] + frame.across[2] * qy + frame.axis[2] * qz,
  ];
}

// The inverse of framePoint: a cabinet-frame point as offsets [x, across, axis] (metres) in the driver's frame.
export function frameCoords(frame, point) {
  const d = [point[0] - frame.centre[0], point[1] - frame.centre[1], point[2] - frame.centre[2]];
  return [d[0], dot(d, frame.across), dot(d, frame.axis)];
}

// A direction given in a driver's frame, in cabinet coordinates (EventPayloads.cpp, planeDirection).
export function frameDirection(frame, [vx, vy, vz]) {
  return [vx, frame.across[1] * vy + frame.axis[1] * vz, frame.across[2] * vy + frame.axis[2] * vz];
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
