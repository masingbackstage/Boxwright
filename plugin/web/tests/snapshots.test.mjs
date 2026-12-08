// snapshots.test.mjs: the A/B snapshot panel (PARAMS.md §5). The rules in snapshot-model.js are checked directly. Store,
// recall and toggle are checked against the mock backend, which follows the same rules as the host.
// Run with: node --test tests/snapshots.test.mjs (Node 20, no browser; the timed tests take a few seconds).

import { test } from "node:test";
import assert from "node:assert/strict";
import { PARAMS } from "../params.js";
import { createMockBackend } from "../mock.js";
import {
  SAME_SETTING_TOLERANCE,
  SNAPSHOT_EXCLUDED_IDS,
  parseSnapshotsPayload,
  snapshotView,
  soundDiffers,
  toggleTarget,
} from "../snapshot-model.js";

// A parsed snapshot state, as parseSnapshotsPayload returns it.
const stateOf = ({ active = null, A = false, B = false, differs = false } = {}) => ({ active, filled: { A, B }, differs });

const specOf = (id) => PARAMS.find((spec) => spec.id === id);

// The parameters a snapshot holds (31 of the 34), in PARAMS order.
const snapshotParams = PARAMS.filter((spec) => !SNAPSHOT_EXCLUDED_IDS.includes(spec.id));

const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));

// Waits until the predicate holds, as the page does while it waits for a host event.
async function until(predicate, timeout = 3000) {
  const end = Date.now() + timeout;
  while (!predicate()) {
    assert.ok(Date.now() < end, "timed out waiting for the mock backend");
    await sleep(10);
  }
}

// A mock backend, a caller for its native functions, and the `snapshots` events it has sent.
function harness() {
  const backend = createMockBackend();
  const events = [];
  backend.addEventListener("snapshots", (payload) => events.push(payload));
  return { backend, events, call: (name, ...args) => backend.getNativeFunction(name)(...args) };
}

// A value that differs from the default, in the parameter's own units: the next choice, the other toggle state, or a
// point a third of the way along the range.
function differentValue(spec) {
  if (spec.type === "bool") return !spec.def;
  if (spec.type === "choice") return (spec.def + 1) % (spec.choices ?? spec.mockChoices).length;
  const value = spec.min + (spec.max - spec.min) * 0.37;
  return Math.abs(value - spec.def) < 1e-9 ? spec.max : value;
}

// A recalled float comes back through the normalised scale, so it may differ by rounding. Choices and toggles are exact.
function assertRecalled(spec, actual, stored) {
  const expected = spec.type === "bool" ? !!stored : stored;
  if (spec.type === "float") {
    assert.ok(Math.abs(actual - expected) <= 1e-9 * Math.max(1, Math.abs(expected)), `${spec.id}: ${actual} vs ${expected}`);
  } else {
    assert.equal(actual, expected, spec.id);
  }
}

// Parameters a recall can change while the configuration stays valid, so the one regeneration is the thing counted.
const RECALL_CHANGES = ["irLength", "normalization", "trimDelay", "micOffsetX", "micDistance", "micTilt", "fillFraction", "ampOutputResistance", "wiring", "mic", "grilleCloth"];

// ---------------------------------------------------------------- the pure rules

test("snapshot payload: a well-formed payload parses to the fields it carries", () => {
  assert.deepEqual(parseSnapshotsPayload({ active: "A", filled: { A: true, B: false }, differs: true }), {
    active: "A",
    filled: { A: true, B: false },
    differs: true,
  });
  assert.deepEqual(parseSnapshotsPayload({ active: null, filled: { A: false, B: false }, differs: false }), {
    active: null,
    filled: { A: false, B: false },
    differs: false,
  });
});

test("snapshot payload: unknown slots, missing flags and contradictions are rejected", () => {
  const bad = [
    null,
    "A",
    {},
    { active: "C", filled: { A: true, B: false }, differs: false },
    { active: "A", filled: { A: false, B: true }, differs: false }, // the active slot holds nothing
    { active: null, filled: { A: true, B: false }, differs: true }, // a difference with no active slot
    { active: null, filled: { A: "yes", B: false }, differs: false },
    { active: null, filled: { A: true }, differs: false },
    { active: null, filled: { A: false, B: false } },
  ];
  for (const payload of bad) assert.equal(parseSnapshotsPayload(payload), null, JSON.stringify(payload));
});

test("toggle target: with a slot active, the toggle recalls the other one", () => {
  assert.equal(toggleTarget(stateOf({ active: "A", A: true, B: true })), "B");
  assert.equal(toggleTarget(stateOf({ active: "B", A: true, B: true })), "A");
});

test("toggle target: with none active it recalls A when A holds a snapshot or when neither does, otherwise B", () => {
  assert.equal(toggleTarget(stateOf({ A: true })), "A");
  assert.equal(toggleTarget(stateOf({ A: true, B: true })), "A");
  assert.equal(toggleTarget(stateOf()), "A");
  assert.equal(toggleTarget(stateOf({ B: true })), "B");
});

test("sound differs: settings within the tolerance of the stored values do not differ", () => {
  const stored = { width: 0.5, mic: 0.25, irLength: 1 };
  const current = { width: 0.5 + SAME_SETTING_TOLERANCE / 2, mic: 0.25, irLength: 1 };
  assert.equal(soundDiffers(current, stored), false);
});

test("sound differs: a value beyond the tolerance, a missing key, an extra key or NaN differs", () => {
  const stored = { width: 0.5, mic: 0.25 };
  assert.equal(soundDiffers({ width: 0.5 + 2 * SAME_SETTING_TOLERANCE, mic: 0.25 }, stored), true);
  assert.equal(soundDiffers({ width: 0.5 }, stored), true); // a key missing
  assert.equal(soundDiffers({ width: 0.5, other: 0.25 }, stored), true); // a key the stored map lacks
  assert.equal(soundDiffers({ width: Number.NaN, mic: 0.25 }, stored), true);
});

test("snapshot view: an empty bank recalls neither slot, can store to both, and says that nothing is stored", () => {
  const view = snapshotView(stateOf());
  assert.deepEqual(view.slots.map((s) => [s.label, s.disabled]), [["empty", true], ["empty", true]]);
  assert.deepEqual(view.toggle, { target: "A", label: "Recall A", disabled: true });
  assert.match(view.status, /Nothing is stored yet/);
});

test("snapshot view: the active slot reads changed once the settings move, and the other stored slot reads stored", () => {
  const matching = snapshotView(stateOf({ active: "A", A: true, B: true }));
  assert.deepEqual(matching.slots.map((s) => s.label), ["active", "stored"]);
  assert.match(matching.status, /match/);
  const moved = snapshotView(stateOf({ active: "A", A: true, B: true, differs: true }));
  assert.deepEqual(moved.slots.map((s) => s.label), ["changed", "stored"]);
  assert.equal(moved.slots[0].changed, true);
  assert.match(moved.status, /changed since it was stored/);
});

test("snapshot view: the toggle names the slot it will recall, and is off when that slot is empty", () => {
  assert.deepEqual(snapshotView(stateOf({ active: "A", A: true })).toggle, { target: "B", label: "Switch to B", disabled: true });
  assert.deepEqual(snapshotView(stateOf({ active: "A", A: true, B: true })).toggle, { target: "B", label: "Switch to B", disabled: false });
});

// ---------------------------------------------------------------- store, recall and toggle, on the mock

test("mock: a store makes its slot active, and the payload has the shape PARAMS.md section 5 gives", async () => {
  const { backend, call, events } = harness();
  const reply = await call("storeSnapshot", { slot: "A" });
  assert.deepEqual(reply, { ok: true, slot: "A", error: "" });
  await until(() => events.length > 0);
  assert.deepEqual(events.at(-1), { active: "A", filled: { A: true, B: false }, differs: false });
  assert.deepEqual(parseSnapshotsPayload(events.at(-1)), events.at(-1));
  assert.deepEqual(backend.debug.snapshots(), events.at(-1));
});

test("mock: moving a parameter after a store reports differs, and recalling the slot clears it", async () => {
  const { backend, call, events } = harness();
  await call("storeSnapshot", { slot: "A" });
  const width = backend.debug.get("width");
  backend.debug.set("width", width + 9);
  await until(() => events.at(-1)?.differs === true);
  assert.equal(events.at(-1).active, "A");
  assert.deepEqual(await call("recallSnapshot", { slot: "A" }), { ok: true, slot: "A", error: "" });
  await until(() => events.at(-1)?.differs === false);
  assert.equal(backend.debug.get("width"), width);
});

test("mock: recall restores all 31 snapshot parameters and leaves mix, outputGain and bypass alone", async () => {
  const { backend, call } = harness();
  await call("storeSnapshot", { slot: "A" }); // the defaults
  for (const spec of snapshotParams) backend.debug.set(spec.id, differentValue(spec));
  backend.debug.set("mix", 40);
  backend.debug.set("outputGain", -6);
  backend.debug.set("bypass", true);
  assert.equal((await call("recallSnapshot", { slot: "A" })).ok, true);
  for (const spec of snapshotParams) assertRecalled(spec, backend.debug.get(spec.id), spec.def);
  assert.equal(backend.debug.get("mix"), 40);
  assert.equal(backend.debug.get("outputGain"), -6);
  assert.equal(backend.debug.get("bypass"), true);
  assert.equal(backend.debug.snapshots().differs, false);
});

test("mock: toggle recalls the other slot and stores nothing, so an unsaved edit is dropped rather than kept", async () => {
  const { backend, call } = harness();
  const width = backend.debug.get("width");
  await call("storeSnapshot", { slot: "A" }); // A holds the width as it is
  backend.debug.set("width", width + 9);
  await call("storeSnapshot", { slot: "B" }); // B holds width + 9, and B is active
  backend.debug.set("width", width + 18); // an unsaved edit to B
  assert.deepEqual(await call("toggleSnapshot", {}), { ok: true, slot: "A", error: "" });
  assert.equal(backend.debug.get("width"), width); // A's value
  assert.equal(backend.debug.snapshots().active, "A");
  assert.deepEqual(backend.debug.snapshots().filled, { A: true, B: true });
  // Nothing was stored on the way: B still recalls width + 9, not the edit.
  assert.deepEqual(await call("recallSnapshot", { slot: "B" }), { ok: true, slot: "B", error: "" });
  assert.equal(backend.debug.get("width"), width + 9);
});

test("mock: recalling an empty slot is refused and changes nothing; an unknown slot is refused too", async () => {
  const { backend, call } = harness();
  const width = backend.debug.get("width");
  const before = backend.debug.snapshots();
  const refused = await call("recallSnapshot", { slot: "B" });
  assert.equal(refused.ok, false);
  assert.equal(refused.slot, "B");
  assert.match(refused.error, /empty/);
  assert.equal((await call("storeSnapshot", { slot: "C" })).ok, false);
  assert.equal(backend.debug.get("width"), width);
  assert.deepEqual(backend.debug.snapshots(), before);
});

test("mock: a toggle with nothing stored refuses to recall A", async () => {
  const { call } = harness();
  const reply = await call("toggleSnapshot", {});
  assert.equal(reply.ok, false);
  assert.equal(reply.slot, "A");
  assert.match(reply.error, /empty/);
});

test("mock: one recall schedules one regeneration for the whole change", async () => {
  const { backend, call } = harness();
  await call("storeSnapshot", { slot: "A" });
  for (const id of RECALL_CHANGES) backend.debug.set(id, differentValue(specOf(id)));
  await sleep(900); // the edits' own regeneration has finished by now
  const before = backend.debug.generation();
  assert.equal((await call("recallSnapshot", { slot: "A" })).ok, true);
  await sleep(900);
  assert.equal(backend.debug.generation() - before, 1);
});

test("mock: a recall that changes nothing schedules no regeneration", async () => {
  const { backend, call } = harness();
  await call("storeSnapshot", { slot: "A" });
  assert.equal((await call("recallSnapshot", { slot: "A" })).ok, true);
  await sleep(900);
  assert.equal(backend.debug.generation(), 0);
});
