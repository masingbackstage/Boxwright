// snapshot-model.js: the pure logic of the A/B snapshot panel (PARAMS.md §5). No DOM and no bridge, so Node can test it.
//
// The host owns the snapshots. Its `snapshots` event says which slot is active, which slots hold a snapshot, and whether the
// current settings differ from the active slot. This module checks that payload and says what the panel shows. It decides
// nothing about the sound, and it stores nothing.

export const SNAPSHOT_SLOTS = ["A", "B"];

// What a snapshot leaves out (PARAMS.md §5): the monitoring controls, which are not part of the IR.
export const SNAPSHOT_EXCLUDED_IDS = ["mix", "outputGain", "bypass"];

// Two normalised values count as the same setting when they differ by no more than this (PARAMS.md §5). The host stores
// 32-bit floats, so a recall can land one rounding step away from the value that was stored.
export const SAME_SETTING_TOLERANCE = 1e-5;

// The text of each slot state (PARAMS.md §5): empty; stored (holds a snapshot, not the active one); active (the active
// slot, and the settings match it); changed (the active slot, but the settings have moved since it was stored).
export const CHIP_LABEL = { empty: "empty", stored: "stored", active: "active", changed: "changed" };

// The `snapshots` event (PARAMS.md §4), checked. Returns { active, filled: { A, B }, differs }, or null when the payload is not
// that shape or contradicts itself (an active slot that holds nothing, or a difference with no active slot).
export function parseSnapshotsPayload(payload) {
  if (!payload || typeof payload !== "object") return null;
  const { active, filled, differs } = payload;
  if (active !== null && !SNAPSHOT_SLOTS.includes(active)) return null;
  if (!filled || typeof filled !== "object" || typeof differs !== "boolean") return null;
  const state = { active, filled: {}, differs };
  for (const slot of SNAPSHOT_SLOTS) {
    if (typeof filled[slot] !== "boolean") return null;
    state.filled[slot] = filled[slot];
  }
  if (active !== null && !state.filled[active]) return null;
  if (active === null && differs) return null;
  return state;
}

// The slot the one-click toggle recalls (PARAMS.md §5): the slot that is not active. With none active, A when it holds a
// snapshot, or when neither does; otherwise B.
export function toggleTarget(state) {
  if (state.active === "A") return "B";
  if (state.active === "B") return "A";
  return state.filled.A || !state.filled.B ? "A" : "B";
}

// Whether the settings differ from a stored snapshot. Both maps go from parameter ID to normalised value (0–1). The same IDs
// must be present in both, or the settings differ.
export function soundDiffers(current, stored, tolerance = SAME_SETTING_TOLERANCE) {
  if (Object.keys(current).length !== Object.keys(stored).length) return true;
  // "not within tolerance" rather than "beyond tolerance": a NaN then counts as different, never as the same.
  return Object.keys(stored).some((id) => !(id in current) || !(Math.abs(current[id] - stored[id]) <= tolerance));
}

// What the panel shows for a parsed state: one entry per slot, the toggle and the status line.
export function snapshotView(state) {
  const slots = SNAPSHOT_SLOTS.map((slot) => {
    const active = state.active === slot;
    const changed = active && state.differs;
    const chip = !state.filled[slot] ? "empty" : changed ? "changed" : active ? "active" : "stored";
    return { slot, active, changed, disabled: !state.filled[slot], chip, label: CHIP_LABEL[chip] };
  });
  const target = toggleTarget(state);
  return {
    slots,
    toggle: {
      target,
      label: state.active === null ? `Recall ${target}` : `Switch to ${target}`,
      disabled: !state.filled[target],
    },
    status: statusText(state),
  };
}

function statusText(state) {
  if (state.active !== null) {
    return state.differs
      ? `${state.active} is active, and the settings have changed since it was stored.`
      : `${state.active} is active. The settings match it.`;
  }
  return SNAPSHOT_SLOTS.some((slot) => state.filled[slot])
    ? "No slot is active. Recall A or B, or store the current settings."
    : "Nothing is stored yet. Store the current settings in A or B.";
}
