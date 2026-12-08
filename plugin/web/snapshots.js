// snapshots.js: the A/B snapshot panel (PARAMS.md §5). It sends the snapshot natives and shows the host's `snapshots`
// event. It keeps no snapshot of its own: the host holds both slots and says which one is active and whether the
// settings still match it. What the panel shows is worked out in snapshot-model.js.

import { el } from "./dom.js";
import { SNAPSHOT_SLOTS, parseSnapshotsPayload, snapshotView } from "./snapshot-model.js";

export function createSnapshots({ root, nativeFunction }) {
  const storeSnapshot = nativeFunction("storeSnapshot");
  const recallSnapshot = nativeFunction("recallSnapshot");
  const toggleSnapshot = nativeFunction("toggleSnapshot");
  let view = null; // the last valid `snapshots` event, or null until the host has sent one
  let busy = false; // a request is in flight: the buttons stay off until the host has answered

  const rows = {};
  for (const slot of SNAPSHOT_SLOTS) {
    const chip = el("span", { class: "snap-chip" });
    const recall = el("button", { type: "button", class: "btn btn-small", "data-recall": slot }, `Recall ${slot}`);
    const store = el("button", { type: "button", class: "btn btn-small", "data-store": slot }, `Store to ${slot}`);
    recall.addEventListener("click", () => request(recallSnapshot, { slot }));
    store.addEventListener("click", () => request(storeSnapshot, { slot }));
    rows[slot] = { chip, recall, store };
  }
  const toggle = el("button", { type: "button", class: "btn btn-primary", id: "snapshot-toggle" }, "Recall A");
  toggle.addEventListener("click", () => request(toggleSnapshot, {}));
  const status = el("p", { class: "snap-status", "aria-live": "polite" });
  const error = el("p", { class: "snap-error", role: "alert", hidden: true });

  root.append(
    el(
      "div",
      { class: "snap-grid" },
      ...SNAPSHOT_SLOTS.map((slot) =>
        el("div", { class: "snap-row", "data-slot": slot }, el("span", { class: "snap-name" }, slot), rows[slot].chip, rows[slot].recall, rows[slot].store),
      ),
    ),
    el("div", { class: "ctl-action" }, toggle),
    status,
    error,
  );
  render();

  // The host answers { ok, slot, error }. The panel redraws from the snapshots event, not from the answer.
  async function request(native, args) {
    if (busy) return;
    busy = true;
    showError("");
    render();
    try {
      const reply = await native(args);
      if (!reply || !reply.ok) showError(reply && reply.error ? reply.error : "The host did not carry out the request.");
    } catch (err) {
      showError(`Snapshot request failed: ${err && err.message ? err.message : err}`);
    } finally {
      busy = false;
      render();
    }
  }

  function showError(text) {
    error.textContent = text;
    error.hidden = text === "";
  }

  function render() {
    const shown = view ? snapshotView(view) : null;
    const ready = shown !== null && !busy;
    for (const slot of SNAPSHOT_SLOTS) {
      const info = shown ? shown.slots.find((s) => s.slot === slot) : null;
      const row = rows[slot];
      row.chip.textContent = info ? info.label : "";
      row.chip.dataset.chip = info ? info.chip : "";
      row.recall.disabled = !ready || info.disabled;
      row.store.disabled = !ready;
    }
    toggle.textContent = shown ? shown.toggle.label : "Recall A";
    toggle.disabled = !ready || shown.toggle.disabled;
    status.textContent = shown ? shown.status : "Waiting for the host.";
  }

  return {
    update(payload) {
      const parsed = parseSnapshotsPayload(payload);
      if (!parsed) {
        showError("The host sent a snapshot status this page does not understand.");
        return;
      }
      view = parsed;
      render();
    },
  };
}
