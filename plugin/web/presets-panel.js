// presets-panel.js: the cabinet preset list at the top of the controls. The list and the loaded index come from the
// `presets` event (PARAMS.md §4). Choosing an entry sends loadPreset. The panel redraws from the event, not from the
// reply, as the snapshot panel does; a refused load is shown under the list. Nothing here computes acoustics.

import { el } from "./dom.js";
import { presetOptions, presetSummary } from "./view-model.js";

const NONE_LOADED = "Loading a preset sets the cabinet group. The mic and the output keep their settings.";

export function createPresetPanel({ root, nativeFunction }) {
  const loadPreset = nativeFunction("loadPreset");

  const label = el("label", { class: "ctl-label", for: "preset-select" }, "Cabinet preset");
  const badge = el(
    "span",
    { class: "badge badge-generic", hidden: true, title: "Built-in preset: generic values, approximated, not measured." },
    "generic / approximated",
  );
  const select = el("select", { id: "preset-select", disabled: true, "aria-describedby": "preset-summary" });
  const summary = el("p", { id: "preset-summary", class: "preset-summary" }, NONE_LOADED);
  const note = el("p", { class: "preset-note" });
  const source = el("p", { class: "preset-source" });
  const failure = el("p", { class: "issue", role: "alert", hidden: true });
  root.replaceChildren(el("div", { class: "ctl ctl-choice" }, el("div", { class: "ctl-head" }, label, badge), select), summary, note, source, failure);

  let presets = [];
  let loaded = -1;

  select.addEventListener("change", () => {
    const index = Number(select.value);
    if (!Number.isInteger(index) || index < 0) return;
    failure.hidden = true;
    Promise.resolve(loadPreset({ index }))
      .then((reply) => {
        if (reply && reply.ok === false) {
          failure.textContent = reply.error || "The preset could not be loaded.";
          failure.hidden = false;
          select.value = String(loaded); // the host still has the previous preset (or none) loaded
        }
      })
      .catch((err) => {
        console.warn("Boxwright: loadPreset failed", err);
        failure.textContent = "The preset could not be loaded.";
        failure.hidden = false;
      });
  });

  function show() {
    const current = loaded >= 0 && loaded < presets.length ? presets[loaded] : null;
    select.replaceChildren(...presetOptions(presets, loaded).map((o) => el("option", { value: o.value, disabled: o.disabled }, o.label)));
    select.value = String(current ? loaded : -1);
    select.disabled = presets.length === 0;
    badge.hidden = !(current && current.generic);
    summary.textContent = current ? presetSummary(current) : NONE_LOADED;
    note.textContent = current && current.note ? current.note : "";
    source.textContent = current && current.provenance ? current.provenance : "";
  }

  return {
    update(payload) {
      presets = Array.isArray(payload && payload.presets) ? payload.presets : [];
      loaded = payload && Number.isInteger(payload.loaded) ? payload.loaded : -1;
      failure.hidden = true;
      show();
    },
  };
}
