// export.js: the export panel. exportIr (PARAMS.md §4) opens a save dialog in the plugin and answers
// { ok, path, error }. "Host" sample rate means the rate the last `ir` event reported, so the export
// is disabled until an IR has arrived, and also while the configuration is invalid.

import { el } from "./dom.js";
import { EXPORT_FORMATS, EXPORT_LENGTHS, EXPORT_RATES } from "./params.js";

export function createExport({ root, nativeFunction }) {
  const exportIr = nativeFunction("exportIr");
  let hostRate = null;
  let invalid = false;
  let busy = false;

  const hostOption = el("option", { value: "host" }, "Host");
  const rate = el(
    "select",
    { id: "export-rate", "aria-label": "Sample rate" },
    hostOption,
    ...EXPORT_RATES.map((r) => el("option", { value: String(r) }, `${r} Hz`)),
  );
  const length = el(
    "select",
    { id: "export-length", "aria-label": "Length" },
    ...EXPORT_LENGTHS.map((n) => el("option", { value: String(n) }, `${n} samples`)),
  );
  length.value = "2048";
  const format = el(
    "select",
    { id: "export-format", "aria-label": "Format" },
    ...EXPORT_FORMATS.map((f) => el("option", { value: f.id }, f.label)),
  );
  const button = el("button", { type: "button", class: "btn btn-primary", id: "export-button" }, "Export IR…");
  const hint = el("p", { class: "export-hint", hidden: "" });
  const result = el("p", { class: "export-result", role: "status", "aria-live": "polite" });

  root.append(
    field("Sample rate", rate),
    field("Length", length),
    field("Format", format),
    el("div", { class: "ctl-action" }, button),
    hint,
    result,
  );

  // The reason the button is off goes in its own line, so it never overwrites an export result.
  function updateEnabled() {
    const noRate = rate.value === "host" && !hostRate;
    button.disabled = busy || invalid || noRate;
    hint.hidden = !(invalid || noRate);
    if (invalid) hint.textContent = "Fix the configuration errors before exporting.";
    else if (noRate) hint.textContent = "Waiting for the first IR, which gives the host sample rate.";
  }

  button.addEventListener("click", async () => {
    if (busy) return;
    const sampleRate = rate.value === "host" ? hostRate : Number(rate.value);
    busy = true;
    button.disabled = true;
    result.textContent = "Choose where to save the file…";
    try {
      const reply = await exportIr({ sampleRate, length: Number(length.value), format: format.value });
      if (reply && reply.ok) result.textContent = `Saved to ${reply.path}`;
      else if (reply && reply.error) result.textContent = `Export failed: ${reply.error}`;
      else result.textContent = "Export cancelled.";
    } catch (err) {
      result.textContent = `Export failed: ${err && err.message ? err.message : err}`;
    } finally {
      busy = false;
      updateEnabled();
    }
  });

  rate.addEventListener("change", updateEnabled);

  return {
    setStatus(status) {
      invalid = status.state === "invalid";
      updateEnabled();
    },
    setIr(ir) {
      if (Number.isFinite(ir.sampleRate) && ir.sampleRate > 0) {
        hostRate = ir.sampleRate;
        hostOption.textContent = `Host (${hostRate} Hz)`;
      }
      updateEnabled();
    },
  };
}

function field(label, control) {
  return el("div", { class: "field" }, el("span", { class: "field-label" }, label), control);
}
