// diagnostics.js: the diagnostics panel (MODEL §13). The status line with its errors, the speaker and
// microphone names with the "generic / approximated" badge, and the numbers from the `diagnostics` event.
// The panel is a <details> element, so it collapses without script.
//
// Every number shown is the host's; this module only formats it.

import { el } from "./dom.js";
import { formatFrequency } from "./mapping.js";

const STATUS_TEXT = { idle: "Idle", generating: "Generating…", invalid: "Invalid" };
const GENERIC_TEXT = "generic / approximated";

export function createDiagnostics({ root }) {
  const pill = root.querySelector("#status-pill");
  // The summary line stays visible while the panel is collapsed, so the approximation flag is never hidden.
  const genericBadge = root.querySelector("#diag-generic");
  const body = root.querySelector(".panel-body");
  const errors = el("div", { class: "errors", role: "alert", hidden: "" });
  const sources = el("div", { class: "sources" });
  const facts = el("dl", { class: "facts" });
  const cone = el("p", { class: "list" });
  const cavity = el("p", { class: "list" });
  const warnings = el("ul", { class: "warnings" });
  body.append(errors, sources, facts, cavity, cone, warnings);

  function setStatus(status) {
    const state = Object.prototype.hasOwnProperty.call(STATUS_TEXT, status.state) ? status.state : "idle";
    pill.textContent = STATUS_TEXT[state];
    pill.className = `pill pill-${state}`;
    genericBadge.hidden = !status.generic;
    const list = Array.isArray(status.errors) ? status.errors : [];
    errors.hidden = list.length === 0;
    errors.replaceChildren(...list.map((text) => el("p", { class: "error" }, text)));
    sources.replaceChildren(
      sourceRow("Speaker", status.speakerName, status.speakerProvenance, status.generic),
      sourceRow("Microphone", status.micName, null, status.generic),
    );
  }

  function setDiagnostics(d) {
    facts.replaceChildren(
      ...[
        ["Generation", `#${d.generation} · ${num(d.generateMs, 1)} ms`],
        ["fc · Qtc", `${num(d.fc, 1)} Hz · ${num(d.Qtc, 2)}`],
        ["Front cavity", `${num(d.frontCavityHz, 0)} Hz`],
        ["Opening resonance", d.openingResonanceHz == null ? "none (closed back)" : `${num(d.openingResonanceHz, 1)} Hz`],
        ["Net volume", `${num(d.netVolumeL, 1)} L`],
        ["Compliance", `${exp(d.complianceM3PerPa)} m³/Pa`],
        ["Bulk delay", `${num(d.bulkDelayMs, 2)} ms`],
        ["FFT size", num(d.nfft, 0)],
        ["Tail residual", `${num(d.tailResidualDb, 1)} dB`],
        ["Truncated energy", `${num(d.truncatedEnergyDb, 1)} dB`],
        ["Applied gain", `${signed(d.appliedGainDb)} dB`],
      ].flatMap(([label, value]) => [el("dt", {}, label), el("dd", {}, value)]),
    );
    const modes = (Array.isArray(d.cavityModes) ? d.cavityModes : [])
      .slice(0, 6)
      .map((m) => `(${m.nx} ${m.ny} ${m.nz}) ${formatFrequency(m.f)}`);
    cavity.textContent = `Cavity modes: ${modes.length ? modes.join(" · ") : "—"}`;
    const coneModes = Array.isArray(d.coneModesHz) ? d.coneModesHz.map(formatFrequency) : [];
    cone.textContent = `Cone modes: ${coneModes.length ? coneModes.join(" · ") : "—"}`;
    warnings.replaceChildren(...(Array.isArray(d.warnings) ? d.warnings : []).map((text) => el("li", {}, text)));
  }

  return { setStatus, setDiagnostics };
}

function sourceRow(label, name, provenance, generic) {
  return el(
    "div",
    { class: "source" },
    el("span", { class: "source-label" }, label),
    el("span", { class: "source-name" }, name || "—"),
    generic ? el("span", { class: "badge badge-generic", title: "Generic preset: values are approximated, not measured." }, GENERIC_TEXT) : null,
    provenance && provenance !== GENERIC_TEXT ? el("span", { class: "source-prov" }, provenance) : null,
  );
}

function num(value, digits) {
  return Number.isFinite(value) ? value.toFixed(digits) : "—";
}

function exp(value) {
  return Number.isFinite(value) ? value.toExponential(2) : "—";
}

function signed(value) {
  if (!Number.isFinite(value)) return "—";
  return (value > 0 ? "+" : "") + value.toFixed(1);
}
