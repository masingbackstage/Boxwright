// main.js: boot. Creates the bridge (the plugin host, or the mock when the page runs in a plain browser),
// builds the panels, routes the host's events to them and asks the host for its current state.
// Nothing here computes acoustics; it only connects the panels to the bridge.

import { createBridge } from "./bridge.js";
import { createControls } from "./controls.js";
import { createDiagnostics } from "./diagnostics.js";
import { createExport } from "./export.js";
import { createPlots } from "./plots.js";
import { createSnapshots } from "./snapshots.js";
import { createView3D } from "./view3d.js";

// Changing these changes which driver the gizmo uses or where its reference plane sits. The geometry event
// carries the same change; refreshing on the control's own change keeps the gizmo in step with the sliders.
const GIZMO_CONTEXT_IDS = new Set(["micSpeaker", "micDistance"]);

const $ = (selector) => document.querySelector(selector);

async function boot() {
  const bridge = await createBridge();
  document.body.dataset.backend = bridge.kind;
  const badge = $("#backend-badge");
  if (bridge.kind === "mock") {
    badge.hidden = false;
    badge.textContent = bridge.label;
    window.__BOXWRIGHT_MOCK__ = bridge.debug; // used by tests and screenshots; mock only
  }

  const nativeFunction = (name) => bridge.nativeFunction(name);
  let controls = null;

  const plots = createPlots({ canvas: $("#plot-canvas"), readout: $("#plot-readout"), onModeChange: showMode });
  const diagnostics = createDiagnostics({ root: $("#diagnostics") });
  const exporter = createExport({ root: $("#export-body"), nativeFunction });
  const snapshots = createSnapshots({ root: $("#snapshots-body"), nativeFunction });
  const view = createView3D({
    container: $("#view3d"),
    nativeFunction,
    getMicContext: () => (controls ? controls.micContext() : null),
    onStatusText: (text) => {
      $("#view-caption").textContent = text;
    },
  });
  controls = createControls({
    bridge,
    root: $("#controls-body"),
    nativeFunction,
    onChanged: (id) => {
      if (GIZMO_CONTEXT_IDS.has(id)) view.refreshGizmo();
    },
  });

  const tabs = [...document.querySelectorAll("[data-plot-mode]")];
  function showMode(mode) {
    for (const tab of tabs) {
      const selected = tab.dataset.plotMode === mode;
      tab.setAttribute("aria-selected", String(selected));
      tab.tabIndex = selected ? 0 : -1;
    }
  }
  for (const tab of tabs) tab.addEventListener("click", () => plots.setMode(tab.dataset.plotMode));
  showMode(plots.getMode());

  $("#reset-view").addEventListener("click", () => view.resetView());
  if (bridge.kind === "mock") {
    // Test hook, mock only: projects a world point in metres to CSS pixels in the 3D view.
    window.__BOXWRIGHT_VIEW__ = { screenOf: (x, y, z) => view.screenOf(x, y, z) };
  }

  bridge.onEvent("geometry", (geometry) => view.setGeometry(geometry));
  bridge.onEvent("diagnostics", (d) => {
    plots.setDiagnostics(d);
    diagnostics.setDiagnostics(d);
  });
  bridge.onEvent("ir", (ir) => {
    // The IR is decimated for display; its full length is the irLength parameter (PARAMS.md §1).
    plots.setIr(ir, Number(controls.choiceText("irLength")) || (ir.samples ? ir.samples.length : null));
    exporter.setIr(ir);
  });
  bridge.onEvent("status", (status) => {
    diagnostics.setStatus(status);
    controls.setGeneric(!!status.generic);
    exporter.setStatus(status);
  });
  bridge.onEvent("snapshots", (payload) => snapshots.update(payload));

  // The host answers with its current geometry, status, diagnostics, IR and snapshot status.
  Promise.resolve(nativeFunction("requestState")({})).catch((err) => console.error("Boxwright: requestState failed", err));
}

boot().catch((err) => {
  console.error("Boxwright: UI failed to start", err);
  document.body.dataset.error = String(err && err.message ? err.message : err);
});
