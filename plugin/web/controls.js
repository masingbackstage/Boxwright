// controls.js: one control for each parameter in plugin/PARAMS.md §1 (39 of them), bound through the
// bridge. The host is authoritative: ranges, choice lists and values come from the JUCE states.
//
// Floats are sliders. The thumb is in normalised space, so the host's skew applies (JUCE's
// NormalisableRange); the readout shows the scaled value with its unit. One drag is one gesture
// (sliderDragStarted … sliderDragEnded), and the values sent during it are coalesced to one per frame.
// Double-click the readout (or press Enter on it) to type a value; it is clamped to the host's range.
// Choices are <select>s filled from the host's choice list. Booleans are switches.
// A validation message about a control is shown under that control (setIssues; view-model.js).
//
// Nothing here computes acoustics: this module only maps values to controls and back.

import { el } from "./dom.js";
import { GROUPS, PARAMS } from "./params.js";
import { clamp, formatValue, normalisedToScaled, parseNumber, scaledToNormalised } from "./mapping.js";
import { controlsForError, readableError } from "./view-model.js";

const GESTURE_KEYS = new Set(["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown", "PageUp", "PageDown", "Home", "End"]);

// Shown under the panel switch at all times (PARAMS.md §1): the regeneration cost is the same whether or not the switch is on
// at the moment the user looks at it, so the note is not tied to the switch's state.
const PANEL_WARNING = "Panel vibration makes regeneration much slower: about 10 s more on a 1x12 and about 90 s on a 4x12 (48 kHz).";

// The line under a control that carries the validation messages about it.
function issueLine() {
  return el("p", { class: "ctl-issue", hidden: true });
}

export function createControls({ bridge, root, nativeFunction, onChanged = () => {} }) {
  const bindings = new Map(); // id → { valueOf(), text?() }
  const genericBadges = [];
  const issueSlots = new Map(); // id → { row, issue, input }

  for (const group of GROUPS) {
    const section = el("section", { class: "group", "aria-labelledby": `grp-${group.id}` });
    section.append(el("h2", { class: "group-title", id: `grp-${group.id}` }, group.title));
    if (group.id === "cabinet") section.append(typicalSizeRow());
    for (const spec of PARAMS) {
      if (spec.group !== group.id) continue;
      section.append(spec.type === "float" ? floatRow(spec) : spec.type === "choice" ? choiceRow(spec) : boolRow(spec));
      if (spec.id === "enablePanels") section.append(el("p", { class: "ctl-note" }, PANEL_WARNING));
    }
    root.append(section);
  }

  function typicalSizeRow() {
    const useTypicalSize = nativeFunction("useTypicalSize");
    const button = el(
      "button",
      {
        type: "button",
        class: "btn",
        id: "use-typical-size",
        title: "Sets width, height and depth to typical external dimensions for the selected layout.",
      },
      "Use typical size",
    );
    button.addEventListener("click", () => {
      Promise.resolve(useTypicalSize({})).catch((err) => console.warn("Boxwright: useTypicalSize failed", err));
    });
    return el("div", { class: "ctl-action" }, button);
  }

  // ---------------------------------------------------------------- float → slider
  function floatRow(spec) {
    const state = bridge.getSliderState(spec.id);
    const inputId = `ctl-${spec.id}`;
    const readout = el("span", { class: "ctl-value", tabindex: "0", title: "Double-click (or press Enter) to type a value" }, "—");
    const head = el("div", { class: "ctl-head" }, el("label", { class: "ctl-label", for: inputId }, spec.label), readout);
    const slider = el("input", { type: "range", id: inputId, min: "0", max: "1", step: "any", value: "0", disabled: "" });
    const issue = issueLine();
    const row = el("div", { class: "ctl ctl-float", "data-param": spec.id, "data-ready": "false", title: spec.help }, head, slider, issue);
    issueSlots.set(spec.id, { row, issue, input: slider });

    let ready = false;
    let dragging = false;
    let typing = false;
    let pending = null;
    let frame = 0;
    const props = () => state.properties;

    function showHost() {
      if (!ready || dragging) return;
      slider.value = String(state.getNormalisedValue());
      readout.textContent = formatValue(spec, state.getScaledValue());
      slider.setAttribute("aria-valuetext", readout.textContent);
    }

    state.propertiesChangedEvent.addListener(() => {
      ready = true;
      slider.disabled = false;
      row.dataset.ready = "true";
      showHost();
    });
    state.valueChangedEvent.addListener(() => {
      showHost();
      onChanged(spec.id);
    });

    const sendPending = () => {
      frame = 0;
      if (pending === null) return;
      const n = pending;
      pending = null;
      state.setNormalisedValue(n);
    };
    const queueValue = (n) => {
      pending = n;
      if (!frame) frame = requestAnimationFrame(sendPending);
    };
    const beginGesture = () => {
      if (dragging || !ready) return;
      dragging = true;
      state.sliderDragStarted();
    };
    // The readout and thumb keep the last value the user set; the host's echo updates them afterwards.
    const endGesture = () => {
      if (!dragging) return;
      if (frame) {
        cancelAnimationFrame(frame);
        frame = 0;
      }
      sendPending();
      dragging = false;
      state.sliderDragEnded();
    };

    slider.addEventListener("pointerdown", beginGesture);
    slider.addEventListener("keydown", (event) => {
      if (GESTURE_KEYS.has(event.key)) beginGesture();
    });
    slider.addEventListener("keyup", (event) => {
      if (GESTURE_KEYS.has(event.key)) endGesture();
    });
    slider.addEventListener("blur", endGesture);
    slider.addEventListener("input", () => {
      if (!ready) return;
      beginGesture();
      const n = Number(slider.value);
      readout.textContent = formatValue(spec, normalisedToScaled(n, props()));
      queueValue(n);
    });
    window.addEventListener("pointerup", endGesture);
    window.addEventListener("pointercancel", endGesture);

    // Typing: the readout becomes a text field; Enter or blur commits, Escape cancels.
    const startTyping = () => {
      if (!ready || typing || dragging) return;
      typing = true;
      const field = el("input", {
        type: "text",
        class: "ctl-edit",
        inputmode: "decimal",
        "aria-label": spec.unit ? `${spec.label} (${spec.unit})` : spec.label,
        value: state.getScaledValue().toFixed(spec.decimals ?? 1),
      });
      head.replaceChild(field, readout);
      field.focus();
      field.select();
      let settled = false;
      const finish = (commit, refocus) => {
        if (settled) return;
        settled = true;
        const text = field.value;
        if (field.parentNode === head) head.replaceChild(readout, field);
        typing = false;
        if (refocus) readout.focus();
        if (commit) applyTyped(text);
        else showHost();
      };
      field.addEventListener("keydown", (event) => {
        if (event.key === "Enter") {
          event.preventDefault();
          finish(true, true);
        } else if (event.key === "Escape") {
          event.preventDefault();
          finish(false, true);
        }
      });
      field.addEventListener("blur", () => finish(true, false));
    };
    const applyTyped = (text) => {
      const value = parseNumber(text);
      if (!Number.isFinite(value) || !ready) {
        showHost();
        return;
      }
      const p = props();
      const v = clamp(value, p.start, p.end);
      state.sliderDragStarted();
      state.setNormalisedValue(scaledToNormalised(v, p));
      state.sliderDragEnded();
      readout.textContent = formatValue(spec, v);
    };
    readout.addEventListener("dblclick", startTyping);
    readout.addEventListener("keydown", (event) => {
      if (event.key === "Enter") {
        event.preventDefault();
        startTyping();
      }
    });

    bindings.set(spec.id, { valueOf: () => state.getScaledValue() });
    return row;
  }

  // ---------------------------------------------------------------- choice → select
  function choiceRow(spec) {
    const state = bridge.getComboBoxState(spec.id);
    const inputId = `ctl-${spec.id}`;
    const select = el("select", { id: inputId, disabled: "" });
    const head = el("div", { class: "ctl-head" }, el("label", { class: "ctl-label", for: inputId }, spec.label));
    if (spec.id === "speaker" || spec.id === "mic") {
      const badge = el(
        "span",
        { class: "badge badge-generic", hidden: "", title: "Built-in preset: generic values, approximated, not measured." },
        "generic / approximated",
      );
      head.append(badge);
      genericBadges.push(badge);
    }
    const issue = issueLine();
    const row = el("div", { class: "ctl ctl-choice", "data-param": spec.id, "data-ready": "false", title: spec.help }, head, select, issue);
    issueSlots.set(spec.id, { row, issue, input: select });

    let ready = false;
    const names = () => state.properties.choices ?? [];

    function showHost() {
      if (!ready) return;
      const list = names();
      if (!list.length) return;
      const shown = [...select.options].map((option) => option.textContent);
      if (shown.length !== list.length || shown.some((text, i) => text !== list[i])) {
        select.replaceChildren(...list.map((name, i) => el("option", { value: String(i) }, name)));
      }
      select.value = String(state.getChoiceIndex());
    }

    state.propertiesChangedEvent.addListener(() => {
      ready = true;
      select.disabled = false;
      row.dataset.ready = "true";
      showHost();
    });
    state.valueChangedEvent.addListener(() => {
      showHost();
      onChanged(spec.id);
    });
    select.addEventListener("change", () => {
      state.setChoiceIndex(Number(select.value));
    });

    bindings.set(spec.id, {
      valueOf: () => state.getChoiceIndex(),
      text: () => names()[state.getChoiceIndex()] ?? "",
    });
    return row;
  }

  // ---------------------------------------------------------------- bool → switch
  function boolRow(spec) {
    const state = bridge.getToggleState(spec.id);
    const inputId = `ctl-${spec.id}`;
    const input = el("input", { type: "checkbox", role: "switch", id: inputId, disabled: "" });
    const issue = issueLine();
    const row = el(
      "div",
      { class: "ctl ctl-toggle", "data-param": spec.id, "data-ready": "false", title: spec.help },
      el("label", { class: "ctl-label", for: inputId }, spec.label),
      input,
      issue,
    );
    issueSlots.set(spec.id, { row, issue, input });

    let ready = false;
    const showHost = () => {
      if (ready) input.checked = !!state.getValue();
    };
    state.propertiesChangedEvent.addListener(() => {
      ready = true;
      input.disabled = false;
      row.dataset.ready = "true";
      showHost();
    });
    state.valueChangedEvent.addListener(() => {
      showHost();
      onChanged(spec.id);
    });
    input.addEventListener("change", () => {
      state.setValue(input.checked);
    });

    bindings.set(spec.id, { valueOf: () => state.getValue() });
    return row;
  }

  // ---------------------------------------------------------------- public API
  return {
    count: () => bindings.size,
    ids: () => [...bindings.keys()],
    // Floats: scaled value. Choices: zero-based index. Booleans: value.
    valueOf: (id) => (bindings.has(id) ? bindings.get(id).valueOf() : undefined),
    // The host's text for the current choice (e.g. "2048" for irLength).
    choiceText: (id) => {
      const binding = bindings.get(id);
      return binding && binding.text ? binding.text() : "";
    },
    // Input for the mic gizmo: the selected driver (zero-based) and the distance (cm).
    micContext: () => ({
      driverChoice: bindings.get("micSpeaker")?.valueOf() ?? 0,
      distanceCm: bindings.get("micDistance")?.valueOf() ?? 2,
    }),
    // status.generic: shows or hides the "generic / approximated" badges next to speaker and mic.
    setGeneric(flag) {
      for (const badge of genericBadges) badge.hidden = !flag;
    },
    // The validation messages from the status event, each shown under the control it is about (view-model.js).
    // A message about no single control is not shown here; main.js lists every message above the controls.
    setIssues(messages) {
      const byId = new Map();
      for (const message of messages) {
        for (const id of controlsForError(message)) {
          if (!byId.has(id)) byId.set(id, []);
          byId.get(id).push(readableError(message));
        }
      }
      for (const [id, slot] of issueSlots) {
        const lines = [...new Set(byId.get(id) ?? [])];
        slot.issue.replaceChildren(...lines.map((text) => el("span", { class: "ctl-issue-line" }, text)));
        slot.issue.hidden = lines.length === 0;
        slot.row.classList.toggle("has-issue", lines.length > 0);
        if (lines.length) slot.input.setAttribute("aria-invalid", "true");
        else slot.input.removeAttribute("aria-invalid");
      }
    },
  };
}
