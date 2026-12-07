// plots.js: Canvas 2D plots for the response, the amp-load impedance and the IR.
// Data comes from the host's `diagnostics` (response, impedance) and `ir` events and is only drawn,
// never computed. Redraws happen on data events, resizes, tab changes and pointer movement (one
// requestAnimationFrame per request, no loop).

import { formatDb, formatFrequency, logPosition } from "./mapping.js";

const MARGIN = { left: 56, right: 52, top: 12, bottom: 26 };

// Axis ticks read "20 Hz" and "1 kHz". The readouts keep formatFrequency's decimals.
function tickLabel(hz) {
  return hz >= 1000 ? `${hz / 1000} kHz` : `${hz} Hz`;
}
const TICK_FREQS = [20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000];

export const PLOT_MODES = ["response", "impedance", "ir"];

function themeColours(el) {
  const cs = getComputedStyle(el);
  const get = (name, fallback) => cs.getPropertyValue(name).trim() || fallback;
  return {
    bg: get("--plot-bg", "#0d1117"),
    grid: get("--plot-grid", "#1f2730"),
    axis: get("--plot-axis", "#3a4452"),
    text: get("--plot-text", "#8b96a5"),
    curve: get("--accent", "#5ec2ff"),
    curve2: get("--accent-2", "#ffb454"),
    ghost: get("--plot-ghost", "#5b6573"),
    zero: get("--plot-zero", "#3a4452"),
    mono: get("--font-mono", "monospace"),
  };
}

export function createPlots({ canvas, readout, onModeChange }) {
  const ctx = canvas.getContext("2d");
  const state = {
    mode: "response",
    response: null,
    ghost: null,
    impedance: null,
    ir: null,
    irLength: null,
    sampleRate: 48000,
    generation: null,
    hover: null,
    width: 0,
    height: 0,
    dpr: 1,
    pending: 0,
  };

  function scheduleDraw() {
    if (state.pending) return;
    state.pending = requestAnimationFrame(() => {
      state.pending = 0;
      draw();
    });
  }

  function measure() {
    const rect = canvas.getBoundingClientRect();
    const width = Math.max(1, Math.round(rect.width));
    const height = Math.max(1, Math.round(rect.height));
    const dpr = window.devicePixelRatio || 1;
    if (width !== state.width || height !== state.height || dpr !== state.dpr) {
      state.width = width;
      state.height = height;
      state.dpr = dpr;
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(height * dpr);
    }
  }

  function nyquist() {
    return Math.max(1000, state.sampleRate / 2);
  }

  // Frequency axis shared by the response and impedance plots: 20 Hz to fs/2.
  function freqX(f, plot) {
    return plot.left + logPosition(f, 20, nyquist()) * plot.w;
  }

  function plotRect() {
    return {
      left: MARGIN.left,
      top: MARGIN.top,
      w: state.width - MARGIN.left - MARGIN.right,
      h: state.height - MARGIN.top - MARGIN.bottom,
    };
  }

  function drawFrame(c, plot) {
    ctx.fillStyle = c.bg;
    ctx.fillRect(0, 0, state.width, state.height);
    ctx.strokeStyle = c.axis;
    ctx.lineWidth = 1;
    ctx.strokeRect(plot.left + 0.5, plot.top + 0.5, plot.w, plot.h);
    ctx.fillStyle = c.text;
    ctx.font = `11px ${c.mono}`;
    ctx.textBaseline = "middle";
  }

  function drawFreqTicks(c, plot) {
    ctx.font = `11px ${c.mono}`;
    ctx.textBaseline = "top";
    for (const f of TICK_FREQS) {
      if (f > nyquist()) break;
      const x = Math.round(freqX(f, plot)) + 0.5;
      ctx.strokeStyle = c.grid;
      ctx.beginPath();
      ctx.moveTo(x, plot.top);
      ctx.lineTo(x, plot.top + plot.h);
      ctx.stroke();
      ctx.fillStyle = c.text;
      // The first tick sits on the left edge. A centred label there would run under the dB labels, so it is left-aligned.
      ctx.textAlign = x - plot.left < 4 ? "left" : "center";
      ctx.fillText(tickLabel(f), x, plot.top + plot.h + 6);
    }
  }

  function noData(c, message) {
    ctx.fillStyle = c.text;
    ctx.font = `12px ${c.mono}`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(message, state.width / 2, state.height / 2);
  }

  // ------------------------------------------------------------------ response (dB)
  function responseRange(points) {
    let lo = Infinity, hi = -Infinity;
    for (const p of points) {
      if (p.f < 20 || p.f > nyquist() || !Number.isFinite(p.db)) continue;
      if (p.db < lo) lo = p.db;
      if (p.db > hi) hi = p.db;
    }
    if (!Number.isFinite(lo)) return [-24, 12];
    let top = Math.ceil((hi + 2) / 6) * 6;
    let bottom = Math.floor((lo - 2) / 6) * 6;
    if (top - bottom < 36) bottom = top - 36;
    return [bottom, top];
  }

  function drawResponse(c, plot) {
    if (!state.response || state.response.length === 0) return noData(c, "Waiting for the response…");
    const [lo, hi] = responseRange(state.ghost ? state.response.concat(state.ghost) : state.response);
    const yOf = (db) => plot.top + ((hi - db) / (hi - lo)) * plot.h;

    ctx.font = `11px ${c.mono}`;
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    for (let db = lo; db <= hi; db += 6) {
      const y = Math.round(yOf(db)) + 0.5;
      ctx.strokeStyle = db === 0 ? c.zero : c.grid;
      ctx.beginPath();
      ctx.moveTo(plot.left, y);
      ctx.lineTo(plot.left + plot.w, y);
      ctx.stroke();
      if (db % 12 === 0) {
        ctx.fillStyle = c.text;
        ctx.fillText(`${db} dB`, plot.left - 6, y);
      }
    }
    drawFreqTicks(c, plot);

    const strokePath = (points, colour, dash) => {
      ctx.strokeStyle = colour;
      ctx.lineWidth = dash ? 1 : 1.6;
      ctx.setLineDash(dash ? [4, 4] : []);
      ctx.beginPath();
      let first = true;
      for (const p of points) {
        if (p.f < 20 || p.f > nyquist() || !Number.isFinite(p.db)) continue;
        const x = freqX(p.f, plot), y = yOf(p.db);
        if (first) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
        first = false;
      }
      ctx.stroke();
      ctx.setLineDash([]);
    };
    if (state.ghost) strokePath(state.ghost, c.ghost, true);
    strokePath(state.response, c.curve, false);
  }

  // ------------------------------------------------------------------ impedance (|Z| log, phase)
  function drawImpedance(c, plot) {
    if (!state.impedance || state.impedance.length === 0) return noData(c, "Waiting for the impedance…");
    let zlo = Infinity, zhi = -Infinity;
    for (const p of state.impedance) {
      if (p.ohm > 0) {
        zlo = Math.min(zlo, p.ohm);
        zhi = Math.max(zhi, p.ohm);
      }
    }
    const e0 = Math.floor(Math.log10(zlo || 1));
    const e1 = Math.max(e0 + 1, Math.ceil(Math.log10(zhi || 10)));
    const yZ = (ohm) => plot.top + (1 - (Math.log10(ohm) - e0) / (e1 - e0)) * plot.h;
    const yP = (deg) => plot.top + (1 - (deg + 180) / 360) * plot.h;

    ctx.font = `11px ${c.mono}`;
    ctx.textBaseline = "middle";
    for (let e = e0; e <= e1; e++) {
      const y = Math.round(yZ(Math.pow(10, e))) + 0.5;
      ctx.strokeStyle = c.grid;
      ctx.beginPath();
      ctx.moveTo(plot.left, y);
      ctx.lineTo(plot.left + plot.w, y);
      ctx.stroke();
      ctx.fillStyle = c.curve;
      ctx.textAlign = "right";
      ctx.fillText(`${Math.pow(10, e)} Ω`, plot.left - 6, y);
    }
    for (const deg of [-180, -90, 0, 90, 180]) {
      ctx.fillStyle = c.curve2;
      ctx.textAlign = "left";
      ctx.fillText(`${deg}°`, plot.left + plot.w + 6, yP(deg));
    }
    drawFreqTicks(c, plot);

    const strokeSeries = (key, yFn, colour, dash) => {
      ctx.strokeStyle = colour;
      ctx.lineWidth = dash ? 1.2 : 1.6;
      ctx.setLineDash(dash ? [3, 3] : []);
      ctx.beginPath();
      let first = true;
      for (const p of state.impedance) {
        const v = p[key];
        if (p.f < 20 || p.f > nyquist() || !Number.isFinite(v)) continue;
        if (key === "ohm" && v <= 0) continue;
        const x = freqX(p.f, plot), y = yFn(v);
        if (first) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
        first = false;
      }
      ctx.stroke();
      ctx.setLineDash([]);
    };
    strokeSeries("ohm", yZ, c.curve, false);
    strokeSeries("ph", yP, c.curve2, true);
  }

  // ------------------------------------------------------------------ IR (time in ms, linear amplitude)
  function drawIr(c, plot) {
    if (!state.ir || !state.ir.samples || state.ir.samples.length === 0) return noData(c, "Waiting for the IR…");
    const samples = state.ir.samples;
    const total = state.irLength || samples.length;
    const sr = state.sampleRate || 48000;
    const durationMs = (total / sr) * 1000;
    let peak = 1e-9;
    for (const s of samples) peak = Math.max(peak, Math.abs(s));
    const span = peak * 1.1;
    const xOf = (ms) => plot.left + (ms / durationMs) * plot.w;
    const yOf = (v) => plot.top + ((span - v) / (2 * span)) * plot.h;

    ctx.font = `11px ${c.mono}`;
    ctx.textBaseline = "middle";
    ctx.textAlign = "right";
    ctx.strokeStyle = c.grid;
    ctx.fillStyle = c.text;
    for (const frac of [-1, -0.5, 0, 0.5, 1]) {
      const v = frac * peak;
      const y = Math.round(yOf(v)) + 0.5;
      ctx.beginPath();
      ctx.moveTo(plot.left, y);
      ctx.lineTo(plot.left + plot.w, y);
      ctx.stroke();
      ctx.fillText(frac === 0 ? "0" : v.toPrecision(2), plot.left - 6, y);
    }
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    const step = durationMs > 120 ? 25 : durationMs > 40 ? 10 : durationMs > 15 ? 5 : 1;
    for (let ms = 0; ms <= durationMs + 1e-9; ms += step) {
      const x = Math.round(xOf(ms)) + 0.5;
      ctx.fillText(`${ms} ms`, x, plot.top + plot.h + 6);
    }

    ctx.strokeStyle = c.curve;
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    const stride = Math.max(1, Math.floor(samples.length / (plot.w * 2)));
    for (let i = 0, n = 0; i < samples.length; i += stride, n++) {
      const ms = (i * total) / samples.length / sr * 1000;
      const x = xOf(ms), y = yOf(samples[i]);
      if (n === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();
  }

  // ------------------------------------------------------------------ hover readout
  // Index of the point whose frequency is horizontally nearest to the pointer (response and impedance).
  function nearestIndex(arr, plot, pos) {
    let best = -1, bestDist = Infinity;
    for (let i = 0; i < arr.length; i++) {
      const p = arr[i];
      if (p.f < 20 || p.f > nyquist()) continue;
      const d = Math.abs(freqX(p.f, plot) - pos.x);
      if (d < bestDist) {
        bestDist = d;
        best = i;
      }
    }
    return best;
  }

  function hoverText(plot) {
    const h = state.hover;
    if (!h) return "";
    if (state.mode === "response" && state.response) {
      const i = nearestIndex(state.response, plot, h);
      if (i < 0) return "";
      const p = state.response[i];
      return `${formatFrequency(p.f)}   ${formatDb(p.db)}   ${p.ph.toFixed(0)}°`;
    }
    if (state.mode === "impedance" && state.impedance) {
      const i = nearestIndex(state.impedance, plot, h);
      if (i < 0) return "";
      const p = state.impedance[i];
      return `${formatFrequency(p.f)}   |Z| ${p.ohm.toFixed(2)} Ω   ${p.ph.toFixed(0)}°`;
    }
    if (state.mode === "ir" && state.ir && state.ir.samples) {
      const samples = state.ir.samples;
      const total = state.irLength || samples.length;
      const sr = state.sampleRate || 48000;
      const frac = clampUnit((h.x - plot.left) / plot.w);
      const i = Math.min(samples.length - 1, Math.round(frac * (samples.length - 1)));
      const ms = ((i * total) / samples.length / sr) * 1000;
      return `${ms.toFixed(2)} ms   ${samples[i].toExponential(3)}`;
    }
    return "";
  }

  function clampUnit(v) {
    return Math.min(1, Math.max(0, v));
  }

  function draw() {
    measure();
    const c = themeColours(canvas);
    const plot = plotRect();
    ctx.setTransform(state.dpr, 0, 0, state.dpr, 0, 0);
    drawFrame(c, plot);
    if (state.mode === "response") drawResponse(c, plot);
    else if (state.mode === "impedance") drawImpedance(c, plot);
    else drawIr(c, plot);
    const inside = state.hover && state.hover.x >= plot.left && state.hover.x <= plot.left + plot.w;
    if (inside) {
      ctx.strokeStyle = c.text;
      ctx.lineWidth = 1;
      ctx.setLineDash([2, 3]);
      ctx.beginPath();
      ctx.moveTo(Math.round(state.hover.x) + 0.5, plot.top);
      ctx.lineTo(Math.round(state.hover.x) + 0.5, plot.top + plot.h);
      ctx.stroke();
      ctx.setLineDash([]);
    }
    readout.textContent = hoverText(plot) || defaultReadout();
  }

  function defaultReadout() {
    if (state.mode === "response" && state.response) {
      const peak = state.response.reduce((best, p) => (p.f >= 20 && p.f <= nyquist() && (!best || p.db > best.db) ? p : best), null);
      return peak ? `peak ${formatDb(peak.db)} at ${formatFrequency(peak.f)}` : "";
    }
    return "";
  }

  // ------------------------------------------------------------------ wiring
  canvas.addEventListener("pointermove", (event) => {
    const rect = canvas.getBoundingClientRect();
    state.hover = { x: event.clientX - rect.left, y: event.clientY - rect.top };
    scheduleDraw();
  });
  canvas.addEventListener("pointerleave", () => {
    state.hover = null;
    scheduleDraw();
  });

  if (typeof ResizeObserver !== "undefined") {
    new ResizeObserver(() => scheduleDraw()).observe(canvas);
  } else {
    window.addEventListener("resize", scheduleDraw);
  }

  return {
    setMode(mode) {
      if (!PLOT_MODES.includes(mode)) return;
      state.mode = mode;
      if (onModeChange) onModeChange(mode);
      scheduleDraw();
    },
    getMode: () => state.mode,
    // Diagnostics carry the response and impedance. The previous response is kept as a ghost (MODEL §13).
    setDiagnostics(d) {
      if (!d) return;
      if (state.response && d.response && d.generation !== undefined && d.generation !== state.generation) {
        state.ghost = state.response;
      }
      state.generation = d.generation;
      state.response = Array.isArray(d.response) ? d.response : null;
      state.impedance = Array.isArray(d.impedance) ? d.impedance : null;
      scheduleDraw();
    },
    // `ir` events carry decimated samples; irLength (the IR's full length in samples) is the
    // irLength parameter, so the time axis is exact even when the samples are decimated.
    setIr(ir, irLength) {
      if (!ir) return;
      state.ir = ir;
      state.irLength = irLength || (ir.samples ? ir.samples.length : null);
      if (Number.isFinite(ir.sampleRate) && ir.sampleRate > 0) state.sampleRate = ir.sampleRate;
      scheduleDraw();
    },
    setSampleRate(sr) {
      if (Number.isFinite(sr) && sr > 0) state.sampleRate = sr;
      scheduleDraw();
    },
    redraw: scheduleDraw,
  };
}
