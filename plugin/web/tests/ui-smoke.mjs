// ui-smoke.mjs: browser checks for the web UI on the mock backend. Needs a browser, so it is not part of `npm test`.
//
//   PLAYWRIGHT_CORE=/path/to/playwright-core/index.mjs CHROME_PATH=/path/to/chrome \
//   node tests/ui-smoke.mjs <outDir>
//
// Serves plugin/web on a local port, drives the page with Playwright (headless Chromium, SwiftShader WebGL), and
// writes main-view.png, half-open-4x12-mic-moved.png and ui-smoke-report.json to <outDir>. Exits 1 if any check fails.
// Chromium flags: --use-angle=swiftshader --enable-unsafe-swiftshader --ignore-gpu-blocklist (software WebGL 2).

import { createServer } from "node:http";
import { readFile, mkdir, writeFile } from "node:fs/promises";
import { extname, join, normalize, resolve, sep } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { inflateSync } from "node:zlib";

const { PLAYWRIGHT_CORE, CHROME_PATH } = process.env;
const outDir = process.argv[2];
if (!PLAYWRIGHT_CORE || !CHROME_PATH || !outDir) {
  console.error("usage: PLAYWRIGHT_CORE=<playwright-core/index.mjs> CHROME_PATH=<chrome> node tests/ui-smoke.mjs <outDir>");
  process.exit(2);
}

// The body is an async function, not top-level await, so the whole tree stays ES2020 (checked with acorn).
(async () => {
const ROOT = resolve(fileURLToPath(new URL("..", import.meta.url)));
const { chromium } = await import(pathToFileURL(PLAYWRIGHT_CORE).href);
const { PARAMS } = await import(new URL("../params.js", import.meta.url).href);
const expectedIds = PARAMS.map((p) => p.id).sort();

const TYPES = {
  ".html": "text/html; charset=utf-8",
  ".js": "text/javascript; charset=utf-8",
  ".mjs": "text/javascript; charset=utf-8",
  ".css": "text/css; charset=utf-8",
  ".json": "application/json; charset=utf-8",
  ".png": "image/png",
};

// Static server for the page: ES modules need http(s), not file://.
function serve() {
  const server = createServer(async (req, res) => {
    const pathname = decodeURIComponent(new URL(req.url, "http://localhost").pathname);
    const file = normalize(join(ROOT, pathname === "/" ? "index.html" : pathname));
    if (!file.startsWith(ROOT + sep)) {
      res.writeHead(403).end();
      return;
    }
    try {
      const body = await readFile(file);
      res.writeHead(200, { "content-type": TYPES[extname(file)] ?? "application/octet-stream", "cache-control": "no-store" });
      res.end(body);
    } catch {
      res.writeHead(404).end();
    }
  });
  return new Promise((resolveServer) =>
    server.listen(0, "127.0.0.1", () => resolveServer({ server, url: `http://127.0.0.1:${server.address().port}` })),
  );
}

const checks = {};
const record = (name, ok, detail) => {
  checks[name] = { ok: Boolean(ok), detail };
};

// Minimal PNG decoder (8-bit RGB or RGBA, all five filters) so the checks can look at real pixels.
function decodePng(buf) {
  let pos = 8;
  let w = 0;
  let h = 0;
  let depth = 0;
  let ctype = 0;
  const idat = [];
  while (pos < buf.length) {
    const len = buf.readUInt32BE(pos);
    const type = buf.toString("latin1", pos + 4, pos + 8);
    const data = buf.subarray(pos + 8, pos + 8 + len);
    if (type === "IHDR") {
      w = data.readUInt32BE(0);
      h = data.readUInt32BE(4);
      depth = data[8];
      ctype = data[9];
    } else if (type === "IDAT") idat.push(data);
    else if (type === "IEND") break;
    pos += 12 + len;
  }
  if (depth !== 8 || (ctype !== 2 && ctype !== 6)) throw new Error(`unsupported PNG depth ${depth} colour type ${ctype}`);
  const bpp = ctype === 6 ? 4 : 3;
  const raw = inflateSync(Buffer.concat(idat));
  const stride = w * bpp;
  const out = Buffer.alloc(stride * h);
  let prev = Buffer.alloc(stride);
  for (let y = 0; y < h; y++) {
    const filter = raw[y * (stride + 1)];
    const line = raw.subarray(y * (stride + 1) + 1, (y + 1) * (stride + 1));
    const cur = out.subarray(y * stride, (y + 1) * stride);
    for (let x = 0; x < stride; x++) {
      const a = x >= bpp ? cur[x - bpp] : 0;
      const b = prev[x];
      const c = x >= bpp ? prev[x - bpp] : 0;
      let v = line[x];
      if (filter === 1) v += a;
      else if (filter === 2) v += b;
      else if (filter === 3) v += (a + b) >> 1;
      else if (filter === 4) {
        const p = a + b - c;
        const pa = Math.abs(p - a);
        const pb = Math.abs(p - b);
        const pc = Math.abs(p - c);
        v += pa <= pb && pa <= pc ? a : pb <= pc ? b : c;
      } else if (filter !== 0) throw new Error(`bad PNG filter ${filter}`);
      cur[x] = v & 0xff;
    }
    prev = cur;
  }
  return { w, h, bpp, px: out };
}

// Distinct colours, the share of the most common colour (the background), and pixels close to the handle's amber.
function pixelStats(img) {
  const counts = new Map();
  let amber = 0;
  const n = img.w * img.h;
  for (let i = 0; i < n; i++) {
    const o = i * img.bpp;
    const r = img.px[o];
    const g = img.px[o + 1];
    const b = img.px[o + 2];
    const key = (r << 16) | (g << 8) | b;
    counts.set(key, (counts.get(key) || 0) + 1);
    if (r >= 230 && g >= 150 && g <= 205 && b <= 110) amber++;
  }
  let bgKey = 0;
  let bgCount = 0;
  for (const [k, c] of counts) {
    if (c > bgCount) {
      bgCount = c;
      bgKey = k;
    }
  }
  return {
    size: [img.w, img.h],
    distinct: counts.size,
    backgroundShare: Number((bgCount / n).toFixed(4)),
    background: [(bgKey >> 16) & 255, (bgKey >> 8) & 255, bgKey & 255],
    amberPixels: amber,
  };
}

await mkdir(outDir, { recursive: true });
const { server, url } = await serve();
const browser = await chromium.launch({
  executablePath: CHROME_PATH,
  headless: true,
  args: ["--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist"],
});
const page = await browser.newPage({ viewport: { width: 1100, height: 720 }, deviceScaleFactor: 1 });
const problems = [];
page.on("console", (m) => {
  if (m.type() === "error" || m.type() === "warning") problems.push(`${m.type()}: ${m.text()}`);
});
page.on("pageerror", (e) => problems.push(`pageerror: ${e.message}`));
page.on("requestfailed", (r) => problems.push(`requestfailed: ${r.url()}`));
page.on("response", (r) => {
  if (r.status() >= 400) problems.push(`http ${r.status()}: ${r.url()}`);
});

const mock = (fn, arg) => page.evaluate(fn, arg);
const waitIdle = () =>
  page.waitForFunction(() => document.getElementById("status-pill").textContent === "Idle", null, { timeout: 10000 });
const settle = async () => {
  await page.waitForTimeout(900); // debounce (250 ms) plus the mock's generation delay (350 ms)
  await waitIdle();
};

// A plane drag grabs the capsule at its screen position and moves the pointer by (dx, dy) pixels.
async function planeDrag(dx, dy) {
  const mic = await mock(() => window.__BOXWRIGHT_MOCK__.payloads().geometry.mic);
  const box = await page.locator("#view3d canvas").boundingBox();
  const p = await mock(([x, y, z]) => window.__BOXWRIGHT_VIEW__.screenOf(x, y, z), [mic.x, mic.y, mic.z]);
  const sx = box.x + p.x;
  const sy = box.y + p.y;
  const n0 = await mock(() => window.__BOXWRIGHT_MOCK__.log.length);
  await page.mouse.move(sx, sy);
  await page.mouse.down();
  await page.mouse.move(sx + dx, sy + dy, { steps: 12 });
  await page.mouse.up();
  await page.waitForTimeout(500);
  const sends = await mock((n) => window.__BOXWRIGHT_MOCK__.log.slice(n).filter((e) => e.call === "setMicPosition"), n0);
  const geometry = await mock(() => window.__BOXWRIGHT_MOCK__.payloads().geometry);
  return { grabbedAt: [Math.round(sx), Math.round(sy)], before: mic, after: geometry.mic, drivers: geometry.drivers, sends };
}

// A distance drag grabs the amber handle, which sits 3.5 cm to the side of the capsule.
async function handleDrag(dy) {
  const mic = await mock(() => window.__BOXWRIGHT_MOCK__.payloads().geometry.mic);
  const box = await page.locator("#view3d canvas").boundingBox();
  const p = await mock(([x, y, z]) => window.__BOXWRIGHT_VIEW__.screenOf(x, y, z), [mic.x + 0.035, mic.y, mic.z]);
  const sx = box.x + p.x;
  const sy = box.y + p.y;
  const n0 = await mock(() => window.__BOXWRIGHT_MOCK__.log.length);
  await page.mouse.move(sx, sy);
  await page.mouse.down();
  await page.mouse.move(sx, sy + dy, { steps: 12 });
  await page.mouse.up();
  await page.waitForTimeout(500);
  return mock((n) => window.__BOXWRIGHT_MOCK__.log.slice(n).filter((e) => e.call === "setMicPosition"), n0);
}

try {
  await page.goto(`${url}/index.html`);
  await page.waitForFunction(
    () => document.querySelectorAll('[data-param][data-ready="true"]').length === 34,
    null,
    { timeout: 15000 },
  );
  await settle();

  // 1. Every PARAMS.md parameter is bound: the DOM rows match params.js (the contract test checks params.js against PARAMS.md).
  const domIds = await mock(() => [...document.querySelectorAll("[data-param]")].map((e) => e.dataset.param));
  record("all 34 parameters bound", domIds.length === 34 && JSON.stringify([...domIds].sort()) === JSON.stringify(expectedIds), {
    rows: domIds.length,
    ready: await mock(() => document.querySelectorAll('[data-param][data-ready="true"]').length),
  });

  // 2. Backend label and error state.
  const backend = await mock(() => ({
    kind: document.body.dataset.backend,
    label: document.getElementById("backend-badge").textContent,
    error: document.body.dataset.error || null,
    caption: document.getElementById("view-caption").textContent,
  }));
  record("mock backend labelled", backend.kind === "mock" && backend.label === "MOCK BACKEND" && !backend.error, backend);

  // 3. The 3D view and the plot draw something (pixels, not just a blank canvas).
  const view3d = pixelStats(decodePng(await page.locator("#view3d canvas").screenshot()));
  record("3D view renders", view3d.distinct > 20 && view3d.backgroundShare < 0.98, view3d);
  const plot = pixelStats(decodePng(await page.locator("#plot-canvas").screenshot()));
  record("plot draws a response", plot.distinct > 20, plot);

  // 4. Diagnostics populated from the mock's generation at start-up.
  const diag = await mock(() => ({
    pill: document.getElementById("status-pill").textContent,
    generic: !document.getElementById("diag-generic").hidden,
    facts: [...document.querySelectorAll(".facts dd")].map((d) => d.textContent).slice(0, 4),
  }));
  record("diagnostics populated", diag.pill === "Idle" && diag.facts.length === 4 && diag.generic, diag);

  await page.screenshot({ path: join(outDir, "main-view.png") });

  // 5. A slider drag changes the mock's state (width, a float control).
  const slider = page.locator('[data-param="width"] input[type="range"]');
  const sbox = await slider.boundingBox();
  const widthBefore = await mock(() => window.__BOXWRIGHT_MOCK__.get("width"));
  const yMid = sbox.y + sbox.height / 2;
  await page.mouse.move(sbox.x + sbox.width * 0.2, yMid);
  await page.mouse.down();
  await page.mouse.move(sbox.x + sbox.width * 0.2 + 80, yMid, { steps: 8 });
  await page.mouse.up();
  await page.waitForTimeout(300);
  const widthAfter = await mock(() => window.__BOXWRIGHT_MOCK__.get("width"));
  const sliderLog = await mock(() =>
    window.__BOXWRIGHT_MOCK__.log
      .filter((e) => e.id === "width" && (e.call === "sliderDragStarted" || e.call === "sliderDragEnded"))
      .map((e) => e.call),
  );
  record("slider drag changes mock state", Math.abs(widthAfter - widthBefore) > 1 && sliderLog.length === 2, {
    widthBefore,
    widthAfter,
    sliderLog,
  });
  await settle();

  // 6. Gizmo plane drag sends setMicPosition with offsets in cm from the selected cone centre.
  const plane = await planeDrag(40, -25);
  const last = plane.sends[plane.sends.length - 1];
  const cone = plane.drivers[0];
  const offsetsMatchGeometry =
    last !== undefined &&
    Math.abs((plane.after.x - cone.x) * 100 - last.args.offsetX) < 0.05 &&
    Math.abs((plane.after.y - cone.y) * 100 - last.args.offsetY) < 0.05;
  record(
    "gizmo plane drag sends setMicPosition in cm",
    plane.sends.length > 0 &&
      plane.sends.every((s) => ["offsetX", "offsetY", "distance"].every((k) => Number.isFinite(s.args[k]))) &&
      (plane.after.x !== plane.before.x || plane.after.y !== plane.before.y) &&
      offsetsMatchGeometry,
    {
      grabbedAt: plane.grabbedAt,
      sends: plane.sends.length,
      lastArgs: last ? last.args : null,
      micBefore: plane.before,
      micAfter: plane.after,
    },
  );
  await settle();

  // 7. Gizmo distance drag (amber handle) sends setMicPosition with a new distance.
  const distBefore = await mock(() => window.__BOXWRIGHT_MOCK__.get("micDistance"));
  const distSends = await handleDrag(35);
  const distAfter = await mock(() => window.__BOXWRIGHT_MOCK__.get("micDistance"));
  record("gizmo handle drag changes distance", distSends.length > 0 && distAfter !== distBefore, {
    distBefore,
    distAfter,
    sends: distSends.length,
  });
  await settle();

  // 8. The half-open 4x12 scenario, with the microphone moved by the gizmo. Layout does not resize the cabinet
  //    (PARAMS.md §1), so 4x12 at the default 51 x 46 cm is reported invalid until "Use typical size" is pressed.
  await page.selectOption('[data-param="layout"] select', "4x12");
  await page.waitForTimeout(900);
  const invalid = await mock(() => ({
    pill: document.getElementById("status-pill").textContent,
    errors: [...document.querySelectorAll(".error")].map((e) => e.textContent),
    exportDisabled: document.querySelector("#export-body button")?.disabled ?? null,
  }));
  record(
    "4x12 at default size is invalid and export is disabled",
    invalid.pill === "Invalid" && invalid.errors.some((t) => /do not fit/.test(t)) && invalid.exportDisabled === true,
    invalid,
  );
  await page.click("#use-typical-size");
  await settle();
  const sized = await mock(() => document.getElementById("view-caption").textContent);
  await page.selectOption('[data-param="backType"] select', "Half-open");
  await settle();
  const halfOpenCaption = await mock(() => document.getElementById("view-caption").textContent);
  await planeDrag(-30, 20);
  await settle();
  const halfOpen = pixelStats(decodePng(await page.locator("#view3d canvas").screenshot()));
  const finalStatus = await mock(() => ({
    pill: document.getElementById("status-pill").textContent,
    errors: [...document.querySelectorAll(".error")].map((e) => e.textContent),
  }));
  record("half-open 4x12 scenario regenerates", finalStatus.pill === "Idle" && /half/i.test(halfOpenCaption) && halfOpen.distinct > 20, {
    sizedCaption: sized,
    caption: halfOpenCaption,
    status: finalStatus,
    view3d: halfOpen,
  });
  // Orbit to a rear-oblique view, where the half-open opening and the translucent walls show the capsule inside
  // the box. A drag on empty canvas (no gizmo under the pointer) rotates the camera, as a user would.
  const cbox = await page.locator("#view3d canvas").boundingBox();
  await page.mouse.move(cbox.x + 30, cbox.y + 30);
  await page.mouse.down();
  await page.mouse.move(cbox.x + 180, cbox.y + 20, { steps: 10 });
  await page.mouse.up();
  await page.waitForTimeout(400);
  await page.screenshot({ path: join(outDir, "half-open-4x12-mic-moved.png") });
} catch (err) {
  record("script completed", false, String(err && err.stack ? err.stack : err));
} finally {
  record("no console errors or warnings", problems.length === 0, problems);
  await browser.close();
  server.close();
}

const failed = Object.entries(checks)
  .filter(([, c]) => !c.ok)
  .map(([k]) => k);
const report = { pass: failed.length === 0, failed, checks };
await writeFile(join(outDir, "ui-smoke-report.json"), JSON.stringify(report, null, 2));
console.log(JSON.stringify(report, null, 2));
process.exit(failed.length ? 1 : 0);
})().catch((err) => {
  console.error(err);
  process.exit(1);
});
