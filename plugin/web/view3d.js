// view3d.js: the cabinet in 3D, built from the host's `geometry` event (metres, cabinet frame, MODEL §0:
// origin at the lower-left of the baffle front face, x right, y up, z toward the listener).
//
// From the payload: external size, wall/baffle/back thickness, back type, opening height, cutout radius,
// driver centres with cone radius and depth, and the microphone's position and axis. Slanted 4x12 (MODEL §5.6.1):
// the upper baffle leans back by slantAngle above hingeY, and each driver's front plane (frontZ, tilt) is used.
//
// Display only (not in the payload, not physics): the gasket and dust-dome thicknesses (named in MODEL
// §4.1, values fixed here), the dust-cap neck radius, the frame flange ratio, the magnet. The opening is
// drawn hanging from the top of the back: PARAMS.md §1 says "centre at the top of the back", and the
// payload has no opening position, so the drawing uses the top edge (open issue in README.md).
//
// Microphone gizmo. The reference plane sits at mic.z − distance along the baffle normal, so a distance
// change moves the capsule and leaves the plane where it is.
//   - drag the capsule: moves it in the baffle plane (micOffsetX/Y, cm from the selected cone centre)
//   - drag the amber handle, or hold Shift and drag the capsule: changes the distance (micDistance)
// Each change is one setMicPosition({ offsetX, offsetY, distance }) call, at most one per 33 ms. While
// the gesture is held the view shows the local position; after release it keeps that position until the
// host's next geometry event, then follows the host again.
//
// Rendering is on demand: a frame is drawn when the camera moves, the size changes, or the geometry or the
// gizmo changes. There is no animation loop.

import * as THREE from "./vendor/three/three.module.min.js";
import { OrbitControls } from "./vendor/three/OrbitControls.js";
import {
  clamp,
  closestLineParam,
  distanceAfterMove,
  driverFrame,
  frameCoords,
  framePoint,
  micDriverIndex,
  parseBackType,
  parseMounting,
  rayPointOnPlane,
} from "./mapping.js";
import { el } from "./dom.js";

const GASKET_M = 0.006; // t_g, display only (MODEL §4.1)
const DUST_DOME_M = 0.012; // display only
const NECK_RADIUS_M = 0.038; // display only: dust-cap radius
const FLANGE_RATIO = 1.12; // display only: frame outer radius relative to the cone rim
const SEND_INTERVAL_MS = 33; // at most ~30 setMicPosition calls per second while dragging
const OFFSET_LIMIT_CM = 20; // PARAMS.md §1: micOffsetX/Y range
const DISTANCE_MAX_CM = 100; // PARAMS.md §1: micDistance range
const HANDLE_OFFSET_M = 0.035; // the distance handle sits this far to the side of the capsule
const CAPSULE_LENGTH_M = 0.04; // display only
const CAPSULE_RADIUS_M = 0.0105; // display only
const BG = 0x0d1117;
const UP = new THREE.Vector3(0, 1, 0);

export function createView3D({ container, nativeFunction, getMicContext, onStatusText }) {
  let renderer = null;
  try {
    renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: "low-power" });
  } catch (err) {
    console.error("Boxwright: 3D view disabled (WebGL 2 unavailable)", err);
    container.replaceChildren(
      el("p", { class: "view-fallback" }, "3D view unavailable: this web view has no WebGL 2. The plots and controls still work."),
    );
    return fallbackApi();
  }

  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.setClearColor(BG, 1);
  const canvas = renderer.domElement;
  canvas.className = "view3d-canvas";
  canvas.setAttribute(
    "aria-label",
    "Cabinet in 3D. Drag the microphone to move it. Drag the amber handle, or hold Shift and drag the microphone, to change its distance.",
  );
  container.appendChild(canvas);

  const scene = new THREE.Scene();
  scene.background = new THREE.Color(BG);
  scene.add(new THREE.HemisphereLight(0xdfe8ff, 0x1a1d22, 1.15));
  const key = new THREE.DirectionalLight(0xffffff, 1.5);
  key.position.set(1.0, 1.6, 2.2);
  scene.add(key);
  const fill = new THREE.DirectionalLight(0xffffff, 0.35);
  fill.position.set(-1.6, 0.4, -1.2);
  scene.add(fill);

  const camera = new THREE.PerspectiveCamera(30, 1, 0.001, 20);
  const orbit = new OrbitControls(camera, canvas);
  orbit.enableDamping = false; // damping would need a continuous loop; rendering here is on demand
  orbit.screenSpacePanning = true;
  orbit.addEventListener("change", requestRender);

  const cabinet = new THREE.Group();
  const gizmo = new THREE.Group(); // rebuilt on every drag move; kept apart so the cabinet is not rebuilt
  scene.add(cabinet, gizmo);
  const materials = makeMaterials();
  const raycaster = new THREE.Raycaster();

  const st = {
    geometry: null,
    fitted: false,
    renderPending: 0,
    target: new THREE.Vector3(),
    radius: 0.5,
    shown: null, // what the gizmo draws now: { mic, distanceCm, refPoint, normal, axis, frame, drv, handle }
    pick: null, // { mic, distance }: invisible pick meshes for the capsule and the distance handle
    local: null, // { mic, distanceCm } while a gesture is held, and until the host echoes its release
    awaitingEcho: false,
    drag: null, // { mode, shown, grab, pointerId }
    pending: null,
    sendTimer: 0,
    lastSent: -Infinity,
    setMicPosition: null,
  };

  const resizeObserver = typeof ResizeObserver !== "undefined" ? new ResizeObserver(() => resize()) : null;
  if (resizeObserver) resizeObserver.observe(container);
  else window.addEventListener("resize", resize);

  // ---------------------------------------------------------------- sizing, camera, rendering
  function resize() {
    const w = container.clientWidth;
    const h = container.clientHeight;
    if (w < 1 || h < 1) return;
    renderer.setSize(w, h, false); // CSS sizes the canvas; the drawing buffer follows the pixel ratio
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    requestRender();
  }

  function requestRender() {
    if (st.renderPending) return;
    st.renderPending = requestAnimationFrame(() => {
      st.renderPending = 0;
      renderer.render(scene, camera);
    });
  }

  function fitCamera() {
    const g = st.geometry;
    if (!g) return;
    st.target.set(g.width / 2, g.height / 2, -g.depth / 2);
    st.radius = Math.max(0.12, Math.hypot(g.width, g.height, g.depth) / 2);
    // Fit the bounding sphere: the distance at which it just fills the vertical field of view (or the
    // horizontal one, for narrow views), plus a margin.
    const vHalf = THREE.MathUtils.degToRad(camera.fov / 2);
    const hHalf = Math.atan(Math.tan(vHalf) * camera.aspect);
    const dist = (st.radius / Math.sin(Math.min(vHalf, hHalf))) * 1.1;
    const dir = new THREE.Vector3(0.62, 0.36, 1).normalize();
    camera.position.copy(st.target).addScaledVector(dir, dist);
    camera.near = st.radius * 0.01;
    camera.far = st.radius * 40;
    camera.updateProjectionMatrix();
    orbit.target.copy(st.target);
    orbit.minDistance = st.radius * 0.6;
    orbit.maxDistance = st.radius * 8;
    orbit.update();
    st.fitted = true;
    requestRender();
  }

  // ---------------------------------------------------------------- geometry → meshes
  function setGeometry(g) {
    if (!g) return;
    // A new cabinet size refits the view (its extent changed). A moved microphone keeps the user's orbit.
    const sized = !st.geometry || st.geometry.width !== g.width || st.geometry.height !== g.height || st.geometry.depth !== g.depth;
    st.geometry = g;
    if (st.awaitingEcho && !st.drag) {
      st.local = null; // the host has answered the release: follow it again
      st.awaitingEcho = false;
    }
    rebuildCabinet();
    rebuildGizmo();
    if (!st.fitted || sized) fitCamera();
    requestRender();
  }

  function rebuildCabinet() {
    const g = st.geometry;
    clearGroup(cabinet);
    const W = g.width;
    const H = g.height;
    const D = g.depth;
    const tw = Math.max(1e-3, g.wall);
    const tb = Math.max(1e-3, g.baffle);
    const tback = Math.max(1e-3, g.back);
    const backType = parseBackType(g.backType);
    const rear = parseMounting(g.mounting) === "rear";
    const drivers = Array.isArray(g.drivers) ? g.drivers : [];
    const cutoutR = g.cutoutRadius > 0 ? g.cutoutRadius : 0.14;
    const selected = micDriverIndex(micContext().driverChoice, drivers.length);

    // The slanted layout (MODEL §5.6.1): the upper baffle leans back by slantAngle above the hinge at H/2. A flat baffle
    // (slantAngle 0) takes the path it always took.
    const slanted = g.slantAngle > 0;
    const theta = THREE.MathUtils.degToRad(slanted ? g.slantAngle : 0);
    const hingeY = Number.isFinite(g.hingeY) ? g.hingeY : H / 2;
    const zTop = -(H - hingeY) * Math.tan(theta); // z of the top front edge; 0 on a flat baffle

    // Baffle: a solid panel, front face at z = 0, with one round cutout per driver. Slanted: two plates, each with its cutouts.
    if (slanted) {
      addSlantedBaffle(cabinet, W, H, hingeY, theta, tb, cutoutR, drivers, materials.baffle);
    } else {
      const baffle = rectShape(W, H);
      for (const d of drivers) baffle.holes.push(circlePath(d.x, d.y, cutoutR));
      addMesh(cabinet, extrude(baffle, tb, 72).translate(0, 0, -tb), materials.baffle);
    }

    // Walls: translucent so the interior stays visible; their outlines show the thickness. On the slanted layout the side and
    // top walls follow the back surface of the baffle, so they are polygons in the (y, z) plane. The bottom wall stays a box,
    // because the lower baffle is flat.
    const zLen = Math.max(0.01, D - tb);
    const zMid = -tb - zLen / 2;
    if (slanted) {
      // z of the baffle's back surface at height y, on the upper plate (which is tb thick along its normal).
      const backZ = (y) => -((y - hingeY + tb * Math.sin(theta)) / Math.cos(theta)) * Math.sin(theta) - tb * Math.cos(theta);
      const yTop = H - tb * Math.sin(theta); // where the back surface meets the top of the baffle
      const side = [[0, -tb], [hingeY - tb * Math.tan(theta / 2), -tb], [yTop, backZ(yTop)], [H, zTop], [H, -D], [0, -D]];
      const top = [[H - tw, backZ(H - tw)], [yTop, backZ(yTop)], [H, zTop], [H, -D], [H - tw, -D]];
      addMesh(cabinet, profileGeometry(side, 0, tw), materials.wall);
      addMesh(cabinet, profileGeometry(side, W - tw, tw), materials.wall);
      addMesh(cabinet, profileGeometry(top, tw, W - 2 * tw), materials.wall);
      addBox(cabinet, W - 2 * tw, tw, zLen, W / 2, tw / 2, zMid, materials.wall);
    } else {
      addBox(cabinet, tw, H, zLen, tw / 2, H / 2, zMid, materials.wall);
      addBox(cabinet, tw, H, zLen, W - tw / 2, H / 2, zMid, materials.wall);
      addBox(cabinet, W - 2 * tw, tw, zLen, W / 2, H - tw / 2, zMid, materials.wall);
      addBox(cabinet, W - 2 * tw, tw, zLen, W / 2, tw / 2, zMid, materials.wall);
    }

    // Back panel: closed, or with a top-hung full-width opening (half-open). Open: no back panel.
    if (backType !== "open") {
      const back = rectShape(W, H);
      if (backType === "half" && g.openingHeight > 0) {
        const h = Math.min(g.openingHeight, Math.max(0, H - 2 * tw));
        const top = H - tw;
        const hole = new THREE.Path();
        hole.moveTo(tw, top - h);
        hole.lineTo(W - tw, top - h);
        hole.lineTo(W - tw, top);
        hole.lineTo(tw, top);
        hole.closePath();
        back.holes.push(hole);
      }
      addMesh(cabinet, extrude(back, tback, 4).translate(0, 0, -D), materials.back);
    }

    // Drivers. Rear-loaded: frame behind the baffle, rim just behind it (MODEL §4.1). Front-loaded: frame on
    // the front face, rim t_g in front of it.
    drivers.forEach((d, k) => {
      const depth = d.depth > 0 ? d.depth : 0.058;
      const coneR = d.coneRadius > 0 ? d.coneRadius : 0.123;
      const rimZ = rear ? -(tb + GASKET_M) : GASKET_M;
      const neckZ = rimZ - depth;

      // The driver is built in its own front plane (MODEL §5.6.1): the group's origin is the cone centre on that plane, and its z
      // axis is the driver's axis. A tilted driver (slanted layout, upper half) is turned by -tilt about x, which maps z to the
      // axis (0, sin θ, cos θ). A flat driver's group is only a translation, so a flat layout draws as it did before.
      const driver = new THREE.Group();
      driver.position.set(d.x, d.y, d.frontZ ?? 0);
      driver.rotation.x = -THREE.MathUtils.degToRad(d.tilt ?? 0);
      cabinet.add(driver);

      const frame = new THREE.Shape();
      frame.absarc(0, 0, coneR * FLANGE_RATIO, 0, Math.PI * 2, false);
      frame.holes.push(circlePath(0, 0, coneR * 0.98, true));
      const frameZ = rear ? -(tb + GASKET_M) : 0;
      addMesh(driver, extrude(frame, GASKET_M, 48).translate(0, 0, frameZ), materials.flange);

      const cone = [];
      for (let i = 0; i <= 16; i++) {
        const s = i / 16;
        cone.push(new THREE.Vector2(NECK_RADIUS_M + (coneR - NECK_RADIUS_M) * s, neckZ + (rimZ - neckZ) * s));
      }
      addLathe(driver, cone, 0, 0, materials.paper);

      const dome = [];
      for (let i = 0; i <= 12; i++) {
        const r = (NECK_RADIUS_M * i) / 12;
        dome.push(new THREE.Vector2(r, neckZ + DUST_DOME_M * (1 - (r / NECK_RADIUS_M) ** 2)));
      }
      addLathe(driver, dome, 0, 0, materials.dust);

      const magnet = new THREE.CylinderGeometry(coneR * 0.55, coneR * 0.55, 0.08, 28, 1, false);
      magnet.rotateX(Math.PI / 2); // cylinder axis Y → driver Z
      magnet.translate(0, 0, neckZ - 0.04);
      addMesh(driver, magnet, materials.metal);

      if (k === selected) {
        const ring = new THREE.RingGeometry(coneR * 0.995, coneR * 1.005, 96);
        ring.translate(0, 0, rimZ + 0.002);
        addMesh(driver, ring, materials.selected);
      }
    });

    // The external outline, so the size reads at a glance. On the slanted layout it is the side profile, with the tilted front.
    if (slanted) {
      const outline = profileGeometry([[0, 0], [hingeY, 0], [H, zTop], [H, -D], [0, -D]], 0, W);
      cabinet.add(new THREE.LineSegments(new THREE.EdgesGeometry(outline), materials.edgeFaint));
      outline.dispose();
    } else {
      const box = new THREE.BoxGeometry(W, H, D);
      box.translate(W / 2, H / 2, -D / 2);
      cabinet.add(new THREE.LineSegments(new THREE.EdgesGeometry(box), materials.edgeFaint));
      box.dispose();
    }

    if (onStatusText) onStatusText(captionText(g, backType, rear, drivers.length));
  }

  // ---------------------------------------------------------------- microphone gizmo
  function rebuildGizmo() {
    clearGroup(gizmo);
    st.pick = null;
    const g = st.geometry;
    if (!g) return;
    const ctx = micContext();
    const drivers = Array.isArray(g.drivers) ? g.drivers : [];
    const drv = drivers[micDriverIndex(ctx.driverChoice, drivers.length)] ?? { x: g.width / 2, y: g.height / 2, frontZ: 0, tilt: 0 };
    const host = g.mic ?? { x: drv.x, y: drv.y, z: GASKET_M, axis: [0, 0, -1] };
    const mic = st.local ? { ...st.local.mic } : { x: host.x, y: host.y, z: host.z };
    const distanceCm = st.local ? st.local.distanceCm : ctx.distanceCm;
    const axis = unitVector(host.axis);
    // The driver's front plane (mapping.js driverFrame). As in MODEL §10 (computePose), the offsets are in that plane and the
    // distance runs along the driver's normal, whatever the mic is tilted to; the tilt only turns the capsule (axis). The
    // reference point lies the distance behind the capsule along that normal (on a flat baffle, z = mic.z - distance).
    const frame = driverFrame(drv);
    const normal = frame.axis;
    const refPoint = [mic.x - (normal[0] * distanceCm) / 100, mic.y - (normal[1] * distanceCm) / 100, mic.z - (normal[2] * distanceCm) / 100];
    const handle = { x: mic.x + HANDLE_OFFSET_M, y: mic.y, z: mic.z };
    st.shown = { mic, distanceCm, refPoint, normal, axis, frame, drv, handle };

    // Reference plane: perpendicular to the driver's normal through the reference point, centred on the cabinet's middle (the
    // projection of (W/2, H/2, 0) onto it). A thin margin around the baffle keeps the plane readable without dwarfing the
    // cabinet. The distance line runs from the plane to the capsule.
    const plane = new THREE.PlaneGeometry(g.width + 0.06, g.height + 0.06);
    const along = (g.width / 2 - refPoint[0]) * normal[0] + (g.height / 2 - refPoint[1]) * normal[1] + (0 - refPoint[2]) * normal[2];
    const planeCentre = new THREE.Vector3(g.width / 2 - along * normal[0], g.height / 2 - along * normal[1], -along * normal[2]);
    const planeBasis = new THREE.Matrix4().makeBasis(
      new THREE.Vector3(1, 0, 0),
      new THREE.Vector3(frame.across[0], frame.across[1], frame.across[2]),
      new THREE.Vector3(normal[0], normal[1], normal[2]),
    );
    planeBasis.setPosition(planeCentre);
    plane.applyMatrix4(planeBasis);
    addMesh(gizmo, plane, materials.refPlane);
    gizmo.add(new THREE.LineSegments(new THREE.EdgesGeometry(plane), materials.refEdge));
    const distLine = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(refPoint[0], refPoint[1], refPoint[2]), new THREE.Vector3(mic.x, mic.y, mic.z)]),
      materials.distanceLine,
    );
    distLine.computeLineDistances();
    gizmo.add(distLine);

    // Capsule: the diaphragm at the mic position facing the speaker along the axis, the body behind it.
    const q = new THREE.Quaternion().setFromUnitVectors(UP, new THREE.Vector3(axis[0], axis[1], axis[2]));
    const body = new THREE.Mesh(new THREE.CylinderGeometry(CAPSULE_RADIUS_M, CAPSULE_RADIUS_M, CAPSULE_LENGTH_M, 28, 1, false), materials.micBody);
    body.quaternion.copy(q);
    body.position.set(
      mic.x - (axis[0] * CAPSULE_LENGTH_M) / 2,
      mic.y - (axis[1] * CAPSULE_LENGTH_M) / 2,
      mic.z - (axis[2] * CAPSULE_LENGTH_M) / 2,
    );
    gizmo.add(body);
    const head = new THREE.Mesh(new THREE.CylinderGeometry(CAPSULE_RADIUS_M * 1.02, CAPSULE_RADIUS_M * 1.02, 0.002, 28, 1, false), materials.micHead);
    head.quaternion.copy(q);
    head.position.set(mic.x - axis[0] * 0.001, mic.y - axis[1] * 0.001, mic.z - axis[2] * 0.001);
    gizmo.add(head);
    gizmo.add(
      new THREE.Line(
        new THREE.BufferGeometry().setFromPoints([
          new THREE.Vector3(mic.x, mic.y, mic.z),
          new THREE.Vector3(mic.x + axis[0] * 0.06, mic.y + axis[1] * 0.06, mic.z + axis[2] * 0.06),
        ]),
        materials.axisLine,
      ),
    );

    // Pick targets (invisible spheres) and the visible distance handle.
    const micPick = new THREE.Mesh(new THREE.SphereGeometry(0.03, 16, 12), materials.pick);
    micPick.position.set(mic.x, mic.y, mic.z);
    micPick.userData.kind = "mic";
    gizmo.add(micPick);
    const handleMesh = new THREE.Mesh(new THREE.OctahedronGeometry(0.008, 0), materials.distanceHandle);
    handleMesh.position.set(handle.x, handle.y, handle.z);
    gizmo.add(handleMesh);
    const distPick = new THREE.Mesh(new THREE.SphereGeometry(0.024, 12, 10), materials.pick);
    distPick.position.set(handle.x, handle.y, handle.z);
    distPick.userData.kind = "distance";
    gizmo.add(distPick);
    st.pick = { mic: micPick, distance: distPick };
  }

  function rayFromEvent(event) {
    const rect = canvas.getBoundingClientRect();
    const ndc = new THREE.Vector2(
      ((event.clientX - rect.left) / rect.width) * 2 - 1,
      -((event.clientY - rect.top) / rect.height) * 2 + 1,
    );
    raycaster.setFromCamera(ndc, camera);
    const o = raycaster.ray.origin;
    const d = raycaster.ray.direction;
    return { origin: [o.x, o.y, o.z], dir: [d.x, d.y, d.z] };
  }

  function hitKind(event) {
    if (!st.pick) return null;
    rayFromEvent(event);
    const hits = raycaster.intersectObjects([st.pick.distance, st.pick.mic], false);
    return hits.length ? hits[0].object.userData.kind : null;
  }

  // Capture phase on the container: runs before OrbitControls' listener on the canvas, so a grab on the
  // gizmo never starts a camera rotation.
  function onPointerDown(event) {
    if (event.button !== 0 || event.target !== canvas || st.drag || !st.shown) return;
    const kind = hitKind(event);
    if (!kind) return;
    const ray = rayFromEvent(event);
    const shown = st.shown;
    const mode = kind === "distance" || event.shiftKey ? "distance" : "plane";
    let grab;
    if (mode === "distance") {
      // The distance moves the capsule along the driver's normal, so the grab is a parameter along the line through the handle.
      grab = closestLineParam(ray.origin, ray.dir, [shown.handle.x, shown.handle.y, shown.handle.z], shown.normal);
      if (grab === null) return;
    } else {
      // The capsule moves in the driver's plane, perpendicular to its normal; the grab keeps the point under the pointer.
      const hit = rayPointOnPlane(ray.origin, ray.dir, [shown.mic.x, shown.mic.y, shown.mic.z], shown.normal);
      if (!hit) return;
      grab = [hit[0] - shown.mic.x, hit[1] - shown.mic.y, hit[2] - shown.mic.z];
    }
    event.stopPropagation();
    event.preventDefault();
    st.drag = { mode, shown, grab, pointerId: event.pointerId };
    st.local = { mic: { ...shown.mic }, distanceCm: shown.distanceCm };
    st.awaitingEcho = false;
    orbit.enabled = false;
    canvas.setPointerCapture(event.pointerId);
    canvas.classList.add("grabbing");
  }

  function onPointerMove(event) {
    if (!st.drag) {
      canvas.classList.toggle("gizmo-hover", hitKind(event) !== null);
      return;
    }
    if (event.pointerId !== st.drag.pointerId) return;
    const { shown, mode, grab } = st.drag;
    const ray = rayFromEvent(event);
    let offsetX;
    let offsetY;
    let distanceCm;
    let mic;
    const pointOf = (p) => ({ x: p[0], y: p[1], z: p[2] });
    if (mode === "plane") {
      const hit = rayPointOnPlane(ray.origin, ray.dir, [shown.mic.x, shown.mic.y, shown.mic.z], shown.normal);
      if (!hit) return;
      // The target is the hit point moved back by the grab offset, in the driver's frame (on a flat baffle: the same x and y).
      const target = [hit[0] - grab[0], hit[1] - grab[1], hit[2] - grab[2]];
      const [qx, qy] = frameCoords(shown.frame, target);
      offsetX = clamp(qx * 100, -OFFSET_LIMIT_CM, OFFSET_LIMIT_CM);
      offsetY = clamp(qy * 100, -OFFSET_LIMIT_CM, OFFSET_LIMIT_CM);
      distanceCm = shown.distanceCm;
      // The distance is unchanged, so the capsule keeps its place along the normal; the host places it from the offsets.
      const [, , along] = frameCoords(shown.frame, [shown.mic.x, shown.mic.y, shown.mic.z]);
      mic = pointOf(framePoint(shown.frame, [offsetX / 100, offsetY / 100, along]));
    } else {
      const s = closestLineParam(ray.origin, ray.dir, [shown.handle.x, shown.handle.y, shown.handle.z], shown.normal);
      if (s === null) return;
      distanceCm = distanceAfterMove(shown.distanceCm, 0, s - grab, DISTANCE_MAX_CM);
      const [qx, qy] = frameCoords(shown.frame, [shown.mic.x, shown.mic.y, shown.mic.z]);
      offsetX = clamp(qx * 100, -OFFSET_LIMIT_CM, OFFSET_LIMIT_CM);
      offsetY = clamp(qy * 100, -OFFSET_LIMIT_CM, OFFSET_LIMIT_CM);
      // The reference plane does not move, so the capsule moves along the normal by exactly the change in distance.
      const step = (distanceCm - shown.distanceCm) / 100;
      mic = pointOf([shown.mic.x + shown.normal[0] * step, shown.mic.y + shown.normal[1] * step, shown.mic.z + shown.normal[2] * step]);
    }
    st.local = { mic, distanceCm };
    queueSend({ offsetX, offsetY, distance: distanceCm });
    rebuildGizmo();
    requestRender();
  }

  function onPointerUp(event) {
    if (!st.drag || event.pointerId !== st.drag.pointerId) return;
    st.drag = null;
    orbit.enabled = true;
    canvas.classList.remove("grabbing");
    if (canvas.hasPointerCapture(event.pointerId)) canvas.releasePointerCapture(event.pointerId);
    flushSend(); // the last position is always sent, even if it fell inside the throttle window
    st.awaitingEcho = true;
    requestRender();
  }

  // Throttle: at most one setMicPosition per SEND_INTERVAL_MS; the latest arguments win.
  function queueSend(args) {
    st.pending = args;
    const wait = SEND_INTERVAL_MS - (performance.now() - st.lastSent);
    if (wait <= 0) flushSend();
    else if (!st.sendTimer) st.sendTimer = setTimeout(flushSend, wait);
  }

  function flushSend() {
    if (st.sendTimer) {
      clearTimeout(st.sendTimer);
      st.sendTimer = 0;
    }
    if (!st.pending) return;
    const args = st.pending;
    st.pending = null;
    st.lastSent = performance.now();
    if (!st.setMicPosition) st.setMicPosition = nativeFunction("setMicPosition");
    Promise.resolve(st.setMicPosition(args)).catch((err) => console.warn("Boxwright: setMicPosition failed", err));
  }

  function micContext() {
    const ctx = typeof getMicContext === "function" ? getMicContext() : null;
    return {
      driverChoice: ctx && Number.isFinite(ctx.driverChoice) ? ctx.driverChoice : 0,
      distanceCm: ctx && Number.isFinite(ctx.distanceCm) ? ctx.distanceCm : 2,
    };
  }

  container.addEventListener("pointerdown", onPointerDown, true);
  canvas.addEventListener("pointermove", onPointerMove);
  canvas.addEventListener("pointerup", onPointerUp);
  canvas.addEventListener("pointercancel", onPointerUp);
  canvas.addEventListener("pointerleave", () => canvas.classList.remove("gizmo-hover"));

  // ---------------------------------------------------------------- public API
  function refreshGizmo() {
    if (!st.geometry) return;
    rebuildGizmo();
    requestRender();
  }

  function dispose() {
    if (resizeObserver) resizeObserver.disconnect();
    else window.removeEventListener("resize", resize);
    container.removeEventListener("pointerdown", onPointerDown, true);
    orbit.dispose();
    clearGroup(cabinet);
    clearGroup(gizmo);
    for (const m of Object.values(materials)) m.dispose();
    renderer.dispose();
  }

  resize();
  // World point (metres) to CSS pixels from the canvas's top-left. The browser checks use it to aim a drag at
  // the capsule; the UI itself never calls it.
  function screenOf(x, y, z) {
    const v = new THREE.Vector3(x, y, z).project(camera);
    return { x: ((v.x + 1) / 2) * canvas.clientWidth, y: ((1 - v.y) / 2) * canvas.clientHeight };
  }

  return { available: true, setGeometry, refreshGizmo, resetView: fitCamera, dispose, screenOf };
}

// ---------------------------------------------------------------- helpers
function fallbackApi() {
  return { available: false, setGeometry() {}, refreshGizmo() {}, resetView() {}, dispose() {}, screenOf: () => null };
}

function rectShape(w, h) {
  const s = new THREE.Shape();
  s.moveTo(0, 0);
  s.lineTo(w, 0);
  s.lineTo(w, h);
  s.lineTo(0, h);
  s.closePath();
  return s;
}

function circlePath(cx, cy, r, clockwise = false) {
  const p = new THREE.Path();
  p.absarc(cx, cy, r, 0, Math.PI * 2, clockwise);
  return p;
}

function extrude(shape, depth, curveSegments) {
  return new THREE.ExtrudeGeometry(shape, { depth, bevelEnabled: false, curveSegments });
}

function addMesh(parent, geometry, material) {
  const mesh = new THREE.Mesh(geometry, material);
  parent.add(mesh);
  const outline = material.userData.outline;
  if (outline) parent.add(new THREE.LineSegments(new THREE.EdgesGeometry(geometry, 30), outline));
  return mesh;
}

function addBox(parent, sx, sy, sz, cx, cy, cz, material) {
  const geometry = new THREE.BoxGeometry(Math.max(1e-3, sx), Math.max(1e-3, sy), Math.max(1e-3, sz));
  geometry.translate(cx, cy, cz);
  return addMesh(parent, geometry, material);
}

// Lathe profile: (radius, z) pairs. The lathe axis is Y; rotating by +90° about X turns it into the z axis
// and keeps the profile's z as the height.
function addLathe(parent, profile, x, y, material) {
  const geometry = new THREE.LatheGeometry(profile, 48);
  geometry.rotateX(Math.PI / 2);
  geometry.translate(x, y, 0);
  return addMesh(parent, geometry, material);
}

// A prism along x, from x0 to x0 + width, whose cross-section is the polygon `points` (y, z) in the cabinet frame. The slanted
// layout's side, top and outline shapes are not boxes, so they are built from their profile (MODEL §5.6.1).
function profileGeometry(points, x0, width) {
  const shape = new THREE.Shape(points.map(([y, z]) => new THREE.Vector2(y, z)));
  const geometry = new THREE.ExtrudeGeometry(shape, { depth: width, bevelEnabled: false, curveSegments: 1 });
  // Shape x → world y, shape y → world z, extrusion → world x: a cyclic permutation, so the faces keep their orientation.
  geometry.applyMatrix4(new THREE.Matrix4().set(0, 0, 1, x0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1));
  return geometry;
}

// The baffle of the slanted layout (MODEL §5.6.1): a flat lower plate up to the hinge, and an upper plate in the plane tilted
// back by theta. Each plate has its own cutouts. The rows sit at H/2 +/- 0.155 m (MODEL §5.6.3), and a cutout that crosses the
// hinge is refused by the core (MODEL §5.6.7 (v)), so each driver lies wholly in one plate.
function addSlantedBaffle(parent, W, H, hingeY, theta, tb, cutoutR, drivers, material) {
  const cos = Math.cos(theta);
  const lower = rectShape(W, hingeY);
  const upper = rectShape(W, (H - hingeY) / cos); // the upper plate, measured along the tilted plane
  for (const d of drivers) {
    if (d.tilt > 0) upper.holes.push(circlePath(d.x, (d.y - hingeY) / cos, cutoutR));
    else lower.holes.push(circlePath(d.x, d.y, cutoutR));
  }
  addMesh(parent, extrude(lower, tb, 72).translate(0, 0, -tb), material);
  const plate = extrude(upper, tb, 72);
  plate.applyMatrix4(slantedPlateMatrix(theta, hingeY, tb));
  addMesh(parent, plate, material);
}

// Places the upper plate: shape x stays x, shape y runs up the tilted plane from the hinge, and the thickness lies behind the
// front plane, along the normal (0, sin θ, cos θ). A rotation about x and a translation, so no face is mirrored.
function slantedPlateMatrix(theta, hingeY, t) {
  const s = Math.sin(theta);
  const c = Math.cos(theta);
  return new THREE.Matrix4().set(1, 0, 0, 0, 0, c, s, hingeY - t * s, 0, -s, c, -t * c, 0, 0, 0, 1);
}

function clearGroup(group) {
  while (group.children.length) {
    const child = group.children[group.children.length - 1];
    child.traverse((node) => {
      if (node.geometry) node.geometry.dispose();
    });
    group.remove(child);
  }
}

function unitVector(v) {
  if (!Array.isArray(v)) return [0, 0, -1];
  const x = Number(v[0]);
  const y = Number(v[1]);
  const z = Number(v[2]);
  const len = Math.hypot(x, y, z);
  return len > 0 ? [x / len, y / len, z / len] : [0, 0, -1];
}

function captionText(g, backType, rear, count) {
  const cm = (m) => String(Math.round(m * 1000) / 10);
  const back = { closed: "closed back", open: "open back", half: "half-open back" }[backType];
  const mounting = rear ? "rear-loaded" : "front-loaded";
  const drivers = count === 1 ? "1 driver" : `${count} drivers`;
  return `${cm(g.width)} × ${cm(g.height)} × ${cm(g.depth)} cm · ${back} · ${mounting} · ${drivers}`;
}

function makeMaterials() {
  const edgeMat = (color, opacity) => new THREE.LineBasicMaterial({ color, transparent: opacity < 1, opacity });
  const wall = new THREE.MeshStandardMaterial({
    color: 0x8c6239, roughness: 0.8, transparent: true, opacity: 0.22, depthWrite: false, side: THREE.DoubleSide,
  });
  wall.userData.outline = edgeMat(0x9fb0c6, 0.8);
  const back = new THREE.MeshStandardMaterial({
    color: 0x8c6239, roughness: 0.8, transparent: true, opacity: 0.34, depthWrite: false, side: THREE.DoubleSide,
  });
  back.userData.outline = edgeMat(0x9fb0c6, 0.8);
  const baffle = new THREE.MeshStandardMaterial({ color: 0xc49a62, roughness: 0.7, side: THREE.DoubleSide });
  baffle.userData.outline = edgeMat(0x2b3440, 1);
  return {
    baffle,
    wall,
    back,
    paper: new THREE.MeshStandardMaterial({ color: 0xd9d3bf, roughness: 0.9, side: THREE.DoubleSide }),
    dust: new THREE.MeshStandardMaterial({ color: 0x2a2f36, roughness: 0.6, side: THREE.DoubleSide }),
    metal: new THREE.MeshStandardMaterial({ color: 0x59616c, roughness: 0.45, metalness: 0.7 }),
    flange: new THREE.MeshStandardMaterial({ color: 0x9aa3ad, roughness: 0.35, metalness: 0.8, side: THREE.DoubleSide }),
    selected: new THREE.MeshBasicMaterial({ color: 0x5ec2ff, transparent: true, opacity: 0.8, side: THREE.DoubleSide }),
    micBody: new THREE.MeshStandardMaterial({ color: 0x242830, roughness: 0.5 }),
    micHead: new THREE.MeshStandardMaterial({ color: 0xc5ccd6, roughness: 0.6 }),
    axisLine: new THREE.LineBasicMaterial({ color: 0x5ec2ff }),
    distanceLine: new THREE.LineDashedMaterial({ color: 0xffb454, dashSize: 0.008, gapSize: 0.005 }),
    refPlane: new THREE.MeshBasicMaterial({ color: 0x5ec2ff, transparent: true, opacity: 0.06, side: THREE.DoubleSide, depthWrite: false }),
    refEdge: edgeMat(0x5ec2ff, 0.45),
    edgeFaint: edgeMat(0x5b6573, 0.9),
    pick: new THREE.MeshBasicMaterial({ transparent: true, opacity: 0, depthWrite: false }),
    distanceHandle: new THREE.MeshBasicMaterial({ color: 0xffb454 }),
  };
}
