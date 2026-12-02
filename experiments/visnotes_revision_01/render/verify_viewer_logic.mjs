// Offline Node.js logic & DOM simulation verification for viewer_visnotes.html and viewer_visnotes.js
// Run: node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs
import assert from "node:assert/strict";
import { readFile, writeFile } from "node:fs/promises";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, "../../..");

const htmlText = await readFile(join(root, "viewer_visnotes.html"), "utf8");
const jsText = await readFile(join(root, "viewer_visnotes.js"), "utf8");
const auditScriptText = await readFile(join(here, "technical_audit.mjs"), "utf8");
const fixture = JSON.parse(await readFile(join(here, "audit_fixture.json"), "utf8"));

// Verify technical_audit.mjs seam and { files } option passing
assert.ok(auditScriptText.includes("}, { files });"), "technical_audit.mjs must pass { files } to withBrowser");
const auditSeam = "    const params = new URLSearchParams(window.location.search);";
assert.equal(jsText.split(auditSeam).length, 2, "Audit seam must match viewer_visnotes.js exactly once");

// 1. Verify HTML structure & CSS rule fix (select height scoped strictly to #node-results)
assert.ok(!/^\s*select\s*\{[^}]*height\s*:/m.test(htmlText), "Global select { height } must not exist");
assert.ok(/#node-results\s*\{[^}]*height\s*:\s*6\.55rem/.test(htmlText), "#node-results must retain height: 6.55rem");
assert.ok(htmlText.includes('data-theme="light"'), "Light theme must be default on <html>");
for (const id of [
    "status", "panes", "layer-low", "layer-high", "spacing", "spacing-value",
    "node-query", "node-results", "node-details", "clear-node", "remove-b",
    "reset-view", "focus-zoom", "all-layers", "theme-mode", "xray-toggle",
    "cues-toggle", "global-style", "style-a", "style-b", "file-a", "file-b",
]) {
    assert.ok(htmlText.includes(`id="${id}"`), `Missing DOM element #${id}`);
}

// 2. Build lightweight DOM + Three.js mock harness to execute viewer_visnotes.js directly
let triangulateCount = 0;

function makeThreeMock() {
    const srgbToLinear = (c) => (c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4));
    const linearToSrgb = (c) => (c <= 0.0031308 ? c * 12.92 : 1.055 * Math.pow(c, 1 / 2.4) - 0.055);
    class Color {
        constructor(hex = 0xffffff) { this.set(hex); }
        set(val) {
            if (typeof val === "string") {
                const clean = val.replace("#", "");
                this.r = srgbToLinear(parseInt(clean.slice(0, 2), 16) / 255);
                this.g = srgbToLinear(parseInt(clean.slice(2, 4), 16) / 255);
                this.b = srgbToLinear(parseInt(clean.slice(4, 6), 16) / 255);
            } else if (typeof val === "number") {
                this.r = srgbToLinear(((val >> 16) & 255) / 255);
                this.g = srgbToLinear(((val >> 8) & 255) / 255);
                this.b = srgbToLinear((val & 255) / 255);
            }
            return this;
        }
        clone() { const c = new Color(); c.r = this.r; c.g = this.g; c.b = this.b; return c; }
        copy(c) { this.r = c.r; this.g = c.g; this.b = c.b; return this; }
        lerp(c, alpha) {
            this.r += (c.r - this.r) * alpha;
            this.g += (c.g - this.g) * alpha;
            this.b += (c.b - this.b) * alpha;
            return this;
        }
        convertLinearToSRGB() {
            this.r = linearToSrgb(this.r);
            this.g = linearToSrgb(this.g);
            this.b = linearToSrgb(this.b);
            return this;
        }
        getHexString(colorSpace = "srgb") {
            const conv = colorSpace === "srgb" ? linearToSrgb : (x) => x;
            const h = (v) => Math.round(Math.max(0, Math.min(1, conv(v))) * 255).toString(16).padStart(2, "0");
            return h(this.r) + h(this.g) + h(this.b);
        }
    }
    class Vector2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
    class Vector3 {
        constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
        set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
        copy(v) { this.x = v.x; this.y = v.y; this.z = v.z; return this; }
        clone() { return new Vector3(this.x, this.y, this.z); }
        add(v) { this.x += v.x; this.y += v.y; this.z += v.z; return this; }
        sub(v) { this.x -= v.x; this.y -= v.y; this.z -= v.z; return this; }
        multiplyScalar(s) { this.x *= s; this.y *= s; this.z *= s; return this; }
        normalize() { const l = Math.hypot(this.x, this.y, this.z) || 1; return this.multiplyScalar(1 / l); }
        equals(v) { return this.x === v.x && this.y === v.y && this.z === v.z; }
        distanceTo(v) { return Math.hypot(this.x - v.x, this.y - v.y, this.z - v.z); }
        toArray() { return [this.x, this.y, this.z]; }
        project(camera) {
            // Simple orthographic projection along camera forward direction
            const target = camera.target || new Vector3(0, 0, 0);
            const fwd = new Vector3(target.x - camera.position.x, target.y - camera.position.y, target.z - camera.position.z).normalize();
            const upRef = camera.up || new Vector3(0, 0, 1);
            // right = fwd x upRef
            const rx = fwd.y * upRef.z - fwd.z * upRef.y;
            const ry = fwd.z * upRef.x - fwd.x * upRef.z;
            const rz = fwd.x * upRef.y - fwd.y * upRef.x;
            const rLen = Math.hypot(rx, ry, rz) || 1;
            const r = new Vector3(rx / rLen, ry / rLen, rz / rLen);
            // camUp = r x fwd
            const u = new Vector3(
                r.y * fwd.z - r.z * fwd.y,
                r.z * fwd.x - r.x * fwd.z,
                r.x * fwd.y - r.y * fwd.x,
            );
            const rel = new Vector3(this.x - target.x, this.y - target.y, this.z - target.z);
            const px = rel.x * r.x + rel.y * r.y + rel.z * r.z;
            const py = rel.x * u.x + rel.y * u.y + rel.z * u.z;
            const pz = rel.x * fwd.x + rel.y * fwd.y + rel.z * fwd.z;
            const halfW = (camera.right - camera.left) / (2 * camera.zoom);
            const halfH = (camera.top - camera.bottom) / (2 * camera.zoom);
            return new Vector3(px / halfW, py / halfH, pz / (camera.far - camera.near));
        }
    }
    let uuidSeq = 0;
    class BufferAttribute {
        constructor(arr, itemSize) { this.array = arr; this.itemSize = itemSize; this.needsUpdate = false; }
        setXYZ(idx, x, y, z) { this.array[idx * 3] = x; this.array[idx * 3 + 1] = y; this.array[idx * 3 + 2] = z; }
    }
    class BufferGeometry {
        constructor() { this.uuid = "geom-" + (++uuidSeq); this.attrs = {}; this.userData = {}; }
        setFromPoints(pts) {
            const arr = new Float32Array(pts.length * 3);
            pts.forEach((p, i) => { arr[i * 3] = p.x; arr[i * 3 + 1] = p.y; arr[i * 3 + 2] = p.z || 0; });
            this.attrs.position = new BufferAttribute(arr, 3);
            return this;
        }
        setAttribute(name, attr) { this.attrs[name] = attr; }
        getAttribute(name) { return this.attrs[name]; }
        setIndex(idx) { this.index = idx; }
        dispose() {}
    }
    class RingGeometry extends BufferGeometry {}
    class Material {
        constructor(opts = {}) {
            this.color = new Color(opts.color ?? 0xffffff);
            this.opacity = opts.opacity ?? 1;
            this.depthWrite = opts.depthWrite ?? true;
            this.transparent = Boolean(opts.transparent);
            this.map = opts.map ?? null;
        }
        dispose() {}
    }
    class LineBasicMaterial extends Material {}
    class LineDashedMaterial extends Material {}
    class MeshBasicMaterial extends Material {}
    class PointsMaterial extends Material {}
    class SpriteMaterial extends Material {}
    class Object3D {
        constructor() {
            this.children = [];
            this.position = new Vector3();
            this.userData = {};
            this.visible = true;
            this.renderOrder = 0;
            this.scale = new Vector3(1, 1, 1);
        }
        add(...objs) { this.children.push(...objs); }
        clear() { this.children = []; }
        traverse(fn) { fn(this); for (const c of this.children) c.traverse(fn); }
    }
    class Group extends Object3D { constructor() { super(); this.type = "Group"; } }
    class Scene extends Object3D { constructor() { super(); this.type = "Scene"; } }
    class Line extends Object3D {
        constructor(g, m) { super(); this.type = "Line"; this.isLine = true; this.geometry = g; this.material = m; }
        computeLineDistances() {}
    }
    class LineLoop extends Line {}
    class Mesh extends Object3D {
        constructor(g, m) { super(); this.type = "Mesh"; this.isMesh = true; this.geometry = g; this.material = m; }
    }
    class Points extends Object3D {
        constructor(g, m) { super(); this.type = "Points"; this.geometry = g; this.material = m; }
    }
    class Sprite extends Object3D {
        constructor(m) { super(); this.type = "Sprite"; this.material = m; }
    }
    class OrthographicCamera extends Object3D {
        constructor(l, r, t, b, n, f) {
            super();
            this.isOrthographicCamera = true;
            this.left = l; this.right = r; this.top = t; this.bottom = b; this.near = n; this.far = f;
            this.zoom = 1;
            this.up = new Vector3(0, 0, 1);
            this.target = new Vector3(0, 0, 0);
        }
        updateProjectionMatrix() {}
        getWorldDirection(out) {
            const d = new Vector3(this.target.x - this.position.x, this.target.y - this.position.y, this.target.z - this.position.z).normalize();
            return out.copy(d);
        }
    }
    class WebGLRenderer {
        constructor() {
            this.domElement = makeElement("canvas", { clientWidth: 1120, clientHeight: 620 });
            this._clear = new Color(0xffffff);
            this._clearAlpha = 1;
        }
        setClearColor(c, a = 1) { this._clear.set(c); this._clearAlpha = a; }
        getClearColor(out) { return out.copy(this._clear); }
        getClearAlpha() { return this._clearAlpha; }
        setPixelRatio() {}
        setSize(w, h) { this.domElement.width = w; this.domElement.height = h; }
        render() {}
    }
    class CanvasTexture { constructor() { this.needsUpdate = true; } dispose() {} }
    return {
        Color, Vector2, Vector3, Float32BufferAttribute: BufferAttribute, BufferGeometry, RingGeometry,
        LineBasicMaterial, LineDashedMaterial, MeshBasicMaterial, PointsMaterial, SpriteMaterial,
        Group, Scene, Line, LineLoop, Mesh, Points, Sprite, OrthographicCamera, WebGLRenderer, CanvasTexture,
        DoubleSide: 2,
        SRGBColorSpace: "srgb",
        ShapeUtils: {
            area(pts) {
                let a = 0;
                for (let i = 0; i < pts.length; i++) {
                    const p = pts[i], q = pts[(i + 1) % pts.length];
                    a += p.x * q.y - q.x * p.y;
                }
                return a / 2;
            },
            triangulateShape(pts) {
                triangulateCount++;
                const tris = [];
                for (let i = 1; i + 1 < pts.length; i++) tris.push([0, i, i + 1]);
                return tris;
            },
        },
    };
}

class FakeClassList {
    constructor() { this.set = new Set(); }
    toggle(name, force) {
        if (force === undefined) { if (this.set.has(name)) this.set.delete(name); else this.set.add(name); }
        else if (force) this.set.add(name);
        else this.set.delete(name);
    }
    contains(name) { return this.set.has(name); }
}

function makeElement(tag, extras = {}) {
    const listeners = new Map();
    const el = {
        tagName: tag.toUpperCase(),
        children: [],
        attributes: {},
        classList: new FakeClassList(),
        dataset: {},
        style: {},
        hidden: false,
        disabled: false,
        checked: false,
        value: "",
        selectedIndex: -1,
        clientWidth: extras.clientWidth ?? 1120,
        clientHeight: extras.clientHeight ?? 620,
        options: [],
        get valueAsNumber() { return Number(this.value); },
        set valueAsNumber(v) { this.value = String(v); },
        setAttribute(k, v) { this.attributes[k] = String(v); },
        getAttribute(k) { return this.attributes[k] ?? null; },
        addEventListener(type, fn) {
            if (!listeners.has(type)) listeners.set(type, []);
            listeners.get(type).push(fn);
        },
        dispatchEvent(ev) {
            for (const fn of (listeners.get(ev.type) ?? [])) fn(ev);
        },
        append(...nodes) { this.children.push(...nodes); },
        replaceChildren(...nodes) {
            this.children = [...nodes];
            if (this.tagName === "SELECT") {
                this.options = [];
                for (const n of nodes) {
                    if (n.options) this.options.push(...n.options);
                    else this.options.push(n);
                }
            }
        },
        querySelector(sel) {
            if (sel.startsWith(".")) {
                const cls = sel.slice(1);
                return this.children.find((c) => c.className === cls || c.classList?.contains(cls)) || makeElement("div");
            }
            return makeElement("div");
        },
        querySelectorAll(sel) {
            if (sel === ".mode-btn") return this._modeBtns || [];
            return [];
        },
        getContext() {
            return {
                clearRect() {}, setTransform() {}, beginPath() {}, moveTo() {}, lineTo() {},
                closePath() {}, stroke() {}, fillRect() {}, arc() {}, fillText() {},
            };
        },
        getBoundingClientRect() { return { x: 0, y: 0, left: 0, top: 0, width: this.clientWidth, height: this.clientHeight }; },
    };
    return el;
}

const elements = new Map();
for (const [id, tag] of [
    ["status", "p"], ["panes", "div"], ["layer-low", "input"], ["layer-high", "input"],
    ["spacing", "input"], ["spacing-value", "output"], ["node-query", "input"],
    ["node-results", "select"], ["node-details", "div"], ["clear-node", "button"],
    ["remove-b", "button"], ["reset-view", "button"], ["focus-zoom", "button"],
    ["all-layers", "button"], ["theme-mode", "select"], ["xray-toggle", "input"],
    ["cues-toggle", "input"], ["global-style", "div"], ["style-a", "select"], ["style-b", "select"],
    ["file-a", "input"], ["file-b", "input"], ["pane-a", "section"], ["pane-b", "section"],
]) {
    elements.set(id, makeElement(tag));
}
elements.get("spacing").value = "1";
elements.get("theme-mode").value = "light";
elements.get("cues-toggle").checked = true;
elements.get("style-a").value = "fill";
elements.get("style-b").value = "fill";
const modeBtns = ["fill", "outline", "focus"].map((m) => {
    const b = makeElement("button");
    b.dataset.style = m;
    b.setAttribute("aria-pressed", String(m === "fill"));
    return b;
});
elements.get("global-style")._modeBtns = modeBtns;
for (const slot of ["a", "b"]) {
    const pane = elements.get("pane-" + slot);
    const ds = makeElement("span"); ds.className = "dataset";
    const cnt = makeElement("p"); cnt.className = "counts";
    const stage = makeElement("div", { clientWidth: 1120, clientHeight: 620 }); stage.className = "stage";
    const ov = makeElement("canvas", { clientWidth: 220, clientHeight: 100 }); ov.className = "overview";
    pane.children.push(ds, cnt, stage, ov);
    pane.hidden = slot === "b";
}

globalThis.window = {
    location: { href: "http://127.0.0.1:8080/viewer_visnotes.html?a=audit_fixture.json", search: "?a=audit_fixture.json", origin: "http://127.0.0.1:8080" },
    devicePixelRatio: 1,
};
globalThis.document = {
    documentElement: makeElement("html"),
    getElementById: (id) => elements.get(id),
    createElement: (tag) => makeElement(tag),
    createDocumentFragment: () => {
        const frag = makeElement("frag");
        frag.options = [];
        frag.append = (opt) => frag.options.push(opt);
        return frag;
    },
};
globalThis.Option = class { constructor(text, value, _ds, selected) { this.text = text; this.value = value; this.selected = selected; } };
globalThis.Event = class { constructor(type) { this.type = type; } };
globalThis.ResizeObserver = class { observe() {} };
globalThis.requestAnimationFrame = (fn) => { queueMicrotask(fn); return 1; };
globalThis.fetch = async (url) => {
    const p = url.pathname;
    if (p.endsWith("audit_fixture.json")) return { ok: true, json: async () => fixture };
    if (p.endsWith("alternate.json")) return { ok: true, json: async () => ({ nodes: [{ id: 20, x: 0, y: 0 }], hyperedges: [{ id: 30, nodes: [20], layer: 0 }] }) };
    return { ok: false, status: 404 };
};

const THREE = makeThreeMock();
class OrbitControls {
    constructor(cam, dom) { this.camera = cam; this.target = new THREE.Vector3(); }
    addEventListener() {}
    update() { this.camera.target = this.target; }
}

// Transform viewer_visnotes.js ESM imports into callable test module
const transformed = jsText
    .replace('const [THREE, { OrbitControls }] = await Promise.all([\n        import("three"), import("three/addons/controls/OrbitControls.js"),\n    ]);', 'const { THREE, OrbitControls } = globalThis.__testDeps;')
    .replace('    const params = new URLSearchParams(window.location.search);', '    globalThis.__audit = { views, state, resetView, loadURL };\n    const params = new URLSearchParams(window.location.search);')
    .replace(/launch\(\)\.catch\([\s\S]*?\n\}\);/, '');

globalThis.__testDeps = { THREE, OrbitControls };
const modUrl = "data:text/javascript;base64," + Buffer.from(transformed + "\nawait launch();\n", "utf8").toString("base64");
await import(modUrl);
await new Promise((r) => setTimeout(r, 20));

const { views, state, resetView, loadURL } = globalThis.__audit;
const view = views[0];
const bootCamPos = view.camera.position.toArray();
const bootTarget = view.controls.target.toArray();
const bootZoom = view.camera.zoom;
assert.equal(view.entries.length, 8, "Should load all 8 fixture edges");
assert.equal(elements.get("theme-mode").value, "light", "Default theme must be light");
assert.equal(view.renderer.getClearColor(new THREE.Color()).getHexString(), "f8fafc", "Clear color must be light #f8fafc");
assert.equal(view.renderer.getClearAlpha(), 1, "Clear alpha must be 1");

// Item 8: Unary & binary edges have exactly 1 object each with depthWrite=false
const degs = view.entries.filter((e) => e.edge.members.length < 3).map((e) => [e.edge.members.length, e.objects.length, e.objects[0].material.depthWrite]);
assert.ok(degs.every(([, n, dw]) => n === 1 && dw === false), "Unary/binary glyphs must have 1 mesh & depthWrite=false");

// Item 1 & Item 11: Select vertex 1 -> 2 pillar segments [0,1] & [1,2], 2 contact sockets
const selectVertex = (id) => {
    const sel = elements.get("node-results");
    sel.value = sel.options.find((o) => JSON.parse(o.value)[0] === id).value;
    sel.dispatchEvent(new Event("change"));
};
selectVertex(1);
view.render();
assert.equal(view.pillarSegments.length, 2, "Pillar [0,2] must split at layer 1 into 2 segments");
assert.equal(view.socketMeshes.length, 2, "Vertex 1 occupies layers 0 and 2 -> 2 contact sockets");
const blocker = view.entries.find((e) => e.edge.label === "Nonmember blocker");
const blockerOrder = blocker.objects[0].renderOrder;
assert.ok(view.pillarSegments[0].renderOrder < blockerOrder, "Lower segment [0,1] must render behind layer-1 Nonmember blocker");
assert.ok(view.pillarSegments[1].renderOrder > blockerOrder, "Upper segment [1,2] must render in front of layer-1 Nonmember blocker");

// Flip elevation to -35 (camera below -> direction.z > 0)
view.camera.position.set(1, 1, -1);
view.render();
assert.ok(view.pillarSegments[1].renderOrder < blocker.objects[0].renderOrder, "When looking from below, upper segment [1,2] is behind blocker");
assert.ok(view.pillarSegments[0].renderOrder > blocker.objects[0].renderOrder, "When looking from below, lower segment [0,1] is in front of blocker");

// X-ray toggle overrides segment order to foreground
elements.get("xray-toggle").checked = true;
elements.get("xray-toggle").dispatchEvent(new Event("change"));
view.render();
assert.ok(view.pillarSegments.every((s) => s.renderOrder > blocker.objects[0].renderOrder), "X-ray toggle lifts all segments to front");
elements.get("xray-toggle").checked = false;
elements.get("xray-toggle").dispatchEvent(new Event("change"));
resetView();

// Item 9: Outline dimming with vs without selection + Focus+Context filtering
elements.get("clear-node").dispatchEvent(new Event("click"));
elements.get("style-a").value = "outline";
elements.get("style-a").dispatchEvent(new Event("change"));
const clearedOutlineAlpha = blocker.objects[1].material.opacity;
const clearedPointAlpha = view.levelPoints[0].mesh.material.opacity;

selectVertex(1);
const selectedOutlineAlpha = blocker.objects[1].material.opacity;
const selectedPointAlpha = view.levelPoints[0].mesh.material.opacity;
assert.ok(selectedOutlineAlpha < clearedOutlineAlpha, `Outline mode must dim nonselected edges (${selectedOutlineAlpha} < ${clearedOutlineAlpha})`);
assert.ok(selectedPointAlpha < clearedPointAlpha, `Outline mode must dim points (${selectedPointAlpha} < ${clearedPointAlpha})`);

elements.get("style-a").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
const pickMeEdge = view.entries.find((e) => e.edge.label === "Pick me");
assert.equal(pickMeEdge.objects[0].visible, false, "1-hop Focus+Context must hide distant edge");

// Item 10: Single-layer duplicate vertex 13 produces 0 pillar segments and 1 socket
selectVertex(13);
assert.equal(view.pillarSegments.length, 0, "Single-layer duplicate edges must not produce zero-length pillar");
assert.equal(view.socketMeshes.length, 1, "Single-layer vertex must have 1 contact socket");

// Item 13: Re-rendering frames does not call triangulateShape
const triBefore = triangulateCount;
for (const z of [1, -1, 0.5]) {
    view.camera.position.set(1, 1, z);
    view.render();
}
assert.equal(triangulateCount, triBefore, "Rendering frames must never re-triangulate polygons");

// Item 4 & 5: Pivot XY-centered with Z offset, and reset restores initial camera
elements.get("reset-view").dispatchEvent(new Event("click"));
const expectedZ = view.data.maxHeight * state().step / 2;
assert.equal(bootTarget[2], expectedZ, "Target Z must be maxHeight*step/2");
const ndcTarget = view.controls.target.clone().project(view.camera).toArray();
assert.ok(Math.abs(ndcTarget[0]) < 1e-8 && Math.abs(ndcTarget[1]) < 1e-8, "Target must project to NDC (0,0)");

// Item 15: Orthographic equal widths at z=0 and z=0.02
const p0a = new THREE.Vector3(...view.xy({ x: 1.5, y: 1.1 }), 0).project(view.camera);
const p0b = new THREE.Vector3(...view.xy({ x: -1.5, y: -1.1 }), 0).project(view.camera);
const p2a = new THREE.Vector3(...view.xy({ x: 1.5, y: 1.1 }), 0.02).project(view.camera);
const p2b = new THREE.Vector3(...view.xy({ x: -1.5, y: -1.1 }), 0.02).project(view.camera);
assert.ok(Math.abs(Math.abs(p0a.x - p0b.x) - Math.abs(p2a.x - p2b.x)) < 1e-8, "Orthographic projection must preserve widths across depth");

// Rotate & zoom, then reset
view.camera.position.set(2, -1, 3);
view.camera.zoom = 2.5;
elements.get("reset-view").dispatchEvent(new Event("click"));
assert.ok(view.camera.position.toArray().every((v, i) => Math.abs(v - bootCamPos[i]) < 1e-8), "Reset restores camera position");
assert.ok(view.controls.target.toArray().every((v, i) => Math.abs(v - bootTarget[i]) < 1e-8), "Reset restores target");
assert.equal(view.camera.zoom, bootZoom, "Reset restores zoom=1");

// Theme toggle, cues toggle, focus-zoom, spacing change (also verifying Linear->sRGB conversion like Three r180)
const lightRaw = view.renderer.getClearColor(new THREE.Color());
assert.equal(Math.round(lightRaw.r * 255), 239, "Linear red channel of #f8fafc is ~239 in Three r180");
const lightSrgb = lightRaw.clone().convertLinearToSRGB();
assert.deepEqual([Math.round(lightSrgb.r * 255), Math.round(lightSrgb.g * 255), Math.round(lightSrgb.b * 255)], [248, 250, 252]);
assert.equal(lightRaw.getHexString(THREE.SRGBColorSpace), "f8fafc");

elements.get("theme-mode").value = "dark";
elements.get("theme-mode").dispatchEvent(new Event("change"));
const darkRaw = view.renderer.getClearColor(new THREE.Color());
assert.equal(darkRaw.getHexString(THREE.SRGBColorSpace), "0b1120", "Dark theme changes clearColor");
const darkSrgb = darkRaw.clone().convertLinearToSRGB();
assert.ok([darkSrgb.r, darkSrgb.g, darkSrgb.b].every((v) => Math.round(v * 255) <= 45));
elements.get("theme-mode").value = "light";
elements.get("theme-mode").dispatchEvent(new Event("change"));
assert.equal(view.renderer.getClearColor(new THREE.Color()).getHexString(THREE.SRGBColorSpace), "f8fafc", "Light theme restores clearColor");

elements.get("cues-toggle").checked = false;
elements.get("cues-toggle").dispatchEvent(new Event("change"));
assert.equal(view.cues.visible, false, "Cues toggle hides layer cues");
elements.get("cues-toggle").checked = true;
elements.get("cues-toggle").dispatchEvent(new Event("change"));
assert.equal(view.cues.visible, true, "Cues toggle shows layer cues");

selectVertex(1);
// Regression test: fractional layer-low=0.5 / layer-high=1.5 preserves layer-1 occlusion ordering
elements.get("layer-low").value = "0.5";
elements.get("layer-low").dispatchEvent(new Event("change"));
elements.get("layer-high").value = "1.5";
elements.get("layer-high").dispatchEvent(new Event("change"));
view.render();
assert.equal(view.pillarSegments.length, 2, "Fractional slice [0.5, 1.5] splits across layer 1");
assert.ok(view.pillarSegments[0].renderOrder < blocker.objects[0].renderOrder, "Fractional lower segment [0.5, 1] must be behind blocker");
assert.ok(view.pillarSegments[1].renderOrder > blocker.objects[0].renderOrder, "Fractional upper segment [1, 1.5] must be in front of blocker");
view.camera.position.set(1, 1, -1);
view.render();
assert.ok(view.pillarSegments[1].renderOrder < blocker.objects[0].renderOrder, "Reversed view puts [1, 1.5] behind blocker");
assert.ok(view.pillarSegments[0].renderOrder > blocker.objects[0].renderOrder, "Reversed view puts [0.5, 1] in front of blocker");
elements.get("all-layers").dispatchEvent(new Event("click"));
resetView();

elements.get("focus-zoom").dispatchEvent(new Event("click"));
assert.ok(view.camera.zoom >= 1, "Focus zoom adjusts camera zoom");
elements.get("reset-view").dispatchEvent(new Event("click"));
elements.get("clear-node").dispatchEvent(new Event("click"));

// Test loading full DBLP TVCG layout (1008 nodes, 429 edges) and selecting hub 103
const dblpLayout = JSON.parse(await readFile(join(root, "results/experiments/visnotes_agenda_a_01/measure-01/dblp/full/seed-0/layout.json"), "utf8"));
const origFetch = globalThis.fetch;
globalThis.fetch = async (url) => {
    if (url.pathname.endsWith("dblp.json")) return { ok: true, json: async () => dblpLayout };
    return origFetch(url);
};
await loadURL(view, "/dblp.json");
assert.equal(view.entries.length, 429, "DBLP TVCG must load all 429 edges");
selectVertex(103);
elements.get("style-a").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
elements.get("focus-zoom").dispatchEvent(new Event("click"));
view.render();
const visibleInFocus = view.entries.filter((e) => e.objects[0].visible).length;
assert.ok(visibleInFocus > 12 && visibleInFocus < 429, `1-hop Focus+Context must filter DBLP edges (got ${visibleInFocus}/429)`);
assert.equal(view.socketMeshes.length, 3, "Hub 103 proposed spans layers {4,5,6} -> 3 contact sockets");
assert.ok(view.camera.zoom > 3.0, `Focus zoom based on direct edges should strongly magnify Hub 103 (zoom=${view.camera.zoom})`);
globalThis.fetch = origFetch;
await loadURL(view, "/audit_fixture.json");

// Item 7 & 14: 404 preserves scene; alternate load switches; restore recovers
await loadURL(view, "/missing.json");
assert.ok(elements.get("status").textContent.includes("404"));
assert.equal(view.entries.length, 8);
await loadURL(view, "/alternate.json");
assert.equal(view.entries.length, 1);
assert.equal(elements.get("status").textContent, "");
await loadURL(view, "/audit_fixture.json");
assert.equal(view.entries.length, 8);
assert.equal(elements.get("status").textContent, "");

const summary = {
    verified_mode: "offline-node-logic-and-dom-simulation",
    html_select_fix_verified: true,
    light_theme_default_verified: true,
    items_checked_in_simulation: [1, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15],
    note: "Headless Chrome WebGL pixel verification requires unsandboxed network/process execution; logic & renderOrder & material opacity verified deterministically in Node.",
};
await writeFile(join(here, "logic_verification_report.json"), JSON.stringify(summary, null, 2) + "\n", "utf8");
console.log("Logic & DOM simulation PASSED:", JSON.stringify(summary));
