// Offline Node.js logic, userData.role, & DOM simulation verification for viewer_visnotes.html and viewer_visnotes.js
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

const ALLOWED_ROLES = new Set([
    "face_fill", "face_outline", "pillar_main", "pillar_sub", "pillar_halo",
    "socket", "node_sphere", "layer_plate", "layer_bracket", "footprint", "pierce-ring",
]);
const JAPANESE_RE = /[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff\uff00-\uffef]/;

// 0. Static checks: seam, offline purity, ONE_HOP_PAD=0.02, HTML/CSS structure
assert.ok(auditScriptText.includes("}, { files });"), "technical_audit.mjs must pass { files } to withBrowser");
const auditSeam = "    const params = new URLSearchParams(window.location.search);";
assert.equal(jsText.split(auditSeam).length, 2, "Audit seam must match viewer_visnotes.js exactly once");
assert.ok(/const\s+ONE_HOP_PAD\s*=\s*0\.02\s*;/.test(jsText), "ONE_HOP_PAD must be unified to 0.02");

// Offline static check: zero external URLs in HTML/JS
const externalUrlRe = /https?:\/\/[^\s"'`<>)]+/gi;
const htmlExternal = (htmlText.match(externalUrlRe) || []).filter((u) => !/^https?:\/\/(127\.0\.0\.1|localhost)/.test(u));
const jsExternal = (jsText.match(externalUrlRe) || []).filter((u) => !/^https?:\/\/(127\.0\.0\.1|localhost)/.test(u));
assert.deepEqual(htmlExternal, [], `External URLs found in viewer_visnotes.html: ${htmlExternal}`);
assert.deepEqual(jsExternal, [], `External URLs found in viewer_visnotes.js: ${jsExternal}`);

// 1. HTML structure & CSS checks
assert.ok(!/^\s*select\s*\{[^}]*height\s*:/m.test(htmlText), "Global select { height } must not exist");
assert.ok(/#node-results\s*\{[^}]*height\s*:\s*6\.55rem/.test(htmlText), "#node-results must retain height: 6.55rem");
assert.ok(htmlText.includes('data-theme="light"'), "Light theme must be default on <html>");
for (const id of [
    "app-title", "status", "panes", "layer-low", "layer-high", "spacing", "spacing-value",
    "expand", "expand-value", "node-query", "node-results", "node-details", "clear-node",
    "remove-b", "reset-view", "focus-zoom", "all-layers", "theme-mode", "lang-mode",
    "xray-toggle", "cues-toggle", "opaque-toggle", "fillet-toggle", "hub-pillars-toggle",
    "anonymize-toggle", "pierce-toggle", "zghost-toggle", "global-style", "elevation-presets", "azimuth-presets",
    "framing-mode", "style-a", "style-b", "file-a", "file-b", "pane-a", "pane-b",
]) {
    assert.ok(htmlText.includes(`id="${id}"`), `Missing DOM element #${id}`);
}

// 2. Build comprehensive Three.js + DOM mock harness
let triangulateCount = 0;
const canvasTextLog = [];

function makeThreeMock() {
    const srgbToLinear = (c) => (c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4));
    const linearToSrgb = (c) => (c <= 0.0031308 ? c * 12.92 : 1.055 * Math.pow(c, 1 / 2.4) - 0.055);
    class Color {
        constructor(hex = 0xffffff) { this.set(hex); }
        set(val) {
            if (val instanceof Color) return this.copy(val);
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
            const target = camera.target || new Vector3(0, 0, 0);
            const fwd = new Vector3(target.x - camera.position.x, target.y - camera.position.y, target.z - camera.position.z).normalize();
            const upRef = camera.up || new Vector3(0, 0, 1);
            const rx = fwd.y * upRef.z - fwd.z * upRef.y;
            const ry = fwd.z * upRef.x - fwd.x * upRef.z;
            const rz = fwd.x * upRef.y - fwd.y * upRef.x;
            const rLen = Math.hypot(rx, ry, rz) || 1;
            const r = new Vector3(rx / rLen, ry / rLen, rz / rLen);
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
    class Quaternion {
        constructor(x = 0, y = 0, z = 0, w = 1) { this.x = x; this.y = y; this.z = z; this.w = w; }
    }
    class Matrix4 {
        constructor() { this.elements = [1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]; }
        compose(pos, _quat, scale) {
            this.elements = [
                scale.x, 0, 0, 0,
                0, scale.y, 0, 0,
                0, 0, scale.z, 0,
                pos.x, pos.y, pos.z, 1,
            ];
            return this;
        }
        clone() { const m = new Matrix4(); m.elements = [...this.elements]; return m; }
    }

    let uuidSeq = 0;
    class BufferAttribute {
        constructor(arr, itemSize) { this.array = arr; this.itemSize = itemSize; this.needsUpdate = false; }
        setXYZ(idx, x, y, z) { this.array[idx * 3] = x; this.array[idx * 3 + 1] = y; this.array[idx * 3 + 2] = z; }
    }
    class BufferGeometry {
        constructor() { this.uuid = "geom-" + (++uuidSeq); this.type = "BufferGeometry"; this.attrs = {}; this.userData = {}; }
        setFromPoints(pts) {
            const arr = new Float32Array(pts.length * 3);
            pts.forEach((p, i) => { arr[i * 3] = p.x; arr[i * 3 + 1] = p.y; arr[i * 3 + 2] = p.z || 0; });
            this.attrs.position = new BufferAttribute(arr, 3);
            return this;
        }
        setAttribute(name, attr) { this.attrs[name] = attr; }
        getAttribute(name) { return this.attrs[name]; }
        setIndex(idx) { this.index = idx; }
        computeVertexNormals() {}
        translate(dx, dy, dz) { this._translated = [dx, dy, dz]; return this; }
        rotateX(a) { this._rotX = (this._rotX || 0) + a; return this; }
        rotateZ(a) { this._rotZ = (this._rotZ || 0) + a; return this; }
        dispose() {}
    }
    class Shape {
        constructor(pts = []) { this.points = pts; }
    }
    class ShapeGeometry extends BufferGeometry {
        constructor(shape) {
            super();
            this.type = "ShapeGeometry";
            this.shape = shape;
            if (shape?.points?.length >= 3) ShapeUtils.triangulateShape(shape.points, []);
        }
    }
    class ExtrudeGeometry extends BufferGeometry {
        constructor(shape, opts = {}) {
            super();
            this.type = "ExtrudeGeometry";
            this.shape = shape;
            this.parameters = { options: opts };
            if (shape?.points?.length >= 3) ShapeUtils.triangulateShape(shape.points, []);
        }
    }
    class RingGeometry extends BufferGeometry {
        constructor(innerR, outerR, segs) {
            super();
            this.type = "RingGeometry";
            this.parameters = { innerRadius: innerR, outerRadius: outerR, thetaSegments: segs };
        }
    }
    class CylinderGeometry extends BufferGeometry {
        constructor(rTop, rBot, height, rSegs, hSegs, openEnded) {
            super();
            this.type = "CylinderGeometry";
            this.parameters = { radiusTop: rTop, radiusBottom: rBot, height, radialSegments: rSegs, heightSegments: hSegs, openEnded };
        }
    }
    class SphereGeometry extends BufferGeometry {
        constructor(radius, wSegs, hSegs) {
            super();
            this.type = "SphereGeometry";
            this.parameters = { radius, widthSegments: wSegs, heightSegments: hSegs };
        }
    }

    class Material {
        constructor(opts = {}) {
            this.color = new Color(opts.color ?? 0xffffff);
            this.opacity = opts.opacity ?? 1;
            this.depthWrite = opts.depthWrite ?? true;
            this.depthTest = opts.depthTest ?? true;
            this.transparent = Boolean(opts.transparent);
            this.side = opts.side ?? 0;
            this.map = opts.map ?? null;
        }
        dispose() {}
    }
    class LineBasicMaterial extends Material { constructor(o) { super(o); this.type = "LineBasicMaterial"; } }
    class LineDashedMaterial extends Material { constructor(o) { super(o); this.type = "LineDashedMaterial"; } }
    class MeshBasicMaterial extends Material { constructor(o) { super(o); this.type = "MeshBasicMaterial"; } }
    class MeshStandardMaterial extends Material {
        constructor(opts = {}) {
            super(opts);
            this.type = "MeshStandardMaterial";
            this.roughness = opts.roughness ?? 1;
            this.metalness = opts.metalness ?? 0;
            this.emissive = new Color(opts.emissive ?? 0x000000);
            this.emissiveIntensity = opts.emissiveIntensity ?? 1;
            this.polygonOffset = Boolean(opts.polygonOffset);
        }
    }
    class PointsMaterial extends Material { constructor(o) { super(o); this.type = "PointsMaterial"; } }
    class SpriteMaterial extends Material { constructor(o) { super(o); this.type = "SpriteMaterial"; } }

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
    class Group extends Object3D { constructor() { super(); this.type = "Group"; this.isGroup = true; } }
    class Scene extends Object3D { constructor() { super(); this.type = "Scene"; this.isScene = true; } }
    class Line extends Object3D {
        constructor(g, m) { super(); this.type = "Line"; this.isLine = true; this.geometry = g; this.material = m; }
        computeLineDistances() {}
    }
    class LineLoop extends Line { constructor(g, m) { super(g, m); this.type = "LineLoop"; } }
    class Mesh extends Object3D {
        constructor(g, m) { super(); this.type = "Mesh"; this.isMesh = true; this.geometry = g; this.material = m; }
    }
    class InstancedMesh extends Mesh {
        constructor(g, m, count) {
            super(g, m);
            this.type = "InstancedMesh";
            this.isInstancedMesh = true;
            this.count = count;
            this.instanceMatrix = { needsUpdate: false, matrices: new Array(count) };
            this.instanceColor = { needsUpdate: false, colors: new Array(count) };
        }
        setMatrixAt(idx, mat) { this.instanceMatrix.matrices[idx] = mat.clone(); }
        setColorAt(idx, col) { this.instanceColor.colors[idx] = col.clone(); }
    }
    class Points extends Object3D {
        constructor(g, m) { super(); this.type = "Points"; this.isPoints = true; this.geometry = g; this.material = m; }
    }
    class Sprite extends Object3D {
        constructor(m) { super(); this.type = "Sprite"; this.isSprite = true; this.material = m; }
    }
    class HemisphereLight extends Object3D {
        constructor(sky, ground, intensity = 1) {
            super();
            this.type = "HemisphereLight";
            this.isLight = true;
            this.color = new Color(sky);
            this.groundColor = new Color(ground);
            this.intensity = intensity;
        }
    }
    class DirectionalLight extends Object3D {
        constructor(color, intensity = 1) {
            super();
            this.type = "DirectionalLight";
            this.isLight = true;
            this.color = new Color(color);
            this.intensity = intensity;
        }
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
    class CanvasTexture { constructor(canvas) { this.image = canvas; this.needsUpdate = true; } dispose() {} }
    const ShapeUtils = {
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
    };
    return {
        Color, Vector2, Vector3, Quaternion, Matrix4,
        Float32BufferAttribute: BufferAttribute, BufferGeometry,
        Shape, ShapeGeometry, ExtrudeGeometry, RingGeometry, CylinderGeometry, SphereGeometry,
        LineBasicMaterial, LineDashedMaterial, MeshBasicMaterial, MeshStandardMaterial, PointsMaterial, SpriteMaterial,
        Group, Scene, Line, LineLoop, Mesh, InstancedMesh, Points, Sprite,
        HemisphereLight, DirectionalLight, OrthographicCamera, WebGLRenderer, CanvasTexture,
        FrontSide: 0, BackSide: 1, DoubleSide: 2,
        SRGBColorSpace: "srgb",
        ShapeUtils,
    };
}

class FakeClassList {
    constructor() { this.set = new Set(); }
    add(name) { this.set.add(name); }
    remove(name) { this.set.delete(name); }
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
        id: extras.id ?? "",
        className: extras.className ?? "",
        textContent: extras.textContent ?? "",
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
                const queue = [...this.children];
                while (queue.length) {
                    const cur = queue.shift();
                    if ((cur.className && cur.className.split(/\s+/).includes(cls)) || cur.classList?.contains(cls)) return cur;
                    if (cur.children) queue.push(...cur.children);
                }
                return makeElement("div", { className: cls });
            }
            return makeElement("div");
        },
        querySelectorAll(sel) {
            if (sel === ".mode-btn") return this._modeBtns || [];
            if (sel === ".preset-btn") return this._presetBtns || [];
            return [];
        },
        getContext() {
            return {
                clearRect() {}, setTransform() {}, beginPath() {}, moveTo() {}, lineTo() {},
                closePath() {}, stroke() {}, fillRect() {}, arc() {},
                fillText(txt) { canvasTextLog.push(String(txt)); },
            };
        },
        getBoundingClientRect() { return { x: 0, y: 0, left: 0, top: 0, width: this.clientWidth, height: this.clientHeight }; },
    };
    return el;
}

const elements = new Map();
const idTags = [
    ["app-title", "h1"], ["label-file-a", "span"], ["label-file-b", "span"],
    ["file-a", "input"], ["file-b", "input"], ["remove-b", "button"],
    ["reset-view", "button"], ["focus-zoom", "button"], ["label-theme", "span"],
    ["theme-mode", "select"], ["label-lang", "span"], ["lang-mode", "select"],
    ["status", "p"], ["sidebar", "aside"], ["style-title", "h2"], ["global-style", "div"],
    ["style-hint", "p"], ["chip-xray", "label"], ["label-xray", "span"], ["xray-toggle", "input"],
    ["chip-cues", "label"], ["label-cues", "span"], ["cues-toggle", "input"],
    ["chip-opaque", "label"], ["label-opaque", "span"], ["opaque-toggle", "input"],
    ["chip-fillet", "label"], ["label-fillet", "span"], ["fillet-toggle", "input"],
    ["chip-hubpillars", "label"], ["label-hubpillars", "span"], ["hub-pillars-toggle", "input"],
    ["chip-anonymize", "label"], ["label-anonymize", "span"], ["anonymize-toggle", "input"],
    ["chip-pierce", "label"], ["label-pierce", "span"], ["pierce-toggle", "input"],
    ["chip-zghost", "label"], ["label-zghost", "span"], ["zghost-toggle", "input"],
    ["camera-title", "h2"], ["label-elevation", "span"], ["elevation-presets", "div"],
    ["label-azimuth", "span"], ["azimuth-presets", "div"],
    ["label-framing", "span"], ["framing-mode", "select"],
    ["layers-title", "h2"], ["layers-hint", "p"], ["label-low", "span"], ["layer-low", "input"],
    ["label-high", "span"], ["layer-high", "input"], ["all-layers", "button"],
    ["label-spacing", "span"], ["spacing", "input"], ["spacing-value", "output"],
    ["label-expand", "span"], ["expand", "input"], ["expand-value", "output"],
    ["vertex-title", "h2"], ["clear-node", "button"], ["label-query", "span"],
    ["node-query", "input"], ["node-results", "select"], ["vertex-hint", "p"],
    ["node-details", "div"], ["panes", "div"], ["pane-a", "section"], ["pane-b", "section"],
    ["style-a", "select"], ["style-b", "select"],
];
for (const [id, tag] of idTags) {
    elements.set(id, makeElement(tag, { id }));
}
elements.get("spacing").value = "1";
elements.get("expand").value = "1.0";
elements.get("theme-mode").value = "light";
elements.get("theme-mode").options = [makeElement("option", { textContent: "ライト" }), makeElement("option", { textContent: "ダーク" })];
elements.get("lang-mode").value = "ja";
elements.get("lang-mode").options = [makeElement("option", { textContent: "日本語" }), makeElement("option", { textContent: "English" })];
elements.get("framing-mode").value = "full";
elements.get("framing-mode").options = [makeElement("option", { textContent: "全体 (Full)" }), makeElement("option", { textContent: "主コア (5–95%)" })];
elements.get("cues-toggle").checked = true;
elements.get("hub-pillars-toggle").checked = true;
for (const sId of ["style-a", "style-b"]) {
    const sel = elements.get(sId);
    sel.value = "fill";
    sel.options = [
        makeElement("option", { textContent: "塗り＋輪郭" }),
        makeElement("option", { textContent: "輪郭強調" }),
        makeElement("option", { textContent: "1-hop Focus+Context" }),
    ];
}
elements.get("global-style")._modeBtns = ["fill", "outline", "focus"].map((m) => {
    const b = makeElement("button");
    b.dataset.style = m;
    b.setAttribute("aria-pressed", String(m === "fill"));
    return b;
});
elements.get("elevation-presets")._presetBtns = [35, 60, 75, 90].map((d) => {
    const b = makeElement("button", { textContent: d === 90 ? "Top 90°" : `${d}°` });
    b.dataset.el = String(d);
    b.setAttribute("aria-pressed", String(d === 35));
    return b;
});
elements.get("azimuth-presets")._presetBtns = [45, 135, 225, 315].map((d) => {
    const b = makeElement("button", { textContent: `${d}°` });
    b.dataset.az = String(d);
    b.setAttribute("aria-pressed", String(d === 45));
    return b;
});
for (const slot of ["a", "b"]) {
    const pane = elements.get("pane-" + slot);
    const children = [
        makeElement("span", { className: "pane-name" }),
        makeElement("span", { className: "dataset" }),
        makeElement("p", { className: "counts" }),
        makeElement("span", { className: "pane-style-label" }),
        makeElement("div", { className: "stage", clientWidth: 1120, clientHeight: 620 }),
        makeElement("figcaption", { className: "overview-caption" }),
        makeElement("canvas", { className: "overview", clientWidth: 220, clientHeight: 100 }),
        makeElement("h3", { className: "legend-degree-title" }),
        makeElement("span", { className: "legend-degree-scale" }),
        makeElement("span", { className: "legend-focus" }),
        makeElement("span", { className: "legend-ctx" }),
        makeElement("span", { className: "legend-socket" }),
        makeElement("span", { className: "legend-pierce" }),
    ];
    pane.children.push(...children);
    pane.hidden = slot === "b";
}

function collectAllUiStrings() {
    const out = [];
    const seen = new Set();
    const visit = (el) => {
        if (!el || seen.has(el)) return;
        seen.add(el);
        if (el.textContent) out.push(el.textContent);
        if (el.attributes) {
            for (const [k, v] of Object.entries(el.attributes)) {
                if (["aria-label", "title", "placeholder"].includes(k) && v) out.push(v);
            }
        }
        if (el.options) {
            for (const o of el.options) {
                if (o.text) out.push(o.text);
                if (o.textContent) out.push(o.textContent);
            }
        }
        if (el._modeBtns) el._modeBtns.forEach(visit);
        if (el._presetBtns) el._presetBtns.forEach(visit);
        if (el.children) el.children.forEach(visit);
    };
    if (globalThis.document.title) out.push(globalThis.document.title);
    for (const el of elements.values()) visit(el);
    return out;
}

function assertAllRenderablesHaveValidRole(view, contextLabel) {
    const invalid = [];
    const counts = {};
    for (const grp of [view.objects, view.highlight, view.cues]) {
        grp.traverse((obj) => {
            if (obj.isGroup || obj.isScene || obj.isLight) return;
            const role = obj.userData?.role;
            if (!ALLOWED_ROLES.has(role)) {
                invalid.push({ type: obj.type, role });
            } else {
                counts[role] = (counts[role] || 0) + 1;
            }
        });
    }
    assert.deepEqual(invalid, [], `Invalid/missing userData.role in ${contextLabel}: ${JSON.stringify(invalid)}`);
    return counts;
}

const fetchedUrls = [];
const mockPayloads = new Map([
    ["/audit_fixture.json", fixture],
    ["/alternate.json", { nodes: [{ id: 20, x: 0, y: 0 }], hyperedges: [{ id: 30, nodes: [20], layer: 0 }] }],
]);

globalThis.window = {
    location: { href: "http://127.0.0.1:8080/viewer_visnotes.html?a=audit_fixture.json", search: "?a=audit_fixture.json", origin: "http://127.0.0.1:8080" },
    devicePixelRatio: 1,
};
globalThis.document = {
    title: "",
    body: makeElement("body"),
    documentElement: makeElement("html"),
    getElementById: (id) => elements.get(id) ?? null,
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
    const u = url instanceof URL ? url : new URL(String(url), window.location.href);
    fetchedUrls.push(u.href);
    if (mockPayloads.has(u.pathname)) {
        return { ok: true, json: async () => mockPayloads.get(u.pathname) };
    }
    return { ok: false, status: 404 };
};

const THREE = makeThreeMock();
class OrbitControls {
    constructor(cam, dom) { this.camera = cam; this.target = new THREE.Vector3(); }
    addEventListener() {}
    update() { this.camera.target = this.target; }
}

const transformed = jsText
    .replace('const [THREE, { OrbitControls }] = await Promise.all([\n        import("three"), import("three/addons/controls/OrbitControls.js"),\n    ]);', 'const { THREE, OrbitControls } = globalThis.__testDeps;')
    .replace(auditSeam, `    globalThis.__audit = { views, state, resetView, loadURL, applyLanguage };\n${auditSeam}`)
    .replace(/launch\(\)\.catch\([\s\S]*?\n\}\);/, "");

globalThis.__testDeps = { THREE, OrbitControls };
const modUrl = "data:text/javascript;base64," + Buffer.from(transformed + "\nawait launch();\n", "utf8").toString("base64");
await import(modUrl);
await new Promise((r) => setTimeout(r, 25));

const { views, state, resetView, loadURL } = globalThis.__audit;
const view = views[0];
const viewB = views[1];
const bootCamPos = view.camera.position.toArray();
const bootTarget = view.controls.target.toArray();
const bootZoom = view.camera.zoom;

assert.equal(view.entries.length, 8, "Should load all 8 fixture edges");
assert.equal(elements.get("theme-mode").value, "light", "Default theme must be light");
assert.equal(view.renderer.getClearColor(new THREE.Color()).getHexString(), "f8fafc", "Clear color must be light #f8fafc");
assert.equal(view.renderer.getClearAlpha(), 1, "Clear alpha must be 1");

// WP3 Lighting check
assert.ok(view.scene.children.some((c) => c.type === "HemisphereLight"), "Scene must include HemisphereLight");
assert.ok(view.scene.children.filter((c) => c.type === "DirectionalLight").length >= 2, "Scene must include main + fill DirectionalLights");
assert.equal(view.scene.children[0], view.objects, "scene.children[0] must remain objects group");
assert.equal(view.scene.children[1], view.highlight, "scene.children[1] must remain highlight group");

// Role check in idle state + idle top-hub pillars toggle
const idleRoles = assertAllRenderablesHaveValidRole(view, "idle fixture");
assert.ok(idleRoles.layer_plate > 0, "Idle overview must render architectural plinth & layer frames");
assert.ok(idleRoles.pillar_sub > 0, "Idle overview must render top hub pillars by default");
elements.get("hub-pillars-toggle").checked = false;
elements.get("hub-pillars-toggle").dispatchEvent(new Event("change"));
assert.equal(view.highlight.children.filter((o) => o.userData.role === "pillar_sub").length, 0, "Disabling hub-pillars hides idle hub pillars");
elements.get("hub-pillars-toggle").checked = true;
elements.get("hub-pillars-toggle").dispatchEvent(new Event("change"));

// Item 8 (role-based): Unary & binary edges have 1 face_outline glyph each with depthWrite=false when idle
const degs = view.entries.filter((e) => e.edge.members.length < 3).map((e) => [
    e.edge.members.length,
    e.objects.length,
    e.objects[0].userData.role,
    e.objects[0].material.depthWrite,
]);
assert.ok(degs.every(([, n, role, dw]) => n === 1 && role === "face_outline" && dw === false), "Unary/binary glyphs must have 1 face_outline mesh & depthWrite=false");

// Item 1 & Item 11 (role-based): Select vertex 1 -> 2 pillar_main, 2 pillar_halo, 2 primary sockets, InstancedMesh node_sphere
const selectVertex = (id) => {
    const sel = elements.get("node-results");
    const opt = sel.options.find((o) => JSON.parse(o.value)[0] === id);
    assert.ok(opt, `Vertex ${id} not found in #node-results`);
    sel.value = opt.value;
    sel.dispatchEvent(new Event("change"));
};
selectVertex(1);
view.render();
const selRoles = assertAllRenderablesHaveValidRole(view, "selected vertex 1");
const mainPillars = view.highlight.children.filter((o) => o.userData.role === "pillar_main");
const haloPillars = view.highlight.children.filter((o) => o.userData.role === "pillar_halo");
const primarySockets = view.highlight.children.filter((o) => o.userData.role === "socket" && o.userData.isPrimarySocket);
const sphereMeshes = view.highlight.children.filter((o) => o.userData.role === "node_sphere");

assert.equal(mainPillars.length, 2, "Pillar [0,2] must split at layer 1 into 2 pillar_main segments");
assert.ok(mainPillars.every((p) => p.geometry.type === "CylinderGeometry"), "pillar_main must use CylinderGeometry");
assert.equal(haloPillars.length, 2, "Pillar [0,2] must have 2 BackSide pillar_halo segments");
assert.ok(haloPillars.every((h) => h.material.side === THREE.BackSide), "pillar_halo must use BackSide");
assert.equal(primarySockets.length, 2, "Vertex 1 occupies layers 0 and 2 -> 2 primary contact sockets");
assert.equal(sphereMeshes.length, 1, "Focus selection must create InstancedMesh node_sphere");
assert.equal(sphereMeshes[0].type, "InstancedMesh", "node_sphere in highlight must be InstancedMesh");
assert.equal(sphereMeshes[0].geometry.type, "SphereGeometry", "InstancedMesh must use SphereGeometry");
assert.ok(selRoles.layer_bracket > 0, "Focus selection must build side layer_bracket");
assert.ok(selRoles.footprint > 0, "Focus selection must build z=0 footprint & drop guide");

const blocker = view.entries.find((e) => e.edge.label === "Nonmember blocker");
const blockerFill = blocker.objects.find((o) => o.userData.role === "face_fill");
const blockerOutline = blocker.objects.find((o) => o.userData.role === "face_outline");
assert.ok(blockerFill && blockerOutline, "Polygon edge must have face_fill and face_outline");
assert.ok(mainPillars[0].renderOrder < blockerFill.renderOrder, "Lower segment [0,1] must render behind layer-1 blocker");
assert.ok(mainPillars[1].renderOrder > blockerFill.renderOrder, "Upper segment [1,2] must render in front of layer-1 blocker");

// Reversed camera elevation (-35 deg)
view.camera.position.set(1, 1, -1);
view.render();
assert.ok(mainPillars[1].renderOrder < blockerFill.renderOrder, "Looking from below puts [1,2] behind blocker");
assert.ok(mainPillars[0].renderOrder > blockerFill.renderOrder, "Looking from below puts [0,1] in front of blocker");

// X-ray toggle lifts pillar_main & pillar_halo to foreground with depthTest=false
elements.get("xray-toggle").checked = true;
elements.get("xray-toggle").dispatchEvent(new Event("change"));
view.render();
const xrayMainPillars = view.highlight.children.filter((o) => o.userData.role === "pillar_main");
assert.equal(xrayMainPillars.length, 2, "X-ray mode must retain 2 pillar_main segments");
assert.ok(xrayMainPillars.every((s) => s.renderOrder > blockerFill.renderOrder && s.material.depthTest === false), "X-ray lifts all pillar_main to front");
elements.get("xray-toggle").checked = false;
elements.get("xray-toggle").dispatchEvent(new Event("change"));
resetView();

// Opaque slab & fillet toggles on polygon focus edge (select vertex 2 which owns polygon edges 10 & 11)
selectVertex(2);
const focusPolyEntry = view.entries.find((e) => e.edge.id === 10);
const transSlab = focusPolyEntry.objects.find((o) => o.userData.role === "face_fill");
assert.equal(transSlab.geometry.type, "ExtrudeGeometry", "Focus polygon fill must use ExtrudeGeometry");
assert.equal(transSlab.material.type, "MeshStandardMaterial", "Focus polygon fill must use MeshStandardMaterial");
assert.equal(transSlab.material.depthWrite, false, "Translucent focus slab has depthWrite=false");

elements.get("opaque-toggle").checked = true;
elements.get("opaque-toggle").dispatchEvent(new Event("change"));
const opaqueSlab = view.entries.find((e) => e.edge.id === 10).objects.find((o) => o.userData.role === "face_fill");
assert.equal(opaqueSlab.material.depthWrite, true, "Opaque slab must enable depthWrite=true");
assert.equal(opaqueSlab.material.opacity, 1.0, "Opaque slab must have opacity=1.0");
elements.get("opaque-toggle").checked = false;
elements.get("opaque-toggle").dispatchEvent(new Event("change"));

const rawRingLen = view.entries.find((e) => e.edge.id === 10).ring.length;
elements.get("fillet-toggle").checked = true;
elements.get("fillet-toggle").dispatchEvent(new Event("change"));
const filletedRingLen = view.entries.find((e) => e.edge.id === 10).ring.length;
assert.ok(filletedRingLen > rawRingLen, `Fillet toggle must add rounded corner points (${filletedRingLen} > ${rawRingLen})`);
elements.get("fillet-toggle").checked = false;
elements.get("fillet-toggle").dispatchEvent(new Event("change"));
assert.equal(view.entries.find((e) => e.edge.id === 10).ring.length, rawRingLen, "Disabling fillet restores exact polygon");

// Accordion Focus Z-Expand check (1.0x -> 2.0x)
selectVertex(1);
const zTop1x = view.heightToZ(2);
elements.get("expand").value = "2.0";
elements.get("expand").dispatchEvent(new Event("input"));
const zTop2x = view.heightToZ(2);
assert.ok(Math.abs(zTop2x - zTop1x * 2) < 1e-8, `Focus Z-Expand 2.0x must double focus band Z (${zTop2x} vs ${zTop1x * 2})`);
elements.get("expand").value = "1.0";
elements.get("expand").dispatchEvent(new Event("input"));

// Item 9 (role-based): Outline dimming & 1-hop Focus+Context
elements.get("clear-node").dispatchEvent(new Event("click"));
elements.get("style-a").value = "outline";
elements.get("style-a").dispatchEvent(new Event("change"));
const clearedOutlineAlpha = view.entries.find((e) => e.edge.label === "Nonmember blocker").objects.find((o) => o.userData.role === "face_outline").material.opacity;
const clearedPointAlpha = view.levelPoints[0].mesh.material.opacity;

selectVertex(1);
const selectedOutlineAlpha = view.entries.find((e) => e.edge.label === "Nonmember blocker").objects.find((o) => o.userData.role === "face_outline").material.opacity;
const selectedPointAlpha = view.levelPoints[0].mesh.material.opacity;
assert.ok(selectedOutlineAlpha < clearedOutlineAlpha, `Outline mode must dim nonselected edges (${selectedOutlineAlpha} < ${clearedOutlineAlpha})`);
assert.ok(selectedPointAlpha < clearedPointAlpha, `Outline mode must dim points (${selectedPointAlpha} < ${clearedPointAlpha})`);

elements.get("style-a").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
const pickMeEdge = view.entries.find((e) => e.edge.label === "Pick me");
assert.equal(pickMeEdge.objects[0].visible, false, "1-hop Focus+Context must hide distant edge");

// Item 10 (role-based): Single-layer duplicate vertex 13 -> 0 pillar_main, 1 primary socket
selectVertex(13);
assert.equal(view.highlight.children.filter((o) => o.userData.role === "pillar_main").length, 0, "Single-layer vertex must produce 0 pillar_main");
assert.equal(view.highlight.children.filter((o) => o.userData.role === "socket" && o.userData.isPrimarySocket).length, 1, "Single-layer vertex must have 1 primary socket");

// Item 13: Re-rendering frames never calls triangulateShape
const triBefore = triangulateCount;
for (const z of [1, -1, 0.5]) {
    view.camera.position.set(1, 1, z);
    view.render();
}
assert.equal(triangulateCount, triBefore, "Rendering frames must never re-triangulate polygons");

// Item 4, 5, 15: Pivot, reset, orthographic equal widths
elements.get("clear-node").dispatchEvent(new Event("click"));
elements.get("style-a").value = "fill";
elements.get("style-a").dispatchEvent(new Event("change"));
elements.get("reset-view").dispatchEvent(new Event("click"));
const expectedZ = view.heightToZ(view.data.maxHeight) / 2;
assert.equal(bootTarget[2], expectedZ, "Target Z must be maxHeight*step/2");
const ndcTarget = view.controls.target.clone().project(view.camera).toArray();
assert.ok(Math.abs(ndcTarget[0]) < 1e-8 && Math.abs(ndcTarget[1]) < 1e-8, "Target must project to NDC (0,0)");
const p0a = new THREE.Vector3(...view.xy({ x: 1.5, y: 1.1 }), 0).project(view.camera);
const p0b = new THREE.Vector3(...view.xy({ x: -1.5, y: -1.1 }), 0).project(view.camera);
const p2a = new THREE.Vector3(...view.xy({ x: 1.5, y: 1.1 }), view.heightToZ(2)).project(view.camera);
const p2b = new THREE.Vector3(...view.xy({ x: -1.5, y: -1.1 }), view.heightToZ(2)).project(view.camera);
assert.ok(Math.abs(Math.abs(p0a.x - p0b.x) - Math.abs(p2a.x - p2b.x)) < 1e-8, "Orthographic projection preserves widths across depth");

view.camera.position.set(2, -1, 3);
view.camera.zoom = 2.5;
elements.get("reset-view").dispatchEvent(new Event("click"));
assert.ok(view.camera.position.toArray().every((v, i) => Math.abs(v - bootCamPos[i]) < 1e-8), "Reset restores camera position");
assert.ok(view.controls.target.toArray().every((v, i) => Math.abs(v - bootTarget[i]) < 1e-8), "Reset restores target");
assert.equal(view.camera.zoom, bootZoom, "Reset restores zoom=1");

// Theme & cues toggle
elements.get("theme-mode").value = "dark";
elements.get("theme-mode").dispatchEvent(new Event("change"));
assert.equal(view.renderer.getClearColor(new THREE.Color()).getHexString(THREE.SRGBColorSpace), "0b1120", "Dark theme changes clearColor");
elements.get("theme-mode").value = "light";
elements.get("theme-mode").dispatchEvent(new Event("change"));
assert.equal(view.renderer.getClearColor(new THREE.Color()).getHexString(THREE.SRGBColorSpace), "f8fafc", "Light theme restores clearColor");
elements.get("cues-toggle").checked = false;
elements.get("cues-toggle").dispatchEvent(new Event("change"));
assert.equal(view.cues.visible, false);
elements.get("cues-toggle").checked = true;
elements.get("cues-toggle").dispatchEvent(new Event("change"));
assert.equal(view.cues.visible, true);

// Fractional slice [0.5, 1.5] occlusion regression
selectVertex(1);
elements.get("layer-low").value = "0.5";
elements.get("layer-low").dispatchEvent(new Event("change"));
elements.get("layer-high").value = "1.5";
elements.get("layer-high").dispatchEvent(new Event("change"));
view.render();
const fracPillars = view.highlight.children.filter((o) => o.userData.role === "pillar_main");
const fracBlockerFill = view.entries.find((e) => e.edge.label === "Nonmember blocker").objects.find((o) => o.userData.role === "face_fill");
assert.equal(fracPillars.length, 2, "Fractional slice [0.5, 1.5] splits across layer 1");
assert.ok(fracPillars[0].renderOrder < fracBlockerFill.renderOrder);
assert.ok(fracPillars[1].renderOrder > fracBlockerFill.renderOrder);
elements.get("all-layers").dispatchEvent(new Event("click"));
resetView();

// =========================================================================
// NEW REGRESSION AUDIT (1): A/B identical edge-ID 100% color consistency (layer-permutation invariant)
// =========================================================================
const dblpFF = JSON.parse(await readFile(join(root, "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg_c2_repaired/greedy-input/deterministic/layout.json"), "utf8"));
const dblpProp = JSON.parse(await readFile(join(root, "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg_c2_repaired/proj35_4dir_w10/seed-0/layout.json"), "utf8"));
mockPayloads.set("/dblp_ff.json", dblpFF);
mockPayloads.set("/dblp_prop.json", dblpProp);
await Promise.all([loadURL(view, "/dblp_ff.json"), loadURL(viewB, "/dblp_prop.json")]);
selectVertex(68);
elements.get("style-a").value = "focus";
elements.get("style-b").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
elements.get("focus-zoom").dispatchEvent(new Event("click"));
view.render();
viewB.render();
assertAllRenderablesHaveValidRole(view, "DBLP V68 Pane A");
assertAllRenderablesHaveValidRole(viewB, "DBLP V68 Pane B");

const colorMapOf = (v) => {
    const m = new Map();
    for (const [edge, col] of v.focusColors.entries()) {
        const entry = v.entries.find((e) => e.edge === edge);
        const objColors = entry.objects.map((o) => [o.userData.role, o.material.color.getHexString(THREE.SRGBColorSpace)]);
        m.set(edge.id, { paletteHex: col.getHexString(THREE.SRGBColorSpace), layer: edge.level, objColors });
    }
    return m;
};
const colorsA = colorMapOf(view);
const colorsB = colorMapOf(viewB);
assert.equal(colorsA.size, 7, "DBLP V68 must have 7 focus edges in Pane A");
assert.equal(colorsB.size, 7, "DBLP V68 must have 7 focus edges in Pane B");
let layerDiffCount = 0;
for (const [edgeId, infoA] of colorsA) {
    const infoB = colorsB.get(edgeId);
    assert.ok(infoB, `Edge ${edgeId} missing in Pane B`);
    if (infoA.layer !== infoB.layer) layerDiffCount++;
    assert.equal(infoA.paletteHex, infoB.paletteHex, `Edge ${edgeId} palette color mismatch across A/B`);
    assert.deepEqual(infoA.objColors, infoB.objColors, `Edge ${edgeId} rendered mesh color mismatch across A/B`);
}
assert.ok(layerDiffCount > 0, "A/B comparison must genuinely change edge layer numbers to prove invariance");
elements.get("remove-b").dispatchEvent(new Event("click"));

// =========================================================================
// NEW REGRESSION AUDIT (2): Adaptive Z-scale non-overlapping sockets & adaptive frame thinning
// =========================================================================
function verifySocketsNonOverlapping(v, label) {
    const socks = v.highlight.children
        .filter((o) => o.userData.role === "socket" && o.userData.isPrimarySocket)
        .sort((a, b) => a.position.z - b.position.z);
    assert.ok(socks.length >= 2, `${label}: expected >=2 primary sockets`);
    const outerRadius = 0.0084 * socks[0].scale.x;
    const sin35 = Math.sin(35 * Math.PI / 180);
    const cos35 = Math.cos(35 * Math.PI / 180);
    let minDz = Infinity;
    for (let i = 1; i < socks.length; i++) {
        const dz = socks[i].position.z - socks[i - 1].position.z;
        minDz = Math.min(minDz, dz);
        assert.ok(dz >= 0.0159, `${label}: min Z gap too small (${dz})`);
        assert.ok(2 * outerRadius < dz, `${label}: socket 3D diameter (${2 * outerRadius}) >= Z gap (${dz})`);
        assert.ok(2 * outerRadius * sin35 < dz * cos35, `${label}: projected 35deg socket overlap`);
    }
    return { count: socks.length, outerRadius, minDz };
}

const masutaProp = JSON.parse(await readFile(join(root, "results/experiments/visnotes_final_bench_01/cases/cleaned_masuta_separated_c2_repaired/proj35_4dir_w10/seed-0/layout.json"), "utf8"));
mockPayloads.set("/masuta.json", masutaProp);
await loadURL(view, "/masuta.json");
assert.equal(view.layerFrames.length, 0, "High-K (>25) idle overview must abolish full-width layer frames");
selectVertex(90);
view.render();
const masutaSocketStats = verifySocketsNonOverlapping(view, "masuta K=40+ V90");

// Synthetic extreme K=80 layout
const synthK80 = {
    nodes: [
        { id: 1, x: 0, y: 0, label: "Hub" },
        { id: 2, x: 1, y: 0 },
        { id: 3, x: 0, y: 1 },
    ],
    hyperedges: Array.from({ length: 80 }, (_, i) => ({ id: i + 1, nodes: [1, 2, 3], layer: i })),
};
mockPayloads.set("/k80.json", synthK80);
await loadURL(view, "/k80.json");
assert.equal(view.layerFrames.length, 0, "K=80 idle overview must have 0 full-width layer frames");
selectVertex(1);
view.render();
const k80SocketStats = verifySocketsNonOverlapping(view, "synthetic K=80");

// Synthetic mid-K=20 layout (12 < K <= 25 thinning check in idle overview state)
elements.get("clear-node").dispatchEvent(new Event("click"));
const synthK20 = {
    nodes: synthK80.nodes,
    hyperedges: synthK80.hyperedges.slice(0, 20),
};
mockPayloads.set("/k20.json", synthK20);
await loadURL(view, "/k20.json");
assert.ok(view.layerFrames.length > 0 && view.layerFrames.length < 20, `Mid-K=20 must thin layer frames (got ${view.layerFrames.length})`);

// =========================================================================
// NEW REGRESSION AUDIT (3): Behavioral 1-hop pad=0.02 boundary test
// =========================================================================
// Span = 10 -> 1.0 world unit = 0.1 normalized unit, so 0.02 normalized = 0.2 world units
const padFixture = {
    nodes: [
        { id: 1, x: 0, y: 0, label: "FocusHub" },
        { id: 2, x: 1, y: 0 },
        { id: 3, x: 0, y: 1 },
        // Far anchors to fix span = 10 exactly (x in [-5, 5], y in [-5, 5])
        { id: 100, x: -5, y: -5 },
        { id: 101, x: 5, y: 5 },
        // Edge inside pad=0.02 (distance from focus maxX=1 is 0.19 -> 0.019 normalized)
        { id: 10, x: 1.19, y: 0.2 },
        { id: 11, x: 1.40, y: 0.2 },
        { id: 12, x: 1.19, y: 0.6 },
        // Edge outside pad=0.02 (distance from focus maxX=1 is 0.21 -> 0.021 normalized)
        { id: 20, x: 1.21, y: 0.2 },
        { id: 21, x: 1.45, y: 0.2 },
        { id: 22, x: 1.21, y: 0.6 },
    ],
    hyperedges: [
        { id: 1, label: "DirectEdge", nodes: [1, 2, 3], layer: 0 },
        { id: 2, label: "InsidePad019", nodes: [10, 11, 12], layer: 1 },
        { id: 3, label: "OutsidePad021", nodes: [20, 21, 22], layer: 2 },
    ],
};
mockPayloads.set("/pad_fixture.json", padFixture);
await loadURL(view, "/pad_fixture.json");
selectVertex(1);
elements.get("style-a").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
const insideEntry = view.entries.find((e) => e.edge.label === "InsidePad019");
const outsideEntry = view.entries.find((e) => e.edge.label === "OutsidePad021");
assert.equal(insideEntry.objects[0].visible, true, "Edge at 0.019 normalized distance must be visible under pad=0.02");
assert.equal(outsideEntry.objects[0].visible, false, "Edge at 0.021 normalized distance must be hidden under pad=0.02");

// =========================================================================
// NEW REGRESSION AUDIT (4): ?lang=en zero untranslated Japanese characters
// =========================================================================
await loadURL(view, "/audit_fixture.json");
canvasTextLog.length = 0;
elements.get("lang-mode").value = "en";
elements.get("lang-mode").dispatchEvent(new Event("change"));
selectVertex(1);
view.render();
await loadURL(view, "/missing_en_check.json"); // also verify 404 error message is English
const enStrings = [...collectAllUiStrings(), ...canvasTextLog];
const jpLeaks = enStrings.filter((s) => JAPANESE_RE.test(s));
assert.deepEqual(jpLeaks, [], `Untranslated Japanese strings found under lang=en: ${JSON.stringify(jpLeaks)}`);
assert.equal(globalThis.document.documentElement.getAttribute("lang"), "en");

// =========================================================================
// NEW REGRESSION AUDIT (5): ?anonymize=1 zero original vocabulary leakage
// =========================================================================
const secretTokens = ["SecretPatientAlpha", "悪性黒色腫サンプル", "ClinicalEdgeSecret", "private_clinical_hospital"];
const secretFixture = {
    nodes: [
        { id: 1, x: 0, y: 0, label: "SecretPatientAlpha" },
        { id: 2, x: 1, y: 0, label: "悪性黒色腫サンプル" },
        { id: 3, x: 0, y: 1, label: "OtherSensitiveTerm" },
    ],
    hyperedges: [
        { id: 10, label: "ClinicalEdgeSecret", nodes: [1, 2, 3], layer: 0 },
        { id: 11, label: "悪性黒色腫サンプル_辺", nodes: [1, 2], layer: 1 },
    ],
};
mockPayloads.set("/private_clinical_hospital.json", secretFixture);
canvasTextLog.length = 0;
elements.get("anonymize-toggle").checked = true;
elements.get("anonymize-toggle").dispatchEvent(new Event("change"));
await loadURL(view, "/private_clinical_hospital.json");
selectVertex(1);
view.render();
const anonStrings = [...collectAllUiStrings(), ...canvasTextLog];
for (const tok of secretTokens) {
    const found = anonStrings.filter((s) => s.includes(tok));
    assert.deepEqual(found, [], `Original vocabulary leaked under anonymize=1 (${tok}): ${JSON.stringify(found)}`);
}
assert.ok(anonStrings.some((s) => s.includes("V_1")), "Anonymized vertex label V_1 must appear");
assert.ok(anonStrings.some((s) => s.includes("E_10")), "Anonymized edge label E_10 must appear");
elements.get("anonymize-toggle").checked = false;
elements.get("anonymize-toggle").dispatchEvent(new Event("change"));

// =========================================================================
// NEW REGRESSION AUDIT (7): ?framing=core (5-95% core zoom & adaptive Z)
// =========================================================================
await loadURL(view, "/masuta.json");
elements.get("framing-mode").value = "full";
elements.get("framing-mode").dispatchEvent(new Event("change"));
const fullFramingStep = state().step;
const fullFramingZoom = view.camera.zoom;
const fullFramingTarget = view.controls.target.toArray();
assert.equal(fullFramingZoom, 1, "framing=full must keep initial zoom=1");
assert.ok(Math.abs(fullFramingTarget[0]) < 1e-8 && Math.abs(fullFramingTarget[1]) < 1e-8, "framing=full target must stay XY-centered");

elements.get("framing-mode").value = "core";
elements.get("framing-mode").dispatchEvent(new Event("change"));
view.render();
const coreFramingStep = state().step;
const coreFramingZoom = view.camera.zoom;
const coreFramingTarget = view.controls.target.toArray();
assertAllRenderablesHaveValidRole(view, "masuta framing=core");
assert.ok(coreFramingZoom > 1.2, `framing=core must zoom into dense core (got zoom=${coreFramingZoom})`);
assert.ok(coreFramingStep < fullFramingStep, `framing=core must scale adaptive Z step (${coreFramingStep} < ${fullFramingStep})`);
assert.ok(Math.hypot(coreFramingTarget[0], coreFramingTarget[1]) > 0.05, "framing=core must center camera target on core");

elements.get("framing-mode").value = "full";
elements.get("framing-mode").dispatchEvent(new Event("change"));
assert.equal(view.camera.zoom, 1, "Switching back to framing=full restores zoom=1");

// =========================================================================
// NEW REGRESSION AUDIT (8): ?pierce=1 / #pierce-toggle warning rings (role="pierce-ring")
// =========================================================================
await loadURL(view, "/audit_fixture.json");
selectVertex(1);
view.render();
assert.equal(
    view.highlight.children.filter((o) => o.userData.role === "pierce-ring").length,
    0,
    "pierce-ring must not render when pierce-toggle is OFF",
);
elements.get("pierce-toggle").checked = true;
elements.get("pierce-toggle").dispatchEvent(new Event("change"));
view.render();
const fixturePiercePrimary = view.highlight.children.filter(
    (o) => o.userData.role === "pierce-ring" && o.userData.isPiercePrimary,
);
const fixturePierceHalo = view.highlight.children.filter(
    (o) => o.userData.role === "pierce-ring" && o.userData.isPierceHalo,
);
assert.equal(fixturePiercePrimary.length, 1, "Vertex 1 pillar pierces Nonmember blocker (id=12) at layer 1");
assert.equal(fixturePiercePrimary[0].userData.edgeId, 12, "Pierce ring must target edge id=12");
assert.equal(fixturePiercePrimary[0].userData.height, 1, "Pierce ring must sit at height=1");
assert.equal(fixturePierceHalo.length, 1, "Pierce ring must include dashed outer halo");
assertAllRenderablesHaveValidRole(view, "audit_fixture pierce=1");

// Compare DBLP V68 First-fit (piercing > 0) vs 4-Dir (piercing == 0)
await Promise.all([loadURL(view, "/dblp_ff.json"), loadURL(viewB, "/dblp_prop.json")]);
selectVertex(68);
elements.get("style-a").value = "focus";
elements.get("style-b").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
view.render();
viewB.render();
const dblpPierceFF = view.highlight.children.filter((o) => o.userData.role === "pierce-ring" && o.userData.isPiercePrimary).length;
const dblpPierceProp = viewB.highlight.children.filter((o) => o.userData.role === "pierce-ring" && o.userData.isPiercePrimary).length;
assert.ok(dblpPierceFF >= 1, `DBLP V68 First-fit must show >=1 pierce-ring (got ${dblpPierceFF})`);
assert.equal(dblpPierceProp, 0, `DBLP V68 4-Dir must show 0 pierce-rings (got ${dblpPierceProp})`);
assertAllRenderablesHaveValidRole(view, "DBLP V68 FF pierce=1");
assertAllRenderablesHaveValidRole(viewB, "DBLP V68 4-Dir pierce=1");

elements.get("pierce-toggle").checked = false;
elements.get("pierce-toggle").dispatchEvent(new Event("change"));
assert.equal(view.highlight.children.filter((o) => o.userData.role === "pierce-ring").length, 0, "Turning off pierce-toggle clears all pierce-rings");
elements.get("remove-b").dispatchEvent(new Event("click"));

// =========================================================================
// NEW REGRESSION AUDIT (9): ?zghost=1 / #zghost-toggle Z-slice ghost mode
// =========================================================================
await loadURL(view, "/audit_fixture.json");
elements.get("clear-node").dispatchEvent(new Event("click"));
elements.get("style-a").value = "fill";
elements.get("style-a").dispatchEvent(new Event("change"));
elements.get("layer-low").value = "1";
elements.get("layer-low").dispatchEvent(new Event("change"));
elements.get("layer-high").value = "1";
elements.get("layer-high").dispatchEvent(new Event("change"));
const backPlaneEntry = view.entries.find((e) => e.edge.id === 10);
const blockerEntryZ = view.entries.find((e) => e.edge.id === 12);
assert.equal(backPlaneEntry.objects[0].visible, false, "Out-of-slice layer 0 hidden when zghost=false");
assert.equal(blockerEntryZ.objects[0].visible, true, "In-slice layer 1 visible when zghost=false");

elements.get("zghost-toggle").checked = true;
elements.get("zghost-toggle").dispatchEvent(new Event("change"));
view.render();
const ghostFill = backPlaneEntry.objects.find((o) => o.userData.role === "face_fill");
const ghostOutline = backPlaneEntry.objects.find((o) => o.userData.role === "face_outline");
const activeFill = blockerEntryZ.objects.find((o) => o.userData.role === "face_fill");
assert.equal(ghostFill.visible, true, "Out-of-slice layer 0 stays visible as ghost when zghost=true");
assert.equal(ghostFill.userData.isGhost, true, "Out-of-slice fill tagged isGhost=true");
assert.ok(ghostFill.material.opacity <= 0.035 && ghostFill.material.opacity > 0, `Ghost fill opacity must be ~0.03 (got ${ghostFill.material.opacity})`);
assert.ok(ghostOutline.material.opacity <= 0.065 && ghostOutline.material.opacity > 0, `Ghost outline opacity must be ultra-faint (got ${ghostOutline.material.opacity})`);
assert.equal(activeFill.userData.isGhost, false, "In-slice fill tagged isGhost=false");
assert.ok(activeFill.material.opacity >= 0.35, `In-slice fill must be emphasized under zghost=true (got ${activeFill.material.opacity})`);
assertAllRenderablesHaveValidRole(view, "audit_fixture zghost=1");

// Full-range + 1-hop auto focus-band ghosting check on DBLP Proposed V68 (L6-L7 out of L0-L9)
await loadURL(view, "/dblp_prop.json");
selectVertex(68);
elements.get("style-a").value = "focus";
elements.get("style-a").dispatchEvent(new Event("change"));
view.render();
const dblpGhostCount = view.entries.filter((e) => e.objects.some((o) => o.visible && o.userData.isGhost)).length;
const dblpFocusSolidCount = view.entries.filter((e) => e.objects.some((o) => o.visible && o.userData.isFocus && !o.userData.isGhost)).length;
assert.ok(dblpGhostCount > 0, `DBLP V68 zghost=1 must ghost out-of-band layers (got ${dblpGhostCount})`);
assert.equal(dblpFocusSolidCount, 7, `DBLP V68 zghost=1 must emphasize all 7 focus edges (got ${dblpFocusSolidCount})`);
assertAllRenderablesHaveValidRole(view, "DBLP V68 zghost=1");

elements.get("zghost-toggle").checked = false;
elements.get("zghost-toggle").dispatchEvent(new Event("change"));
elements.get("all-layers").dispatchEvent(new Event("click"));
elements.get("clear-node").dispatchEvent(new Event("click"));
elements.get("style-a").value = "fill";
elements.get("style-a").dispatchEvent(new Event("change"));

// =========================================================================
// NEW REGRESSION AUDIT (6): Zero external network access + Item 7 & 14 recovery
// =========================================================================
await loadURL(view, "https://cdn.example.com/evil.json");
assert.ok(elements.get("status").textContent.length > 0, "External origin loadURL must fail with status error");
const externalFetches = fetchedUrls.filter((u) => !u.startsWith("http://127.0.0.1:8080/"));
assert.deepEqual(externalFetches, [], `External network fetches detected: ${JSON.stringify(externalFetches)}`);

elements.get("lang-mode").value = "ja";
elements.get("lang-mode").dispatchEvent(new Event("change"));
await loadURL(view, "/audit_fixture.json");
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
    verified_mode: "offline-node-role-based-logic-and-dom-simulation",
    html_select_fix_verified: true,
    light_theme_default_verified: true,
    role_inventory_verified: Array.from(ALLOWED_ROLES),
    items_checked_in_simulation: [1, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15],
    new_regression_audits: {
        ab_edge_id_color_consistency_100pct: { pass: true, edges_checked: colorsA.size, layers_changed: layerDiffCount },
        adaptive_z_socket_non_overlap: { pass: true, masuta_k40: masutaSocketStats, synth_k80: k80SocketStats },
        one_hop_pad_002_unified: { pass: true, constant_and_boundary_verified: true },
        lang_en_zero_japanese: { pass: true, strings_checked: enStrings.length, jp_leaks: 0 },
        anonymize_zero_vocab_leak: { pass: true, tokens_checked: secretTokens.length, leaks: 0 },
        offline_zero_external_network: { pass: true, fetches_recorded: fetchedUrls.length, external_fetches: 0 },
        framing_core_5_95_verified: { pass: true, full_zoom: fullFramingZoom, core_zoom: coreFramingZoom, full_step: fullFramingStep, core_step: coreFramingStep },
        pierce_ring_highlight_verified: { pass: true, fixture_rings: fixturePiercePrimary.length, dblp_ff_rings: dblpPierceFF, dblp_prop_rings: dblpPierceProp },
        zghost_slice_mode_verified: { pass: true, ghost_fill_opacity: ghostFill.material.opacity, active_fill_opacity: activeFill.material.opacity, dblp_ghost_edges: dblpGhostCount },
    },
};
await writeFile(join(here, "logic_verification_report.json"), JSON.stringify(summary, null, 2) + "\n", "utf8");
console.log("Role-based logic & DOM simulation PASSED:", JSON.stringify(summary));
