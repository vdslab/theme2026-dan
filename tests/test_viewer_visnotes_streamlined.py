"""Unit and behavioral tests for the streamlined VisNotes 2.5D viewer."""

from __future__ import annotations

from pathlib import Path
import re
import shutil
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ViewerStreamlinedTests(unittest.TestCase):
    def test_html_prunes_unnecessary_controls_and_keeps_core_c1_c3_ui(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")

        removed_ids = (
            "coopt-mode-section",
            "mode-btn-a",
            "mode-btn-b",
            "mode-btn-compare",
            "ab-preset-dataset",
            "load-ab-preset",
            "mental-hints-toggle",
            "mode-diff-panel",
            "focus-align-panel",
            "mode-badge-a",
            "mode-badge-b",
            "style-a",
            "style-b",
            "theme-mode",
            "framing-mode",
            "xray-toggle",
            "cues-toggle",
            "opaque-toggle",
            "hub-pillars-toggle",
            "anonymize-toggle",
        )
        for dom_id in removed_ids:
            self.assertNotIn(f'id="{dom_id}"', html, f"Removed control should not exist in HTML: {dom_id}")

        required_ids = (
            "file-a",
            "file-b",
            "remove-b",
            "reset-view",
            "focus-zoom",
            "lang-mode",
            "global-style",
            "pillars-toggle",
            "fillet-toggle",
            "pierce-toggle",
            "zghost-toggle",
            "elevation-presets",
            "azimuth-presets",
            "layer-low",
            "layer-high",
            "all-layers",
            "spacing",
            "expand",
            "node-query",
            "node-results",
            "clear-node",
            "node-details",
            "pane-a",
            "pane-b",
        )
        for dom_id in required_ids:
            self.assertIn(f'id="{dom_id}"', html, f"Essential control missing in HTML: {dom_id}")

        # Shared pillars, rounded fillet contours, and Pierce Rings are enabled by default
        self.assertRegex(html, r'<input\s+id="pillars-toggle"\s+type="checkbox"\s+checked>')
        self.assertRegex(html, r'<input\s+id="fillet-toggle"\s+type="checkbox"\s+checked>')
        self.assertRegex(html, r'<input\s+id="pierce-toggle"\s+type="checkbox"\s+checked>')
        # Only 2 elevation presets (35° 2.5D and 90° Top) and 4 C1 azimuths
        self.assertEqual(re.findall(r'data-el="(\d+)"', html), ["35", "90"])
        self.assertEqual(re.findall(r'data-az="(\d+)"', html), ["45", "135", "225", "315"])
        self.assertEqual(re.findall(r'data-style="([^"]+)"', html), ["fill", "focus"])

        # Offline & CSS hygiene contracts
        self.assertNotRegex(html, r"https?://")
        self.assertIn('data-theme="light"', html)
        self.assertRegex(html, r"#node-results\s*\{[^}]*height\s*:\s*6\.55rem")
        self.assertIsNone(
            re.search(r"^\s*select\s*\{[^}]*height\s*:", html, flags=re.MULTILINE),
            "Global select { height } must not exist",
        )

    def test_js_streamlined_behavior_i18n_labels_and_url_overrides_via_node(self):
        node_bin = shutil.which("node")
        if not node_bin:
            self.skipTest("node executable not available")

        node_script = r"""
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { join } from "node:path";

const root = process.env.VIEWER_ROOT;
const jsText = await readFile(join(root, "viewer_visnotes.js"), "utf8");
const greedyDblp = JSON.parse(await readFile(
    join(root, "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/greedy-input/deterministic/layout.json"),
    "utf8",
));
const propDblp = JSON.parse(await readFile(
    join(root, "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/proj35_4dir_w10/seed-0/layout.json"),
    "utf8",
));
const secretFixture = {
    nodes: [
        { id: 1, x: 0, y: 0, label: "SecretAlphaNode" },
        { id: 2, x: 1, y: 0, label: "SecretBetaNode" },
        { id: 3, x: 0, y: 1, label: "SecretGammaNode" },
    ],
    hyperedges: [
        { id: 10, label: "SecretEdgeTen", nodes: [1, 2, 3], layer: 0 },
        { id: 11, label: "SecretEdgeEleven", nodes: [1, 2], layer: 1 },
    ],
};

function makeThreeMock() {
    class Color {
        constructor(v = 0xffffff) { this.r = 1; this.g = 1; this.b = 1; this.set(v); }
        set(v) {
            if (v instanceof Color) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
            if (typeof v === "string") {
                const c = v.replace("#", "");
                this.r = parseInt(c.slice(0, 2), 16) / 255;
                this.g = parseInt(c.slice(2, 4), 16) / 255;
                this.b = parseInt(c.slice(4, 6), 16) / 255;
            }
            return this;
        }
        clone() { const c = new Color(); c.r = this.r; c.g = this.g; c.b = this.b; return c; }
        copy(c) { this.r = c.r; this.g = c.g; this.b = c.b; return this; }
        lerp(c, a) { this.r += (c.r - this.r) * a; this.g += (c.g - this.g) * a; this.b += (c.b - this.b) * a; return this; }
        getHexString() {
            const h = (v) => Math.round(Math.max(0, Math.min(1, v)) * 255).toString(16).padStart(2, "0");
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
        multiplyScalar(s) { this.x *= s; this.y *= s; this.z *= s; return this; }
        normalize() { const l = Math.hypot(this.x, this.y, this.z) || 1; return this.multiplyScalar(1 / l); }
        equals(v) { return this.x === v.x && this.y === v.y && this.z === v.z; }
        distanceTo(v) { return Math.hypot(this.x - v.x, this.y - v.y, this.z - v.z); }
    }
    class Quaternion {}
    class Matrix4 { compose() { return this; } }
    class BufferAttribute {
        constructor(a, s) { this.array = a; this.itemSize = s; }
        setXYZ(i, x, y, z) { this.array[i*3]=x; this.array[i*3+1]=y; this.array[i*3+2]=z; }
    }
    class BufferGeometry {
        constructor() { this.attrs = {}; this.userData = {}; }
        setFromPoints(pts) {
            const arr = new Float32Array(pts.length * 3);
            pts.forEach((p, i) => { arr[i*3]=p.x; arr[i*3+1]=p.y; arr[i*3+2]=p.z||0; });
            this.attrs.position = new BufferAttribute(arr, 3);
            return this;
        }
        setAttribute(k, v) { this.attrs[k] = v; }
        getAttribute(k) { return this.attrs[k]; }
        setIndex() {}
        computeVertexNormals() {}
        translate() { return this; }
        rotateX() { return this; }
        rotateZ() { return this; }
        dispose() {}
    }
    class Shape { constructor(pts = []) { this.points = pts; } }
    class ShapeGeometry extends BufferGeometry {}
    class ExtrudeGeometry extends BufferGeometry {}
    class RingGeometry extends BufferGeometry {}
    class CylinderGeometry extends BufferGeometry {}
    class SphereGeometry extends BufferGeometry {}
    class Material {
        constructor(o = {}) {
            this.color = new Color(o.color ?? 0xffffff);
            this.opacity = o.opacity ?? 1;
            this.transparent = Boolean(o.transparent);
            this.depthWrite = o.depthWrite ?? true;
            this.depthTest = o.depthTest ?? true;
            this.side = o.side ?? 0;
        }
        dispose() {}
    }
    class LineBasicMaterial extends Material {}
    class LineDashedMaterial extends Material {}
    class MeshBasicMaterial extends Material {}
    class MeshStandardMaterial extends Material { constructor(o = {}) { super(o); this.emissiveIntensity = o.emissiveIntensity ?? 1; } }
    class PointsMaterial extends Material {}
    class SpriteMaterial extends Material {}
    class Object3D {
        constructor() { this.children = []; this.position = new Vector3(); this.scale = new Vector3(1,1,1); this.userData = {}; this.visible = true; }
        add(...o) { this.children.push(...o); }
        clear() { this.children = []; }
        traverse(fn) { fn(this); for (const c of this.children) c.traverse(fn); }
    }
    class Group extends Object3D { constructor() { super(); this.isGroup = true; } }
    class Scene extends Object3D { constructor() { super(); this.isScene = true; } }
    class Line extends Object3D { constructor(g, m) { super(); this.geometry = g; this.material = m; } computeLineDistances() {} }
    class LineLoop extends Line {}
    class LineSegments extends Line {}
    class Mesh extends Object3D { constructor(g, m) { super(); this.geometry = g; this.material = m; } }
    class InstancedMesh extends Mesh {
        constructor(g, m, c) { super(g, m); this.count = c; this.instanceMatrix = {}; this.instanceColor = {}; }
        setMatrixAt() {}
        setColorAt() {}
    }
    class Points extends Object3D { constructor(g, m) { super(); this.geometry = g; this.material = m; } }
    class Sprite extends Object3D { constructor(m) { super(); this.material = m; } }
    class HemisphereLight extends Object3D { constructor() { super(); this.isLight = true; this.color = new Color(); this.groundColor = new Color(); } }
    class DirectionalLight extends Object3D { constructor() { super(); this.isLight = true; this.color = new Color(); } }
    class OrthographicCamera extends Object3D {
        constructor(l, r, t, b, n, f) { super(); this.left = l; this.right = r; this.top = t; this.bottom = b; this.zoom = 1; this.up = new Vector3(0, 0, 1); this.target = new Vector3(); }
        updateProjectionMatrix() {}
        getWorldDirection(o) { return o.set(-1, -1, -1).normalize(); }
    }
    class WebGLRenderer {
        constructor() { this.domElement = makeEl("canvas", { clientWidth: 1000, clientHeight: 600 }); }
        setClearColor() {}
        setPixelRatio() {}
        setSize() {}
        render() {}
    }
    class CanvasTexture { dispose() {} }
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
            const t = [];
            for (let i = 1; i + 1 < pts.length; i++) t.push([0, i, i + 1]);
            return t;
        },
    };
    return {
        Color, Vector2, Vector3, Quaternion, Matrix4, Float32BufferAttribute: BufferAttribute, BufferGeometry,
        Shape, ShapeGeometry, ExtrudeGeometry, RingGeometry, CylinderGeometry, SphereGeometry,
        LineBasicMaterial, LineDashedMaterial, MeshBasicMaterial, MeshStandardMaterial, PointsMaterial, SpriteMaterial,
        Group, Scene, Line, LineLoop, LineSegments, Mesh, InstancedMesh, Points, Sprite,
        HemisphereLight, DirectionalLight, OrthographicCamera, WebGLRenderer, CanvasTexture,
        FrontSide: 0, BackSide: 1, DoubleSide: 2, SRGBColorSpace: "srgb", ShapeUtils,
    };
}

class FakeClassList {
    constructor() { this.set = new Set(); }
    add(n) { this.set.add(n); }
    remove(n) { this.set.delete(n); }
    toggle(n, f) { if (f === undefined) { if (this.set.has(n)) this.set.delete(n); else this.set.add(n); } else if (f) this.set.add(n); else this.set.delete(n); }
    contains(n) { return this.set.has(n); }
}

function makeEl(tag, extras = {}) {
    const listeners = new Map();
    return {
        tagName: tag.toUpperCase(),
        id: extras.id ?? "",
        className: extras.className ?? "",
        textContent: extras.textContent ?? "",
        children: [],
        attributes: {},
        classList: new FakeClassList(),
        dataset: extras.dataset ?? {},
        style: {},
        hidden: false,
        disabled: false,
        checked: Boolean(extras.checked),
        value: extras.value ?? "",
        selectedIndex: -1,
        clientWidth: extras.clientWidth ?? 1000,
        clientHeight: extras.clientHeight ?? 600,
        options: [],
        get valueAsNumber() { return Number(this.value); },
        set valueAsNumber(v) { this.value = String(v); },
        setAttribute(k, v) { this.attributes[k] = String(v); },
        getAttribute(k) { return this.attributes[k] ?? null; },
        addEventListener(type, fn) {
            if (!listeners.has(type)) listeners.set(type, []);
            listeners.get(type).push(fn);
        },
        dispatchEvent(ev) { for (const fn of (listeners.get(ev.type) ?? [])) fn(ev); },
        append(...nodes) { this.children.push(...nodes); },
        replaceChildren(...nodes) {
            this.children = [];
            for (const n of nodes) {
                if (n?.isFragment) this.children.push(...n.children);
                else this.children.push(n);
            }
            if (this.tagName === "SELECT") {
                this.options = [];
                for (const n of nodes) {
                    if (n?.options) this.options.push(...n.options);
                    else this.options.push(n);
                }
            }
        },
        querySelector(sel) {
            if (sel.startsWith(".")) {
                const cls = sel.slice(1);
                const q = [...this.children];
                while (q.length) {
                    const cur = q.shift();
                    if ((cur.className && cur.className.split(/\s+/).includes(cls)) || cur.classList?.contains(cls)) return cur;
                    if (cur.children) q.push(...cur.children);
                }
            }
            return makeEl("div");
        },
        querySelectorAll(sel) {
            if (sel === ".mode-btn") return this._modeBtns || [];
            if (sel === ".preset-btn") return this._presetBtns || [];
            return [];
        },
        getContext() {
            return { clearRect(){}, setTransform(){}, beginPath(){}, moveTo(){}, lineTo(){}, closePath(){}, stroke(){}, fillRect(){}, arc(){}, fillText(){} };
        },
        getBoundingClientRect() { return { x: 0, y: 0, left: 0, top: 0, width: this.clientWidth, height: this.clientHeight }; },
    };
}

let runSeq = 0;
async function runScenario(searchQuery) {
    const elements = new Map();
    const idTags = [
        ["app-title", "h1"], ["label-file-a", "span"], ["label-file-b", "span"],
        ["file-a", "input"], ["file-b", "input"], ["remove-b", "button"],
        ["reset-view", "button"], ["focus-zoom", "button"], ["label-lang", "span"], ["lang-mode", "select"],
        ["status", "p"], ["sidebar", "aside"],
        ["style-title", "h2"], ["global-style", "div"],
        ["chip-pillars", "label"], ["label-pillars", "span"], ["pillars-toggle", "input"],
        ["chip-pierce", "label"], ["label-pierce", "span"], ["pierce-toggle", "input"],
        ["chip-zghost", "label"], ["label-zghost", "span"], ["zghost-toggle", "input"],
        ["camera-title", "h2"], ["elevation-presets", "div"],
        ["label-azimuth", "span"], ["azimuth-presets", "div"],
        ["layers-title", "h2"], ["label-low", "span"], ["layer-low", "input"],
        ["label-high", "span"], ["layer-high", "input"], ["all-layers", "button"],
        ["label-spacing", "span"], ["spacing", "input"], ["spacing-value", "output"],
        ["label-expand", "span"], ["expand", "input"], ["expand-value", "output"],
        ["vertex-title", "h2"], ["clear-node", "button"], ["label-query", "span"],
        ["node-query", "input"], ["node-results", "select"], ["vertex-hint", "p"],
        ["node-details", "div"], ["panes", "div"], ["pane-a", "section"], ["pane-b", "section"],
    ];
    for (const [id, tag] of idTags) elements.set(id, makeEl(tag, { id }));

    elements.get("spacing").value = "1";
    elements.get("expand").value = "1.0";
    elements.get("lang-mode").value = "ja";
    elements.get("lang-mode").options = [makeEl("option"), makeEl("option")];
    elements.get("pillars-toggle").checked = true;
    elements.get("pierce-toggle").checked = true;
    elements.get("global-style")._modeBtns = ["fill", "focus"].map((m) => makeEl("button", { dataset: { style: m } }));
    elements.get("elevation-presets")._presetBtns = [35, 90].map((d) => makeEl("button", { dataset: { el: String(d) } }));
    elements.get("azimuth-presets")._presetBtns = [45, 135, 225, 315].map((d) => makeEl("button", { dataset: { az: String(d) } }));

    for (const slot of ["a", "b"]) {
        const pane = elements.get("pane-" + slot);
        const degLegend = makeEl("div", { className: "degree-legend" });
        degLegend.children.push(
            makeEl("h3", { className: "legend-degree-title" }),
            makeEl("span", { className: "legend-degree-scale" }),
        );
        const swatchRow = makeEl("div", { className: "swatch-row" });
        swatchRow.children.push(
            makeEl("span", { className: "legend-focus" }),
            makeEl("span", { className: "legend-ctx" }),
            makeEl("span", { className: "legend-socket" }),
            makeEl("span", { className: "legend-pierce" }),
        );
        pane.children.push(
            makeEl("span", { className: "pane-name" }),
            makeEl("span", { className: "dataset" }),
            makeEl("p", { className: "counts" }),
            makeEl("div", { className: "stage", clientWidth: 1000, clientHeight: 600 }),
            makeEl("figcaption", { className: "overview-caption" }),
            makeEl("canvas", { className: "overview", clientWidth: 220, clientHeight: 100 }),
            degLegend,
            swatchRow,
        );
        pane.hidden = slot === "b";
    }

    const THREE = makeThreeMock();
    class OrbitControls {
        constructor(cam) { this.camera = cam; this.target = new THREE.Vector3(); this._listeners = new Map(); }
        addEventListener(type, fn) {
            if (!this._listeners.has(type)) this._listeners.set(type, []);
            this._listeners.get(type).push(fn);
        }
        dispatchEvent(ev) {
            for (const fn of (this._listeners.get(ev.type) ?? [])) fn(ev);
        }
        update() { this.dispatchEvent({ type: "change" }); }
    }

    const mockPayloads = new Map([
        ["/greedy.json", greedyDblp],
        ["/prop.json", propDblp],
        ["/secret.json", secretFixture],
    ]);

    globalThis.window = {
        location: {
            href: "http://127.0.0.1:8080/viewer_visnotes.html" + searchQuery,
            search: searchQuery,
            origin: "http://127.0.0.1:8080",
        },
        devicePixelRatio: 1,
    };
    globalThis.document = {
        title: "",
        body: makeEl("body"),
        documentElement: makeEl("html"),
        getElementById: (id) => elements.get(id) ?? null,
        createElement: (tag) => makeEl(tag),
        createDocumentFragment: () => {
            const frag = makeEl("frag");
            frag.isFragment = true;
            frag.options = [];
            frag.append = (...items) => {
                for (const it of items) {
                    frag.children.push(it);
                    if (it && "value" in it && "text" in it) frag.options.push(it);
                }
            };
            return frag;
        },
    };
    globalThis.Option = class { constructor(text, value, _ds, selected) { this.text = text; this.value = value; this.selected = selected; } };
    globalThis.Event = class { constructor(type) { this.type = type; } };
    globalThis.ResizeObserver = class { observe() {} };
    globalThis.requestAnimationFrame = (fn) => { queueMicrotask(fn); return 1; };
    globalThis.fetch = async (url) => {
        const u = url instanceof URL ? url : new URL(String(url), window.location.href);
        if (mockPayloads.has(u.pathname)) {
            return { ok: true, json: async () => mockPayloads.get(u.pathname) };
        }
        return { ok: false, status: 404 };
    };

    const auditSeam = "    const params = new URLSearchParams(window.location.search);";
    const transformed = jsText
        .replace('const [THREE, { OrbitControls }] = await Promise.all([\n        import("three"), import("three/addons/controls/OrbitControls.js"),\n    ]);', 'const { THREE, OrbitControls } = globalThis.__testDeps;')
        .replace(auditSeam, `    globalThis.__audit = { views, state, applyLanguage };\n${auditSeam}`)
        .replace(/launch\(\)\.catch\([\s\S]*?\}\);/, "");

    globalThis.__testDeps = { THREE, OrbitControls };
    const modUrl = "data:text/javascript;base64," + Buffer.from(transformed + `\n// run=${++runSeq}\nawait launch();\n`, "utf8").toString("base64");
    await import(modUrl);
    await new Promise((r) => setTimeout(r, 20));
    return { elements, audit: globalThis.__audit };
}

// 1. Dual-pane English UI with custom labels, default pierce=true, and zero Japanese leaks
{
    const { elements, audit } = await runScenario("?a=/greedy.json&b=/prop.json&lang=en&style=focus&vertex=68&label_a=Greedy+First-Fit&label_b=Proposed+2.5D");
    assert.equal(audit.state().pierce, true);
    assert.equal(audit.state().pillars, true);
    assert.equal(elements.get("label-pillars").textContent, "Shared Pillars");
    assert.ok(audit.views[0].pillarSegments.length > 0, "Selected vertex must emphasize primary pillar");
    assert.equal(elements.get("pane-a").querySelector(".dataset").textContent, "Greedy First-Fit");
    assert.equal(elements.get("pane-b").querySelector(".dataset").textContent, "Proposed 2.5D");
    assert.equal(elements.get("pane-b").hidden, false);
    // Empty status bar must be hidden after loading completes
    assert.equal(elements.get("status").hidden, true);
    // State-aware legends: when a vertex is selected, idle degree legend is hidden and focus swatches are shown
    assert.equal(elements.get("pane-a").querySelector(".degree-legend").hidden, true);
    assert.equal(elements.get("pane-a").querySelector(".swatch-row").hidden, false);
    // Compact details show both Layout A & Layout B summaries + collapsible details (no duplicate flat ul)
    const detailChildren = elements.get("node-details").children;
    const summaryPs = detailChildren.filter((c) => c.className === "detail-summary");
    assert.equal(summaryPs.length, 2, "Both Layout A and Layout B span summaries must appear");
    assert.ok(summaryPs[0].textContent.includes("Layout A"), "Summary 0 must describe Layout A");
    assert.ok(summaryPs[1].textContent.includes("Layout B"), "Summary 1 must describe Layout B");
    const obliquePs = detailChildren.filter((c) => c.className === "detail-oblique muted");
    assert.equal(obliquePs.length, 2, "Oblique tilt & 3D piercing stats must appear for both A and B");
    assert.ok(obliquePs[0].textContent.includes("Max tilt") && obliquePs[0].textContent.includes("3D pierce"));
    const detailBoxes = detailChildren.filter((c) => c.tagName === "DETAILS");
    assert.equal(detailBoxes.length, 2, "Collapsible edge lists for A and B");
    assert.equal(detailChildren.filter((c) => c.tagName === "UL").length, 0, "No duplicate top-level ul");

    const jpRe = /[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff\uff00-\uffef]/;
    const collected = [globalThis.document.title];
    const walkText = (el) => {
        if (!el) return;
        if (el.textContent) collected.push(el.textContent);
        if (el.attributes) {
            for (const k of ["aria-label", "title", "placeholder"]) {
                if (el.attributes[k]) collected.push(el.attributes[k]);
            }
        }
        if (el.options) for (const o of el.options) { if (o.textContent) collected.push(o.textContent); if (o.text) collected.push(o.text); }
        if (el.children) for (const c of el.children) walkText(c);
    };
    for (const el of elements.values()) walkText(el);
    const jpLeaks = collected.filter((s) => jpRe.test(s));
    assert.deepEqual(jpLeaks, [], `Japanese text leaked in lang=en UI: ${JSON.stringify(jpLeaks)}`);

    // Interactive lang switch EN -> JA -> EN and clear-node restores idle legend
    elements.get("lang-mode").value = "ja";
    elements.get("lang-mode").dispatchEvent(new Event("change"));
    assert.ok(elements.get("app-title").textContent.includes("ビューア"));
    const jaObliquePs = elements.get("node-details").children.filter((c) => c.className === "detail-oblique muted");
    assert.ok(jaObliquePs.length >= 1 && jaObliquePs[0].textContent.includes("傾き最大") && jaObliquePs[0].textContent.includes("3D 貫通"));
    elements.get("lang-mode").value = "en";
    elements.get("lang-mode").dispatchEvent(new Event("change"));
    assert.ok(elements.get("app-title").textContent.includes("Viewer"));

    elements.get("clear-node").dispatchEvent(new Event("click"));
    assert.equal(elements.get("pane-a").querySelector(".degree-legend").hidden, false);
    assert.equal(elements.get("pane-a").querySelector(".swatch-row").hidden, true);
    assert.ok(audit.views[0].sharedPillarSegments.length > 0, "Static overview must show shared pillars by default");
    assert.equal(audit.views[0].highlight.visible, true);
    for (const seg of audit.views[0].sharedPillarSegments) {
        assert.equal(seg.material.depthTest, true);
        assert.equal(seg.material.color.getHexString(), "475569");
    }
    elements.get("pillars-toggle").checked = false;
    elements.get("pillars-toggle").dispatchEvent(new Event("change"));
    assert.equal(audit.views[0].sharedPillarSegments.length, 0, "Toggling pillars off hides shared pillars");
    assert.equal(audit.views[0].highlight.visible, false);
    elements.get("pillars-toggle").checked = true;
    elements.get("pillars-toggle").dispatchEvent(new Event("change"));
    assert.ok(audit.views[0].sharedPillarSegments.length > 0, "Toggling pillars back on restores shared pillars");

    // Interactive mode toggle & Close B button
    elements.get("global-style")._modeBtns[0].dispatchEvent(new Event("click"));
    assert.equal(audit.views[0].styleMode, "fill");
    elements.get("remove-b").dispatchEvent(new Event("click"));
    assert.equal(elements.get("pane-b").hidden, true);
}

// 2. URL parameter overrides (?pierce=0, ?pillars=0, ?zghost=1, ?opaque=1, ?theme=dark, ?framing=core, ?chromeless=1)
{
    const { elements, audit } = await runScenario("?a=/greedy.json&pierce=0&pillars=0&zghost=1&opaque=1&theme=dark&framing=core&chromeless=1&el=90&az=225&expand=2.2");
    const st = audit.state();
    assert.equal(st.pierce, false);
    assert.equal(elements.get("pierce-toggle").checked, false);
    assert.equal(st.pillars, false);
    assert.equal(elements.get("pillars-toggle").checked, false);
    assert.equal(audit.views[0].sharedPillarSegments.length, 0);
    assert.equal(st.zghost, true);
    assert.equal(st.opaque, true);
    assert.equal(st.theme, "dark");
    assert.equal(st.framing, "core");
    assert.equal(st.expand, 2.2);
    assert.equal(globalThis.document.body.classList.contains("chromeless"), true);
}

// 3. ?anonymize=1 hides secret labels even when label_a is provided
{
    const { elements } = await runScenario("?a=/secret.json&anonymize=1&vertex=1&label_a=SecretLabel");
    const dsText = elements.get("pane-a").querySelector(".dataset").textContent;
    assert.ok(!dsText.includes("SecretLabel"), "Anonymize must suppress custom dataset label");
    assert.ok(!elements.get("node-details").children.map((c) => c.textContent).join(" ").includes("SecretAlphaNode"));
}

// 4. Manual OrbitControls rotation clears preset aria-pressed; zoom/pan/preset/reset/focusZoom behave accurately
{
    const { elements, audit } = await runScenario("?a=/greedy.json&b=/prop.json&vertex=68");
    const elBtns = elements.get("elevation-presets")._presetBtns;
    const azBtns = elements.get("azimuth-presets")._presetBtns;
    const pressedEls = () => elBtns.filter((b) => b.getAttribute("aria-pressed") === "true").map((b) => b.dataset.el);
    const pressedAzs = () => azBtns.filter((b) => b.getAttribute("aria-pressed") === "true").map((b) => b.dataset.az);
    const setOrbitAngles = (view, azDeg, elDeg) => {
        const az = azDeg * Math.PI / 180;
        const el = elDeg * Math.PI / 180;
        const t = view.controls.target;
        const dist = Math.max(2, view.camera.position.distanceTo(t));
        view.camera.position.set(
            t.x + dist * Math.cos(az) * Math.cos(el),
            t.y + dist * Math.sin(az) * Math.cos(el),
            t.z + dist * Math.sin(el),
        );
        view.controls.dispatchEvent({ type: "change" });
    };

    // Initial default preset (35 deg elevation, 45 deg azimuth)
    assert.deepEqual(pressedEls(), ["35"]);
    assert.deepEqual(pressedAzs(), ["45"]);

    // Programmatic azimuth preset click (135 deg) updates pressed state despite controls.update() firing "change"
    azBtns[1].dispatchEvent(new Event("click"));
    assert.deepEqual(pressedEls(), ["35"]);
    assert.deepEqual(pressedAzs(), ["135"]);

    // Pure zoom (wheel) preserves active presets and syncs pane B
    audit.views[0].camera.zoom = 2.5;
    audit.views[0].controls.dispatchEvent({ type: "change" });
    assert.deepEqual(pressedEls(), ["35"]);
    assert.deepEqual(pressedAzs(), ["135"]);
    assert.equal(audit.views[1].camera.zoom, 2.5);

    // Pure pan (equal delta to camera.position and controls.target) preserves active presets
    audit.views[0].camera.position.x += 0.15;
    audit.views[0].camera.position.y -= 0.10;
    audit.views[0].controls.target.x += 0.15;
    audit.views[0].controls.target.y -= 0.10;
    audit.views[0].controls.dispatchEvent({ type: "change" });
    assert.deepEqual(pressedEls(), ["35"]);
    assert.deepEqual(pressedAzs(), ["135"]);

    // Manual drag rotation on Pane A clears all elevation & azimuth presets and syncs Pane B
    setOrbitAngles(audit.views[0], 108, 52);
    assert.deepEqual(pressedEls(), []);
    assert.deepEqual(pressedAzs(), []);
    assert.ok(audit.views[1].camera.position.equals(audit.views[0].camera.position));

    // Adjusting layer spacing after manual rotation must NOT spuriously reactivate presets
    elements.get("spacing").value = "1.5";
    elements.get("spacing").dispatchEvent(new Event("input"));
    assert.deepEqual(pressedEls(), []);
    assert.deepEqual(pressedAzs(), []);

    // Reset View restores previous preset orientation and aria-pressed state
    elements.get("reset-view").dispatchEvent(new Event("click"));
    assert.deepEqual(pressedEls(), ["35"]);
    assert.deepEqual(pressedAzs(), ["135"]);

    // Manual drag rotation on Pane B clears presets and syncs Pane A
    setOrbitAngles(audit.views[1], 135, 50);
    assert.deepEqual(pressedEls(), []);
    assert.deepEqual(pressedAzs(), []);
    assert.ok(audit.views[0].camera.position.equals(audit.views[1].camera.position));

    // Programmatic Top (2D) elevation preset (90 -> 89.5 deg) restores pressed state
    elBtns[1].dispatchEvent(new Event("click"));
    assert.deepEqual(pressedEls(), ["90"]);
    assert.deepEqual(pressedAzs(), ["135"]);

    // Near-pole azimuth-only manual rotation at Top (2D) still clears presets
    setOrbitAngles(audit.views[0], 150, 89.5);
    assert.deepEqual(pressedEls(), []);
    assert.deepEqual(pressedAzs(), []);

    // 1-hop Focus Zoom re-applies preset angles and restores pressed state
    elements.get("focus-zoom").dispatchEvent(new Event("click"));
    assert.deepEqual(pressedEls(), ["90"]);
    assert.deepEqual(pressedAzs(), ["135"]);
}

console.log("STREAMLINED_VIEWER_TESTS_OK");
"""
        proc = subprocess.run(
            [node_bin, "--input-type=module", "-e", node_script],
            cwd=str(ROOT),
            env={**subprocess.os.environ, "VIEWER_ROOT": str(ROOT)},
            capture_output=True,
            text=True,
            timeout=30,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node streamlined viewer test failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )
        self.assertIn("STREAMLINED_VIEWER_TESTS_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
