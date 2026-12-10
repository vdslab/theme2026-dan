"""Unit and behavioral tests for Mode A / Mode B integration in viewer_visnotes."""

from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ViewerModeABTests(unittest.TestCase):
    def test_html_contains_mode_ab_ui_and_preserves_css_contracts(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        required_ids = (
            "coopt-mode-section",
            "coopt-mode-title",
            "coopt-mode-group",
            "mode-btn-a",
            "mode-btn-b",
            "mode-btn-compare",
            "coopt-mode-hint",
            "label-ab-preset",
            "ab-preset-dataset",
            "load-ab-preset",
            "chip-mental-hints",
            "mental-hints-toggle",
            "label-mental-hints",
            "mode-diff-panel",
            "mode-diff-title",
            "mode-diff-body",
            "focus-align-panel",
            "mode-badge-a",
            "mode-badge-b",
        )
        for dom_id in required_ids:
            self.assertIn(f'id="{dom_id}"', html, f"Missing Mode A/B DOM id={dom_id}")

        self.assertIn('data-theme="light"', html)
        self.assertRegex(html, r"#node-results\s*\{[^}]*height\s*:\s*6\.55rem")
        self.assertIsNone(
            re.search(r"^\s*select\s*\{[^}]*height\s*:", html, flags=re.MULTILINE),
            "Global select { height } must not exist",
        )

    def test_focus_align_panel_ellipsis_css_contract(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        self.assertRegex(html, r"#focus-align-panel\s*\{[^}]*min-width\s*:\s*0")
        self.assertRegex(
            html,
            r"\.align-list\s*\{[^}]*grid-template-columns\s*:\s*minmax\(0,\s*1fr\)",
        )
        self.assertRegex(
            html,
            r"\.align-btn\s*\{[^}]*min-width\s*:\s*0[^}]*overflow\s*:\s*hidden",
        )
        for cls in (r"\.align-label", r"\.align-label-text"):
            m = re.search(cls + r"\s*\{([^}]*)\}", html)
            self.assertIsNotNone(m, f"Missing CSS block for {cls}")
            body = m.group(1)
            for prop in (
                r"min-width\s*:\s*0",
                r"overflow\s*:\s*hidden",
                r"text-overflow\s*:\s*ellipsis",
                r"white-space\s*:\s*nowrap",
            ):
                self.assertRegex(body, prop, f"{cls} must declare {prop}")
        self.assertRegex(html, r"\.align-layers\s*\{[^}]*flex\s*:\s*0\s+0\s+auto")

    def test_offline_constraints_audit_seam_and_presets_exist(self):
        html = (ROOT / "viewer_visnotes.html").read_text(encoding="utf-8")
        js = (ROOT / "viewer_visnotes.js").read_text(encoding="utf-8")

        self.assertNotRegex(html, r"https?://")
        self.assertNotIn("cdn.jsdelivr.net", html)
        self.assertNotIn("unpkg.com", html)

        external_js_urls = [
            u
            for u in re.findall(r"https?://[^\s\"'`<>)]+", js)
            if not re.match(r"^https?://(127\.0\.0\.1|localhost)", u)
        ]
        self.assertEqual(external_js_urls, [], f"External URLs found in viewer_visnotes.js: {external_js_urls}")
        self.assertNotIn("CDN", js)

        self.assertIn("const ONE_HOP_PAD = 0.02;", js)
        self.assertIn("const pad = ONE_HOP_PAD;", js)
        seam = "    const params = new URLSearchParams(window.location.search);"
        self.assertEqual(js.count(seam), 1, "Audit seam must appear exactly once in viewer_visnotes.js")

        for preset in ("dblp_tvcg", "marseille_fixed"):
            for mode_dir in ("mode_a_mu_mid", "mode_b_free_25d"):
                rel = f"results/experiments/free_xy_coopt_01/pilot_v2/{preset}/{mode_dir}/layout.json"
                self.assertIn(rel, js)
                self.assertTrue((ROOT / rel).is_file(), f"Missing preset layout file: {rel}")

    def test_js_mode_ab_behavior_metrics_i18n_and_anonymize_via_node(self):
        node_bin = shutil.which("node")
        if not node_bin:
            self.skipTest("node executable not available")

        node_script = r"""
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { join } from "node:path";

const root = process.env.VIEWER_ROOT;
const htmlText = await readFile(join(root, "viewer_visnotes.html"), "utf8");
const jsText = await readFile(join(root, "viewer_visnotes.js"), "utf8");
const dblpA = JSON.parse(await readFile(join(root, "results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_a_mu_mid/layout.json"), "utf8"));
const dblpB = JSON.parse(await readFile(join(root, "results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_b_free_25d/layout.json"), "utf8"));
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
const secretB = {
    nodes: [
        { id: 1, x: 0.4, y: 0.3, label: "SecretAlphaNode" },
        { id: 2, x: 1.2, y: -0.2, label: "SecretBetaNode" },
        { id: 3, x: -0.1, y: 1.4, label: "SecretGammaNode" },
    ],
    hyperedges: [
        { id: 10, label: "SecretEdgeTen", nodes: [1, 2, 3], layer: 0 },
        { id: 11, label: "SecretEdgeEleven", nodes: [1, 2], layer: 0 },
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
        Group, Scene, Line, LineLoop, Mesh, InstancedMesh, Points, Sprite,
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
        checked: false,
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
            if (sel === ".coopt-mode-btn") return this._cooptBtns || [];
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
        ["reset-view", "button"], ["focus-zoom", "button"], ["label-theme", "span"],
        ["theme-mode", "select"], ["label-lang", "span"], ["lang-mode", "select"],
        ["status", "p"], ["sidebar", "aside"],
        ["coopt-mode-title", "h2"], ["coopt-mode-group", "div"], ["mode-btn-a", "button"],
        ["mode-btn-b", "button"], ["mode-btn-compare", "button"], ["coopt-mode-hint", "p"],
        ["label-ab-preset", "span"], ["ab-preset-dataset", "select"], ["load-ab-preset", "button"],
        ["chip-mental-hints", "label"], ["mental-hints-toggle", "input"], ["label-mental-hints", "span"],
        ["mode-diff-panel", "div"], ["mode-diff-title", "h3"], ["mode-diff-body", "div"], ["focus-align-panel", "div"],
        ["mode-badge-a", "span"], ["mode-badge-b", "span"],
        ["style-title", "h2"], ["global-style", "div"], ["style-hint", "p"],
        ["chip-xray", "label"], ["label-xray", "span"], ["xray-toggle", "input"],
        ["chip-cues", "label"], ["label-cues", "span"], ["cues-toggle", "input"],
        ["chip-opaque", "label"], ["label-opaque", "span"], ["opaque-toggle", "input"],
        ["chip-fillet", "label"], ["label-fillet", "span"], ["fillet-toggle", "input"],
        ["chip-hubpillars", "label"], ["label-hubpillars", "span"], ["hub-pillars-toggle", "input"],
        ["chip-anonymize", "label"], ["label-anonymize", "span"], ["anonymize-toggle", "input"],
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
    for (const [id, tag] of idTags) elements.set(id, makeEl(tag, { id }));

    elements.get("spacing").value = "1";
    elements.get("expand").value = "1.0";
    elements.get("theme-mode").value = "light";
    elements.get("theme-mode").options = [makeEl("option"), makeEl("option")];
    elements.get("lang-mode").value = "ja";
    elements.get("lang-mode").options = [makeEl("option"), makeEl("option")];
    elements.get("framing-mode").value = "full";
    elements.get("framing-mode").options = [makeEl("option"), makeEl("option")];
    elements.get("ab-preset-dataset").value = "dblp_tvcg";
    elements.get("ab-preset-dataset").options = [makeEl("option", { value: "dblp_tvcg" }), makeEl("option", { value: "marseille_fixed" })];
    elements.get("cues-toggle").checked = true;
    elements.get("hub-pillars-toggle").checked = true;
    elements.get("mental-hints-toggle").checked = true;

    for (const sId of ["style-a", "style-b"]) {
        const sel = elements.get(sId);
        sel.value = "fill";
        sel.options = [makeEl("option"), makeEl("option"), makeEl("option")];
    }
    elements.get("global-style")._modeBtns = ["fill", "outline", "focus"].map((m) => {
        const b = makeEl("button", { dataset: { style: m } });
        return b;
    });
    const btnA = elements.get("mode-btn-a"); btnA.dataset.cooptMode = "mode_a";
    const btnB = elements.get("mode-btn-b"); btnB.dataset.cooptMode = "mode_b";
    const btnC = elements.get("mode-btn-compare"); btnC.dataset.cooptMode = "compare_ab";
    elements.get("coopt-mode-group")._cooptBtns = [btnA, btnB, btnC];

    elements.get("elevation-presets")._presetBtns = [35, 60, 75, 90].map((d) => makeEl("button", { dataset: { el: String(d) } }));
    elements.get("azimuth-presets")._presetBtns = [45, 135, 225, 315].map((d) => makeEl("button", { dataset: { az: String(d) } }));

    for (const slot of ["a", "b"]) {
        const pane = elements.get("pane-" + slot);
        pane.children.push(
            makeEl("span", { className: "pane-name" }),
            makeEl("span", { className: "dataset" }),
            makeEl("p", { className: "counts" }),
            makeEl("span", { className: "pane-style-label" }),
            makeEl("div", { className: "stage", clientWidth: 1000, clientHeight: 600 }),
            makeEl("figcaption", { className: "overview-caption" }),
            makeEl("canvas", { className: "overview", clientWidth: 220, clientHeight: 100 }),
            makeEl("h3", { className: "legend-degree-title" }),
            makeEl("span", { className: "legend-degree-scale" }),
            makeEl("span", { className: "legend-focus" }),
            makeEl("span", { className: "legend-ctx" }),
            makeEl("span", { className: "legend-socket" }),
        );
        pane.hidden = slot === "b";
    }

    const THREE = makeThreeMock();
    class OrbitControls {
        constructor(cam) { this.camera = cam; this.target = new THREE.Vector3(); }
        addEventListener() {}
        update() {}
    }

    const mockPayloads = new Map([
        ["/results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_a_mu_mid/layout.json", dblpA],
        ["/results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_b_free_25d/layout.json", dblpB],
        ["/layered_hypergraph.json", dblpA],
        ["/secret_a.json", secretFixture],
        ["/secret_b.json", secretB],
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
        .replace(auditSeam, `    globalThis.__audit = { views, state, loadURL, applyLanguage, computeABComparison };\n${auditSeam}`)
        .replace(/launch\(\)\.catch\([\s\S]*?\}\);/, "");

    globalThis.__testDeps = { THREE, OrbitControls };
    const modUrl = "data:text/javascript;base64," + Buffer.from(transformed + `\n// run=${++runSeq}\nawait launch();\n`, "utf8").toString("base64");
    try {
        await import(modUrl);
    } catch (e) {
        console.error("IMPORT_ERR:", e?.name, e?.message, e?.stack?.split("\n").slice(0, 6).join("\n"));
        throw e;
    }
    await new Promise((r) => setTimeout(r, 20));
    return { elements, audit: globalThis.__audit };
}

// 1. ?mode=mode_a
{
    const { elements, audit } = await runScenario("?mode=mode_a");
    assert.equal(audit.state().cooptMode, "mode_a");
    assert.equal(elements.get("mode-btn-a").getAttribute("aria-pressed"), "true");
    assert.equal(elements.get("mode-btn-b").getAttribute("aria-pressed"), "false");
    assert.equal(elements.get("mode-badge-a").hidden, false);
    assert.equal(elements.get("mode-badge-a").dataset.mode, "mode_a");
}

// 2. ?mode=mode_b
{
    const { elements, audit } = await runScenario("?mode=mode_b");
    assert.equal(audit.state().cooptMode, "mode_b");
    assert.equal(elements.get("mode-btn-b").getAttribute("aria-pressed"), "true");
    assert.equal(elements.get("mode-badge-a").dataset.mode, "mode_b");
}

// 3. ?mode=compare_ab&preset=dblp_tvcg&vertex=68&lang=en
{
    const { elements, audit } = await runScenario("?mode=compare_ab&preset=dblp_tvcg&vertex=68&lang=en");
    const st = audit.state();
    assert.equal(st.cooptMode, "compare_ab");
    assert.equal(elements.get("mode-btn-compare").getAttribute("aria-pressed"), "true");
    assert.equal(elements.get("pane-b").hidden, false);
    assert.equal(elements.get("mode-badge-a").dataset.mode, "mode_a");
    assert.equal(elements.get("mode-badge-b").dataset.mode, "mode_b");
    assert.equal(elements.get("mode-diff-panel").hidden, false);
    assert.equal(elements.get("focus-align-panel").hidden, false);

    // Check AB comparison metrics
    const ab = audit.computeABComparison(audit.views[0], audit.views[1]);
    assert.equal(ab.kA, 8);
    assert.equal(ab.kB, 9);
    assert.equal(ab.deltaK, 1);
    assert.ok(ab.dispMean > 0);
    assert.ok(ab.knnMean > 0 && ab.knnMean < 1);

    // Self-comparison sanity
    const selfAb = audit.computeABComparison(audit.views[0], audit.views[0]);
    assert.equal(selfAb.deltaK, 0);
    assert.equal(selfAb.deltaB, 0);
    assert.equal(selfAb.dispMean, 0);
    assert.equal(selfAb.knnMean, 1);

    // Check role compliance in cues (including mental-map displacement footprint)
    const allowed = new Set([
        "face_fill", "face_outline", "pillar_main", "pillar_sub", "pillar_halo",
        "socket", "node_sphere", "layer_plate", "layer_bracket", "footprint",
    ]);
    for (const v of audit.views) {
        for (const grp of [v.objects, v.highlight, v.cues]) {
            grp.traverse((obj) => {
                if (obj.isGroup || obj.isScene || obj.isLight) return;
                assert.ok(allowed.has(obj.userData?.role), `Invalid role: ${obj.userData?.role}`);
            });
        }
    }

    // Check zero Japanese strings under lang=en
    const jpRe = /[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff\uff00-\uffef]/;
    const walkText = (el, acc = []) => {
        if (!el) return acc;
        if (el.textContent) acc.push(el.textContent);
        if (el.attributes) {
            for (const k of ["aria-label", "title", "placeholder"]) {
                if (el.attributes[k]) acc.push(el.attributes[k]);
            }
        }
        if (el.options) for (const o of el.options) { if (o.textContent) acc.push(o.textContent); if (o.text) acc.push(o.text); }
        if (el.children) for (const c of el.children) walkText(c, acc);
        return acc;
    };
    const collected = [globalThis.document.title];
    for (const el of elements.values()) walkText(el, collected);
    const jpLeaks = collected.filter((s) => jpRe.test(s));
    assert.deepEqual(jpLeaks, [], `Japanese text leaked in lang=en Mode A/B UI: ${JSON.stringify(jpLeaks)}`);

    // Check focus edge alignment button tooltips, ellipsis label element, and highlight toggle
    const alignBtns = [];
    const collectButtons = (el) => {
        if (!el) return;
        if (el.className === "align-btn") alignBtns.push(el);
        if (el.children) for (const c of el.children) collectButtons(c);
    };
    collectButtons(elements.get("focus-align-panel"));
    assert.ok(alignBtns.length >= 1, "Focus alignment list must render edge buttons");
    for (const btn of alignBtns) {
        const lblText = btn.querySelector(".align-label-text");
        assert.equal(lblText.className, "align-label-text", "Alignment label text must use .align-label-text");
        assert.ok(lblText.textContent.length > 0, "Alignment label text must be non-empty");
        assert.equal(lblText.getAttribute("title"), lblText.textContent, "Label text title attribute must match full edge title");
        assert.equal(lblText.title, lblText.textContent, "Label text title property must match full edge title");
        const btnTitle = btn.getAttribute("title") || "";
        assert.ok(btnTitle.includes(lblText.textContent), "Button title tooltip must contain full edge title");
        assert.equal(btn.title, btnTitle, "Button title property must match title attribute");
    }
    alignBtns[0].dispatchEvent(new Event("click"));
    assert.notEqual(audit.state().highlightedEdgeId, null, "Clicking focus alignment button highlights edge");
}

// 4. ?anonymize=1 in compare_ab hides all secret tokens across diff & alignment panels (including tooltips)
{
    const { elements } = await runScenario("?a=/secret_a.json&b=/secret_b.json&mode=compare_ab&anonymize=1&vertex=1");
    const texts = [];
    const dump = (el) => {
        if (!el) return;
        if (el.textContent) texts.push(el.textContent);
        if (el.title) texts.push(el.title);
        if (el.attributes?.title) texts.push(el.attributes.title);
        if (el.children) for (const c of el.children) dump(c);
    };
    for (const el of elements.values()) dump(el);
    const joined = texts.join("\n");
    for (const tok of ["SecretAlphaNode", "SecretBetaNode", "SecretEdgeTen", "secret_a", "secret_b"]) {
        assert.ok(!joined.includes(tok), `Leaked token under anonymize=1: ${tok}`);
    }
    assert.ok(joined.includes("V_1"), "Anonymized vertex V_1 must appear");
    assert.ok(joined.includes("E_10"), "Anonymized edge E_10 must appear");
}

// 4b. Long paper title preserves full untruncated tooltip on focus alignment items
{
    const longTitle = "A Very Long Visualization Research Paper Title About Multi-Layer Hypergraph Co-Optimization With Mental-Map Preservation Across Dense Real-World Benchmarks (2026)";
    secretFixture.hyperedges[0].label = longTitle;
    secretB.hyperedges[0].label = longTitle;
    const { elements } = await runScenario("?a=/secret_a.json&b=/secret_b.json&mode=compare_ab&vertex=1");
    const alignBtns = [];
    const collectButtons = (el) => {
        if (!el) return;
        if (el.className === "align-btn") alignBtns.push(el);
        if (el.children) for (const c of el.children) collectButtons(c);
    };
    collectButtons(elements.get("focus-align-panel"));
    const matchBtn = alignBtns.find((b) => (b.getAttribute("title") || "").includes(longTitle));
    assert.ok(matchBtn, "Long edge title must be preserved verbatim in .align-btn title attribute");
    const lblText = matchBtn.querySelector(".align-label-text");
    assert.equal(lblText.getAttribute("title"), longTitle, "Long edge title must be preserved verbatim in .align-label-text title attribute");
}

    // 5. Interactive button switching (Mode A -> Mode B -> Compare A/B)
    {
        const { elements, audit } = await runScenario("?mode=mode_a&preset=dblp_tvcg");
        assert.equal(audit.state().cooptMode, "mode_a");
        assert.equal(elements.get("pane-b").hidden, true);
        elements.get("mode-btn-b").dispatchEvent(new Event("click"));
        await new Promise((r) => setTimeout(r, 20));
        assert.equal(audit.state().cooptMode, "mode_b");
        assert.equal(elements.get("mode-badge-a").dataset.mode, "mode_b");
        elements.get("mode-btn-compare").dispatchEvent(new Event("click"));
        await new Promise((r) => setTimeout(r, 20));
        assert.equal(audit.state().cooptMode, "compare_ab");
        assert.equal(elements.get("pane-b").hidden, false);
        assert.equal(elements.get("mode-diff-panel").hidden, false);
    }

console.log("MODE_AB_NODE_TESTS_OK");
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
            f"Node Mode A/B simulation failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )
        self.assertIn("MODE_AB_NODE_TESTS_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
