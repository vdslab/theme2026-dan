from __future__ import annotations

from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess
import unittest


ROOT = Path(__file__).resolve().parents[1]
HTML_PATH = ROOT / "viewer_visnotes.html"
JS_PATH = ROOT / "viewer_visnotes.js"


class _HtmlInspector(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.ids: list[str] = []
        self.id_set: set[str] = set()
        self.duplicate_ids: list[str] = []
        self.elements_by_id: dict[str, dict[str, str | None]] = {}
        self.zspacing_buttons: list[str] = []
        self.color_buttons: list[tuple[str, str | None]] = []
        self.external_attrs: list[tuple[str, str, str]] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attr_map = dict(attrs)
        elem_id = attr_map.get("id")
        if elem_id is not None:
            self.ids.append(elem_id)
            if elem_id in self.id_set:
                self.duplicate_ids.append(elem_id)
            self.id_set.add(elem_id)
            self.elements_by_id[elem_id] = attr_map
        if "data-zspacing" in attr_map and attr_map["data-zspacing"] is not None:
            self.zspacing_buttons.append(attr_map["data-zspacing"])
        if "data-color" in attr_map and attr_map["data-color"] is not None:
            self.color_buttons.append((attr_map["data-color"], attr_map.get("aria-pressed")))
        for key in ("src", "href"):
            val = attr_map.get(key)
            if val and (val.startswith("http://") or val.startswith("https://") or val.startswith("//")):
                self.external_attrs.append((tag, key, val))


def _check_js_delimiter_balance(source: str) -> tuple[bool, str]:
    """Static lexer checking balanced (), {}, [] while respecting comments, strings, and regexes."""
    pairs = {"(": ")", "{": "}", "[": "]"}
    closing = {")": "(", "}": "{", "]": "["}
    stack: list[tuple[str, int]] = []
    i = 0
    n = len(source)
    line = 1
    prev_sig = ""

    while i < n:
        ch = source[i]
        nxt = source[i + 1] if i + 1 < n else ""

        if ch == "\n":
            line += 1
            i += 1
            continue

        # Line comment
        if ch == "/" and nxt == "/":
            i += 2
            while i < n and source[i] != "\n":
                i += 1
            continue

        # Block comment
        if ch == "/" and nxt == "*":
            i += 2
            while i + 1 < n and not (source[i] == "*" and source[i + 1] == "/"):
                if source[i] == "\n":
                    line += 1
                i += 1
            if i + 1 >= n:
                return False, f"Unterminated block comment near line {line}"
            i += 2
            continue

        # String or template literal
        if ch in ("'", '"', "`"):
            quote = ch
            start_line = line
            i += 1
            while i < n:
                c = source[i]
                if c == "\\":
                    i += 2
                    continue
                if c == "\n":
                    line += 1
                if c == quote:
                    i += 1
                    break
                i += 1
            else:
                return False, f"Unterminated {quote} string starting at line {start_line}"
            prev_sig = "STR"
            continue

        # Regex literal heuristic (after operators/delimiters where division cannot occur)
        if ch == "/" and prev_sig in ("", "(", "[", "{", ",", ";", ":", "=", "!", "?", "&", "|", "^", "~", "+", "-", "*"):
            start_line = line
            i += 1
            in_class = False
            while i < n:
                c = source[i]
                if c == "\\":
                    i += 2
                    continue
                if c == "\n":
                    return False, f"Unterminated regex literal at line {start_line}"
                if c == "[":
                    in_class = True
                elif c == "]":
                    in_class = False
                elif c == "/" and not in_class:
                    i += 1
                    while i < n and source[i].isalpha():
                        i += 1
                    break
                i += 1
            prev_sig = "REG"
            continue

        if ch in pairs:
            stack.append((ch, line))
            prev_sig = ch
            i += 1
            continue

        if ch in closing:
            if not stack or stack[-1][0] != closing[ch]:
                top = stack[-1] if stack else None
                return False, f"Mismatched '{ch}' at line {line} (stack top={top})"
            stack.pop()
            prev_sig = ch
            i += 1
            continue

        if not ch.isspace():
            prev_sig = ch
        i += 1

    if stack:
        return False, f"Unclosed delimiters remaining: {stack[:5]}"
    return True, "ok"


class TestViewerAdaptiveZ(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.html_text = HTML_PATH.read_text(encoding="utf-8")
        cls.js_text = JS_PATH.read_text(encoding="utf-8")
        cls.inspector = _HtmlInspector()
        cls.inspector.feed(cls.html_text)

    def test_html_has_no_duplicate_ids(self) -> None:
        self.assertEqual(
            self.inspector.duplicate_ids,
            [],
            f"Duplicate DOM IDs found in viewer_visnotes.html: {self.inspector.duplicate_ids}",
        )

    def test_html_js_dom_id_integrity(self) -> None:
        static_ref_patterns = (
            r'\bbyId\(\s*"([^"]+)"\s*\)',
            r'\bsetText\(\s*"([^"]+)"\s*,',
            r'\bsetAttr\(\s*"([^"]+)"\s*,',
        )
        referenced: set[str] = set()
        for pattern in static_ref_patterns:
            referenced.update(re.findall(pattern, self.js_text))

        # Dynamic slot IDs constructed via "pane-" + slot and "file-" + slot
        referenced.update({"pane-a", "pane-b", "file-a", "file-b"})

        missing = sorted(dom_id for dom_id in referenced if dom_id not in self.inspector.id_set)
        self.assertEqual(
            missing,
            [],
            f"viewer_visnotes.js references DOM IDs missing from viewer_visnotes.html: {missing}",
        )

    def test_adaptive_z_ui_controls_present_in_layers_section(self) -> None:
        layers_match = re.search(
            r'<section[^>]*aria-labelledby="layers-title"[^>]*>(.*?)</section>',
            self.html_text,
            flags=re.DOTALL,
        )
        self.assertIsNotNone(layers_match, "Layers section not found in viewer_visnotes.html")
        layers_html = layers_match.group(1)

        for required_id in ("label-zspacing", "zspacing-mode", "compare-zspacing", "zspacing-info"):
            self.assertIn(f'id="{required_id}"', layers_html)
        self.assertEqual(self.inspector.zspacing_buttons, ["uniform", "adaptive"])

    def test_offline_zero_external_cdn(self) -> None:
        self.assertEqual(self.inspector.external_attrs, [])

        forbidden_substrings = (
            "http://",
            "https://",
            "unpkg.com",
            "jsdelivr.net",
            "cdnjs.cloudflare.com",
            "fonts.googleapis.com",
            "fonts.gstatic.com",
            "esm.sh",
            "skypack.dev",
        )
        for filename, content in (("viewer_visnotes.html", self.html_text), ("viewer_visnotes.js", self.js_text)):
            lower = content.lower()
            for token in forbidden_substrings:
                self.assertNotIn(token, lower, f"External reference '{token}' found in {filename}")

        self.assertIn('"three": "./vendor/three/build/three.module.js"', self.html_text)
        self.assertIn('"three/addons/": "./vendor/three/examples/jsm/"', self.html_text)

    def test_existing_features_preserved(self) -> None:
        for marker in (
            "computeOneHopEdges",
            "compareIncidentEdges",
            "makePierceRingGeometry",
            "piercedEntries",
            "activeSliceBounds",
            "focusBand",
            "syncCamera",
            "drawOverview",
            "this.scene.add(this.objects, this.highlight, this.cues)",
        ):
            self.assertIn(marker, self.js_text, f"Existing feature marker missing: {marker}")

        for html_id in (
            "global-style",
            "pierce-toggle",
            "zghost-toggle",
            "expand",
            "pane-a",
            "pane-b",
        ):
            self.assertIn(html_id, self.inspector.id_set, f"Existing HTML control missing: {html_id}")

    def test_uniform_blue_polygon_palette_no_multicolor(self) -> None:
        # Multi-color Okabe-Ito palette must remain completely removed.
        for forbidden in ("OKABE_ITO", "Okabe-Ito"):
            self.assertNotIn(forbidden, self.html_text, f"Multi-color artifact '{forbidden}' found in viewer_visnotes.html")
            self.assertNotIn(forbidden, self.js_text, f"Multi-color artifact '{forbidden}' found in viewer_visnotes.js")

        # Default .gradient rule (mono_blue) must remain solid uniform blue, not a rainbow degree gradient.
        grad_rule = re.search(r'\.gradient\s*\{([^}]*)\}', self.html_text)
        self.assertIsNotNone(grad_rule, "Default .gradient CSS rule missing")
        self.assertNotIn("linear-gradient", grad_rule.group(1))
        self.assertIn("#3b82f6", grad_rule.group(1))

        # Legend copy in HTML (Rev. 4 default layer_multi) and JS I18N (ja/en) must remain consistent.
        self.assertIn("層別ソフト多色（下層 → 上層）", self.html_text)
        self.assertIn("Focus 辺（層別ソフト多色・濃色輪郭）", self.html_text)
        self.assertIn("Context 辺（淡青）", self.html_text)
        self.assertIn("ポリゴン面（統一青）", self.js_text)
        self.assertIn("Focus 辺（統一青・濃青輪郭）", self.js_text)
        self.assertIn("Polygon faces (uniform blue)", self.js_text)
        self.assertIn("Focus edges (uniform blue)", self.js_text)
        self.assertIn("Context edges (pale blue)", self.js_text)

        # Theme definitions must specify single-blue polygon tokens and no multi-color palette array.
        for token in ("polygonFill:", "polygonOutline:", "focusFill:", "focusOutline:", "contextFill:", "context:"):
            self.assertIn(token, self.js_text, f"Uniform blue theme token missing: {token}")
        self.assertNotIn("palette:", self.js_text, "Legacy multi-color palette array should be removed from THEMES")

    def test_layer_multi_and_dispghost_ui_controls_present(self) -> None:
        for req_id in (
            "label-color-mode",
            "color-mode",
            "chip-pillars",
            "pillars-toggle",
            "label-pillars",
            "chip-fillet",
            "fillet-toggle",
            "label-fillet",
            "chip-dispghost",
            "dispghost-toggle",
            "label-dispghost",
        ):
            self.assertIn(req_id, self.inspector.id_set, f"Required UI control missing: {req_id}")
        self.assertEqual(
            self.inspector.color_buttons,
            [("layer_multi", "true"), ("mono_blue", "false")],
            "Color mode buttons must default to layer_multi pressed and offer mono_blue toggle",
        )
        self.assertIn("checked", self.inspector.elements_by_id["pillars-toggle"])
        self.assertIn("checked", self.inspector.elements_by_id["fillet-toggle"])
        for marker in (
            "LAYER_MULTI_STOPS",
            "FILLET_RATIO = 0.14",
            "OBLIQUE_TILT_THRESHOLD_DEG = 1.0",
            "function computeSharedPillarOpacity(",
            "function parseLayerNodeCoords(",
            "function nodeXYAtLayer(",
            "function applyUnitZQuaternion(",
            "function polygonSignedArea2D(",
            "function filletPolygonRing2D(",
            "function layerColorNormalizedT(",
            "function sampleLayerMultiColor(",
            "function parseInitialXY(",
            "isNarrowZSliceBand(",
            "buildObliqueCylinderSegments(",
            "buildSharedVertexPillars(",
            "buildZSlicePillars(",
            "buildDisplacementGhosts(",
            "detailObliqueStats:",
            'params.get("color")',
            'params.get("dispghost")',
            'params.get("fillet")',
            'params.get("pillars")',
        ):
            self.assertIn(marker, self.js_text, f"Missing Rev. 5 viewer symbol: {marker}")

    def test_adaptive_z_symbols_and_z_axis_tracking(self) -> None:
        for symbol in (
            "function parseLayerHeights(",
            "function parseZSpacing(",
            "function interpolateLayerHeight(",
            "function computeDeltaHRange(",
            "effectiveZSpacingMode(",
            "baseHeight(",
            "heightToZ(",
            "payload.layer_heights",
            "payload.z_spacing",
            "zSpacingMode:",
            "zSpacingModeOverride",
            "startAdaptiveCompare",
        ):
            self.assertIn(symbol, self.js_text, f"Required Adaptive Z symbol missing: {symbol}")

    def test_js_static_delimiter_balance(self) -> None:
        ok, msg = _check_js_delimiter_balance(self.js_text)
        self.assertTrue(ok, f"JS delimiter balance check failed: {msg}")

    def test_node_syntax_check_if_available(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")
        proc = subprocess.run(
            [node, "--check", str(JS_PATH)],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"node --check failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_backward_compat_and_height_to_z_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + """

const baseNodes = [
    { id: 0, x: 0, y: 0, label: "v0" },
    { id: 1, x: 1, y: 0, label: "v1" },
    { id: 2, x: 1, y: 1, label: "v2" },
    { id: 3, x: 0, y: 1, label: "v3" },
];
const baseEdges = [
    { id: 0, nodes: [0, 1, 2], layer: 0 },
    { id: 1, nodes: [1, 2, 3], layer: 1 },
    { id: 2, nodes: [0, 2, 3], layer: 2 },
    { id: 3, nodes: [0, 1, 3], layer: 3 },
];

// 1. Legacy JSON without layer_heights or z_spacing -> uniform fallback.
const legacy = dataset({ nodes: baseNodes, hyperedges: baseEdges });
assert.equal(legacy.layerHeights, null);
assert.equal(legacy.hasAdaptiveHeights, false);
assert.equal(legacy.isNonUniformHeights, false);
assert.equal(legacy.zSpacing, null);

const viewLegacy = Object.create(View.prototype);
viewLegacy.data = legacy;
viewLegacy.state = { step: 0.1, expand: 1.0, zSpacingMode: "adaptive" };
viewLegacy.focusBand = null;
viewLegacy.zSpacingModeOverride = null;
assert.equal(viewLegacy.effectiveZSpacingMode(), "uniform");
assert.ok(Math.abs(viewLegacy.heightToZ(2) - 0.2) < 1e-12);

// 2. Invalid layer_heights arrays -> graceful fallback without throwing.
const badHeights = [
    null,
    "bad",
    {},
    [],
    [0],
    [0, 1],                  // shorter than K=4
    [0, 2, 1, 3],            // non-monotonic
    [0, 1, 1, 3],            // duplicate / non-strictly increasing
    [0, Number.NaN, 2, 3],   // NaN
    [0, null, 2, 3],         // non-number
    [0, "1", 2, 3],          // string element
    [1, 2, 3, 4],            // h_0 != 0
];
for (const invalid of badHeights) {
    const parsed = dataset({ nodes: baseNodes, hyperedges: baseEdges, layer_heights: invalid });
    assert.equal(parsed.layerHeights, null, `Expected fallback for ${JSON.stringify(invalid)}`);
    assert.equal(parsed.hasAdaptiveHeights, false);
}

// 3. Valid adaptive JSON with layer_heights + z_spacing diagnostics.
const adaptivePayload = {
    nodes: baseNodes,
    hyperedges: baseEdges,
    layer_heights: [0, 0.5, 2.0, 3.0],
    z_spacing: {
        mode: "adaptive",
        delta_h: [0.5, 1.5, 1.0],
        congestion: [0.2, 0.9, 0.4],
        pillars: [1, 4, 2],
    },
};
const adaptive = dataset(adaptivePayload);
assert.deepEqual(adaptive.layerHeights, [0, 0.5, 2.0, 3.0]);
assert.equal(adaptive.hasAdaptiveHeights, true);
assert.equal(adaptive.isNonUniformHeights, true);
assert.equal(adaptive.zSpacing.mode, "adaptive");
assert.deepEqual(adaptive.zSpacing.delta_h, [0.5, 1.5, 1.0]);
assert.deepEqual(adaptive.zSpacing.congestion, [0.2, 0.9, 0.4]);
assert.deepEqual(adaptive.zSpacing.pillars, [1, 4, 2]);
assert.deepEqual(computeDeltaHRange(adaptive), { minDh: 0.5, maxDh: 1.5 });

// 4. heightToZ(): adaptive lookup, fractional linear interpolation, safe clamping.
const viewA = Object.create(View.prototype);
viewA.data = adaptive;
viewA.state = { step: 0.1, expand: 1.0, zSpacingMode: "adaptive" };
viewA.focusBand = null;
viewA.zSpacingModeOverride = null;
assert.equal(viewA.effectiveZSpacingMode(), "adaptive");
assert.ok(Math.abs(viewA.heightToZ(0) - 0.0) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(1) - 0.05) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(1.5) - 0.125) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(2) - 0.2) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(3) - 0.3) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(-0.5) - 0.0) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(9.0) - 0.3) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(Number.NaN) - 0.0) < 1e-12);

// 5. Continuous composition with focusBand Accordion expansion (expand = 2.0).
viewA.focusBand = { minH: 1, maxH: 2 };
viewA.state = { step: 0.1, expand: 2.0, zSpacingMode: "adaptive" };
assert.ok(Math.abs(viewA.heightToZ(0) - 0.0) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(1) - 0.05) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(1.5) - 0.20) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(2) - 0.35) < 1e-12);
assert.ok(Math.abs(viewA.heightToZ(3) - 0.45) < 1e-12);
// Boundary continuity around minH=1 and maxH=2.
const eps = 1e-6;
assert.ok(Math.abs(viewA.heightToZ(1 - eps) - viewA.heightToZ(1 + eps)) < 1e-5);
assert.ok(Math.abs(viewA.heightToZ(2 - eps) - viewA.heightToZ(2 + eps)) < 1e-5);

// 6. Toggle to uniform mode + 2-pane override (A=uniform, B=adaptive).
viewA.state = { step: 0.1, expand: 1.0, zSpacingMode: "uniform" };
viewA.focusBand = null;
assert.equal(viewA.effectiveZSpacingMode(), "uniform");
assert.ok(Math.abs(viewA.heightToZ(1) - 0.1) < 1e-12);

const viewB = Object.create(View.prototype);
viewB.data = adaptive;
viewB.state = { step: 0.1, expand: 1.0, zSpacingMode: "adaptive" };
viewB.focusBand = null;
viewA.state = viewB.state;
viewA.zSpacingModeOverride = "uniform";
viewB.zSpacingModeOverride = "adaptive";
assert.equal(viewA.effectiveZSpacingMode(), "uniform");
assert.equal(viewB.effectiveZSpacingMode(), "adaptive");
assert.ok(Math.abs(viewA.heightToZ(1) - 0.1) < 1e-12);
assert.ok(Math.abs(viewB.heightToZ(1) - 0.05) < 1e-12);

// 7. Non-zero minLevel dataset alignment.
const shiftedEdges = baseEdges.map((e) => ({ ...e, layer: e.layer + 1 }));
const shifted = dataset({
    nodes: baseNodes,
    hyperedges: shiftedEdges,
    layer_heights: [0, 0.4, 1.2, 2.5, 4.0],
});
assert.equal(shifted.hasAdaptiveHeights, true);
assert.ok(Math.abs(shifted.layerHeights[0] - 0.0) < 1e-12);
assert.ok(Math.abs(shifted.layerHeights[1] - 0.8) < 1e-12);
assert.ok(Math.abs(shifted.layerHeights[2] - 2.1) < 1e-12);
assert.ok(Math.abs(shifted.layerHeights[3] - 3.6) < 1e-12);

// 8. Fixed-step WYSIWYG z_spacing.z_step_ratio and k_ref parsing (both adaptive & uniform-only layouts).
const fixedStepAdaptive = dataset({
    nodes: baseNodes,
    hyperedges: baseEdges,
    layer_heights: [0, 0.5, 1.5, 3.0],
    z_spacing: {
        mode: "adaptive",
        delta_h: [0.5, 1.0, 1.5],
        z_step_ratio: 0.022727272727272728,
        k_ref: 34,
    },
});
assert.ok(Math.abs(fixedStepAdaptive.zSpacing.z_step_ratio - (0.75 / 33)) < 1e-12);
assert.equal(fixedStepAdaptive.zSpacing.k_ref, 34);

const fixedStepUniform = dataset({
    nodes: baseNodes,
    hyperedges: baseEdges,
    z_spacing: {
        mode: "uniform",
        z_step_ratio: 0.05333333333333333,
        k_ref: 10,
    },
});
assert.equal(fixedStepUniform.hasAdaptiveHeights, false);
assert.ok(fixedStepUniform.zSpacing !== null);
assert.equal(fixedStepUniform.zSpacing.mode, "uniform");
assert.ok(Math.abs(fixedStepUniform.zSpacing.z_step_ratio - (0.48 / 9)) < 1e-12);
assert.equal(fixedStepUniform.zSpacing.k_ref, 10);
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime Adaptive Z harness failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_uniform_blue_polygons_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + """

function assertPureBlueHex(hex, label) {
    assert.match(hex, /^#[0-9a-f]{6}$/i, `${label} must be a 6-digit hex color, got ${hex}`);
    const r = Number.parseInt(hex.slice(1, 3), 16) / 255;
    const g = Number.parseInt(hex.slice(3, 5), 16) / 255;
    const b = Number.parseInt(hex.slice(5, 7), 16) / 255;
    assert.ok(b > g && b > r, `${label} (${hex}) must be blue-dominant (B > G and B > R)`);
    const max = Math.max(r, g, b);
    const min = Math.min(r, g, b);
    const d = max - min;
    assert.ok(d > 0.05, `${label} (${hex}) must have chromatic blue saturation`);
    let hue = 0;
    if (max === b) hue = ((r - g) / d + 4) * 60;
    else if (max === g) hue = ((b - r) / d + 2) * 60;
    else hue = (((g - b) / d) % 6) * 60;
    if (hue < 0) hue += 360;
    assert.ok(hue >= 200 && hue <= 235, `${label} (${hex}) hue ${hue.toFixed(1)} deg outside single-hue blue [200, 235]`);
}

// 1. Every polygon-related theme color across light & dark themes must be strictly single-hue blue.
const polygonThemeKeys = [
    "polygonFill",
    "polygonOutline",
    "focusFill",
    "focusOutline",
    "contextFill",
    "context",
    "pierceEdge",
    "cueFootprint",
    "overviewContext",
    "overviewIdle",
];
for (const themeName of ["light", "dark"]) {
    const theme = THEMES[themeName];
    assert.equal("palette" in theme, false, `${themeName} theme must not expose a multi-color palette`);
    for (const key of polygonThemeKeys) {
        assertPureBlueHex(theme[key], `THEMES.${themeName}.${key}`);
    }
}

// 2. Runtime View.rebuild() + View.prepare() check with mock THREE across idle, Focus, Context, Pierced, Ghost.
class MockColor {
    constructor(v = 0xffffff) { this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
    getHexString() {
        const toByte = (x) => Math.round(Math.min(1, Math.max(0, x)) * 255).toString(16).padStart(2, "0");
        return "#" + toByte(this.r) + toByte(this.g) + toByte(this.b);
    }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockAttr {
    constructor(arr, itemSize) { this.array = arr; this.itemSize = itemSize; this.needsUpdate = false; }
    setXYZ(i, x, y, z) { this.array[i * 3] = x; this.array[i * 3 + 1] = y; this.array[i * 3 + 2] = z; }
}
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    getAttribute(name) { return this.attrs.get(name); }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) {
        this.color = new MockColor(opts.color ?? 0xffffff);
        this.emissive = opts.emissive !== undefined ? new MockColor(opts.emissive) : null;
        this.opacity = opts.opacity ?? 1;
        this.transparent = opts.transparent ?? false;
        this.depthWrite = opts.depthWrite ?? true;
        this.depthTest = opts.depthTest ?? true;
    }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    LineSegments: MockObject,
    Points: MockObject,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: {
        area(pts) {
            let sum = 0;
            for (let i = 0; i < pts.length; i++) {
                const a = pts[i];
                const b = pts[(i + 1) % pts.length];
                sum += a.x * b.y - b.x * a.y;
            }
            return sum / 2;
        },
        triangulateShape(pts) {
            const tris = [];
            for (let i = 1; i < pts.length - 1; i++) tris.push([0, i, i + 1]);
            return tris;
        },
    },
};

// Include JSON-attached multi-color hints & varied cardinalities to verify they never leak into polygon colors.
const payload = {
    nodes: [
        { id: 0, x: 0.5, y: 0.5, label: "hub" },
        { id: 1, x: 0.0, y: 0.0, label: "v1" },
        { id: 2, x: 1.0, y: 0.0, label: "v2" },
        { id: 3, x: 1.0, y: 1.0, label: "v3" },
        { id: 4, x: 0.0, y: 1.0, label: "v4" },
        { id: 5, x: 1.6, y: 0.5, label: "v5" },
    ],
    hyperedges: [
        { id: 0, nodes: [0, 1, 2], layer: 0, color: "#ff0000" },
        { id: 1, nodes: [1, 2, 3, 4], layer: 1, color: "#ff8800" },     // pierced by hub pillar (0->2)
        { id: 2, nodes: [0, 2, 3], layer: 2, color: "#00aa44" },
        { id: 3, nodes: [2, 3, 5], layer: 2, color: "#9900cc" },        // context edge
        { id: 4, nodes: [0, 3, 4], layer: 3, color: "#eedd00" },        // focus edge (also tested as ghost)
    ],
    layer_heights: [0, 0.7, 2.1, 3.0],
};

const parsed = dataset(payload);
const bnd = boundsOf([parsed]);

for (const themeName of ["light", "dark"]) {
    const theme = THEMES[themeName];
    const view = Object.create(View.prototype);
    view.THREE = MockTHREE;
    view.slot = "a";
    view.styleMode = "fill";
    view.objects = new MockGroup();
    view.focusGroup = new MockGroup();
    view.highlight = new MockGroup();
    view.cues = new MockGroup();
    view.lights = {};
    view.renderer = { setClearColor() {} };
    view.camera = { zoom: 1 };
    view.element = { hidden: false, querySelector: () => ({ textContent: "", hidden: false }) };
    view.zSpacingModeOverride = null;
    view.data = parsed;
    view.rebuild(bnd, themeName, false);

    // A. Idle (no vertex selected): ALL polygons share the exact same uniform blue fill & outline.
    view.prepare({
        selected: null,
        low: 0,
        high: 3,
        step: 0.1,
        expand: 1.0,
        theme: themeName,
        lang: "ja",
        framing: "full",
        xray: false,
        cues: false,
        opaque: false,
        fillet: false,
        hubPillars: false,
        anonymize: false,
        pierce: true,
        zghost: false,
        colorMode: "mono_blue",
        zSpacingMode: "adaptive",
    });

    const idleFills = new Set();
    const idleOutlines = new Set();
    for (const entry of view.entries) {
        for (const obj of entry.objects) {
            const hex = obj.material.color.getHexString();
            assertPureBlueHex(hex, `idle ${themeName} edge=${entry.edge.id} part=${obj.userData.facePart}`);
            if (obj.userData.facePart === "fill") idleFills.add(hex);
            if (obj.userData.facePart === "boundary") idleOutlines.add(hex);
        }
    }
    assert.deepEqual(Array.from(idleFills), [theme.polygonFill.toLowerCase()]);
    assert.deepEqual(Array.from(idleOutlines), [theme.polygonOutline.toLowerCase()]);

    // B. Focus + Context + Pierced + Ghost (vertex 0 selected, Z-slice [0, 2] with zghost=true).
    const hubKey = parsed.nodes.get(0).key;
    view.prepare({
        selected: hubKey,
        low: 0,
        high: 2,
        step: 0.1,
        expand: 1.0,
        theme: themeName,
        lang: "ja",
        framing: "full",
        xray: false,
        cues: false,
        opaque: false,
        fillet: false,
        hubPillars: false,
        anonymize: false,
        pierce: true,
        zghost: true,
        colorMode: "mono_blue",
        zSpacingMode: "adaptive",
    });

    const focusFills = new Set();
    const focusOutlines = new Set();
    const contextFills = new Set();
    const contextOutlines = new Set();
    const piercedFills = new Set();
    const piercedOutlines = new Set();
    for (const entry of view.entries) {
        const eid = entry.edge.id;
        for (const obj of entry.objects) {
            const hex = obj.material.color.getHexString();
            assertPureBlueHex(hex, `selected ${themeName} edge=${eid} part=${obj.userData.facePart}`);
            if (obj.userData.isFocus) {
                if (obj.userData.facePart === "fill") focusFills.add(hex);
                if (obj.userData.facePart === "boundary") focusOutlines.add(hex);
            } else if (eid === 1) {
                if (obj.userData.facePart === "fill") piercedFills.add(hex);
                if (obj.userData.facePart === "boundary") piercedOutlines.add(hex);
            } else {
                if (obj.userData.facePart === "fill") contextFills.add(hex);
                if (obj.userData.facePart === "boundary") contextOutlines.add(hex);
            }
        }
    }
    assert.deepEqual(Array.from(focusFills), [theme.focusFill.toLowerCase()]);
    assert.deepEqual(Array.from(focusOutlines), [theme.focusOutline.toLowerCase()]);
    assert.deepEqual(Array.from(contextFills), [theme.contextFill.toLowerCase()]);
    assert.deepEqual(Array.from(contextOutlines), [theme.context.toLowerCase()]);
    assert.deepEqual(Array.from(piercedFills), [theme.contextFill.toLowerCase()]);
    assert.deepEqual(Array.from(piercedOutlines), [theme.pierceEdge.toLowerCase()]);
    // Non-polygon annotations (pillar & pierce warning ring) remain active.
    assert.ok(view.pillarSegments.length > 0, "Selected vertex pillar must remain active");
    assert.equal(view.pierceRingMeshes.length, 2, "Pierce warning ring annotation must remain active");
}
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime uniform-blue polygon test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_layer_multi_and_zslice_renorm_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + """

// 1. Direct unit checks for layerColorNormalizedT and sampleLayerMultiColor.
assert.ok(Math.abs(layerColorNormalizedT(0, 9) - 0.0) < 1e-12);
assert.ok(Math.abs(layerColorNormalizedT(9, 9) - 1.0) < 1e-12);
assert.ok(Math.abs(layerColorNormalizedT(4, 9, { low: 4, high: 8 }) - 0.0) < 1e-12);
assert.ok(Math.abs(layerColorNormalizedT(6, 9, { low: 4, high: 8 }) - 0.5) < 1e-12);
assert.ok(Math.abs(layerColorNormalizedT(8, 9, { low: 4, high: 8 }) - 1.0) < 1e-12);
assert.ok(Math.abs(layerColorNormalizedT(0, 0) - 0.5) < 1e-12);

const lowLight = sampleLayerMultiColor(0.0, "light");
const highLight = sampleLayerMultiColor(1.0, "light");
assert.equal(lowLight.fill, "#0d9488");
assert.equal(highLight.fill, "#d97706");
assert.notEqual(lowLight.fill, lowLight.outline);
assert.notEqual(highLight.fill, highLight.outline);
const lowDark = sampleLayerMultiColor(0.0, "dark");
assert.equal(lowDark.fill, "#0d9488");
assert.notEqual(lowDark.outline, lowLight.outline);

// 2. Runtime View.prepare() toggle between mono_blue and layer_multi + Z-slice renormalization.
class MockColor {
    constructor(v = 0xffffff) { this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
    getHexString() {
        const toByte = (x) => Math.round(Math.min(1, Math.max(0, x)) * 255).toString(16).padStart(2, "0");
        return "#" + toByte(this.r) + toByte(this.g) + toByte(this.b);
    }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockAttr {
    constructor(arr, itemSize) { this.array = arr; this.itemSize = itemSize; this.needsUpdate = false; }
    setXYZ(i, x, y, z) { this.array[i * 3] = x; this.array[i * 3 + 1] = y; this.array[i * 3 + 2] = z; }
}
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    getAttribute(name) { return this.attrs.get(name); }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) {
        this.color = new MockColor(opts.color ?? 0xffffff);
        this.emissive = opts.emissive !== undefined ? new MockColor(opts.emissive) : null;
        this.opacity = opts.opacity ?? 1;
        this.transparent = opts.transparent ?? false;
        this.depthWrite = opts.depthWrite ?? true;
    }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    LineSegments: MockObject,
    Points: MockObject,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: {
        area(pts) {
            let sum = 0;
            for (let i = 0; i < pts.length; i++) {
                const a = pts[i];
                const b = pts[(i + 1) % pts.length];
                sum += a.x * b.y - b.x * a.y;
            }
            return sum / 2;
        },
        triangulateShape(pts) {
            const tris = [];
            for (let i = 1; i < pts.length - 1; i++) tris.push([0, i, i + 1]);
            return tris;
        },
    },
};

const payload = {
    nodes: [
        { id: 0, x: 0.0, y: 0.0 },
        { id: 1, x: 1.0, y: 0.0 },
        { id: 2, x: 1.0, y: 1.0 },
        { id: 3, x: 0.0, y: 1.0 },
        { id: 4, x: 1.8, y: 0.5 },
    ],
    hyperedges: [
        { id: 0, nodes: [0, 1, 2], layer: 0 },
        { id: 1, nodes: [0, 2, 3], layer: 1 },
        { id: 2, nodes: [0, 1, 3], layer: 2 },
        { id: 3, nodes: [1, 2, 4], layer: 3 },
    ],
};
const parsed = dataset(payload);
const bnd = boundsOf([parsed]);
const legendAttrs = new Map();
const makeEl = (sel) => ({
    textContent: "",
    hidden: false,
    setAttribute(k, v) { legendAttrs.set(sel + ":" + k, v); },
});
const view = Object.create(View.prototype);
view.THREE = MockTHREE;
view.slot = "a";
view.styleMode = "fill";
view.objects = new MockGroup();
view.focusGroup = new MockGroup();
view.highlight = new MockGroup();
view.cues = new MockGroup();
view.lights = {};
view.renderer = { setClearColor() {} };
view.camera = { zoom: 1 };
view.element = { hidden: false, querySelector: (sel) => makeEl(sel) };
view.zSpacingModeOverride = null;
view.data = parsed;
view.rebuild(bnd, "light", false);

const fillHexByEdge = () => {
    const out = new Map();
    for (const entry of view.entries) {
        const fillObj = entry.objects.find((o) => o.userData.facePart === "fill");
        out.set(entry.edge.id, fillObj.material.color.getHexString());
    }
    return out;
};

const baseState = {
    selected: null,
    low: 0,
    high: 3,
    step: 0.1,
    expand: 1.0,
    theme: "light",
    lang: "ja",
    framing: "full",
    xray: false,
    cues: false,
    opaque: false,
    fillet: false,
    hubPillars: false,
    anonymize: false,
    pierce: true,
    zghost: false,
    dispGhost: false,
    colorMode: "layer_multi",
    zSpacingMode: "adaptive",
};

// Full-range layer_multi: layer 0 is teal (#0d9488), layer 3 is amber (#d97706).
view.prepare(baseState);
const fullMap = fillHexByEdge();
assert.equal(fullMap.get(0), "#0d9488");
assert.equal(fullMap.get(3), "#d97706");
assert.notEqual(fullMap.get(0), fullMap.get(1));
assert.notEqual(fullMap.get(1), fullMap.get(2));
assert.equal(legendAttrs.get(".gradient:data-color-mode"), "layer_multi");

// Z-slice [1, 2] renormalization: layer 1 maps to t=0 (#0d9488), layer 2 maps to t=1 (#d97706).
view.prepare({ ...baseState, low: 1, high: 2, zghost: true });
const sliceMap = fillHexByEdge();
assert.equal(sliceMap.get(1), "#0d9488");
assert.equal(sliceMap.get(2), "#d97706");
// Out-of-slice ghosts stay muted pale contextFill.
assert.equal(sliceMap.get(0), THEMES.light.contextFill.toLowerCase());
assert.equal(sliceMap.get(3), THEMES.light.contextFill.toLowerCase());

// Focus+Context in layer_multi: Focus edges use layer hues while Context edge stays calm contextFill.
const v0Key = parsed.nodes.get(0).key;
view.prepare({ ...baseState, selected: v0Key });
const focMap = fillHexByEdge();
assert.equal(focMap.get(0), "#0d9488");
assert.notEqual(focMap.get(0), focMap.get(2));
assert.equal(focMap.get(3), THEMES.light.contextFill.toLowerCase());

// Toggle back to mono_blue: restores uniform blue everywhere.
view.prepare({ ...baseState, colorMode: "mono_blue" });
const monoMap = fillHexByEdge();
for (let eid = 0; eid < 4; eid++) {
    assert.equal(monoMap.get(eid), THEMES.light.polygonFill.toLowerCase());
}
assert.equal(legendAttrs.get(".gradient:data-color-mode"), "mono_blue");
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime layer_multi test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_displacement_ghosts_and_backward_compat_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + """

const nodes = [
    { id: 0, x: 0.2, y: 0.0 },
    { id: 1, x: 1.0, y: 0.0 },
    { id: 2, x: 1.0, y: 1.0 },
];
const edges = [{ id: 0, nodes: [0, 1, 2], layer: 0 }];

// 1. Legacy JSON without initial XY -> auto-disabled, backward compatible.
const legacy = dataset({ nodes, hyperedges: edges });
assert.equal(legacy.hasInitialCoords, false);
assert.equal(legacy.hasDisplacements, false);
assert.equal(legacy.displacements.length, 0);

// 2. Zero-movement initial_nodes (tau = 0) -> hasInitialCoords true, hasDisplacements false.
const zeroMove = dataset({
    nodes,
    hyperedges: edges,
    initial_nodes: [[0.2, 0.0], [1.0, 0.0], [1.0, 1.0]],
});
assert.equal(zeroMove.hasInitialCoords, true);
assert.equal(zeroMove.hasDisplacements, false);

// 3. Per-node orig_x / orig_y format.
const perNode = dataset({
    nodes: [
        { id: 0, x: 0.2, y: 0.0, orig_x: 0.0, orig_y: 0.0 },
        { id: 1, x: 1.0, y: 0.0, orig_x: 1.0, orig_y: 0.0 },
        { id: 2, x: 1.0, y: 1.0, orig_x: 1.0, orig_y: 1.0 },
    ],
    hyperedges: edges,
});
assert.equal(perNode.hasDisplacements, true);
assert.equal(perNode.displacements.length, 1);
assert.equal(perNode.displacements[0].node.id, 0);
assert.ok(Math.abs(perNode.displacements[0].origX - 0.0) < 1e-12);

// 4. Top-level initial_nodes index-aligned [[x0, y0], ...] format.
const initArr = dataset({
    nodes,
    hyperedges: edges,
    initial_nodes: [[0.0, 0.0], [1.0, 0.0], [0.8, 1.0]],
});
assert.equal(initArr.hasDisplacements, true);
assert.equal(initArr.displacements.length, 2);

// 5. Top-level initial_nodes sparse [{id, x, y}] object-array format.
const initSparse = dataset({
    nodes,
    hyperedges: edges,
    initial_nodes: [{ id: 2, x: 0.7, y: 0.9 }],
});
assert.equal(initSparse.hasDisplacements, true);
assert.equal(initSparse.displacements.length, 1);
assert.equal(initSparse.displacements[0].node.id, 2);

// 6. Top-level xy_displacement [[dx, dy], ...] and [{id, dx, dy}] formats.
const dispArr = dataset({
    nodes,
    hyperedges: edges,
    xy_displacement: [[0.2, 0.0], [0.0, 0.0], [0.0, 0.1]],
});
assert.equal(dispArr.hasDisplacements, true);
assert.equal(dispArr.displacements.length, 2);
assert.ok(Math.abs(dispArr.displacements[0].origX - 0.0) < 1e-12);
assert.ok(Math.abs(dispArr.displacements[1].origY - 0.9) < 1e-12);

const dispObj = dataset({
    nodes,
    hyperedges: edges,
    xy_displacement: [{ id: 0, dx: 0.15, dy: -0.05 }],
});
assert.equal(dispObj.hasDisplacements, true);
assert.equal(dispObj.displacements.length, 1);
assert.ok(Math.abs(dispObj.displacements[0].origX - 0.05) < 1e-12);
assert.ok(Math.abs(dispObj.displacements[0].origY - 0.05) < 1e-12);

// 7. Malformed initial_nodes / xy_displacement -> graceful fallback without throwing.
for (const bad of [null, "bad", [[Number.NaN, 0]], [{ id: 999, x: 0, y: 0 }]]) {
    const fallback = dataset({ nodes, hyperedges: edges, initial_nodes: bad, xy_displacement: bad });
    assert.equal(fallback.hasDisplacements, false);
}

// 8. View.buildDisplacementGhosts() builds z=0 vectors & dots when dispGhost=true and clears when false.
class MockColor {
    constructor(v = 0xffffff) { this.r = 1; this.g = 1; this.b = 1; this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockAttr { constructor(arr, s) { this.array = arr; this.itemSize = s; } }
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) { this.color = new MockColor(opts.color ?? 0xffffff); this.opacity = opts.opacity ?? 1; }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    LineSegments: MockObject,
    Points: MockObject,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: { area: () => 1, triangulateShape: () => [[0, 1, 2]] },
};

const bnd = boundsOf([initArr]);
const view = Object.create(View.prototype);
view.THREE = MockTHREE;
view.slot = "a";
view.styleMode = "fill";
view.objects = new MockGroup();
view.focusGroup = new MockGroup();
view.highlight = new MockGroup();
view.cues = new MockGroup();
view.lights = {};
view.renderer = { setClearColor() {} };
view.camera = { zoom: 1 };
view.element = { hidden: false, querySelector: () => ({ textContent: "", hidden: false }) };
view.zSpacingModeOverride = null;
view.data = initArr;
view.rebuild(bnd, "light", false);

const stBase = {
    selected: null,
    low: 0,
    high: 0,
    step: 0.1,
    expand: 1.0,
    theme: "light",
    lang: "ja",
    framing: "full",
    xray: false,
    cues: false,
    opaque: false,
    fillet: false,
    hubPillars: false,
    anonymize: false,
    pierce: true,
    zghost: false,
    dispGhost: true,
    colorMode: "mono_blue",
    zSpacingMode: "adaptive",
};
view.prepare(stBase);
assert.equal(view.dispGhostObjects.length, 3);
assert.deepEqual(
    view.dispGhostObjects.map((o) => o.userData.role),
    ["disp_ghost", "disp_ghost_origin", "disp_ghost_target"],
);
assert.equal(view.cues.visible, true);
assert.equal(view.dispGhostObjects[0].geometry.points.length, 4); // 2 moved nodes * 2 endpoints
assert.ok(Math.abs(view.dispGhostObjects[0].geometry.points[0].z - (-0.0005)) < 1e-9);

view.prepare({ ...stBase, dispGhost: false });
assert.equal(view.dispGhostObjects.length, 0);
assert.equal(view.cues.visible, false);

// Legacy dataset with dispGhost=true produces zero ghost objects safely.
view.data = legacy;
view.rebuild(boundsOf([legacy]), "light", false);
view.prepare(stBase);
assert.equal(view.dispGhostObjects.length, 0);
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime displacement ghost test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_fillet_geometry_helper_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + """

const assertAllFinite = (pts, label) => {
    for (const p of pts) {
        assert.ok(Number.isFinite(p.x) && Number.isFinite(p.y), `${label} contains non-finite coordinate`);
    }
};

// 1. Normal convex square: 14% interior fillet produces 3*4=12 simple vertices, positive area < origArea.
const square = [
    { x: 0, y: 0 },
    { x: 1, y: 0 },
    { x: 1, y: 1 },
    { x: 0, y: 1 },
];
const filletedSq = filletPolygonRing2D(square, FILLET_RATIO, 2);
assert.equal(filletedSq.length, 12);
assertAllFinite(filletedSq, "square");
assert.equal(simpleRing(filletedSq), true);
const origSqArea = Math.abs(polygonSignedArea2D(square));
const newSqArea = Math.abs(polygonSignedArea2D(filletedSq));
assert.ok(newSqArea > 0.85 * origSqArea && newSqArea < origSqArea, `Unexpected filleted square area ${newSqArea}`);
// Check inset is strictly interior [0, 1]^2 and <= 14% of edge length from original corners.
for (const p of filletedSq) {
    assert.ok(p.x >= -1e-9 && p.x <= 1 + 1e-9 && p.y >= -1e-9 && p.y <= 1 + 1e-9);
}

// 2. Concave L-shape polygon: strictly simple, orientation preserved, zero NaN.
const concaveL = [
    { x: 0, y: 0 },
    { x: 2, y: 0 },
    { x: 2, y: 0.6 },
    { x: 0.6, y: 0.6 },
    { x: 0.6, y: 2 },
    { x: 0, y: 2 },
];
const filletedL = filletPolygonRing2D(concaveL, FILLET_RATIO, 2);
assert.ok(filletedL.length >= concaveL.length);
assertAllFinite(filletedL, "concaveL");
assert.equal(simpleRing(filletedL), true);
assert.ok(polygonSignedArea2D(concaveL) * polygonSignedArea2D(filletedL) > 0);

// 3. Polygon with tiny near-degenerate edge (1e-9): no NaN, positive area, simple ring.
const tinyEdgePoly = [
    { x: 0, y: 0 },
    { x: 1, y: 0 },
    { x: 1 + 1e-9, y: 1e-9 },
    { x: 0.5, y: 1 },
];
const filletedTiny = filletPolygonRing2D(tinyEdgePoly, FILLET_RATIO, 2);
assertAllFinite(filletedTiny, "tinyEdgePoly");
assert.ok(filletedTiny.length >= 3);
assert.ok(Math.abs(polygonSignedArea2D(filletedTiny)) > 0.1);
assert.equal(simpleRing(filletedTiny), true);

// 4. < 3 vertices, empty, degenerate collinear zero-area, self-intersecting bowtie, NaN injection.
assert.deepEqual(filletPolygonRing2D([]), []);
assert.equal(filletPolygonRing2D([{ x: 0, y: 0 }]).length, 1);
assert.equal(filletPolygonRing2D([{ x: 0, y: 0 }, { x: 1, y: 0 }]).length, 2);

const collinear = [{ x: 0, y: 0 }, { x: 0.5, y: 0 }, { x: 1, y: 0 }];
const filletedCol = filletPolygonRing2D(collinear);
assertAllFinite(filletedCol, "collinear");
assert.equal(filletedCol.length, 3);

const bowtie = [{ x: 0, y: 0 }, { x: 1, y: 1 }, { x: 1, y: 0 }, { x: 0, y: 1 }];
const filletedBowtie = filletPolygonRing2D(bowtie);
assertAllFinite(filletedBowtie, "bowtie");
assert.equal(filletedBowtie.length, 4);

const withNaN = [{ x: 0, y: 0 }, { x: Number.NaN, y: 1 }, { x: 1, y: 0 }, { x: 0.5, y: 1 }];
const filletedNaN = filletPolygonRing2D(withNaN);
assertAllFinite(filletedNaN, "withNaN");
assert.ok(filletedNaN.length >= 3);

// 5. buildFilletedRing keeps original vertex markers aligned when View.rebuild(..., useFillet=true) runs.
class MockColor {
    constructor(v = 0xffffff) { this.r = 1; this.g = 1; this.b = 1; this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockAttr { constructor(arr, s) { this.array = arr; this.itemSize = s; } }
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) { this.color = new MockColor(opts.color ?? 0xffffff); this.opacity = opts.opacity ?? 1; }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    Points: MockObject,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: {
        area(pts) {
            let sum = 0;
            for (let i = 0; i < pts.length; i++) {
                const a = pts[i];
                const b = pts[(i + 1) % pts.length];
                sum += a.x * b.y - b.x * a.y;
            }
            return sum / 2;
        },
        triangulateShape(pts) {
            const tris = [];
            for (let i = 1; i < pts.length - 1; i++) tris.push([0, i, i + 1]);
            return tris;
        },
    },
};

const parsed = dataset({
    nodes: [
        { id: 0, x: 0, y: 0 },
        { id: 1, x: 1, y: 0 },
        { id: 2, x: 1, y: 1 },
        { id: 3, x: 0, y: 1 },
    ],
    hyperedges: [{ id: 0, nodes: [0, 1, 2, 3], layer: 0 }],
});
const bnd = boundsOf([parsed]);
const view = Object.create(View.prototype);
view.THREE = MockTHREE;
view.slot = "a";
view.styleMode = "fill";
view.objects = new MockGroup();
view.focusGroup = new MockGroup();
view.highlight = new MockGroup();
view.cues = new MockGroup();
view.lights = {};
view.renderer = { setClearColor() {} };
view.camera = { zoom: 1 };
view.element = { hidden: false, querySelector: () => ({ textContent: "", hidden: false }) };
view.zSpacingModeOverride = null;
view.data = parsed;
view.rebuild(bnd, "light", true);
assert.equal(view.entries[0].ring.length, 12);
assert.equal(view.entries[0].rawRing.length, 4);
assert.equal(view.levelPoints.length, 1);
assert.equal(view.levelPoints[0].mesh.geometry.points.length, 4);
// Original vertex dots remain at exact corners (-0.5, -0.5) etc., unaffected by fillet inset.
const [origX0, origY0] = view.xy(parsed.nodes.get(0));
const dot0 = view.levelPoints[0].mesh.geometry.points[0];
assert.ok(Math.abs(dot0.x - origX0) < 1e-12 && Math.abs(dot0.y - origY0) < 1e-12);
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime fillet geometry test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_shared_pillars_and_layer_multi_depth_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + """

// 1. Neutral-slate hubPillar token (never crimson), density-adaptive opacity [0.24, 0.45], & layer_multi depth.
assert.equal(THEMES.light.hubPillar.toLowerCase(), "#475569");
assert.equal(THEMES.dark.hubPillar.toLowerCase(), "#94a3b8");
assert.notEqual(THEMES.light.hubPillar.toLowerCase(), "#be123c");
const opSparse = computeSharedPillarOpacity(10, false, false);
const opMedium = computeSharedPillarOpacity(120, false, false);
const opDense = computeSharedPillarOpacity(1000, false, false);
assert.ok(Math.abs(opSparse - 0.45) < 1e-9, `Expected sparse opacity 0.45, got ${opSparse}`);
assert.ok(opMedium > 0.24 && opMedium < 0.45, `Expected medium opacity in (0.24, 0.45), got ${opMedium}`);
assert.ok(Math.abs(opDense - 0.24) < 1e-9, `Expected dense opacity 0.24, got ${opDense}`);
assert.ok(opSparse > opMedium && opMedium > opDense);
assert.ok(computeSharedPillarOpacity(120, true, false) < opMedium, "Selection must attenuate background shared pillars");
assert.ok(computeSharedPillarOpacity(120, false, true) < 0.12, "Ghost shared pillars must stay subtle");

const loStyle = sampleLayerMultiColor(0.0, "light");
const hiStyle = sampleLayerMultiColor(1.0, "light");
assert.ok(hiStyle.edgeScale > loStyle.edgeScale, "Upper layer edgeScale must exceed lower layer edgeScale");
assert.ok(hiStyle.fillScale > loStyle.fillScale, "Upper layer fillScale must exceed lower layer fillScale");

class MockColor {
    constructor(v = 0xffffff) { this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
    getHexString() {
        const toByte = (x) => Math.round(Math.min(1, Math.max(0, x)) * 255).toString(16).padStart(2, "0");
        return "#" + toByte(this.r) + toByte(this.g) + toByte(this.b);
    }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockAttr {
    constructor(arr, itemSize) { this.array = arr; this.itemSize = itemSize; this.needsUpdate = false; }
    setXYZ(i, x, y, z) { this.array[i * 3] = x; this.array[i * 3 + 1] = y; this.array[i * 3 + 2] = z; }
}
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    getAttribute(name) { return this.attrs.get(name); }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) {
        this.color = new MockColor(opts.color ?? 0xffffff);
        this.emissive = opts.emissive !== undefined ? new MockColor(opts.emissive) : null;
        this.opacity = opts.opacity ?? 1;
        this.transparent = opts.transparent ?? false;
        this.depthWrite = opts.depthWrite ?? true;
        this.depthTest = opts.depthTest ?? true;
    }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.renderOrder = 0;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    LineSegments: MockObject,
    Points: MockObject,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: {
        area(pts) {
            let sum = 0;
            for (let i = 0; i < pts.length; i++) {
                const a = pts[i];
                const b = pts[(i + 1) % pts.length];
                sum += a.x * b.y - b.x * a.y;
            }
            return sum / 2;
        },
        triangulateShape(pts) {
            const tris = [];
            for (let i = 1; i < pts.length - 1; i++) tris.push([0, i, i + 1]);
            return tris;
        },
    },
};

// 8-layer dataset (0..7) with both hub cluster (0..4) and separate non-adjacent shared cluster (5..7).
const parsed = dataset({
    nodes: [
        { id: 0, x: 0.5, y: 0.5 },
        { id: 1, x: 0.0, y: 0.0 },
        { id: 2, x: 1.0, y: 0.0 },
        { id: 3, x: 1.0, y: 1.0 },
        { id: 4, x: 0.0, y: 1.0 },
        { id: 5, x: 2.0, y: 0.0 },
        { id: 6, x: 2.8, y: 0.0 },
        { id: 7, x: 2.4, y: 0.8 },
    ],
    hyperedges: [
        { id: 0, nodes: [0, 1, 2], layer: 0 },
        { id: 1, nodes: [0, 2, 3], layer: 2 },
        { id: 2, nodes: [0, 3, 4], layer: 4 },
        { id: 3, nodes: [0, 1, 4], layer: 7 },
        { id: 4, nodes: [5, 6, 7], layer: 1 },
        { id: 5, nodes: [5, 6, 7], layer: 6 },
    ],
});
const bnd = boundsOf([parsed]);
const view = Object.create(View.prototype);
view.THREE = MockTHREE;
view.slot = "a";
view.styleMode = "fill";
view.objects = new MockGroup();
view.focusGroup = new MockGroup();
view.highlight = new MockGroup();
view.cues = new MockGroup();
view.lights = {};
view.stage = { clientWidth: 800, clientHeight: 600 };
view.renderer = { setClearColor() {}, render() {} };
view.camera = { zoom: 1, getWorldDirection(out) { return out.set(-1, -1, -1); } };
view.drawOverview = () => {};
view.element = { hidden: false, querySelector: () => ({ textContent: "", hidden: false }) };
view.zSpacingModeOverride = null;
view.data = parsed;
view.rebuild(bnd, "light", true);

const baseState = {
    selected: null,
    low: 0,
    high: 7,
    step: 0.05,
    expand: 1.0,
    theme: "light",
    lang: "ja",
    framing: "full",
    xray: false,
    cues: false,
    opaque: false,
    fillet: true,
    pillars: true,
    hubPillars: false,
    anonymize: false,
    pierce: true,
    zghost: false,
    dispGhost: false,
    colorMode: "layer_multi",
    zSpacingMode: "adaptive",
};

// A. Static full overview (default pillars=true): depth-tested neutral-slate shared pillars ON + depth-attenuated outlines.
view.prepare(baseState);
assert.equal(view.pillarSegments.length, 0);
assert.equal(view.sharedPillarCount, 8, "All 8 multi-layer shared vertices should have shared pillars");
assert.ok(view.sharedPillarSegments.length > 0, "Expected non-zero shared pillar segments in default full overview");
assert.equal(view.highlight.visible, true);
let idleSharedOpacity = 0;
for (const seg of view.sharedPillarSegments) {
    assert.equal(seg.userData.role, "pillar_shared");
    assert.equal(seg.material.color.getHexString(), "#475569");
    assert.notEqual(seg.material.color.getHexString(), "#be123c");
    assert.equal(seg.material.depthTest, true);
    assert.equal(seg.material.depthWrite, false);
    assert.ok(seg.material.opacity >= 0.24 - 1e-9 && seg.material.opacity <= 0.45 + 1e-9);
    idleSharedOpacity = seg.material.opacity;
}
// Even if xray=true, shared background pillars stay depthTest=true (never foreground birdcage).
view.state = { ...baseState, xray: true };
view.render();
for (const seg of view.sharedPillarSegments) {
    assert.equal(seg.material.depthTest, true);
    assert.ok(seg.renderOrder < 1e5, `Shared pillar must stay layer-interleaved, got renderOrder=${seg.renderOrder}`);
}
const lowBoundary = view.entries[0].objects.find((o) => o.userData.facePart === "boundary");
const topBoundary = view.entries[3].objects.find((o) => o.userData.facePart === "boundary");
assert.ok(
    topBoundary.material.opacity > lowBoundary.material.opacity,
    `Expected top layer outline opacity (${topBoundary.material.opacity}) > bottom (${lowBoundary.material.opacity})`,
);

// B. Toggling pillars=false hides all shared pillars cleanly.
view.prepare({ ...baseState, pillars: false });
assert.equal(view.pillarSegments.length, 0);
assert.equal(view.sharedPillarSegments.length, 0);
assert.equal(view.sharedPillarCount, 0);
assert.equal(view.highlight.visible, false);

// C. Narrow 5-layer Z-slice [1, 4] with zghost=true: in-band clear slate pillars + out-of-band faint ghost pillars.
view.prepare({ ...baseState, low: 1, high: 4, zghost: true });
assert.equal(view.pillarSegments.length, 0);
assert.equal(view.highlight.visible, true);
const inBandSegs = view.sharedPillarSegments.filter((s) => s.userData.role === "pillar_shared");
const ghostSegs = view.sharedPillarSegments.filter((s) => s.userData.role === "pillar_shared_ghost");
assert.ok(inBandSegs.length > 0, "Expected clear in-band shared pillars inside [1, 4]");
assert.ok(ghostSegs.length > 0, "Expected faint out-of-band ghost pillars when zghost=true");
for (const seg of inBandSegs) {
    assert.equal(seg.material.color.getHexString(), "#475569");
    assert.equal(seg.material.depthTest, true);
    assert.ok(seg.userData.lowerHeight >= 1 - 1e-8 && seg.userData.upperHeight <= 4 + 1e-8);
    assert.ok(seg.material.opacity >= 0.24 - 1e-9 && seg.material.opacity <= 0.45 + 1e-9);
}
for (const seg of ghostSegs) {
    assert.equal(seg.userData.isGhost, true);
    assert.equal(seg.material.depthTest, true);
    assert.ok(seg.material.opacity < 0.12, `Ghost pillar opacity too high: ${seg.material.opacity}`);
}
view.prepare({ ...baseState, low: 1, high: 4, zghost: false });
assert.equal(view.sharedPillarSegments.filter((s) => s.userData.isGhost).length, 0, "No ghost pillars when zghost=false");

// D. 1-hop vertex selection: primary pillar & sockets emphasized; non-selected shared pillars auto-attenuated.
const hubKey = parsed.nodes.get(0).key;
view.prepare({ ...baseState, selected: hubKey });
assert.ok(view.pillarSegments.length > 0, "Selected vertex must display emphasized primary vertical pillar");
assert.ok(view.socketMeshes.length > 0, "Selected vertex must display contact sockets");
assert.equal(view.sharedPillarCount, 3, "Non-selected shared cluster (nodes 5,6,7) should render as attenuated background pillars");
assert.ok(view.sharedPillarSegments.length > 0);
for (const seg of view.sharedPillarSegments) {
    assert.equal(seg.material.depthTest, true);
    assert.equal(seg.material.color.getHexString(), "#475569");
    assert.ok(
        seg.material.opacity < idleSharedOpacity,
        `Expected attenuated background pillar opacity (${seg.material.opacity}) < idle (${idleSharedOpacity})`,
    );
}
assert.equal(view.highlight.visible, true);
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime shared pillar & layer_multi test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_real_pilot_layouts_load_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        cases_dir = ROOT / "results" / "experiments" / "visnotes_goldilocks_pilot_01" / "cases"
        if not cases_dir.exists():
            self.skipTest(f"Pilot layouts directory not present: {cases_dir}")

        datasets = ("marseille_fixed", "dblp_tvcg", "dblp_tpami_2020", "vispubdata_2010_2021_lcc")
        methods = ("proposed_free", "proposed_anchored_025", "blind_goldilocks_2d", "proposed_fixedxy")
        layout_paths: list[str] = []
        for ds in datasets:
            for method in methods:
                p = cases_dir / ds / method / "seed-0" / "layout.json"
                self.assertTrue(p.is_file(), f"Missing pilot layout JSON: {p}")
                layout_paths.append(str(p))

        self.assertEqual(len(layout_paths), 16)

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        paths_json = json.dumps(layout_paths)
        harness = (
            'import assert from "node:assert/strict";\n'
            'import fs from "node:fs";\n'
            "globalThis.document = { getElementById: () => null };\n"
            + stripped_js
            + f"\nconst LAYOUT_PATHS = {paths_json};\n"
            + """

class MockColor {
    constructor(v = 0xffffff) { this.r = 1; this.g = 1; this.b = 1; this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
    getHexString() {
        const toByte = (x) => Math.round(Math.min(1, Math.max(0, x)) * 255).toString(16).padStart(2, "0");
        return "#" + toByte(this.r) + toByte(this.g) + toByte(this.b);
    }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockAttr {
    constructor(arr, s) { this.array = arr; this.itemSize = s; this.needsUpdate = false; }
    setXYZ(i, x, y, z) { this.array[i * 3] = x; this.array[i * 3 + 1] = y; this.array[i * 3 + 2] = z; }
}
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    getAttribute(name) { return this.attrs.get(name); }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) {
        this.color = new MockColor(opts.color ?? 0xffffff);
        this.opacity = opts.opacity ?? 1;
        this.depthTest = opts.depthTest ?? true;
        this.depthWrite = opts.depthWrite ?? true;
    }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    LineSegments: MockObject,
    Points: MockObject,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: {
        area(pts) {
            let sum = 0;
            for (let i = 0; i < pts.length; i++) {
                const a = pts[i];
                const b = pts[(i + 1) % pts.length];
                sum += a.x * b.y - b.x * a.y;
            }
            return sum / 2;
        },
        triangulateShape(pts) {
            const tris = [];
            for (let i = 1; i < pts.length - 1; i++) tris.push([0, i, i + 1]);
            return tris;
        },
    },
};

let verifiedCount = 0;
for (const filePath of LAYOUT_PATHS) {
    const raw = JSON.parse(fs.readFileSync(filePath, "utf8").replace(/^\uFEFF/, ""));
    const parsed = dataset(raw);
    assert.ok(parsed.nodes.size > 0, `${filePath}: empty nodes`);
    assert.ok(parsed.edges.length > 0, `${filePath}: empty hyperedges`);
    assert.equal(parsed.hasAdaptiveHeights, true, `${filePath}: expected valid layer_heights`);
    assert.ok(parsed.zSpacing && parsed.zSpacing.z_step_ratio > 0, `${filePath}: expected valid z_step_ratio`);

    const bnd = boundsOf([parsed]);
    const view = Object.create(View.prototype);
    view.THREE = MockTHREE;
    view.slot = "a";
    view.styleMode = "fill";
    view.objects = new MockGroup();
    view.focusGroup = new MockGroup();
    view.highlight = new MockGroup();
    view.cues = new MockGroup();
    view.lights = {};
    view.renderer = { setClearColor() {} };
    view.camera = { zoom: 1 };
    view.element = { hidden: false, querySelector: () => ({ textContent: "", hidden: false }) };
    view.zSpacingModeOverride = null;
    view.data = parsed;
    view.rebuild(bnd, "light", true);

    assert.equal(view.entries.length, parsed.edges.length);
    for (const entry of view.entries) {
        for (const p of entry.ring) {
            assert.ok(Number.isFinite(p.x) && Number.isFinite(p.y), `${filePath}: NaN in filleted ring`);
        }
    }

    const idleState = {
        selected: null,
        low: 0,
        high: parsed.maxHeight,
        step: parsed.zSpacing.z_step_ratio,
        expand: 1.0,
        theme: "light",
        lang: "ja",
        framing: "full",
        xray: false,
        cues: false,
        opaque: false,
        fillet: true,
        pillars: true,
        hubPillars: false,
        anonymize: false,
        pierce: true,
        zghost: false,
        dispGhost: false,
        colorMode: "layer_multi",
        zSpacingMode: "adaptive",
    };
    view.prepare(idleState);
    assert.equal(view.pillarSegments.length, 0, `${filePath}: idle full view must have 0 main pillars`);
    assert.ok(view.sharedPillarSegments.length > 0, `${filePath}: idle full view must show shared pillars by default`);
    assert.ok(view.sharedPillarCount > 0, `${filePath}: expected sharedPillarCount > 0`);
    assert.equal(view.highlight.visible, true, `${filePath}: idle full view highlight must be visible for shared pillars`);
    const idlePillarOpacity = view.sharedPillarSegments[0].material.opacity;
    for (const seg of view.sharedPillarSegments) {
        assert.equal(seg.material.color.getHexString(), "#475569", `${filePath}: shared pillar must be neutral slate`);
        assert.equal(seg.material.depthTest, true, `${filePath}: shared pillar must keep depthTest=true`);
        assert.ok(seg.material.opacity >= 0.24 - 1e-9 && seg.material.opacity <= 0.45 + 1e-9);
    }

    view.prepare({ ...idleState, pillars: false });
    assert.equal(view.sharedPillarSegments.length, 0, `${filePath}: pillars=false must hide shared pillars`);
    assert.equal(view.highlight.visible, false, `${filePath}: highlight hidden when pillars=false and idle`);

    // Pick a multi-layer shared vertex for 1-hop verification.
    let sharedNode = null;
    for (const n of parsed.nodes.values()) {
        const layers = new Set(n.edges.map((e) => e.height));
        if (layers.size >= 2) { sharedNode = n; break; }
    }
    assert.ok(sharedNode !== null, `${filePath}: expected at least one multi-layer shared vertex`);
    view.prepare({ ...idleState, selected: sharedNode.key });
    assert.equal(view.highlight.visible, true, `${filePath}: 1-hop selection must activate highlight`);
    assert.ok(view.pillarSegments.length > 0, `${filePath}: 1-hop selection must display emphasized primary pillar`);
    for (const seg of view.sharedPillarSegments) {
        assert.equal(seg.material.depthTest, true, `${filePath}: attenuated background pillar must keep depthTest=true`);
        assert.ok(
            seg.material.opacity < idlePillarOpacity,
            `${filePath}: background shared pillar opacity (${seg.material.opacity}) must attenuate below idle (${idlePillarOpacity})`,
        );
    }
    verifiedCount++;
}
assert.equal(verifiedCount, 16);
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node real pilot layout load test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )

    def test_runtime_oblique_pillars_3d_piercing_and_backward_compat_via_node(self) -> None:
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed on PATH")

        stripped_js = re.sub(
            r"launch\(\)\.catch\([\s\S]*?\);\s*$",
            "",
            self.js_text,
        )
        self.assertNotEqual(stripped_js, self.js_text, "Failed to strip launch() bootstrap for Node harness")

        harness = (
            'import assert from "node:assert/strict";\n'
            + """
globalThis.document = {
    getElementById: () => null,
    createElement: () => ({
        width: 160,
        height: 48,
        getContext: () => ({
            clearRect() {},
            fillRect() {},
            fillText() {},
        }),
    }),
};
"""
            + stripped_js
            + """

class MockColor {
    constructor(v = 0xffffff) { this.set(v); }
    set(v) {
        if (v instanceof MockColor) { this.r = v.r; this.g = v.g; this.b = v.b; return this; }
        let n = 0xffffff;
        if (typeof v === "string" && v.startsWith("#")) n = Number.parseInt(v.slice(1), 16);
        else if (typeof v === "number") n = v;
        this.r = ((n >> 16) & 255) / 255;
        this.g = ((n >> 8) & 255) / 255;
        this.b = (n & 255) / 255;
        return this;
    }
    clone() { return new MockColor(this); }
    copy(o) { this.r = o.r; this.g = o.g; this.b = o.b; return this; }
    getHexString() {
        const toByte = (x) => Math.round(Math.min(1, Math.max(0, x)) * 255).toString(16).padStart(2, "0");
        return "#" + toByte(this.r) + toByte(this.g) + toByte(this.b);
    }
}
class MockVec2 { constructor(x = 0, y = 0) { this.x = x; this.y = y; } }
class MockVec3 {
    constructor(x = 0, y = 0, z = 0) { this.x = x; this.y = y; this.z = z; }
    set(x, y, z) { this.x = x; this.y = y; this.z = z; return this; }
    equals(o) { return this.x === o.x && this.y === o.y && this.z === o.z; }
}
class MockQuat {
    constructor(x = 0, y = 0, z = 0, w = 1) { this.x = x; this.y = y; this.z = z; this.w = w; }
    set(x, y, z, w) { this.x = x; this.y = y; this.z = z; this.w = w; return this; }
}
class MockAttr {
    constructor(arr, s) { this.array = arr; this.itemSize = s; this.needsUpdate = false; }
    setXYZ(i, x, y, z) { this.array[i * 3] = x; this.array[i * 3 + 1] = y; this.array[i * 3 + 2] = z; }
}
class MockGeometry {
    constructor() { this.attrs = new Map(); this.userData = {}; }
    setFromPoints(pts) { this.points = pts; return this; }
    setAttribute(name, attr) { this.attrs.set(name, attr); return this; }
    getAttribute(name) { return this.attrs.get(name); }
    setIndex(idx) { this.index = idx; return this; }
    computeVertexNormals() {}
    rotateX() { return this; }
    rotateZ() { return this; }
    dispose() {}
}
class MockMaterial {
    constructor(opts = {}) {
        this.color = new MockColor(opts.color ?? 0xffffff);
        this.opacity = opts.opacity ?? 1;
        this.transparent = opts.transparent ?? false;
        this.depthTest = opts.depthTest ?? true;
        this.depthWrite = opts.depthWrite ?? true;
        this.linewidth = opts.linewidth ?? 1;
    }
    dispose() {}
}
class MockObject {
    constructor(geometry = null, material = null) {
        this.geometry = geometry;
        this.material = material;
        this.position = new MockVec3();
        this.quaternion = new MockQuat();
        this.scale = new MockVec3(1, 1, 1);
        this.visible = true;
        this.renderOrder = 0;
        this.userData = {};
    }
    computeLineDistances() {}
}
class MockGroup extends MockObject {
    constructor() { super(); this.children = []; }
    add(...objs) { this.children.push(...objs); }
    clear() { this.children = []; }
    traverse(fn) {
        fn(this);
        for (const child of this.children) {
            if (typeof child.traverse === "function") child.traverse(fn);
            else fn(child);
        }
    }
}
class MockTexture { dispose() {} }
class MockSprite extends MockObject { constructor(m) { super(null, m); } }
const MockTHREE = {
    Color: MockColor,
    Vector2: MockVec2,
    Vector3: MockVec3,
    Quaternion: MockQuat,
    Float32BufferAttribute: MockAttr,
    BufferGeometry: MockGeometry,
    RingGeometry: MockGeometry,
    CylinderGeometry: MockGeometry,
    MeshBasicMaterial: MockMaterial,
    MeshStandardMaterial: MockMaterial,
    LineBasicMaterial: MockMaterial,
    LineDashedMaterial: MockMaterial,
    PointsMaterial: MockMaterial,
    SpriteMaterial: MockMaterial,
    CanvasTexture: MockTexture,
    Mesh: MockObject,
    Line: MockObject,
    LineLoop: MockObject,
    LineSegments: MockObject,
    Points: MockObject,
    Sprite: MockSprite,
    Group: MockGroup,
    DoubleSide: 2,
    BackSide: 1,
    ShapeUtils: {
        area(pts) {
            let sum = 0;
            for (let i = 0; i < pts.length; i++) {
                const a = pts[i];
                const b = pts[(i + 1) % pts.length];
                sum += a.x * b.y - b.x * a.y;
            }
            return sum / 2;
        },
        triangulateShape(pts) {
            const tris = [];
            for (let i = 1; i < pts.length - 1; i++) tris.push([0, i, i + 1]);
            return tris;
        },
    },
};

function rotateUnitZByQuat(q) {
    // Rotate (0, 0, 1) by unit quaternion (x, y, z, w).
    return {
        x: 2 * (q.x * q.z + q.w * q.y),
        y: 2 * (q.y * q.z - q.w * q.x),
        z: 1 - 2 * (q.x * q.x + q.y * q.y),
    };
}

// Synthetic 3D oblique dataset:
// - Mixed numeric IDs (10, 11, ...) and string IDs ("hub_obq", "v_vert")
// - Adaptive heights [0, 0.5, 2.0] => plane layer 1 is at fraction t = 0.5 / 2.0 = 0.25 between layer 0 and layer 2.
// - "hub_obq": layer 0 at (0.0, 0.5), layer 2 at (1.0, 0.5) => oblique segment intersects layer 1 at EXACTLY (0.25, 0.5)!
// - Non-member polygon e_hit on layer 1 covers [0.15, 0.35] x [0.35, 0.65] => MUST be pierced at (0.25, 0.5).
// - Non-member polygon e_base_only on layer 1 covers [-0.1, 0.1] x [0.35, 0.65] (contains base (0.0, 0.5), NOT 3D intersection) => MUST NOT be pierced!
// - Numeric node 10 ("v_num_obq") displaced on layer 2 to (1.4, 0.2) outside base [0, 1]^2 => boundsOf MUST expand to >= 1.4!
// - "v_vert" stays at (0.85, 0.85) on layers 0 & 2 => strictly vertical slate pillar.
const obliquePayload = {
    nodes: [
        { id: "hub_obq", x: 0.0, y: 0.5, label: "ObliqueHub" },
        { id: "v_vert", x: 0.85, y: 0.85, label: "VerticalAnchor" },
        { id: 10, x: 0.2, y: 0.1, label: "NumNode10" },
        { id: 11, x: 0.4, y: 0.2, label: "NumNode11" },
        { id: 12, x: 0.9, y: 0.9, label: "NumNode12" },
        { id: 20, x: 0.15, y: 0.35 },
        { id: 21, x: 0.35, y: 0.35 },
        { id: 22, x: 0.35, y: 0.65 },
        { id: 23, x: 0.15, y: 0.65 },
        { id: 30, x: -0.1, y: 0.35 },
        { id: 31, x: 0.1, y: 0.35 },
        { id: 32, x: 0.1, y: 0.65 },
        { id: 33, x: -0.1, y: 0.65 },
    ],
    hyperedges: [
        { id: "e_l0", nodes: ["hub_obq", "v_vert", 10], layer: 0 },
        { id: "e_hit", nodes: [20, 21, 22, 23], layer: 1 },
        { id: "e_base_only", nodes: [30, 31, 32, 33], layer: 1 },
        { id: "e_l2", nodes: ["v_vert", 11, 10, "hub_obq"], layer: 2 },
    ],
    layer_heights: [0.0, 0.5, 2.0],
    z_spacing: { mode: "adaptive", delta_h: [0.5, 1.5], z_step_ratio: 0.25, k_ref: 3 },
    layer_node_coords: {
        "2": {
            "hub_obq": [1.0, 0.5],
            "10": [1.4, 0.2],
        },
    },
    oblique_meta: {
        alpha_cap_deg: 35.0,
        vpr_segments: 0.33,
        cluster_count: 1,
    },
};

// 1. Parsing, mixed string/numeric ID lookup, fallback, and boundsOf expansion.
const parsed = dataset(obliquePayload);
assert.equal(parsed.hasObliqueCoords, true);
assert.equal(parsed.obliqueMeta.alpha_cap_deg, 35.0);
assert.deepEqual(nodeXYAtLayer(parsed, parsed.nodes.get("hub_obq"), 0), { x: 0.0, y: 0.5 });
assert.deepEqual(nodeXYAtLayer(parsed, parsed.nodes.get("hub_obq"), 2), { x: 1.0, y: 0.5 });
assert.deepEqual(nodeXYAtLayer(parsed, parsed.nodes.get(10), 2), { x: 1.4, y: 0.2 });
assert.deepEqual(nodeXYAtLayer(parsed, parsed.nodes.get("v_vert"), 2), { x: 0.85, y: 0.85 });

const bnd = boundsOf([parsed]);
assert.ok(bnd.right >= 1.4 - 1e-12, `boundsOf must include layer_node_coords max X (1.4), got ${bnd.right}`);
assert.ok(bnd.left <= -0.1 + 1e-12, `boundsOf must include min X (-0.1), got ${bnd.left}`);

// 2. Legacy JSON without layer_node_coords -> full backward compatibility.
const legacyPayload = {
    nodes: obliquePayload.nodes,
    hyperedges: obliquePayload.hyperedges,
    layer_heights: obliquePayload.layer_heights,
    z_spacing: obliquePayload.z_spacing,
};
const legacyParsed = dataset(legacyPayload);
assert.equal(legacyParsed.hasObliqueCoords, false);
assert.equal(legacyParsed.obliqueMeta, null);
assert.deepEqual(nodeXYAtLayer(legacyParsed, legacyParsed.nodes.get("hub_obq"), 2), { x: 0.0, y: 0.5 });
// Malformed layer_node_coords -> safe fallback without throwing.
const badCoordsParsed = dataset({ ...legacyPayload, layer_node_coords: { "2": { "hub_obq": [Number.NaN, 1], "missing": [2, 3] } } });
assert.equal(badCoordsParsed.hasObliqueCoords, false);

// 3. Build View & verify per-layer polygon/vertex placement and 2-bucket shared pillars (vertical slate vs oblique deep steel-blue).
const view = Object.create(View.prototype);
view.THREE = MockTHREE;
view.slot = "a";
view.styleMode = "fill";
view.objects = new MockGroup();
view.focusGroup = new MockGroup();
view.highlight = new MockGroup();
view.cues = new MockGroup();
view.lights = {};
view.stage = { clientWidth: 800, clientHeight: 600 };
view.renderer = { setClearColor() {}, render() {} };
view.camera = { zoom: 1, getWorldDirection(out) { return out.set(-1, -1, -1); } };
view.drawOverview = () => {};
view.element = { hidden: false, querySelector: () => ({ textContent: "", hidden: false }) };
view.zSpacingModeOverride = null;
view.data = parsed;
view.rebuild(bnd, "light", true);

// Check vertex markers on layer 0 vs layer 2 reflect displaced layer_node_coords.
const ptHubL0 = view.points.find((p) => p.node.id === "hub_obq" && p.height === 0);
const ptHubL2 = view.points.find((p) => p.node.id === "hub_obq" && p.height === 2);
assert.ok(ptHubL0 && ptHubL2);
assert.ok(Math.abs(ptHubL2.x - ptHubL0.x - (1.0 / bnd.span)) < 1e-12, "Layer 2 vertex marker must shift to layer_node_coords");

const baseState = {
    selected: null,
    low: 0,
    high: 2,
    step: 0.25,
    expand: 1.0,
    theme: "light",
    lang: "ja",
    framing: "full",
    xray: false,
    cues: true,
    opaque: false,
    fillet: true,
    pillars: true,
    hubPillars: false,
    anonymize: false,
    pierce: true,
    zghost: false,
    dispGhost: false,
    colorMode: "layer_multi",
    zSpacingMode: "adaptive",
};

view.prepare(baseState);
assert.equal(view.highlight.visible, true);
assert.equal(view.sharedPillarCount, 3, "Three multi-layer shared vertices: hub_obq, v_vert, 10");
const vertSegs = view.sharedPillarSegments.filter((s) => s.userData.role === "pillar_shared");
const obqSegs = view.sharedPillarSegments.filter((s) => s.userData.role === "pillar_shared_oblique");
assert.ok(vertSegs.length > 0, "Expected neutral-slate vertical shared pillar bucket");
assert.ok(obqSegs.length > 0, "Expected deep steel-blue oblique shared pillar bucket");
for (const seg of vertSegs) {
    assert.equal(seg.material.color.getHexString(), "#475569");
    assert.equal(seg.material.depthTest, true);
    assert.equal(seg.userData.isOblique, false);
}
for (const seg of obqSegs) {
    assert.equal(seg.material.color.getHexString(), "#1d4ed8");
    assert.notEqual(seg.material.color.getHexString(), "#be123c");
    assert.equal(seg.material.depthTest, true);
    assert.equal(seg.userData.isOblique, true);
    assert.ok(seg.material.opacity > vertSegs[0].material.opacity, "Oblique pillars should have slightly higher visibility than vertical");
}
// Verify intermediate layer-1 linear interpolation split on oblique bucket (0 -> 1 and 1 -> 2).
const obq01 = obqSegs.find((s) => Math.abs(s.userData.lowerHeight - 0) < 1e-8 && Math.abs(s.userData.upperHeight - 1) < 1e-8);
const obq12 = obqSegs.find((s) => Math.abs(s.userData.lowerHeight - 1) < 1e-8 && Math.abs(s.userData.upperHeight - 2) < 1e-8);
assert.ok(obq01 && obq12, "Oblique shared pillar spanning 0->2 must split at intermediate sortedHeight 1");
// Check hub_obq midpoint at layer 1 matches exact 3D interpolation x = 0.25 (normalized).
const [expX1, expY1] = view.xy({ x: 0.25, y: 0.5 });
const hasExpectedSplitPt = obq01.geometry.points.some(
    (p) => Math.abs(p.x - expX1) < 1e-9 && Math.abs(p.y - expY1) < 1e-9 && Math.abs(p.z - view.heightToZ(1)) < 1e-9,
);
assert.ok(hasExpectedSplitPt, "Oblique split point at layer 1 must match exact adaptive-Z linear interpolation (0.25, 0.5)");

// Even under xray=true, both vertical and oblique shared pillar buckets keep depthTest=true and layer-interleaved renderOrder.
view.state = { ...baseState, xray: true };
view.render();
for (const seg of view.sharedPillarSegments) {
    assert.equal(seg.material.depthTest, true);
    assert.ok(seg.renderOrder < 1e5);
}

// 4. 1-hop selection of oblique hub ("hub_obq"): Quaternion cylinders (zero NaN, exact direction), exact 3D piercing ring, on-demand drops, & stats.
const hubKey = parsed.nodes.get("hub_obq").key;
view.prepare({ ...baseState, selected: hubKey });
assert.equal(view.highlight.visible, true);
assert.equal(view.pillarSegments.length, 2, "0->2 pillar splits into 0->1 and 1->2 cylinder segments");
for (const seg of view.pillarSegments) {
    const q = seg.quaternion;
    assert.ok(
        Number.isFinite(q.x) && Number.isFinite(q.y) && Number.isFinite(q.z) && Number.isFinite(q.w),
        "Cylinder quaternion must have zero NaN",
    );
    const qNorm = Math.hypot(q.x, q.y, q.z, q.w);
    assert.ok(Math.abs(qNorm - 1.0) < 1e-9, `Quaternion must be unit length, got ${qNorm}`);
    const p0 = seg.userData.p0;
    const p1 = seg.userData.p1;
    const len = Math.hypot(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);
    const rot = rotateUnitZByQuat(q);
    assert.ok(Math.abs(rot.x - (p1.x - p0.x) / len) < 1e-9);
    assert.ok(Math.abs(rot.y - (p1.y - p0.y) / len) < 1e-9);
    assert.ok(Math.abs(rot.z - (p1.z - p0.z) / len) < 1e-9);
    // Must be genuinely tilted (non-identity rotation).
    assert.ok(Math.hypot(q.x, q.y) > 0.1, "Oblique selected pillar must rotate away from vertical Z axis");
}

// Exact 3D line-plane piercing: MUST hit e_hit at (0.25, 0.5) and MUST NOT falsely hit e_base_only at (0.0, 0.5).
const primaryRings = view.pierceRingMeshes.filter((m) => m.userData.isPiercePrimary);
assert.equal(primaryRings.length, 1, "Exact 3D piercing must detect e_hit only (no false positive on e_base_only)");
assert.equal(primaryRings[0].userData.edgeId, "e_hit");
assert.equal(primaryRings[0].userData.pierceKind, "strict");
assert.ok(Math.abs(primaryRings[0].position.x - expX1) < 1e-9, "Pierce ring X must lie on exact 3D intersection (0.25)");
assert.ok(Math.abs(primaryRings[0].position.y - expY1) < 1e-9, "Pierce ring Y must lie on exact 3D intersection (0.5)");

// Selected oblique stats & JA/EN I18N formatting.
assert.ok(view.selectedObliqueStats !== null);
assert.equal(view.selectedObliqueStats.segmentCount, 1);
assert.equal(view.selectedObliqueStats.obliqueSegmentCount, 1);
assert.equal(view.selectedObliqueStats.piercingCount, 1);
assert.ok(view.selectedObliqueStats.maxTiltDeg > 40 && view.selectedObliqueStats.maxTiltDeg < 70);
const jaStatsText = I18N.ja.detailObliqueStats(view.selectedObliqueStats.maxTiltDeg.toFixed(1), 1, 1, 1);
const enStatsText = I18N.en.detailObliqueStats(view.selectedObliqueStats.maxTiltDeg.toFixed(1), 1, 1, 1);
assert.ok(jaStatsText.includes("傾き最大") && jaStatsText.includes("3D 貫通 1"));
assert.ok(enStatsText.includes("Max tilt") && enStatsText.includes("3D pierce 1"));
assert.ok(!/[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff]/.test(enStatsText), "EN oblique stats must not leak Japanese");

// On-demand vertical drop guides for displaced layer 2 of oblique selection.
assert.ok(view.footprintObjects.length >= 4, "Oblique selection cues must include vertical drop guide(s) to z=0");

// 5. 1-hop selection of vertical anchor ("v_vert"): identity quaternion, 0 oblique segments, 0 piercings.
const vertKey = parsed.nodes.get("v_vert").key;
view.prepare({ ...baseState, selected: vertKey });
assert.equal(view.pillarSegments.length, 2);
for (const seg of view.pillarSegments) {
    assert.ok(Math.abs(seg.quaternion.x) < 1e-12 && Math.abs(seg.quaternion.y) < 1e-12 && Math.abs(seg.quaternion.w - 1) < 1e-12);
}
assert.equal(view.selectedObliqueStats.obliqueSegmentCount, 0);
assert.equal(view.selectedObliqueStats.maxTiltDeg, 0);
assert.equal(view.selectedObliqueStats.piercingCount, 0);
"""
        )

        proc = subprocess.run(
            [node, "--input-type=module"],
            input=harness,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"Node runtime oblique pillar & 3D piercing test failed (rc={proc.returncode}): {proc.stderr or proc.stdout}",
        )


if __name__ == "__main__":
    unittest.main()
