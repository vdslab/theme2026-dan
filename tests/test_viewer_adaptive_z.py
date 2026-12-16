from __future__ import annotations

from html.parser import HTMLParser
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
            "OKABE_ITO",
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


if __name__ == "__main__":
    unittest.main()
