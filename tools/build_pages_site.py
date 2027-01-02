#!/usr/bin/env python3
"""Build a self-contained, publicly releasable GitHub Pages site in site/.

Only assets and JSON datasets explicitly listed in --allowlist are copied.
Root viewer files, raw datasets, and past experiment outputs are never modified.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

EPSILON = 1e-8

VENDOR_FILES = [
    "vendor/three/LICENSE",
    "vendor/three/package.json",
    "vendor/three/build/three.core.js",
    "vendor/three/build/three.module.js",
    "vendor/three/examples/jsm/controls/OrbitControls.js",
]

# Explicit denylist checked against allowlist IDs, sources, and all site/ text files.
DENY_TOKENS_LOWER = (
    "masuta",
    "cleaned_masuta",
    "organ_hematolymphoid",
    "organ_urologic",
    "organ_gynecologic",
    "adenocarcinoma",
    "ttf-1",
    "enron",
    "onedrive",
    "original.json",
    "original.txt",
    "layered_hypergraph.json",
    "layers_hypergraph.json",
    "esa_access_token",
    "ghp_",
    "github_pat_",
    "c:\\users\\",
    "c:/users/",
    "/users/",
    "/home/",
    "shink",
    "evico",
    "qu2022_xy",
    ".env.esa",
    ".env.local",
)

DENY_REGEXES = (
    re.compile(r"(?<![a-z0-9])organ_[a-z0-9_-]*", re.IGNORECASE),
)

VENDOR_DENY_TOKENS_LOWER = (
    "masuta",
    "c:\\users\\",
    "c:/users/",
    "shink",
    "evico",
    "onedrive",
    "esa_access_token",
    "ghp_",
    "github_pat_",
)

EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
SAFE_ID_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{1,63}$")
ABS_URL_PATTERNS = (
    re.compile(r"""(?:src|href)\s*=\s*["']/(?!/)""", re.IGNORECASE),
    re.compile(r"""fetch\s*\(\s*["']/(?!/)""", re.IGNORECASE),
    re.compile(r"""["']three["']\s*:\s*["']/(?!/)""", re.IGNORECASE),
)
EXT_ASSET_PATTERNS = (
    re.compile(r"""<script[^>]+src\s*=\s*["']https?://""", re.IGNORECASE),
    re.compile(r"""<link[^>]+href\s*=\s*["']https?://""", re.IGNORECASE),
    re.compile(r"""["']three(?:/addons/)?["']\s*:\s*["']https?://""", re.IGNORECASE),
)

PROTECTED_TOP_KEYS = {
    "nodes",
    "hyperedges",
    "layer_heights",
    "z_spacing",
    "initial_nodes",
    "initial_xy",
    "layer_node_coords",
    "oblique_meta",
}

METADATA_DROP_KEYS = {
    "input_file",
    "source_file",
    "output_file",
    "input_path",
    "source_path",
    "output_path",
    "workdir",
    "cwd",
    "command",
    "cmdline",
    "argv",
    "repo_root",
    "hostname",
    "username",
    "user",
    "git_path",
    "worktree",
    "worktree_path",
}

METADATA_DROP_SUFFIXES = ("_path", "_file", "_dir", "_workdir", "_cwd")

LAUNCH_TARGET = (
    '    const loads = [loadURL(views[0], urlA || "layered_hypergraph.json", { customLabel: labelA })];\n'
    "    if (urlB) loads.push(loadURL(views[1], urlB, { customLabel: labelB }));\n"
    "    await Promise.all(loads);"
)

LAUNCH_REPLACEMENT = """    const pagesBridge = globalThis.__PAGES_VIEWER_BRIDGE__;
    let initialA = urlA;
    let initialB = urlB;
    let initialLabelA = labelA;
    let initialLabelB = labelB;
    let initialMeta = null;
    if (pagesBridge && typeof pagesBridge.resolveInitial === "function") {
        initialMeta = await pagesBridge.resolveInitial(params);
        if (!initialA && initialMeta?.urlA) {
            initialA = initialMeta.urlA;
            initialLabelA = initialLabelA || initialMeta.labelA || "";
        }
        if (!initialB && initialMeta?.urlB) {
            initialB = initialMeta.urlB;
            initialLabelB = initialLabelB || initialMeta.labelB || "";
        }
        if (initialMeta?.zSpacingA && !views[0].zSpacingModeOverride) {
            views[0].zSpacingModeOverride = initialMeta.zSpacingA;
        }
        if (initialMeta?.zSpacingB && !views[1].zSpacingModeOverride) {
            views[1].zSpacingModeOverride = initialMeta.zSpacingB;
        }
    }
    const loads = [];
    if (initialA) loads.push(loadURL(views[0], initialA, { customLabel: initialLabelA }));
    if (initialB) loads.push(loadURL(views[1], initialB, { customLabel: initialLabelB }));
    await Promise.all(loads);"""

COLOR_DEFAULT_TARGET = '    let colorMode = "layer_multi";'
COLOR_DEFAULT_REPLACEMENT = '    let colorMode = "cool_wcag";'

ZSPACING_SYNC_TARGET = """    function syncZSpacingControls() {
        const active = activeViews();
        const L = t();
        const hasOverride = views.some((v) => v.zSpacingModeOverride !== null);
        const splitCompare = Boolean(
            views[0]?.data
            && views[1]?.data
            && !views[1].element.hidden
            && views[0].zSpacingModeOverride
            && views[1].zSpacingModeOverride
            && views[0].zSpacingModeOverride !== views[1].zSpacingModeOverride,
        );
        if (UI.zSpacingMode) {
            const activeGlobal = splitCompare
                ? null
                : (hasOverride ? (views[0].zSpacingModeOverride ?? zSpacingMode) : zSpacingMode);
            for (const btn of UI.zSpacingMode.querySelectorAll(".mode-btn")) {
                btn.setAttribute("aria-pressed", String(btn.dataset.zspacing === activeGlobal));
            }
        }
        const adaptiveView = active.find((v) => Boolean(v.data?.hasAdaptiveHeights)) ?? null;
        if (UI.compareZSpacing) {
            UI.compareZSpacing.disabled = !adaptiveView;
            UI.compareZSpacing.setAttribute("aria-pressed", String(splitCompare));
        }
        if (UI.zSpacingInfo) {
            if (!active.length) {
                UI.zSpacingInfo.textContent = "";
            } else if (!adaptiveView) {
                UI.zSpacingInfo.textContent = L.zSpacingInfoFallback;
            } else {
                const range = computeDeltaHRange(adaptiveView.data);
                const minText = range ? fmt(range.minDh) : "1";
                const maxText = range ? fmt(range.maxDh) : "1";
                if (splitCompare) {
                    const modeA = views[0].effectiveZSpacingMode() === "adaptive" ? L.zSpacingAdaptive : L.zSpacingUniform;
                    const modeB = views[1].effectiveZSpacingMode() === "adaptive" ? L.zSpacingAdaptive : L.zSpacingUniform;
                    UI.zSpacingInfo.textContent = L.zSpacingInfoCompare(modeA, modeB, minText, maxText);
                } else if (active.some((v) => v.effectiveZSpacingMode() === "adaptive")) {
                    UI.zSpacingInfo.textContent = L.zSpacingInfoAdaptive(minText, maxText);
                } else {
                    UI.zSpacingInfo.textContent = L.zSpacingInfoUniformAvail;
                }
            }
        }
    }"""

ZSPACING_SYNC_REPLACEMENT = """    function syncZSpacingControls() {
        const active = activeViews();
        const L = t();
        const hasOverride = views.some((v) => v.zSpacingModeOverride !== null);
        const splitCompare = Boolean(
            views[0]?.data
            && views[1]?.data
            && !views[1].element.hidden
            && views[0].effectiveZSpacingMode() !== views[1].effectiveZSpacingMode(),
        );
        if (UI.zSpacingMode) {
            const activeGlobal = splitCompare
                ? null
                : (active.length === 1
                    ? active[0].effectiveZSpacingMode()
                    : (hasOverride ? (views[0].zSpacingModeOverride ?? zSpacingMode) : zSpacingMode));
            for (const btn of UI.zSpacingMode.querySelectorAll(".mode-btn")) {
                btn.setAttribute("aria-pressed", String(btn.dataset.zspacing === activeGlobal));
            }
        }
        const adaptiveView = active.find((v) => Boolean(v.data?.isNonUniformHeights))
            ?? active.find((v) => Boolean(v.data?.hasAdaptiveHeights))
            ?? null;
        if (UI.compareZSpacing) {
            UI.compareZSpacing.disabled = !adaptiveView;
            UI.compareZSpacing.setAttribute("aria-pressed", String(splitCompare));
        }
        if (UI.zSpacingInfo) {
            if (!active.length) {
                UI.zSpacingInfo.textContent = "";
            } else if (!adaptiveView) {
                UI.zSpacingInfo.textContent = L.zSpacingInfoFallback;
            } else {
                const range = computeDeltaHRange(adaptiveView.data);
                const minText = range ? fmt(range.minDh) : "1";
                const maxText = range ? fmt(range.maxDh) : "1";
                const anyNonUniform = active.some((v) => Boolean(v.data?.isNonUniformHeights));
                if (splitCompare) {
                    const modeA = views[0].effectiveZSpacingMode() === "adaptive" ? L.zSpacingAdaptive : L.zSpacingUniform;
                    const modeB = views[1].effectiveZSpacingMode() === "adaptive" ? L.zSpacingAdaptive : L.zSpacingUniform;
                    UI.zSpacingInfo.textContent = L.zSpacingInfoCompare(modeA, modeB, minText, maxText);
                } else if (active.some((v) => v.effectiveZSpacingMode() === "adaptive")) {
                    UI.zSpacingInfo.textContent = L.zSpacingInfoAdaptive(minText, maxText);
                } else if (!anyNonUniform) {
                    UI.zSpacingInfo.textContent = currentLang === "ja"
                        ? "等間隔表示 (H_ref 統一)"
                        : "Uniform spacing (H_ref scaled)";
                } else {
                    UI.zSpacingInfo.textContent = L.zSpacingInfoUniformAvail;
                }
            }
        }
    }"""

READY_TARGET = "    globalThis.__viewerReady = true;"

READY_REPLACEMENT = """    if (pagesBridge && typeof pagesBridge.attach === "function") {
        pagesBridge.attach({
            loadSingleA: async (url, label, opts = {}) => {
                views[1].revision++;
                views[1].loading = false;
                views[1].error = "";
                views[1].customLabel = "";
                views[1].zSpacingModeOverride = null;
                views[1].setDataset(null, "", null, anonymizeLabels);
                views[0].zSpacingModeOverride = opts.zSpacingModeOverride ?? null;
                selected = null;
                for (const v of views) v.focusZoomed = false;
                await loadURL(views[0], url, { customLabel: label });
            },
            loadPair: async (aCfg, bCfg) => {
                views[0].zSpacingModeOverride = aCfg.zSpacingModeOverride ?? null;
                views[1].zSpacingModeOverride = bCfg.zSpacingModeOverride ?? null;
                selected = null;
                for (const v of views) v.focusZoomed = false;
                await Promise.all([
                    loadURL(views[0], aCfg.url, { customLabel: aCfg.label }),
                    loadURL(views[1], bCfg.url, { customLabel: bCfg.label }),
                ]);
            },
            closeB: () => UI.close.click(),
            clearSelection: () => choose(null),
            getLang: () => currentLang,
            resetView,
            applyViewAngles: (azVal, elVal) => {
                if (Number.isFinite(azVal)) viewAngles.azimuth = azVal * Math.PI / 180;
                if (Number.isFinite(elVal)) viewAngles.elevation = Math.min(89.5, Math.max(-89.5, elVal)) * Math.PI / 180;
                resetView();
            },
            selectVertexById: (id) => {
                const match = Array.from(selectable.values()).find((node) => String(node.id) === String(id));
                if (match) choose(match.key);
                return Boolean(match);
            },
            setSlice: (lowVal, highVal) => {
                UI.low.value = String(Math.min(Math.max(lowVal, 0), bounds.height));
                UI.high.value = String(Math.max(Math.min(highVal, bounds.height), Number(UI.low.value)));
                refresh();
            },
            getLoadedInfo: () => ({
                slotA: views[0].data ? {
                    url: views[0].rawFilename,
                    label: views[0].customLabel,
                    zSpacingMode: views[0].effectiveZSpacingMode(),
                    nodes: views[0].data.nodes.size,
                    edges: views[0].data.edges.length,
                    layers: views[0].data.levels.size,
                } : null,
                slotB: views[1].data ? {
                    url: views[1].rawFilename,
                    label: views[1].customLabel,
                    zSpacingMode: views[1].effectiveZSpacingMode(),
                    nodes: views[1].data.nodes.size,
                    edges: views[1].data.edges.length,
                    layers: views[1].data.levels.size,
                } : null,
            }),
        });
    }
    globalThis.__viewerReady = true;"""

PAGES_BAR_HTML = """    <nav id="pages-bar" class="pages-bar" aria-label="Public dataset selection">
        <div class="pages-bar-group pages-bar-primary">
            <label id="pages-dataset-label" class="pages-bar-label" for="pages-dataset-select">Public Dataset</label>
            <select id="pages-dataset-select" class="pages-dataset-select" aria-label="Select a publicly releasable hypergraph dataset" disabled>
                <option value="">Loading public dataset catalog...</option>
            </select>
            <span id="pages-dataset-meta" class="pages-meta-pill" hidden></span>
        </div>
        <div class="pages-bar-group">
            <button id="pages-compare-btn" class="pages-compare-btn" type="button" aria-pressed="false" disabled>Compare vs. Qu uniform</button>
            <button id="pages-info-btn" class="pages-info-btn" type="button">Sources &amp; Licenses</button>
        </div>
        <span id="pages-bar-error" class="pages-bar-error" role="alert" hidden></span>
    </nav>"""

PAGES_FOOTER_HTML = """    <footer class="pages-footer">
        <span id="pages-footer-note">Publicly releasable datasets only · Runs entirely client-side in WebGL · Local JSON files stay in your browser.</span>
        <button id="pages-footer-info-btn" type="button">Sources &amp; Licenses</button>
    </footer>
    <dialog id="pages-info-modal" class="pages-modal" aria-labelledby="pages-modal-title">
        <div class="pages-modal-head">
            <h2 id="pages-modal-title">Public Dataset Sources &amp; Licenses</h2>
            <button id="pages-modal-close" type="button">Close</button>
        </div>
        <div class="pages-modal-body">
            <p id="pages-modal-note" class="pages-modal-note"></p>
            <div class="pages-modal-table-wrap">
                <table class="pages-modal-table">
                    <thead><tr id="pages-modal-thead-row"></tr></thead>
                    <tbody id="pages-modal-tbody"></tbody>
                </table>
            </div>
            <div>
                <h3 id="pages-attr-heading">Dataset Attributions</h3>
                <ul id="pages-attr-list" class="pages-attr-list"></ul>
            </div>
        </div>
    </dialog>"""


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fail(msg: str) -> None:
    print(f"[ERROR] {msg}", file=sys.stderr)
    raise SystemExit(1)


def is_valid_id(value: Any) -> bool:
    if isinstance(value, bool):
        return False
    if isinstance(value, int):
        return True
    return isinstance(value, str) and len(value) > 0


def is_finite_num(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def restore_node_labels(payload: dict[str, Any], label_payload: dict[str, Any], ds_id: str) -> int:
    src_nodes = label_payload.get("nodes")
    if not isinstance(src_nodes, list):
        fail(f"Dataset {ds_id}: label_source missing nodes array.")
    label_map: dict[Any, str] = {}
    for sn in src_nodes:
        if isinstance(sn, dict) and is_valid_id(sn.get("id")) and isinstance(sn.get("label"), str) and sn["label"]:
            label_map[sn["id"]] = sn["label"]
    restored = 0
    for node in payload.get("nodes", []):
        if isinstance(node, dict) and (not isinstance(node.get("label"), str) or not node["label"]):
            nid = node.get("id")
            if nid not in label_map:
                fail(f"Dataset {ds_id}: label_source missing label for node id {nid!r}.")
            node["label"] = label_map[nid]
            restored += 1
    return restored


def drop_explicit_keys(payload: dict[str, Any], drop_keys: list[str], ds_id: str) -> list[str]:
    dropped: list[str] = []
    for key in drop_keys:
        if key in PROTECTED_TOP_KEYS:
            fail(f"Dataset {ds_id}: refusing to drop protected geometric key {key!r}.")
        if key in payload:
            del payload[key]
            dropped.append(key)
    return dropped


def scrub_metadata(payload: dict[str, Any]) -> tuple[dict[str, Any], list[str]]:
    scrubbed: list[str] = []

    def clean_obj(obj: Any, prefix: str) -> Any:
        if isinstance(obj, dict):
            out: dict[str, Any] = {}
            for k, v in obj.items():
                kl = str(k).lower()
                full = f"{prefix}.{k}" if prefix else str(k)
                if kl in METADATA_DROP_KEYS or kl.endswith(METADATA_DROP_SUFFIXES):
                    scrubbed.append(full)
                    continue
                out[k] = clean_obj(v, full)
            return out
        if isinstance(obj, list):
            return [clean_obj(item, f"{prefix}[{i}]") for i, item in enumerate(obj)]
        return obj

    result: dict[str, Any] = {}
    for key, val in payload.items():
        if key in PROTECTED_TOP_KEYS:
            result[key] = val
            continue
        kl = str(key).lower()
        if kl in METADATA_DROP_KEYS or kl.endswith(METADATA_DROP_SUFFIXES):
            scrubbed.append(str(key))
            continue
        result[key] = clean_obj(val, str(key))
    return result, scrubbed


def validate_layout_schema(payload: dict[str, Any], label: str) -> dict[str, Any]:
    nodes = payload.get("nodes")
    edges = payload.get("hyperedges")
    if not isinstance(nodes, list) or not isinstance(edges, list):
        fail(f"{label}: missing nodes or hyperedges array.")
    if not nodes:
        fail(f"{label}: nodes array is empty.")

    node_ids: set[Any] = set()
    for i, node in enumerate(nodes):
        if not isinstance(node, dict):
            fail(f"{label}: nodes[{i}] is not an object.")
        nid = node.get("id")
        if not is_valid_id(nid) or nid in node_ids:
            fail(f"{label}: duplicate or invalid node id at nodes[{i}].")
        if not is_finite_num(node.get("x")) or not is_finite_num(node.get("y")):
            fail(f"{label}: invalid x/y coordinates at nodes[{i}].")
        node_ids.add(nid)

    edge_ids: set[Any] = set()
    levels: set[float] = set()
    min_layer = math.inf
    max_layer = -math.inf
    render_poly_count = 0
    for i, edge in enumerate(edges):
        if not isinstance(edge, dict):
            fail(f"{label}: hyperedges[{i}] is not an object.")
        eid = edge.get("id")
        members = edge.get("nodes")
        layer = edge.get("layer")
        if not is_valid_id(eid) or eid in edge_ids or not isinstance(members, list) or not is_finite_num(layer):
            fail(f"{label}: invalid hyperedge id/nodes/layer at hyperedges[{i}].")
        for mid in members:
            if mid not in node_ids:
                fail(f"{label}: hyperedge {eid} references missing node {mid!r}.")
        lv = float(layer)
        rounded = round(lv)
        if abs(lv - rounded) <= EPSILON:
            lv = float(rounded)
        edge_ids.add(eid)
        levels.add(lv)
        min_layer = min(min_layer, lv)
        max_layer = max(max_layer, lv)
        rp = edge.get("render_polygon")
        if isinstance(rp, list) and len(rp) >= 3:
            render_poly_count += 1

    if not edges:
        min_layer = 0.0
        max_layer = 0.0

    lh = payload.get("layer_heights")
    has_adaptive = isinstance(lh, list) and len(lh) >= 2 and all(is_finite_num(x) for x in lh)
    is_non_uniform = False
    if has_adaptive and len(lh) >= 3:
        d0 = float(lh[1]) - float(lh[0])
        for i in range(2, len(lh)):
            if abs((float(lh[i]) - float(lh[i - 1])) - d0) > 1e-4:
                is_non_uniform = True
                break

    raw_init = payload.get("initial_nodes")
    if not isinstance(raw_init, (list, dict)) or len(raw_init) == 0:
        raw_init = payload.get("initial_xy")
    has_initial_xy = isinstance(raw_init, (list, dict)) and len(raw_init) > 0
    return {
        "nodes": len(nodes),
        "edges": len(edges),
        "layers": len(levels),
        "min_layer": int(min_layer) if min_layer.is_integer() else round(min_layer, 3),
        "max_layer": int(max_layer) if max_layer.is_integer() else round(max_layer, 3),
        "has_adaptive_heights": has_adaptive,
        "is_non_uniform_heights": is_non_uniform,
        "has_initial_xy": has_initial_xy,
        "render_polygons": render_poly_count,
    }


def scan_text_for_leaks(text: str, rel_name: str, *, is_vendor: bool, is_data_json: bool) -> None:
    low = text.lower()
    tokens = VENDOR_DENY_TOKENS_LOWER if is_vendor else DENY_TOKENS_LOWER
    for tok in tokens:
        if tok in low:
            fail(f"Security/denylist violation in {rel_name}: matched forbidden token {tok!r}.")
    if not is_vendor:
        for pat in DENY_REGEXES:
            m = pat.search(text)
            if m:
                fail(f"Security/denylist violation in {rel_name}: matched forbidden pattern {m.group(0)!r}.")
    if is_data_json:
        m = EMAIL_RE.search(text)
        if m:
            fail(f"Raw email-like string detected in {rel_name}: {m.group(0)!r}.")
    if not is_vendor and not is_data_json:
        for pat in ABS_URL_PATTERNS:
            m = pat.search(text)
            if m:
                fail(f"Root-absolute asset URL detected in {rel_name}: {m.group(0)!r}.")
        for pat in EXT_ASSET_PATTERNS:
            m = pat.search(text)
            if m:
                fail(f"External CDN/asset URL detected in {rel_name}: {m.group(0)!r}.")


def patch_html(html: str) -> str:
    if "</head>" not in html:
        fail("viewer_visnotes.html is missing </head> anchor.")
    if "</header>" not in html:
        fail("viewer_visnotes.html is missing </header> anchor.")
    script_anchor = '    <script type="module" src="viewer_visnotes.js"></script>'
    if html.count(script_anchor) != 1:
        fail("viewer_visnotes.html script anchor count != 1.")

    out = html.replace(
        "</head>",
        '    <link rel="icon" href="data:image/svg+xml,%3Csvg xmlns=%27http://www.w3.org/2000/svg%27 viewBox=%270 0 32 32%27%3E%3Cpolygon points=%2716,3 29,10 16,17 3,10%27 fill=%27%230369a1%27/%3E%3Cpolygon points=%2716,11 29,18 16,25 3,18%27 fill=%27%2338bdf8%27 fill-opacity=%270.75%27/%3E%3Cpolygon points=%2716,18 29,24 16,30 3,24%27 fill=%27%234f8f7d%27 fill-opacity=%270.8%27/%3E%3C/svg%3E">\n'
        '    <link rel="stylesheet" href="./pages_catalog.css">\n</head>',
        1,
    )
    out = out.replace("</header>", "</header>\n" + PAGES_BAR_HTML, 1)
    out = out.replace(
        '<button type="button" class="mode-btn" data-color="layer_multi" aria-pressed="true">Layer Multi</button>\n'
        '                        <button type="button" class="mode-btn" data-color="cool_wcag" aria-pressed="false">Cool WCAG</button>',
        '<button type="button" class="mode-btn" data-color="layer_multi" aria-pressed="false">Layer Multi</button>\n'
        '                        <button type="button" class="mode-btn" data-color="cool_wcag" aria-pressed="true">Cool WCAG</button>',
        1,
    )
    out = out.replace('data-color-mode="layer_multi"', 'data-color-mode="cool_wcag"')
    out = out.replace(
        "Layer soft multi (low → high)",
        "Cool WCAG (physical height: low → high)",
    )
    out = out.replace(
        "Sage → Olive → Sand → Terracotta",
        "Deep Navy → Blue → Cerulean (WCAG >= 3:1)",
    )
    out = out.replace(
        "Focus edges (layer soft multi)",
        "Focus edges (cool WCAG physical height)",
    )
    out = out.replace(
        script_anchor,
        PAGES_FOOTER_HTML
        + '\n    <script src="./pages_catalog.js"></script>'
        + '\n    <script type="module" src="./viewer_visnotes.js"></script>',
        1,
    )
    return out


def patch_viewer_js(js: str) -> str:
    if js.count(COLOR_DEFAULT_TARGET) != 1:
        fail("viewer_visnotes.js colorMode default anchor count != 1.")
    if js.count(ZSPACING_SYNC_TARGET) != 1:
        fail("viewer_visnotes.js syncZSpacingControls() anchor count != 1.")
    if js.count(LAUNCH_TARGET) != 1:
        fail("viewer_visnotes.js launch() data-load anchor count != 1.")
    if js.count(READY_TARGET) != 1:
        fail("viewer_visnotes.js __viewerReady anchor count != 1.")
    out = js.replace(COLOR_DEFAULT_TARGET, COLOR_DEFAULT_REPLACEMENT, 1)
    out = out.replace(ZSPACING_SYNC_TARGET, ZSPACING_SYNC_REPLACEMENT, 1)
    out = out.replace(LAUNCH_TARGET, LAUNCH_REPLACEMENT, 1)
    out = out.replace(READY_TARGET, READY_REPLACEMENT, 1)
    return out


def detect_main_repo_root(repo_root: Path) -> Path:
    try:
        res = subprocess.run(
            ["git", "-c", f"safe.directory={repo_root.as_posix()}", "-C", str(repo_root), "rev-parse", "--git-common-dir"],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode == 0 and res.stdout.strip():
            common = Path(res.stdout.strip())
            if not common.is_absolute():
                common = (repo_root / common).resolve()
            else:
                common = common.resolve()
            if common.name == ".git":
                return common.parent
    except OSError:
        pass
    return repo_root.resolve()


def parse_roots(raw_roots: list[str], default_root: Path) -> dict[str, Path]:
    main_root = detect_main_repo_root(default_root)
    roots: dict[str, Path] = {
        "default": default_root.resolve(),
        "main": main_root,
    }
    track_a = main_root / ".worktrees" / "track-a"
    if track_a.is_dir():
        roots["track-a"] = track_a.resolve()
    for item in raw_roots:
        if "=" not in item:
            fail(f"--root must be name=path, got: {item}")
        name, raw_path = item.split("=", 1)
        name = name.strip()
        if not name:
            fail(f"Empty root alias in --root {item}")
        roots[name] = Path(raw_path.strip()).resolve()
    return roots


def current_git_commit(repo_root: Path) -> str:
    try:
        res = subprocess.run(
            ["git", "-c", f"safe.directory={repo_root.as_posix()}", "-C", str(repo_root), "rev-parse", "--short=12", "HEAD"],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode == 0 and res.stdout.strip():
            return res.stdout.strip()
    except OSError:
        pass
    return "unknown"


def verify_output_tree(output_dir: Path) -> dict[str, Any]:
    total_files = 0
    total_bytes = 0
    total_gzip = 0
    file_entries: list[dict[str, Any]] = []
    for path in sorted(output_dir.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(output_dir).as_posix()
        rel_low = rel.lower()
        for bad in ("masuta", "organ_", "enron", "original.json", "layered_hypergraph.json", "layers_hypergraph.json", ".env"):
            if bad in rel_low:
                fail(f"Forbidden filename in output tree: {rel}")
        raw = path.read_bytes()
        is_vendor = rel.startswith("vendor/")
        is_data_json = rel.startswith("data/") and rel.endswith(".json") and rel != "data/catalog.json"
        if path.suffix.lower() in {".html", ".js", ".mjs", ".css", ".json", ".md", ".txt"} or path.name == "LICENSE":
            text = raw.decode("utf-8", errors="strict")
            scan_text_for_leaks(text, rel, is_vendor=is_vendor, is_data_json=is_data_json)
        gz_len = len(gzip.compress(raw, compresslevel=6)) if raw else 0
        total_files += 1
        total_bytes += len(raw)
        total_gzip += gz_len
        file_entries.append({
            "path": rel,
            "bytes": len(raw),
            "gzip_bytes": gz_len,
            "sha256": sha256_bytes(raw),
        })
    return {
        "total_files": total_files,
        "total_bytes": total_bytes,
        "total_gzip_bytes": total_gzip,
        "files": file_entries,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Build the GitHub Pages site from an explicit public allowlist.")
    parser.add_argument("--allowlist", default="tools/pages_allowlist.json", help="Path to public allowlist JSON.")
    parser.add_argument("--output", default="site", help="Output directory for static Pages site.")
    parser.add_argument("--repo-root", default=".", help="Repository root containing viewer_visnotes.{html,js} and vendor/three/.")
    parser.add_argument("--root", action="append", default=[], help="Named data root alias name=path for allowlist source_root entries.")
    parser.add_argument("--minify", action="store_true", help="Minify copied dataset JSON files (values preserved).")
    parser.add_argument("--clean", action="store_true", help="Remove existing output directory before building.")
    args = parser.parse_args()

    repo_root = Path(args.repo_root).resolve()
    allowlist_path = Path(args.allowlist)
    if not allowlist_path.is_absolute():
        allowlist_path = (repo_root / allowlist_path).resolve()
    if not allowlist_path.is_file():
        fail(f"Allowlist file not found: {allowlist_path}")

    raw_allowlist = allowlist_path.read_bytes()
    allowlist = json.loads(raw_allowlist.decode("utf-8"))
    datasets_cfg = allowlist.get("datasets")
    if not isinstance(datasets_cfg, list) or not datasets_cfg:
        fail("Allowlist must contain a non-empty 'datasets' array.")

    roots = parse_roots(args.root, repo_root)
    output_dir = Path(args.output)
    if not output_dir.is_absolute():
        output_dir = (repo_root / output_dir).resolve()

    if args.clean and output_dir.exists():
        # Guard against accidentally wiping repo root or parent directories.
        if output_dir == repo_root or repo_root not in output_dir.parents:
            fail(f"Refusing to --clean unsafe output path: {output_dir}")
        shutil.rmtree(output_dir)

    data_dir = output_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # 1. Copy viewer core assets (source files at repo_root remain untouched).
    src_html = repo_root / "viewer_visnotes.html"
    src_js = repo_root / "viewer_visnotes.js"
    assets_dir = repo_root / "tools" / "pages_assets"
    for req in (src_html, src_js, assets_dir / "pages_catalog.css", assets_dir / "pages_catalog.js"):
        if not req.is_file():
            fail(f"Required asset missing: {req}")

    (output_dir / "index.html").write_text(patch_html(src_html.read_text(encoding="utf-8")), encoding="utf-8", newline="\n")
    (output_dir / "viewer_visnotes.js").write_text(patch_viewer_js(src_js.read_text(encoding="utf-8")), encoding="utf-8", newline="\n")
    shutil.copy2(assets_dir / "pages_catalog.css", output_dir / "pages_catalog.css")
    shutil.copy2(assets_dir / "pages_catalog.js", output_dir / "pages_catalog.js")

    for rel in VENDOR_FILES:
        src = repo_root / rel
        if not src.is_file():
            fail(f"Required vendor file missing: {src}")
        dst = output_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)

    (output_dir / ".nojekyll").write_bytes(b"")

    # 2. Validate, sanitize metadata, and copy allowlisted datasets ONLY.
    seen_ids: set[str] = set()
    catalog_entries: list[dict[str, Any]] = []
    scrubbed_summary: dict[str, list[str]] = {}
    dropped_summary: dict[str, list[str]] = {}
    labels_restored_summary: dict[str, int] = {}

    for entry in datasets_cfg:
        ds_id = str(entry.get("id", "")).strip()
        if not SAFE_ID_RE.match(ds_id) or ds_id in seen_ids:
            fail(f"Invalid or duplicate dataset id: {ds_id!r}")
        seen_ids.add(ds_id)

        source_rel = str(entry.get("source", "")).strip()
        if not source_rel:
            fail(f"Dataset {ds_id} is missing 'source'.")
        if any(tok in ds_id.lower() or tok in source_rel.lower() for tok in DENY_TOKENS_LOWER):
            fail(f"Denylisted dataset id or source rejected: {ds_id} -> {source_rel}")

        root_key = str(entry.get("source_root", "default")).strip() or "default"
        if root_key not in roots:
            fail(f"Dataset {ds_id} references unknown source_root {root_key!r}; pass --root {root_key}=<path>.")
        src_path = (roots[root_key] / source_rel).resolve()
        if not src_path.is_file():
            fail(f"Dataset {ds_id} source file not found: {src_path}")

        src_bytes = src_path.read_bytes()
        src_sha = sha256_bytes(src_bytes)
        payload = json.loads(src_bytes.decode("utf-8"))
        if not isinstance(payload, dict):
            fail(f"Dataset {ds_id} JSON root must be an object.")

        # Explicit non-geometric drops (e.g., unused overlaps array).
        drop_cfg = entry.get("drop_top_keys") or []
        if drop_cfg:
            dropped = drop_explicit_keys(payload, [str(k) for k in drop_cfg], ds_id)
            if dropped:
                dropped_summary[ds_id] = dropped

        # Restore missing node["label"] from sibling verified source (zero geometry change).
        label_src_rel = str(entry.get("label_source") or "").strip()
        if label_src_rel:
            if any(tok in label_src_rel.lower() for tok in DENY_TOKENS_LOWER):
                fail(f"Denylisted label_source rejected: {ds_id} -> {label_src_rel}")
            lroot_key = str(entry.get("label_source_root") or root_key).strip() or root_key
            if lroot_key not in roots:
                fail(f"Dataset {ds_id} references unknown label_source_root {lroot_key!r}.")
            label_path = (roots[lroot_key] / label_src_rel).resolve()
            if not label_path.is_file():
                fail(f"Dataset {ds_id} label_source not found: {label_path}")
            before_geom = json.dumps(
                {
                    "xy": [(n.get("id"), n.get("x"), n.get("y")) for n in payload.get("nodes", [])],
                    "edges": [(e.get("id"), e.get("layer"), e.get("nodes")) for e in payload.get("hyperedges", [])],
                    "lh": payload.get("layer_heights"),
                },
                sort_keys=True,
            )
            label_payload = json.loads(label_path.read_text(encoding="utf-8"))
            restored_count = restore_node_labels(payload, label_payload, ds_id)
            after_geom = json.dumps(
                {
                    "xy": [(n.get("id"), n.get("x"), n.get("y")) for n in payload.get("nodes", [])],
                    "edges": [(e.get("id"), e.get("layer"), e.get("nodes")) for e in payload.get("hyperedges", [])],
                    "lh": payload.get("layer_heights"),
                },
                sort_keys=True,
            )
            if before_geom != after_geom:
                fail(f"Dataset {ds_id}: geometry mutated during label restoration!")
            if restored_count > 0:
                labels_restored_summary[ds_id] = restored_count

        sanitized, scrubbed_keys = scrub_metadata(payload)
        if scrubbed_keys:
            scrubbed_summary[ds_id] = scrubbed_keys

        stats = validate_layout_schema(sanitized, ds_id)

        use_minify = bool(args.minify or entry.get("minify", False))
        if use_minify:
            out_text = json.dumps(sanitized, ensure_ascii=False, separators=(",", ":"))
        else:
            out_text = json.dumps(sanitized, ensure_ascii=False, indent=2) + "\n"
        out_bytes = out_text.encode("utf-8")

        scan_text_for_leaks(out_text, f"data/{ds_id}.json", is_vendor=False, is_data_json=True)

        dst_file = data_dir / f"{ds_id}.json"
        dst_file.write_bytes(out_bytes)

        gz_bytes = len(gzip.compress(out_bytes, compresslevel=6))
        catalog_item: dict[str, Any] = {
            "id": ds_id,
            "file": f"data/{ds_id}.json",
            "name": str(entry.get("name") or ds_id),
            "family_label": str(entry.get("family_label") or entry.get("domain") or "Public Datasets"),
            "domain": str(entry.get("domain") or ""),
            "mode_label": str(entry.get("mode_label") or ""),
            "viewer_label": str(entry.get("viewer_label") or ""),
            "protocol_badge": str(entry.get("protocol_badge") or ""),
            "source_label": str(entry.get("source_label") or ""),
            "license": str(entry.get("license") or ""),
            "z_spacing_mode": str(entry.get("z_spacing_mode") or ("adaptive" if stats["is_non_uniform_heights"] else "uniform")),
            "stats": stats,
            "bytes": len(out_bytes),
            "gzip_bytes": gz_bytes,
            "sha256": sha256_bytes(out_bytes),
            "source_sha256": src_sha,
        }
        for opt_key in ("pair_baseline_id", "pair_target_id", "compare_button_label"):
            if entry.get(opt_key):
                catalog_item[opt_key] = str(entry[opt_key])
        catalog_entries.append(catalog_item)

    # 3. Validate pairing references & default dataset.
    for item in catalog_entries:
        for ref_key in ("pair_baseline_id", "pair_target_id"):
            ref_id = item.get(ref_key)
            if ref_id and ref_id not in seen_ids:
                fail(f"Dataset {item['id']} references missing {ref_key}: {ref_id!r}")

    default_id = str(allowlist.get("default_dataset_id") or catalog_entries[0]["id"])
    if default_id not in seen_ids:
        fail(f"default_dataset_id {default_id!r} is not in datasets list.")

    attributions = allowlist.get("attributions") or []
    catalog_doc = {
        "schema_version": 1,
        "site_title": str(allowlist.get("site_title") or "Layered Hypergraph Visualization Viewer"),
        "default_dataset_id": default_id,
        "public_only": True,
        "datasets": catalog_entries,
        "attributions": attributions,
    }
    catalog_bytes = (json.dumps(catalog_doc, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    (data_dir / "catalog.json").write_bytes(catalog_bytes)

    # 4. Run full output leak scan & emit manifest.json (strictly path-free).
    manifest_path = output_dir / "manifest.json"
    if manifest_path.exists():
        manifest_path.unlink()
    pre_manifest_scan = verify_output_tree(output_dir)

    manifest_doc = {
        "schema_version": 1,
        "source_commit": current_git_commit(repo_root),
        "allowlist_sha256": sha256_bytes(raw_allowlist),
        "dataset_count": len(catalog_entries),
        "default_dataset_id": default_id,
        "total_bytes_before_manifest": pre_manifest_scan["total_bytes"],
        "total_gzip_bytes_before_manifest": pre_manifest_scan["total_gzip_bytes"],
        "scrubbed_metadata_keys": scrubbed_summary,
        "dropped_top_keys": dropped_summary,
        "labels_restored_count": labels_restored_summary,
        "leak_scan_passed": True,
        "files": pre_manifest_scan["files"],
    }
    manifest_text = json.dumps(manifest_doc, ensure_ascii=False, indent=2) + "\n"
    scan_text_for_leaks(manifest_text, "manifest.json", is_vendor=False, is_data_json=False)
    manifest_path.write_text(manifest_text, encoding="utf-8", newline="\n")

    print(
        f"[OK] Built Pages site at {output_dir}: "
        f"{len(catalog_entries)} datasets, {pre_manifest_scan['total_files']} files, "
        f"{pre_manifest_scan['total_bytes'] / (1024 * 1024):.2f} MiB raw, "
        f"{pre_manifest_scan['total_gzip_bytes'] / (1024 * 1024):.2f} MiB gzip."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
