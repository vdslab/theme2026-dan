#!/usr/bin/env python3
"""Offline high-DPI (2x DPR) Before vs. After visual comparison generator.

Captures identical-camera, identical-input WebGL screenshots of:
  - Before (`git show HEAD:viewer_visnotes.html` & `HEAD:viewer_visnotes.js`)
  - WP1    (intermediate WP1 color/adaptive-Z snapshot, if supplied or cached)
  - After  (current working-tree `viewer_visnotes.html` & `viewer_visnotes.js`)

Generates 3 high-resolution comparison figures in
`results/experiments/visnotes_visual_refresh_01/figures/`:
  1. `overall_comparison_overview.png`
     Unselected global overview Before vs. After on
     `dblp_tvcg_c2_repaired` and `cleaned_masuta_separated_c2_repaired` (anonymized).
  2. `overall_comparison_1hop_ab.png`
     1-hop side-by-side (First-fit vs. Proposed) Before vs. After + Accordion Expanded Inset
     on top-ranked `dblp_tvcg_c2_repaired` Hub V68 (Nathalie Henry Riche).
  3. `overall_comparison_visual_ablation.png`
     4-stage Visual Ablation following Qu et al. (2017) Fig. 3:
     Stage 1 Legacy Flat -> Stage 2 +WP1 Color/Z -> Stage 3 +WP3/WP4 3D Architectural
     -> Stage 4 +Accordion Expand & Opaque Slabs.

Completely offline: serves local `vendor/three/` assets via ephemeral 127.0.0.1 HTTP server
and drives headless Chrome/Edge over DevTools Protocol (CDP) via Node.js.
Never overwrites original data, existing viewer JSONs, or past experiment outputs.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
BENCH_CASES_DIR = ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "cases"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / "visnotes_visual_refresh_01"
DEFAULT_WP1_DIR = Path(
    r"C:\Users\shink\.gemini\antigravity-cli\brain\b3abb2c1-984a-432e-8c25-c81ba13c0e0c\scratch\wp1_snapshot"
)

CHROMELESS_CSS_INJECT = """
<style id="visnotes-eval-chromeless">
body.chromeless .top,
body.chromeless .status,
body.chromeless aside,
body.chromeless .pane-head,
body.chromeless .pane-foot { display: none !important; }
body.chromeless .workspace {
    grid-template-columns: minmax(0, 1fr) !important;
    padding: 0 !important;
    gap: 0 !important;
    height: 100vh !important;
}
body.chromeless .panes { gap: 0 !important; height: 100vh !important; }
body.chromeless .pane {
    border: 0 !important;
    border-radius: 0 !important;
    box-shadow: none !important;
    height: 100vh !important;
}
body.chromeless .stage { height: 100vh !important; }
</style>
"""

NODE_CDP_RUNNER = r"""
import { spawn } from "node:child_process";
import { once } from "node:events";
import { existsSync } from "node:fs";
import { mkdir, mkdtemp, readFile, realpath, rm, stat, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, extname, join, normalize, resolve } from "node:path";
import { setTimeout as delay } from "node:timers/promises";

const MIME = {
    ".html": "text/html; charset=utf-8",
    ".js": "text/javascript; charset=utf-8",
    ".mjs": "text/javascript; charset=utf-8",
    ".css": "text/css; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".svg": "image/svg+xml",
    ".png": "image/png",
};

function findChrome() {
    const candidates = [
        process.env.CHROME_BIN,
        join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe"),
        join(process.env["ProgramFiles(x86)"] || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Microsoft/Edge/Application/msedge.exe"),
    ].filter(Boolean);
    for (const c of candidates) {
        if (existsSync(c)) return c;
    }
    throw new Error("Chrome or Edge executable not found. Set CHROME_BIN.");
}

async function main() {
    const configPath = process.argv[2];
    const cfg = JSON.parse(await readFile(configPath, "utf8"));
    const root = resolve(cfg.root);
    const shots = cfg.shots;

    let currentShot = null;
    const htmlCache = new Map();
    const jsCache = new Map();
    const jsonCache = new Map();

    async function loadCached(map, filePath) {
        if (!map.has(filePath)) map.set(filePath, await readFile(filePath));
        return map.get(filePath);
    }

    const server = createServer(async (req, res) => {
        try {
            const urlObj = new URL(req.url, "http://127.0.0.1");
            const pathname = urlObj.pathname;
            if (!currentShot) {
                res.writeHead(503).end("no active shot");
                return;
            }
            if (pathname === "/viewer_visnotes.html") {
                const body = await loadCached(htmlCache, currentShot.viewer_html);
                res.writeHead(200, { "Content-Type": MIME[".html"] }).end(body);
                return;
            }
            if (pathname === "/viewer_visnotes.js") {
                const body = await loadCached(jsCache, currentShot.viewer_js);
                res.writeHead(200, { "Content-Type": MIME[".js"] }).end(body);
                return;
            }
            if (pathname === "/layout_a.json") {
                const body = await loadCached(jsonCache, currentShot.layout_a);
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(body);
                return;
            }
            if (pathname === "/layout_b.json" && currentShot.layout_b) {
                const body = await loadCached(jsonCache, currentShot.layout_b);
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(body);
                return;
            }
            if (pathname.startsWith("/vendor/three/")) {
                const rel = normalize(pathname).replace(/^[/\\]+/, "");
                const abs = resolve(root, rel);
                if (!abs.startsWith(root)) {
                    res.writeHead(403).end();
                    return;
                }
                const info = await stat(abs).catch(() => null);
                if (!info || !info.isFile()) {
                    res.writeHead(404).end();
                    return;
                }
                const ext = extname(abs).toLowerCase();
                res.writeHead(200, { "Content-Type": MIME[ext] || "application/octet-stream" }).end(await readFile(abs));
                return;
            }
            res.writeHead(404).end();
        } catch (err) {
            res.writeHead(500).end(String(err));
        }
    });

    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const chrome = findChrome();
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-batch-"));
    let child, socket;

    async function wait(test, label, timeoutMs = 45_000) {
        const deadline = Date.now() + timeoutMs;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw Error(`Chrome exited with code ${child.exitCode}`);
            const value = await test();
            if (value) return value;
            await delay(100);
        }
        throw Error(`Timed out waiting for: ${label}`);
    }

    try {
        child = spawn(
            chrome,
            [
                "--headless=new",
                "--remote-debugging-port=0",
                "--remote-debugging-address=127.0.0.1",
                "--disable-background-networking",
                "--use-angle=swiftshader",
                "--enable-unsafe-swiftshader",
                `--user-data-dir=${profile}`,
                "about:blank",
            ],
            { windowsHide: true, stdio: "ignore" },
        );
        const portFile = await wait(
            () => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null),
            "DevToolsActivePort",
        );
        const port = portFile.split("\n")[0].trim();
        const tabs = await fetch(`http://127.0.0.1:${port}/json/list`).then((r) => r.json());
        socket = new WebSocket(tabs.find((t) => t.type === "page").webSocketDebuggerUrl);
        await once(socket, "open");

        let seq = 0;
        const pending = new Map();
        socket.addEventListener("message", ({ data }) => {
            const msg = JSON.parse(data);
            if (pending.has(msg.id)) {
                pending.get(msg.id)(msg);
                pending.delete(msg.id);
            }
        });
        function send(method, params = {}) {
            const id = ++seq;
            return new Promise((resolveCall, rejectCall) => {
                const timer = setTimeout(() => {
                    pending.delete(id);
                    rejectCall(Error(`${method} timed out`));
                }, 30_000);
                pending.set(id, (msg) => {
                    clearTimeout(timer);
                    if (msg.error) rejectCall(Error(`${method}: ${msg.error.message}`));
                    else resolveCall(msg.result);
                });
                socket.send(JSON.stringify({ id, method, params }));
            });
        }
        async function evaluate(expression) {
            const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
            if (r.exceptionDetails) throw Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
            return r.result.value;
        }

        await send("Page.enable");

        for (const shot of shots) {
            currentShot = shot;
            await send("Emulation.setDeviceMetricsOverride", {
                width: shot.width,
                height: shot.height,
                deviceScaleFactor: shot.dpr,
                mobile: false,
            });
            const qp = new URLSearchParams();
            qp.set("a", "/layout_a.json");
            if (shot.layout_b) qp.set("b", "/layout_b.json");
            for (const [k, v] of Object.entries(shot.params || {})) {
                if (v !== null && v !== undefined) qp.set(k, String(v));
            }
            const url = `${base}/viewer_visnotes.html?${qp.toString()}`;
            await send("Page.navigate", { url });

            const expectA = JSON.stringify(String(shot.expected_edges_a));
            const expectB = shot.expected_edges_b ? JSON.stringify(String(shot.expected_edges_b)) : "null";
            const expectMemberships = shot.expect_vertex ? (shot.layout_b ? 2 : 1) : 0;

            await wait(
                () => evaluate(`(() => {
                    const st = document.querySelector("#status");
                    if (st?.classList.contains("error")) throw Error(st.textContent);
                    const ca = document.querySelector("#pane-a .counts")?.textContent || "";
                    if (!ca.includes(${expectA})) return false;
                    if (${expectB} !== null) {
                        const cb = document.querySelector("#pane-b .counts")?.textContent || "";
                        if (!cb.includes(${expectB})) return false;
                    }
                    if (${expectMemberships} > 0) {
                        return document.querySelectorAll("#node-details .memberships").length === ${expectMemberships};
                    }
                    return true;
                })()`),
                `render ${shot.id}`,
            );

            // Ensure two full animation frames + WebGL flush
            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(r))))");
            await mkdir(dirname(shot.out), { recursive: true });
            const png = await send("Page.captureScreenshot", { format: "png" });
            await writeFile(shot.out, Buffer.from(png.data, "base64"));
            console.log(`Captured [${shot.id}]: ${shot.out}`);
        }
    } finally {
        socket?.close();
        child?.kill();
        server.close();
        await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
    }
}

main().catch((err) => {
    console.error(err);
    process.exit(1);
});
"""


def anonymize_layout_dict(payload: dict) -> dict:
    """Return an anonymized in-memory copy replacing labels with V_<id> / E_<id>."""
    out = dict(payload)
    out["nodes"] = [
        {**n, "label": f"V_{n['id']}"}
        for n in payload["nodes"]
    ]
    out["hyperedges"] = [
        {**e, "label": f"E_{e['id']}"}
        for e in payload["hyperedges"]
    ]
    return out


def prepare_viewer_assets(version: str, temp_dir: Path, chromeless: bool, wp1_dir: Path | None = None) -> tuple[Path, Path]:
    """Prepare HTML/JS files for `before` (git HEAD), `wp1` (saved snapshot), or `after` (working tree)."""
    tag = f"{version}_{'chromeless' if chromeless else 'full'}"
    vdir = temp_dir / f"viewer_{tag}"
    vdir.mkdir(parents=True, exist_ok=True)
    html_out = vdir / "viewer_visnotes.html"
    js_out = vdir / "viewer_visnotes.js"

    if version == "before":
        html_text = subprocess.check_output(
            ["git", "show", "HEAD:viewer_visnotes.html"], cwd=ROOT
        ).decode("utf-8")
        js_bytes = subprocess.check_output(
            ["git", "show", "HEAD:viewer_visnotes.js"], cwd=ROOT
        )
        if chromeless:
            # Inject exact WP1 chromeless CSS without touching HEAD's rendering JS
            html_text = html_text.replace("</head>", CHROMELESS_CSS_INJECT + "\n</head>", 1)
            html_text = html_text.replace("<body>", '<body class="chromeless">', 1)
        html_out.write_text(html_text, encoding="utf-8")
        js_out.write_bytes(js_bytes)
    elif version == "wp1":
        src_dir = wp1_dir or DEFAULT_WP1_DIR
        if not (src_dir / "viewer_visnotes.html").exists() or not (src_dir / "viewer_visnotes.js").exists():
            raise FileNotFoundError(f"WP1 snapshot not found in {src_dir}")
        shutil.copy2(src_dir / "viewer_visnotes.html", html_out)
        shutil.copy2(src_dir / "viewer_visnotes.js", js_out)
    elif version == "after":
        shutil.copy2(ROOT / "viewer_visnotes.html", html_out)
        shutil.copy2(ROOT / "viewer_visnotes.js", js_out)
    else:
        raise ValueError(f"Unknown viewer version: {version}")
    return html_out, js_out


def capture_batch(shot_specs: list[dict], wp1_dir: Path | None = None) -> list[dict]:
    """Capture a list of screenshot specifications in a single offline headless Chrome session."""
    if not shot_specs:
        return []

    with tempfile.TemporaryDirectory(prefix="visnotes_cdp_") as td:
        td_path = Path(td)
        runner_path = td_path / "runner.mjs"
        runner_path.write_text(NODE_CDP_RUNNER, encoding="utf-8")

        prepared_shots = []
        layout_cache: dict[tuple[str, bool], tuple[Path, int]] = {}

        def resolve_layout(src_path: Path, anonymize_in_json: bool) -> tuple[Path, int]:
            key = (str(src_path.resolve()), anonymize_in_json)
            if key not in layout_cache:
                raw = json.loads(src_path.read_text(encoding="utf-8-sig"))
                n_edges = len(raw["hyperedges"])
                if anonymize_in_json:
                    out_p = td_path / f"anon_{len(layout_cache)}_{src_path.stem}.json"
                    out_p.write_text(
                        json.dumps(anonymize_layout_dict(raw), ensure_ascii=False),
                        encoding="utf-8",
                    )
                    layout_cache[key] = (out_p, n_edges)
                else:
                    layout_cache[key] = (src_path.resolve(), n_edges)
            return layout_cache[key]

        for spec in shot_specs:
            version = spec["version"]
            params = dict(spec.get("params", {}))
            chromeless = str(params.get("chromeless", "0")) == "1"
            html_p, js_p = prepare_viewer_assets(version, td_path, chromeless=chromeless, wp1_dir=wp1_dir)

            # For `before` (HEAD), anonymize JSON in memory if requested since HEAD lacks ?anonymize=1
            anon_in_json = bool(spec.get("anonymize_json", False)) or (
                version == "before" and str(params.get("anonymize", "0")) == "1"
            )
            la_path, edges_a = resolve_layout(Path(spec["layout_a"]), anon_in_json)
            lb_path, edges_b = (
                resolve_layout(Path(spec["layout_b"]), anon_in_json)
                if spec.get("layout_b")
                else (None, None)
            )
            prepared_shots.append(
                {
                    "id": spec["id"],
                    "viewer_html": str(html_p),
                    "viewer_js": str(js_p),
                    "layout_a": str(la_path),
                    "layout_b": str(lb_path) if lb_path else None,
                    "expected_edges_a": edges_a,
                    "expected_edges_b": edges_b,
                    "expect_vertex": "vertex" in params and params["vertex"] is not None,
                    "params": params,
                    "width": int(spec.get("width", 860)),
                    "height": int(spec.get("height", 620)),
                    "dpr": float(spec.get("dpr", 2)),
                    "out": str(Path(spec["out"]).resolve()),
                }
            )

        cfg_path = td_path / "config.json"
        cfg_path.write_text(
            json.dumps({"root": str(ROOT), "shots": prepared_shots}, indent=2),
            encoding="utf-8",
        )
        subprocess.run(["node", str(runner_path), str(cfg_path)], cwd=str(ROOT), check=True)

    # Sanity-verify every generated image is non-empty and not blank white
    reports = []
    for spec in shot_specs:
        out_p = Path(spec["out"])
        im = Image.open(out_p).convert("RGB")
        arr = np.asarray(im, dtype=np.float32)
        non_bg = float(np.mean(np.max(np.abs(arr - np.array([248.0, 250.0, 252.0])), axis=-1) > 8.0))
        if non_bg < 0.005:
            raise RuntimeError(f"Captured image appears blank/white ({non_bg:.4f}): {out_p}")
        reports.append(
            {
                "id": spec["id"],
                "out": str(out_p),
                "size_px": [im.width, im.height],
                "non_bg_fraction": round(non_bg, 4),
            }
        )
    return reports


def build_shot_plan(
    cap_dir: Path,
    hub_id: int = 68,
    expand_val: float = 2.2,
    ablation_hub_id: int | None = None,
) -> dict[str, list[dict]]:
    """Define identical-camera capture specs for Before, WP1, and After."""
    ab_hub = ablation_hub_id if ablation_hub_id is not None else hub_id

    dblp_ff = BENCH_CASES_DIR / "dblp_tvcg_c2_repaired" / "greedy-input" / "deterministic" / "layout.json"
    dblp_pr = BENCH_CASES_DIR / "dblp_tvcg_c2_repaired" / "proj35_4dir_w10" / "seed-0" / "layout.json"
    masuta_pr = BENCH_CASES_DIR / "cleaned_masuta_separated_c2_repaired" / "proj35_4dir_w10" / "seed-0" / "layout.json"

    base_single = {"width": 860, "height": 620, "dpr": 2}
    base_ab = {"width": 1440, "height": 620, "dpr": 2}
    base_ablation = {"width": 840, "height": 600, "dpr": 2}

    before_shots = [
        # Overview Before
        {
            "id": "overview_dblp_before",
            "version": "before",
            "layout_a": dblp_pr,
            "params": {"theme": "light", "style": "focus", "chromeless": "1", "cues": "1"},
            **base_single,
            "out": cap_dir / "overview_dblp_before.png",
        },
        {
            "id": "overview_masuta_before",
            "version": "before",
            "layout_a": masuta_pr,
            "anonymize_json": True,
            "params": {"theme": "light", "style": "focus", "chromeless": "1", "cues": "1", "anonymize": "1"},
            **base_single,
            "out": cap_dir / "overview_masuta_before.png",
        },
        # 1-hop A/B Before (side-by-side in single capture for exact matching camera/aspect)
        {
            "id": "1hop_ab_before",
            "version": "before",
            "layout_a": dblp_ff,
            "layout_b": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(hub_id),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
            },
            **base_ab,
            "out": cap_dir / "1hop_ab_before.png",
        },
        # Visual Ablation Stage 1: Legacy Flat (HEAD) on Proposed 1-hop
        {
            "id": "ablation_s1_legacy",
            "version": "before",
            "layout_a": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(ab_hub),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
            },
            **base_ablation,
            "out": cap_dir / "ablation_s1_legacy.png",
        },
    ]

    wp1_shots = [
        # Visual Ablation Stage 2: WP1 (Layer-independent 12-color + Adaptive Z, still flat unlit)
        {
            "id": "ablation_s2_wp1",
            "version": "wp1",
            "layout_a": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(ab_hub),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
            },
            **base_ablation,
            "out": cap_dir / "ablation_s2_wp1.png",
        },
    ]

    after_shots = [
        # Overview After
        {
            "id": "overview_dblp_after",
            "version": "after",
            "layout_a": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
                "lang": "en",
            },
            **base_single,
            "out": cap_dir / "overview_dblp_after.png",
        },
        {
            "id": "overview_masuta_after",
            "version": "after",
            "layout_a": masuta_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
                "anonymize": "1",
                "lang": "en",
            },
            **base_single,
            "out": cap_dir / "overview_masuta_after.png",
        },
        # 1-hop A/B After (First-fit vs Proposed side-by-side)
        {
            "id": "1hop_ab_after",
            "version": "after",
            "layout_a": dblp_ff,
            "layout_b": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(hub_id),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
                "lang": "en",
            },
            **base_ab,
            "out": cap_dir / "1hop_ab_after.png",
        },
        # 1-hop After Accordion Expanded + Opaque Slab Inset (Proposed)
        {
            "id": "1hop_after_expanded_inset",
            "version": "after",
            "layout_a": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(hub_id),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
                "expand": f"{expand_val:.2f}",
                "opaque": "1",
                "lang": "en",
            },
            "width": 900,
            "height": 620,
            "dpr": 2,
            "out": cap_dir / "1hop_after_expanded_inset.png",
        },
        # Visual Ablation Stage 3: WP3/WP4 3D Architectural Model (default translucent slabs)
        {
            "id": "ablation_s3_wp34",
            "version": "after",
            "layout_a": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(ab_hub),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
                "lang": "en",
            },
            **base_ablation,
            "out": cap_dir / "ablation_s3_wp34.png",
        },
        # Visual Ablation Stage 4: + Accordion Expand & Opaque Slabs
        {
            "id": "ablation_s4_expand_opaque",
            "version": "after",
            "layout_a": dblp_pr,
            "params": {
                "theme": "light",
                "style": "focus",
                "vertex": str(ab_hub),
                "focuszoom": "1",
                "chromeless": "1",
                "cues": "1",
                "az": "45",
                "el": "35",
                "expand": f"{expand_val:.2f}",
                "opaque": "1",
                "lang": "en",
            },
            **base_ablation,
            "out": cap_dir / "ablation_s4_expand_opaque.png",
        },
    ]

    return {"before": before_shots, "wp1": wp1_shots, "after": after_shots}


def _style_image_ax(ax, img_path: Path, border_color: str = "#cbd5e1", lw: float = 1.2) -> None:
    im = Image.open(img_path).convert("RGB")
    ax.imshow(im)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(border_color)
        sp.set_linewidth(lw)


def _badge(ax, text: str, bg: str, fg: str = "#ffffff", x: float = 0.02, y: float = 0.96) -> None:
    ax.text(
        x,
        y,
        text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.8,
        fontweight="bold",
        color=fg,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=bg, edgecolor="none", alpha=0.92),
    )


def compose_overview_figure(cap_dir: Path, fig_dir: Path) -> Path:
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(13.6, 9.6), dpi=240, facecolor="#ffffff")
    gs = fig.add_gridspec(2, 2, wspace=0.055, hspace=0.16, left=0.025, right=0.975, top=0.885, bottom=0.045)

    fig.text(
        0.5,
        0.968,
        "Global Overview Comparison (Unselected State): Before vs. After Visual Refresh",
        ha="center",
        va="top",
        fontsize=14.2,
        fontweight="bold",
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.928,
        "Identical layouts (proj35_4dir_w10/seed-0), identical viewpoint (az = 45°, el = 35°), 2× DPR offline WebGL captures",
        ha="center",
        va="top",
        fontsize=9.6,
        color="#475569",
    )

    panels = [
        (
            0, 0,
            cap_dir / "overview_dblp_before.png",
            "DBLP TVCG (C2-repaired · 1,008 V, 429 E, K = 10)",
            "BEFORE (Legacy Flat · HEAD)",
            "#64748b",
            "Unlit flat polygons · fixed Z = 0.01 · no hub pillars",
        ),
        (
            0, 1,
            cap_dir / "overview_dblp_after.png",
            "DBLP TVCG (C2-repaired · 1,008 V, 429 E, K = 10)",
            "AFTER (WP3/WP4 3D Architectural)",
            "#0f766e",
            "Soft 3-pt lighting · adaptive Z · base pedestal · top-8 hub pillars",
        ),
        (
            1, 0,
            cap_dir / "overview_masuta_before.png",
            "Masuta-Sep (C2-repaired, Anonymized · 454 V, 375 E, K = 40)",
            "BEFORE (Legacy Flat · HEAD)",
            "#64748b",
            "40 full-area stacked layer boxes obscure internal structure",
        ),
        (
            1, 1,
            cap_dir / "overview_masuta_after.png",
            "Masuta-Sep (C2-repaired, Anonymized · 454 V, 375 E, K = 40)",
            "AFTER (WP3/WP4 Adaptive High-K)",
            "#0f766e",
            "Adaptive K > 25 thinning (pedestal + ticks) · top-8 hub pillars",
        ),
    ]

    for r, c, img_p, title, badge_txt, badge_bg, subtitle in panels:
        ax = fig.add_subplot(gs[r, c])
        _style_image_ax(ax, img_p, border_color="#0f766e" if c == 1 else "#94a3b8", lw=1.4 if c == 1 else 1.0)
        _badge(ax, badge_txt, badge_bg)
        ax.set_title(title, fontsize=10.2, fontweight="bold", color="#0f172a", pad=6)
        ax.set_xlabel(subtitle, fontsize=8.6, color="#334155", labelpad=4)

    out_path = fig_dir / "overall_comparison_overview.png"
    fig.savefig(out_path, dpi=240, facecolor="#ffffff")
    plt.close(fig)
    return out_path


def compose_1hop_ab_figure(cap_dir: Path, fig_dir: Path, hub_id: int = 68, hub_label: str = "Nathalie Henry Riche") -> Path:
    """Compose Before (2-pane A/B) vs After (2-pane A/B + Accordion Expanded Inset)."""
    plt.rcParams.update({"font.family": "DejaVu Sans"})

    # Split side-by-side 2-pane captures cleanly at horizontal midpoint so each pane gets crisp labels
    im_before = Image.open(cap_dir / "1hop_ab_before.png").convert("RGB")
    im_after = Image.open(cap_dir / "1hop_ab_after.png").convert("RGB")
    im_inset = Image.open(cap_dir / "1hop_after_expanded_inset.png").convert("RGB")

    bw, bh = im_before.size
    aw, ah = im_after.size
    b_left = im_before.crop((0, 0, bw // 2, bh))
    b_right = im_before.crop((bw // 2, 0, bw, bh))
    a_left = im_after.crop((0, 0, aw // 2, ah))
    a_right = im_after.crop((aw // 2, 0, aw, ah))

    fig = plt.figure(figsize=(15.8, 9.6), dpi=240, facecolor="#ffffff")
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 1.12], wspace=0.055, hspace=0.18, left=0.02, right=0.98, top=0.875, bottom=0.045)

    fig.text(
        0.5,
        0.968,
        f"1-Hop Side-by-Side Comparison (First-fit vs. Proposed) — DBLP TVCG (C2-repaired) Hub V{hub_id} ({hub_label})",
        ha="center",
        va="top",
        fontsize=13.8,
        fontweight="bold",
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.928,
        "7 incident polygons · Hub Span: 6 → 1 (−83.3%, L0–L6 → L6–L7) · Hub Penetration P_hub: 3 → 0 (100% eliminated) · Identical camera (az = 45°, el = 35°)",
        ha="center",
        va="top",
        fontsize=9.5,
        color="#334155",
    )

    # Row 0 Col 0: Before First-fit
    ax00 = fig.add_subplot(gs[0, 0])
    ax00.imshow(b_left)
    ax00.set_xticks([]); ax00.set_yticks([])
    for sp in ax00.spines.values(): sp.set_edgecolor("#94a3b8"); sp.set_linewidth(1.1)
    _badge(ax00, "BEFORE · First-fit (Span 6, P_hub = 3)", "#64748b")
    ax00.set_title("(a) Before — First-fit Baseline (HEAD)", fontsize=10.2, fontweight="bold", color="#334155", pad=6)
    ax00.set_xlabel("Flat unlit slabs · 1px lines · blue layer-fill clutter", fontsize=8.4, color="#475569", labelpad=4)

    # Row 0 Col 1: Before Proposed
    ax01 = fig.add_subplot(gs[0, 1])
    ax01.imshow(b_right)
    ax01.set_xticks([]); ax01.set_yticks([])
    for sp in ax01.spines.values(): sp.set_edgecolor("#94a3b8"); sp.set_linewidth(1.1)
    _badge(ax01, "BEFORE · Proposed (Span 1, P_hub = 0)", "#64748b")
    ax01.set_title("(b) Before — Proposed (HEAD)", fontsize=10.2, fontweight="bold", color="#334155", pad=6)
    ax01.set_xlabel("6/7 edges change color vs. (a) · Z=0.01 pancake compression", fontsize=8.4, color="#be123c", labelpad=4)

    # Row 0 Col 2: Diagnostic callout card explaining Before vs After fixes
    ax02 = fig.add_subplot(gs[0, 2])
    ax02.set_facecolor("#f8fafc")
    ax02.set_xticks([]); ax02.set_yticks([])
    for sp in ax02.spines.values(): sp.set_edgecolor("#cbd5e1"); sp.set_linewidth(1.1)
    ax02.set_title("Key Visual Refresh Improvements", fontsize=10.2, fontweight="bold", color="#0f172a", pad=6)
    bullets = [
        ("1. Edge Identity Color Lock", "Before: 6/7 edges swapped hue across A/B.\nAfter: 100% deterministic 12-color lock (id-based)."),
        ("2. Adaptive Z & Architectural 3D", "Before: fixed Z=0.01 caused pancake overlap.\nAfter: adaptive Z + soft 3-pt lighting + 3D ribbons."),
        ("3. Pillar & Depth Cue Clarity", "Before: 1px lines + noisy blue layer fills.\nAfter: crimson cylinder + white halo + span bracket."),
        ("4. Accordion Focus Expansion", "Local Focus-band Z-stretch (2.2×) + opaque slabs\nresolve dense 2-layer stacks cleanly (panel e)."),
    ]
    y_pos = 0.90
    for head, desc in bullets:
        ax02.text(0.06, y_pos, head, transform=ax02.transAxes, fontsize=9.2, fontweight="bold", color="#0f766e", va="top")
        ax02.text(0.06, y_pos - 0.065, desc, transform=ax02.transAxes, fontsize=8.2, color="#334155", va="top", linespacing=1.32)
        y_pos -= 0.225

    # Row 1 Col 0: After First-fit
    ax10 = fig.add_subplot(gs[1, 0])
    ax10.imshow(a_left)
    ax10.set_xticks([]); ax10.set_yticks([])
    for sp in ax10.spines.values(): sp.set_edgecolor("#0f766e"); sp.set_linewidth(1.4)
    _badge(ax10, "AFTER · First-fit (Span 6, P_hub = 3)", "#0369a1")
    ax10.set_title("(c) After — First-fit (WP3/WP4)", fontsize=10.2, fontweight="bold", color="#0f172a", pad=6)
    ax10.set_xlabel("Consistent edge hues · 3D ribbons · right-side span bracket", fontsize=8.4, color="#334155", labelpad=4)

    # Row 1 Col 1: After Proposed
    ax11 = fig.add_subplot(gs[1, 1])
    ax11.imshow(a_right)
    ax11.set_xticks([]); ax11.set_yticks([])
    for sp in ax11.spines.values(): sp.set_edgecolor("#0f766e"); sp.set_linewidth(1.4)
    _badge(ax11, "AFTER · Proposed (Span 1, P_hub = 0)", "#0f766e")
    ax11.set_title("(d) After — Proposed (WP3/WP4)", fontsize=10.2, fontweight="bold", color="#0f766e", pad=6)
    ax11.set_xlabel("7/7 exact color match vs. (c) · compact band + clear halo pillar", fontsize=8.4, color="#0f766e", labelpad=4)

    # Row 1 Col 2: After Proposed Expanded + Opaque Inset
    ax12 = fig.add_subplot(gs[1, 2])
    ax12.imshow(im_inset)
    ax12.set_xticks([]); ax12.set_yticks([])
    for sp in ax12.spines.values(): sp.set_edgecolor("#be123c"); sp.set_linewidth(1.5)
    _badge(ax12, "AFTER · Accordion 2.2× + Opaque Slabs", "#be123c")
    ax12.set_title("(e) Expanded Focus Detail Inset", fontsize=10.2, fontweight="bold", color="#be123c", pad=6)
    ax12.set_xlabel("Local Z-stretch separates L6–L7 slabs with crisp occlusion", fontsize=8.4, color="#334155", labelpad=4)

    out_path = fig_dir / "overall_comparison_1hop_ab.png"
    fig.savefig(out_path, dpi=240, facecolor="#ffffff")
    plt.close(fig)
    return out_path


def compose_visual_ablation_figure(cap_dir: Path, fig_dir: Path, hub_id: int = 68, hub_label: str = "Nathalie Henry Riche") -> Path:
    """Compose 4-stage Visual Ablation (Qu et al. 2017 Fig. 3 style)."""
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(17.2, 5.1), dpi=240, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 4, wspace=0.05, left=0.015, right=0.985, top=0.80, bottom=0.105)

    fig.text(
        0.5,
        0.955,
        f"Four-Stage Visual Ablation (following Qu et al. 2017, Fig. 3) — DBLP TVCG (C2-repaired) Hub V{hub_id} ({hub_label})",
        ha="center",
        va="top",
        fontsize=13.2,
        fontweight="bold",
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.885,
        "Identical Proposed layout (proj35_4dir_w10/seed-0, 7 polygons, L6–L7), identical camera (az = 45°, el = 35°), 2× DPR WebGL captures",
        ha="center",
        va="top",
        fontsize=9.2,
        color="#475569",
    )

    stages = [
        (
            cap_dir / "ablation_s1_legacy.png",
            "Stage 1 · Legacy Flat",
            "#64748b",
            "(a) Legacy Flat (HEAD)",
            "Unlit basic fill · 1px lines\nFixed Z = 0.01 · layer-order hue",
        ),
        (
            cap_dir / "ablation_s2_wp1.png",
            "Stage 2 · +WP1 Color/Z",
            "#d97706",
            "(b) + WP1 Color & Adaptive Z",
            "12-color edge-ID lock\nAdaptive Z-step · still unlit flat",
        ),
        (
            cap_dir / "ablation_s3_wp34.png",
            "Stage 3 · +WP3/WP4 3D",
            "#0369a1",
            "(c) + WP3/WP4 3D Architectural",
            "3-pt lighting · extruded slabs\n3D ribbons · cylinder + halo + bracket",
        ),
        (
            cap_dir / "ablation_s4_expand_opaque.png",
            "Stage 4 · +Expand & Opaque",
            "#0f766e",
            "(d) + Accordion 2.2× & Opaque",
            "Local Focus Z-stretch (2.2×)\nOpaque slabs · crisp occlusion",
        ),
    ]

    for idx, (img_p, badge_txt, badge_bg, title, caption) in enumerate(stages):
        ax = fig.add_subplot(gs[0, idx])
        _style_image_ax(ax, img_p, border_color=badge_bg if idx >= 2 else "#94a3b8", lw=1.4 if idx >= 2 else 1.0)
        _badge(ax, badge_txt, badge_bg)
        ax.set_title(title, fontsize=9.8, fontweight="bold", color="#0f172a", pad=6)
        ax.set_xlabel(caption, fontsize=8.2, color="#334155", labelpad=5)

    out_path = fig_dir / "overall_comparison_visual_ablation.png"
    fig.savefig(out_path, dpi=240, facecolor="#ffffff")
    plt.close(fig)
    return out_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate overall Before vs. After visual comparison figures.")
    parser.add_argument(
        "--mode",
        choices=("before", "after", "compose", "all"),
        default="all",
        help="Capture phase to execute",
    )
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--wp1-dir", type=Path, default=DEFAULT_WP1_DIR)
    parser.add_argument("--hub-id", type=int, default=68)
    parser.add_argument("--hub-label", type=str, default="Nathalie Henry Riche")
    parser.add_argument("--expand", type=float, default=2.2)
    args = parser.parse_args(argv)

    cap_dir = args.out_dir / "captures"
    fig_dir = args.out_dir / "figures"
    cap_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    plan = build_shot_plan(cap_dir, hub_id=args.hub_id, expand_val=args.expand)
    manifest: dict[str, object] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "mode": args.mode,
        "hub_id": args.hub_id,
        "hub_label": args.hub_label,
        "expand": args.expand,
        "captures": [],
        "figures": [],
    }

    if args.mode in ("before", "all"):
        shots = list(plan["before"])
        if (args.wp1_dir / "viewer_visnotes.js").exists():
            shots.extend(plan["wp1"])
        manifest["captures"].extend(capture_batch(shots, wp1_dir=args.wp1_dir))

    if args.mode in ("after", "all"):
        manifest["captures"].extend(capture_batch(plan["after"], wp1_dir=args.wp1_dir))

    if args.mode in ("compose", "all"):
        f1 = compose_overview_figure(cap_dir, fig_dir)
        f2 = compose_1hop_ab_figure(cap_dir, fig_dir, hub_id=args.hub_id, hub_label=args.hub_label)
        f3 = compose_visual_ablation_figure(cap_dir, fig_dir, hub_id=args.hub_id, hub_label=args.hub_label)
        manifest["figures"] = [str(f1), str(f2), str(f3)]
        print("Generated comparison figures:")
        for p in (f1, f2, f3):
            print("  ", p)

    man_path = args.out_dir / f"overall_comparison_manifest_{args.mode}.json"
    man_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
