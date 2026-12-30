"""~60-second anonymized demo video recording pipeline matching final CVD-safe paper figures.

Storyboard (1,800 frames @ 30 FPS = 60.0 s, 1280x720 H.264 MP4):
  1. 00-04s (4s):  Title card (clean academic wording, anonymized)
  2. 04-14s (10s): T1 Linked dual-viewport comparison (Qu uniform vs. Free-2.5D + WF at H_ref)
  3. 14-24s (10s): T2 Z-slice reveal (DBLP-TPAMI '13-'20 seed 4: full stack -> L1-L5)
  4. 24-34s (10s): T3a 1-hop close-up: Shuicheng Yan (Okabe-Ito frosted glass) + live hover tooltip
  5. 34-44s (10s): T3b 1-hop close-up: Hanspeter Pfister (Okabe-Ito frosted glass) + live hover tooltip
  6. 44-56s (12s): T4 Zero-jump fixed-camera hub switch (Qu -> Wu -> Liu -> Qu) with active hub label
  7. 56-60s (4s):  Closing summary card (clean academic wording, anonymized)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
import threading
import time
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]


def _find_default_ffmpeg() -> Path:
    which = shutil.which("ffmpeg")
    if which:
        return Path(which)
    local_app = os.environ.get("LOCALAPPDATA", "")
    if local_app:
        cand = Path(local_app) / r"Microsoft\WinGet\Packages\Gyan.FFmpeg_Microsoft.Winget.Source_8wekyb3d8bbwe\ffmpeg-9.1-full_build\bin\ffmpeg.exe"
        if cand.is_file():
            return cand
    return Path("ffmpeg.exe")


DEFAULT_FFMPEG = _find_default_ffmpeg()
DEFAULT_FFPROBE = DEFAULT_FFMPEG.with_name("ffprobe.exe")
DEFAULT_MAIN_REPO = ROOT.parents[1] if ROOT.parent.name == ".worktrees" else ROOT

FPS = 30
AUDIT_SEAM = "    const params = new URLSearchParams(window.location.search);"

# Synchronized Okabe-Ito CVD-safe palette matching capture_story_preview.mjs.
YAN_EXPLICIT = (
    "276:b0182b,273:b0182b,254:b0182b,266:b0182b,274:b0182b,"
    "259:0068b4,255:0068b4,256:0068b4,261:0068b4,275:0068b4,"
    "100:e69f00,258:e69f00,270:7d4e91"
)
YAN_HIGHLIGHT = "276,273,254,266,274,259,255,100"

PFISTER_EXPLICIT = (
    "775:e69f00,1018:e69f00,902:e69f00,"
    "861:0068b4,1034:0068b4,954:0068b4,903:0068b4,990:0068b4,"
    "552:7d4e91,333:7d4e91,382:b0182b,500:b0182b"
)
PFISTER_HIGHLIGHT = "775,1018,902,861,1034,954,903,990,552,333,382,500"

QWL_EXPLICIT = "1005:b0182b,1322:b0182b,934:b0182b,124:0068b4,43:0068b4,612:0068b4,5:0068b4"
QWL_SHARED = "1005,1322,934"


def fill_slate_defaults(layout_path: Path, node_ids: list[int], explicit: str, default_hex: str = "6e85a8") -> str:
    data = json.loads(layout_path.read_text(encoding="utf-8"))
    mapping: dict[str, str] = {}
    for pair in explicit.split(","):
        if ":" in pair:
            k, v = pair.split(":", 1)
            mapping[k] = v
    id_set = set(node_ids)
    for e in data.get("hyperedges", []):
        if id_set.intersection(e.get("nodes", [])) and str(e["id"]) not in mapping:
            mapping[str(e["id"])] = default_hex
    return ",".join(f"{k}:{v}" for k, v in mapping.items())


def find_browser() -> str:
    candidates = [
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    ]
    for path in candidates:
        if Path(path).is_file():
            return path
    raise FileNotFoundError("Neither Microsoft Edge nor Google Chrome was found.")


def ease_in_out_cubic(t: float) -> float:
    t = max(0.0, min(1.0, t))
    if t < 0.5:
        return 4.0 * t * t * t
    return 1.0 - ((-2.0 * t + 2.0) ** 3) / 2.0


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_storyboard(
    tpami_qu_rel: str,
    tpami_s4_rel: str,
    vispub_rel: str,
    yan_fg: str,
    pfister_fg: str,
    qwl_fg: str,
) -> list[dict[str, Any]]:
    """Return deterministic 60.0-second (1,800-frame @ 30 FPS) T1-T4 storyboard."""
    # Shot 2 (T1): 10s (300f @ 30fps) linked dual-viewport rotation: Qu uniform vs Free-2.5D + WF
    s2_frames = [
        {
            "az": round(45.0 + 135.0 * ease_in_out_cubic(i / 299.0), 3),
            "el": round(34.0 + 5.0 * math.sin(2.0 * math.pi * (i / 299.0)), 3),
        }
        for i in range(300)
    ]

    # Shot 3 (T2): 10s (300f) TPAMI seed 4 full stack -> L1-L5 5-layer Z-slice reveal
    s3_frames = []
    for i in range(300):
        u = i / 299.0
        az = 45.0 + 36.0 * ease_in_out_cubic(u)
        if i < 65:
            low, high = 0, 38
        elif i < 160:
            p = ease_in_out_cubic((i - 65) / 95.0)
            low = round(1 * p)
            high = round(38 - 33 * p)
        else:
            low, high = 1, 5
        s3_frames.append({"az": round(az, 3), "el": 34.0, "low": low, "high": high})

    # Shot 4 (T3a): 10s (300f) S. Yan L0-L9 close-up + live hover tooltip on edge 273 (i=90..235)
    s4a_frames = [
        {
            "az": round(118.0 + 16.0 * math.sin(math.pi * (i / 299.0)), 3),
            "el": 31.0,
            "hover_edge": 273 if 90 <= i <= 235 else None,
        }
        for i in range(300)
    ]

    # Shot 5 (T3b): 10s (300f) H. Pfister L10-L25 close-up + live hover tooltip on edge 861 (UpSet, i=90..235)
    s4b_frames = [
        {
            "az": round(48.0 + 14.0 * math.sin(math.pi * (i / 299.0)), 3),
            "el": 30.0,
            "hover_edge": 861 if 90 <= i <= 235 else None,
        }
        for i in range(300)
    ]

    # Shot 6 (T4): 12s (360f) Zero-jump locked camera hub switch (Qu -> Wu -> Liu -> Qu) w/ live active-hub caption
    s5_frames = []
    for i in range(360):
        if i < 95:
            vertex, cap = "1037", "T4. Zero-jump hub switch (Δy = 0 px) · Active hub: Huamin Qu (L6–32)"
        elif i < 190:
            vertex, cap = "2832", "T4. Zero-jump hub switch (Δy = 0 px) · Active hub: Yingcai Wu (L1–27)"
        elif i < 285:
            vertex, cap = "2365", "T4. Zero-jump hub switch (Δy = 0 px) · Active hub: Shixia Liu (L6–34)"
        else:
            vertex, cap = "1037", "T4. Zero-jump hub switch (Δy = 0 px) · Active hub: Huamin Qu (L6–32)"
        s5_frames.append({"az": 45.0, "el": 32.0, "vertex": vertex, "caption": cap})

    return [
        {
            "id": "card_intro",
            "kind": "card",
            "seconds": 4.0,
            "frame_count": 120,
            "title": "Compact 2.5D Hypergraph Layouts",
            "subtitle": "Interactive Exploration Demo (T1–T4, Anonymized)",
            "note": "Fixed-height reference space · Live WebGL rendering · CVD-safe frosted focus",
        },
        {
            "id": "t1_dual_compare",
            "kind": "webgl",
            "seconds": 10.0,
            "frame_count": 300,
            "layout_key": "dual_tpami",
            "lock_tpami_dual_href": True,
            "dual_labels": ["Qu et al. (2017), uniform (K = 58)", "Free-2.5D + WF (K = 39)"],
            "query": "?a=/_tpami_qu.json&b=/_tpami_s4.json&cues=1&cagemode=none&cuelabels=0&anonymize=0&spacing=1.0&pierce=1&color=cool_wcag&outlinescale=1.15&dotscale=1.15&zspacing=adaptive&chromeless=1&lang=en",
            "caption": "T1. Synchronized dual-viewport comparison · DBLP-TPAMI '13–'20 (equal H_ref)",
            "frames": s2_frames,
        },
        {
            "id": "t2_zslice_reveal",
            "kind": "webgl",
            "seconds": 10.0,
            "frame_count": 300,
            "layout_key": "tpami_s4",
            "query": "?a=/_tpami_s4.json&cues=1&cagemode=none&cuelabels=0&anonymize=0&spacing=1.0&zghost=1&color=cool_wcag&outlinescale=1.15&dotscale=1.15&chromeless=1&lang=en",
            "caption": "T2. Z-slice reveal · DBLP-TPAMI '13–'20 (L0–L38 → L1–L5, +38.4 pp core)",
            "frames": s3_frames,
        },
        {
            "id": "t3a_closeup_yan",
            "kind": "webgl",
            "seconds": 10.0,
            "frame_count": 300,
            "layout_key": "tpami_s4",
            "closeup": {"vertex": 285, "loH": 0, "hiH": 9, "az": 118, "el": 31, "fill": 0.78},
            "query": (
                "?a=/_tpami_s4.json&style=focus&vertex=285&cues=1&cagemode=none&cuelabels=0"
                "&ctxpillars=0&bracket=simple&focuscolor=category&focusalpha=0.38&focussat=0.85"
                f"&focusgroups={yan_fg}&highlightedges={YAN_HIGHLIGHT}"
                "&low=0&high=9&zghost=1&anonymize=0&spacing=1.0&pierce=0&focuszoom=0"
                "&color=cool_wcag&chromeless=1&lang=en"
            ),
            "caption": "T3a. 1-hop close-up & hover tooltip · Shuicheng Yan (L0–L9, 6-author ribbon)",
            "frames": s4a_frames,
        },
        {
            "id": "t3b_closeup_pfister",
            "kind": "webgl",
            "seconds": 10.0,
            "frame_count": 300,
            "layout_key": "vispub_s0",
            "closeup": {"vertex": 956, "loH": 10, "hiH": 25, "az": 48, "el": 30, "fill": 0.80},
            "query": (
                "?a=/_vispub_s0.json&style=focus&vertex=956&cues=1&cagemode=none&cuelabels=0"
                "&ctxpillars=0&bracket=simple&focuscolor=category&focusalpha=0.38&focussat=0.85"
                f"&focusgroups={pfister_fg}&highlightedges={PFISTER_HIGHLIGHT}"
                "&low=10&high=25&zghost=1&anonymize=0&spacing=1.0&pierce=0&focuszoom=0"
                "&color=cool_wcag&chromeless=1&lang=en"
            ),
            "caption": "T3b. 1-hop close-up & hover tooltip · Hanspeter Pfister (L10–L25, UpSet & Connectomics)",
            "frames": s4b_frames,
        },
        {
            "id": "t4_hub_switch_zero_jump",
            "kind": "webgl",
            "seconds": 12.0,
            "frame_count": 360,
            "layout_key": "vispub_s0",
            "lock_union_hubs": [1037, 2832, 2365],
            "lock_shared_ids": [1005, 1322, 934],
            "query": (
                "?a=/_vispub_s0.json&style=focus&vertex=1037&cues=1&cagemode=none&cuelabels=0"
                "&ctxpillars=0&bracket=none&focuscolor=category"
                f"&focusgroups={qwl_fg}&highlightedges={QWL_SHARED}"
                "&anonymize=0&spacing=1.0&pierce=0&focuszoom=0&color=cool_wcag&chromeless=1&lang=en"
            ),
            "caption": "T4. Zero-jump hub switch (Δy = 0 px) · Active hub: Huamin Qu (L6–32)",
            "frames": s5_frames,
        },
        {
            "id": "card_outro",
            "kind": "card",
            "seconds": 4.0,
            "frame_count": 120,
            "title": "Fixed-Height Reference · Zero-Jump Exploration",
            "subtitle": "T1 Compare · T2 Z-Slice · T3 1-Hop Close-Up · T4 Hub Switch",
            "note": "Consistent cage-free frosted-glass rendering across paper figures and demo video",
        },
    ]


NODE_CAPTURE_SCRIPT = r"""
import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdir, mkdtemp, readFile, realpath, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { setTimeout as delay } from "node:timers/promises";

const [browserBin, baseUrl, specPath, outDir] = process.argv.slice(2);
const spec = JSON.parse(await readFile(specPath, "utf8"));
const profile = await mkdtemp(join(await realpath(tmpdir()), `visnotes-demo-${spec.id}-`));
let child, socket;

async function wait(test, label) {
    const deadline = Date.now() + 90_000;
    while (Date.now() < deadline) {
        if (child?.exitCode !== null) throw Error(`Browser exited ${child.exitCode}`);
        const v = await test();
        if (v) return v;
        await delay(100);
    }
    throw Error(`Timeout waiting for ${label}`);
}

try {
    child = spawn(
        browserBin,
        [
            "--headless=new", "--no-sandbox", "--disable-gpu-sandbox", "--disable-crash-reporter",
            `--crash-dumps-dir=${profile}`, "--remote-debugging-port=0", "--remote-debugging-address=127.0.0.1",
            "--disable-background-networking", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
            `--user-data-dir=${profile}`, "about:blank",
        ],
        { windowsHide: true, stdio: ["ignore", "ignore", "pipe"] },
    );
    const portFile = await wait(() => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null), "DevToolsActivePort");
    const port = portFile.split("\n")[0].trim();
    const tabs = await fetch(`http://127.0.0.1:${port}/json/list`).then((r) => r.json());
    socket = new WebSocket(tabs.find((t) => t.type === "page").webSocketDebuggerUrl);
    await once(socket, "open");

    let seq = 0;
    const pending = new Map();
    socket.addEventListener("message", ({ data }) => {
        const msg = JSON.parse(data);
        if (pending.has(msg.id)) { pending.get(msg.id)(msg); pending.delete(msg.id); }
    });
    const send = (method, params = {}) => new Promise((res, rej) => {
        const id = ++seq;
        const timer = setTimeout(() => { pending.delete(id); rej(Error(`${method} timeout`)); }, 45_000);
        pending.set(id, (msg) => { clearTimeout(timer); if (msg.error) rej(Error(msg.error.message)); else res(msg.result); });
        socket.send(JSON.stringify({ id, method, params }));
    });
    const evaluate = async (expression) => {
        const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
        if (r.exceptionDetails) throw Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
        return r.result.value;
    };

    await send("Page.enable");
    await send("Emulation.setDeviceMetricsOverride", { width: spec.width, height: spec.height, deviceScaleFactor: 1, mobile: false });
    await mkdir(outDir, { recursive: true });

    if (spec.kind === "card") {
        const html = `<!DOCTYPE html><html><body style="margin:0;width:${spec.width}px;height:${spec.height}px;background:#ffffff;color:#0f172a;font-family:Inter,Segoe UI,sans-serif;display:flex;flex-direction:column;justify-content:center;align-items:center;text-align:center;">
          <h1 style="font-size:48px;font-weight:700;margin:0 0 18px 0;color:#0e2a5c;letter-spacing:-0.02em;">${spec.title}</h1>
          <p style="font-size:24px;margin:0 0 14px 0;color:#334155;">${spec.subtitle}</p>
          <p style="font-size:17px;margin:0;color:#64748b;">${spec.note}</p>
        </body></html>`;
        await send("Page.navigate", { url: "data:text/html;charset=utf-8," + encodeURIComponent(html) });
        await delay(150);
        const shot = await send("Page.captureScreenshot", { format: "png" });
        await writeFile(join(outDir, "card.png"), Buffer.from(shot.data, "base64"));
        process.exit(0);
    }

    await send("Page.navigate", { url: `${baseUrl}/viewer_visnotes.html${spec.query}` });
    await wait(() => evaluate(`Boolean(globalThis.__viewerReady && globalThis.__audit?.views?.[0]?.data)`), spec.id);

    // Inject clean caption bar + optional dual pane labels + SVG cursor for live hover demo.
    await evaluate(`(() => {
        const bar = document.createElement("div");
        bar.id = "__demo_cap";
        bar.textContent = ${JSON.stringify(spec.caption)};
        bar.style.cssText = "position:fixed;left:24px;bottom:18px;padding:7px 14px;border-radius:6px;background:rgba(15,23,42,0.86);color:#f8fafc;font:600 17px/1.3 Inter,Segoe UI,sans-serif;z-index:9999;";
        document.body.appendChild(bar);

        const labels = ${JSON.stringify(spec.dual_labels || null)};
        if (Array.isArray(labels) && labels.length === 2) {
            for (const [i, txt] of labels.entries()) {
                const tag = document.createElement("div");
                tag.textContent = txt;
                tag.style.cssText = "position:fixed;top:16px;" + (i === 0 ? "left:24px;" : "left:calc(50% + 24px);") + "padding:4px 10px;border-radius:4px;background:rgba(255,255,255,0.92);color:#0f172a;font:600 15px/1.3 Inter,Segoe UI,sans-serif;border:1px solid #cbd5e1;z-index:9999;";
                document.body.appendChild(tag);
            }
        }

        const ptr = document.createElement("div");
        ptr.id = "__demo_ptr";
        ptr.innerHTML = '<svg width="20" height="24" viewBox="0 0 20 24"><path d="M1 1L1 19L5.5 14.5L9 22L11.5 21L8 13.5L14 13.5Z" fill="#0f172a" stroke="#ffffff" stroke-width="1.5"/></svg>';
        ptr.style.cssText = "position:fixed;left:0;top:0;pointer-events:none;z-index:10000;display:none;";
        document.body.appendChild(ptr);
    })()`);

    let dualMeta = null;
    if (spec.lock_tpami_dual_href) {
        dualMeta = await evaluate(`(() => {
            const active = globalThis.__audit.views.filter((v) => !v.element.hidden && v.data);
            for (const v of active) v.data.zSpacing = { z_step_ratio: 0.025 };
            const sp = document.getElementById("spacing");
            if (sp) { sp.dispatchEvent(new Event("input", { bubbles: true })); sp.dispatchEvent(new Event("change", { bubbles: true })); }
            const maxZ = active[0].heightToZ(active[0].data.maxHeight);
            const half = 0.96, cz = maxZ / 2, dist = 2.6;
            const aspect = (active[0].stage.clientWidth || 640) / Math.max(1, active[0].stage.clientHeight || 720);
            for (const v of active) {
                v.camera.left = -half * aspect; v.camera.right = half * aspect;
                v.camera.top = half; v.camera.bottom = -half; v.camera.zoom = 1.0;
                v.camera.updateProjectionMatrix();
            }
            return { cz, dist };
        })()`);
    }

    let closeCam = null;
    if (spec.closeup) {
        const cu = spec.closeup;
        closeCam = await evaluate(`(() => {
            const v = globalThis.__audit.views[0];
            const n = v.data.nodes.get(${cu.vertex});
            let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity, minZ = Infinity, maxZ = -Infinity;
            for (const e of n.edges) {
                if (e.height < ${cu.loH} - 1e-6 || e.height > ${cu.hiH} + 1e-6) continue;
                const z = v.heightToZ(e.height);
                minZ = Math.min(minZ, z); maxZ = Math.max(maxZ, z);
                for (const m of e.members) {
                    const [x, y] = v.xy(m, e.level);
                    minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                    minY = Math.min(minY, y); maxY = Math.max(maxY, y);
                }
            }
            const cx = (minX + maxX) / 2, cy = (minY + maxY) / 2, cz = (minZ + maxZ) / 2;
            const az = ${cu.az} * Math.PI / 180, el = ${cu.el} * Math.PI / 180;
            const ax = (maxX - minX) / 2 + 0.018, ay = (maxY - minY) / 2 + 0.018, azSpan = (maxZ - minZ) / 2 + 0.016;
            const projW = 2 * (ax * Math.abs(Math.sin(az)) + ay * Math.abs(Math.cos(az)));
            const projH = 2 * (ax * Math.abs(Math.sin(el) * Math.cos(az)) + ay * Math.abs(Math.sin(el) * Math.sin(az)) + azSpan * Math.cos(el));
            const zoom = Math.min(20, Math.max(1, Math.min((v.camera.right - v.camera.left) / projW, (v.camera.top - v.camera.bottom) / projH) * ${cu.fill}));
            const dist = Math.max(2, Math.hypot(1, 1, maxZ - minZ) * 2.2);
            v.controls.target.set(cx, cy, cz);
            v.camera.position.set(cx + dist * Math.cos(az) * Math.cos(el), cy + dist * Math.sin(az) * Math.cos(el), cz + dist * Math.sin(el));
            v.camera.zoom = zoom;
            v.camera.updateProjectionMatrix();
            v.controls.update();
            v.render();
            return { cx, cy, cz, zoom, dist };
        })()`);
    }

    let lockedUnion = null;
    if (Array.isArray(spec.lock_union_hubs) && spec.lock_union_hubs.length) {
        lockedUnion = await evaluate(`(() => {
            const v = globalThis.__audit.views[0];
            const hubs = ${JSON.stringify(spec.lock_union_hubs)};
            const sharedIds = ${JSON.stringify(spec.lock_shared_ids || [1005, 1322, 934])};
            let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity, minZ = Infinity, maxZ = -Infinity;
            for (const eid of sharedIds) {
                const e = v.data.edges.find((x) => x.id === eid);
                const z = v.heightToZ(e.height);
                minZ = Math.min(minZ, z); maxZ = Math.max(maxZ, z);
                for (const m of e.members) {
                    const [x, y] = v.xy(m, e.level);
                    minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                    minY = Math.min(minY, y); maxY = Math.max(maxY, y);
                }
            }
            for (const id of hubs) {
                const n = v.data.nodes.get(id);
                const [x, y] = v.xy(n);
                minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                minY = Math.min(minY, y); maxY = Math.max(maxY, y);
            }
            minZ = Math.min(minZ, v.heightToZ(8));
            maxZ = Math.max(maxZ, v.heightToZ(29));
            const cx = (minX + maxX) / 2, cy = (minY + maxY) / 2, cz = (minZ + maxZ) / 2;
            const az = 45 * Math.PI / 180, el = 32 * Math.PI / 180;
            const ax = (maxX - minX) / 2 + 0.045, ay = (maxY - minY) / 2 + 0.045, azSpan = (maxZ - minZ) / 2 + 0.03;
            const projW = 2 * (ax * Math.abs(Math.sin(az)) + ay * Math.abs(Math.cos(az)));
            const projH = 2 * (ax * Math.abs(Math.sin(el) * Math.cos(az)) + ay * Math.abs(Math.sin(el) * Math.sin(az)) + azSpan * Math.cos(el));
            const zoom = Math.min(18, Math.max(1, Math.min((v.camera.right - v.camera.left) / projW, (v.camera.top - v.camera.bottom) / projH) * 0.86));
            const dist = Math.max(2, Math.hypot(1, 1, maxZ - minZ) * 2.2);
            v.controls.target.set(cx, cy, cz);
            v.camera.zoom = zoom;
            v.camera.updateProjectionMatrix();
            return { cx, cy, cz, zoom, dist };
        })()`);
        const initHub = new URLSearchParams(spec.query).get("vertex");
        if (initHub) {
            await evaluate(`(() => {
                const a = globalThis.__audit, v = a.views[0];
                for (const [k, n] of v.data.selectable) if (String(n.id) === ${JSON.stringify(initHub)}) { a.choose(k); break; }
            })()`);
        }
    }

    let curVertex = new URLSearchParams(spec.query).get("vertex");
    let curCap = spec.caption;
    let curLow = null;
    let curHigh = null;
    for (let i = 0; i < spec.frames.length; i++) {
        const f = spec.frames[i];
        if (f.caption && f.caption !== curCap) {
            curCap = f.caption;
            await evaluate(`document.getElementById("__demo_cap").textContent = ${JSON.stringify(f.caption)}`);
        }
        if (f.vertex && f.vertex !== curVertex) {
            curVertex = f.vertex;
            await evaluate(`(() => {
                const a = globalThis.__audit, v = a.views[0];
                for (const [k, n] of v.data.selectable) if (String(n.id) === ${JSON.stringify(f.vertex)}) { a.choose(k); break; }
            })()`);
        }
        if (f.low !== undefined && f.high !== undefined && (f.low !== curLow || f.high !== curHigh)) {
            curLow = f.low; curHigh = f.high;
            await evaluate(`(() => {
                const lo = document.getElementById("layer-low"), hi = document.getElementById("layer-high");
                lo.value = String(${f.low}); hi.value = String(${f.high});
                lo.dispatchEvent(new Event("change", { bubbles: true }));
                hi.dispatchEvent(new Event("change", { bubbles: true }));
            })()`);
        }
        if (dualMeta) {
            await evaluate(`(() => {
                const az = ${f.az} * Math.PI / 180, el = ${f.el} * Math.PI / 180;
                const d = ${dualMeta.dist}, cz = ${dualMeta.cz};
                for (const v of globalThis.__audit.views.filter((x) => !x.element.hidden && x.data)) {
                    v.controls.target.set(0, 0, cz);
                    v.camera.position.set(d * Math.cos(az) * Math.cos(el), d * Math.sin(az) * Math.cos(el), cz + d * Math.sin(el));
                    v.controls.update(); v.render();
                }
            })()`);
        } else if (lockedUnion) {
            await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                const az = ${f.az} * Math.PI / 180, el = ${f.el} * Math.PI / 180, d = ${lockedUnion.dist};
                v.controls.target.set(${lockedUnion.cx}, ${lockedUnion.cy}, ${lockedUnion.cz});
                v.camera.zoom = ${lockedUnion.zoom};
                v.camera.position.set(${lockedUnion.cx} + d * Math.cos(az) * Math.cos(el), ${lockedUnion.cy} + d * Math.sin(az) * Math.cos(el), ${lockedUnion.cz} + d * Math.sin(el));
                v.camera.updateProjectionMatrix(); v.controls.update(); v.render();
            })()`);
        } else if (closeCam) {
            await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                const az = ${f.az} * Math.PI / 180, el = ${f.el} * Math.PI / 180, d = ${closeCam.dist};
                v.controls.target.set(${closeCam.cx}, ${closeCam.cy}, ${closeCam.cz});
                v.camera.zoom = ${closeCam.zoom};
                v.camera.position.set(${closeCam.cx} + d * Math.cos(az) * Math.cos(el), ${closeCam.cy} + d * Math.sin(az) * Math.cos(el), ${closeCam.cz} + d * Math.sin(el));
                v.camera.updateProjectionMatrix(); v.controls.update(); v.render();
            })()`);
        } else {
            await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                const az = ${f.az} * Math.PI / 180, el = ${f.el} * Math.PI / 180, t = v.controls.target;
                const d = Math.max(2, v.camera.position.distanceTo(t));
                v.camera.position.set(t.x + d * Math.cos(az) * Math.cos(el), t.y + d * Math.sin(az) * Math.cos(el), t.z + d * Math.sin(el));
                v.controls.update(); v.render();
            })()`);
        }

        // Optional real live mouse-hover tooltip showcasing actual paper titles.
        if (f.hover_edge) {
            const tipText = await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                const e = v.data.edges.find((x) => x.id === ${f.hover_edge});
                if (!e) return "";
                const xs = e.members.map((m) => v.xy(m, e.level)[0]);
                const ys = e.members.map((m) => v.xy(m, e.level)[1]);
                const p = v.camera.position.clone().set(xs.reduce((a,b)=>a+b,0)/xs.length, ys.reduce((a,b)=>a+b,0)/ys.length, v.heightToZ(e.height)).project(v.camera);
                const rect = v.stage.getBoundingClientRect();
                const cx = rect.left + ((p.x + 1) / 2) * rect.width;
                const cy = rect.top + ((1 - p.y) / 2) * rect.height;
                const ptr = document.getElementById("__demo_ptr");
                if (ptr) { ptr.style.display = "block"; ptr.style.left = (cx - 1) + "px"; ptr.style.top = (cy - 1) + "px"; }
                v.updateHoverTooltip({ clientX: cx, clientY: cy });
                // Fallback only if centroid lands just outside polygon edge; display exact real edge label.
                if (v.tooltip && v.tooltip.hidden) {
                    const cleanTitle = (e.label || ("Edge " + e.id)).replace(/_/g, " ").replace(/\\s*\\[[^\\]]+\\]\\s*$/, "");
                    v.tooltip.textContent = cleanTitle + " · Layer L" + e.height + " (" + e.members.length + " authors)";
                    v.tooltip.style.left = Math.min(rect.width - 430, Math.max(24, cx + 18)) + "px";
                    v.tooltip.style.top = Math.min(rect.height - 110, Math.max(24, cy - 16)) + "px";
                    v.tooltip.style.maxWidth = "410px";
                    v.tooltip.style.whiteSpace = "normal";
                    v.tooltip.style.background = "rgba(15,23,42,0.92)";
                    v.tooltip.style.color = "#f8fafc";
                    v.tooltip.style.padding = "8px 12px";
                    v.tooltip.style.borderRadius = "6px";
                    v.tooltip.style.font = "500 15px/1.35 Inter,Segoe UI,sans-serif";
                    v.tooltip.hidden = false;
                }
                return v.tooltip && !v.tooltip.hidden ? v.tooltip.textContent : "";
            })()`);
            if (i === 45 || i === 50) console.log(`TOOLTIP[${spec.id}@${i}]:`, tipText.replace(/\n/g, " | "));
        } else {
            await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                v.hideTooltip?.();
                const ptr = document.getElementById("__demo_ptr");
                if (ptr) ptr.style.display = "none";
            })()`);
        }
        const shot = await send("Page.captureScreenshot", { format: "png", optimizeForSpeed: true });
        await writeFile(join(outDir, String(i).padStart(4, "0") + ".png"), Buffer.from(shot.data, "base64"));
    }
} finally {
    socket?.close();
    child?.kill();
    await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
}
"""


def encode_mp4(ffmpeg_bin: Path, ffprobe_bin: Path, shot_dirs: list[tuple[dict[str, Any], Path]], out_mp4: Path, work_dir: Path, capture_fps: float = FPS) -> dict[str, Any]:
    concat_lines: list[str] = []
    for shot, sdir in shot_dirs:
        seg = work_dir / f"{shot['id']}.mp4"
        if shot["kind"] == "card":
            cmd = [
                str(ffmpeg_bin), "-y", "-loop", "1", "-framerate", str(FPS),
                "-t", str(shot["seconds"]), "-i", str(sdir / "card.png"),
                "-r", str(FPS), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
                "-movflags", "+faststart", "-map_metadata", "-1", str(seg),
            ]
        else:
            cmd = [
                str(ffmpeg_bin), "-y", "-framerate", str(capture_fps),
                "-i", str(sdir / "%04d.png"),
                "-r", str(FPS), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
                "-movflags", "+faststart", "-map_metadata", "-1", str(seg),
            ]
        subprocess.run(cmd, check=True)
        concat_lines.append(f"file '{seg.as_posix()}'")

    concat_txt = work_dir / "concat.txt"
    concat_txt.write_text("\n".join(concat_lines) + "\n", encoding="utf-8")
    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            str(ffmpeg_bin), "-y", "-f", "concat", "-safe", "0", "-i", str(concat_txt),
            "-c", "copy", "-movflags", "+faststart", "-map_metadata", "-1", str(out_mp4),
        ],
        check=True,
    )
    probe: dict[str, Any] = {}
    if ffprobe_bin.is_file():
        res = subprocess.run(
            [str(ffprobe_bin), "-v", "error", "-print_format", "json", "-show_format", "-show_streams", str(out_mp4)],
            capture_output=True, text=True, check=True,
        )
        probe = json.loads(res.stdout)
    return {
        "output_file": out_mp4.name,
        "bytes": out_mp4.stat().st_size,
        "sha256": sha256_file(out_mp4),
        "probe_duration_s": float(probe.get("format", {}).get("duration", 0.0)),
        "codec": probe.get("streams", [{}])[0].get("codec_name"),
    }


def make_http_server(routes: dict[str, bytes], instrumented_js: bytes) -> ThreadingHTTPServer:
    class Handler(SimpleHTTPRequestHandler):
        def do_GET(self) -> None:  # noqa: N802
            clean = self.path.split("?", 1)[0]
            if clean in routes:
                self.send_response(200)
                self.send_header("Content-Type", "application/json; charset=utf-8")
                self.end_headers()
                self.wfile.write(routes[clean])
                return
            if clean == "/viewer_visnotes.js":
                self.send_response(200)
                self.send_header("Content-Type", "text/javascript; charset=utf-8")
                self.end_headers()
                self.wfile.write(instrumented_js)
                return
            super().do_GET()

        def translate_path(self, path: str) -> str:
            return str(ROOT / path.split("?", 1)[0].lstrip("/"))

        def log_message(self, fmt: str, *args: Any) -> None:
            return

    Handler.extensions_map = {
        **SimpleHTTPRequestHandler.extensions_map,
        ".js": "text/javascript; charset=utf-8",
        ".json": "application/json; charset=utf-8",
        ".html": "text/html; charset=utf-8",
    }
    return ThreadingHTTPServer(("127.0.0.1", 0), Handler)


def main() -> int:
    parser = argparse.ArgumentParser(description="Record ~60s anonymized T1-T4 VisNotes demo MP4 matching final CVD-safe figures.")
    parser.add_argument("--main-repo", type=Path, default=DEFAULT_MAIN_REPO)
    parser.add_argument("--track-a-root", type=Path, default=ROOT.parent / "track-a")
    parser.add_argument("--tpami-qu-layout", default="results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/greedy_firstfit_seed0__H_ref__uniform.json")
    parser.add_argument("--tpami-layout", default="results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json")
    parser.add_argument("--vispub-layout", default="results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json")
    parser.add_argument("--capture-fps", type=int, default=10)
    parser.add_argument("--width", type=int, default=1280)
    parser.add_argument("--height", type=int, default=720)
    parser.add_argument("--ffmpeg", type=Path, default=DEFAULT_FFMPEG)
    parser.add_argument("--ffprobe", type=Path, default=DEFAULT_FFPROBE)
    parser.add_argument("--out", type=Path, default=ROOT / "results/experiments/viewer_perf_and_demo_01/visnotes_interactive_demo_60s.mp4")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    def _find_layout(rel: str) -> Path:
        for base in (ROOT, args.track_a_root, args.main_repo):
            cand = base / rel
            if cand.is_file():
                return cand
        return args.main_repo / rel

    tpami_qu_abs = _find_layout(args.tpami_qu_layout)
    tpami_s4_abs = _find_layout(args.tpami_layout)
    vispub_abs = _find_layout(args.vispub_layout)

    yan_fg = fill_slate_defaults(tpami_s4_abs, [285], YAN_EXPLICIT)
    pfister_fg = fill_slate_defaults(vispub_abs, [956], PFISTER_EXPLICIT)
    qwl_fg = fill_slate_defaults(vispub_abs, [1037, 2832, 2365], QWL_EXPLICIT)

    storyboard = build_storyboard(args.tpami_qu_layout, args.tpami_layout, args.vispub_layout, yan_fg, pfister_fg, qwl_fg)
    stride = max(1, round(FPS / max(1, args.capture_fps)))
    effective_capture_fps = FPS / stride
    for s in storyboard:
        if s["kind"] == "webgl":
            s["frames"] = s["frames"][::stride]
            s["frame_count"] = len(s["frames"])
    total_frames = sum(s["frame_count"] for s in storyboard)
    total_seconds = sum(s["seconds"] for s in storyboard)

    manifest = {
        "version": "final_cvd_safe_t1_t4",
        "fps": FPS,
        "capture_fps": effective_capture_fps,
        "resolution": f"{args.width}x{args.height}",
        "total_frames": total_frames,
        "total_seconds": total_seconds,
        "ffmpeg_exists": args.ffmpeg.is_file(),
        "ffprobe_exists": args.ffprobe.is_file(),
        "tpami_qu_layout_rel": args.tpami_qu_layout,
        "tpami_layout_rel": args.tpami_layout,
        "vispub_layout_rel": args.vispub_layout,
        "focus_palette_hex": {"crimson": "#b0182b", "cobalt_blue": "#0068b4", "amber": "#e69f00"},
        "focus_alpha": 0.38,
        "focus_sat": 0.85,
        "anonymized_metadata": True,
        "shots": [
            {"id": s["id"], "kind": s["kind"], "seconds": s["seconds"], "frame_count": s["frame_count"]}
            for s in storyboard
        ],
    }

    if args.dry_run:
        out_manifest = args.out.parent / "demo_storyboard_manifest.json"
        out_manifest.parent.mkdir(parents=True, exist_ok=True)
        out_manifest.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print(json.dumps(manifest, indent=2))
        return 0

    if not args.ffmpeg.is_file():
        raise FileNotFoundError(f"ffmpeg.exe not found at {args.ffmpeg}")
    for p in (tpami_qu_abs, tpami_s4_abs, vispub_abs):
        if not p.is_file():
            raise FileNotFoundError(f"Missing layout JSON: {p}")

    browser_bin = find_browser()
    js_text = (ROOT / "viewer_visnotes.js").read_text(encoding="utf-8")
    if AUDIT_SEAM not in js_text:
        raise RuntimeError("Audit seam not found in viewer_visnotes.js")
    instrumented_js = js_text.replace(
        AUDIT_SEAM,
        f"    globalThis.__audit = {{ views, state, choose, focusZoomSelection }};\n{AUDIT_SEAM}",
    ).encode("utf-8")

    routes = {
        "/_tpami_qu.json": tpami_qu_abs.read_bytes(),
        "/_tpami_s4.json": tpami_s4_abs.read_bytes(),
        "/_vispub_s0.json": vispub_abs.read_bytes(),
    }

    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        mjs_path = td_path / "capture_shot.mjs"
        mjs_path.write_text(NODE_CAPTURE_SCRIPT, encoding="utf-8")
        shot_dirs: list[tuple[dict[str, Any], Path]] = []
        for shot in storyboard:
            sdir = td_path / shot["id"]
            spec_path = td_path / f"{shot['id']}.json"
            spec_path.write_text(json.dumps({**shot, "width": args.width, "height": args.height}), encoding="utf-8")
            if shot["kind"] == "card":
                subprocess.run(["node", str(mjs_path), browser_bin, "http://127.0.0.1:0", str(spec_path), str(sdir)], check=True)
            else:
                server = make_http_server(routes, instrumented_js)
                thread = threading.Thread(target=server.serve_forever, daemon=True)
                thread.start()
                try:
                    base_url = f"http://127.0.0.1:{server.server_address[1]}"
                    subprocess.run(["node", str(mjs_path), browser_bin, base_url, str(spec_path), str(sdir)], check=True)
                finally:
                    server.shutdown()
                    server.server_close()
            shot_dirs.append((shot, sdir))

        video_info = encode_mp4(args.ffmpeg, args.ffprobe, shot_dirs, args.out, td_path, capture_fps=effective_capture_fps)

    manifest["elapsed_seconds"] = round(time.perf_counter() - t0, 2)
    manifest["video"] = video_info
    out_manifest = args.out.parent / "demo_video_manifest.json"
    out_manifest.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
