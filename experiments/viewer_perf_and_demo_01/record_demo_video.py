"""~60-second anonymized demo video recording pipeline for the VisNotes WebGL viewer.

Storyboard (1,800 frames @ 30 FPS = 60.0 s, 1280x720 or 1920x1080 H.264 MP4):
  1. 00-04s (120f): Title card (anonymized, no local paths or usernames)
  2. 04-18s (420f): DBLP-TPAMI '13-'20 360-deg orbit rotation (H_ref=0.750)
  3. 18-30s (360f): Densest 5-layer Z-slice reveal (Vispubdata LCC L15-L19, zghost=1)
  4. 30-44s (420f): 1-hop Focus pillar bundles (Yan id=285 & Pfister id=956)
  5. 44-56s (360f): 0-jump hub switch (Qu 1037 <-> Wu 2832 <-> Liu 2365)
  6. 56-60s (120f): Closing summary card (anonymized)

Usage (dry run is safe in Wave 1; full capture runs ONLY in exclusive heavy slot):
  .venv\\Scripts\\python.exe experiments/viewer_perf_and_demo_01/record_demo_video.py --dry-run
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


def build_storyboard(tpami_rel: str, vispub_rel: str) -> list[dict[str, Any]]:
    """Return deterministic 60-second (1,800-frame @ 30 FPS) storyboard."""
    # Shot 2: 420 frames (14s) TPAMI orbit 45 -> 405 deg
    s2_frames = [
        {
            "az": round(45.0 + 360.0 * (i / 419.0), 3),
            "el": round(35.0 + 8.0 * math.sin(2.0 * math.pi * (i / 419.0)), 3),
        }
        for i in range(420)
    ]
    # Shot 3: 360 frames (12s) Vispubdata full -> L15-L19 5-layer Z-slice reveal
    s3_frames = []
    for i in range(360):
        u = i / 359.0
        az = 45.0 + 45.0 * ease_in_out_cubic(u)
        if i < 90:
            low, high = 0, 38
        else:
            p = ease_in_out_cubic((i - 90) / 90.0) if i < 180 else 1.0
            low = round(15 * p)
            high = round(38 - 19 * p)
        s3_frames.append({"az": round(az, 3), "el": 35.0, "low": low, "high": high})

    # Shot 4: 420 frames (14s) 1-hop Focus pillar bundles:
    # 0..209 -> Yan (285) on TPAMI; 210..419 -> Pfister (956) on Vispubdata
    s4a_frames = [
        {"az": round(45.0 + 38.0 * math.sin(math.pi * (i / 209.0)), 3), "el": 35.0, "vertex": "285"}
        for i in range(210)
    ]
    s4b_frames = [
        {"az": round(45.0 + 42.0 * math.sin(math.pi * (i / 209.0)), 3), "el": 35.0, "vertex": "956"}
        for i in range(210)
    ]

    # Shot 5: 360 frames (12s) 0-jump hub switch on Vispubdata: Qu(1037) -> Wu(2832) -> Liu(2365) -> Qu(1037)
    # Keep azimuth strictly locked at 45.0 deg so switching hubs causes 0.0 px camera jump.
    s5_frames = []
    for i in range(360):
        if i < 95:
            vertex = "1037"
        elif i < 190:
            vertex = "2832"
        elif i < 285:
            vertex = "2365"
        else:
            vertex = "1037"
        s5_frames.append({"az": 45.0, "el": 35.0, "vertex": vertex})

    return [
        {
            "id": "card_intro",
            "kind": "card",
            "seconds": 4.0,
            "frame_count": 120,
            "title": "Compact 2.5D Hypergraph Layouts",
            "subtitle": "Interactive Exploration Demo (Anonymized)",
            "note": "Fixed-height reference space · WebGL Tier-1 batched viewer",
        },
        {
            "id": "tpami_orbit",
            "kind": "webgl",
            "seconds": 14.0,
            "frame_count": 420,
            "layout_rel": tpami_rel,
            "query": "?a=/_layout.json&cues=1&cagemode=ruler&cuelabels=0&anonymize=1&spacing=1.0&pierce=1&color=cool_wcag&chromeless=1&lang=en",
            "caption": "1. DBLP-TPAMI '13–'20 · 360° orbit (median seed 4, H_ref = 0.750)",
            "frames": s2_frames,
        },
        {
            "id": "vispub_slice",
            "kind": "webgl",
            "seconds": 12.0,
            "frame_count": 360,
            "layout_rel": vispub_rel,
            "query": "?a=/_layout.json&cues=1&cagemode=minimal&cuelabels=0&anonymize=1&spacing=1.0&zghost=1&color=cool_wcag&chromeless=1&lang=en",
            "caption": "2. Vispubdata LCC · Densest 5-layer Z-slice (L15–L19, +24.4 pp core)",
            "frames": s3_frames,
        },
        {
            "id": "bundle_yan",
            "kind": "webgl",
            "seconds": 7.0,
            "frame_count": 210,
            "layout_rel": tpami_rel,
            "query": "?a=/_layout.json&style=focus&vertex=285&cues=1&cagemode=minimal&cuelabels=0&focuscolor=category&focusgroups=276:b83b3b,273:b83b3b,254:b83b3b,266:b83b3b,274:b83b3b,259:3f5e96,255:3f5e96,256:3f5e96,261:3f5e96,275:3f5e96,100:1f8a7d,258:1f8a7d,270:d48c20&anonymize=0&spacing=1.0&pierce=1&focuszoom=1&color=cool_wcag&chromeless=1&lang=en",
            "caption": "3a. Multi-layer pillar bundle · Shuicheng Yan (TPAMI seed 4)",
            "frames": s4a_frames,
        },
        {
            "id": "bundle_pfister",
            "kind": "webgl",
            "seconds": 7.0,
            "frame_count": 210,
            "layout_rel": vispub_rel,
            "query": "?a=/_layout.json&style=focus&vertex=956&cues=1&cagemode=minimal&cuelabels=0&focuscolor=category&focusgroups=775:1f8a7d,1018:1f8a7d,902:1f8a7d,861:7d4e91,1034:7d4e91,954:7d4e91,903:7d4e91,990:7d4e91,552:d48c20,333:d48c20,382:b04444,500:b04444&anonymize=0&spacing=1.0&pierce=1&focuszoom=1&color=cool_wcag&chromeless=1&lang=en",
            "caption": "3b. Connectomics & set-vis bundle · Hanspeter Pfister (Vispubdata seed 0)",
            "frames": s4b_frames,
        },
        {
            "id": "hub_switch_zero_jump",
            "kind": "webgl",
            "seconds": 12.0,
            "frame_count": 360,
            "layout_rel": vispub_rel,
            "lock_union_hubs": [1037, 2832, 2365],
            "query": "?a=/_layout.json&style=focus&vertex=1037&cues=1&cagemode=minimal&cuelabels=0&focuscolor=category&focusgroups=1005:b83b3b,1322:b83b3b,934:b83b3b,124:1f8a7d,43:1f8a7d,612:1f8a7d,5:1f8a7d&anonymize=0&spacing=1.0&pierce=1&focuszoom=0&color=cool_wcag&chromeless=1&lang=en",
            "caption": "4. Zero-jump hub switch (locked camera) · H. Qu ↔ Y. Wu ↔ S. Liu",
            "frames": s5_frames,
        },
        {
            "id": "card_outro",
            "kind": "card",
            "seconds": 4.0,
            "frame_count": 120,
            "title": "Zero-Jump · Low Draw-Call Exploration",
            "subtitle": "Fixed Z-layer coordinates preserve spatial memory across hub switches",
            "note": "All figures rendered live from viewer_visnotes.html",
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
            "--headless=new",
            "--no-sandbox",
            "--disable-gpu-sandbox",
            "--disable-crash-reporter",
            `--crash-dumps-dir=${profile}`,
            "--remote-debugging-port=0",
            "--remote-debugging-address=127.0.0.1",
            "--disable-background-networking",
            "--use-angle=swiftshader",
            "--enable-unsafe-swiftshader",
            `--user-data-dir=${profile}`,
            "about:blank",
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
        const html = `<!DOCTYPE html><html><body style="margin:0;width:${spec.width}px;height:${spec.height}px;background:#f8fafc;color:#0f172a;font-family:Inter,Segoe UI,sans-serif;display:flex;flex-direction:column;justify-content:center;align-items:center;text-align:center;">
          <h1 style="font-size:48px;margin:0 0 18px 0;color:#1e3a5f;">${spec.title}</h1>
          <p style="font-size:26px;margin:0 0 14px 0;color:#334155;">${spec.subtitle}</p>
          <p style="font-size:18px;margin:0;color:#64748b;">${spec.note}</p>
        </body></html>`;
        await send("Page.navigate", { url: "data:text/html;charset=utf-8," + encodeURIComponent(html) });
        await delay(150);
        const shot = await send("Page.captureScreenshot", { format: "png" });
        await writeFile(join(outDir, "card.png"), Buffer.from(shot.data, "base64"));
        process.exit(0);
    }

    await send("Page.navigate", { url: `${baseUrl}/viewer_visnotes.html${spec.query}` });
    await wait(() => evaluate(`Boolean(globalThis.__viewerReady && globalThis.__audit?.views?.[0]?.data)`), spec.id);

    // Inject clean anonymized bottom caption pill (no local paths)
    await evaluate(`(() => {
        const bar = document.createElement("div");
        bar.textContent = ${JSON.stringify(spec.caption)};
        bar.style.cssText = "position:fixed;left:24px;bottom:20px;padding:8px 16px;border-radius:8px;background:rgba(15,23,42,0.84);color:#f8fafc;font:600 18px/1.3 Inter,Segoe UI,sans-serif;z-index:9999;";
        document.body.appendChild(bar);
    })()`);

    // Optional fixed union-camera lock for zero-jump hub switching (Qu <-> Wu <-> Liu).
    let lockedUnion = null;
    if (Array.isArray(spec.lock_union_hubs) && spec.lock_union_hubs.length) {
        lockedUnion = await evaluate(`(() => {
            const v = globalThis.__audit.views[0];
            const hubs = ${JSON.stringify(spec.lock_union_hubs)};
            let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity, minZ = Infinity, maxZ = -Infinity;
            for (const id of hubs) {
                const n = v.data.nodes.get(id);
                if (!n) continue;
                for (const e of n.edges) {
                    const z = v.heightToZ(e.height);
                    minZ = Math.min(minZ, z); maxZ = Math.max(maxZ, z);
                    for (const m of e.members) {
                        const [x, y] = v.xy(m, e.level);
                        minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                        minY = Math.min(minY, y); maxY = Math.max(maxY, y);
                    }
                }
            }
            const cx = (minX + maxX) / 2, cy = (minY + maxY) / 2, cz = (minZ + maxZ) / 2;
            const az = 45 * Math.PI / 180, el = 35 * Math.PI / 180;
            const ax = (maxX - minX) / 2 + 0.055;
            const ay = (maxY - minY) / 2 + 0.055;
            const projW = 2 * (ax * Math.abs(Math.sin(az)) + ay * Math.abs(Math.cos(az)));
            const projH = 2 * (ax * Math.abs(Math.sin(el) * Math.cos(az)) + ay * Math.abs(Math.sin(el) * Math.sin(az))) + (maxZ - minZ + 0.05) * Math.cos(el);
            const camW = v.camera.right - v.camera.left;
            const camH = v.camera.top - v.camera.bottom;
            const zoom = Math.min(18, Math.max(1, Math.min(camW / projW, camH / projH) * 0.90));
            const dist = Math.max(2, Math.hypot(1, 1, maxZ - minZ) * 2);
            v.controls.target.set(cx, cy, cz);
            v.camera.zoom = zoom;
            v.camera.updateProjectionMatrix();
            return { cx, cy, cz, zoom, dist };
        })()`);
        // Rebuild initial hub's layer cues after lockedUnion updates camera.zoom so Qu matches Wu/Liu minimal framing.
        const initHub = new URLSearchParams(spec.query).get("vertex");
        if (initHub) {
            await evaluate(`(() => {
                const a = globalThis.__audit;
                const v = a.views[0];
                for (const [k, n] of v.data.selectable) {
                    if (String(n.id) === ${JSON.stringify(initHub)}) { a.choose(k); break; }
                }
            })()`);
        }
    }

    let curVertex = new URLSearchParams(spec.query).get("vertex");
    let curLow = null;
    let curHigh = null;
    for (let i = 0; i < spec.frames.length; i++) {
        const f = spec.frames[i];
        if (f.vertex && f.vertex !== curVertex) {
            curVertex = f.vertex;
            await evaluate(`(() => {
                const a = globalThis.__audit;
                const v = a.views[0];
                for (const [k, n] of v.data.selectable) {
                    if (String(n.id) === ${JSON.stringify(f.vertex)}) { a.choose(k); break; }
                }
            })()`);
        }
        if (f.low !== undefined && f.high !== undefined && (f.low !== curLow || f.high !== curHigh)) {
            curLow = f.low;
            curHigh = f.high;
            await evaluate(`(() => {
                const lo = document.getElementById("layer-low");
                const hi = document.getElementById("layer-high");
                lo.value = String(${f.low});
                hi.value = String(${f.high});
                lo.dispatchEvent(new Event("change", { bubbles: true }));
                hi.dispatchEvent(new Event("change", { bubbles: true }));
            })()`);
        }
        if (lockedUnion) {
            await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                const az = ${f.az} * Math.PI / 180;
                const el = ${f.el} * Math.PI / 180;
                const d = ${lockedUnion.dist};
                v.controls.target.set(${lockedUnion.cx}, ${lockedUnion.cy}, ${lockedUnion.cz});
                v.camera.zoom = ${lockedUnion.zoom};
                v.camera.position.set(${lockedUnion.cx} + d * Math.cos(az) * Math.cos(el), ${lockedUnion.cy} + d * Math.sin(az) * Math.cos(el), ${lockedUnion.cz} + d * Math.sin(el));
                v.camera.updateProjectionMatrix();
                v.controls.update();
                v.render();
            })()`);
        } else {
            await evaluate(`(() => {
                const v = globalThis.__audit.views[0];
                const az = ${f.az} * Math.PI / 180;
                const el = ${f.el} * Math.PI / 180;
                const t = v.controls.target;
                const d = Math.max(2, v.camera.position.distanceTo(t));
                v.camera.position.set(t.x + d * Math.cos(az) * Math.cos(el), t.y + d * Math.sin(az) * Math.cos(el), t.z + d * Math.sin(el));
                v.controls.update();
                v.render();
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


def encode_mp4(ffmpeg_bin: Path, ffprobe_bin: Path, shot_dirs: list[tuple[dict[str, Any], Path]], out_mp4: Path, work_dir: Path, capture_fps: int = FPS) -> dict[str, Any]:
    concat_lines: list[str] = []
    segment_paths: list[Path] = []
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
        segment_paths.append(seg)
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


def make_http_server(layout_bytes: bytes, instrumented_js: bytes) -> ThreadingHTTPServer:
    class Handler(SimpleHTTPRequestHandler):
        def do_GET(self) -> None:  # noqa: N802
            clean = self.path.split("?", 1)[0]
            if clean == "/_layout.json":
                self.send_response(200)
                self.send_header("Content-Type", "application/json; charset=utf-8")
                self.end_headers()
                self.wfile.write(layout_bytes)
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
    parser = argparse.ArgumentParser(description="Record ~60s anonymized VisNotes demo MP4 via CDP + ffmpeg.")
    parser.add_argument("--main-repo", type=Path, default=DEFAULT_MAIN_REPO)
    parser.add_argument("--track-a-root", type=Path, default=ROOT.parent / "track-a")
    parser.add_argument(
        "--tpami-layout",
        default="results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        help="Relative path to TPAMI '13-'20 median seed 4 layout JSON.",
    )
    parser.add_argument(
        "--vispub-layout",
        default="results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        help="Relative path to Vispubdata LCC layout JSON (median seed 0).",
    )
    parser.add_argument("--capture-fps", type=int, default=10, help="Unique WebGL frames captured per second (encoded cleanly to 30 FPS H.264).")
    parser.add_argument("--width", type=int, default=1280)
    parser.add_argument("--height", type=int, default=720)
    parser.add_argument("--ffmpeg", type=Path, default=DEFAULT_FFMPEG)
    parser.add_argument("--ffprobe", type=Path, default=DEFAULT_FFPROBE)
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "results/experiments/viewer_perf_and_demo_01/visnotes_interactive_demo_60s.mp4",
    )
    parser.add_argument("--dry-run", action="store_true", help="Validate storyboard, inputs, and ffmpeg without capturing.")
    args = parser.parse_args()

    storyboard = build_storyboard(args.tpami_layout, args.vispub_layout)
    stride = max(1, round(FPS / max(1, args.capture_fps)))
    effective_capture_fps = FPS / stride
    for s in storyboard:
        if s["kind"] == "webgl":
            orig_frames = s["frames"]
            # Always keep last frame and subsampled frames cleanly for exact shot duration
            s["frames"] = orig_frames[::stride]
            s["frame_count"] = len(s["frames"])
    total_frames = sum(s["frame_count"] for s in storyboard)
    total_seconds = sum(s["seconds"] for s in storyboard)
    def _find_layout(rel: str) -> Path:
        for base in (ROOT, args.track_a_root, args.main_repo):
            cand = base / rel
            if cand.is_file():
                return cand
        return args.main_repo / rel
    tpami_abs = _find_layout(args.tpami_layout)
    vispub_abs = _find_layout(args.vispub_layout)

    manifest = {
        "fps": FPS,
        "capture_fps": effective_capture_fps,
        "resolution": f"{args.width}x{args.height}",
        "total_frames": total_frames,
        "total_seconds": total_seconds,
        "ffmpeg_exists": args.ffmpeg.is_file(),
        "ffprobe_exists": args.ffprobe.is_file(),
        "tpami_layout_rel": args.tpami_layout,
        "tpami_exists": tpami_abs.is_file(),
        "vispub_layout_rel": args.vispub_layout,
        "vispub_exists": vispub_abs.is_file(),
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
    if not tpami_abs.is_file() or not vispub_abs.is_file():
        raise FileNotFoundError("Missing TPAMI or Vispubdata layout JSON.")

    browser_bin = find_browser()
    js_text = (ROOT / "viewer_visnotes.js").read_text(encoding="utf-8")
    if AUDIT_SEAM not in js_text:
        raise RuntimeError("Audit seam not found in viewer_visnotes.js")
    instrumented_js = js_text.replace(
        AUDIT_SEAM,
        f"    globalThis.__audit = {{ views, state, choose, focusZoomSelection }};\n{AUDIT_SEAM}",
    ).encode("utf-8")

    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        mjs_path = td_path / "capture_shot.mjs"
        mjs_path.write_text(NODE_CAPTURE_SCRIPT, encoding="utf-8")
        shot_dirs: list[tuple[dict[str, Any], Path]] = []
        for shot in storyboard:
            sdir = td_path / shot["id"]
            spec_path = td_path / f"{shot['id']}.json"
            spec_path.write_text(
                json.dumps({**shot, "width": args.width, "height": args.height}),
                encoding="utf-8",
            )
            if shot["kind"] == "card":
                subprocess.run(
                    ["node", str(mjs_path), browser_bin, "http://127.0.0.1:0", str(spec_path), str(sdir)],
                    check=True,
                )
            else:
                layout_abs = tpami_abs if shot["layout_rel"] == args.tpami_layout else vispub_abs
                server = make_http_server(layout_abs.read_bytes(), instrumented_js)
                thread = threading.Thread(target=server.serve_forever, daemon=True)
                thread.start()
                try:
                    base_url = f"http://127.0.0.1:{server.server_address[1]}"
                    subprocess.run(
                        ["node", str(mjs_path), browser_bin, base_url, str(spec_path), str(sdir)],
                        check=True,
                    )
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
