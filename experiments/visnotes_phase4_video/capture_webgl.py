"""Capture real WebGL frames from viewer_visnotes.html via headless Chrome CDP.

Drives the unmodified viewer_visnotes.html + viewer_visnotes.js over a local HTTP
server using Node.js WebSocket CDP and SwiftShader WebGL, saving crisp PNG frames
for each shot of the 1-minute VisNotes supplemental video.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import shutil
import subprocess
import tempfile
import threading
import time
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
VIDEO_EXP_DIR = Path(__file__).resolve().parent
RAW_FRAMES_DIR = VIDEO_EXP_DIR / "raw_frames"

FPS = 30


def find_chrome() -> str:
    candidates = [
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    ]
    for path in candidates:
        if Path(path).is_file():
            return path
    raise FileNotFoundError("Neither Google Chrome nor Microsoft Edge was found.")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ease_in_out_cubic(t: float) -> float:
    t = max(0.0, min(1.0, t))
    if t < 0.5:
        return 4.0 * t * t * t
    return 1.0 - ((-2.0 * t + 2.0) ** 3) / 2.0


def build_clip_specs() -> dict[str, dict[str, Any]]:
    """Build deterministic camera & UI trajectories for every WebGL clip."""
    # Shot 1 (2.8s - 10.0s -> 216 frames): 2D Planar (layer=0) vs 2.5D Layered (proj35_4dir_w10)
    # Start near top-down (el=85 deg, az=45 deg), tilt smoothly to el=35 deg, az=62 deg
    n1 = 216
    traj1 = []
    for i in range(n1):
        u = i / max(1, n1 - 1)
        tilt_u = ease_in_out_cubic(min(1.0, u / 0.72))
        el = 85.0 + (35.0 - 85.0) * tilt_u
        az = 45.0 + 18.0 * ease_in_out_cubic(u)
        traj1.append({"az": round(az, 4), "el": round(el, 4)})

    # Shot 2 (10.0s - 25.0s -> 450 frames): greedy-input vs proj35_4dir_w10
    # Full 360 orbit across 45 -> 135 -> 225 -> 315 -> 45 deg with gentle dwell near each 90-deg mark
    n2 = 450
    traj2 = []
    for i in range(n2):
        u = i / max(1, n2 - 1)
        # Base linear sweep + slight periodic slowdown near u = 0, 0.25, 0.5, 0.75, 1.0
        az = 45.0 + 360.0 * (u - 0.022 * math.sin(8.0 * math.pi * u))
        traj2.append({"az": round(az, 4), "el": 35.0})

    # Shot 3A (25.0s - 34.5s -> 285 frames): 1-hop Focus+Context on V103 (greedy vs proj35_4dir_w10)
    n3a = 285
    traj3a = []
    for i in range(n3a):
        u = i / max(1, n3a - 1)
        az = 45.0 + 36.0 * math.sin(math.pi * u) * 0.75 + 15.0 * u
        traj3a.append({"az": round(az, 4), "el": 35.0})

    # Shot 3B (34.5s - 42.0s -> 225 frames): Single-pane proj35_4dir_w10 switching V103 -> V48
    # Frames 0..74 (2.5s): V103; Frame 75: switch to V48; Frames 75..224 (5.0s): V48
    n3b = 225
    traj3b = []
    for i in range(n3b):
        if i < 75:
            u = i / 74.0
            az = 45.0 + 18.0 * ease_in_out_cubic(u)
            traj3b.append({"az": round(az, 4), "el": 35.0, "vertex": "103"})
        else:
            u = (i - 75) / 149.0
            az = 45.0 + 30.0 * ease_in_out_cubic(u)
            traj3b.append({"az": round(az, 4), "el": 35.0, "vertex": "48"})

    # Shot 4A (42.0s - 51.0s -> 270 frames): cleaned_masuta_separated (greedy vs proj35_4dir_w10, V90)
    n4a = 270
    traj4a = []
    for i in range(n4a):
        u = i / max(1, n4a - 1)
        az = 45.0 + 65.0 * ease_in_out_cubic(u)
        traj4a.append({"az": round(az, 4), "el": 35.0})

    return {
        "shot1": {
            "width": 1840,
            "height": 760,
            "compare": True,
            "query": "?a=/_staged/dblp_flat2d.json&b=/_staged/dblp_proj4.json&theme=light&style=fill",
            "expected_text": "429",
            "spacing": 2.2,
            "wheel_ticks": 3,
            "frames": traj1,
        },
        "shot2": {
            "width": 1840,
            "height": 760,
            "compare": True,
            "query": "?a=/_staged/dblp_greedy.json&b=/_staged/dblp_proj4.json&theme=light&style=fill",
            "expected_text": "429",
            "spacing": 2.2,
            "wheel_ticks": 3,
            "frames": traj2,
        },
        "shot3a": {
            "width": 1840,
            "height": 760,
            "compare": True,
            "query": "?a=/_staged/dblp_greedy.json&b=/_staged/dblp_proj4.json&theme=light&style=focus&vertex=103&focuszoom=1",
            "expected_text": "87",
            "spacing": 1.3,
            "wheel_ticks": 0,
            "frames": traj3a,
        },
        "shot3b": {
            "width": 912,
            "height": 760,
            "compare": False,
            "query": "?a=/_staged/dblp_proj4.json&theme=light&style=focus&vertex=103&focuszoom=1",
            "expected_text": "87",
            "spacing": 1.3,
            "wheel_ticks": 0,
            "frames": traj3b,
        },
        "shot4a": {
            "width": 1840,
            "height": 760,
            "compare": True,
            "query": "?a=/_staged/masuta_greedy.json&b=/_staged/masuta_proj4.json&theme=light&style=focus&vertex=90&focuszoom=1",
            "expected_text": "325",
            "spacing": 1.0,
            "wheel_ticks": 0,
            "frames": traj4a,
        },
    }


NODE_WORKER = r"""
import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdtemp, readFile, realpath, rm, writeFile, mkdir } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { setTimeout as delay } from "node:timers/promises";

const [chromeBin, baseUrl, specPath, outDir] = process.argv.slice(2);
const spec = JSON.parse(await readFile(specPath, "utf8"));
const profile = await mkdtemp(join(await realpath(tmpdir()), `visnotes-vid-${spec.name}-`));
let child, socket;

async function wait(test, label) {
    const deadline = Date.now() + 60000;
    while (Date.now() < deadline) {
        if (child?.exitCode !== null) throw Error(`Chrome exited ${child.exitCode}`);
        const v = await test();
        if (v) return v;
        await delay(100);
    }
    throw Error(`Timeout waiting for ${label}`);
}

try {
    child = spawn(
        chromeBin,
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
        { windowsHide: true, stdio: "ignore" }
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
        if (pending.has(msg.id)) {
            pending.get(msg.id)(msg);
            pending.delete(msg.id);
        }
    });
    const send = (method, params = {}) => {
        const id = ++seq;
        return new Promise((res, rej) => {
            const timer = setTimeout(() => { pending.delete(id); rej(Error(`${method} timeout`)); }, 30000);
            pending.set(id, (msg) => {
                clearTimeout(timer);
                if (msg.error) rej(Error(`${method}: ${msg.error.message}`));
                else res(msg.result);
            });
            socket.send(JSON.stringify({ id, method, params }));
        });
    };
    const evaluate = async (expression) => {
        const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
        if (r.exceptionDetails) throw Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
        return r.result.value;
    };

    await send("Page.enable");
    await send("Emulation.setDeviceMetricsOverride", {
        width: spec.width,
        height: spec.height,
        deviceScaleFactor: 1,
        mobile: false,
    });
    await send("Page.navigate", { url: `${baseUrl}/viewer_visnotes.html${spec.query}` });
    await wait(
        () => evaluate(`(() => {
            const st = document.querySelector("#status");
            if (st?.classList.contains("error")) throw Error(st.textContent);
            const ca = document.querySelector("#pane-a .counts")?.textContent || "";
            if (!ca.includes(${JSON.stringify(spec.expected_text)})) return false;
            if (${spec.compare ? "true" : "false"}) {
                const cb = document.querySelector("#pane-b .counts")?.textContent || "";
                if (!cb.includes(${JSON.stringify(spec.expected_text)})) return false;
            }
            return true;
        })()`),
        `panes loaded for ${spec.name}`
    );

    const gridCols = spec.compare ? "1fr 1fr" : "1fr";
    const gapPx = spec.compare ? "16px" : "0px";
    await evaluate(`(() => {
        const st = document.createElement("style");
        st.textContent = \`
            .top, #status, aside, .pane-head, .legend-stack, figcaption { display: none !important; }
            html, body { margin: 0 !important; padding: 0 !important; overflow: hidden !important; background: #f8fafc !important; }
            .workspace { display: block !important; padding: 0 !important; width: 100vw !important; height: 100vh !important; }
            .panes { display: grid !important; grid-template-columns: ${gridCols} !important; gap: ${gapPx} !important; padding: 0 !important; width: 100vw !important; height: 100vh !important; }
            .pane { border: 1px solid #cbd5e1 !important; border-radius: 10px !important; box-shadow: none !important; height: 100vh !important; position: relative !important; background: #f8fafc !important; }
            .stage { height: calc(100vh - 2px) !important; width: 100% !important; }
            .pane-foot { position: absolute !important; right: 12px !important; bottom: 12px !important; border: 1px solid #cbd5e1 !important; border-radius: 8px !important; padding: 5px !important; background: rgba(255,255,255,0.94) !important; z-index: 20 !important; width: 164px !important; }
            figure { width: 100% !important; margin: 0 !important; }
            .overview { width: 152px !important; height: 98px !important; border: none !important; }
        \`;
        document.head.appendChild(st);
    })()`);
    await delay(120);

    // Apply layer spacing slider if needed
    if (Math.abs(spec.spacing - 1.0) > 1e-4) {
        await evaluate(`(() => {
            const el = document.querySelector("#spacing");
            el.value = String(${spec.spacing});
            el.dispatchEvent(new Event("input", { bubbles: true }));
        })()`);
        await delay(50);
    }

    // Re-center or re-focusZoom after resize
    if (spec.query.includes("focuszoom=1")) {
        await evaluate(`document.querySelector("#focus-zoom").click();`);
    } else {
        await evaluate(`document.querySelector("#reset-view").click();`);
    }
    await evaluate(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);

    const rect = await evaluate(`(() => {
        const r = document.querySelector("#pane-a .stage canvas").getBoundingClientRect();
        return {
            left: r.left,
            right: r.right,
            x: Math.round(r.left + r.width * 0.88),
            y: Math.round(r.top + r.height * 0.50),
            h: r.height,
        };
    })()`);

    // Optional wheel zoom in
    for (let w = 0; w < (spec.wheel_ticks || 0); w++) {
        await send("Input.dispatchMouseEvent", {
            type: "mouseWheel",
            x: Math.round((rect.left + rect.right) / 2),
            y: rect.y,
            deltaX: 0,
            deltaY: -120,
        });
    }
    if (spec.wheel_ticks > 0) {
        await evaluate(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);
    }

    // Use one continuous mousePressed + mouseMoved drag (no mouseReleased per frame!)
    // so viewer_visnotes.js never interprets small frame deltas (<=4px) as vertex clicks.
    let prevDxRound = 0;
    let prevDyRound = 0;
    let dragging = false;

    async function ensureDragStart() {
        if (!dragging) {
            await send("Input.dispatchMouseEvent", { type: "mousePressed", x: rect.x, y: rect.y, button: "left", clickCount: 1 });
            dragging = true;
        }
    }

    async function endDragSafely() {
        if (dragging) {
            // Ensure total distance from press exceeds 4px before mouseReleased so pick() is suppressed
            if (Math.hypot(prevDxRound, prevDyRound) <= 6) {
                await send("Input.dispatchMouseEvent", { type: "mouseMoved", x: rect.x - 10, y: rect.y, button: "left" });
            }
            await send("Input.dispatchMouseEvent", { type: "mouseReleased", x: rect.x - prevDxRound, y: rect.y + prevDyRound, button: "left", clickCount: 1 });
            dragging = false;
        }
    }

    async function moveCameraTo(targetAz, targetEl) {
        const dAz = targetAz - 45.0;
        const dEl = targetEl - 35.0;
        const cumDx = Math.round((dAz / 360.0) * rect.h);
        const cumDy = Math.round((dEl / 360.0) * rect.h);
        if (cumDx !== prevDxRound || cumDy !== prevDyRound) {
            await ensureDragStart();
            await send("Input.dispatchMouseEvent", { type: "mouseMoved", x: rect.x - cumDx, y: rect.y + cumDy, button: "left" });
            prevDxRound = cumDx;
            prevDyRound = cumDy;
            await evaluate(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);
        }
    }

    await mkdir(outDir, { recursive: true });
    let activeVertex = spec.query.includes("vertex=103") ? "103" : (spec.query.includes("vertex=90") ? "90" : null);
    const t0 = Date.now();
    for (let idx = 0; idx < spec.frames.length; idx++) {
        const f = spec.frames[idx];
        if (f.vertex && f.vertex !== activeVertex) {
            await endDragSafely();
            await evaluate(`(() => {
                const sel = document.querySelector("#node-results");
                const suffix = "· ID " + ${JSON.stringify(f.vertex)};
                const opt = Array.from(sel.options).find(o => o.textContent.trim().endsWith(suffix));
                if (!opt) throw Error("Vertex option not found: " + suffix);
                sel.value = opt.value;
                sel.dispatchEvent(new Event("change", { bubbles: true }));
                document.querySelector("#focus-zoom").click();
            })()`);
            await evaluate(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);
            prevDxRound = 0;
            prevDyRound = 0;
            activeVertex = f.vertex;
        }
        await moveCameraTo(f.az, f.el);
        // Assert selection state was never corrupted by pointer events
        if (idx === 0 || idx % 60 === 0 || idx === spec.frames.length - 1) {
            await evaluate(`(() => {
                const h3 = document.querySelector("#node-details h3")?.textContent || "";
                const hidden = document.querySelector("#node-details")?.hidden;
                const expected = ${JSON.stringify(activeVertex)};
                if (expected === null) {
                    if (!hidden) throw Error("Unexpected vertex selection in full-graph mode: " + h3);
                } else {
                    if (hidden || !h3.trim().endsWith("ID " + expected)) {
                        throw Error("Selection drifted from ID " + expected + " to: " + h3);
                    }
                }
            })()`);
        }
        const shot = await send("Page.captureScreenshot", { format: "png", optimizeForSpeed: true });
        const fname = String(idx).padStart(4, "0") + ".png";
        await writeFile(join(outDir, fname), Buffer.from(shot.data, "base64"));
        if ((idx + 1) % 60 === 0 || idx === spec.frames.length - 1) {
            console.log(`[${spec.name}] ${idx + 1}/${spec.frames.length} (${((Date.now() - t0) / 1000).toFixed(1)}s)`);
        }
    }
    await endDragSafely();
} finally {
    socket?.close();
    child?.kill();
    await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
}
"""


def stage_layouts(staged_dir: Path) -> dict[str, dict[str, str]]:
    staged_dir.mkdir(parents=True, exist_ok=True)
    sources = {
        "dblp_greedy": ROOT / "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/greedy-input/deterministic/layout.json",
        "dblp_proj4": ROOT / "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/proj35_4dir_w10/seed-0/layout.json",
        "masuta_greedy": ROOT / "results/experiments/visnotes_final_bench_01/cases/cleaned_masuta_separated/greedy-input/deterministic/layout.json",
        "masuta_proj4": ROOT / "results/experiments/visnotes_final_bench_01/cases/cleaned_masuta_separated/proj35_4dir_w10/seed-0/layout.json",
    }
    provenance: dict[str, dict[str, str]] = {}
    for key, src in sources.items():
        dst = staged_dir / f"{key}.json"
        shutil.copy2(src, dst)
        provenance[key] = {
            "source": str(src.relative_to(ROOT)).replace("\\", "/"),
            "sha256": sha256_file(src),
        }
    # Create flat 2D planar copy (all layers = 0) in temp staged dir for Shot 1
    dblp_data = json.loads(sources["dblp_proj4"].read_text(encoding="utf-8"))
    for edge in dblp_data["hyperedges"]:
        edge["layer"] = 0
    flat_path = staged_dir / "dblp_flat2d.json"
    flat_path.write_text(json.dumps(dblp_data, ensure_ascii=False), encoding="utf-8")
    provenance["dblp_flat2d"] = {
        "source": "derived_layer0_from_dblp_proj4",
        "sha256": sha256_file(flat_path),
    }
    return provenance


def make_http_server(staged: Path) -> ThreadingHTTPServer:
    class Handler(SimpleHTTPRequestHandler):
        def translate_path(self, path: str) -> str:
            clean = path.split("?", 1)[0]
            if clean.startswith("/_staged/"):
                return str(staged / clean[len("/_staged/"):])
            return str(ROOT / clean.lstrip("/"))

        def log_message(self, fmt: str, *args: Any) -> None:
            return

    Handler.extensions_map = {
        **SimpleHTTPRequestHandler.extensions_map,
        ".js": "text/javascript; charset=utf-8",
        ".mjs": "text/javascript; charset=utf-8",
        ".json": "application/json; charset=utf-8",
        ".html": "text/html; charset=utf-8",
    }

    class FastHTTPServer(ThreadingHTTPServer):
        request_queue_size = 64
        allow_reuse_address = True

    return FastHTTPServer(("127.0.0.1", 0), Handler)


def run_worker(chrome_bin: str, staged: Path, mjs_path: Path, spec_dir: Path, name: str, spec: dict[str, Any]) -> tuple[str, float]:
    t0 = time.perf_counter()
    server = make_http_server(staged)
    port = server.server_address[1]
    base_url = f"http://127.0.0.1:{port}"
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        spec_file = spec_dir / f"{name}.json"
        payload = {"name": name, **spec}
        spec_file.write_text(json.dumps(payload), encoding="utf-8")
        out_dir = RAW_FRAMES_DIR / name
        if out_dir.exists():
            shutil.rmtree(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            ["node", "--experimental-websocket", str(mjs_path), chrome_bin, base_url, str(spec_file), str(out_dir)],
            check=True,
        )
    finally:
        server.shutdown()
        server.server_close()
    return name, time.perf_counter() - t0


def main() -> int:
    parser = argparse.ArgumentParser(description="Capture WebGL frames for VisNotes video.")
    parser.add_argument("--clips", nargs="+", default=["all"], help="Clips to capture: all or subset of shot1 shot2 shot3a shot3b shot4a")
    parser.add_argument("--workers", type=int, default=4, help="Parallel headless Chrome workers")
    args = parser.parse_args()

    all_specs = build_clip_specs()
    selected = list(all_specs.keys()) if "all" in args.clips else args.clips
    for c in selected:
        if c not in all_specs:
            raise ValueError(f"Unknown clip: {c}")

    RAW_FRAMES_DIR.mkdir(parents=True, exist_ok=True)
    chrome_bin = find_chrome()

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        staged = td_path / "_staged"
        spec_dir = td_path / "_specs"
        spec_dir.mkdir()
        provenance = stage_layouts(staged)
        mjs_path = td_path / "worker.mjs"
        mjs_path.write_text(NODE_WORKER, encoding="utf-8")

        timings: dict[str, float] = {}
        t_start = time.perf_counter()
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futs = [
                pool.submit(run_worker, chrome_bin, staged, mjs_path, spec_dir, name, all_specs[name])
                for name in selected
            ]
            for fut in concurrent.futures.as_completed(futs):
                cname, dt = fut.result()
                timings[cname] = round(dt, 2)

        manifest = {
            "fps": FPS,
            "total_capture_seconds": round(time.perf_counter() - t_start, 2),
            "clip_timings_seconds": timings,
            "provenance": provenance,
            "clips": {name: {"frame_count": len(all_specs[name]["frames"]), "frames": all_specs[name]["frames"]} for name in selected},
        }
        (VIDEO_EXP_DIR / "capture_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print("Capture finished:", json.dumps({"timings": timings, "total_s": manifest["total_capture_seconds"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
