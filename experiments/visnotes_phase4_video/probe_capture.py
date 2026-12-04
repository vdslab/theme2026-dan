"""Quick probe to benchmark headless Chrome CDP WebGL capture and verify OrbitControls drag angles."""
from __future__ import annotations

import json
import math
import shutil
import subprocess
import tempfile
import threading
import time
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent / "_probe"


def find_chrome() -> str:
    candidates = [
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    ]
    for c in candidates:
        if Path(c).is_file():
            return c
    raise FileNotFoundError("Chrome/Edge not found")


NODE_PROBE = r"""
import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdtemp, readFile, realpath, rm, writeFile, mkdir } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, dirname } from "node:path";
import { setTimeout as delay } from "node:timers/promises";

const [chromeBin, baseUrl, outDir] = process.argv.slice(2);
const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-vid-probe-"));
let child, socket;

async function wait(test, label) {
    const deadline = Date.now() + 45000;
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
            const timer = setTimeout(() => { pending.delete(id); rej(Error(`${method} timeout`)); }, 25000);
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
    await send("Emulation.setDeviceMetricsOverride", { width: 1840, height: 760, deviceScaleFactor: 1, mobile: false });
    await send("Page.navigate", { url: `${baseUrl}/viewer_visnotes.html?a=/_staged/a.json&b=/_staged/b.json&theme=light&style=fill` });
    await wait(
        () => evaluate(`(() => {
            const st = document.querySelector("#status");
            if (st?.classList.contains("error")) throw Error(st.textContent);
            const ca = document.querySelector("#pane-a .counts")?.textContent || "";
            const cb = document.querySelector("#pane-b .counts")?.textContent || "";
            return ca.includes("429") && cb.includes("429");
        })()`),
        "panes loaded"
    );

    // Inject clean presentation CSS without touching source files
    await evaluate(`(() => {
        const st = document.createElement("style");
        st.textContent = \`
            .top, #status, aside, .pane-head, .legend-stack, figcaption { display: none !important; }
            html, body { margin: 0 !important; padding: 0 !important; overflow: hidden !important; background: #f8fafc !important; }
            .workspace { display: block !important; padding: 0 !important; width: 100vw !important; height: 100vh !important; }
            .panes.compare { display: grid !important; grid-template-columns: 1fr 1fr !important; gap: 16px !important; padding: 0 !important; width: 100vw !important; height: 100vh !important; }
            .pane { border: 1px solid #cbd5e1 !important; border-radius: 10px !important; box-shadow: none !important; height: 100vh !important; position: relative !important; background: #f8fafc !important; }
            .stage { height: calc(100vh - 2px) !important; width: 100% !important; }
            .pane-foot { position: absolute !important; right: 12px !important; bottom: 12px !important; border: 1px solid #cbd5e1 !important; border-radius: 8px !important; padding: 5px !important; background: rgba(255,255,255,0.92) !important; z-index: 20 !important; width: 170px !important; }
            figure { width: 100% !important; margin: 0 !important; }
            .overview { width: 158px !important; height: 104px !important; border: none !important; }
        \`;
        document.head.appendChild(st);
    })()`);
    await delay(150);
    await evaluate(`document.querySelector("#reset-view").click();`);
    await evaluate(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);

    const rect = await evaluate(`(() => {
        const r = document.querySelector("#pane-a .stage canvas").getBoundingClientRect();
        return { x: r.left + r.width / 2, y: r.top + r.height / 2, h: r.height };
    })()`);
    console.log("Stage rect:", JSON.stringify(rect));

    await mkdir(outDir, { recursive: true });
    const t0 = Date.now();
    // Capture 45 deg (initial), then drag +90 deg 3 times (135, 225, 315)
    for (let i = 0; i < 4; i++) {
        const shot = await send("Page.captureScreenshot", { format: "png" });
        await writeFile(join(outDir, `az_${i}.png`), Buffer.from(shot.data, "base64"));
        if (i < 3) {
            // 90 deg = PI/2 -> dx = rect.h / 4
            const dx = rect.h / 4;
            await send("Input.dispatchMouseEvent", { type: "mousePressed", x: rect.x, y: rect.y, button: "left", clickCount: 1 });
            await send("Input.dispatchMouseEvent", { type: "mouseMoved", x: rect.x - dx, y: rect.y, button: "left" });
            await send("Input.dispatchMouseEvent", { type: "mouseReleased", x: rect.x - dx, y: rect.y, button: "left", clickCount: 1 });
            await evaluate(`new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))`);
        }
    }
    console.log("4 frames took ms:", Date.now() - t0);
} finally {
    socket?.close();
    child?.kill();
    await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
}
"""


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        staged = td_path / "_staged"
        staged.mkdir()
        shutil.copy2(
            ROOT / "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/greedy-input/deterministic/layout.json",
            staged / "a.json",
        )
        shutil.copy2(
            ROOT / "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/proj35_4dir_w10/seed-0/layout.json",
            staged / "b.json",
        )
        mjs = td_path / "probe.mjs"
        mjs.write_text(NODE_PROBE, encoding="utf-8")

        class Handler(SimpleHTTPRequestHandler):
            def translate_path(self, path: str) -> str:
                clean = path.split("?", 1)[0]
                if clean.startswith("/_staged/"):
                    return str(staged / clean[len("/_staged/"):])
                return str(ROOT / clean.lstrip("/"))

            def log_message(self, fmt: str, *args) -> None:
                return

        Handler.extensions_map = {
            **SimpleHTTPRequestHandler.extensions_map,
            ".js": "text/javascript; charset=utf-8",
            ".mjs": "text/javascript; charset=utf-8",
            ".json": "application/json; charset=utf-8",
            ".html": "text/html; charset=utf-8",
        }
        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        port = server.server_address[1]
        t = threading.Thread(target=server.serve_forever, daemon=True)
        t.start()
        try:
            subprocess.run(
                ["node", "--experimental-websocket", str(mjs), find_chrome(), f"http://127.0.0.1:{port}", str(OUT_DIR)],
                check=True,
            )
        finally:
            server.shutdown()
            server.server_close()


if __name__ == "__main__":
    main()
