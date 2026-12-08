// Batch offline high-DPI (up to 3x DPR) screenshot capture for Fig. 1, Fig. 4, Fig. 5.
// Fully offline: serves local vendor/three assets (and optionally git HEAD legacy viewer for Fig. 4 ablation).
// Usage: node experiments/visnotes_visual_refresh_01/capture_fig_shots.mjs --manifest <jobs.json>

import { execFileSync, spawn } from "node:child_process";
import { once } from "node:events";
import { existsSync } from "node:fs";
import { mkdir, mkdtemp, readFile, realpath, rm, stat, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, extname, isAbsolute, join, normalize, resolve } from "node:path";
import { setTimeout as delay } from "node:timers/promises";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, "../..");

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
    for (const candidate of candidates) {
        if (existsSync(candidate)) return candidate;
    }
    throw new Error("Chrome or Edge executable not found. Set CHROME_BIN.");
}

function resolvePath(p) {
    return isAbsolute(p) ? p : resolve(root, p);
}

function loadLegacyViewerFromGit() {
    const html = execFileSync("git", ["show", "HEAD:viewer_visnotes.html"], { cwd: root });
    const js = execFileSync("git", ["show", "HEAD:viewer_visnotes.js"], { cwd: root });
    return { html, js };
}

async function resolveStaticFile(pathname) {
    const allowedPrefixes = ["/vendor/three/"];
    const allowedExact = new Set(["/viewer_visnotes.html", "/viewer_visnotes.js"]);
    if (!allowedExact.has(pathname) && !allowedPrefixes.some((p) => pathname.startsWith(p))) {
        return null;
    }
    const rel = normalize(pathname).replace(/^[/\\]+/, "");
    const abs = resolve(root, rel);
    if (!abs.startsWith(root)) return null;
    const info = await stat(abs).catch(() => null);
    if (!info || !info.isFile()) return null;
    return { abs, body: await readFile(abs) };
}

async function main() {
    const argv = process.argv.slice(2);
    const mIdx = argv.indexOf("--manifest");
    if (mIdx < 0 || !argv[mIdx + 1]) {
        throw new Error("Usage: node capture_fig_shots.mjs --manifest <jobs.json>");
    }
    const manifestPath = resolvePath(argv[mIdx + 1]);
    const manifest = JSON.parse(await readFile(manifestPath, "utf8"));
    const jobs = manifest.jobs || [];
    if (!jobs.length) {
        console.log("No capture jobs in manifest.");
        return;
    }

    const needsLegacy = jobs.some((j) => j.legacy);
    const legacyAssets = needsLegacy ? loadLegacyViewerFromGit() : null;

    // Preload all referenced layout JSONs into memory map
    const layoutMap = new Map();
    const edgeCounts = new Map();
    let layoutSeq = 0;
    const registerLayout = async (filePath) => {
        const abs = resolvePath(filePath);
        if (layoutMap.has(abs)) return layoutMap.get(abs);
        const bytes = await readFile(abs);
        const parsed = JSON.parse(bytes.toString("utf8"));
        const route = `/_layouts/l_${++layoutSeq}.json`;
        layoutMap.set(abs, { route, bytes, edgeCount: parsed.hyperedges.length });
        edgeCounts.set(route, parsed.hyperedges.length);
        return layoutMap.get(abs);
    };

    const preparedJobs = [];
    for (const job of jobs) {
        const la = await registerLayout(job.a);
        const lb = job.b ? await registerLayout(job.b) : null;
        preparedJobs.push({ ...job, la, lb, outAbs: resolvePath(job.out) });
    }

    const routeToBytes = new Map();
    for (const entry of layoutMap.values()) {
        routeToBytes.set(entry.route, entry.bytes);
    }

    const server = createServer(async (req, res) => {
        try {
            const pathname = new URL(req.url, "http://127.0.0.1").pathname;
            if (routeToBytes.has(pathname)) {
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(routeToBytes.get(pathname));
                return;
            }
            if (legacyAssets && pathname === "/legacy/viewer_visnotes.html") {
                const patched = legacyAssets.html
                    .toString("utf8")
                    .replace("./viewer_visnotes.js", "/legacy/viewer_visnotes.js");
                res.writeHead(200, { "Content-Type": MIME[".html"] }).end(patched);
                return;
            }
            if (legacyAssets && pathname === "/legacy/viewer_visnotes.js") {
                res.writeHead(200, { "Content-Type": MIME[".js"] }).end(legacyAssets.js);
                return;
            }
            const effectivePath = pathname.startsWith("/legacy/vendor/three/")
                ? pathname.slice("/legacy".length)
                : pathname;
            const found = await resolveStaticFile(effectivePath);
            if (!found) {
                res.writeHead(404).end();
                return;
            }
            const ext = extname(found.abs).toLowerCase();
            res.writeHead(200, { "Content-Type": MIME[ext] || "application/octet-stream" }).end(found.body);
        } catch (err) {
            res.writeHead(500).end(String(err));
        }
    });

    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const chrome = findChrome();
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-figshots-"));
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

        for (const job of preparedJobs) {
            const width = job.width || 800;
            const height = job.height || 640;
            const dpr = job.dpr || 3;
            await send("Emulation.setDeviceMetricsOverride", {
                width,
                height,
                deviceScaleFactor: dpr,
                mobile: false,
            });

            const qp = new URLSearchParams();
            qp.set("a", job.la.route);
            if (job.lb) qp.set("b", job.lb.route);
            const q = job.query || {};
            for (const [k, v] of Object.entries(q)) {
                if (v !== null && v !== undefined && v !== false) {
                    qp.set(k, v === true ? "1" : String(v));
                }
            }
            const htmlPath = job.legacy ? "/legacy/viewer_visnotes.html" : "/viewer_visnotes.html";
            const url = `${base}${htmlPath}?${qp.toString()}`;

            await send("Page.navigate", { url });

            const expectA = String(job.la.edgeCount);
            const expectB = job.lb ? String(job.lb.edgeCount) : null;
            const hasVertex = q.vertex !== undefined && q.vertex !== null && q.vertex !== "none";
            const isChromeless = String(q.chromeless || "") === "1" || q.chromeless === true;

            await wait(
                () => evaluate(`(() => {
                    const st = document.querySelector("#status");
                    if (st?.classList.contains("error")) throw Error(st.textContent);
                    const norm = (s) => (s || "").replace(/[,\\s]/g, "");
                    const ca = norm(document.querySelector("#pane-a .counts")?.textContent);
                    if (!ca.includes(${JSON.stringify(expectA)})) return false;
                    if (${JSON.stringify(expectB)} !== null) {
                        const cb = norm(document.querySelector("#pane-b .counts")?.textContent);
                        if (!cb.includes(${JSON.stringify(expectB)})) return false;
                    }
                    const canvasA = document.querySelector("#pane-a canvas");
                    if (!canvasA || canvasA.width === 0 || canvasA.height === 0) return false;
                    if (${JSON.stringify(hasVertex && !isChromeless)}) {
                        const expM = ${job.lb ? 2 : 1};
                        if (document.querySelectorAll("#node-details .memberships").length < expM) return false;
                    }
                    return true;
                })()`),
                `job ${job.id} rendered`,
            );

            // Optional post-load JS hook (e.g., for legacy viewer hiding chrome if chromeless wasn't supported)
            if (job.postScript) {
                await evaluate(job.postScript);
            }

            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(r))))");
            await delay(120);

            let clip = undefined;
            if (job.cropSelector) {
                const rect = await evaluate(`(() => {
                    const el = document.querySelector(${JSON.stringify(job.cropSelector)});
                    if (!el) return null;
                    const r = el.getBoundingClientRect();
                    return { x: r.x, y: r.y, width: r.width, height: r.height };
                })()`);
                if (rect && rect.width > 0 && rect.height > 0) {
                    clip = { x: rect.x, y: rect.y, width: rect.width, height: rect.height, scale: 1 };
                }
            }

            const shotParams = { format: "png" };
            if (clip) shotParams.clip = clip;
            const shot = await send("Page.captureScreenshot", shotParams);
            await mkdir(dirname(job.outAbs), { recursive: true });
            await writeFile(job.outAbs, Buffer.from(shot.data, "base64"));
            console.log(`Captured [${job.id}] -> ${job.outAbs}`);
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
