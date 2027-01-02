// Reusable headless WebGL viewer performance benchmark harness.
// Measures load time, build time, single & synced-dual FPS, draw calls, hover/pick/spacing latency,
// and JS/GPU buffer memory across DBLP-TPAMI '13-'20, Vispubdata LCC, and DBLP-TVCG '13-'20.
//
// Usage (run ONLY during exclusive heavy slot for full 3-dataset sweep):
//   node experiments/viewer_perf_and_demo_01/benchmark_viewer.mjs \
//     --main-repo <repo_root> \
//     --tag after_tier1 \
//     --datasets tpami,vispubdata,tvcg \
//     --frames 36 \
//     --out results/experiments/viewer_perf_and_demo_01/bench_after_tier1.json

import { execFileSync, spawn } from "node:child_process";
import { once } from "node:events";
import { existsSync } from "node:fs";
import { mkdir, mkdtemp, readFile, realpath, rm, stat, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, extname, isAbsolute, join, normalize, relative, resolve } from "node:path";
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

const AUDIT_SEAM = "    const params = new URLSearchParams(window.location.search);";

const DEFAULT_DATASETS = {
    tpami: {
        name: "DBLP-TPAMI '13-'20",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        b: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/greedy_firstfit_seed0__H_ref__uniform.json",
        hubVertex: "285",
    },
    vispubdata: {
        name: "Vispubdata '10-'21 LCC",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        b: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/greedy_firstfit_seed0__H_ref__uniform.json",
        hubVertex: "1037",
    },
    tvcg: {
        name: "DBLP-TVCG '13-'20",
        a: "results/experiments/visnotes_fixed_height_final_01/layouts/dblp_tvcg_2013_2020/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        b: "results/experiments/visnotes_fixed_height_final_01/layouts/dblp_tvcg_2013_2020/greedy_firstfit_seed0__H_ref__wf_best.json",
        hubVertex: "0",
    },
};

function getArg(argv, flag, fallback = null) {
    const idx = argv.indexOf(flag);
    return idx >= 0 && idx + 1 < argv.length ? argv[idx + 1] : fallback;
}

function findBrowser() {
    const candidates = [
        process.env.CHROME_BIN,
        join(process.env["ProgramFiles(x86)"] || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe"),
    ].filter(Boolean);
    for (const c of candidates) {
        if (existsSync(c)) return c;
    }
    throw new Error("Chrome or Edge executable not found. Set CHROME_BIN.");
}

function resolveDataPath(p, mainRepoRoot, trackARoot = null) {
    if (isAbsolute(p)) return p;
    const candidates = [
        resolve(root, p),
        ...(trackARoot ? [resolve(trackARoot, p)] : []),
        resolve(mainRepoRoot, p),
    ];
    for (const cand of candidates) {
        if (existsSync(cand)) return cand;
    }
    return resolve(mainRepoRoot, p);
}

function percentile(values, q) {
    if (!values.length) return null;
    const sorted = [...values].sort((a, b) => a - b);
    const pos = (sorted.length - 1) * q;
    const lo = Math.floor(pos);
    const hi = Math.ceil(pos);
    if (lo === hi) return sorted[lo];
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
}

function toRelPosix(absPath, baseRoot) {
    const rel = relative(baseRoot, absPath).replace(/\\/g, "/");
    return rel.startsWith("..") ? absPath.split(/[/\\]/).slice(-3).join("/") : rel;
}

function injectTimingHooks(jsSource) {
    if (!jsSource.includes(AUDIT_SEAM)) {
        throw new Error("Audit seam not found in viewer_visnotes.js");
    }
    return jsSource.replace(
        AUDIT_SEAM,
        `    globalThis.__audit = { views, state, choose, focusZoomSelection, resetView, refresh, fit };\n${AUDIT_SEAM}`,
    );
}

function formatMarkdown(report) {
    const lines = [
        `# Viewer Performance Benchmark (${report.tag})`,
        "",
        `- Git ref: \`${report.ref || "worktree"}\``,
        `- Browser: \`${report.browserName}\` (SwiftShader software WebGL)`,
        `- Viewport: \`${report.width}x${report.height}\` @ DPR \`${report.dpr}\``,
        `- Orbit frames sampled: \`${report.frames}\``,
        "",
        "| Dataset | Mode | Edges | Layers | Load+Build (ms) | Draw Calls | Triangles | Geometries | Hover p50/p95 (ms) | Pick p50 (ms) | Spacing tick (ms) | Mean FPS | p95 Frame (ms) | JS Heap (MB) | GPU Buf Est (MB) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ];
    for (const r of report.results) {
        lines.push(
            `| ${r.datasetName} | ${r.mode} | ${r.edgeCount} | ${r.layerCount} | ${r.loadBuildWallMs} | ${r.drawCalls} | ${r.triangles} | ${r.geometries} | ${r.hoverP50Ms}/${r.hoverP95Ms} | ${r.pickP50Ms} | ${r.spacingTickMs} | ${r.fpsMean} | ${r.frameP95Ms} | ${r.jsHeapUsedMB ?? "n/a"} | ${r.gpuBufferEstMB} |`,
        );
    }
    return lines.join("\n") + "\n";
}

async function runCase(send, evaluate, wait, url, frames, mode, dsMeta) {
    const t0 = Date.now();
    await send("Page.navigate", { url });
    await wait(
        () => evaluate(`(() => {
            const st = document.querySelector("#status");
            if (st?.classList.contains("error")) throw new Error(st.textContent);
            return Boolean(globalThis.__viewerReady && globalThis.__audit?.views?.[0]?.data);
        })()`),
        `${dsMeta.name} (${mode}) loaded`,
        90_000,
    );
    const loadBuildWallMs = Date.now() - t0;

    await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))");
    await delay(100);

    const metrics = await evaluate(`(async () => {
        const a = globalThis.__audit;
        const active = a.views.filter((v) => !v.element.hidden && v.data);
        const v0 = active[0];

        // Estimate GPU buffer memory across all active scenes
        const seenGeoms = new Set();
        let gpuBytes = 0;
        for (const v of active) {
            v.scene.traverse((obj) => {
                const g = obj.geometry;
                if (!g || seenGeoms.has(g)) return;
                seenGeoms.add(g);
                if (g.attributes) {
                    for (const attr of Object.values(g.attributes)) {
                        if (attr?.array?.byteLength) gpuBytes += attr.array.byteLength;
                    }
                }
                if (g.index?.array?.byteLength) gpuBytes += g.index.array.byteLength;
            });
        }

        // Orbit render loop FPS sample (synchronous render calls, 1 render per rAF step)
        const N = ${frames};
        const tAngles = v0.controls.target.clone();
        const dist = Math.max(2, v0.camera.position.distanceTo(tAngles));
        const el = 35 * Math.PI / 180;
        const frameDts = [];
        for (let i = 0; i < N; i++) {
            const az = (Math.PI / 4) + (2 * Math.PI * i) / N;
            v0.camera.position.set(
                tAngles.x + dist * Math.cos(az) * Math.cos(el),
                tAngles.y + dist * Math.sin(az) * Math.cos(el),
                tAngles.z + dist * Math.sin(el),
            );
            const f0 = performance.now();
            v0.controls.update();
            for (const v of active) v.render();
            frameDts.push(performance.now() - f0);
        }

        // Draw calls summed across active panes
        let drawCalls = 0, triangles = 0, geometries = 0, textures = 0;
        for (const v of active) {
            drawCalls += v.renderer.info.render.calls;
            triangles += v.renderer.info.render.triangles;
            geometries += v.renderer.info.memory.geometries;
            textures += v.renderer.info.memory.textures;
        }

        // Hover latency (36 sample grid points, excluding first cold grid build for warm p50/p95)
        const rect = v0.renderer.domElement.getBoundingClientRect();
        const hoverTimes = [];
        const pickTimes = [];
        // Warm pick grid once
        v0.pick({ clientX: rect.left + rect.width * 0.5, clientY: rect.top + rect.height * 0.5 }, 10);
        for (let i = 0; i < 36; i++) {
            const gx = (i % 6) / 5;
            const gy = Math.floor(i / 6) / 5;
            const ev = { clientX: rect.left + rect.width * (0.30 + 0.40 * gx), clientY: rect.top + rect.height * (0.30 + 0.40 * gy) };
            const th0 = performance.now();
            v0.hitTestHover(ev);
            hoverTimes.push(performance.now() - th0);
            const tp0 = performance.now();
            v0.pick(ev, 10);
            pickTimes.push(performance.now() - tp0);
        }

        // Spacing drag O(K) tick latency (10 ticks)
        const spEl = document.getElementById("spacing");
        const tSp0 = performance.now();
        for (let k = 0; k < 10; k++) {
            spEl.value = (1.0 + 0.1 * k).toFixed(1);
            spEl.dispatchEvent(new Event("input", { bubbles: true }));
        }
        const spacingTickMs = +((performance.now() - tSp0) / 10).toFixed(2);
        spEl.value = "1.0";
        spEl.dispatchEvent(new Event("input", { bubbles: true }));

        // Rebuild time breakdown
        const tRb0 = performance.now();
        const bnd = v0.bounds;
        v0.rebuild(bnd, "light", true);
        v0.prepare(a.state());
        const rebuildMs = +(performance.now() - tRb0).toFixed(2);

        const mem = performance.memory ? {
            usedJSHeapMB: +(performance.memory.usedJSHeapSize / 1048576).toFixed(2),
            totalJSHeapMB: +(performance.memory.totalJSHeapSize / 1048576).toFixed(2),
        } : null;

        return {
            edgeCount: v0.data.edges.length,
            nodeCount: v0.data.nodes.size,
            layerCount: v0.data.levels.size,
            drawCalls,
            triangles,
            geometries,
            textures,
            gpuBufferEstMB: +(gpuBytes / 1048576).toFixed(2),
            frameDts,
            hoverTimes,
            pickTimes,
            spacingTickMs,
            rebuildMs,
            jsHeapUsedMB: mem?.usedJSHeapMB ?? null,
            jsHeapTotalMB: mem?.totalJSHeapMB ?? null,
            preserveDrawingBuffer: v0.renderer.getContext().getContextAttributes()?.preserveDrawingBuffer,
        };
    })()`);

    const frameMean = metrics.frameDts.reduce((s, x) => s + x, 0) / Math.max(1, metrics.frameDts.length);
    return {
        datasetName: dsMeta.name,
        mode,
        edgeCount: metrics.edgeCount,
        nodeCount: metrics.nodeCount,
        layerCount: metrics.layerCount,
        loadBuildWallMs,
        rebuildMs: metrics.rebuildMs,
        drawCalls: metrics.drawCalls,
        triangles: metrics.triangles,
        geometries: metrics.geometries,
        textures: metrics.textures,
        hoverP50Ms: +percentile(metrics.hoverTimes, 0.5).toFixed(3),
        hoverP95Ms: +percentile(metrics.hoverTimes, 0.95).toFixed(3),
        pickP50Ms: +percentile(metrics.pickTimes, 0.5).toFixed(3),
        spacingTickMs: metrics.spacingTickMs,
        frameMeanMs: +frameMean.toFixed(2),
        frameP95Ms: +percentile(metrics.frameDts, 0.95).toFixed(2),
        fpsMean: frameMean > 0 ? +(1000 / frameMean).toFixed(2) : null,
        jsHeapUsedMB: metrics.jsHeapUsedMB,
        jsHeapTotalMB: metrics.jsHeapTotalMB,
        gpuBufferEstMB: metrics.gpuBufferEstMB,
        preserveDrawingBuffer: metrics.preserveDrawingBuffer,
    };
}

async function main() {
    const argv = process.argv.slice(2);
    const ref = getArg(argv, "--ref", null);
    const tag = getArg(argv, "--tag", ref ? `ref_${ref}` : "after_tier1");
    const mainRepoRoot = resolve(getArg(argv, "--main-repo", root));
    const trackARoot = getArg(argv, "--track-a-root", null) ? resolve(getArg(argv, "--track-a-root")) : null;
    const colorMode = getArg(argv, "--color", "cool_wcag");
    const datasetsArg = getArg(argv, "--datasets", "tpami,vispubdata,tvcg").split(",").map((s) => s.trim()).filter(Boolean);
    const frames = Number.parseInt(getArg(argv, "--frames", "24"), 10);
    const width = Number.parseInt(getArg(argv, "--width", "1280"), 10);
    const height = Number.parseInt(getArg(argv, "--height", "800"), 10);
    const dpr = Number.parseFloat(getArg(argv, "--dpr", "1"));
    const outPath = resolve(getArg(argv, "--out", `results/experiments/viewer_perf_and_demo_01/bench_${tag}.json`));
    const includeDual = !argv.includes("--single-only");
    const dryRun = argv.includes("--dry-run");

    const selected = datasetsArg.map((key) => {
        const meta = DEFAULT_DATASETS[key];
        if (!meta) throw new Error(`Unknown dataset key: ${key}`);
        const aAbs = resolveDataPath(meta.a, mainRepoRoot, trackARoot);
        const bAbs = resolveDataPath(meta.b, mainRepoRoot, trackARoot);
        return {
            key,
            ...meta,
            aAbs,
            bAbs,
            aExists: existsSync(aAbs),
            bExists: existsSync(bAbs),
        };
    });

    if (dryRun) {
        const browser = findBrowser();
        console.log(JSON.stringify({
            dryRun: true,
            tag,
            ref,
            browserName: browser.split(/[/\\]/).pop(),
            frames,
            includeDual,
            datasets: selected.map((d) => ({
                key: d.key,
                name: d.name,
                a: toRelPosix(d.aAbs, mainRepoRoot),
                aExists: d.aExists,
                b: toRelPosix(d.bAbs, mainRepoRoot),
                bExists: d.bExists,
            })),
        }, null, 2));
        return;
    }

    let htmlBytes;
    let jsText;
    if (ref) {
        htmlBytes = execFileSync("git", ["show", `${ref}:viewer_visnotes.html`], { cwd: mainRepoRoot });
        jsText = execFileSync("git", ["show", `${ref}:viewer_visnotes.js`], { cwd: mainRepoRoot, maxBuffer: 16 * 1024 * 1024 }).toString("utf8");
    } else {
        htmlBytes = await readFile(resolve(root, "viewer_visnotes.html"));
        jsText = await readFile(resolve(root, "viewer_visnotes.js"), "utf8");
    }
    const instrumentedJs = Buffer.from(injectTimingHooks(jsText), "utf8");

    const routes = new Map();
    for (const ds of selected) {
        if (!ds.aExists) throw new Error(`Missing layout file: ${ds.a}`);
        routes.set(`/_data/${ds.key}_a.json`, await readFile(ds.aAbs));
        if (includeDual && ds.bExists) {
            routes.set(`/_data/${ds.key}_b.json`, await readFile(ds.bAbs));
        }
    }

    const server = createServer(async (req, res) => {
        try {
            const pathname = new URL(req.url, "http://127.0.0.1").pathname;
            if (routes.has(pathname)) {
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(routes.get(pathname));
                return;
            }
            if (pathname === "/viewer_visnotes.html") {
                res.writeHead(200, { "Content-Type": MIME[".html"] }).end(htmlBytes);
                return;
            }
            if (pathname === "/viewer_visnotes.js") {
                res.writeHead(200, { "Content-Type": MIME[".js"] }).end(instrumentedJs);
                return;
            }
            if (pathname.startsWith("/vendor/three/")) {
                const rel = normalize(pathname).replace(/^[/\\]+/, "");
                const abs = resolve(root, rel);
                if (!abs.startsWith(root)) { res.writeHead(403).end(); return; }
                const info = await stat(abs).catch(() => null);
                if (!info || !info.isFile()) { res.writeHead(404).end(); return; }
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
    const browser = findBrowser();
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-bench-"));
    let child;
    let socket;

    async function wait(test, label, timeoutMs = 90_000) {
        const deadline = Date.now() + timeoutMs;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw new Error(`Browser exited with code ${child.exitCode}`);
            const val = await test();
            if (val) return val;
            await delay(100);
        }
        throw new Error(`Timed out waiting for: ${label}`);
    }

    try {
        child = spawn(
            browser,
            [
                "--headless=new",
                "--no-sandbox",
                "--disable-gpu-sandbox",
                "--disable-crash-reporter",
                `--crash-dumps-dir=${profile}`,
                "--enable-precise-memory-info",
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
        const send = (method, params = {}) => {
            const id = ++seq;
            return new Promise((res, rej) => {
                const timer = setTimeout(() => { pending.delete(id); rej(new Error(`${method} timed out`)); }, 120_000);
                pending.set(id, (msg) => {
                    clearTimeout(timer);
                    if (msg.error) rej(new Error(`${method}: ${msg.error.message}`));
                    else res(msg.result);
                });
                socket.send(JSON.stringify({ id, method, params }));
            });
        };
        const evaluate = async (expression) => {
            const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
            if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
            return r.result.value;
        };

        await send("Page.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: dpr, mobile: false });

        const results = [];
        for (const ds of selected) {
            const singleUrl = `${base}/viewer_visnotes.html?a=/_data/${ds.key}_a.json&cues=1&anonymize=1&spacing=1.0&pierce=1&color=${encodeURIComponent(colorMode)}`;
            results.push(await runCase(send, evaluate, wait, singleUrl, frames, "single", ds));
            if (includeDual && routes.has(`/_data/${ds.key}_b.json`)) {
                const dualUrl = `${base}/viewer_visnotes.html?a=/_data/${ds.key}_a.json&b=/_data/${ds.key}_b.json&cues=1&anonymize=1&spacing=1.0&pierce=1&color=${encodeURIComponent(colorMode)}`;
                results.push(await runCase(send, evaluate, wait, dualUrl, frames, "synced-dual", ds));
            }
        }

        const report = {
            tag,
            ref,
            browserName: browser.split(/[/\\]/).pop(),
            width,
            height,
            dpr,
            frames,
            timestamp: new Date().toISOString(),
            results,
        };
        await mkdir(dirname(outPath), { recursive: true });
        await writeFile(outPath, JSON.stringify(report, null, 2), "utf8");
        const mdPath = outPath.replace(/\.json$/i, ".md");
        await writeFile(mdPath, formatMarkdown(report), "utf8");
        console.log(formatMarkdown(report));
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
