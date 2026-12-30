// Smoke-test & before/after verification harness for viewer_visnotes.{html,js}.
// Serves local vendor/three + either current worktree files or a git ref (--ref <sha>),
// injects a non-invasive __audit hook at the existing URLSearchParams seam,
// captures full-window CDP screenshots, measures draw calls/memory/hitTestHover/pick,
// and verifies interactions (hover, pick, focus, hub-switch 0-jump, slice, spacing, exportPNG).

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

const AUDIT_SEAM = "    const params = new URLSearchParams(window.location.search);";

function findChrome() {
    const candidates = [
        process.env.CHROME_BIN,
        join(process.env["ProgramFiles(x86)"] || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe"),
    ].filter(Boolean);
    for (const candidate of candidates) {
        if (existsSync(candidate)) return candidate;
    }
    throw new Error("Chrome or Edge executable not found. Set CHROME_BIN.");
}

function getArg(argv, flag, fallback = null) {
    const idx = argv.indexOf(flag);
    return idx >= 0 && idx + 1 < argv.length ? argv[idx + 1] : fallback;
}

function injectAuditHook(jsSource) {
    if (jsSource.indexOf(AUDIT_SEAM) < 0) {
        throw new Error("Audit seam not found in viewer_visnotes.js");
    }
    return jsSource.replace(
        AUDIT_SEAM,
        `    globalThis.__audit = { views, state, applyLanguage, choose, focusZoomSelection, resetView, refresh, fit };\n${AUDIT_SEAM}`,
    );
}

function isBlankImageData(stats) {
    // Expect non-uniform pixels across canvas sample
    return !stats || stats.uniqueBuckets <= 2 || stats.nonWhiteRatio < 0.002;
}

async function main() {
    const argv = process.argv.slice(2);
    const ref = getArg(argv, "--ref", null);
    const layoutArg = getArg(
        argv,
        "--layout",
        "results/experiments/visnotes_fixed_height_final_01/layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
    );
    const outDir = resolve(getArg(argv, "--out-dir", "results/experiments/viewer_perf_and_demo_01/smoke"));
    const tag = getArg(argv, "--tag", ref ? "before" : "after");
    const width = Number.parseInt(getArg(argv, "--width", "1280"), 10);
    const height = Number.parseInt(getArg(argv, "--height", "800"), 10);
    const dpr = Number.parseFloat(getArg(argv, "--dpr", "1"));
    const checkInteractions = !argv.includes("--overview-only");
    const colorParam = getArg(argv, "--color", null);
    const mainRepoRoot = resolve(getArg(argv, "--main-repo", root));

    const layoutPath = isAbsolute(layoutArg)
        ? layoutArg
        : existsSync(resolve(root, layoutArg))
            ? resolve(root, layoutArg)
            : resolve(mainRepoRoot, layoutArg);
    const layoutBytes = await readFile(layoutPath);
    const layoutJson = JSON.parse(layoutBytes.toString("utf8"));
    const edgeCount = String(layoutJson.hyperedges.length);

    let htmlBytes;
    let jsText;
    if (ref) {
        htmlBytes = execFileSync("git", ["show", `${ref}:viewer_visnotes.html`], { cwd: mainRepoRoot });
        jsText = execFileSync("git", ["show", `${ref}:viewer_visnotes.js`], { cwd: mainRepoRoot, maxBuffer: 16 * 1024 * 1024 }).toString("utf8");
    } else {
        htmlBytes = await readFile(resolve(root, "viewer_visnotes.html"));
        jsText = await readFile(resolve(root, "viewer_visnotes.js"), "utf8");
    }
    const instrumentedJs = Buffer.from(injectAuditHook(jsText), "utf8");

    const server = createServer(async (req, res) => {
        try {
            const pathname = new URL(req.url, "http://127.0.0.1").pathname;
            if (pathname === "/_layout.json") {
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(layoutBytes);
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
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-smoke-"));
    let child;
    let socket;
    const consoleErrors = [];

    async function wait(test, label, timeoutMs = 60_000) {
        const deadline = Date.now() + timeoutMs;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw new Error(`Chrome exited with code ${child.exitCode}`);
            const val = await test();
            if (val) return val;
            await delay(100);
        }
        throw new Error(`Timed out waiting for: ${label}`);
    }

    try {
        child = spawn(
            chrome,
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
            if (msg.method === "Runtime.exceptionThrown") {
                consoleErrors.push(msg.params?.exceptionDetails?.text || "exception");
            }
            if (msg.method === "Runtime.consoleAPICalled" && msg.params?.type === "error") {
                consoleErrors.push((msg.params.args || []).map((a) => a.value ?? a.description ?? "").join(" "));
            }
            if (pending.has(msg.id)) {
                pending.get(msg.id)(msg);
                pending.delete(msg.id);
            }
        });
        const send = (method, params = {}) => {
            const id = ++seq;
            return new Promise((res, rej) => {
                const timer = setTimeout(() => {
                    pending.delete(id);
                    rej(new Error(`${method} timed out`));
                }, 45_000);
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
            if (r.exceptionDetails) {
                throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
            }
            return r.result.value;
        };

        await send("Page.enable");
        await send("Runtime.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: dpr, mobile: false });

        const captureAndCheck = async (filename) => {
            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(r))))");
            await delay(120);
            const shot = await send("Page.captureScreenshot", { format: "png" });
            const buf = Buffer.from(shot.data, "base64");
            await mkdir(outDir, { recursive: true });
            const absPath = join(outDir, filename);
            await writeFile(absPath, buf);
            // Decode PNG pixel variety in browser canvas via data URL
            const stats = await evaluate(`(async () => {
                const img = new Image();
                img.src = "data:image/png;base64,${shot.data}";
                await img.decode();
                const c = document.createElement("canvas");
                c.width = img.width; c.height = img.height;
                const ctx = c.getContext("2d");
                ctx.drawImage(img, 0, 0);
                // Sample only the WebGL canvas bounding box
                const r = document.querySelector("#pane-a canvas").getBoundingClientRect();
                const sx = Math.max(0, Math.round(r.x));
                const sy = Math.max(0, Math.round(r.y));
                const sw = Math.max(1, Math.min(c.width - sx, Math.round(r.width)));
                const sh = Math.max(1, Math.min(c.height - sy, Math.round(r.height)));
                const data = ctx.getImageData(sx, sy, sw, sh).data;
                const buckets = new Set();
                let nonWhite = 0;
                const total = Math.ceil((sw * sh) / 16);
                let sampled = 0;
                for (let i = 0; i < data.length; i += 64) {
                    const rr = data[i], gg = data[i + 1], bb = data[i + 2];
                    sampled++;
                    if (rr < 248 || gg < 248 || bb < 248) nonWhite++;
                    buckets.add(((rr >> 4) << 8) | ((gg >> 4) << 4) | (bb >> 4));
                }
                return { width: sw, height: sh, nonWhiteRatio: nonWhite / Math.max(1, sampled), uniqueBuckets: buckets.size };
            })()`);
            return { path: absPath, bytes: buf.length, stats, blank: isBlankImageData(stats) };
        };

        const extraColor = colorParam ? `&color=${encodeURIComponent(colorParam)}` : "";
        const url = `${base}/viewer_visnotes.html?a=/_layout.json&cues=1&anonymize=0&spacing=1.0&pierce=1&focuszoom=1${extraColor}`;
        const tNav = Date.now();
        await send("Page.navigate", { url });
        await wait(
            () => evaluate(`(() => {
                const st = document.querySelector("#status");
                if (st?.classList.contains("error")) throw new Error(st.textContent);
                return Boolean(globalThis.__viewerReady && globalThis.__audit?.views?.[0]?.data);
            })()`),
            "viewer ready",
        );
        const loadWallMs = Date.now() - tNav;

        const overviewShot = await captureAndCheck(`smoke_${tag}_overview.png`);
        const metrics = await evaluate(`(() => {
            const v = globalThis.__audit.views[0];
            v.render();
            const info = v.renderer.info;
            const roleCounts = {};
            v.scene.traverse((obj) => {
                if ((obj.isMesh || obj.isLine || obj.isPoints || obj.isSprite) && obj.visible) {
                    let cur = obj;
                    let vis = true;
                    while (cur) { if (!cur.visible) { vis = false; break; } cur = cur.parent; }
                    if (!vis) return;
                    const role = obj.userData?.role || obj.type || "other";
                    roleCounts[role] = (roleCounts[role] || 0) + 1;
                }
            });
            const glAttrs = v.renderer.getContext().getContextAttributes();
            const mem = performance.memory ? {
                usedJSHeapMB: +(performance.memory.usedJSHeapSize / 1048576).toFixed(2),
                totalJSHeapMB: +(performance.memory.totalJSHeapSize / 1048576).toFixed(2),
            } : null;
            return {
                htmlLang: document.documentElement.getAttribute("lang"),
                title: document.title,
                langValue: document.querySelector("#lang-mode")?.value || "",
                azimuthLabel: document.querySelector("#label-azimuth")?.textContent || "",
                counts: document.querySelector("#pane-a .counts")?.textContent || "",
                colorMode: globalThis.__audit.state().colorMode,
                legendTitle: document.querySelector("#pane-a .legend-degree-title")?.textContent || "",
                legendGradientMode: document.querySelector("#pane-a .gradient")?.getAttribute("data-color-mode") || "",
                edgeCount: v.data.edges.length,
                nodeCount: v.data.nodes.size,
                layerCount: v.data.levels.size,
                preserveDrawingBuffer: glAttrs?.preserveDrawingBuffer,
                drawCalls: info.render.calls,
                triangles: info.render.triangles,
                lines: info.render.lines,
                points: info.render.points,
                geometries: info.memory.geometries,
                textures: info.memory.textures,
                roleCounts,
                mem,
                hasEdgeMeshRefs: v.entries.some((e) => (e.baseObjects || []).some((o) => Boolean(o?.userData?.edge))),
                batchedLayerGroups: Array.isArray(v.layerGroups) ? v.layerGroups.length : 0,
            };
        })()`);

        const result = { tag, ref, layout: layoutArg, edgeCount: Number(edgeCount), loadWallMs, overview: overviewShot, metrics, interactions: null, consoleErrors };

        if (checkInteractions) {
            const inter = await evaluate(`(async () => {
                const a = globalThis.__audit;
                const v = a.views[0];
                const canvas = v.renderer.domElement;
                const rect = canvas.getBoundingClientRect();

                // 1. Hover + pick timing across 25 points in central band
                let hoverHitsEdge = 0;
                let hoverHitsNode = 0;
                const tHover0 = performance.now();
                for (let i = 0; i < 25; i++) {
                    const gx = (i % 5) / 4;
                    const gy = Math.floor(i / 5) / 4;
                    const ev = { clientX: rect.left + rect.width * (0.35 + 0.30 * gx), clientY: rect.top + rect.height * (0.35 + 0.30 * gy) };
                    const h = v.hitTestHover(ev);
                    if (h?.kind === "edge") hoverHitsEdge++;
                    else if (h?.kind === "node") hoverHitsNode++;
                }
                const hoverMs25 = +(performance.now() - tHover0).toFixed(2);

                const tPick0 = performance.now();
                let pickHits = 0;
                for (let i = 0; i < 25; i++) {
                    const gx = (i % 5) / 4;
                    const gy = Math.floor(i / 5) / 4;
                    const ev = { clientX: rect.left + rect.width * (0.35 + 0.30 * gx), clientY: rect.top + rect.height * (0.35 + 0.30 * gy) };
                    if (v.pick(ev, 10)) pickHits++;
                }
                const pickMs25 = +(performance.now() - tPick0).toFixed(2);

                // 1b. Deterministic polygon-interior edge hover test via analytic K-plane intersection
                // Check all visible polygon entries in Z-slice [38, 38] or zoomed top layer so no other vertex blocks within 11px.
                let edgeHoverVerified = false;
                let edgeHoverSample = null;
                const origZoom = v.camera.zoom;
                v.camera.zoom = 4.0;
                v.camera.updateProjectionMatrix();
                const polyCandidates = v.entries
                    .filter((e) => e.kind === "polygon" && e.rawRing && e.rawRing.length >= 3)
                    .map((e) => {
                        const bb = e.bbox;
                        return { e, area: (bb.maxX - bb.minX) * (bb.maxY - bb.minY) };
                    })
                    .sort((a, b) => b.area - a.area)
                    .slice(0, 60);
                for (const { e: polyEntry } of polyCandidates) {
                    const cx = polyEntry.rawRing.reduce((s, p) => s + p.x, 0) / polyEntry.rawRing.length;
                    const cy = polyEntry.rawRing.reduce((s, p) => s + p.y, 0) / polyEntry.rawRing.length;
                    const cz = v.heightToZ(polyEntry.edge.height);
                    const proj = polyEntry.rawRing[0].clone().set(cx, cy, cz).project(v.camera);
                    if (Math.abs(proj.x) > 0.95 || Math.abs(proj.y) > 0.95) continue;
                    const ev = {
                        clientX: rect.left + (proj.x + 1) * rect.width * 0.5,
                        clientY: rect.top + (1 - proj.y) * rect.height * 0.5,
                    };
                    if (v.pick(ev, 11)) continue;
                    const hit = v.hitTestHover(ev);
                    if (hit && hit.kind === "edge") {
                        edgeHoverVerified = true;
                        edgeHoverSample = { kind: hit.kind, id: hit.edge.id, testedId: polyEntry.edge.id };
                        break;
                    }
                }
                v.camera.zoom = origZoom;
                v.camera.updateProjectionMatrix();

                // 2. Verify hub switch 0-jump height invariance (Qu 1037 <-> Wu 2832 <-> Liu 2365) & Pfister (956)
                const findKey = (id) => {
                    for (const [k, n] of v.data.selectable) if (String(n.id) === String(id)) return k;
                    return null;
                };
                const snapEdgeZ = (nodeId) => {
                    const node = Array.from(v.data.nodes.values()).find((n) => String(n.id) === String(nodeId));
                    const map = {};
                    for (const e of node.edges) {
                        const z = v.heightToZ(e.height);
                        map[String(e.id)] = { h: e.height, z };
                    }
                    return map;
                };
                const keyQu = findKey(1037);
                const keyWu = findKey(2832);
                const keyLiu = findKey(2365);
                const keyPfister = findKey(956);
                if (!keyQu || !keyWu || !keyLiu || !keyPfister) {
                    throw new Error("Missing expected hub vertex IDs");
                }

                // Focus Qu
                a.choose(keyQu);
                a.focusZoomSelection();
                v.render();
                const quDrawCalls = v.renderer.info.render.calls;
                const quFocusGroupChildren = v.focusGroup.children.length;
                const zAtQu = snapEdgeZ(1037);
                const sharedQW = Array.from(v.data.nodes.get(1037).edges).map((e) => e.id).filter((id) => v.data.nodes.get(2832).edges.some((e2) => e2.id === id));
                const sharedQWL = sharedQW.filter((id) => v.data.nodes.get(2365).edges.some((e3) => e3.id === id));

                // Switch to Wu
                a.choose(keyWu);
                v.render();
                const zAtWu = snapEdgeZ(2832);
                let maxJumpQW = 0;
                for (const eid of sharedQW) {
                    maxJumpQW = Math.max(maxJumpQW, Math.abs(zAtQu[String(eid)].z - zAtWu[String(eid)].z));
                }

                // Switch to Liu
                a.choose(keyLiu);
                v.render();
                const zAtLiu = snapEdgeZ(2365);
                let maxJumpQWL = 0;
                for (const eid of sharedQWL) {
                    maxJumpQWL = Math.max(maxJumpQWL, Math.abs(zAtQu[String(eid)].z - zAtLiu[String(eid)].z));
                }

                // Switch to Pfister
                a.choose(keyPfister);
                a.focusZoomSelection();
                v.render();
                const pfDrawCalls = v.renderer.info.render.calls;
                const pfPiercings = v.pierceRingMeshes.length;
                const pfEdges = v.data.nodes.get(956).edges.length;

                // 3. Test spacing slider O(K) update
                const spEl = document.getElementById("spacing");
                const zBefore = v.heightToZ(20);
                spEl.value = "1.8";
                spEl.dispatchEvent(new Event("input", { bubbles: true }));
                v.render();
                const zAfter = v.heightToZ(20);
                const spacingChanged = Math.abs(zAfter - zBefore) > 1e-4;
                spEl.value = "1.0";
                spEl.dispatchEvent(new Event("input", { bubbles: true }));

                // 4. Test Z-slice [15, 19]
                const loEl = document.getElementById("layer-low");
                const hiEl = document.getElementById("layer-high");
                loEl.value = "15"; loEl.dispatchEvent(new Event("change", { bubbles: true }));
                hiEl.value = "19"; hiEl.dispatchEvent(new Event("change", { bubbles: true }));
                v.render();
                const sliceCounts = document.querySelector("#pane-a .counts")?.textContent || "";
                const sliceDrawCalls = v.renderer.info.render.calls;
                document.getElementById("all-layers").click();

                // 5. Test exportPNG() renders non-blank dataURL right before capture
                let pngExportOk = false;
                let pngBytes = 0;
                const origClick = HTMLAnchorElement.prototype.click;
                HTMLAnchorElement.prototype.click = function () {
                    pngExportOk = typeof this.href === "string" && this.href.startsWith("data:image/png;base64,");
                    pngBytes = this.href ? this.href.length : 0;
                };
                try {
                    const exp = v.exportPNG(1);
                    pngExportOk = pngExportOk && Boolean(exp) && pngBytes > 5000;
                } finally {
                    HTMLAnchorElement.prototype.click = origClick;
                }

                // Leave on Qu focused for visual screenshot
                a.choose(keyQu);
                a.focusZoomSelection();
                v.render();
                return {
                    hoverHitsEdge,
                    hoverHitsNode,
                    hoverMs25,
                    pickHits,
                    pickMs25,
                    edgeHoverVerified,
                    edgeHoverSample,
                    quDrawCalls,
                    quFocusGroupChildren,
                    sharedQWCount: sharedQW.length,
                    sharedQWLCount: sharedQWL.length,
                    maxJumpQW,
                    maxJumpQWL,
                    pfEdges,
                    pfDrawCalls,
                    pfPiercings,
                    spacingChanged,
                    sliceCounts,
                    sliceDrawCalls,
                    pngExportOk,
                    pngBytes,
                };
            })()`);
            result.interactions = inter;
            result.focusQu = await captureAndCheck(`smoke_${tag}_focus_qu.png`);

            // Also capture Pfister focused view after switching
            await evaluate(`(() => {
                const a = globalThis.__audit;
                const v = a.views[0];
                for (const [k, n] of v.data.selectable) if (String(n.id) === "956") { a.choose(k); break; }
                a.focusZoomSelection();
                v.render();
            })()`);
            result.focusPfister = await captureAndCheck(`smoke_${tag}_focus_pfister.png`);
        }

        await mkdir(outDir, { recursive: true });
        await writeFile(join(outDir, `smoke_${tag}_report.json`), JSON.stringify(result, null, 2), "utf8");
        console.log(JSON.stringify(result, null, 2));
        if (result.overview.blank) {
            throw new Error(`Overview screenshot is blank! stats=${JSON.stringify(result.overview.stats)}`);
        }
        if (result.focusQu?.blank) {
            throw new Error(`Focus Qu screenshot is blank! stats=${JSON.stringify(result.focusQu.stats)}`);
        }
        if (consoleErrors.length) {
            throw new Error(`Browser console errors: ${consoleErrors.join(" | ")}`);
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
