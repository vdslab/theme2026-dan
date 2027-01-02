// Interactive-story preview captures (renders_story_preview/, leaving Wave 4 renders/ untouched).
// Uses cagemode=none, cuelabels=0, ctxpillars=0, bracket=simple, highlightedges=...,
// close-up coauthor pillar views for S. Yan & H. Pfister, locked-camera Qu/Wu/Liu with 3 crimson
// shared bridges highlighted, and Marseilles L0-L4 5-layer slice windows.

import { spawn } from "node:child_process";
import { once } from "node:events";
import { existsSync } from "node:fs";
import { mkdir, mkdtemp, readFile, realpath, rm, stat, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, extname, join, normalize, resolve } from "node:path";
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

// Okabe-Ito CVD-safe palette (min pairwise ΔE76 >= 15 across normal/protan/deutan/tritan
// even at frosted focusalpha=0.38, focussat=0.85 over white).
const YAN_GROUPS = [
    // 6-author Human Segmentation / Parsing ribbon (crimson)
    "276:b0182b", "273:b0182b", "254:b0182b", "266:b0182b", "274:b0182b",
    // Low-Rank / Subspace / Tensor petal (Okabe-Ito cobalt blue)
    "259:0068b4", "255:0068b4", "256:0068b4", "261:0068b4", "275:0068b4",
    // Face Aging / GAN petal (Okabe-Ito amber)
    "100:e69f00", "258:e69f00",
    // Tracking bridge NUS-PRO (plum, outside L0-L9)
    "270:7d4e91",
].join(",");

const PFISTER_GROUPS = [
    // 6-pillar Connectomics bundle (Okabe-Ito amber)
    "775:e69f00", "1018:e69f00", "902:e69f00",
    // Set / Ranking bundle: UpSet, Entourage, ConTour, Domino, LineUp (Okabe-Ito cobalt blue)
    "861:0068b4", "1034:0068b4", "954:0068b4", "903:0068b4", "990:0068b4",
    // Genomics / Multiscale Matrix branch (plum, L4-L6 below L10-L25 close-up)
    "552:7d4e91", "333:7d4e91",
    // ML Interpretability branch: Seq2Seq-Vis, LSTMVis (crimson)
    "382:b0182b", "500:b0182b",
].join(",");

const PFISTER_HIGHLIGHT = "775,1018,902,861,1034,954,903,990,552,333,382,500";
const YAN_HIGHLIGHT = "276,273,254,266,274,259,255,100";
const QWL_SHARED_IDS = "1005,1322,934";

const QWL_GROUPS = [
    "1005:b0182b", "1322:b0182b", "934:b0182b",
    "124:0068b4", "43:0068b4", "612:0068b4", "5:0068b4",
].join(",");

function fillSlateDefaults(layoutJson, nodeId, explicitStr, defaultHex = "6e85a8") {
    const map = new Map();
    for (const pair of explicitStr.split(",")) {
        const [id, hex] = pair.split(":");
        if (id && hex) map.set(id, hex);
    }
    for (const e of layoutJson.hyperedges) {
        if (e.nodes.includes(nodeId) && !map.has(String(e.id))) {
            map.set(String(e.id), defaultHex);
        }
    }
    return Array.from(map.entries()).map(([k, v]) => `${k}:${v}`).join(",");
}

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
    for (const c of candidates) if (existsSync(c)) return c;
    throw new Error("Microsoft Edge or Google Chrome not found.");
}

function resolveRel(rel, trackARoot, mainRepoRoot) {
    for (const base of [root, trackARoot, mainRepoRoot].filter(Boolean)) {
        const cand = resolve(base, rel);
        if (existsSync(cand)) return cand;
    }
    throw new Error(`Missing layout file: ${rel}`);
}

async function main() {
    const argv = process.argv.slice(2);
    const trackARoot = resolve(getArg(argv, "--track-a-root", join(root, "../track-a")));
    const mainRepoRoot = resolve(getArg(argv, "--main-repo", join(root, "../..")));
    const outDir = resolve(getArg(argv, "--out-dir", join(root, "results/experiments/viewer_perf_and_demo_01/renders")));
    const brainDir = getArg(argv, "--copy-to-dir", null);

    await mkdir(outDir, { recursive: true });
    if (brainDir) await mkdir(resolve(brainDir), { recursive: true });

    const htmlBytes = await readFile(resolve(root, "viewer_visnotes.html"));
    const jsText = await readFile(resolve(root, "viewer_visnotes.js"), "utf8");
    const instrumentedJs = Buffer.from(
        jsText.replace(AUDIT_SEAM, `    globalThis.__audit = { views, state, choose, focusZoomSelection, fit, resetView };\n${AUDIT_SEAM}`),
        "utf8",
    );

    const LAYOUTS = {
        tpami_qu: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/greedy_firstfit_seed0__H_ref__uniform.json",
        tpami_s4: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        vispub_s0: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        mars_qu: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/marseille_fixed/greedy_firstfit_seed0__H_ref__uniform.json",
        mars_anc: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/marseille_fixed/proposed_anchored_025_seed2__H_ref__two_elev_wf_best.json",
        mars_free: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/marseille_fixed/proposed_free_seed4__H_ref__two_elev_wf_best.json",
    };

    const routeBytes = new Map();
    const parsedLayouts = {};
    for (const [k, rel] of Object.entries(LAYOUTS)) {
        const buf = await readFile(resolveRel(rel, trackARoot, mainRepoRoot));
        routeBytes.set(`/_l/${k}.json`, buf);
        parsedLayouts[k] = JSON.parse(buf.toString("utf8"));
    }

    const yanFG = fillSlateDefaults(parsedLayouts.tpami_s4, 285, YAN_GROUPS);
    const pfisterFG = fillSlateDefaults(parsedLayouts.vispub_s0, 956, PFISTER_GROUPS);
    const qwlFGMap = new Map();
    for (const hubId of [1037, 2832, 2365]) {
        const s = fillSlateDefaults(parsedLayouts.vispub_s0, hubId, QWL_GROUPS, "6e85a8");
        for (const p of s.split(",")) {
            const [id, hex] = p.split(":");
            if (id && hex && !qwlFGMap.has(id)) qwlFGMap.set(id, hex);
        }
    }
    const qwlCombinedFG = Array.from(qwlFGMap.entries()).map(([k, v]) => `${k}:${v}`).join(",");

    const server = createServer(async (req, res) => {
        try {
            const p = new URL(req.url, "http://127.0.0.1").pathname;
            if (routeBytes.has(p)) return res.writeHead(200, { "Content-Type": MIME[".json"] }).end(routeBytes.get(p));
            if (p === "/viewer_visnotes.html") return res.writeHead(200, { "Content-Type": MIME[".html"] }).end(htmlBytes);
            if (p === "/viewer_visnotes.js") return res.writeHead(200, { "Content-Type": MIME[".js"] }).end(instrumentedJs);
            if (p.startsWith("/vendor/three/")) {
                const abs = resolve(root, normalize(p).replace(/^[/\\]+/, ""));
                if (!abs.startsWith(root)) return res.writeHead(403).end();
                const info = await stat(abs).catch(() => null);
                if (!info || !info.isFile()) return res.writeHead(404).end();
                return res.writeHead(200, { "Content-Type": MIME[extname(abs)] || "application/octet-stream" }).end(await readFile(abs));
            }
            res.writeHead(404).end();
        } catch (err) {
            res.writeHead(500).end(String(err));
        }
    });

    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const browser = findBrowser();
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-story-"));
    let child, socket;
    const consoleErrors = [];
    const manifestShots = [];

    async function wait(test, label, timeoutMs = 90_000) {
        const deadline = Date.now() + timeoutMs;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw new Error(`Browser exited ${child.exitCode}`);
            const v = await test();
            if (v) return v;
            await delay(100);
        }
        throw new Error(`Timed out waiting for ${label}`);
    }

    try {
        child = spawn(
            browser,
            [
                "--headless=new", "--no-sandbox", "--disable-gpu-sandbox", "--disable-crash-reporter",
                `--crash-dumps-dir=${profile}`, "--remote-debugging-port=0", "--remote-debugging-address=127.0.0.1",
                "--disable-background-networking", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
                `--user-data-dir=${profile}`, "about:blank",
            ],
            { windowsHide: true, stdio: ["ignore", "ignore", "pipe"] },
        );
        const port = (await wait(() => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null), "DevToolsActivePort")).split("\n")[0].trim();
        const tabs = await fetch(`http://127.0.0.1:${port}/json/list`).then((r) => r.json());
        socket = new WebSocket(tabs.find((t) => t.type === "page").webSocketDebuggerUrl);
        await once(socket, "open");

        let msgId = 0;
        const pend = new Map();
        socket.addEventListener("message", ({ data }) => {
            const m = JSON.parse(data);
            if (m.method === "Runtime.exceptionThrown") consoleErrors.push(m.params?.exceptionDetails?.text || "exception");
            if (m.method === "Runtime.consoleAPICalled" && m.params?.type === "error") {
                consoleErrors.push((m.params.args || []).map((a) => a.value ?? a.description ?? "").join(" "));
            }
            if (pend.has(m.id)) { pend.get(m.id)(m); pend.delete(m.id); }
        });
        const send = (method, params = {}) => new Promise((res, rej) => {
            const id = ++msgId;
            const tmr = setTimeout(() => { pend.delete(id); rej(new Error(`${method} timeout`)); }, 60_000);
            pend.set(id, (m) => { clearTimeout(tmr); if (m.error) rej(new Error(`${method}: ${m.error.message}`)); else res(m.result); });
            socket.send(JSON.stringify({ id, method, params }));
        });
        const evaluate = async (expression) => {
            const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
            if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
            return r.result.value;
        };

        await send("Page.enable");
        await send("Runtime.enable");

        const snap = async (shotId, outFile, sourceRel, queryObj, width, height, dpr, extraMetaFn = null) => {
            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(r))))");
            await delay(150);
            const shot = await send("Page.captureScreenshot", { format: "png" });
            const buf = Buffer.from(shot.data, "base64");
            await writeFile(join(outDir, outFile), buf);
            if (brainDir) await writeFile(join(resolve(brainDir), outFile), buf);
            const extra = extraMetaFn ? await evaluate(extraMetaFn) : null;
            const meta = await evaluate(`(async () => {
                const img = new Image();
                img.src = "data:image/png;base64,${shot.data}";
                await img.decode();
                const c = document.createElement("canvas");
                c.width = img.width; c.height = img.height;
                const ctx = c.getContext("2d");
                ctx.drawImage(img, 0, 0);
                const d = ctx.getImageData(0, 0, c.width, c.height).data;
                let nonWhite = 0, sampled = 0;
                const buckets = new Set();
                for (let i = 0; i < d.length; i += 256) {
                    const r = d[i], g = d[i+1], b = d[i+2];
                    sampled++;
                    if (r < 248 || g < 248 || b < 248) nonWhite++;
                    buckets.add(((r>>4)<<8)|((g>>4)<<4)|(b>>4));
                }
                const v = globalThis.__audit.views[0];
                return {
                    pixelWidth: img.width, pixelHeight: img.height,
                    nonWhiteRatio: +(nonWhite / Math.max(1, sampled)).toFixed(4),
                    uniqueBuckets: buckets.size,
                    blank: buckets.size <= 2 || nonWhite / Math.max(1, sampled) < 0.002,
                    drawCalls: v.renderer.info.render.calls,
                    effectiveZ: v.effectiveZSpacingMode(),
                    counts: document.querySelector("#pane-a .counts")?.textContent || "",
                };
            })()`);
            manifestShots.push({ id: shotId, file: outFile, source_layout: sourceRel, viewport: `${width}x${height}`, dpr, bytes: buf.length, query: queryObj, ...meta, anchors: extra });
            console.log(`Captured [${shotId}] ${meta.pixelWidth}x${meta.pixelHeight} effZ=${meta.effectiveZ} blank=${meta.blank} dc=${meta.drawCalls}`);
            if (meta.blank) throw new Error(`Blank capture: ${shotId}`);
        };

        const loadPage = async (route, queryObj, width, height, dpr) => {
            await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: dpr, mobile: false });
            const qp = new URLSearchParams({ a: route });
            for (const [k, v] of Object.entries(queryObj)) qp.set(k, String(v));
            await send("Page.navigate", { url: `${base}/viewer_visnotes.html?${qp.toString()}` });
            await wait(() => evaluate(`(() => {
                const st = document.querySelector("#status");
                if (st?.classList.contains("error")) throw new Error(st.textContent);
                return Boolean(globalThis.__viewerReady && globalThis.__audit?.views?.[0]?.data);
            })()`), `${route}`);
        };

        // Helper for tight close-up framing around a vertex's edges in [loH, hiH].
        const fitCloseUp = (nodeId, loH, hiH, azDeg, elDeg, marginFill = 0.80) => `(() => {
            const v = globalThis.__audit.views[0];
            const n = v.data.nodes.get(${nodeId});
            let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity, minZ = Infinity, maxZ = -Infinity;
            for (const e of n.edges) {
                if (e.height < ${loH} - 1e-6 || e.height > ${hiH} + 1e-6) continue;
                const z = v.heightToZ(e.height);
                minZ = Math.min(minZ, z); maxZ = Math.max(maxZ, z);
                for (const m of e.members) {
                    const [x, y] = v.xy(m, e.level);
                    minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                    minY = Math.min(minY, y); maxY = Math.max(maxY, y);
                }
            }
            const cx = (minX + maxX) / 2, cy = (minY + maxY) / 2, cz = (minZ + maxZ) / 2;
            const az = ${azDeg} * Math.PI / 180, el = ${elDeg} * Math.PI / 180;
            const ax = (maxX - minX) / 2 + 0.018;
            const ay = (maxY - minY) / 2 + 0.018;
            const azSpan = (maxZ - minZ) / 2 + 0.016;
            const projW = 2 * (ax * Math.abs(Math.sin(az)) + ay * Math.abs(Math.cos(az)));
            const projH = 2 * (ax * Math.abs(Math.sin(el) * Math.cos(az)) + ay * Math.abs(Math.sin(el) * Math.sin(az)) + azSpan * Math.cos(el));
            const camW = v.camera.right - v.camera.left;
            const camH = v.camera.top - v.camera.bottom;
            const zoom = Math.min(20, Math.max(1, Math.min(camW / projW, camH / projH) * ${marginFill}));
            const dist = Math.max(2, Math.hypot(1, 1, maxZ - minZ) * 2.2);
            v.controls.target.set(cx, cy, cz);
            v.camera.position.set(cx + dist * Math.cos(az) * Math.cos(el), cy + dist * Math.sin(az) * Math.cos(el), cz + dist * Math.sin(el));
            v.camera.zoom = zoom;
            v.camera.updateProjectionMatrix();
            v.controls.update();
            v.render();
            return { cx, cy, cz, zoom: +zoom.toFixed(4), loH: ${loH}, hiH: ${hiH} };
        })()`;

        // ---- 1. Fig. 1 (TPAMI '13-'20 seed 4) ----
        // Lock identical H_ref physical z_step_ratio=0.025 and frustum half=0.96 across (a) Qu & (b) Free-2.5D.
        const qBase = { cues: 1, cagemode: "none", cuelabels: 0, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", outlinescale: 1.15, dotscale: 1.15, chromeless: 1, lang: "en" };
        const tpamiCamExpr = (includeBand) => `(() => {
            const v = globalThis.__audit.views[0];
            v.data.zSpacing = { z_step_ratio: 0.025 };
            const sp = document.getElementById("spacing");
            if (sp) { sp.dispatchEvent(new Event("input", { bubbles: true })); sp.dispatchEvent(new Event("change", { bubbles: true })); }
            const az = 45 * Math.PI / 180, el = 35 * Math.PI / 180;
            const maxZ = v.heightToZ(v.data.maxHeight);
            const half = 0.96, dist = 2.6, cz = maxZ / 2;
            v.controls.target.set(0, 0, cz);
            v.camera.position.set(dist * Math.cos(az) * Math.cos(el), dist * Math.sin(az) * Math.cos(el), cz + dist * Math.sin(el));
            v.camera.left = -half * (1100 / 900); v.camera.right = half * (1100 / 900);
            v.camera.top = half; v.camera.bottom = -half; v.camera.zoom = 1.0;
            v.camera.updateProjectionMatrix(); v.controls.update(); v.render();
            const dpr = window.devicePixelRatio || 1;
            const h = v.stage.clientHeight * dpr;
            const projY = (x, y, z) => +((1 - v.camera.position.clone().set(x, y, z).project(v.camera).y) * h / 2).toFixed(2);
            const res = { z0_px: projY(0, 0, 0), zTop_px: projY(0, 0, maxZ), maxZ: +maxZ.toFixed(4), half, zoom: 1.0 };
            if (${includeBand ? "true" : "false"}) {
                const bandYs = [];
                for (const e of v.data.edges) {
                    if (e.height < 1 - 1e-6 || e.height > 5 + 1e-6) continue;
                    const z = v.heightToZ(e.height);
                    for (const m of e.members) {
                        const [x, y] = v.xy(m, e.level);
                        bandYs.push(projY(x, y, z));
                    }
                }
                const yBot = projY(0, 0, v.heightToZ(1));
                const yTop = projY(0, 0, v.heightToZ(5));
                res.slice_window_L1_L5 = {
                    y_top_px: yTop, y_bot_px: yBot,
                    y_top_n: +(yTop / h).toFixed(4), y_bot_n: +(yBot / h).toFixed(4),
                    y_band_min_px: Math.min(...bandYs), y_band_max_px: Math.max(...bandYs),
                };
            }
            return res;
        })()`;
        await loadPage("/_l/tpami_qu.json", { ...qBase, zspacing: "adaptive" }, 1100, 900, 2);
        await evaluate(tpamiCamExpr(false));
        await snap("tpami_qu_uniform_overview", "tpami_qu_uniform_overview.png", LAYOUTS.tpami_qu, { ...qBase, zspacing: "adaptive" }, 1100, 900, 2, tpamiCamExpr(false));
        const tpamiQuAnc = manifestShots.at(-1).anchors;

        await loadPage("/_l/tpami_s4.json", { ...qBase, zspacing: "adaptive" }, 1100, 900, 2);
        await evaluate(tpamiCamExpr(true));
        await snap("tpami_free_seed4_overview", "tpami_free_seed4_overview.png", LAYOUTS.tpami_s4, { ...qBase, zspacing: "adaptive" }, 1100, 900, 2, tpamiCamExpr(true));
        const tpamiS4Anc = manifestShots.at(-1).anchors;
        const tpamiZ0Diff = Math.abs(tpamiQuAnc.z0_px - tpamiS4Anc.z0_px);
        const tpamiZTopDiff = Math.abs(tpamiQuAnc.zTop_px - tpamiS4Anc.zTop_px);
        if (tpamiZ0Diff > 0.1 || tpamiZTopDiff > 0.1) {
            throw new Error(`TPAMI H_ref mismatch: z0Diff=${tpamiZ0Diff} zTopDiff=${tpamiZTopDiff}`);
        }

        const qTpamiSlice = { cues: 1, cagemode: "none", cuelabels: 0, anonymize: 0, spacing: 1.0, pierce: 1, zghost: 1, low: 1, high: 5, zoom: 1.22, color: "cool_wcag", outlinescale: 1.15, dotscale: 1.15, chromeless: 1, lang: "en" };
        await loadPage("/_l/tpami_s4.json", qTpamiSlice, 1100, 900, 2);
        await snap(
            "tpami_free_seed4_slice_l1_l5",
            "tpami_free_seed4_slice_l1_l5.png",
            LAYOUTS.tpami_s4,
            qTpamiSlice,
            1100, 900, 2,
            `(() => {
                const v = globalThis.__audit.views[0];
                const dpr = window.devicePixelRatio || 1;
                const w = v.stage.clientWidth * dpr, h = v.stage.clientHeight * dpr;
                const yan = v.data.nodes.get(285);
                const [yx, yy] = v.xy(yan);
                const proj = (z) => {
                    const p = v.camera.position.clone().set(yx, yy, z).project(v.camera);
                    return { x: +((p.x + 1) * w / 2).toFixed(1), y: +((1 - p.y) * h / 2).toFixed(1), xn: +((p.x + 1) / 2).toFixed(4), yn: +((1 - p.y) / 2).toFixed(4) };
                };
                return {
                    hub_yan_285: proj(v.heightToZ(3)),
                    hub_yan_285_L1: proj(v.heightToZ(1)),
                    hub_yan_285_L5: proj(v.heightToZ(5)),
                };
            })()`,
        );

        // S. Yan close-up (L0-L9, az=118 deg separates all 6 pillars cleanly like harp strings; Okabe-Ito CVD frosted glass)
        const qYanClose = {
            style: "focus", vertex: 285, cues: 1, cagemode: "none", cuelabels: 0,
            ctxpillars: 0, bracket: "simple",
            focuscolor: "category", focusgroups: yanFG, highlightedges: YAN_HIGHLIGHT,
            focusalpha: 0.38, focussat: 0.85,
            low: 0, high: 9, zghost: 1,
            anonymize: 0, spacing: 1.0, pierce: 0, focuszoom: 0, color: "cool_wcag", chromeless: 1, lang: "en",
        };
        await loadPage("/_l/tpami_s4.json", qYanClose, 1100, 900, 2);
        const yanCam = await evaluate(fitCloseUp(285, 0, 9, 118, 31, 0.78));
        await snap(
            "tpami_free_seed4_closeup_yan",
            "tpami_free_seed4_closeup_yan.png",
            LAYOUTS.tpami_s4,
            { ...qYanClose, focusgroups: "<mapped>" },
            1100, 900, 2,
            `(() => {
                const v = globalThis.__audit.views[0];
                const dpr = window.devicePixelRatio || 1;
                const w = v.stage.clientWidth * dpr, h = v.stage.clientHeight * dpr;
                const proj = (x, y, z) => {
                    const p = v.camera.position.clone().set(x, y, z).project(v.camera);
                    return { x: +((p.x + 1) * w / 2).toFixed(1), y: +((1 - p.y) * h / 2).toFixed(1), xn: +((p.x + 1) / 2).toFixed(4), yn: +((1 - p.y) / 2).toFixed(4) };
                };
                const edgePt = (eid, mode = "mid") => {
                    const e = v.data.edges.find((x) => String(x.id) === String(eid));
                    if (!e) return null;
                    const pts = e.members.map((m) => { const [x, y] = v.xy(m, e.level); return proj(x, y, v.heightToZ(e.height)); });
                    if (mode === "left") return { edgeId: e.id, layer: e.height, ...pts.reduce((a, b) => a.x < b.x ? a : b) };
                    if (mode === "right") return { edgeId: e.id, layer: e.height, ...pts.reduce((a, b) => a.x > b.x ? a : b) };
                    const xs = e.members.map((m) => v.xy(m, e.level)[0]);
                    const ys = e.members.map((m) => v.xy(m, e.level)[1]);
                    return { edgeId: e.id, layer: e.height, ...proj(xs.reduce((a,b)=>a+b,0)/xs.length, ys.reduce((a,b)=>a+b,0)/ys.length, v.heightToZ(e.height)) };
                };
                const yan = v.data.nodes.get(285);
                const [yx, yy] = v.xy(yan);
                return {
                    camera: ${JSON.stringify(yanCam)},
                    slice_range: [0, 9],
                    hub_yan_pillar_mid: proj(yx, yy, v.heightToZ(2.5)),
                    ribbon_6author_L0: edgePt(276),
                    ribbon_6author_L1: edgePt(273),
                    ribbon_6author_L2: edgePt(254),
                    ribbon_6author_L3: edgePt(266),
                    ribbon_6author_L9: edgePt(274),
                    ribbon_6author_L1_left: edgePt(273, "left"),
                    petal_lowrank_L4: edgePt(259),
                    petal_lowrank_L5: edgePt(255),
                    petal_lowrank_L4_right: edgePt(259, "right"),
                    petal_face_L7: edgePt(100),
                    petal_face_L7_right: edgePt(100, "right"),
                };
            })()`,
        );

        // ---- 2. Fig. 2 (Vispubdata LCC seed 0) ----
        const qVisSlice = { cues: 1, cagemode: "none", cuelabels: 0, anonymize: 0, spacing: 1.0, pierce: 1, zghost: 1, low: 15, high: 19, zoom: 1.65, color: "cool_wcag", outlinescale: 1.15, dotscale: 1.15, chromeless: 1, lang: "en" };
        await loadPage("/_l/vispub_s0.json", qVisSlice, 1100, 900, 2);
        await snap(
            "vispub_fixedxy_seed0_slice_l15_l19",
            "vispub_fixedxy_seed0_slice_l15_l19.png",
            LAYOUTS.vispub_s0,
            qVisSlice,
            1100, 900, 2,
            `(() => {
                const v = globalThis.__audit.views[0];
                const dpr = window.devicePixelRatio || 1;
                const w = v.stage.clientWidth * dpr, h = v.stage.clientHeight * dpr;
                const pf = v.data.nodes.get(956);
                const [px, py] = v.xy(pf);
                const proj = (z) => {
                    const p = v.camera.position.clone().set(px, py, z).project(v.camera);
                    return { x: +((p.x + 1) * w / 2).toFixed(1), y: +((1 - p.y) * h / 2).toFixed(1), xn: +((p.x + 1) / 2).toFixed(4), yn: +((1 - p.y) / 2).toFixed(4) };
                };
                return {
                    hub_pfister_956: proj(v.heightToZ(17)),
                    hub_pfister_956_L15: proj(v.heightToZ(15)),
                    hub_pfister_956_L19: proj(v.heightToZ(19)),
                };
            })()`,
        );

        // H. Pfister close-up (L10-L25 + ghosted outer, ctxpillars=0, bracket=simple, highlighted story bundles)
        // Also capture L4-L16 alt? Let's focus L4-L25 with tight framing on key edges (HiPiler L4 + Connectomics L10/11/15 + UpSet L13 + LSTMVis L15 + Domino L20 + LineUp L25).
        const qPfisterClose = {
            style: "focus", vertex: 956, cues: 1, cagemode: "none", cuelabels: 0,
            ctxpillars: 0, bracket: "simple",
            focuscolor: "category", focusgroups: pfisterFG, highlightedges: PFISTER_HIGHLIGHT,
            focusalpha: 0.38, focussat: 0.85,
            low: 10, high: 25, zghost: 1,
            anonymize: 0, spacing: 1.0, pierce: 0, focuszoom: 0, color: "cool_wcag", chromeless: 1, lang: "en",
        };
        await loadPage("/_l/vispub_s0.json", qPfisterClose, 1100, 960, 2);
        const pfCam = await evaluate(fitCloseUp(956, 10, 25, 48, 30, 0.80));
        await snap(
            "vispub_fixedxy_seed0_closeup_pfister",
            "vispub_fixedxy_seed0_closeup_pfister.png",
            LAYOUTS.vispub_s0,
            { ...qPfisterClose, focusgroups: "<mapped>" },
            1100, 960, 2,
            `(() => {
                const v = globalThis.__audit.views[0];
                const dpr = window.devicePixelRatio || 1;
                const w = v.stage.clientWidth * dpr, h = v.stage.clientHeight * dpr;
                const proj = (x, y, z) => {
                    const p = v.camera.position.clone().set(x, y, z).project(v.camera);
                    return { x: +((p.x + 1) * w / 2).toFixed(1), y: +((1 - p.y) * h / 2).toFixed(1), xn: +((p.x + 1) / 2).toFixed(4), yn: +((1 - p.y) / 2).toFixed(4) };
                };
                const edgePt = (eid, mode = "mid") => {
                    const e = v.data.edges.find((x) => String(x.id) === String(eid));
                    if (!e) return null;
                    const pts = e.members.map((m) => { const [x, y] = v.xy(m, e.level); return proj(x, y, v.heightToZ(e.height)); });
                    if (mode === "left") return { edgeId: e.id, layer: e.height, ...pts.reduce((a, b) => a.x < b.x ? a : b) };
                    if (mode === "right") return { edgeId: e.id, layer: e.height, ...pts.reduce((a, b) => a.x > b.x ? a : b) };
                    const xs = e.members.map((m) => v.xy(m, e.level)[0]);
                    const ys = e.members.map((m) => v.xy(m, e.level)[1]);
                    return { edgeId: e.id, layer: e.height, ...proj(xs.reduce((a,b)=>a+b,0)/xs.length, ys.reduce((a,b)=>a+b,0)/ys.length, v.heightToZ(e.height)) };
                };
                return {
                    camera: ${JSON.stringify(pfCam)},
                    slice_range: [10, 25],
                    excluded_lower_branch: "HiPiler (L4), Scalable Insets (L6)",
                    connectomics_L10: edgePt(775),
                    connectomics_L11: edgePt(1018),
                    connectomics_L11_right: edgePt(1018, "right"),
                    connectomics_L15: edgePt(902),
                    upset_L13: edgePt(861),
                    upset_L13_left: edgePt(861, "left"),
                    domino_L20: edgePt(903),
                    domino_L20_left: edgePt(903, "left"),
                    entourage_L22: edgePt(1034),
                    contour_L23: edgePt(954),
                    lineup_L25: edgePt(990),
                    lineup_L25_left: edgePt(990, "left"),
                    seq2seq_L12: edgePt(382),
                    lstmvis_L15: edgePt(500),
                    lstmvis_L15_left: edgePt(500, "left"),
                };
            })()`,
        );

        // ---- 2c. Qu / Wu / Liu EXACT 0.000-px LOCKED UNION (ctxpillars=0, bracket=none, ONLY 3 shared bridges highlighted!) ----
        const qQWL = {
            style: "focus", vertex: 1037, cues: 1, cagemode: "none", cuelabels: 0,
            ctxpillars: 0, bracket: "none",
            focuscolor: "category", focusgroups: qwlCombinedFG, highlightedges: QWL_SHARED_IDS,
            anonymize: 0, spacing: 1.0, pierce: 0, focuszoom: 0, color: "cool_wcag", chromeless: 1, lang: "en",
        };
        await loadPage("/_l/vispub_s0.json", qQWL, 900, 960, 2);

        // Frame tightly around the union of the 3 shared bridge papers (L11..L26) plus vertical room for context.
        const lockInfo = await evaluate(`(() => {
            const v = globalThis.__audit.views[0];
            const hubs = [1037, 2832, 2365];
            const sharedIds = [1005, 1322, 934];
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
            // Keep vertical bounds spanning L6..L31 lightly around the L11..L26 shared bridge core.
            minZ = Math.min(minZ, v.heightToZ(8));
            maxZ = Math.max(maxZ, v.heightToZ(29));
            const cx = (minX + maxX) / 2, cy = (minY + maxY) / 2, cz = (minZ + maxZ) / 2;
            const az = 45 * Math.PI / 180, el = 32 * Math.PI / 180;
            const ax = (maxX - minX) / 2 + 0.045;
            const ay = (maxY - minY) / 2 + 0.045;
            const azSpan = (maxZ - minZ) / 2 + 0.03;
            const projW = 2 * (ax * Math.abs(Math.sin(az)) + ay * Math.abs(Math.cos(az)));
            const projH = 2 * (ax * Math.abs(Math.sin(el) * Math.cos(az)) + ay * Math.abs(Math.sin(el) * Math.sin(az)) + azSpan * Math.cos(el));
            const camW = v.camera.right - v.camera.left;
            const camH = v.camera.top - v.camera.bottom;
            const zoom = Math.min(18, Math.max(1, Math.min(camW / projW, camH / projH) * 0.86));
            const dist = Math.max(2, Math.hypot(1, 1, maxZ - minZ) * 2.2);
            v.controls.target.set(cx, cy, cz);
            v.camera.position.set(cx + dist * Math.cos(az) * Math.cos(el), cy + dist * Math.sin(az) * Math.cos(el), cz + dist * Math.sin(el));
            v.camera.zoom = zoom;
            v.camera.updateProjectionMatrix();
            v.controls.update();
            v.render();
            return { cx, cy, cz, zoom, dist, camPos: [v.camera.position.x, v.camera.position.y, v.camera.position.z] };
        })()`);

        const sharedLayerAnchorExpr = (nodeId) => `(() => {
            const v = globalThis.__audit.views[0];
            const dpr = window.devicePixelRatio || 1;
            const w = v.stage.clientWidth * dpr, h = v.stage.clientHeight * dpr;
            const projectEdge = (eid) => {
                const e = v.data.edges.find((x) => x.id === eid);
                const [mx, my] = v.xy(v.data.nodes.get(1037));
                const p = v.camera.position.clone().set(mx, my, v.heightToZ(e.height)).project(v.camera);
                return { layer: e.height, y: +((1 - p.y) * h / 2).toFixed(3), yn: +((1 - p.y) / 2).toFixed(5) };
            };
            return {
                hubId: ${nodeId},
                zoom: v.camera.zoom,
                target: [v.controls.target.x, v.controls.target.y, v.controls.target.z],
                camPos: [v.camera.position.x, v.camera.position.y, v.camera.position.z],
                sharedQWL_Y: {
                    L11_TopicComp: projectEdge(1005),
                    L25_OpinionSeer: projectEdge(1322),
                    L26_LoyalTracker: projectEdge(934),
                },
            };
        })()`;

        const qwlAnchorResults = {};
        for (const [hubId, sId, outName] of [
            [1037, "vispub_fixedxy_seed0_focus_qu", "vispub_fixedxy_seed0_focus_qu.png"],
            [2832, "vispub_fixedxy_seed0_focus_wu", "vispub_fixedxy_seed0_focus_wu.png"],
            [2365, "vispub_fixedxy_seed0_focus_liu", "vispub_fixedxy_seed0_focus_liu.png"],
        ]) {
            await evaluate(`(() => {
                const a = globalThis.__audit, v = a.views[0];
                for (const [k, n] of v.data.selectable) if (String(n.id) === ${JSON.stringify(String(hubId))}) { a.choose(k); break; }
                v.controls.target.set(${lockInfo.cx}, ${lockInfo.cy}, ${lockInfo.cz});
                v.camera.position.set(${lockInfo.camPos[0]}, ${lockInfo.camPos[1]}, ${lockInfo.camPos[2]});
                v.camera.zoom = ${lockInfo.zoom};
                v.camera.updateProjectionMatrix();
                v.controls.update();
                v.render();
            })()`);
            await snap(sId, outName, LAYOUTS.vispub_s0, { ...qQWL, vertex: hubId, focusgroups: "<mapped>" }, 900, 960, 2, sharedLayerAnchorExpr(hubId));
            qwlAnchorResults[hubId] = manifestShots.at(-1).anchors;
        }
        let maxYDiffPx = 0;
        for (const key of ["L11_TopicComp", "L25_OpinionSeer", "L26_LoyalTracker"]) {
            const yQ = qwlAnchorResults[1037].sharedQWL_Y[key].y;
            const yW = qwlAnchorResults[2832].sharedQWL_Y[key].y;
            const yL = qwlAnchorResults[2365].sharedQWL_Y[key].y;
            maxYDiffPx = Math.max(maxYDiffPx, Math.abs(yQ - yW), Math.abs(yQ - yL));
        }
        if (maxYDiffPx > 0.01) throw new Error(`Qu/Wu/Liu shared layer Y mismatch: ${maxYDiffPx} px`);

        // ---- 3. Fig. 3 (Marseilles '13, az=315 el=22, boosted, H_ref lock + L0-L4 5-layer slice windows!) ----
        const qMars = { cues: 1, cagemode: "none", cuelabels: 0, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", outlinescale: 1.5, dotscale: 1.5, fillboost: 1.45, chromeless: 1, lang: "en" };
        const marsCamExpr = `(() => {
            const v = globalThis.__audit.views[0];
            v.data.zSpacing = { z_step_ratio: 0.036 };
            const sp = document.getElementById("spacing");
            if (sp) {
                sp.dispatchEvent(new Event("input", { bubbles: true }));
                sp.dispatchEvent(new Event("change", { bubbles: true }));
            }
            const az = 315 * Math.PI / 180, el = 22 * Math.PI / 180;
            const maxZ = v.heightToZ(v.data.maxHeight);
            const cx = 0, cy = 0, cz = maxZ / 2;
            const dist = 2.4;
            const half = 0.94;
            v.controls.target.set(cx, cy, cz);
            v.camera.position.set(cx + dist * Math.cos(az) * Math.cos(el), cy + dist * Math.sin(az) * Math.cos(el), cz + dist * Math.sin(el));
            v.camera.left = -half; v.camera.right = half; v.camera.top = half; v.camera.bottom = -half; v.camera.zoom = 1.0;
            v.camera.updateProjectionMatrix(); v.controls.update(); v.render();
            const dpr = window.devicePixelRatio || 1;
            const h = v.stage.clientHeight * dpr;
            const proj = (z) => +((1 - v.camera.position.clone().set(0, 0, z).project(v.camera).y) * h / 2).toFixed(2);
            const zL4 = v.heightToZ(Math.min(4, v.data.maxHeight));
            const yL0 = proj(0);
            const yL4 = proj(zL4);
            return {
                z0_px: yL0,
                zTop_px: proj(maxZ),
                maxZ: +maxZ.toFixed(4),
                half, zoom: 1.0, az_deg: 315, el_deg: 22,
                slice_window_L0_L4: {
                    y_l0_px: yL0,
                    y_l4_px: yL4,
                    y_l0_n: +(yL0 / h).toFixed(4),
                    y_l4_n: +(yL4 / h).toFixed(4),
                    z_l0: 0,
                    z_l4: +zL4.toFixed(4),
                },
            };
        })()`;
        const marsAnchors = {};
        for (const [key, sId, outName] of [
            ["mars_qu", "marseilles_qu_overview", "marseilles_qu_overview.png"],
            ["mars_anc", "marseilles_anchored_seed2_overview", "marseilles_anchored_seed2_overview.png"],
            ["mars_free", "marseilles_free_seed4_overview", "marseilles_free_seed4_overview.png"],
        ]) {
            await loadPage(`/_l/${key}.json`, { ...qMars, zspacing: "adaptive" }, 860, 860, 2);
            await evaluate(marsCamExpr);
            await snap(sId, outName, LAYOUTS[key], { ...qMars, zspacing: "adaptive" }, 860, 860, 2, marsCamExpr);
            marsAnchors[key] = manifestShots.at(-1).anchors;
        }
        const marsZ0Diff = Math.max(
            Math.abs(marsAnchors.mars_qu.z0_px - marsAnchors.mars_anc.z0_px),
            Math.abs(marsAnchors.mars_qu.z0_px - marsAnchors.mars_free.z0_px),
        );
        const marsZTopDiff = Math.max(
            Math.abs(marsAnchors.mars_qu.zTop_px - marsAnchors.mars_anc.zTop_px),
            Math.abs(marsAnchors.mars_qu.zTop_px - marsAnchors.mars_free.zTop_px),
        );
        if (marsZ0Diff > 0.1 || marsZTopDiff > 0.1) {
            throw new Error(`Marseilles H_ref mismatch: z0Diff=${marsZ0Diff} zTopDiff=${marsZTopDiff}`);
        }

        const manifest = {
            version: "final_cvd_safe_story",
            palette_overview: "cool_wcag",
            palette_focus: "okabe_ito_cvd_safe_frosted_glass",
            focus_palette_hex: { crimson: "#b0182b", cobalt_blue: "#0068b4", amber: "#e69f00", plum_lower: "#7d4e91", slate_bg: "#6e85a8" },
            focus_alpha: 0.38,
            focus_sat: 0.85,
            color_stops: ["#0e2a5c", "#1e5aa8", "#3385c6"],
            min_edge_alpha: 0.72,
            preserve_drawing_buffer: false,
            console_errors: consoleErrors,
            tpami_href_lock: {
                z_step_ratio: 0.025,
                frustum_half: 0.96,
                max_z0_diff_px: +tpamiZ0Diff.toFixed(4),
                max_ztop_diff_px: +tpamiZTopDiff.toFixed(4),
                qu: { z0_px: tpamiQuAnc.z0_px, zTop_px: tpamiQuAnc.zTop_px, maxZ: tpamiQuAnc.maxZ },
                free_seed4: { z0_px: tpamiS4Anc.z0_px, zTop_px: tpamiS4Anc.zTop_px, maxZ: tpamiS4Anc.maxZ },
            },
            zero_jump_check: {
                camera_locked: true,
                focuszoom: 0,
                union_zoom: +lockInfo.zoom.toFixed(4),
                highlighted_edges: [1005, 1322, 934],
                sharedQWL: 3,
                max_y_diff_px: +maxYDiffPx.toFixed(4),
                shared_qwl_y_px: qwlAnchorResults[1037].sharedQWL_Y,
            },
            marseilles_href_lock: {
                z_step_ratio: 0.036,
                frustum_half: 0.94,
                az_deg: 315,
                el_deg: 22,
                outlinescale: 1.5,
                dotscale: 1.5,
                fillboost: 1.45,
                max_z0_diff_px: +marsZ0Diff.toFixed(4),
                max_ztop_diff_px: +marsZTopDiff.toFixed(4),
                panels: marsAnchors,
            },
            shots: manifestShots,
        };
        await writeFile(join(outDir, "capture_manifest.json"), JSON.stringify(manifest, null, 2), "utf8");
        if (consoleErrors.length) throw new Error(`Console errors: ${consoleErrors.join(" | ")}`);
        console.log("STORY_PREVIEW_OK", JSON.stringify({ count: manifestShots.length, maxYDiffPx }));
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
