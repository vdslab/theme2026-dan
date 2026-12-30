// High-DPI cool_wcag WebGL captures for Track C Wave 2 (new Figs. 1-3).
// All saved paths in capture_manifest.json are relative (zero local usernames / absolute paths).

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
    throw new Error("Microsoft Edge or Google Chrome not found.");
}

function resolveRel(rel, trackARoot, mainRepoRoot) {
    for (const base of [root, trackARoot, mainRepoRoot].filter(Boolean)) {
        const cand = resolve(base, rel);
        if (existsSync(cand)) return cand;
    }
    throw new Error(`Missing layout file: ${rel}`);
}

const SHOT_DEFS = [
    // TPAMI '13-'20 (H_ref=0.750, representative median seed 4)
    {
        id: "tpami_qu_uniform_overview",
        out: "tpami_qu_uniform_overview.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/greedy_firstfit_seed0__H_ref__uniform.json",
        width: 1200, height: 900, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "tpami_free_seed4_overview",
        out: "tpami_free_seed4_overview.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "tpami_free_seed4_slice_l1_l5",
        out: "tpami_free_seed4_slice_l1_l5.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, zghost: 1, low: 1, high: 5, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "tpami_free_seed4_focus_yan",
        out: "tpami_free_seed4_focus_yan.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { style: "focus", vertex: 285, cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, focuszoom: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "tpami_free_seed4_focus_yang",
        out: "tpami_free_seed4_focus_yang.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/dblp_tpami_2020/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { style: "focus", vertex: 689, cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, focuszoom: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    // Vispubdata '10-'21 LCC (H_ref=0.750, exact median seed 0)
    {
        id: "vispub_fixedxy_uniform_vs_adaptive",
        out: "vispub_fixedxy_uniform_vs_adaptive.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        width: 1600, height: 800, dpr: 2,
        query: { compare_zspacing: 1, cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "vispub_fixedxy_seed0_slice_l15_l19",
        out: "vispub_fixedxy_seed0_slice_l15_l19.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, zghost: 1, low: 15, high: 19, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "vispub_fixedxy_seed0_focus_pfister",
        out: "vispub_fixedxy_seed0_focus_pfister.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { style: "focus", vertex: 956, cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, focuszoom: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "vispub_fixedxy_seed0_hub_switch_group",
        out: "vispub_fixedxy_seed0_focus_qu.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json",
        width: 1200, height: 900, dpr: 2,
        query: { style: "focus", vertex: 1037, cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, focuszoom: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
        switchSequence: [
            { vertex: "2832", out: "vispub_fixedxy_seed0_focus_wu.png", id: "vispub_fixedxy_seed0_focus_wu" },
            { vertex: "2365", out: "vispub_fixedxy_seed0_focus_liu.png", id: "vispub_fixedxy_seed0_focus_liu" },
        ],
    },
    // Marseilles '13 equal-height 3-panel (H_ref=0.750)
    {
        id: "marseilles_qu_overview",
        out: "marseilles_qu_overview.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/marseille_fixed/greedy_firstfit_seed0__H_ref__uniform.json",
        width: 960, height: 800, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "marseilles_anchored_seed2_overview",
        out: "marseilles_anchored_seed2_overview.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/marseille_fixed/proposed_anchored_025_seed2__H_ref__two_elev_wf_best.json",
        width: 960, height: 800, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
    {
        id: "marseilles_free_seed4_overview",
        out: "marseilles_free_seed4_overview.png",
        a: "results/experiments/visnotes_unified_fixed_height_01/recovered_layouts/marseille_fixed/proposed_free_seed4__H_ref__two_elev_wf_best.json",
        width: 960, height: 800, dpr: 2,
        query: { cues: 1, anonymize: 0, spacing: 1.0, pierce: 1, color: "cool_wcag", chromeless: 1, lang: "en" },
    },
];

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
        jsText.replace(AUDIT_SEAM, `    globalThis.__audit = { views, state, choose, focusZoomSelection };\n${AUDIT_SEAM}`),
        "utf8",
    );

    const routeBytes = new Map();
    const relToRoute = new Map();
    let seqId = 0;
    for (const def of SHOT_DEFS) {
        if (!relToRoute.has(def.a)) {
            const abs = resolveRel(def.a, trackARoot, mainRepoRoot);
            const route = `/_l/${++seqId}.json`;
            relToRoute.set(def.a, route);
            routeBytes.set(route, await readFile(abs));
        }
    }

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
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-w2cap-"));
    let child;
    let socket;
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

        const snap = async (shotId, outFile, sourceRel, queryObj, width, height, dpr) => {
            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(r))))");
            await delay(150);
            const shot = await send("Page.captureScreenshot", { format: "png" });
            const buf = Buffer.from(shot.data, "base64");
            const absOut = join(outDir, outFile);
            await writeFile(absOut, buf);
            if (brainDir) await writeFile(join(resolve(brainDir), outFile), buf);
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
                    pixelWidth: img.width,
                    pixelHeight: img.height,
                    nonWhiteRatio: +(nonWhite / Math.max(1, sampled)).toFixed(4),
                    uniqueBuckets: buckets.size,
                    blank: buckets.size <= 2 || nonWhite / Math.max(1, sampled) < 0.002,
                    drawCalls: v.renderer.info.render.calls,
                    colorMode: globalThis.__audit.state().colorMode,
                    counts: document.querySelector("#pane-a .counts")?.textContent || "",
                };
            })()`);
            manifestShots.push({
                id: shotId,
                file: outFile,
                source_layout: sourceRel,
                viewport: `${width}x${height}`,
                dpr,
                bytes: buf.length,
                query: queryObj,
                ...meta,
            });
            console.log(`Captured [${shotId}] ${meta.pixelWidth}x${meta.pixelHeight} blank=${meta.blank} dc=${meta.drawCalls} (${buf.length} B)`);
            if (meta.blank) throw new Error(`Blank capture detected: ${shotId}`);
        };

        let zeroJumpCheck = null;
        for (const def of SHOT_DEFS) {
            await send("Emulation.setDeviceMetricsOverride", { width: def.width, height: def.height, deviceScaleFactor: def.dpr, mobile: false });
            const qp = new URLSearchParams({ a: relToRoute.get(def.a) });
            for (const [k, v] of Object.entries(def.query)) qp.set(k, String(v));
            await send("Page.navigate", { url: `${base}/viewer_visnotes.html?${qp.toString()}` });
            await wait(
                () => evaluate(`(() => {
                    const st = document.querySelector("#status");
                    if (st?.classList.contains("error")) throw new Error(st.textContent);
                    return Boolean(globalThis.__viewerReady && globalThis.__audit?.views?.[0]?.data);
                })()`),
                def.id,
            );
            await snap(def.id, def.out, def.a, def.query, def.width, def.height, def.dpr);

            if (def.switchSequence) {
                const baseZ = await evaluate(`(() => {
                    const v = globalThis.__audit.views[0];
                    const nQ = v.data.nodes.get(1037), nW = v.data.nodes.get(2832), nL = v.data.nodes.get(2365);
                    const zQ = {};
                    for (const e of nQ.edges) zQ[String(e.id)] = v.heightToZ(e.height);
                    const sharedQW = nQ.edges.map((e) => e.id).filter((id) => nW.edges.some((e2) => e2.id === id));
                    const sharedQWL = sharedQW.filter((id) => nL.edges.some((e3) => e3.id === id));
                    return { zQ, sharedQW, sharedQWL };
                })()`);
                const jumps = {};
                for (const sw of def.switchSequence) {
                    const swJump = await evaluate(`(() => {
                        const a = globalThis.__audit, v = a.views[0];
                        for (const [k, n] of v.data.selectable) if (String(n.id) === ${JSON.stringify(sw.vertex)}) { a.choose(k); break; }
                        v.render();
                        const node = v.data.nodes.get(Number(${JSON.stringify(sw.vertex)}));
                        const sharedIds = ${JSON.stringify(sw.vertex === "2832" ? baseZ.sharedQW : baseZ.sharedQWL)};
                        const zQ = ${JSON.stringify(baseZ.zQ)};
                        let maxJump = 0;
                        for (const eid of sharedIds) {
                            const e = node.edges.find((x) => x.id === eid);
                            if (e) maxJump = Math.max(maxJump, Math.abs(v.heightToZ(e.height) - zQ[String(eid)]));
                        }
                        return maxJump;
                    })()`);
                    jumps[sw.id] = swJump;
                    await snap(sw.id, sw.out, def.a, { ...def.query, vertex: Number(sw.vertex) }, def.width, def.height, def.dpr);
                }
                zeroJumpCheck = { sharedQW: baseZ.sharedQW.length, sharedQWL: baseZ.sharedQWL.length, maxJumps: jumps };
            }
        }

        const manifest = {
            palette: "cool_wcag",
            color_stops: ["#0e2a5c", "#1e5aa8", "#3385c6"],
            min_edge_alpha: 0.72,
            preserve_drawing_buffer: false,
            console_errors: consoleErrors,
            zero_jump_check: zeroJumpCheck,
            shots: manifestShots,
        };
        await writeFile(join(outDir, "capture_manifest.json"), JSON.stringify(manifest, null, 2), "utf8");
        if (consoleErrors.length) throw new Error(`Console errors: ${consoleErrors.join(" | ")}`);
        console.log("ALL_CAPTURES_OK", JSON.stringify({ count: manifestShots.length, zeroJumpCheck }));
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
