// Headless Edge + CDP subpath verification harness for the built GitHub Pages site.
// Strictly serves site/ under /theme2026-dan/ (404 outside that prefix) to catch any
// accidental root-absolute URLs, external CDN requests, or broken dataset switches.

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
    ".txt": "text/plain; charset=utf-8",
};

function findBrowser() {
    const candidates = [
        process.env.CHROME_BIN,
        join(process.env["ProgramFiles(x86)"] || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.GoogleChrome || "", "chrome.exe"),
    ].filter(Boolean);
    for (const candidate of candidates) {
        if (existsSync(candidate)) return candidate;
    }
    throw new Error("Microsoft Edge executable not found. Set CHROME_BIN.");
}

function getArg(argv, flag, fallback = null) {
    const idx = argv.indexOf(flag);
    return idx >= 0 && idx + 1 < argv.length ? argv[idx + 1] : fallback;
}

function hasNonBlankPixels(pngBase64) {
    // Quick entropy/size sanity check on CDP PNG plus canvas pixel sampling in-page.
    return typeof pngBase64 === "string" && pngBase64.length > 8_000;
}

async function main() {
    const argv = process.argv.slice(2);
    const siteDir = resolve(root, getArg(argv, "--site-dir", "site"));
    const outDir = resolve(root, getArg(argv, "--out-dir", "results/experiments/github_pages_site_01"));
    const subpath = "/" + getArg(argv, "--subpath", "theme2026-dan").replace(/^\/+|\/+$/g, "") + "/";
    const width = Number.parseInt(getArg(argv, "--width", "1280"), 10);
    const height = Number.parseInt(getArg(argv, "--height", "800"), 10);

    await mkdir(outDir, { recursive: true });
    const catalog = JSON.parse(await readFile(join(siteDir, "data", "catalog.json"), "utf8"));
    const datasets = catalog.datasets || [];
    if (!datasets.length) throw new Error("site/data/catalog.json contains zero datasets.");

    const serverRequests = [];
    const server = createServer(async (req, res) => {
        try {
            const urlObj = new URL(req.url, "http://127.0.0.1");
            const pathname = decodeURIComponent(urlObj.pathname);
            if (!pathname.startsWith(subpath)) {
                serverRequests.push({ path: pathname, status: 404, reason: "outside_subpath" });
                res.writeHead(404).end("Outside subpath");
                return;
            }
            let rel = pathname.slice(subpath.length);
            if (!rel) rel = "index.html";
            const safeRel = normalize(rel).replace(/^[/\\]+/, "");
            const abs = resolve(siteDir, safeRel);
            if (!abs.startsWith(siteDir)) {
                serverRequests.push({ path: pathname, status: 403, reason: "traversal" });
                res.writeHead(403).end();
                return;
            }
            const info = await stat(abs).catch(() => null);
            if (!info || !info.isFile()) {
                serverRequests.push({ path: pathname, status: 404, reason: "missing" });
                res.writeHead(404).end("Not found");
                return;
            }
            const ext = extname(abs).toLowerCase();
            const body = await readFile(abs);
            serverRequests.push({ path: pathname, status: 200 });
            res.writeHead(200, { "Content-Type": MIME[ext] || "application/octet-stream" }).end(body);
        } catch (err) {
            serverRequests.push({ path: req.url, status: 500, reason: String(err) });
            res.writeHead(500).end(String(err));
        }
    });

    await once(server.listen(0, "127.0.0.1"), "listening");
    const origin = `http://127.0.0.1:${server.address().port}`;
    const baseUrl = origin + subpath;

    const browser = findBrowser();
    const profile = await mkdtemp(join(await realpath(tmpdir()), "pages-verify-"));
    let child;
    let socket;
    const consoleErrors = [];
    const pageExceptions = [];
    const failedResponses = [];
    const networkFailures = [];
    const externalRequests = [];

    async function wait(test, label, timeoutMs = 60_000) {
        const deadline = Date.now() + timeoutMs;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw new Error(`Browser exited with code ${child.exitCode}`);
            const val = await test();
            if (val) return val;
            await delay(120);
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
                pageExceptions.push(msg.params?.exceptionDetails?.exception?.description || msg.params?.exceptionDetails?.text || "exception");
            }
            if (msg.method === "Runtime.consoleAPICalled" && msg.params?.type === "error") {
                consoleErrors.push((msg.params.args || []).map((a) => a.value ?? a.description ?? "").join(" "));
            }
            if (msg.method === "Network.requestWillBeSent") {
                const reqUrl = msg.params?.request?.url || "";
                if (/^https?:\/\//.test(reqUrl) && !reqUrl.startsWith(origin)) {
                    externalRequests.push(reqUrl);
                }
            }
            if (msg.method === "Network.responseReceived") {
                const status = msg.params?.response?.status ?? 0;
                const respUrl = msg.params?.response?.url || "";
                if (status >= 400) {
                    failedResponses.push({ url: respUrl, status });
                }
            }
            if (msg.method === "Network.loadingFailed") {
                if (!msg.params?.canceled) {
                    networkFailures.push({ errorText: msg.params?.errorText, type: msg.params?.type });
                }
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
            return r.result?.value;
        };

        const waitFrames = async () => {
            await evaluate(`new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(() => setTimeout(resolve, 180)))))`);
        };

        const sampleCanvasStats = async (slotId) => {
            await waitFrames();
            const rect = await evaluate(`(() => {
                const canvas = document.querySelector("#${slotId} .stage canvas");
                if (!canvas || canvas.width === 0 || canvas.height === 0) return null;
                const r = canvas.getBoundingClientRect();
                return { x: r.left, y: r.top, w: r.width, h: r.height, cw: canvas.width, ch: canvas.height };
            })()`);
            if (!rect || rect.w <= 0 || rect.h <= 0) return { ok: false, reason: "missing_or_zero" };
            const shot = await send("Page.captureScreenshot", {
                format: "png",
                clip: { x: rect.x, y: rect.y, width: rect.w, height: rect.h, scale: 1 },
            });
            const stats = await evaluate(`(async () => {
                const bin = atob(${JSON.stringify(shot.data)});
                const bytes = new Uint8Array(bin.length);
                for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
                const blob = new Blob([bytes], { type: "image/png" });
                const bmp = await createImageBitmap(blob);
                const probe = document.createElement("canvas");
                probe.width = 160;
                probe.height = 100;
                const ctx = probe.getContext("2d");
                ctx.drawImage(bmp, 0, 0, 160, 100);
                bmp.close();
                const data = ctx.getImageData(0, 0, 160, 100).data;
                let nonWhite = 0;
                const buckets = new Set();
                for (let i = 0; i < data.length; i += 4) {
                    const r = data[i], g = data[i + 1], b = data[i + 2];
                    if (r < 245 || g < 245 || b < 245) nonWhite++;
                    buckets.add((r >> 4) + "," + (g >> 4) + "," + (b >> 4));
                }
                const total = 160 * 100;
                return {
                    ok: nonWhite / total > 0.002 && buckets.size > 2,
                    nonWhiteRatio: Number((nonWhite / total).toFixed(4)),
                    uniqueBuckets: buckets.size,
                };
            })()`);
            return { ...stats, width: rect.cw, height: rect.ch };
        };

        const capturePng = async (filename) => {
            await waitFrames();
            const shot = await send("Page.captureScreenshot", { format: "png" });
            const outPath = join(outDir, filename);
            await writeFile(outPath, Buffer.from(shot.data, "base64"));
            return { filename, bytes: Buffer.byteLength(shot.data, "base64"), nonBlankPng: hasNonBlankPixels(shot.data) };
        };

        await send("Page.enable");
        await send("Runtime.enable");
        await send("Network.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });

        // 1. Default view under subpath.
        await send("Page.navigate", { url: baseUrl });
        await wait(
            () => evaluate(`Boolean(globalThis.__viewerReady && globalThis.__PAGES_CATALOG_READY__)`),
            "default viewer & catalog ready",
            90_000,
        );
        const defaultState = await evaluate(`globalThis.__PAGES_CATALOG_API__.getState()`);
        const defaultCanvas = await sampleCanvasStats("pane-a");
        const defaultShot = await capturePng("pages_default_view.png");

        // 2. Attribution modal check.
        await evaluate(`document.getElementById("pages-info-btn").click()`);
        await delay(150);
        const modalInfo = await evaluate(`(() => {
            const modal = document.getElementById("pages-info-modal");
            const rows = document.querySelectorAll("#pages-modal-tbody tr").length;
            const attrs = document.querySelectorAll("#pages-attr-list li").length;
            return { open: Boolean(modal?.open), rows, attrs };
        })()`);
        const modalShot = await capturePng("pages_sources_modal.png");
        await evaluate(`document.getElementById("pages-modal-close").click()`);
        await delay(120);

        // 3. Switch through EVERY dataset in dropdown.
        const switchResults = [];
        let switchedShot = null;
        const switchShotTarget = datasets.find((d) => d.id !== defaultState.activeId && d.family_label !== datasets.find((x) => x.id === defaultState.activeId)?.family_label)?.id
            || (datasets[1]?.id ?? datasets[0].id);

        for (const ds of datasets) {
            await evaluate(`(async () => {
                await globalThis.__PAGES_CATALOG_API__.selectDatasetById(${JSON.stringify(ds.id)});
            })()`);
            await waitFrames();
            const st = await evaluate(`globalThis.__PAGES_CATALOG_API__.getState()`);
            const cStats = await sampleCanvasStats("pane-a");
            const slotA = st?.loaded?.slotA;
            const statsMatch = Boolean(
                slotA
                && slotA.nodes === ds.stats.nodes
                && slotA.edges === ds.stats.edges
                && slotA.layers === ds.stats.layers
                && String(slotA.url).endsWith(ds.file)
            );
            const item = {
                id: ds.id,
                activeId: st?.activeId,
                statsMatch,
                loaded: slotA,
                canvas: cStats,
                urlQuery: await evaluate(`window.location.search`),
            };
            switchResults.push(item);
            if (ds.id === switchShotTarget) {
                switchedShot = await capturePng("pages_switched_view.png");
            }
        }

        // 4. Dual comparison button check on first pairable dataset.
        const pairable = datasets.find((d) => d.pair_baseline_id) || datasets.find((d) => d.pair_target_id) || null;
        let compareResult = null;
        let compareShot = null;
        if (pairable) {
            await evaluate(`(async () => {
                await globalThis.__PAGES_CATALOG_API__.selectDatasetById(${JSON.stringify(pairable.id)});
                await globalThis.__PAGES_CATALOG_API__.toggleComparePair();
            })()`);
            await waitFrames();
            const st = await evaluate(`globalThis.__PAGES_CATALOG_API__.getState()`);
            const paneBHidden = await evaluate(`document.getElementById("pane-b").hidden`);
            const cA = await sampleCanvasStats("pane-a");
            const cB = await sampleCanvasStats("pane-b");
            compareShot = await capturePng("pages_dual_compare.png");
            compareResult = {
                triggerId: pairable.id,
                paneBHidden,
                compareActive: st?.compareActive,
                slotA: st?.loaded?.slotA,
                slotB: st?.loaded?.slotB,
                canvasA: cA,
                canvasB: cB,
                urlQuery: await evaluate(`window.location.search`),
            };
        }

        // 5. Language toggle check (en -> ja -> en).
        const langCheck = await evaluate(`(() => {
            const sel = document.getElementById("lang-mode");
            sel.value = "ja";
            sel.dispatchEvent(new Event("change", { bubbles: true }));
            const jaLabel = document.getElementById("pages-dataset-label")?.textContent || "";
            sel.value = "en";
            sel.dispatchEvent(new Event("change", { bubbles: true }));
            const enLabel = document.getElementById("pages-dataset-label")?.textContent || "";
            return { jaLabel, enLabel };
        })()`);

        // 6. Deep-link ?dataset=<id>&compare=1 test under subpath.
        let deepLinkResult = null;
        if (pairable) {
            await send("Page.navigate", { url: `${baseUrl}?dataset=${encodeURIComponent(pairable.id)}&compare=1` });
            await wait(
                () => evaluate(`Boolean(globalThis.__viewerReady && globalThis.__PAGES_CATALOG_READY__)`),
                "deep-link compare ready",
                90_000,
            );
            await waitFrames();
            const st = await evaluate(`globalThis.__PAGES_CATALOG_API__.getState()`);
            deepLinkResult = {
                compareActive: st?.compareActive,
                paneBHidden: await evaluate(`document.getElementById("pane-b").hidden`),
                slotA: st?.loaded?.slotA?.url,
                slotB: st?.loaded?.slotB?.url,
                canvasA: await sampleCanvasStats("pane-a"),
                canvasB: await sampleCanvasStats("pane-b"),
            };
        }

        const report = {
            subpath,
            dataset_count: datasets.length,
            default_state: defaultState,
            default_canvas: defaultCanvas,
            modal_info: modalInfo,
            switch_results: switchResults,
            compare_result: compareResult,
            lang_check: langCheck,
            deep_link_result: deepLinkResult,
            screenshots: {
                default: defaultShot,
                modal: modalShot,
                switched: switchedShot,
                compare: compareShot,
            },
            console_errors: consoleErrors,
            page_exceptions: pageExceptions,
            failed_responses: failedResponses,
            network_failures: networkFailures,
            external_requests: externalRequests,
            server_non_200: serverRequests.filter((r) => r.status !== 200),
            total_http_200: serverRequests.filter((r) => r.status === 200).length,
        };

        const reportPath = join(outDir, "verification_report.json");
        await writeFile(reportPath, JSON.stringify(report, null, 2) + "\n", "utf8");

        const allSwitchesOk = switchResults.every((r) => r.statsMatch && r.canvas.ok);
        const compareOk = !pairable || (
            compareResult
            && !compareResult.paneBHidden
            && compareResult.compareActive
            && compareResult.canvasA.ok
            && compareResult.canvasB.ok
            && deepLinkResult
            && !deepLinkResult.paneBHidden
            && deepLinkResult.canvasA.ok
            && deepLinkResult.canvasB.ok
        );
        const zeroErrors = (
            consoleErrors.length === 0
            && pageExceptions.length === 0
            && failedResponses.length === 0
            && networkFailures.length === 0
            && externalRequests.length === 0
            && report.server_non_200.length === 0
        );
        const passed = defaultCanvas.ok && modalInfo.open && modalInfo.rows === datasets.length && allSwitchesOk && compareOk && zeroErrors;

        console.log(JSON.stringify({
            passed,
            datasets: datasets.length,
            allSwitchesOk,
            compareOk,
            zeroErrors,
            modalRows: modalInfo.rows,
            consoleErrors: consoleErrors.length,
            failedResponses: failedResponses.length,
            serverNon200: report.server_non_200.length,
            externalRequests: externalRequests.length,
            reportPath,
        }, null, 2));

        if (!passed) process.exitCode = 1;
    } finally {
        try { socket?.close(); } catch {}
        try { child?.kill(); } catch {}
        try { server.close(); } catch {}
        await delay(250);
        try { await rm(profile, { recursive: true, force: true }); } catch {}
    }
}

main().catch((err) => {
    console.error("[FAIL]", err);
    process.exit(1);
});
