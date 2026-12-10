import assert from "node:assert/strict";
import { spawn } from "node:child_process";
import { once } from "node:events";
import { createServer } from "node:http";
import { mkdir, mkdtemp, readFile, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { setTimeout as delay } from "node:timers/promises";
import { fileURLToPath } from "node:url";

import {
    assignTrials,
    CONDITIONS,
    membershipTruth,
    NASA_TLX_DIMENSIONS,
    prepareStudyDataset,
    tracingTruth,
} from "./study_protocol.js";

const __dirname = fileURLToPath(new URL(".", import.meta.url));
const MIME = {
    html: "text/html; charset=utf-8",
    css: "text/css; charset=utf-8",
    js: "text/javascript; charset=utf-8",
    json: "application/json; charset=utf-8",
};

async function withBrowser(action, { width = 1440, height = 980 } = {}) {
    const server = createServer(async (req, res) => {
        const cleanPath = new URL(req.url, "http://127.0.0.1").pathname.replace(/^\/+/, "");
        if (!cleanPath || cleanPath.includes("..")) {
            res.writeHead(404).end();
            return;
        }
        try {
            const bytes = await readFile(join(__dirname, cleanPath));
            const ext = cleanPath.split(".").at(-1);
            res.writeHead(200, { "Content-Type": MIME[ext] ?? "application/octet-stream" }).end(bytes);
        } catch {
            res.writeHead(404).end();
        }
    });
    await once(server.listen(0, "127.0.0.1"), "listening");
    const baseUrl = `http://127.0.0.1:${server.address().port}`;
    const chrome = process.env.CHROME_BIN ?? join(process.env.ProgramFiles ?? "C:\\Program Files", "Google\\Chrome\\Application\\chrome.exe");

    let child;
    let socket;
    let launchError;
    const profile = await mkdtemp(join(tmpdir(), "free-xy-study-chrome-"));

    async function waitFor(fn, maxTries = 80) {
        for (let i = 0; i < maxTries; i++) {
            if (launchError) throw launchError;
            if (child?.exitCode !== null) throw new Error(`Chrome exited early with code ${child.exitCode}`);
            const val = await fn();
            if (val) return val;
            await delay(150);
        }
        throw new Error("Timed out waiting for browser condition.");
    }

    try {
        child = spawn(
            chrome,
            [
                "--headless=new",
                "--remote-debugging-port=0",
                "--remote-debugging-address=127.0.0.1",
                "--disable-background-networking",
                "--disable-gpu",
                `--user-data-dir=${profile}`,
                "about:blank",
            ],
            { windowsHide: true, stdio: "ignore" },
        );
        child.on("error", (err) => { launchError = err; });

        const portText = await waitFor(() => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null));
        const port = portText.split(/\r?\n/)[0].trim();
        const tabs = await fetch(`http://127.0.0.1:${port}/json/list`).then((r) => r.json());
        const target = tabs.find((t) => t.type === "page");
        socket = new WebSocket(target.webSocketDebuggerUrl);
        await once(socket, "open");

        let seq = 0;
        const pending = new Map();
        socket.addEventListener("message", ({ data }) => {
            const reply = JSON.parse(data);
            pending.get(reply.id)?.(reply);
        });

        function send(method, params = {}) {
            const id = ++seq;
            return new Promise((resolvePromise, rejectPromise) => {
                const timer = setTimeout(() => {
                    pending.delete(id);
                    rejectPromise(new Error(`${method} timed out.`));
                }, 12_000);
                pending.set(id, (reply) => {
                    clearTimeout(timer);
                    pending.delete(id);
                    if (reply.error) rejectPromise(new Error(`${method}: ${reply.error.message}`));
                    else resolvePromise(reply.result);
                });
                socket.send(JSON.stringify({ id, method, params }));
            });
        }

        async function evaluate(expr) {
            const res = await send("Runtime.evaluate", { expression: expr, awaitPromise: true, returnByValue: true });
            if (res.exceptionDetails) {
                throw new Error(res.exceptionDetails.exception?.description ?? res.exceptionDetails.text);
            }
            return res.result.value;
        }

        async function screenshot(outPath) {
            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))");
            const { data } = await send("Page.captureScreenshot", { format: "png", captureBeyondViewport: true });
            await writeFile(outPath, Buffer.from(data, "base64"));
        }

        await send("Page.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });
        return await action({ baseUrl, send, evaluate, waitFor, screenshot });
    } finally {
        socket?.close();
        child?.kill();
        server.close();
        await rm(profile, { recursive: true, force: true }).catch(() => {});
    }
}

export async function ensureOutputDirs(logDirArg, shotDirArg) {
    const tempFallback = logDirArg ? null : await mkdtemp(join(tmpdir(), "free-xy-study-e2e-"));
    const outDir = resolve(logDirArg ?? tempFallback);
    const shotDir = resolve(shotDirArg ?? outDir);
    await mkdir(outDir, { recursive: true });
    await mkdir(shotDir, { recursive: true });
    return { outDir, shotDir, tempFallback };
}

async function main() {
    const { outDir, shotDir, tempFallback } = await ensureOutputDirs(process.argv[2], process.argv[3]);

    const items = JSON.parse(await readFile(join(__dirname, "items.json"), "utf8"));
    const rawData = JSON.parse(await readFile(join(__dirname, items.datasetPath), "utf8"));
    const data = prepareStudyDataset(rawData);

    const result = await withBrowser(async ({ baseUrl, send, evaluate, waitFor, screenshot }) => {
        const version = (await send("Browser.getVersion")).product;
        const url = `${baseUrl}/study.html`;

        const click = (sel) => evaluate(`document.querySelector(${JSON.stringify(sel)}).click()`);
        const exportLog = () => evaluate(`(async () => {
            let text;
            const origCreate = URL.createObjectURL;
            const origClick = HTMLAnchorElement.prototype.click;
            URL.createObjectURL = (blob) => { text = blob.text(); return "blob:check"; };
            HTMLAnchorElement.prototype.click = () => {};
            try { document.querySelector("#export-btn").click(); return JSON.parse(await text); }
            finally { URL.createObjectURL = origCreate; HTMLAnchorElement.prototype.click = origClick; }
        })()`);

        await send("Page.navigate", { url });
        await waitFor(() => evaluate(`document.readyState === "complete" && document.querySelector("#participant-input") !== null`));
        await screenshot(join(shotDir, "study_consent.png"));

        await evaluate(`(() => {
            document.querySelector("#participant-input").value = "p01";
            document.querySelector("#group-select").value = "0";
            document.querySelector("#consent-check").checked = true;
            document.querySelector("#enrol-form").requestSubmit();
        })()`);
        await waitFor(() => evaluate(`!document.querySelector("#trial-grid").hidden`));

        // Practice 1 (Sharing)
        await click('#decision-form input[value="shared"]');
        await click('#decision-form button[type="submit"]');
        await waitFor(() => evaluate(`!document.querySelector("#position-form").hidden`));
        await evaluate(`document.querySelector("#stimulus").dispatchEvent(new KeyboardEvent("keydown", {key: "ArrowRight"}))`);
        await click('#position-form button[type="submit"]');
        await waitFor(() => evaluate(`!document.querySelector("#transition-card").hidden && !document.querySelector("#practice-feedback-box").hidden`));

        // Practice 2 (Tracing)
        await click("#next-btn");
        await waitFor(() => evaluate(`!document.querySelector("#tracing-form").hidden`));
        await click('#tracing-form input[name="face"][value="0"]');
        await click('#tracing-form button[type="submit"]');
        await waitFor(() => evaluate(`!document.querySelector("#transition-card").hidden && !document.querySelector("#practice-feedback-box").hidden`));

        // Start Main
        await click("#next-btn");
        await waitFor(() => evaluate(`!document.querySelector("#trial-grid").hidden`));

        const schedule = assignTrials(items, data.incidence, 0);
        const captured = new Set();
        const seenSharingConds = new Set();
        const seenTracingConds = new Set();

        for (let idx = 0; idx < schedule.length; idx++) {
            if (idx > 0) {
                await click("#next-btn");
                await waitFor(() => evaluate(`!document.querySelector("#trial-grid").hidden`));
            }
            const item = schedule[idx];
            const domAudit = await evaluate(`(() => {
                const svg = document.querySelector("#stimulus");
                const cond = svg.getAttribute("data-condition");
                const leaks = svg.querySelectorAll("[data-truth],[data-answer],[data-member],[data-decoy],[data-correct]").length;
                const pillars = svg.querySelectorAll("[data-start-pillar]").length;
                const sockets = [...svg.querySelectorAll("[data-socket-layer]")].map(el => Number(el.dataset.socketLayer));
                const footprints = [...svg.querySelectorAll("[data-footprint]")].map(el => el.dataset.footprint).sort();
                const planarPanels = svg.querySelectorAll("[data-planar-panel]").length;
                const candidates = [...svg.querySelectorAll("[data-candidate]")].map(el => el.dataset.candidate);
                const candWidths = [...new Set([...svg.querySelectorAll("[data-candidate]")].map(el => el.getAttribute("stroke-width")))];
                return { cond, leaks, pillars, sockets, footprints, planarPanels, candidates, candWidths };
            })()`);
            assert.equal(domAudit.leaks, 0);
            assert.equal(domAudit.cond, item.condition);

            if (item.task === "sharing") {
                seenSharingConds.add(item.condition);
                assert.equal(domAudit.pillars, 0);
                assert.deepEqual(domAudit.sockets, []);
                if (item.condition === "planar_2d") {
                    assert.equal(domAudit.planarPanels, 1);
                    assert.deepEqual(domAudit.footprints, []);
                } else {
                    assert.deepEqual(domAudit.footprints, ["A", "B"]);
                }
                if (!captured.has(`sharing_${item.condition}`)) {
                    await screenshot(join(shotDir, `study_sharing_${item.condition}.png`));
                    captured.add(`sharing_${item.condition}`);
                }

                if (idx === 2) {
                    // Timeout test
                    await evaluate(`(() => { const orig = Date.now; Date.now = () => orig() + 61000; })()`);
                    await waitFor(() => evaluate(`document.querySelector("#trial-grid").hidden`));
                } else if (idx === 3) {
                    // Unknown decision test
                    await click('#decision-form input[value="unknown"]');
                    await click('#decision-form button[type="submit"]');
                    await waitFor(() => evaluate(`document.querySelector("#trial-grid").hidden`));
                } else {
                    const truth = membershipTruth(item.pair, data.incidence);
                    await click(`#decision-form input[value="${truth}"]`);
                    await click('#decision-form button[type="submit"]');
                    await waitFor(() => evaluate(`!document.querySelector("#position-form").hidden`));
                    if (idx === 0) {
                        // Mid-trial reload resume test
                        await send("Page.navigate", { url });
                        await waitFor(() => evaluate(`document.readyState === "complete" && document.querySelector("#participant-input") !== null`));
                        await evaluate(`(() => {
                            document.querySelector("#participant-input").value = "p01";
                            document.querySelector("#consent-check").checked = true;
                            document.querySelector("#enrol-form").requestSubmit();
                        })()`);
                        await waitFor(() => evaluate(`!document.querySelector("#position-form").hidden`));
                    }
                    await evaluate(`document.querySelector("#stimulus").dispatchEvent(new MouseEvent("click", {clientX: 400, clientY: 260, bubbles: true}))`);
                    await evaluate(`document.querySelector("#stimulus").dispatchEvent(new KeyboardEvent("keydown", {key: "ArrowRight"}))`);
                    assert(await evaluate(`document.querySelector("#position-point").checked`));
                    await click('#position-form button[type="submit"]');
                    await waitFor(() => evaluate(`document.querySelector("#trial-grid").hidden`));
                }
            } else {
                seenTracingConds.add(item.condition);
                assert(domAudit.pillars >= 1);
                assert.deepEqual([...domAudit.candidates].sort(), ["A", "B", "C", "D"]);
                assert.deepEqual(domAudit.candWidths, ["2.4"]);
                if (item.condition === "planar_2d") {
                    assert.deepEqual(domAudit.sockets, [0]);
                } else {
                    const layout = data.getLayout(item.condition);
                    const expectedLayers = [...new Set((layout.memberships.get(item.vertex) ?? []).map((eid) => layout.edges.get(eid).layer))].sort((a, b) => a - b);
                    assert.deepEqual([...new Set(domAudit.sockets)].sort((a, b) => a - b), expectedLayers);
                }

                if (!captured.has(`tracing_${item.condition}`)) {
                    await screenshot(join(shotDir, `study_tracing_${item.condition}.png`));
                    captured.add(`tracing_${item.condition}`);
                }
                if (idx === 17) {
                    await click("#tracing-unsure-btn");
                } else {
                    for (const cIdx of tracingTruth(item, data.incidence, item.condition)) {
                        await click(`#tracing-form input[name="face"][value="${cIdx}"]`);
                    }
                    await click('#tracing-form button[type="submit"]');
                }
                if (idx < schedule.length - 1) {
                    await waitFor(() => evaluate(`document.querySelector("#trial-grid").hidden && !document.querySelector("#transition-card").hidden`));
                } else {
                    await waitFor(() => evaluate(`document.querySelector("#trial-grid").hidden && !document.querySelector("#tlx-card").hidden`));
                }
            }
        }

        assert.deepEqual([...seenSharingConds].sort(), [...CONDITIONS].sort());
        assert.deepEqual([...seenTracingConds].sort(), [...CONDITIONS].sort());

        // Fill and submit NASA-TLX form
        await screenshot(join(shotDir, "study_tlx.png"));
        const tlxValues = { mental: 45, physical: 20, temporal: 35, performance: 30, effort: 40, frustration: 25 };
        for (const dim of NASA_TLX_DIMENSIONS) {
            await evaluate(`(() => {
                const el = document.querySelector("#tlx-input-${dim.key}");
                el.value = "${tlxValues[dim.key]}";
                el.dispatchEvent(new Event("input", { bubbles: true }));
            })()`);
        }
        await evaluate(`(() => {
            document.querySelector("#tlx-planar-load").value = "75";
            document.querySelector("#tlx-oblique-load").value = "35";
            document.querySelector("#tlx-comment").value = "2.5D co-optimized layout was easier to separate.";
            document.querySelector("#tlx-form").requestSubmit();
        })()`);
        await waitFor(() => evaluate(`!document.querySelector("#transition-card").hidden && !document.querySelector("#complete-download-btn").hidden`));

        const exported = await exportLog();
        assert.equal(exported.schema, 4);
        assert.equal(exported.responses.length, 24);
        assert.equal(exported.stage, "complete");
        assert.equal(exported.nasaTlx.overall, 32.5);
        assert.equal(exported.nasaTlx.byPresentation.planar_2d, 75);
        assert.equal(exported.nasaTlx.byPresentation.oblique_25d, 35);
        await writeFile(join(outDir, "browser_log_p01.json"), JSON.stringify(exported, null, 2) + "\n", "utf8");
        return { version, captured: [...captured], trials: exported.responses.length, nasaTlxOverall: exported.nasaTlx.overall };
    });

    console.log("BROWSER_CHECK_OK", JSON.stringify({ ...result, outDir }));
    if (tempFallback) {
        await rm(tempFallback, { recursive: true, force: true }).catch(() => {});
    }
}

const isEntry = Boolean(process.argv[1]) && (
    process.platform === "win32"
        ? resolve(process.argv[1]).toLowerCase() === resolve(fileURLToPath(import.meta.url)).toLowerCase()
        : resolve(process.argv[1]) === resolve(fileURLToPath(import.meta.url))
);
if (isEntry) {
    main().catch((err) => {
        console.error(err);
        process.exit(1);
    });
}
