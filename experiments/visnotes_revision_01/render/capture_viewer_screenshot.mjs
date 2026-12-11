// Capture offline high-DPI screenshots of viewer_visnotes.html via headless Chrome CDP.
// Serves local vendor/three assets directly (fully offline, no CDN required).
// Usage:
//   node experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs [out.png]
//   node experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs --a pathA.json [--b pathB.json] --out out.png [options]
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
const root = resolve(here, "../../..");

const MIME = {
    ".html": "text/html; charset=utf-8",
    ".js": "text/javascript; charset=utf-8",
    ".mjs": "text/javascript; charset=utf-8",
    ".css": "text/css; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".svg": "image/svg+xml",
    ".png": "image/png",
};

function parseArgs(argv) {
    const opts = {
        a: join(root, "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/greedy-input/deterministic/layout.json"),
        b: join(root, "results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/proj35_4dir_w10/seed-0/layout.json"),
        out: join(here, "viewer_fullscreen_dblp_hub103.png"),
        vertex: "103",
        style: "focus",
        theme: "light",
        az: null,
        el: null,
        spacing: null,
        expand: null,
        low: null,
        high: null,
        framing: null,
        lang: null,
        width: 1600,
        height: 1020,
        dpr: 1,
        focuszoom: true,
        chromeless: false,
        cues: true,
        xray: false,
        opaque: false,
        pierce: false,
        zghost: false,
        anonymize: false,
        single: false,
    };
    let sawNamed = false;
    for (let i = 0; i < argv.length; i++) {
        const arg = argv[i];
        const next = () => argv[++i];
        if (!arg.startsWith("--") && !sawNamed) {
            opts.out = resolve(arg);
            continue;
        }
        sawNamed = true;
        if (arg === "--a") opts.a = resolve(next());
        else if (arg === "--b") {
            const val = next();
            if (!val || val === "none") { opts.b = null; opts.single = true; }
            else opts.b = resolve(val);
        } else if (arg === "--single") { opts.b = null; opts.single = true; }
        else if (arg === "--out") opts.out = resolve(next());
        else if (arg === "--vertex") {
            const val = next();
            opts.vertex = val === "none" ? null : val;
        }
        else if (arg === "--style") opts.style = next();
        else if (arg === "--theme") opts.theme = next();
        else if (arg === "--az") opts.az = next();
        else if (arg === "--el") opts.el = next();
        else if (arg === "--spacing") opts.spacing = next();
        else if (arg === "--expand") opts.expand = next();
        else if (arg === "--low") opts.low = next();
        else if (arg === "--high") opts.high = next();
        else if (arg === "--framing") opts.framing = next();
        else if (arg === "--lang") opts.lang = next();
        else if (arg === "--width") opts.width = Number.parseInt(next(), 10);
        else if (arg === "--height") opts.height = Number.parseInt(next(), 10);
        else if (arg === "--dpr") opts.dpr = Number.parseFloat(next());
        else if (arg === "--focuszoom") opts.focuszoom = next() !== "0";
        else if (arg === "--no-focuszoom") opts.focuszoom = false;
        else if (arg === "--chromeless") opts.chromeless = true;
        else if (arg === "--cues") opts.cues = next() !== "0";
        else if (arg === "--no-cues") opts.cues = false;
        else if (arg === "--xray") opts.xray = true;
        else if (arg === "--opaque") opts.opaque = true;
        else if (arg === "--pierce") opts.pierce = true;
        else if (arg === "--zghost") opts.zghost = true;
        else if (arg === "--anonymize") opts.anonymize = true;
        else throw new Error(`Unknown option: ${arg}`);
    }
    return opts;
}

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
    const opts = parseArgs(process.argv.slice(2));
    const layoutABytes = await readFile(opts.a);
    const layoutAPayload = JSON.parse(layoutABytes.toString("utf8"));
    const expectedEdgesA = String(layoutAPayload.hyperedges.length);

    let layoutBBytes = null;
    let expectedEdgesB = null;
    if (opts.b) {
        layoutBBytes = await readFile(opts.b);
        const layoutBPayload = JSON.parse(layoutBBytes.toString("utf8"));
        expectedEdgesB = String(layoutBPayload.hyperedges.length);
    }

    const dynamicFiles = new Map([["/layout_a.json", layoutABytes]]);
    if (layoutBBytes) dynamicFiles.set("/layout_b.json", layoutBBytes);

    const server = createServer(async (req, res) => {
        try {
            const pathname = new URL(req.url, "http://127.0.0.1").pathname;
            if (dynamicFiles.has(pathname)) {
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(dynamicFiles.get(pathname));
                return;
            }
            const found = await resolveStaticFile(pathname);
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
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-shot-"));
    let child, socket;

    async function wait(test, label) {
        const deadline = Date.now() + 45_000;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw Error(`Chrome exited with code ${child.exitCode}`);
            const value = await test();
            if (value) return value;
            await delay(120);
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
        function send(method, params = {}) {
            const id = ++seq;
            return new Promise((resolveCall, rejectCall) => {
                const timer = setTimeout(() => {
                    pending.delete(id);
                    rejectCall(Error(`${method} timed out`));
                }, 25_000);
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
        await send("Emulation.setDeviceMetricsOverride", {
            width: opts.width,
            height: opts.height,
            deviceScaleFactor: opts.dpr,
            mobile: false,
        });

        const qp = new URLSearchParams();
        qp.set("a", "/layout_a.json");
        if (opts.b) qp.set("b", "/layout_b.json");
        qp.set("theme", opts.theme);
        qp.set("style", opts.style);
        if (opts.vertex !== null) {
            qp.set("vertex", opts.vertex);
            if (opts.focuszoom) qp.set("focuszoom", "1");
        }
        if (opts.az !== null) qp.set("az", String(opts.az));
        if (opts.el !== null) qp.set("el", String(opts.el));
        if (opts.spacing !== null) qp.set("spacing", String(opts.spacing));
        if (opts.expand !== null) qp.set("expand", String(opts.expand));
        if (opts.low !== null) qp.set("low", String(opts.low));
        if (opts.high !== null) qp.set("high", String(opts.high));
        if (opts.framing !== null) qp.set("framing", String(opts.framing));
        if (opts.lang !== null) qp.set("lang", String(opts.lang));
        if (opts.chromeless) qp.set("chromeless", "1");
        if (!opts.cues) qp.set("cues", "0");
        if (opts.xray) qp.set("xray", "1");
        if (opts.opaque) qp.set("opaque", "1");
        if (opts.pierce) qp.set("pierce", "1");
        if (opts.zghost) qp.set("zghost", "1");
        if (opts.anonymize) qp.set("anonymize", "1");

        const url = `${base}/viewer_visnotes.html?${qp.toString()}`;
        await send("Page.navigate", { url });

        const expectA = JSON.stringify(expectedEdgesA);
        const expectB = JSON.stringify(expectedEdgesB);
        const expectMemberships = opts.vertex !== null ? (opts.b ? 2 : 1) : 0;

        await wait(
            () => evaluate(`(() => {
                const st = document.querySelector("#status");
                if (st?.classList.contains("error")) throw Error(st.textContent);
                const ca = document.querySelector("#pane-a .counts")?.textContent || "";
                if (!ca.includes(${expectA})) return false;
                if (${expectB} !== null) {
                    const cb = document.querySelector("#pane-b .counts")?.textContent || "";
                    if (!cb.includes(${expectB})) return false;
                }
                if (${expectMemberships} > 0) {
                    return document.querySelectorAll("#node-details .memberships").length === ${expectMemberships};
                }
                return true;
            })()`),
            "viewer rendered target layout(s)",
        );
        await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))");
        await mkdir(dirname(opts.out), { recursive: true });
        const shot = await send("Page.captureScreenshot", { format: "png" });
        await writeFile(opts.out, Buffer.from(shot.data, "base64"));
        console.log("Captured viewer screenshot:", opts.out);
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
