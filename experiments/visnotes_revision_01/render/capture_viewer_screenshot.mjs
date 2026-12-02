// Capture full-window screenshots of the refreshed Three.js viewer comparing First-fit vs Proposed on DBLP TVCG.
// Usage (requires Chrome & Three.js CDN network access):
//   node --experimental-websocket experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs <output-png-path>
import { execFileSync, spawn } from "node:child_process";
import { once } from "node:events";
import { existsSync } from "node:fs";
import { mkdir, mkdtemp, readFile, realpath, rm, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { setTimeout as delay } from "node:timers/promises";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, "../../..");
const outPng = resolve(process.argv[2] || join(here, "viewer_fullscreen_dblp_hub103.png"));
const proposedPath = join(root, "results/experiments/visnotes_agenda_a_01/measure-01/dblp/full/seed-0/layout.json");

const mime = {
    html: "text/html; charset=utf-8",
    js: "text/javascript; charset=utf-8",
    json: "application/json; charset=utf-8",
};

function resolvePython() {
    for (const rel of [".venv/Scripts/python.exe", ".venv/bin/python"]) {
        const candidate = join(root, rel);
        if (existsSync(candidate)) return candidate;
    }
    return "python";
}

async function buildFirstFitPayload(proposedPayload) {
    const temp = await realpath(tmpdir());
    const dir = await mkdtemp(join(temp, "visnotes-ff-"));
    try {
        const inPath = join(dir, "dblp_input.json");
        const outPath = join(dir, "dblp_ff.json");
        const repPath = join(dir, "dblp_rep.json");
        const stripped = {
            nodes: proposedPayload.nodes,
            hyperedges: proposedPayload.hyperedges.map(({ id, label, nodes }) => ({ id, label: label || "", nodes })),
        };
        await writeFile(inPath, JSON.stringify(stripped), "utf8");
        execFileSync(
            resolvePython(),
            ["-B", join(root, "solve_layers_compact.py"), inPath, outPath, "--report", repPath, "--method", "greedy-input"],
            { cwd: root, stdio: "ignore" },
        );
        return await readFile(outPath);
    } finally {
        await rm(dir, { recursive: true, force: true }).catch(() => {});
    }
}

async function main() {
    const proposedBytes = await readFile(proposedPath);
    const proposedPayload = JSON.parse(proposedBytes.toString("utf8"));
    const firstFitBytes = await buildFirstFitPayload(proposedPayload);

    const files = new Map([
        ["/viewer_visnotes.html", await readFile(join(root, "viewer_visnotes.html"))],
        ["/viewer_visnotes.js", await readFile(join(root, "viewer_visnotes.js"))],
        ["/dblp_first_fit.json", firstFitBytes],
        ["/dblp_proposed.json", proposedBytes],
    ]);

    const server = createServer((req, res) => {
        const pathname = new URL(req.url, "http://127.0.0.1").pathname;
        const body = files.get(pathname);
        if (!body) {
            res.writeHead(404).end();
            return;
        }
        const ext = pathname.split(".").at(-1);
        res.writeHead(200, { "Content-Type": mime[ext] || "application/octet-stream" }).end(body);
    });

    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const chrome = process.env.CHROME_BIN || join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe");
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-shot-"));
    let child, socket;

    async function wait(test, label) {
        const deadline = Date.now() + 45_000;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw Error(`Chrome exited with code ${child.exitCode}`);
            const value = await test();
            if (value) return value;
            await delay(150);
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
                }, 20_000);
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
        await send("Emulation.setDeviceMetricsOverride", { width: 1600, height: 1020, deviceScaleFactor: 1, mobile: false });
        const url = `${base}/viewer_visnotes.html?a=/dblp_first_fit.json&b=/dblp_proposed.json&theme=light&style=focus&vertex=103&focuszoom=1`;
        await send("Page.navigate", { url });
        await wait(
            () => evaluate(`(() => {
                const st = document.querySelector("#status");
                if (st?.classList.contains("error")) throw Error(st.textContent);
                const ca = document.querySelector("#pane-a .counts")?.textContent || "";
                const cb = document.querySelector("#pane-b .counts")?.textContent || "";
                return ca.includes("429") && cb.includes("429") && document.querySelectorAll("#node-details .memberships").length === 2;
            })()`),
            "viewer rendered both panes",
        );
        await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))");
        await mkdir(dirname(outPng), { recursive: true });
        const shot = await send("Page.captureScreenshot", { format: "png" });
        await writeFile(outPng, Buffer.from(shot.data, "base64"));
        console.log("Captured fullscreen viewer screenshot:", outPng);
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
