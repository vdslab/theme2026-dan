import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdtemp, readFile, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { join } from "node:path";
import { tmpdir } from "node:os";
import { setTimeout as delay } from "node:timers/promises";
import { fileURLToPath } from "node:url";

export const root = fileURLToPath(new URL("../../", import.meta.url));
const mime = { html: "text/html; charset=utf-8", css: "text/css", js: "text/javascript",
    mjs: "text/javascript", json: "application/json" };
const localFile = /^\/(?:[a-z0-9_]+\.(?:html|m?js|css)|experiments\/visnotes_agenda_[cd]_01\/[a-z0-9_-]+\.(?:html|m?js|css|json)|results\/experiments\/visnotes_polygon_trace_01\/[a-z0-9_-]+\.json)$/;

export async function withBrowser(action, { files = new Map(), width = 1440, height = 980 } = {}) {
    const server = createServer(async (request, response) => {
        const path = new URL(request.url, "http://127.0.0.1").pathname;
        try {
            const content = files.has(path) ? await files.get(path)() :
                localFile.test(path) ? await readFile(join(root, path)) : null;
            if (content === null) return response.writeHead(404).end();
            response.writeHead(200, { "Content-Type": mime[path.split(".").at(-1)] }).end(content);
        } catch {
            response.writeHead(404).end();
        }
    });
    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const chrome = process.env.CHROME_BIN ?? join(process.env.ProgramFiles, "Google/Chrome/Application/chrome.exe");
    let socket, child, launchError;
    async function wait(test) {
        for (let attempt = 0; attempt < 100; attempt++) {
            if (launchError) throw launchError;
            if (child?.exitCode !== null) throw Error(`Chrome exited with code ${child.exitCode}.`);
            const result = await test();
            if (result) return result;
            await delay(200);
        }
        throw Error("Chrome check timed out.");
    }
    try {
        const profile = await mkdtemp(join(tmpdir(), "visnotes-browser-"));
        child = spawn(chrome, ["--headless=new", "--remote-debugging-port=0", "--remote-debugging-address=127.0.0.1",
            "--disable-background-networking", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
            `--user-data-dir=${profile}`, "about:blank"], { windowsHide: true, stdio: "ignore" });
        child.on("error", error => { launchError = error; });
        const port = (await wait(() => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null))).split("\n")[0];
        const tabs = await fetch(`http://127.0.0.1:${port}/json/list`).then(response => response.json());
        socket = new WebSocket(tabs.find(tab => tab.type === "page").webSocketDebuggerUrl);
        await once(socket, "open");
        const pending = new Map();
        let count = 0;
        socket.addEventListener("message", ({ data }) => {
            const reply = JSON.parse(data);
            pending.get(reply.id)?.(reply);
        });
        function send(method, params = {}) {
            const id = ++count;
            return new Promise((resolve, reject) => {
                const timer = setTimeout(() => {
                    pending.delete(id);
                    reject(Error(`${method} timed out.`));
                }, 12000);
                pending.set(id, reply => {
                    clearTimeout(timer);
                    pending.delete(id);
                    if (reply.error) reject(Error(`${method}: ${reply.error.message}`));
                    else resolve(reply.result);
                });
                socket.send(JSON.stringify({ id, method, params }));
            });
        }
        async function evaluate(expression) {
            const result = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
            if (result.exceptionDetails) throw Error(result.exceptionDetails.exception?.description ?? result.exceptionDetails.text);
            return result.result.value;
        }
        async function screenshot(path, clip) {
            await evaluate("new Promise(done => requestAnimationFrame(() => requestAnimationFrame(done)))");
            const options = clip ? { clip: { ...clip, scale: 1 }, captureBeyondViewport: true } : {};
            const image = await send("Page.captureScreenshot", { format: "png", ...options });
            await writeFile(path, Buffer.from(image.data, "base64"), { flag: "wx" });
        }
        await send("Page.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });
        return await action({ base, send, evaluate, wait, screenshot });
    } finally {
        socket?.close();
        child?.kill();
        server.close();
    }
}
