import assert from "node:assert/strict";
import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdir, mkdtemp, readFile, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { join, resolve } from "node:path";
import { tmpdir } from "node:os";
import { setTimeout as delay } from "node:timers/promises";
import { fileURLToPath } from "node:url";

const root = fileURLToPath(new URL("../../", import.meta.url));
assert.ok(process.argv[2], "Pass a new screenshot directory.");
const output = resolve(process.argv[2]);
await mkdir(output);
const record = {};
const allowedPath = /^\/(?:[a-z_]+\.(?:html|m?js|css)|results\/experiments\/visnotes_polygon_trace_01\/[a-z0-9/_-]+\.json)$/;
const type = {html: "text/html; charset=utf-8", js: "text/javascript", mjs: "text/javascript",
    json: "application/json", css: "text/css"};
const server = createServer(async (request, response) => {
    const file = new URL(request.url, "http://127.0.0.1").pathname;
    try {
        if (!allowedPath.test(file)) throw new Error("No route");
        const data = await readFile(join(root, file));
        response.writeHead(200, {"Content-Type": type[file.split(".").at(-1)]}).end(data);
    } catch {
        response.writeHead(404).end();
    }
});
await once(server.listen(0, "127.0.0.1"), "listening");
const base = "http://127.0.0.1:" + server.address().port;
const chrome = process.env.CHROME_BIN ?? join(process.env.ProgramFiles, "Google/Chrome/Application/chrome.exe");
const profile = await mkdtemp(join(tmpdir(), "polygon-trace-browser-"));
const child = spawn(chrome, ["--headless=new", "--remote-debugging-port=0", "--remote-debugging-address=127.0.0.1",
    "--disable-background-networking", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
    "--user-data-dir=" + profile, "about:blank"], {windowsHide: true, stdio: "ignore"});
let socket;
async function wait(action) {
    for (let attempt = 0; attempt < 100; attempt++) {
        const value = await action();
        if (value) return value;
        await delay(200);
    }
    throw new Error("Browser check timed out");
}
try {
    const port = (await wait(() => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null))).split("\n")[0];
    const tabs = await fetch("http://127.0.0.1:" + port + "/json/list").then(r => r.json());
    socket = new WebSocket(tabs.find(t => t.type === "page").webSocketDebuggerUrl);
    await once(socket, "open");
    const outstanding = new Map();
    let id = 0;
    socket.addEventListener("message", ({data}) => {
        const reply = JSON.parse(data);
        const resolveRequest = outstanding.get(reply.id);
        if (resolveRequest) resolveRequest(reply);
    });
    function send(method, params = {}) {
        const request = ++id;
        return new Promise((done, fail) => {
            const timeout = setTimeout(() => {
                outstanding.delete(request);
                fail(new Error(method + " timed out"));
            }, 12000);
            outstanding.set(request, reply => {
                clearTimeout(timeout);
                outstanding.delete(request);
                if (reply.error) fail(new Error(reply.error.message));
                else done(reply.result);
            });
            socket.send(JSON.stringify({id: request, method, params}));
        });
    }
    async function evaluate(expression) {
        const answer = await send("Runtime.evaluate", {expression, awaitPromise: true, returnByValue: true});
        if (answer.exceptionDetails) throw new Error(answer.exceptionDetails.exception?.description);
        return answer.result.value;
    }
    async function screenshot(name) {
        await evaluate("new Promise(done => requestAnimationFrame(() => requestAnimationFrame(done)))");
        const image = await send("Page.captureScreenshot", {format: "png"});
        await writeFile(join(output, name + ".png"), Buffer.from(image.data, "base64"), {flag: "wx"});
    }
    await send("Page.enable");
    await send("Emulation.setDeviceMetricsOverride", {width: 1440, height: 980, deviceScaleFactor: 1, mobile: false});
    const select = (id, value) => evaluate(`(() => {
        const control = document.getElementById(${JSON.stringify(id)});
        control.value = ${JSON.stringify(value)};
        if (!control.value) throw Error("Unknown option " + control.id);
        control.dispatchEvent(new Event("change", {bubbles: true}));
    })()`);
    for (const [name, edges, vertex, layers] of [["original", 383, 198, 39], ["dblp", 429, 48, 10]]) {
        await send("Page.navigate", {url: base + "/viewer_polygon_trace.html?scope=focus&dataset=" + name});
        await wait(() => evaluate('document.querySelector("#status")?.dataset.ready === "true"'));
        const views = () => evaluate(`["#view-a","#view-b"].map(id => {
            const svg = document.querySelector(id);
            return {data:{...svg.dataset}, supports:[...svg.querySelectorAll("[data-contact]")].map(dot => dot.dataset.level),
                edges:[...svg.querySelectorAll("[data-edge]")].map(shape=>shape.dataset.edge)};
        })`);
        const styled = await views();
        assert.equal(styled[0].data.scale, styled[1].data.scale);
        assert.deepEqual(styled.map(v => v.data.style), ["fill", "outline"]);
        assert.deepEqual(styled[0].edges, styled[1].edges);
        assert.deepEqual(styled[0].supports, styled[1].supports);
        await screenshot(name + "-outline-comparison");
        await select("compare", "layout");
        await select("view", "firstFit");
        await select("against", "proposed");
        const layouts = await views();
        assert.equal(layouts[0].data.scale, layouts[1].data.scale);
        assert.deepEqual(layouts.map(v=>v.data.representation), ["firstFit", "proposed"]);
        await screenshot(name + "-layout-comparison");
        for (const representation of ["top", "layers"]) {
            await select("against", representation);
            const current = await views();
            assert.equal(current[1].data.representation, representation);
        }
        await select("against", "proposed");
        await select("elevation", "75");
        assert.deepEqual((await views()).map(v=>v.data.elevation), ["75", "75"]);
        await select("scope", "all");
        const restored = await views();
        assert.equal(Number(restored[1].data.visibleEdges), name === "original" ? edges - 1 : edges);
        record[name] = {controlled: {styled, layouts, fullEdges: restored[1].data.visibleEdges}};
        if (!process.argv.includes("--webgl")) continue;
        await send("Page.navigate", {url: base + "/viewer_visnotes.html?compare=style&trace=" + name + "&vertex=" + vertex});
        const expr = `[...document.querySelectorAll(".pane .counts")].map(el=>el.textContent)`;
        const counts = await wait(async () => {
            const error = await evaluate('document.querySelector("#status")?.textContent').catch(() => "");
            if (error?.includes("できません") || error?.includes("開けません")) throw new Error(error);
            const values = await evaluate(expr).catch(() => []);
            return values?.length === 2 && values.every(Boolean) && values;
        }).catch(async error => {
            const evidence = await evaluate("document.body?.innerText.slice(0, 900)");
            throw new Error(error.message + "\n" + evidence);
        });
        for (const line of counts) assert.deepEqual(line.match(/\d+/g).slice(0, 4).map(Number),
            [layers, layers, edges, edges], line);
        assert.equal(await evaluate('document.querySelector("#style-b").value'), "outline");
        assert.equal(await evaluate('document.querySelectorAll("#node-details .memberships").length'), 2);
        const slots = await evaluate(`(() => {
            const canvas = document.querySelector("#pane-a .stage canvas");
            const box = canvas.getBoundingClientRect();
            return {x: box.x + box.width / 2, y: box.y + box.height / 2};
        })()`);
        await send("Input.dispatchMouseEvent", {type: "mouseWheel", ...slots, deltaX: 0, deltaY: -1050});
        await screenshot(name + "-webgl-styles");
        record[name].webgl = {counts, vertex, layers};
    }
    for (const name of ["original", "dblp"]) {
        await send("Page.navigate", {url: base + "/reading_polygon_trace.html"});
        await wait(() => evaluate('document.readyState === "complete" && Boolean(document.querySelector("#start"))'));
        await select("dataset", name);
        await evaluate(`document.querySelector("#participant").value="browser-check-${name}";
            document.querySelector("#start").click()`);
        await wait(() => evaluate('!document.querySelector("#trial").hidden'));
        assert.equal(await evaluate('document.querySelectorAll("#stimulus [data-contact], #stimulus [data-pillar]").length'), 0);
        await screenshot(name + "-reading");
        for (let trial = 0; trial < 16; trial++) {
            assert.equal(await evaluate('document.querySelectorAll("#stimulus [data-contact], #stimulus [data-pillar]").length'), 0);
            await evaluate(`document.querySelector('[name=membership][value=unknown]').click();
                document.querySelector('[name=location][value=unknown]').click();
                document.querySelector("#submit").click()`);
            if (trial < 15) {
                await wait(() => evaluate('!document.querySelector("#next").hidden'));
                await evaluate('document.querySelector("#next").click()');
                await wait(() => evaluate('!document.querySelector("#trial").hidden'));
            }
        }
        const exported = await evaluate(`(async () => {
            const original = URL.createObjectURL;
            let saved;
            URL.createObjectURL = blob => { saved = blob; return "blob:browser-check"; };
            const stopDownload = event => {
                if (event.target instanceof HTMLAnchorElement && event.target.download) event.preventDefault();
            };
            document.addEventListener("click", stopDownload);
            try { document.querySelector("#export").click(); return JSON.parse(await saved.text()); }
            finally { URL.createObjectURL = original; document.removeEventListener("click", stopDownload); }
        })()`);
        assert.equal(exported.responses.length, 16);
        assert.equal(new Set(exported.responses.map(r => r.pair.join("/"))).size, 16);
        assert.equal(exported.scores.total.unknown, 16);
        record[name].reading = {syntheticResponses: 16, distinctPairs: 16, exported: true};
    }
    await writeFile(join(output, "browser.json"), JSON.stringify(record, null, 2) + "\n");
} finally {
    socket?.close();
    child.kill();
    server.close();
}
