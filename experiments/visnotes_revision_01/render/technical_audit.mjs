// Run: node --experimental-websocket experiments/visnotes_revision_01/render/technical_audit.mjs [output-dir]
import assert from "node:assert/strict";
import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdir, mkdtemp, readFile, realpath, rm, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { setTimeout as delay } from "node:timers/promises";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, "../../..");
const outDir = resolve(process.argv[2] || join(here, "audit_output"));
const fixtureUrl = "/experiments/visnotes_revision_01/render/audit_fixture.json";
const switchUrl = "/audit-alternate.json";

const mime = {
    html: "text/html; charset=utf-8",
    js: "text/javascript; charset=utf-8",
    mjs: "text/javascript; charset=utf-8",
    css: "text/css; charset=utf-8",
    json: "application/json; charset=utf-8",
};

const seam = "    const params = new URLSearchParams(window.location.search);";
const hooks = "Object.defineProperty(globalThis, '__visnotesAudit', { value: { views, state, resetView, loadURL } });";

async function withBrowser(action, { files = new Map(), width = 1440, height = 980 } = {}) {
    const server = createServer(async (req, res) => {
        const reqPath = new URL(req.url, "http://127.0.0.1").pathname;
        try {
            if (files.has(reqPath)) {
                const payload = await files.get(reqPath)();
                const ext = reqPath.split(".").at(-1);
                res.writeHead(200, { "Content-Type": mime[ext] || "application/octet-stream" }).end(payload);
                return;
            }
            const safeRel = reqPath.replace(/^\/+/, "");
            if (!safeRel || safeRel.includes("..")) {
                res.writeHead(404).end();
                return;
            }
            const abs = resolve(root, safeRel);
            if (!abs.startsWith(root)) {
                res.writeHead(403).end();
                return;
            }
            const data = await readFile(abs);
            const ext = reqPath.split(".").at(-1);
            res.writeHead(200, { "Content-Type": mime[ext] || "application/octet-stream" }).end(data);
        } catch {
            res.writeHead(404).end();
        }
    });
    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const chrome = process.env.CHROME_BIN || join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe");
    const tempRoot = await realpath(tmpdir());
    const profile = await mkdtemp(join(tempRoot, "visnotes-audit-"));
    let child, socket;

    async function wait(test, label = "condition") {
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
        async function screenshot(filePath, clip) {
            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))");
            const opts = clip ? { clip: { ...clip, scale: 1 }, captureBeyondViewport: true } : {};
            const shot = await send("Page.captureScreenshot", { format: "png", ...opts });
            await writeFile(filePath, Buffer.from(shot.data, "base64"));
        }

        await send("Page.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });
        return await action({ base, send, evaluate, wait, screenshot });
    } finally {
        socket?.close();
        child?.kill();
        server.close();
        await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
    }
}

async function runAudit() {
    await mkdir(outDir, { recursive: true });
    const viewerJs = await readFile(join(root, "viewer_visnotes.js"), "utf8");
    assert.equal(viewerJs.split(seam).length, 2, "Audit seam must appear exactly once in viewer_visnotes.js");
    const files = new Map([
        ["/viewer_visnotes.js", () => viewerJs.replace(seam, `    ${hooks}\n${seam}`)],
        [switchUrl, () => JSON.stringify({ nodes: [{ id: 20, x: 0, y: 0 }], hyperedges: [{ id: 30, nodes: [20], layer: 0 }] })],
    ]);

    return withBrowser(async ({ base, send, evaluate, wait, screenshot }) => {
        const checks = [];
        const record = (number, description, pass, observed, evidence = "technical-audit.json") => {
            checks.push({ number, description, result: pass ? "pass" : "fail", observed, evidence });
        };

        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${fixtureUrl}` });
        await wait(async () => {
            const st = await evaluate(`({
                error: document.querySelector("#status")?.classList.contains("error"),
                message: document.querySelector("#status")?.textContent,
                ready: globalThis.__visnotesAudit?.views[0].entries.length === 8 && !globalThis.__visnotesAudit?.views[0].loading
            })`);
            if (st.error) throw Error(st.message);
            return st.ready;
        }, "viewer ready with 8 fixture entries");

        await evaluate(`void (globalThis.audit = {
            view: __visnotesAudit.views[0],
            frame: () => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r))),
            select(id) {
                const control = document.querySelector("#node-results");
                control.value = [...control.options].find(o => JSON.parse(o.value)[0] === id).value;
                control.dispatchEvent(new Event("change"));
            },
            choose(angle) {
                const { view } = this;
                const azimuth = Math.PI / 4;
                const lift = angle * Math.PI / 180;
                view.camera.position.copy(view.controls.target).add(new view.THREE.Vector3(
                    2 * Math.cos(azimuth) * Math.cos(lift),
                    2 * Math.sin(azimuth) * Math.cos(lift),
                    2 * Math.sin(lift)
                ));
                view.controls.update();
            },
            project(x, y, z = 0) {
                const { view } = this;
                const vector = new view.THREE.Vector3(...view.xy({ x, y }), z).project(view.camera);
                const rect = view.renderer.domElement.getBoundingClientRect();
                return { x: rect.x + (vector.x + 1) * rect.width / 2, y: rect.y + (1 - vector.y) * rect.height / 2 };
            },
            clip() {
                const { x, y, width, height } = this.view.renderer.domElement.getBoundingClientRect();
                return { x: Math.ceil(x), y: Math.ceil(y), width: Math.floor(width) - 1, height: Math.floor(height) - 1 };
            },
            pixel(x, y, z) {
                return this.patch(x, y, z, 0)[0];
            },
            patch(x, y, z, radius = 1) {
                const { view } = this;
                view.render();
                const screen = this.project(x, y, z);
                const rect = view.renderer.domElement.getBoundingClientRect();
                const gl = view.renderer.getContext();
                const w = gl.drawingBufferWidth, h = gl.drawingBufferHeight;
                const u = Math.floor((screen.x - rect.x) * w / rect.width);
                const v = h - Math.floor((screen.y - rect.y) * h / rect.height) - 1;
                if (u < 0 || u >= w || v < 0 || v >= h) throw Error("Sample pixel outside buffer");
                const x0 = Math.max(0, u - radius), y0 = Math.max(0, v - radius);
                const x1 = Math.min(w - 1, u + radius), y1 = Math.min(h - 1, v + radius);
                const pw = x1 - x0 + 1, ph = y1 - y0 + 1;
                const target = new view.THREE.WebGLRenderTarget(w, h);
                const previous = view.renderer.getRenderTarget();
                const buf = new Uint8Array(pw * ph * 4);
                try {
                    view.renderer.setRenderTarget(target);
                    view.renderer.render(view.scene, view.camera);
                    view.renderer.readRenderTargetPixels(target, x0, y0, pw, ph, buf);
                } finally {
                    view.renderer.setRenderTarget(previous);
                    target.dispose();
                }
                const pixels = [];
                for (let i = 0; i < buf.length; i += 4) pixels.push([buf[i], buf[i + 1], buf[i + 2], buf[i + 3]]);
                return pixels;
            },
            selection() {
                const s = __visnotesAudit.state().selected;
                return s ? JSON.parse(s)[0] : null;
            }
        });`);

        const initial = await evaluate(`(() => {
            const { view } = audit;
            const ctx = view.renderer.getContext();
            const stage = view.renderer.domElement;
            const selectHeights = {
                styleA: document.querySelector("#style-a").getBoundingClientRect().height,
                theme: document.querySelector("#theme-mode").getBoundingClientRect().height,
                nodeResults: document.querySelector("#node-results").getBoundingClientRect().height,
            };
            return {
                position: view.camera.position.toArray(),
                target: view.controls.target.toArray(),
                zoom: view.camera.zoom,
                contextAlpha: ctx.getContextAttributes().alpha,
                clearAlpha: view.renderer.getClearAlpha(),
                clearColor: view.renderer.getClearColor(new view.THREE.Color()).getHexString(view.THREE.SRGBColorSpace),
                clearRGB: (() => {
                    const c = view.renderer.getClearColor(new view.THREE.Color()).convertLinearToSRGB();
                    return [Math.round(c.r * 255), Math.round(c.g * 255), Math.round(c.b * 255)];
                })(),
                antialias: ctx.getContextAttributes().antialias,
                buffer: [stage.width, stage.height],
                backplaneIsOrthographic: view.camera.isOrthographicCamera,
                degrees: view.entries.filter(e => e.edge.members.length < 3).map(e => [e.edge.members.length, e.objects.length]),
                materialDepthWrites: view.entries.flatMap(e => e.objects).map(o => o.material.depthWrite),
                selectHeights,
                theme: document.documentElement.getAttribute("data-theme"),
                cuesVisible: view.cues.visible,
            };
        })()`);

        // 1. Face sorting + segmented pillar natural occlusion vs X-ray
        const reversal = [];
        for (const elevation of [35, -35]) {
            const obs = await evaluate(`(() => {
                audit.choose(${elevation});
                const color = audit.pixel(1, -0.8, 0.01);
                const { view } = audit;
                return {
                    elevation: ${elevation},
                    color,
                    orders: view.entries.slice(0, 3).map(e => e.objects[0].renderOrder),
                };
            })()`);
            const image = elevation > 0 ? "occlusion-front.png" : "occlusion-reversed.png";
            await screenshot(join(outDir, image), await evaluate("audit.clip()"));
            reversal.push({ ...obs, image });
        }
        const diffRGB = (a, b) => a.some((v, i) => v !== b[i]);
        const reversed = reversal[0].orders[0] < reversal[0].orders[1] && reversal[1].orders[0] > reversal[1].orders[1];

        const diffPatch = (a, b) => a.length === b.length && a.some((px, idx) => px.some((v, c) => v !== b[idx][c]));

        const blocker = await evaluate(`(() => {
            audit.choose(35);
            audit.select(1);
            const { view } = audit;
            view.render();
            // Sample 3x3 patch around mid-point of lower segment [0, 1] at z=0.005 (robust against 1px line rasterization)
            const occludedPatch = audit.patch(0, 0, 0.005, 1);
            const edge = view.entries.find(e => e.edge.label === "Nonmember blocker");
            for (const o of edge.objects) o.visible = false;
            const unoccludedPatch = audit.patch(0, 0, 0.005, 1);
            for (const o of edge.objects) o.visible = true;
            // Also check X-ray toggle
            const xrayEl = document.querySelector("#xray-toggle");
            xrayEl.checked = true;
            xrayEl.dispatchEvent(new Event("change"));
            view.render();
            const xrayPatch = audit.patch(0, 0, 0.005, 1);
            const xrayOrders = view.pillarSegments.map(s => s.renderOrder);
            xrayEl.checked = false;
            xrayEl.dispatchEvent(new Event("change"));
            view.render();
            const segOrders = view.pillarSegments.map(s => [s.userData.lowerHeight, s.userData.upperHeight, s.renderOrder]);
            const blockerOrder = edge.objects[0].renderOrder;
            return {
                occludedPatch,
                unoccludedPatch,
                xrayPatch,
                xrayOrders,
                segOrders,
                blockerOrder,
                depthWrite: edge.objects[0].material.depthWrite,
                segmentCount: view.pillarSegments.length,
            };
        })()`);
        await screenshot(join(outDir, "occlusion-pillar.png"), await evaluate("audit.clip()"));
        const opaqueSamples = reversal.every((s) => s.color[3] === 255);
        const pixelColorChanged = opaqueSamples && diffRGB(reversal[0].color, reversal[1].color);
        const seg0Order = blocker.segOrders[0]?.[2];
        const seg1Order = blocker.segOrders[1]?.[2];
        const naturalOcclusion =
            blocker.segmentCount === 2 &&
            seg0Order < blocker.blockerOrder &&
            seg1Order > blocker.blockerOrder &&
            diffPatch(blocker.occludedPatch, blocker.unoccludedPatch) &&
            diffPatch(blocker.occludedPatch, blocker.xrayPatch) &&
            blocker.xrayOrders.every((o) => o > blocker.blockerOrder);

        record(
            1,
            "Transparent faces sort back-to-front and segmented pillar is naturally occluded by front nonmember faces",
            reversed && pixelColorChanged && !initial.materialDepthWrites.some(Boolean) && naturalOcclusion,
            { reversal, blocker, faceSortingWorked: reversed, pixelColorChanged, naturalOcclusion },
            reversal.map((r) => r.image).concat("occlusion-pillar.png"),
        );

        // 2. Matrix order
        const transforms = await evaluate(`(() => {
            const { view } = audit;
            view.render();
            const world = new view.THREE.Vector3(...view.xy({ x: 4, y: -1.3 }), 0.01);
            const viaSeq = world.clone().applyMatrix4(view.camera.matrixWorldInverse).applyMatrix4(view.camera.projectionMatrix);
            const combined = new view.THREE.Matrix4().multiplyMatrices(view.camera.projectionMatrix, view.camera.matrixWorldInverse);
            const wrong = new view.THREE.Matrix4().multiplyMatrices(view.camera.matrixWorldInverse, view.camera.projectionMatrix);
            return {
                error: viaSeq.distanceTo(world.clone().applyMatrix4(combined)),
                reversedError: viaSeq.distanceTo(world.clone().applyMatrix4(wrong)),
            };
        })()`);
        record(2, "Projection matrix follows the view matrix", transforms.error < 1e-8 && transforms.reversedError > 0.001, transforms);

        // 3. Picking before and after camera rotation
        async function pickAtKnown() {
            const pt = await evaluate("audit.project(4, -1.3, 0.01)");
            await send("Input.dispatchMouseEvent", { type: "mousePressed", button: "left", clickCount: 1, ...pt });
            await send("Input.dispatchMouseEvent", { type: "mouseReleased", button: "left", clickCount: 1, ...pt });
            await evaluate("audit.frame()");
            return { pt, selected: await evaluate("audit.selection()") };
        }
        const picks = [await pickAtKnown()];
        await evaluate("audit.choose(75); audit.frame()");
        picks.push(await pickAtKnown());
        record(3, "Pointer selects the same known vertex before and after rotation", picks.every((p) => p.selected === 12), picks);

        // 4. Pivot XY-centered with Z offset
        const pivot = await evaluate(`(() => {
            const { view } = audit;
            view.render();
            const target = view.controls.target.clone();
            const expectedZ = view.data.maxHeight * __visnotesAudit.state().step / 2;
            const projected = target.clone().project(view.camera).toArray();
            return { projected, expectedZ, target: view.controls.target.toArray() };
        })()`);
        record(
            4,
            "Rotation keeps XY-centred pivot with Z offset",
            pivot.projected.slice(0, 2).every((v) => Math.abs(v) < 1e-8) && pivot.target[2] === pivot.expectedZ,
            pivot,
        );

        // 5. Reset view
        await evaluate(`document.querySelector("#reset-view").click(); audit.frame()`);
        const resetObs = await evaluate(`({
            position: audit.view.camera.position.toArray(),
            target: audit.view.controls.target.toArray(),
            zoom: audit.view.camera.zoom,
        })`);
        const close = (a, b) => a.every((v, i) => Math.abs(v - b[i]) < 1e-8);
        record(
            5,
            "Reset restores initial camera position, target and scale",
            close(resetObs.position, initial.position) && close(resetObs.target, initial.target) && resetObs.zoom === initial.zoom,
            resetObs,
        );

        // 6. Renderer init + Light theme default
        record(
            6,
            "Renderer initializes antialiasing, opaque light clear and a nonempty drawing buffer",
            initial.antialias &&
                initial.clearAlpha === 1 &&
                initial.clearRGB.every((v) => v >= 240) &&
                initial.theme === "light" &&
                initial.buffer.every((v) => v > 0),
            initial,
        );

        // 8. Unary and binary glyphs
        record(
            8,
            "Unary and binary edges both build one glyph",
            initial.degrees.some(([d]) => d === 1) &&
                initial.degrees.some(([d]) => d === 2) &&
                initial.degrees.every(([, n]) => n === 1),
            initial.degrees,
        );

        // 9, 10, 11. Selection dimming in BOTH fill & outline modes, Focus+Context filtering, zero-length pillar prevention, contact sockets
        const focusObs = await evaluate(`(() => {
            const setStyle = (style) => {
                const el = document.querySelector("#style-a");
                el.value = style;
                el.dispatchEvent(new Event("change"));
                const { view } = audit;
                const blockerEntry = view.entries.find(e => e.edge.label === "Nonmember blocker");
                return {
                    fill: blockerEntry.objects[0].material.opacity,
                    outline: blockerEntry.objects[1].material.opacity,
                    visible: blockerEntry.objects[1].visible,
                    pillarCount: view.highlight.children.filter(o => o.type === "Line").length,
                    dotCount: view.highlight.children.filter(o => o.type === "Mesh").length,
                    pointOpacity: view.levelPoints[0].mesh.material.opacity,
                };
            };
            document.querySelector("#clear-node").click();
            const clearedFill = setStyle("fill");
            const clearedOutline = setStyle("outline");

            audit.select(1);
            const selectedFill = setStyle("fill");
            const selectedOutline = setStyle("outline");
            const selectedFocus = setStyle("focus");
            // In focus mode, Nonmember blocker overlaps vertex 1's bounding box so remains context, while Pick me (edge 16 at x=4) is excluded!
            const farEdge = audit.view.entries.find(e => e.edge.label === "Pick me");
            const farHiddenInFocus = !farEdge.objects[0].visible;

            document.querySelector("#clear-node").click();
            const postClearOutline = setStyle("outline");

            audit.select(13);
            const duplicate = setStyle("outline");
            const uniqueLevelsForShared = audit.view.points.filter(p => p.node.id === 1).map(p => p.height).sort();
            document.querySelector("#clear-node").click();
            setStyle("fill");
            return {
                clearedFill,
                clearedOutline,
                selectedFill,
                selectedOutline,
                selectedFocus,
                farHiddenInFocus,
                postClearOutline,
                duplicate,
                uniqueLevelsForShared,
            };
        })()`);

        record(
            9,
            "Selection dims nonselected boundaries in both fill and outline modes and isolates 1-hop Focus+Context",
            focusObs.selectedFill.outline < focusObs.clearedFill.outline &&
                focusObs.selectedOutline.outline < focusObs.clearedOutline.outline &&
                focusObs.selectedOutline.pointOpacity < focusObs.clearedOutline.pointOpacity &&
                focusObs.selectedOutline.pillarCount === 2 &&
                focusObs.postClearOutline.pillarCount === 0 &&
                focusObs.farHiddenInFocus,
            focusObs,
        );
        record(10, "Repeated membership on one layer creates no zero-length pillar", focusObs.duplicate.pillarCount === 0, focusObs.duplicate);
        record(
            11,
            "Pillar contacts and point list contain one marker per occupied layer",
            focusObs.selectedOutline.dotCount === 2 &&
                JSON.stringify(focusObs.uniqueLevelsForShared) === "[0,2]" &&
                focusObs.duplicate.dotCount === 1,
            { levels: focusObs.uniqueLevelsForShared, focus: focusObs.selectedOutline, duplicate: focusObs.duplicate },
        );

        // 12. Dragging search control leaves camera unchanged
        const camBefore = await evaluate("audit.view.camera.position.toArray()");
        const qBox = await evaluate(`(() => { const r = document.querySelector("#node-query").getBoundingClientRect(); return { x: r.x + r.width / 2, y: r.y + r.height / 2 }; })()`);
        await send("Input.dispatchMouseEvent", { type: "mousePressed", button: "left", clickCount: 1, ...qBox });
        await send("Input.dispatchMouseEvent", { type: "mouseMoved", button: "left", buttons: 1, x: qBox.x + 20, y: qBox.y + 10 });
        await send("Input.dispatchMouseEvent", { type: "mouseReleased", button: "left", clickCount: 1, x: qBox.x + 20, y: qBox.y + 10 });
        const camAfter = await evaluate("audit.view.camera.position.toArray()");
        record(12, "Dragging a search control leaves camera position unchanged", close(camBefore, camAfter), { camBefore, camAfter });

        // 13. Orbit frames reuse triangulated geometry
        const tess = await evaluate(`(async () => {
            const { view } = audit;
            const sig = () => view.entries.flatMap(e => e.objects.map(o => o.geometry.uuid));
            const before = sig();
            let calls = 0;
            const orig = view.THREE.ShapeUtils.triangulateShape;
            view.THREE.ShapeUtils.triangulateShape = (...args) => { calls++; return orig(...args); };
            try {
                for (const a of [20, 35, 75, -35]) { audit.choose(a); await audit.frame(); }
            } finally {
                view.THREE.ShapeUtils.triangulateShape = orig;
            }
            return { calls, sameGeometry: JSON.stringify(before) === JSON.stringify(sig()), geometryCount: before.length };
        })()`);
        record(13, "Four orbit frames reuse precomputed triangulation and face geometry", tess.calls === 0 && tess.sameGeometry, tess);

        // 15. Orthographic equal widths
        const ortho = await evaluate(`(() => {
            audit.choose(35);
            const widthAt = (z) => Math.abs(audit.project(1.5, 1.1, z).x - audit.project(-1.5, -1.1, z).x);
            return { widths: [widthAt(0), widthAt(0.02)], orthographic: audit.view.camera.isOrthographicCamera };
        })()`);
        record(15, "Orthographic projection gives equal image widths at different depths", ortho.orthographic && Math.abs(ortho.widths[0] - ortho.widths[1]) < 1e-8, ortho);

        // 7 & 14. Dynamic switching + missing input recovery
        const loadObs = await evaluate(`(async () => {
            const { view } = audit;
            await __visnotesAudit.loadURL(view, "/missing-fixture.json");
            const error = document.querySelector("#status").textContent;
            const preserved = view.entries.length;
            await __visnotesAudit.loadURL(view, ${JSON.stringify(switchUrl)});
            const alternate = { entries: view.entries.length, nodeIds: [...view.data.nodes.keys()], status: document.querySelector("#status").textContent };
            await __visnotesAudit.loadURL(view, ${JSON.stringify(fixtureUrl)});
            return { error, preserved, alternate, restored: view.entries.length, status: document.querySelector("#status").textContent };
        })()`);
        record(7, "Two distinct inputs can be switched in the running viewer", loadObs.alternate.entries === 1 && JSON.stringify(loadObs.alternate.nodeIds) === "[20]" && loadObs.restored === 8, loadObs);
        record(14, "Missing input keeps the scene loaded and a later load recovers", loadObs.error.includes("404") && loadObs.preserved === 8 && loadObs.alternate.status === "" && loadObs.status === "", loadObs);

        // Extra check on UI select height & theme toggle (reported in summary)
        const uiExtras = await evaluate(`(() => {
            const themeSel = document.querySelector("#theme-mode");
            themeSel.value = "dark";
            themeSel.dispatchEvent(new Event("change"));
            const darkRaw = audit.view.renderer.getClearColor(new audit.view.THREE.Color());
            const darkClear = darkRaw.getHexString(audit.view.THREE.SRGBColorSpace);
            const darkC = darkRaw.clone().convertLinearToSRGB();
            const darkRGB = [Math.round(darkC.r * 255), Math.round(darkC.g * 255), Math.round(darkC.b * 255)];
            themeSel.value = "light";
            themeSel.dispatchEvent(new Event("change"));
            const lightRaw = audit.view.renderer.getClearColor(new audit.view.THREE.Color());
            const lightClear = lightRaw.getHexString(audit.view.THREE.SRGBColorSpace);
            const lightC = lightRaw.clone().convertLinearToSRGB();
            const lightRGB = [Math.round(lightC.r * 255), Math.round(lightC.g * 255), Math.round(lightC.b * 255)];
            return { selectHeights: ${JSON.stringify(initial.selectHeights)}, darkClear, darkRGB, lightClear, lightRGB };
        })()`);
        assert.ok(uiExtras.selectHeights.styleA < 48 && uiExtras.selectHeights.theme < 48, "Dropdown selects must not expand to 6.55rem");
        assert.ok(uiExtras.selectHeights.nodeResults > 80, "#node-results must remain multi-row");
        assert.ok(uiExtras.darkRGB.every((v) => v <= 45), `Dark clear RGB must be dark (got ${uiExtras.darkRGB})`);
        assert.ok(uiExtras.lightRGB.every((v) => v >= 240), `Light clear RGB must be light (got ${uiExtras.lightRGB})`);

        checks.sort((a, b) => a.number - b.number);
        const passed = checks.filter((c) => c.result === "pass").length;
        const chromeInfo = await send("Browser.getVersion");
        const report = {
            chrome: chromeInfo,
            fixture: fixtureUrl,
            passed,
            total: checks.length,
            uiExtras,
            checks,
        };
        await writeFile(join(outDir, "technical-audit.json"), JSON.stringify(report, null, 2) + "\n", "utf8");
        console.log(`Audit completed: ${passed}/${checks.length} PASS`);
        for (const c of checks) console.log(`  [${c.result.toUpperCase()}] #${c.number}: ${c.description}`);
        if (passed !== checks.length) process.exitCode = 1;
    }, { files });
}

runAudit().catch((err) => {
    console.error(err);
    process.exit(1);
});
