// Run: node --experimental-websocket experiments/visnotes_revision_01/render/technical_audit.mjs [output-dir]
// Role-based WebGL technical audit & WP6 regression suite for viewer_visnotes.html and viewer_visnotes.js.
import assert from "node:assert/strict";
import { spawn } from "node:child_process";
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
const outDir = resolve(process.argv[2] || join(here, "audit_output"));
const fixtureUrl = "/experiments/visnotes_revision_01/render/audit_fixture.json";
const switchUrl = "/audit-alternate.json";
const padFixtureUrl = "/audit-pad-fixture.json";
const secretFixtureUrl = "/private_clinical_hospital.json";
const dblpFFUrl = "/results/experiments/visnotes_final_bench_01/cases/dblp_tvcg_c2_repaired/greedy-input/deterministic/layout.json";
const dblpPropUrl = "/results/experiments/visnotes_final_bench_01/cases/dblp_tvcg_c2_repaired/proj35_4dir_w10/seed-0/layout.json";
const masutaPropUrl = "/results/experiments/visnotes_final_bench_01/cases/cleaned_masuta_separated_c2_repaired/proj35_4dir_w10/seed-0/layout.json";

const ALLOWED_ROLES = [
    "face_fill", "face_outline", "pillar_main", "pillar_sub", "pillar_halo",
    "socket", "node_sphere", "layer_plate", "layer_bracket", "footprint", "pierce-ring",
];

const mime = {
    html: "text/html; charset=utf-8",
    js: "text/javascript; charset=utf-8",
    mjs: "text/javascript; charset=utf-8",
    css: "text/css; charset=utf-8",
    json: "application/json; charset=utf-8",
};

const seam = "    const params = new URLSearchParams(window.location.search);";
const hooks = "Object.defineProperty(globalThis, '__visnotesAudit', { value: { views, state, resetView, loadURL, applyLanguage } });";

function findChrome() {
    const candidates = [
        process.env.CHROME_BIN,
        join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe"),
        join(process.env["ProgramFiles(x86)"] || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Microsoft/Edge/Application/msedge.exe"),
    ].filter(Boolean);
    for (const c of candidates) {
        if (existsSync(c)) return c;
    }
    throw new Error("Chrome or Edge executable not found. Set CHROME_BIN.");
}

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
    const chrome = findChrome();
    const tempRoot = await realpath(tmpdir());
    const profile = await mkdtemp(join(tempRoot, "visnotes-audit-"));
    let child, socket;
    const networkRequests = [];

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
            if (msg.method === "Network.requestWillBeSent" && msg.params?.request?.url) {
                networkRequests.push(msg.params.request.url);
            }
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
        await send("Network.enable");
        await send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });
        return await action({ base, send, evaluate, wait, screenshot, networkRequests });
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

    const padFixture = {
        nodes: [
            { id: 1, x: 0, y: 0, label: "FocusHub" },
            { id: 2, x: 1, y: 0 },
            { id: 3, x: 0, y: 1 },
            { id: 100, x: -5, y: -5 },
            { id: 101, x: 5, y: 5 },
            { id: 10, x: 1.19, y: 0.2 },
            { id: 11, x: 1.40, y: 0.2 },
            { id: 12, x: 1.19, y: 0.6 },
            { id: 20, x: 1.21, y: 0.2 },
            { id: 21, x: 1.45, y: 0.2 },
            { id: 22, x: 1.21, y: 0.6 },
        ],
        hyperedges: [
            { id: 1, label: "DirectEdge", nodes: [1, 2, 3], layer: 0 },
            { id: 2, label: "InsidePad019", nodes: [10, 11, 12], layer: 1 },
            { id: 3, label: "OutsidePad021", nodes: [20, 21, 22], layer: 2 },
        ],
    };
    const secretFixture = {
        nodes: [
            { id: 1, x: 0, y: 0, label: "SecretPatientAlpha" },
            { id: 2, x: 1, y: 0, label: "悪性黒色腫サンプル" },
            { id: 3, x: 0, y: 1, label: "OtherSensitiveTerm" },
        ],
        hyperedges: [
            { id: 10, label: "ClinicalEdgeSecret", nodes: [1, 2, 3], layer: 0 },
            { id: 11, label: "悪性黒色腫サンプル_辺", nodes: [1, 2], layer: 1 },
        ],
    };

    const files = new Map([
        ["/viewer_visnotes.js", () => viewerJs.replace(seam, `    ${hooks}\n${seam}`)],
        [switchUrl, () => JSON.stringify({ nodes: [{ id: 20, x: 0, y: 0 }], hyperedges: [{ id: 30, nodes: [20], layer: 0 }] })],
        [padFixtureUrl, () => JSON.stringify(padFixture)],
        [secretFixtureUrl, () => JSON.stringify(secretFixture)],
    ]);

    return withBrowser(async ({ base, send, evaluate, wait, screenshot, networkRequests }) => {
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
            viewB: __visnotesAudit.views[1],
            allowedRoles: new Set(${JSON.stringify(ALLOWED_ROLES)}),
            frame: () => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r))),
            select(id) {
                const control = document.querySelector("#node-results");
                const opt = [...control.options].find(o => JSON.parse(o.value)[0] === id);
                if (!opt) throw Error("Vertex not found: " + id);
                control.value = opt.value;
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
            roleAudit(v = this.view) {
                const invalid = [];
                const counts = {};
                for (const grp of [v.objects, v.highlight, v.cues]) {
                    grp.traverse(obj => {
                        if (obj.isGroup || obj.isScene || obj.isLight) return;
                        const role = obj.userData?.role;
                        if (!this.allowedRoles.has(role)) invalid.push({ type: obj.type, role });
                        else counts[role] = (counts[role] || 0) + 1;
                    });
                }
                return { invalid, counts };
            },
            collectDomStrings() {
                const strings = [document.title];
                const walk = (el) => {
                    if (!el) return;
                    for (const attr of ["aria-label", "title", "placeholder"]) {
                        const v = el.getAttribute?.(attr);
                        if (v) strings.push(v);
                    }
                    if (el.tagName === "OPTION" && el.textContent) strings.push(el.textContent);
                    for (const n of el.childNodes) {
                        if (n.nodeType === 3 && n.textContent.trim()) strings.push(n.textContent.trim());
                        else if (n.nodeType === 1 && n.tagName !== "SCRIPT" && n.tagName !== "STYLE") walk(n);
                    }
                };
                walk(document.body);
                return strings;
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
                lang: document.querySelector("#lang-mode").getBoundingClientRect().height,
                framing: document.querySelector("#framing-mode").getBoundingClientRect().height,
                nodeResults: document.querySelector("#node-results").getBoundingClientRect().height,
            };
            const lights = view.scene.children.filter(c => c.isLight).map(c => c.type);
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
                degrees: view.entries.filter(e => e.edge.members.length < 3).map(e => [e.edge.members.length, e.objects.length, e.objects[0].userData.role]),
                translucentDepthWrites: view.entries.flatMap(e => e.objects).map(o => o.material.depthWrite),
                idleRoleAudit: audit.roleAudit(),
                lights,
                selectHeights,
                theme: document.documentElement.getAttribute("data-theme"),
                cuesVisible: view.cues.visible,
            };
        })()`);

        // 1. Role-based face sorting + segmented cylinder pillar natural occlusion vs X-ray + opaque slab depthWrite
        const reversal = [];
        for (const elevation of [35, -35]) {
            const obs = await evaluate(`(() => {
                audit.choose(${elevation});
                const { view } = audit;
                const color = audit.pixel(1, -0.8, view.heightToZ(1));
                return {
                    elevation: ${elevation},
                    color,
                    orders: view.entries.slice(0, 3).map(e => e.objects.find(o => o.userData.role === "face_fill").renderOrder),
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
            const midZ = view.heightToZ(0.5);
            const occludedPatch = audit.patch(0, 0, midZ, 1);
            const edge = view.entries.find(e => e.edge.label === "Nonmember blocker");
            for (const o of edge.objects) o.visible = false;
            const unoccludedPatch = audit.patch(0, 0, midZ, 1);
            for (const o of edge.objects) o.visible = true;
            const xrayEl = document.querySelector("#xray-toggle");
            xrayEl.checked = true;
            xrayEl.dispatchEvent(new Event("change"));
            view.render();
            const xrayPatch = audit.patch(0, 0, midZ, 1);
            const xrayMainPillars = view.highlight.children.filter(o => o.userData.role === "pillar_main");
            const xrayOrders = xrayMainPillars.map(s => s.renderOrder);
            xrayEl.checked = false;
            xrayEl.dispatchEvent(new Event("change"));
            view.render();
            const mainPillars = view.highlight.children.filter(o => o.userData.role === "pillar_main");
            const haloPillars = view.highlight.children.filter(o => o.userData.role === "pillar_halo");
            const segOrders = mainPillars.map(s => [s.userData.lowerHeight, s.userData.upperHeight, s.renderOrder, s.geometry.type]);
            const blockerFill = edge.objects.find(o => o.userData.role === "face_fill");
            const selectedRoleAudit = audit.roleAudit();

            // Check opaque slab toggle on polygon vertex 2
            audit.select(2);
            const opaqueEl = document.querySelector("#opaque-toggle");
            const transSlabDw = view.entries.find(e => e.edge.id === 10).objects.find(o => o.userData.role === "face_fill").material.depthWrite;
            opaqueEl.checked = true;
            opaqueEl.dispatchEvent(new Event("change"));
            const opaqueSlabObj = view.entries.find(e => e.edge.id === 10).objects.find(o => o.userData.role === "face_fill");
            const opaqueSlabInfo = { depthWrite: opaqueSlabObj.material.depthWrite, opacity: opaqueSlabObj.material.opacity, geom: opaqueSlabObj.geometry.type, mat: opaqueSlabObj.material.type };
            opaqueEl.checked = false;
            opaqueEl.dispatchEvent(new Event("change"));
            audit.select(1);
            view.render();

            return {
                occludedPatch,
                unoccludedPatch,
                xrayPatch,
                xrayOrders,
                segOrders,
                haloCount: haloPillars.length,
                blockerOrder: blockerFill.renderOrder,
                blockerDepthWrite: blockerFill.material.depthWrite,
                segmentCount: mainPillars.length,
                selectedRoleAudit,
                transSlabDw,
                opaqueSlabInfo,
            };
        })()`);
        await screenshot(join(outDir, "occlusion-pillar.png"), await evaluate("audit.clip()"));
        const opaqueSamples = reversal.every((s) => s.color[3] === 255);
        const pixelColorChanged = opaqueSamples && diffRGB(reversal[0].color, reversal[1].color);
        const seg0Order = blocker.segOrders[0]?.[2];
        const seg1Order = blocker.segOrders[1]?.[2];
        const naturalOcclusion =
            blocker.segmentCount === 2 &&
            blocker.haloCount === 2 &&
            blocker.segOrders.every((s) => s[3] === "CylinderGeometry") &&
            seg0Order < blocker.blockerOrder &&
            seg1Order > blocker.blockerOrder &&
            diffPatch(blocker.occludedPatch, blocker.unoccludedPatch) &&
            diffPatch(blocker.occludedPatch, blocker.xrayPatch) &&
            blocker.xrayOrders.every((o) => o > blocker.blockerOrder) &&
            blocker.transSlabDw === false &&
            blocker.opaqueSlabInfo.depthWrite === true &&
            blocker.opaqueSlabInfo.geom === "ExtrudeGeometry" &&
            blocker.opaqueSlabInfo.mat === "MeshStandardMaterial" &&
            blocker.selectedRoleAudit.invalid.length === 0;

        record(
            1,
            "Role-based transparent face sorting, cylinder pillar natural occlusion vs X-ray, and ExtrudeGeometry opaque slab",
            reversed && pixelColorChanged && !initial.translucentDepthWrites.some(Boolean) && naturalOcclusion,
            { reversal, blocker, faceSortingWorked: reversed, pixelColorChanged, naturalOcclusion },
            reversal.map((r) => r.image).concat("occlusion-pillar.png"),
        );

        // 2. Matrix order
        const transforms = await evaluate(`(() => {
            const { view } = audit;
            view.render();
            const world = new view.THREE.Vector3(...view.xy({ x: 4, y: -1.3 }), view.heightToZ(1));
            const viaSeq = world.clone().applyMatrix4(view.camera.matrixWorldInverse).applyMatrix4(view.camera.projectionMatrix);
            const combined = new view.THREE.Matrix4().multiplyMatrices(view.camera.projectionMatrix, view.camera.matrixWorldInverse);
            const wrong = new view.THREE.Matrix4().multiplyMatrices(view.camera.matrixWorldInverse, view.camera.projectionMatrix);
            return {
                error: viaSeq.distanceTo(world.clone().applyMatrix4(combined)),
                reversedError: viaSeq.distanceTo(world.clone().applyMatrix4(wrong)),
            };
        })()`);
        record(2, "Projection matrix follows the view matrix", transforms.error < 1e-8 && transforms.reversedError > 0.001, transforms);

        // 3. Picking before and after camera rotation (adaptive Z)
        async function pickAtKnown() {
            const pt = await evaluate("audit.project(4, -1.3, audit.view.heightToZ(1))");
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
            const expectedZ = view.heightToZ(view.data.maxHeight) / 2;
            const projected = target.clone().project(view.camera).toArray();
            return { projected, expectedZ, target: view.controls.target.toArray() };
        })()`);
        record(
            4,
            "Rotation keeps XY-centred pivot with Z offset",
            pivot.projected.slice(0, 2).every((v) => Math.abs(v) < 1e-8) && Math.abs(pivot.target[2] - pivot.expectedZ) < 1e-8,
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

        // 6. Renderer init + Light theme default + 3-point academic lighting + 100% role coverage
        record(
            6,
            "Renderer initializes antialiasing, light theme, 3-point lighting, and 100% userData.role coverage",
            initial.antialias &&
                initial.clearAlpha === 1 &&
                initial.clearRGB.every((v) => v >= 240) &&
                initial.theme === "light" &&
                initial.buffer.every((v) => v > 0) &&
                initial.lights.includes("HemisphereLight") &&
                initial.lights.filter((l) => l === "DirectionalLight").length >= 2 &&
                initial.idleRoleAudit.invalid.length === 0,
            initial,
        );

        // 8. Unary and binary glyphs (role-based)
        record(
            8,
            "Unary and binary edges each build one face_outline glyph",
            initial.degrees.some(([d]) => d === 1) &&
                initial.degrees.some(([d]) => d === 2) &&
                initial.degrees.every(([, n, role]) => n === 1 && role === "face_outline"),
            initial.degrees,
        );

        // 9, 10, 11. Role-based selection dimming, Focus+Context, zero-length pillar prevention, primary sockets & InstancedMesh spheres
        const focusObs = await evaluate(`(() => {
            const setStyle = (style) => {
                const el = document.querySelector("#style-a");
                el.value = style;
                el.dispatchEvent(new Event("change"));
                const { view } = audit;
                const blockerEntry = view.entries.find(e => e.edge.label === "Nonmember blocker");
                const fillObj = blockerEntry.objects.find(o => o.userData.role === "face_fill");
                const outObj = blockerEntry.objects.find(o => o.userData.role === "face_outline");
                return {
                    fill: fillObj.material.opacity,
                    outline: outObj.material.opacity,
                    visible: outObj.visible,
                    mainPillarCount: view.highlight.children.filter(o => o.userData.role === "pillar_main").length,
                    haloPillarCount: view.highlight.children.filter(o => o.userData.role === "pillar_halo").length,
                    primarySocketCount: view.highlight.children.filter(o => o.userData.role === "socket" && o.userData.isPrimarySocket).length,
                    instancedSphereCount: view.highlight.children.filter(o => o.userData.role === "node_sphere" && o.isInstancedMesh).length,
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
            "Role-based selection dims nonselected boundaries in fill & outline modes and isolates 1-hop Focus+Context",
            focusObs.selectedFill.outline < focusObs.clearedFill.outline &&
                focusObs.selectedOutline.outline < focusObs.clearedOutline.outline &&
                focusObs.selectedOutline.pointOpacity < focusObs.clearedOutline.pointOpacity &&
                focusObs.selectedOutline.mainPillarCount === 2 &&
                focusObs.selectedOutline.haloPillarCount === 2 &&
                focusObs.selectedOutline.instancedSphereCount === 1 &&
                focusObs.postClearOutline.mainPillarCount === 0 &&
                focusObs.farHiddenInFocus,
            focusObs,
        );
        record(10, "Repeated membership on one layer creates no zero-length pillar_main", focusObs.duplicate.mainPillarCount === 0, focusObs.duplicate);
        record(
            11,
            "Primary contact sockets and point list contain one marker per occupied layer",
            focusObs.selectedOutline.primarySocketCount === 2 &&
                JSON.stringify(focusObs.uniqueLevelsForShared) === "[0,2]" &&
                focusObs.duplicate.primarySocketCount === 1,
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

        // 13. Orbit frames reuse precomputed geometry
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
            return { widths: [widthAt(0), widthAt(audit.view.heightToZ(2))], orthographic: audit.view.camera.isOrthographicCamera };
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

        // 16. Regression (1): A/B identical edge-ID 100% color consistency across layer changes
        const abColors = await evaluate(`(async () => {
            await Promise.all([
                __visnotesAudit.loadURL(audit.view, ${JSON.stringify(dblpFFUrl)}),
                __visnotesAudit.loadURL(audit.viewB, ${JSON.stringify(dblpPropUrl)}),
            ]);
            audit.select(68);
            const selA = document.querySelector("#style-a");
            const selB = document.querySelector("#style-b");
            selA.value = "focus"; selB.value = "focus";
            selA.dispatchEvent(new Event("change"));
            await audit.frame();
            const mapColors = (v) => {
                const out = {};
                for (const [edge, col] of v.focusColors.entries()) {
                    const entry = v.entries.find(e => e.edge === edge);
                    out[edge.id] = {
                        hex: col.getHexString(v.THREE.SRGBColorSpace),
                        layer: edge.level,
                        objs: entry.objects.map(o => [o.userData.role, o.material.color.getHexString(v.THREE.SRGBColorSpace)]),
                    };
                }
                return out;
            };
            const a = mapColors(audit.view);
            const b = mapColors(audit.viewB);
            const roleA = audit.roleAudit(audit.view);
            const roleB = audit.roleAudit(audit.viewB);
            document.querySelector("#remove-b").click();
            await audit.frame();
            const ids = Object.keys(a);
            let matches = 0, layerChanged = 0;
            for (const id of ids) {
                if (b[id] && a[id].hex === b[id].hex && JSON.stringify(a[id].objs) === JSON.stringify(b[id].objs)) matches++;
                if (b[id] && a[id].layer !== b[id].layer) layerChanged++;
            }
            return { total: ids.length, matches, layerChanged, invalidRoles: roleA.invalid.length + roleB.invalid.length };
        })()`);
        record(
            16,
            "A/B comparison keeps 100% identical edge-ID colors across layer permutations",
            abColors.total === 7 && abColors.matches === abColors.total && abColors.layerChanged > 0 && abColors.invalidRoles === 0,
            abColors,
        );

        // 17. Regression (2): Adaptive Z-scale non-overlapping sockets & high-K frame thinning
        const adaptiveZ = await evaluate(`(async () => {
            await __visnotesAudit.loadURL(audit.view, ${JSON.stringify(masutaPropUrl)});
            const idleFrames = audit.view.layerFrames.length;
            audit.select(90);
            audit.view.render();
            const socks = audit.view.highlight.children
                .filter(o => o.userData.role === "socket" && o.userData.isPrimarySocket)
                .sort((a, b) => a.position.z - b.position.z);
            const outerR = 0.0084 * socks[0].scale.x;
            const sin35 = Math.sin(35 * Math.PI / 180);
            const cos35 = Math.cos(35 * Math.PI / 180);
            let minDz = Infinity, any3DOverlap = false, anyProjOverlap = false;
            for (let i = 1; i < socks.length; i++) {
                const dz = socks[i].position.z - socks[i - 1].position.z;
                minDz = Math.min(minDz, dz);
                if (2 * outerR >= dz) any3DOverlap = true;
                if (2 * outerR * sin35 >= dz * cos35) anyProjOverlap = true;
            }
            return { idleFrames, socketCount: socks.length, outerR, minDz, any3DOverlap, anyProjOverlap };
        })()`);
        record(
            17,
            "Adaptive Z-scale keeps high-K contact sockets non-overlapping with minimum spacing and thins idle frames",
            adaptiveZ.idleFrames === 0 && adaptiveZ.socketCount >= 2 && adaptiveZ.minDz >= 0.0159 && !adaptiveZ.any3DOverlap && !adaptiveZ.anyProjOverlap,
            adaptiveZ,
        );

        // 18. Regression (3): 1-hop padding 0.02 unified boundary test
        const padObs = await evaluate(`(async () => {
            await __visnotesAudit.loadURL(audit.view, ${JSON.stringify(padFixtureUrl)});
            audit.select(1);
            const selA = document.querySelector("#style-a");
            selA.value = "focus";
            selA.dispatchEvent(new Event("change"));
            await audit.frame();
            const inside = audit.view.entries.find(e => e.edge.label === "InsidePad019").objects[0].visible;
            const outside = audit.view.entries.find(e => e.edge.label === "OutsidePad021").objects[0].visible;
            return { insidePad019Visible: inside, outsidePad021Visible: outside };
        })()`);
        record(
            18,
            "1-hop Focus+Context boundary enforces unified pad=0.02",
            padObs.insidePad019Visible === true && padObs.outsidePad021Visible === false,
            padObs,
        );

        // 19. Regression (4): ?lang=en zero untranslated Japanese characters in real DOM
        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${fixtureUrl}&lang=en&vertex=1&style=focus` });
        await wait(async () => evaluate(`globalThis.__visnotesAudit?.views[0].entries.length === 8 && !globalThis.__visnotesAudit?.views[0].loading`), "lang=en viewer ready");
        const langEnObs = await evaluate(`(async () => {
            await __visnotesAudit.loadURL(__visnotesAudit.views[0], "/missing-en-audit.json");
            const strings = [document.title];
            const walk = (el) => {
                if (!el) return;
                for (const attr of ["aria-label", "title", "placeholder"]) {
                    const v = el.getAttribute?.(attr);
                    if (v) strings.push(v);
                }
                if (el.tagName === "OPTION" && el.textContent) strings.push(el.textContent);
                for (const n of el.childNodes) {
                    if (n.nodeType === 3 && n.textContent.trim()) strings.push(n.textContent.trim());
                    else if (n.nodeType === 1 && n.tagName !== "SCRIPT" && n.tagName !== "STYLE") walk(n);
                }
            };
            walk(document.body);
            const jpRe = /[\\u3040-\\u30ff\\u3400-\\u4dbf\\u4e00-\\u9fff\\uff00-\\uffef]/;
            const leaks = strings.filter(s => jpRe.test(s));
            return { langAttr: document.documentElement.getAttribute("lang"), stringCount: strings.length, leaks };
        })()`);
        record(
            19,
            "?lang=en has zero untranslated Japanese characters across DOM text, options, and attributes",
            langEnObs.langAttr === "en" && langEnObs.leaks.length === 0,
            langEnObs,
        );

        // 20. Regression (5): ?anonymize=1 zero original vocabulary leakage in real DOM
        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${secretFixtureUrl}&anonymize=1&lang=en&vertex=1` });
        await wait(async () => evaluate(`globalThis.__visnotesAudit?.views[0].entries.length === 2 && !globalThis.__visnotesAudit?.views[0].loading`), "anonymize=1 viewer ready");
        const anonObs = await evaluate(`(() => {
            const strings = [document.title];
            const walk = (el) => {
                if (!el) return;
                for (const attr of ["aria-label", "title", "placeholder"]) {
                    const v = el.getAttribute?.(attr);
                    if (v) strings.push(v);
                }
                if (el.tagName === "OPTION" && el.textContent) strings.push(el.textContent);
                for (const n of el.childNodes) {
                    if (n.nodeType === 3 && n.textContent.trim()) strings.push(n.textContent.trim());
                    else if (n.nodeType === 1 && n.tagName !== "SCRIPT" && n.tagName !== "STYLE") walk(n);
                }
            };
            walk(document.body);
            const joined = strings.join("\\n");
            const forbidden = ["SecretPatientAlpha", "悪性黒色腫サンプル", "OtherSensitiveTerm", "ClinicalEdgeSecret", "private_clinical_hospital"];
            const leaked = forbidden.filter(tok => joined.includes(tok));
            return {
                leaked,
                hasV1: joined.includes("V_1"),
                hasE10: joined.includes("E_10"),
                datasetText: document.querySelector("#pane-a .dataset")?.textContent || "",
            };
        })()`);
        record(
            20,
            "?anonymize=1 leaks zero original vertex/edge labels or raw filenames",
            anonObs.leaked.length === 0 && anonObs.hasV1 && anonObs.hasE10 && !anonObs.datasetText.includes("private_clinical"),
            anonObs,
        );

        // 22. Regression (7): ?framing=core focuses on 5-95% core with scaled Z and valid roles
        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${masutaPropUrl}&anonymize=1&lang=en&framing=core` });
        await wait(async () => evaluate(`globalThis.__visnotesAudit?.views[0].entries.length > 300 && !globalThis.__visnotesAudit?.views[0].loading`), "framing=core viewer ready");
        const coreObs = await evaluate(`(() => {
            const view = __visnotesAudit.views[0];
            const st = __visnotesAudit.state();
            const coreZoom = view.camera.zoom;
            const coreStep = st.step;
            const coreTarget = view.controls.target.toArray();
            const invalidRoles = [];
            const allowed = new Set(${JSON.stringify(ALLOWED_ROLES)});
            for (const grp of [view.objects, view.highlight, view.cues]) {
                grp.traverse(obj => {
                    if (obj.isGroup || obj.isScene || obj.isLight) return;
                    if (!allowed.has(obj.userData?.role)) invalidRoles.push({ type: obj.type, role: obj.userData?.role });
                });
            }
            const sel = document.querySelector("#framing-mode");
            sel.value = "full";
            sel.dispatchEvent(new Event("change"));
            const fullZoom = view.camera.zoom;
            const fullStep = __visnotesAudit.state().step;
            return { framing: st.framing, coreZoom, coreStep, coreTarget, fullZoom, fullStep, invalidRoles };
        })()`);
        record(
            22,
            "?framing=core zooms onto dense core with proportional adaptive Z and full backward compatibility",
            coreObs.framing === "core" &&
                coreObs.coreZoom > 1.2 &&
                coreObs.coreStep < coreObs.fullStep &&
                coreObs.fullZoom === 1 &&
                coreObs.invalidRoles.length === 0,
            coreObs,
        );

        // 23. Regression (8): ?pierce=1 piercing warning rings (role="pierce-ring", FF > 0 vs 4-Dir == 0)
        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${dblpFFUrl}&b=${dblpPropUrl}&style=focus&vertex=68&focuszoom=1&pierce=1&lang=en` });
        await wait(async () => evaluate(`globalThis.__visnotesAudit?.views[0].entries.length > 300 && globalThis.__visnotesAudit?.views[1].entries.length > 300 && !globalThis.__visnotesAudit?.views[0].loading && !globalThis.__visnotesAudit?.views[1].loading`), "pierce=1 viewer ready");
        const pierceObs = await evaluate(`(() => {
            const vA = __visnotesAudit.views[0];
            const vB = __visnotesAudit.views[1];
            vA.render();
            vB.render();
            const allowed = new Set(${JSON.stringify(ALLOWED_ROLES)});
            const checkRoles = (v) => {
                const bad = [];
                for (const grp of [v.objects, v.highlight, v.cues]) {
                    grp.traverse(obj => {
                        if (obj.isGroup || obj.isScene || obj.isLight) return;
                        if (!allowed.has(obj.userData?.role)) bad.push({ type: obj.type, role: obj.userData?.role });
                    });
                }
                return bad;
            };
            const ffPrimary = vA.highlight.children.filter(o => o.userData.role === "pierce-ring" && o.userData.isPiercePrimary).length;
            const ffHalo = vA.highlight.children.filter(o => o.userData.role === "pierce-ring" && o.userData.isPierceHalo).length;
            const propRings = vB.highlight.children.filter(o => o.userData.role === "pierce-ring").length;
            const badRoles = [...checkRoles(vA), ...checkRoles(vB)];
            const stBefore = __visnotesAudit.state().pierce;
            const toggle = document.querySelector("#pierce-toggle");
            const checkedBefore = Boolean(toggle?.checked);
            toggle.checked = false;
            toggle.dispatchEvent(new Event("change"));
            vA.render();
            const afterToggleOff = vA.highlight.children.filter(o => o.userData.role === "pierce-ring").length;
            return { stBefore, checkedBefore, ffPrimary, ffHalo, propRings, afterToggleOff, badRoles };
        })()`);
        record(
            23,
            "?pierce=1 renders pierce-ring warning markers on First-fit penetrations and 0 on 4-Dir with valid roles",
            pierceObs.stBefore === true &&
                pierceObs.checkedBefore === true &&
                pierceObs.ffPrimary >= 1 &&
                pierceObs.ffHalo === pierceObs.ffPrimary &&
                pierceObs.propRings === 0 &&
                pierceObs.afterToggleOff === 0 &&
                pierceObs.badRoles.length === 0,
            pierceObs,
        );

        // 24. Regression (9): ?zghost=1 keeps out-of-slice layers as ultra-faint ghosts (~0.03) and emphasizes active band
        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${fixtureUrl}&low=1&high=1&zghost=1&lang=en` });
        await wait(async () => evaluate(`globalThis.__visnotesAudit?.views[0].entries.length === 8 && !globalThis.__visnotesAudit?.views[0].loading`), "zghost=1 viewer ready");
        const zghostObs = await evaluate(`(() => {
            const view = __visnotesAudit.views[0];
            view.render();
            const st = __visnotesAudit.state();
            const allowed = new Set(${JSON.stringify(ALLOWED_ROLES)});
            const badRoles = [];
            for (const grp of [view.objects, view.highlight, view.cues]) {
                grp.traverse(obj => {
                    if (obj.isGroup || obj.isScene || obj.isLight) return;
                    if (!allowed.has(obj.userData?.role)) badRoles.push({ type: obj.type, role: obj.userData?.role });
                });
            }
            const outEntry = view.entries.find(e => e.edge.id === 10);
            const inEntry = view.entries.find(e => e.edge.id === 12);
            const ghostFill = outEntry.objects.find(o => o.userData.role === "face_fill");
            const ghostOutline = outEntry.objects.find(o => o.userData.role === "face_outline");
            const activeFill = inEntry.objects.find(o => o.userData.role === "face_fill");
            const ghostSnapshot = {
                visible: ghostFill.visible,
                isGhost: Boolean(ghostFill.userData.isGhost),
                fillOpacity: ghostFill.material.opacity,
                outlineOpacity: ghostOutline.material.opacity,
            };
            const activeSnapshot = {
                visible: activeFill.visible,
                isGhost: Boolean(activeFill.userData.isGhost),
                fillOpacity: activeFill.material.opacity,
            };
            const toggle = document.querySelector("#zghost-toggle");
            const checkedBefore = Boolean(toggle?.checked);
            toggle.checked = false;
            toggle.dispatchEvent(new Event("change"));
            view.render();
            const hiddenAfterOff = !outEntry.objects[0].visible;
            return { zghost: st.zghost, checkedBefore, ghostSnapshot, activeSnapshot, hiddenAfterOff, badRoles };
        })()`);
        record(
            24,
            "?zghost=1 retains out-of-slice layers as ultra-faint ghosts (opacity ~0.03) and emphasizes active Z band",
            zghostObs.zghost === true &&
                zghostObs.checkedBefore === true &&
                zghostObs.ghostSnapshot.visible === true &&
                zghostObs.ghostSnapshot.isGhost === true &&
                zghostObs.ghostSnapshot.fillOpacity > 0 &&
                zghostObs.ghostSnapshot.fillOpacity <= 0.035 &&
                zghostObs.ghostSnapshot.outlineOpacity > 0 &&
                zghostObs.ghostSnapshot.outlineOpacity <= 0.065 &&
                zghostObs.activeSnapshot.visible === true &&
                zghostObs.activeSnapshot.isGhost === false &&
                zghostObs.activeSnapshot.fillOpacity >= 0.35 &&
                zghostObs.hiddenAfterOff === true &&
                zghostObs.badRoles.length === 0,
            zghostObs,
        );

        // 21. Regression (6): Zero external network requests across entire browser session
        const externalRequests = networkRequests.filter(
            (u) => !u.startsWith(base) && !u.startsWith("data:") && !u.startsWith("blob:") && !u.startsWith("about:"),
        );
        record(
            21,
            "Zero external network requests (100% offline operation)",
            externalRequests.length === 0 && networkRequests.length > 0,
            { totalRequests: networkRequests.length, externalRequests },
        );

        // UI extras check
        assert.ok(initial.selectHeights.styleA < 48 && initial.selectHeights.theme < 48 && initial.selectHeights.lang < 48 && initial.selectHeights.framing < 48, "Dropdown selects must not expand to 6.55rem");
        assert.ok(initial.selectHeights.nodeResults > 80, "#node-results must remain multi-row");

        checks.sort((a, b) => a.number - b.number);
        const passed = checks.filter((c) => c.result === "pass").length;
        const chromeInfo = await send("Browser.getVersion");
        const report = {
            chrome: chromeInfo,
            fixture: fixtureUrl,
            passed,
            total: checks.length,
            selectHeights: initial.selectHeights,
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
