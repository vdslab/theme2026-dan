import { readFile, writeFile } from "node:fs/promises";
import { join } from "node:path";
import { root, withBrowser } from "./browser.mjs";

const basePath = "/experiments/visnotes_agenda_c_01";
const fixture = basePath + "/audit_fixture.json";
const switchFixture = "/audit-alternate.json";
const hooks = `Object.defineProperty(globalThis, "__visnotesAudit", { value: { views, state, resetView, loadURL } });`;
const seam = "    const params = new URLSearchParams(window.location.search);";

export async function auditBrowser(output) {
    const source = await readFile(join(root, "viewer_visnotes.js"), "utf8");
    if (source.split(seam).length !== 2) throw Error("Viewer audit seam was not found exactly once.");
    const files = new Map([
        ["/viewer_visnotes.js", () => source.replace(seam, `    ${hooks}\n${seam}`)],
        [switchFixture, () => JSON.stringify({ nodes: [{id: 20, x: 0, y: 0}], hyperedges: [{ id: 30, nodes: [20], layer: 0 }] })],
    ]);
    return withBrowser(async browser => {
        const { base, send, evaluate, wait, screenshot } = browser;
        const checks = [];
        function check(number, description, pass, observed, evidence = "technical-audit.json") {
            checks.push({ number, description, result: pass ? "pass" : "fail", observed, evidence });
        }
        await send("Page.navigate", { url: `${base}/viewer_visnotes.html?a=${fixture}` });
        await wait(async () => {
            const status = await evaluate(`({ error: document.querySelector("#status")?.classList.contains("error"),
                message: document.querySelector("#status")?.textContent, ready: globalThis.__visnotesAudit?.views[0].entries.length === 8 })`);
            if (status.error) throw Error(status.message);
            return status.ready;
        });
        await evaluate(`void (globalThis.audit = {
            view: __visnotesAudit.views[0],
            frame: () => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r))),
            select(id) {
                const control = document.querySelector("#node-results");
                control.value = [...control.options].find(option => JSON.parse(option.value)[0] === id).value;
                control.dispatchEvent(new Event("change"));
            },
            choose(angle) {
                const {view} = this;
                const azimuth = Math.PI / 4;
                const lift = angle * Math.PI / 180;
                view.camera.position.copy(view.controls.target).add(new view.THREE.Vector3(
                    2 * Math.cos(azimuth) * Math.cos(lift), 2 * Math.sin(azimuth) * Math.cos(lift), 2 * Math.sin(lift)));
                view.controls.update();
            },
            project(x, y, z = 0) {
                const {view} = this;
                const vector = new view.THREE.Vector3(...view.xy({x,y}), z).project(view.camera);
                const rect = view.renderer.domElement.getBoundingClientRect();
                return {x: rect.x + (vector.x + 1) * rect.width / 2, y: rect.y + (1 - vector.y) * rect.height / 2};
            },
            clip() {
                const { x, y, width, height } = this.view.renderer.domElement.getBoundingClientRect();
                return {x: Math.ceil(x), y: Math.ceil(y), width: Math.floor(width) - 1, height: Math.floor(height) - 1};
            },
            pixel(x, y, z) {
                const {view} = this;
                view.render();
                const screen = this.project(x,y,z);
                const rect = view.renderer.domElement.getBoundingClientRect();
                const gl = view.renderer.getContext();
                const w = gl.drawingBufferWidth, h = gl.drawingBufferHeight;
                const u = Math.floor((screen.x - rect.x) * w / rect.width);
                const v = h - Math.floor((screen.y - rect.y) * h / rect.height) - 1;
                if (u < 0 || u >= w || v < 0 || v >= h) throw Error("Fixture pixel outside the drawing buffer.");
                const target = new view.THREE.WebGLRenderTarget(w, h);
                const previous = view.renderer.getRenderTarget();
                const out = new Uint8Array(4);
                try {
                    view.renderer.setRenderTarget(target);
                    view.renderer.render(view.scene, view.camera);
                    view.renderer.readRenderTargetPixels(target, u, v, 1, 1, out);
                } finally {
                    view.renderer.setRenderTarget(previous);
                    target.dispose();
                }
                return [...out];
            },
            selection() {
                const selected = __visnotesAudit.state().selected;
                return selected ? JSON.parse(selected)[0] : null;
            },
        });`);

        const inizial = await evaluate(`(() => {
            const {view} = audit;
            const ctx = view.renderer.getContext();
            const stage = view.renderer.domElement;
            return { position: view.camera.position.toArray(), target: view.controls.target.toArray(), zoom:view.camera.zoom,
                contextAlpha: ctx.getContextAttributes().alpha, clearAlpha: view.renderer.getClearAlpha(),
                antialias: ctx.getContextAttributes().antialias,
                buffer: [stage.width, stage.height], renderer: ctx.getParameter(ctx.RENDERER),
                backplaneIsOrthographic: view.camera.isOrthographicCamera,
                degrees: view.entries.filter(e => e.edge.members.length < 3).map(e => [e.edge.members.length, e.objects.length]),
                materialDepthWrites: view.entries.flatMap(e => e.objects).map(object => object.material.depthWrite),
            };
        })()`);

        const reversal = [];
        for (const elevation of [35, -35]) {
            const observed = await evaluate(`(() => {
                audit.choose(${elevation});
                const color = audit.pixel(1, -.8, .01);
                const {view} = audit;
                return { elevation: ${elevation}, color, orders:view.entries.slice(0,3).map(e=>e.objects[0].renderOrder),
                    direction: view.camera.getWorldDirection(new view.THREE.Vector3()).toArray() };
            })()`);
            const image = elevation > 0 ? "occlusion-front.png" : "occlusion-reversed.png";
            await screenshot(join(output, image), await evaluate("audit.clip()"));
            reversal.push({ ...observed, image });
        }
        const different = (a, b) => a.some((value, i) => value !== b[i]);
        const reversed = reversal[0].orders[0] < reversal[0].orders[1] && reversal[1].orders[0] > reversal[1].orders[1];

        const blocker = await evaluate(`(() => {
            audit.choose(35);
            audit.select(1);
            const {view} = audit;
            const before = audit.pixel(0, 0, .01);
            const edge = view.entries.find(e=>e.edge.label === "Nonmember blocker");
            for (const object of edge.objects) object.visible = false;
            const removed = audit.pixel(0, 0, .01);
            for (const object of edge.objects) object.visible = true;
            const stops = view.highlight.children.map(o=>[o.type,o.position.z]);
            const nonmember = !edge.edge.members.some(n=>n.id === 1);
            return { before, removed, nonmember, stops, depthWrite:edge.objects[0].material.depthWrite,
                pillarOrder: view.highlight.children[0].renderOrder, blockerOrder: edge.objects[0].renderOrder };
        })()`);
        await screenshot(join(output, "occlusion-pillar.png"), await evaluate("audit.clip()"));
        const opaquePixelSamples = reversal.every(sample => sample.color[3] === 255);
        const pixelColorChanged = opaquePixelSamples && different(reversal[0].color, reversal[1].color);
        // The highlighted pillar renders as an annotation, after the ordinary face layers.
        check(1, "Transparent faces sort back to front and ordinary faces can occlude a highlighted pillar",
            reversed && pixelColorChanged &&
                !inizial.materialDepthWrites.some(Boolean) && blocker.blockerOrder > blocker.pillarOrder,
            { reversal, blocker, faceSortingWorked: reversed, pixelColorChanged,
                depthWriteDisabled: !inizial.materialDepthWrites.some(Boolean) },
            reversal.map(item => item.image).concat("occlusion-pillar.png"));

        const transforms = await evaluate(`(() => {
            const {view} = audit;
            view.render();
            const world = new view.THREE.Vector3(...view.xy({x:4,y:-1.3}), .01);
            const viaSequential = world.clone().applyMatrix4(view.camera.matrixWorldInverse).applyMatrix4(view.camera.projectionMatrix);
            const combined = new view.THREE.Matrix4().multiplyMatrices(view.camera.projectionMatrix, view.camera.matrixWorldInverse);
            const reversed = new view.THREE.Matrix4().multiplyMatrices(view.camera.matrixWorldInverse, view.camera.projectionMatrix);
            return { error: viaSequential.distanceTo(world.clone().applyMatrix4(combined)),
                reversedError: viaSequential.distanceTo(world.clone().applyMatrix4(reversed)), rgb: audit.pixel(4,-1.3,.01) };
        })()`);
        check(2, "Projection matrix follows the view matrix", transforms.error < 1e-8 && transforms.reversedError > .001, transforms);

        async function pick() {
            const point = await evaluate("audit.project(4,-1.3,.01)");
            await send("Input.dispatchMouseEvent", { type: "mousePressed", button: "left", clickCount: 1, ...point });
            await send("Input.dispatchMouseEvent", { type: "mouseReleased", button: "left", clickCount: 1, ...point });
            await evaluate("audit.frame()");
            return { point, selected: await evaluate("audit.selection()") };
        }
        const selections = [await pick()];
        await evaluate("audit.choose(75); audit.frame()");
        selections.push(await pick());
        check(3, "Pointer selects the same known vertex before and after rotation", selections.every(x => x.selected === 12), selections);

        const center = await evaluate(`(() => {
            const {view} = audit;
            const spot = view.controls.target.clone();
            const expectedZ = view.data.maxHeight * __visnotesAudit.state().step / 2;
            const point = spot.project(view.camera).toArray();
            const approximate = view.controls.target.toArray();
            return { point, expectedZ, approximate };
        })()`);
        check(4, "Rotation keeps XY-centred pivot with Z offset", center.point.slice(0,2).every(x=>Math.abs(x)<1e-8) &&
            center.approximate[2] === center.expectedZ, center);

        await evaluate(`document.querySelector("#reset-view").click(); audit.frame()`);
        const reset = await evaluate(`({position: audit.view.camera.position.toArray(),
            target:audit.view.controls.target.toArray(), zoom:audit.view.camera.zoom})`);
        const close = (a,b) => a.every((value, i)=>Math.abs(value-b[i]) < 1e-8);
        check(5, "Reset restores initial camera position, target and scale", close(reset.position, inizial.position) &&
            close(reset.target, inizial.target) && reset.zoom === inizial.zoom, reset);
        // Three r180 requests an alpha channel even when the renderer clears to opaque.
        check(6, "Renderer initializes antialiasing, opaque clear and a nonempty drawing buffer",
            inizial.antialias && inizial.clearAlpha === 1 && inizial.buffer.every(v=>v>0), inizial);

        check(8, "Unary and binary edges both build one glyph", inizial.degrees.some(([d])=>d===1) &&
            inizial.degrees.some(([d])=>d===2) && inizial.degrees.every(([,n])=>n===1), inizial.degrees);

        const focus = await evaluate(`(() => {
            audit.select(1);
            const alpha = style => {
                const el = document.querySelector("#style-a");
                el.value = style; el.dispatchEvent(new Event("change"));
                const {view} = audit;
                return { outline: view.entries.find(e=>e.edge.label==="Nonmember blocker").objects[1].material.opacity,
                    pillarCount:view.highlight.children.filter(o=>o.type==="Line").length, dotCount:view.highlight.children.filter(o=>o.type==="Mesh").length };
            };
            const filled = alpha("fill"), outline = alpha("outline");
            const selected = outline.pillarCount === 1;
            document.querySelector("#clear-node").click();
            const cleared = alpha("outline");
            audit.select(13);
            const duplicate = alpha("outline");
            const {view} = audit;
            const uniqueLevelsForShared = view.points.filter(point=>point.node.id===1).map(point=>point.height).sort();
            return { filled, outline, selected, cleared, duplicate, uniqueLevelsForShared };
        })()`);
        check(9, "Selection dims nonselected boundaries in both rendering styles and only shows the selected pillar",
            focus.filled.outline < focus.cleared.outline && focus.outline.outline < focus.cleared.outline && focus.selected &&
                focus.cleared.pillarCount === 0, focus);
        check(10, "Repeated membership on one layer creates no zero-length pillar", focus.duplicate.pillarCount === 0, focus.duplicate);
        check(11, "Pillar contacts and point list contain one marker per occupied layer",
            focus.outline.dotCount === 2 && JSON.stringify(focus.uniqueLevelsForShared) === "[0,2]" && focus.duplicate.dotCount === 1,
            { levels: focus.uniqueLevelsForShared, focus: focus.outline, duplicate: focus.duplicate });

        const camera = () => evaluate("audit.view.camera.position.toArray()");
        const before = await camera();
        const ui = await evaluate(`(() => {const r=document.querySelector("#node-query").getBoundingClientRect();
            return {x:r.x+r.width/2,y:r.y+r.height/2};})()`);
        await send("Input.dispatchMouseEvent", { type: "mousePressed", button: "left", clickCount: 1, ...ui });
        await send("Input.dispatchMouseEvent", { type: "mouseMoved", button: "left", buttons: 1, x: ui.x + 20, y: ui.y + 12 });
        await send("Input.dispatchMouseEvent", { type: "mouseReleased", button: "left", clickCount: 1, x: ui.x + 20, y: ui.y + 12 });
        const after = await camera();
        check(12, "Dragging a search control leaves camera position unchanged", close(before, after), { before, after });

        const tessellation = await evaluate(`(async () => {
            const {view} = audit;
            const signature = () => view.entries.flatMap(e=>e.objects.map(o=>o.geometry.uuid));
            const before = signature();
            let calls = 0;
            const original = view.THREE.ShapeUtils.triangulateShape;
            view.THREE.ShapeUtils.triangulateShape = (...args) => {calls++; return original(...args);};
            try { for (const angle of [20, 35, 75, -35]) {audit.choose(angle); await audit.frame();} }
            finally { view.THREE.ShapeUtils.triangulateShape = original; }
            return { calls, sameGeometry: JSON.stringify(before)===JSON.stringify(signature()), frames:4, geometryCount:before.length };
        })()`);
        check(13, "Four orbit frames reuse precomputed triangulation and face geometry", tessellation.calls === 0 && tessellation.sameGeometry, tessellation);

        const projection = await evaluate(`(() => {
            audit.choose(35);
            const width = z => Math.abs(audit.project(1.5,1.1,z).x-audit.project(-1.5,-1.1,z).x);
            return { widths:[width(0),width(.02)], orthographic:audit.view.camera.isOrthographicCamera };
        })()`);
        check(15, "Orthographic projection gives equal image widths at different depths", projection.orthographic &&
            Math.abs(projection.widths[0]-projection.widths[1])<1e-8, projection);

        const load = await evaluate(`(async () => {
            const {view} = audit;
            await __visnotesAudit.loadURL(view, "/missing-fixture.json");
            const error = document.querySelector("#status").textContent;
            const preserved = view.entries.length;
            await __visnotesAudit.loadURL(view, ${JSON.stringify(switchFixture)});
            const alternate = {entries:view.entries.length, nodeIds:[...view.data.nodes.keys()], status:document.querySelector("#status").textContent};
            await __visnotesAudit.loadURL(view, ${JSON.stringify(fixture)});
            return {error, preserved, alternate, restored:view.entries.length, status:document.querySelector("#status").textContent};
        })()`);
        check(7, "Two distinct inputs can be switched in the running viewer", load.alternate.entries===1 &&
            JSON.stringify(load.alternate.nodeIds)==="[20]" && load.restored===8, load);
        check(14, "Missing input keeps the scene loaded and a later load recovers", load.error.includes("404") &&
            load.preserved===8 && load.alternate.status==="" && load.status==="", load);

        for (const [name, vertex] of [["dblp", 48], ["original", 198]]) {
            await send("Page.navigate", {url:`${base}/viewer_visnotes.html?trace=${name}&compare=style&vertex=${vertex}`});
            await wait(() => evaluate(`globalThis.__visnotesAudit?.views.every(v=>v.entries.length>0) &&
                document.querySelectorAll("#node-details .memberships").length===2`));
            await screenshot(join(output, `webgl-${name}-baseline.png`));
        }

        checks.sort((a,b)=>a.number-b.number);
        const chrome = await send("Browser.getVersion");
        await writeFile(join(output, "technical-audit.json"), JSON.stringify({ chrome, fixture, instrumented: true, checks }, null, 2) + "\n", {flag:"wx"});
        return checks;
    }, {files});
}
