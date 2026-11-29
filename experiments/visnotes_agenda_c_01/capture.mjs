import assert from "node:assert/strict";
import { readFile, writeFile } from "node:fs/promises";
import { join, resolve } from "node:path";
import { withBrowser } from "./browser.mjs";
import { auditBrowser } from "./technical_audit.mjs";

const [section, path] = process.argv.slice(2);
assert.ok(path && ["fixed", "technical", "smoke"].includes(section), "Usage: capture.mjs fixed|technical|smoke OUTPUT");
const output = resolve(path);
if (section === "technical") {
    await auditBrowser(output);
} else {
    await withBrowser(async ({ base, send, evaluate, wait, screenshot }) => {
        const browser = await send("Browser.getVersion");
        const config = JSON.parse(await readFile(new URL("cases.json", import.meta.url), "utf8"));
        const panels = { public: [], internal: [] };
        const codes = { public: [], internal: [] };
        async function render(query) {
            const file = "/experiments/visnotes_agenda_c_01/comparison.html";
            await send("Page.navigate", { url: `${base}${file}?${query}` });
            await wait(async () => {
                const state = await evaluate("document.body?.dataset.ready");
                if (state === "error") throw Error(await evaluate("document.querySelector('#status').textContent"));
                return state === "true";
            });
        }
        async function print(name) {
            const response = await send("Page.printToPDF", { displayHeaderFooter:false, preferCSSPageSize:true,
                printBackground:true, scale:1 });
            await writeFile(join(output, name + ".pdf"), Buffer.from(response.data, "base64"), { flag:"wx" });
        }
        async function snap(pane, name) {
            const clip = await evaluate(`(() => {
                const rect = document.querySelector(${JSON.stringify(pane)}).getBoundingClientRect();
                return {x:Math.max(0,Math.floor(rect.x)-1), y:Math.max(0,Math.floor(rect.y)-1),
                    width:Math.ceil(rect.width)+2, height:Math.ceil(rect.height)+2};
            })()`);
            await screenshot(join(output, name + ".png"), clip);
        }
        function checkMeasurements(rows, count) {
            assert.equal(rows.length, count);
            for (const { visibility } of rows) {
                assert.ok(Math.abs(visibility.cssWidth - 96 * config.camera.panel_width_inches) < .1);
                assert.ok(Math.abs(visibility.cssHeight - 96 * config.camera.panel_height_inches) < .1);
                assert.ok(visibility.targets.every(target=>target.geometric_length_in > 0));
            }
        }
        await render("mode=figure&measure");
        const figure = await evaluate("window.comparisonRecords");
        checkMeasurements(figure, 7);
        assert.deepEqual(figure[1].frame, figure[2].frame);
        assert.deepEqual(figure[4].frame, figure[5].frame);
        assert.deepEqual(figure[5].frame, figure[6].frame);
        panels.public.push(...figure.map(row=>({dataset:"dblp", ...row})));
        await print("figure-1");
        await snap("#figure-page", "figure-1");
        if (section !== "smoke") {
            await render("mode=figure&gray");
            await print("figure-1-grayscale");
            for (const [mode, dataset] of [["public", "dblp"], ["internal", "original"]]) {
                await render(`mode=${mode}&blind&measure`);
                const rows = await evaluate("window.comparisonRecords");
                checkMeasurements(rows, 18);
                for (let index=0; index<rows.length; index+=3) {
                    const controls = rows.slice(index, index+3);
                    assert.equal(new Set(controls.map(row=>row.style)).size, 3);
                    for (const row of controls) {
                        assert.deepEqual(row.frame, controls[0].frame);
                        assert.deepEqual(row.pair, controls[0].pair);
                        assert.deepEqual(row.targetRings, controls[0].targetRings);
                        assert.deepEqual(row.contacts, controls[0].contacts);
                        assert.equal(row.visibleShapeCount, controls[0].visibleShapeCount);
                    }
                }
                panels[mode].push(...rows.map(row=>({ dataset, ...row })));
                codes[mode].push(...rows.map(row=>({ code:row.blindCode, style:row.style })));
                assert.equal(await evaluate(`document.querySelector("#pages").innerText.includes("Dimmed context")`), false);
                await print(`${mode}-blinded-review`);
                await render(`mode=${mode}`);
                await print(`${mode}-style-comparison`);
                await snap(mode === "public" ? "#public-shared-page" : "#dense-shared-page", `${mode}-three-styles`);
            }
        }
        for (const kind of ["public", "internal"]) {
            if (!panels[kind].length) continue;
            const codeCsv = ["code,style", ...codes[kind].map(({code, style})=>`${code},${style}`)].join("\n") + "\n";
            const responseCsv = ["reviewer,code,target_a_traced,target_b_traced,contact_vs_crossing,label_collision,first_break_location,notes",
                ...codes[kind].map(({code})=>`,${code},,,,,,`)].join("\n") + "\n";
            for (const [name, contents] of [["style-key.csv",codeCsv], ["reviewer-answer-sheet.csv",responseCsv],
                ["pixel-measurements.json", JSON.stringify({ browser, panels:panels[kind] }, null, 2) + "\n"]]) {
                await writeFile(join(output, `${kind}-${name}`), contents, { flag:"wx" });
            }
        }
    });
}
