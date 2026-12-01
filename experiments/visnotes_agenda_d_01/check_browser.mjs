import assert from "node:assert/strict";
import {mkdir, readFile, writeFile} from "node:fs/promises";
import {join, resolve} from "node:path";
import {loadInputs, verifyLog} from "./analyze.mjs";
import {assignTrials, itemKey, membershipTruth, tracingTruth} from "./protocol.mjs";
import {root, withBrowser} from "../visnotes_agenda_c_01/browser.mjs";

assert(process.argv[2], "Pass a new output directory.");
const output = resolve(process.argv[2]);
await mkdir(output, {recursive: false});
const inputs = await loadInputs();
const files = new Map();
const resultPath = "/results/experiments/visnotes_agenda_d_01/";
for (const folder of ["", "internal/"]) {
    files.set(resultPath + folder + "items.json", () => readFile(join(root, resultPath, folder, "items.json")));
}

const counts = {};
for (const [dataset, {items, incidence}] of Object.entries(inputs.datasets)) {
    const schedules = [0, 1, 2, 3].map(group => assignTrials(items, incidence, group));
    for (const task of ["sharing", "tracing"]) {
        const groups = schedules.map(rows => rows.filter(row => row.task === task));
        const keys = rows => rows.map(itemKey);
        const stratum = row => task === "sharing" ? membershipTruth(...row.pair, incidence) : tracingTruth(row, incidence).length;
        assert.deepEqual(keys(groups[0]), keys(groups[1]));
        assert.deepEqual(keys(groups[0]), keys(groups[2]).toReversed());
        for (const group of groups) {
            assert.equal(new Set(keys(group)).size, group.length);
            for (let i = 0; i < group.length; i += 4) {
                assert.equal(new Set(group.slice(i, i + 4).map(row => `${stratum(row)}/${row.style}`)).size, 4);
            }
        }
        for (const row of groups[0]) {
            const styles = groups.map(group => group.find(other => itemKey(other) === itemKey(row)).style);
            assert.deepEqual(styles.toSorted(), ["dim", "dim", "outline", "outline"]);
        }
    }
    for (const item of items.sharing) {
        assert(item.overlapFraction >= 0.1 && item.context.length <= 8);
        assert(item.pair.every(id => !item.context.includes(id)));
    }
    counts[dataset] = {assignmentGroupsVerified: schedules.length};
}

const browser = await withBrowser(async ({base, send, evaluate, wait, screenshot}) => {
    const version = (await send("Browser.getVersion")).product;
    const href = base + "/experiments/visnotes_agenda_d_01/reading.html";
    const click = selector => evaluate(`document.querySelector(${JSON.stringify(selector)}).click()`);
    async function expire() {
        await evaluate(`(() => {const now = Date.now; Date.now = () => now() + 61000;})()`);
        await wait(() => evaluate(`document.querySelector("#trial").hidden`));
    }
    async function exportLog() {
        return evaluate(`(async () => {
            let bytes;
            const create = URL.createObjectURL;
            const click = HTMLAnchorElement.prototype.click;
            URL.createObjectURL = blob => {bytes = blob.text(); return "blob:test";};
            HTMLAnchorElement.prototype.click = () => {};
            try {document.querySelector("#export").click(); return JSON.parse(await bytes);}
            finally {URL.createObjectURL = create; HTMLAnchorElement.prototype.click = click;}
        })()`);
    }
    async function start(dataset, participant, group) {
        await send("Page.navigate", {url: href});
        await wait(() => evaluate(`document.readyState === "complete" &&
            Boolean(document.querySelector('#dataset option[value="${dataset}"]:enabled'))`));
        await evaluate(`(() => {
            document.querySelector("#dataset").value = ${JSON.stringify(dataset)};
            document.querySelector("#participant").value = ${JSON.stringify(participant)};
            document.querySelector("#group").value = ${JSON.stringify(String(group))};
            document.querySelector("#start").click();
        })()`);
        await wait(async () => {
            const state = await evaluate(`({started: !document.querySelector("#session").hidden,
                message: document.querySelector("#status").textContent})`);
            if (!state.started && state.message) throw Error(state.message);
            return state.started;
        });
    }

    for (const [dataset, {items, incidence}] of Object.entries(inputs.datasets)) {
        for (const group of [0, 1]) {
            const participant = `synthetic-check-${dataset}-${group}`;
            const schedule = assignTrials(items, incidence, group);
            await start(dataset, participant, group);
            for (const [index, item] of schedule.entries()) {
                if (index) await click("#next");
                const shapeInfo = await evaluate(`(() => {
                    const svg = document.querySelector("#stimulus");
                    return {cues: svg.querySelectorAll('[data-edge], [data-layer], [data-pillar], [data-contact]').length,
                        starts: svg.querySelectorAll('[data-start-pillar]').length,
                        candidates: [...svg.querySelectorAll('[data-candidate]')].map(shape => shape.dataset.candidate).sort(),
                        candidateWidths: [...new Set([...svg.querySelectorAll('[data-candidate]')].map(shape => shape.getAttribute('stroke-width')))],
                        labels: [...svg.querySelectorAll('text')].map(text => text.textContent),
                        backgrounds: [...new Set([...svg.querySelectorAll('[stroke-width="0.85"]')].map(shape => shape.getAttribute('stroke-opacity')))]};
                })()`);
                assert.equal(shapeInfo.cues, 0);
                assert.deepEqual(shapeInfo.backgrounds, [item.style === "dim" ? "0.18" : "0.46"]);
                if (item.task === "sharing") {
                    assert.equal(shapeInfo.starts, 0);
                    assert.deepEqual(shapeInfo.labels.toSorted(), ["A", "B"]);
                    if (group === 0 && index === 0) await screenshot(join(output, `${dataset}-sharing.png`));
                    if (index === 2) {
                        await expire();
                    } else {
                        const truth = membershipTruth(...item.pair, incidence);
                        const decision = index === 1 && truth === "disjoint" ? "shared" : index === 3 ? "unknown" : truth;
                        await click(`#decision [value="${decision}"]`);
                        await click("#decision button");
                        if (index === 0 && group === 0) {
                            const pending = await exportLog();
                            verifyLog(pending, inputs);
                            assert.equal(pending.observations.at(-1).positionStatus, "interrupted");
                            await start(dataset, participant, 1);
                            assert(await evaluate(`!document.querySelector("#position").hidden`));
                        }
                        if (index === 4) await expire();
                        else {
                            await evaluate(`document.querySelector("#stimulus").dispatchEvent(new KeyboardEvent("keydown", {key:"ArrowRight"}))`);
                            assert(await evaluate(`document.querySelector("#position-point").checked`));
                            await click("#position button");
                        }
                    }
                } else {
                    assert.equal(shapeInfo.starts, 1);
                    assert.deepEqual(shapeInfo.candidates, ["A", "B", "C", "D"]);
                    assert.deepEqual(shapeInfo.labels, ["A", "B", "C", "D"]);
                    assert.deepEqual(shapeInfo.candidateWidths, ["2.1"]);
                    if (group === 0 && index === 16) await screenshot(join(output, `${dataset}-tracing.png`));
                    if (index === 17) await click("#unsure");
                    else if (index === 18) await expire();
                    else {
                        for (const index of tracingTruth(item, incidence)) await click(`input[name="face"][value="${index}"]`);
                        await click("#tracing button[type=submit]");
                    }
                }
            }
            const log = await exportLog();
            assert.equal(log.group, group);
            assert.equal(log.responses.length, 24);
            const verified = verifyLog(log, inputs);
            assert(verified.complete);
            const metrics = Object.values(verified.metrics);
            assert.equal(metrics.reduce((n, row) => n + row.sharing.decisionTimeouts, 0), 1);
            assert.equal(log.responses[4].positionStatus, "timeout");
            assert.equal(log.responses[4].decision, log.responses[4].truth);
            assert.equal(metrics.reduce((n, row) => n + row.tracing.timeouts, 0), 1);
            assert.equal(metrics.reduce((n, row) => n + row.tracing.correct, 0), 6);
            await writeFile(join(output, `${dataset}-synthetic-${group}.json`), JSON.stringify(log, null, 2) + "\n", {flag: "wx"});
        }
        counts[dataset].browserGroupsVerified = 2;
        counts[dataset].syntheticObservationsVerified = 48;
    }
    return version;
}, {files});
await writeFile(join(output, "verification.json"), JSON.stringify({browser, counts, records: "synthetic"}, null, 2) + "\n", {flag: "wx"});
