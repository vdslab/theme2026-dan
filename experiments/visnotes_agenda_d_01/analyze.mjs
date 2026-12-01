import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {mkdir, readFile, writeFile} from "node:fs/promises";
import {join} from "node:path";
import {fileURLToPath} from "node:url";
import {parseArgs} from "node:util";
import {makeFrame, prepareDataset} from "../../polygon_trace_render.js";
import {buildReference, grade, POSITION_TOLERANCE} from "../../polygon_trace_scoring.mjs";
import {assignTrials, AZIMUTH, ELEVATION, equalChoices, itemKey, LIMIT_MS,
    membershipTruth, median, summarize, tracingTruth} from "./protocol.mjs";

const root = fileURLToPath(new URL("../../", import.meta.url));
const result = join(root, "results", "experiments");
const hash = bytes => createHash("sha256").update(bytes).digest("hex");
const read = async path => JSON.parse(await readFile(path, "utf8"));
const same = (a, b) => assert.deepStrictEqual(a, b);
const time = value => Number.isFinite(value) && value >= 0 && value <= LIMIT_MS;

export async function loadInputs() {
    const datasets = {};
    for (const [name, subdir] of [["dblp", "."], ["original", "internal"]]) {
        let bytes;
        try { bytes = await readFile(join(result, "visnotes_agenda_d_01", subdir, "items.json")); }
        catch (error) {
            if (name === "original" && error.code === "ENOENT") continue;
            throw error;
        }
        const items = JSON.parse(bytes).datasets[name];
        const raw = await readFile(join(result, "visnotes_polygon_trace_01", name + ".json"));
        same(hash(raw), items.sha256);
        const placement = JSON.parse(raw);
        datasets[name] = {items, itemsSha256: hash(bytes), placement: prepareDataset(placement),
            incidence: new Map(placement.edges.map(([id, , members]) => [id, members]))};
    }
    return {datasets};
}

function projectedReference(placement, pair) {
    const frame = makeFrame(placement, {pair, elevation: ELEVATION});
    const angle = ELEVATION * Math.PI / 180;
    const projectPoint = (vertex, edge) => {
        const point = placement.vertices.get(vertex);
        const [x, y] = point.map((v, i) => v - frame.xyCenter[i]);
        const z = placement.edges.get(edge).proposed;
        const px = (y - x) * Math.SQRT1_2;
        const py = Math.sin(angle) * (x + y) * Math.SQRT1_2 - Math.cos(angle) * z * placement.step;
        return [350 + (px - frame.cx) * frame.scale, 260 + (py - frame.cy) * frame.scale];
    };
    const facePoints = edge => placement.edges.get(edge).nodes.map(vertex => projectPoint(vertex, edge));
    return buildReference(placement, pair, {projectPoint, facePoints});
}

export function verifyLog(record, inputs) {
    const {items, itemsSha256, placement, incidence} = inputs.datasets[record.dataset];
    const trials = assignTrials(items, incidence, record.group);
    same([record.schema, record.sha256, record.itemsSha256], [2, items.sha256, itemsSha256]);
    same([record.azimuth, record.elevation, record.limitMs, record.tolerance, record.svgUnits],
        [AZIMUTH, ELEVATION, LIMIT_MS, POSITION_TOLERANCE, [700, 520]]);
    same(record.plannedTrials, trials.length);
    const {responses, observations} = record;
    assert(observations.length <= trials.length && typeof record.participant === "string" && record.participant.trim());
    same(observations.length, responses.length + Number(record.active !== null));
    same(observations.slice(0, responses.length), responses);
    assert(Number.isFinite(Date.parse(record.startedAt)) && Date.parse(record.exportedAt) >= Date.parse(record.startedAt));
    if (record.active) {
        const row = observations.at(-1);
        same([row.presentedAt, row.key], [record.active.presentedAt, record.active.key]);
        const last = row.task === "tracing" ? row.status : row.decision === null ? row.decisionStatus : row.positionStatus;
        assert(["interrupted", "timeout"].includes(last));
    }
    let lastEnd = Date.parse(record.startedAt);
    for (const [index, row] of observations.entries()) {
        const item = trials[index];
        same([row.trial, row.key, row.task, row.style, row.crowding],
            [index + 1, itemKey(item), item.task, item.style, item.crowding]);
        assert(row.widthCssPx > 0 && row.heightCssPx > 0 && row.presentedAt >= lastEnd && time(row.durationMs));
        lastEnd = row.presentedAt + row.durationMs;
        if (row.task === "sharing") {
            same(row.truth, membershipTruth(...item.pair, incidence));
            assert(time(row.decisionMs));
            if (row.decision === null) {
                assert(["interrupted", "timeout"].includes(row.decisionStatus));
                same([row.positionStatus, row.positionMs, row.position, row.point], ["not-presented", null, null, null]);
                same(row.decisionMs, row.durationMs);
            } else {
                assert(["shared", "disjoint", "unknown"].includes(row.decision));
                same(row.decisionStatus, "answered");
                assert(time(row.positionMs));
                same(row.decisionMs + row.positionMs, row.durationMs);
                assert(["answered", "interrupted", "timeout"].includes(row.positionStatus));
                if (row.positionStatus === "answered") assert(["point", "none", "unknown"].includes(row.position));
                else same(row.position, null);
                if (row.position === "point") {
                    assert(row.point.length === 2 && row.point.every((p, i) => Number.isFinite(p) && p >= 0 && p <= record.svgUnits[i]));
                } else same(row.point, null);
            }
            if ([row.decisionStatus, row.positionStatus].includes("timeout")) same(row.durationMs, LIMIT_MS);
            const reference = projectedReference(placement, item.pair);
            const score = grade(reference, row.decision, row.position, row.point);
            same([row.positionCorrect, row.projectedOverlap], [score.positionCorrect, score.projectedOverlap]);
            if (score.positionError === null) same(row.positionError, null);
            else assert(Math.abs(row.positionError - score.positionError) < 1e-6);
        } else {
            same(row.truth, tracingTruth(item, incidence));
            same(row.elapsedMs, row.durationMs);
            assert(["answered", "unknown", "interrupted", "timeout"].includes(row.status));
            if (row.status === "answered") {
                assert(row.choices.length && new Set(row.choices).size === row.choices.length &&
                    row.choices.every(i => [0, 1, 2, 3].includes(i)));
            } else same(row.choices, null);
            if (row.status === "timeout") same(row.durationMs, LIMIT_MS);
            same(row.correct, equalChoices(row.truth, row.choices));
        }
    }
    assert(lastEnd <= Date.parse(record.exportedAt));
    if (record.completedAt !== undefined) {
        same(responses.length, trials.length);
        assert(Date.parse(record.completedAt) >= lastEnd);
    }
    assert(observations.slice(0, responses.length).every(row =>
        ![row.status, row.decisionStatus, row.positionStatus].includes("interrupted")));
    same(record.statistics, summarize(observations));
    return {dataset: record.dataset, group: record.group, complete: responses.length === trials.length,
        metrics: summarize(observations)};
}

function bootstrap(differences) {
    if (!differences.length) return {n: 0, mean: null, interval95: null};
    const mean = values => values.reduce((a, b) => a + b, 0) / values.length;
    const data = {n: differences.length, mean: mean(differences), median: median(differences), interval95: null};
    if (differences.length < 2) return data;
    let state = 9287;
    const index = () => {
        state = (Math.imul(1664525, state) + 1013904223) >>> 0;
        return Math.floor((state / 4294967296) * differences.length);
    };
    const replicates = Array.from({length: 10_000}, () => mean(differences.map(() => differences[index()]))).sort((a,b) => a-b);
    return {...data, interval95: [replicates[250], replicates[9749]]};
}

const measures = {sharing: ["accuracy", "falsePositiveRate", "correctDecisionMedianMs"],
    tracing: ["accuracy", "correctMedianMs"]};

function compare(entries) {
    const complete = entries.filter(row => row.complete);
    const paired = {};
    for (const [task, metrics] of Object.entries(measures)) {
        paired[task] = {};
        for (const name of metrics) {
            const deltas = complete.flatMap(row => {
                const {outline, dim} = row.metrics;
                const [a, b] = [outline[task][name], dim[task][name]];
                return a === null || b === null ? [] : [b - a];
            });
            paired[task][name] = bootstrap(deltas);
        }
    }
    return {sessions: entries.length, completeSessions: complete.length,
        groups: Object.fromEntries([0, 1, 2, 3].map(group => [group, entries.filter(row => row.group === group).length])),
        paired, byTreatment: summarize(entries.flatMap(row => row.observations))};
}

async function main() {
    const {values, positionals} = parseArgs({allowPositionals: true, options: {
        output: {type: "string"}, mode: {type: "string", default: "pilot"}, plan: {type: "string"},
    }});
    if (!values.output || !positionals.length || !["pilot", "study"].includes(values.mode)) {
        throw Error("Usage: node analyze.mjs --output NEW_DIRECTORY [--mode pilot|study --plan FILE] LOG [LOG ...]");
    }
    const inputs = await loadInputs();
    const seen = new Set();
    const entries = [];
    for (const file of positionals) {
        const record = await read(file);
        const key = JSON.stringify([record.dataset, record.participant]);
        if (seen.has(key)) throw Error("Use only one export per participant and dataset.");
        seen.add(key);
        entries.push({...verifyLog(record, inputs), observations: record.observations, startedAt: Date.parse(record.startedAt)});
    }
    const byDataset = Object.fromEntries([...new Set(entries.map(row => row.dataset))]
        .map(dataset => [dataset, compare(entries.filter(row => row.dataset === dataset))]));
    const report = {mode: values.mode, byDataset, itemsSha256: Object.fromEntries(
        Object.keys(byDataset).map(name => [name, inputs.datasets[name].itemsSha256]))};
    if (values.mode === "study") {
        if (!values.plan) throw Error("Study analysis requires a plan frozen before the first session.");
        const plan = await read(values.plan);
        const {frozenAt, dataset, targetN, minAccuracyGain, maxFalsePositiveIncrease} = plan;
        assert(Date.parse(frozenAt) < Math.min(...entries.map(row => row.startedAt)));
        assert(values.mode === plan.mode && plan.itemsSha256 === report.itemsSha256[dataset] &&
            plan.analysis === "paired-mean-participant-bootstrap-10000-seed-9287" &&
            Object.keys(byDataset).length === 1 && byDataset[dataset] &&
            Number.isInteger(targetN) && targetN >= 2 && Number.isFinite(minAccuracyGain) &&
            minAccuracyGain >= 0 && minAccuracyGain <= 1 && Number.isFinite(maxFalsePositiveIncrease) &&
            maxFalsePositiveIncrease >= 0 && maxFalsePositiveIncrease <= 1);
        const group = byDataset[dataset];
        const {accuracy, falsePositiveRate} = group.paired.sharing;
        const ready = group.completeSessions >= targetN && accuracy.interval95 && falsePositiveRate.interval95;
        report.frozenPlan = plan;
        report.sharingCriteria = ready ? {status: "evaluated", accuracy: accuracy.interval95[0] > minAccuracyGain,
            falsePositiveRate: falsePositiveRate.interval95[1] <= maxFalsePositiveIncrease} : {status: "pending"};
    }
    await mkdir(values.output);
    await writeFile(join(values.output, "analysis.json"), JSON.stringify(report, null, 2) + "\n", {flag: "wx"});
}

if (process.argv[1] && fileURLToPath(import.meta.url) === process.argv[1]) await main();
