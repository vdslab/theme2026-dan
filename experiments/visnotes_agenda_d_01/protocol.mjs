export const LIMIT_MS = 60_000;
export const AZIMUTH = 45;
export const ELEVATION = 35;
export const POSITIVE = "shared";
export const NEGATIVE = "disjoint";

export function membershipTruth(a, b, incidence) {
    const second = new Set(incidence.get(b));
    return incidence.get(a).some(id => second.has(id)) ? POSITIVE : NEGATIVE;
}

export function tracingTruth(item, incidence) {
    return item.candidates.map((id, index) => incidence.get(id).includes(item.vertex) ? index : -1)
        .filter(index => index >= 0);
}

function byCrowding(a, b) {
    return a.crowding - b.crowding || (a.pair?.[0] ?? a.vertex) - (b.pair?.[0] ?? b.vertex) ||
        (a.pair?.[1] ?? 0) - (b.pair?.[1] ?? 0);
}

export function assignTrials(items, incidence, group) {
    if (![0, 1, 2, 3].includes(group)) throw Error("割付群は0〜3です。");
    const flip = group % 2;
    const order = rows => group < 2 ? rows : rows.toReversed();
    const style = index => (index + flip) % 2 ? "dim" : "outline";
    const sharing = [NEGATIVE, POSITIVE].map(truth => items.sharing
        .filter(row => membershipTruth(...row.pair, incidence) === truth).sort(byCrowding));
    const tracing = [2, 3].map(count => items.tracing.filter(row => tracingTruth(row, incidence).length === count)
        .sort(byCrowding));
    if (sharing.some(rows => rows.length !== 8) || tracing.some(rows => rows.length !== 4)) {
        throw Error("設問の真偽または接続面数の内訳が想定と異なります。");
    }
    function block([a, b], index) {
        // Each block includes each response stratum in each treatment once.
        const at = index * 2;
        return [[a[at], 0], [b[at + 1], 1], [b[at], 0], [a[at + 1], 1]]
            .map(([row, treatment]) => ({...row, style: style(treatment)}));
    }
    const shareOrder = [1, 3, 0, 2].flatMap((index, turn) => {
        const rows = block(sharing, index);
        return turn % 2 ? rows.toReversed() : rows;
    });
    const traceOrder = [0, 1].flatMap(index => block(tracing, index));
    return [...order(shareOrder).map(r => ({...r, task: "sharing"})),
        ...order(traceOrder).map(r => ({...r, task: "tracing"}))];
}

export function itemKey(item) {
    return item.task === "sharing" ? item.pair.join("-") : String(item.vertex);
}

export function equalChoices(correct, choices) {
    return Array.isArray(choices) && correct.length === choices.length && correct.every(i => choices.includes(i));
}

export function median(values) {
    if (!values.length) return null;
    const sorted = [...values].sort((a, b) => a - b);
    const middle = Math.floor(sorted.length / 2);
    return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
}

function summarizeSharing(rows) {
    const negative = rows.filter(row => row.truth === NEGATIVE);
    const correct = rows.filter(row => row.decision === row.truth);
    const falsePositives = negative.filter(row => row.decision === POSITIVE).length;
    const positionCorrect = rows.filter(row => row.positionCorrect === true).length;
    const correctPositionTimes = rows.filter(row => row.positionCorrect === true && Number.isFinite(row.positionMs));
    return {presented: rows.length, negatives: negative.length, correct: correct.length, falsePositives,
        unknown: rows.filter(row => row.decision === "unknown").length,
        decisionTimeouts: rows.filter(row => row.decisionStatus === "timeout").length,
        positionTimeouts: rows.filter(row => row.positionStatus === "timeout").length,
        accuracy: rows.length ? correct.length / rows.length : null,
        falsePositiveRate: negative.length ? falsePositives / negative.length : null,
        correctDecisionMedianMs: median(correct.map(row => row.decisionMs)), correctDecisionTimeN: correct.length,
        positionCorrect, correctPositionTimeN: correctPositionTimes.length,
        correctPositionMedianMs: median(correctPositionTimes.map(row => row.positionMs))};
}

function summarizeTracing(rows) {
    const correct = rows.filter(row => equalChoices(row.truth, row.choices));
    return {presented: rows.length, correct: correct.length,
        unknown: rows.filter(row => row.status === "unknown").length,
        timeouts: rows.filter(row => row.status === "timeout").length,
        accuracy: rows.length ? correct.length / rows.length : null,
        correctTimeN: correct.length, correctMedianMs: median(correct.map(row => row.elapsedMs))};
}

export function summarize(rows) {
    return Object.fromEntries(["outline", "dim"].map(style => {
        const selected = rows.filter(row => row.style === style);
        return [style, {sharing: summarizeSharing(selected.filter(row => row.task === "sharing")),
            tracing: summarizeTracing(selected.filter(row => row.task === "tracing"))}];
    }));
}
