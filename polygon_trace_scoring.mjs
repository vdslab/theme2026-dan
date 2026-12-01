// All scoring coordinates are in the displayed 700 × 520 SVG viewBox.
export const LIMIT_MS = 60000;
export const POSITION_TOLERANCE = 12;
const EPSILON = 1e-7;
const distance = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
const delta = (a, b) => [a[0] - b[0], a[1] - b[1]];
const cross = (a, b) => a[0] * b[1] - a[1] * b[0];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1];
const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
const clamp = value => Math.max(0, Math.min(1, value));

function edgeDistance(p, a, b) {
    const v = delta(b, a);
    const t = dot(delta(p, a), v) / (dot(v, v) || 1);
    return distance(p, lerp(a, b, clamp(t)));
}

function contains(p, ring) {
    let inside = false;
    for (let i = 0, j = ring.length - 1; i < ring.length; j = i++) {
        const a = ring[i], b = ring[j];
        if (edgeDistance(p, a, b) <= EPSILON) return true;
        if ((a[1] > p[1]) !== (b[1] > p[1]) &&
            p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]) inside = !inside;
    }
    return inside;
}

function crossings(a, b, c, d) {
    const ab = delta(b, a), cd = delta(d, c), ac = delta(c, a);
    const denom = cross(ab, cd);
    if (Math.abs(denom) <= EPSILON) {
        if (Math.abs(cross(ac, ab)) > EPSILON) return [];
        return [c, d].map(p => dot(delta(p, a), ab) / dot(ab, ab))
            .filter(t => t >= -EPSILON && t <= 1 + EPSILON).map(clamp);
    }
    const t = cross(ac, cd) / denom, u = cross(ac, ab) / denom;
    return t >= -EPSILON && u >= -EPSILON && t <= 1 + EPSILON && u <= 1 + EPSILON ? [clamp(t)] : [];
}

function boundaryWithin(first, second) {
    const pieces = [];
    for (let i = 0; i < first.length; i++) {
        const a = first[i], b = first[(i + 1) % first.length];
        if (distance(a, b) <= EPSILON) continue;
        const cuts = [0, 1];
        for (let j = 0; j < second.length; j++) {
            cuts.push(...crossings(a, b, second[j], second[(j + 1) % second.length]));
        }
        cuts.sort((x, y) => x - y);
        for (let k = 0; k < cuts.length; k++) {
            const p = lerp(a, b, cuts[k]);
            if (contains(p, second)) pieces.push([p, p]); // Preserve point contacts.
            if (k + 1 < cuts.length && cuts[k + 1] > cuts[k] + EPSILON &&
                contains(lerp(a, b, (cuts[k] + cuts[k + 1]) / 2), second)) {
                pieces.push([p, lerp(a, b, cuts[k + 1])]);
            }
        }
    }
    return pieces;
}

export function overlapReference(first, second) {
    const pieces = [...boundaryWithin(first, second), ...boundaryWithin(second, first)];
    return {
        exists: pieces.length > 0,
        distance(p) {
            if (!pieces.length) return null;
            if (contains(p, first) && contains(p, second)) return 0;
            return Math.min(...pieces.map(([a, b]) => edgeDistance(p, a, b)));
        },
    };
}

function sharedIds(data, pair) {
    const [a, b] = pair.map(id => new Set(data.edges.get(id).nodes));
    return [...a].filter(v => b.has(v));
}

function orderKey(text) {
    let hash = 2166136261;
    for (const c of text) hash = Math.imul(hash ^ c.charCodeAt(0), 16777619);
    return hash >>> 0;
}

export function assignTrials(data, items, group, code) {
    const representations = ["top", "layers", "firstFit", "proposed"];
    const trials = [];
    for (const truth of [false, true]) {
        const rows = items.filter(r => (sharedIds(data, r.pair).length > 0) === truth);
        if (rows.length !== 8) throw new Error("正例・負例の割付件数が想定と異なります。");
        rows.forEach((r, i) => {
            const condition = (i + group) % 8;
            trials.push({pair:r.pair, context:r.context, maxDegree:r.maxDegree, crowding:r.crowding,
                representation:representations[condition % 4], style:condition < 4 ? "fill" : "outline"});
        });
    }
    return trials.sort((a, b) => orderKey(code + "/" + a.pair) - orderKey(code + "/" + b.pair));
}

export function buildReference(data, pair, view) {
    const shared = sharedIds(data, pair);
    const endpoints = shared.flatMap(v => pair.map(id => view.projectPoint(v, id)));
    const overlap = overlapReference(view.facePoints(pair[0]), view.facePoints(pair[1]));
    return {truth:endpoints.length ? "shared" : "disjoint", endpoints, overlap};
}

export function grade(reference, membership, location, point) {
    const {truth, endpoints, overlap} = reference;
    const expectsPoint = truth === "shared" || overlap.exists;
    let positionError = null;
    if (expectsPoint && location === "point" && point) {
        positionError = truth === "shared" ? Math.min(...endpoints.map(p => distance(p, point))) :
            overlap.distance(point);
    }
    return {truth, projectedOverlap:overlap.exists, expectsPoint, membershipCorrect:truth === membership,
        positionError, positionCorrect:expectsPoint ? positionError !== null && positionError <= POSITION_TOLERANCE :
            location === "none"};
}

function median(values) {
    if (!values.length) return null;
    values.sort((a,b) => a-b);
    const mid = Math.floor(values.length / 2);
    return values.length % 2 ? values[mid] : (values[mid - 1] + values[mid]) / 2;
}

export function summarize(rows) {
    const conditions = {};
    for (const row of rows) {
        const key = row.representation + "." + row.style;
        (conditions[key] ??= []).push(row);
    }
    const counts = list => {
        const n = list.length;
        const answered = list.filter(r => r.status === "answered");
        const falsePositives = answered.filter(r => r.truth === "disjoint" && r.membership === "shared").length;
        const falseNegatives = answered.filter(r => r.truth === "shared" && r.membership === "disjoint").length;
        const positives = list.filter(r => r.truth === "shared").length;
        const negatives = n - positives;
        const correct = answered.filter(r => r.membershipCorrect);
        const errors = correct.filter(r => r.positionError !== null).map(r => r.positionError);
        return {n, positives, negatives, falsePositives, falseNegatives, falsePositiveRate:negatives ? falsePositives/negatives : null,
            falseNegativeRate:positives ? falseNegatives/positives : null, unknown:answered.filter(r => r.membership === "unknown").length,
            timedOut:n - answered.length, membershipCorrect:correct.length, accuracy:n ? correct.length/n : null,
            jointCorrect:correct.filter(r => r.positionCorrect).length, correctMembershipMedianMs:median(correct.map(r => r.elapsedMs)),
            positionErrorCountWhenMembershipCorrect:errors.length, medianPositionErrorWhenMembershipCorrect:median(errors),
            noIntersectionCount:list.filter(r => !r.expectsPoint).length};
    };
    return {total:counts(rows), byCondition:Object.fromEntries(Object.entries(conditions).map(([k, v]) => [k, counts(v)]))};
}
