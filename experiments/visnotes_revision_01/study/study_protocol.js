// Study protocol, counterbalancing, and deterministic scoring coordinate constants.

export const LIMIT_MS = 60_000;
export const POSITION_TOLERANCE_PX = 14.0;
export const SVG_WIDTH = 760;
export const SVG_HEIGHT = 540;
export const AZIMUTH_DEG = 45;
export const ELEVATION_DEG = 35;
export const Z_BASE = -1.5;

export const SHARING_CONDITIONS = ["planar_2d", "layered_2d", "first_fit_25d", "proposed_25d"];
export const TRACING_CONDITIONS = ["first_fit_25d", "proposed_25d"];

// Balanced 4x4 Williams Latin square for presentation order counterbalancing.
export const WILLIAMS_4X4 = [
    [0, 1, 3, 2],
    [1, 2, 0, 3],
    [2, 3, 1, 0],
    [3, 0, 2, 1],
];

// Blinded participant-facing display descriptions (never reveal solver names).
export const CONDITION_UI_LABELS = {
    planar_2d: "平面 2D 表示",
    layered_2d: "層別平面図（レイヤー別 2D）",
    first_fit_25d: "2.5D 斜め投影（底面射影・層ガイド付き）",
    proposed_25d: "2.5D 斜め投影（底面射影・層ガイド付き）",
};

// Okabe-Ito colorblind-safe high-contrast palette on light background + distinct dash patterns.
export const CANDIDATE_STYLES = [
    { label: "A", color: "#0072B2", dash: null, symbol: "circle" },
    { label: "B", color: "#D55E00", dash: "9 4", symbol: "square" },
    { label: "C", color: "#008B68", dash: "3 3.5", symbol: "diamond" },
    { label: "D", color: "#9A6700", dash: "9 3 2.5 3", symbol: "triangle" },
];

export const PILLAR_COLOR = "#7B1FA2";
export const CONTEXT_STROKE = "#94A3B8";

export function prepareStudyDataset(raw) {
    if (!Array.isArray(raw?.vertices) || !Array.isArray(raw?.edges)) {
        throw new Error("データセット形式が不正です。");
    }
    const vertices = new Map();
    const memberships = new Map();
    let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity;
    for (const [id, x, y] of raw.vertices) {
        if (!Number.isInteger(id) || !Number.isFinite(x) || !Number.isFinite(y) || vertices.has(id)) {
            throw new Error("頂点座標データに重複または不正値があります。");
        }
        vertices.set(id, [x, y]);
        memberships.set(id, []);
        xMin = Math.min(xMin, x);
        xMax = Math.max(xMax, x);
        yMin = Math.min(yMin, y);
        yMax = Math.max(yMax, y);
    }
    const edges = new Map();
    for (const [id, proposed, firstFit, nodes] of raw.edges) {
        if (!Number.isInteger(id) || !Number.isInteger(proposed) || !Number.isInteger(firstFit) || !Array.isArray(nodes)) {
            throw new Error("ハイパーエッジデータ形式が不正です。");
        }
        const members = [...new Set(nodes)];
        edges.set(id, { id, proposed, firstFit, nodes: [...nodes], members });
        for (const v of members) {
            if (!memberships.has(v)) throw new Error("存在しない頂点が参照されています。");
            memberships.get(v).push(id);
        }
    }
    const extent = Math.max(xMax - xMin, yMax - yMin, 1e-6);
    return {
        dataset: raw.dataset ?? "dblp_tvcg",
        vertices,
        edges,
        memberships,
        extent,
        step: extent / 100.0,
    };
}

export function membershipTruth(pair, incidence) {
    const [a, b] = pair;
    const setB = new Set(incidence.get(b) ?? []);
    return (incidence.get(a) ?? []).some((v) => setB.has(v)) ? "shared" : "disjoint";
}

export function tracingTruth(item, incidence) {
    return item.candidates
        .map((eid, idx) => ((incidence.get(eid) ?? []).includes(item.vertex) ? idx : -1))
        .filter((idx) => idx >= 0);
}

export function groupFromParticipantId(participantId) {
    const clean = String(participantId ?? "").trim();
    const match = clean.match(/(\d+)$/);
    if (match) {
        const num = Number.parseInt(match[1], 10);
        return ((num - 1) % 4 + 4) % 4;
    }
    let hash = 2166136261;
    for (let i = 0; i < clean.length; i++) {
        hash = Math.imul(hash ^ clean.charCodeAt(i), 16777619);
    }
    return (hash >>> 0) % 4;
}

function bySharingOrder(a, b) {
    return a.crowding - b.crowding || a.pair[0] - b.pair[0] || a.pair[1] - b.pair[1];
}

function byTracingOrder(a, b) {
    return a.crowding - b.crowding || a.vertex - b.vertex;
}

export function assignTrials(items, incidence, group) {
    if (!Number.isInteger(group) || group < 0 || group > 3) {
        throw new Error("割付群は 0〜3 の整数である必要があります。");
    }

    const sharedRows = items.sharing.filter((r) => membershipTruth(r.pair, incidence) === "shared").sort(bySharingOrder);
    const disjointRows = items.sharing.filter((r) => membershipTruth(r.pair, incidence) === "disjoint").sort(bySharingOrder);
    if (sharedRows.length !== 8 || disjointRows.length !== 8) {
        throw new Error("共有判定課題は正例8問・負例8問である必要があります。");
    }

    const sQ0 = [0, 2, 4, 6].map((i) => sharedRows[i]);
    const sQ1 = [1, 3, 5, 7].map((i) => sharedRows[i]);
    const dQ0 = [0, 2, 4, 6].map((i) => disjointRows[i]);
    const dQ1 = [1, 3, 5, 7].map((i) => disjointRows[i]);

    const byCond = (quartet) => {
        const map = new Map();
        quartet.forEach((row, j) => {
            const condIdx = (j + group) % 4;
            map.set(condIdx, { ...row, task: "sharing", condition: SHARING_CONDITIONS[condIdx] });
        });
        return map;
    };

    const mSQ0 = byCond(sQ0);
    const mDQ0 = byCond(dQ0);
    const mSQ1 = byCond(sQ1);
    const mDQ1 = byCond(dQ1);

    const w0 = WILLIAMS_4X4[group];
    const w1 = WILLIAMS_4X4[(group + 2) % 4];

    const sharingTrials = [
        mSQ0.get(w0[0]), mDQ0.get(w0[1]), mSQ0.get(w0[2]), mDQ0.get(w0[3]),
        mDQ0.get(w0[0]), mSQ0.get(w0[1]), mDQ0.get(w0[2]), mSQ0.get(w0[3]),
        mDQ1.get(w1[0]), mSQ1.get(w1[1]), mDQ1.get(w1[2]), mSQ1.get(w1[3]),
        mSQ1.get(w1[0]), mDQ1.get(w1[1]), mSQ1.get(w1[2]), mDQ1.get(w1[3]),
    ];

    const deg2 = items.tracing.filter((r) => tracingTruth(r, incidence).length === 2).sort(byTracingOrder);
    const deg3 = items.tracing.filter((r) => tracingTruth(r, incidence).length === 3).sort(byTracingOrder);
    if (deg2.length !== 4 || deg3.length !== 4) {
        throw new Error("追跡課題は接続数2が4問・接続数3が4問である必要があります。");
    }

    const flip = group % 2;
    const assignPair = (pair, offset) => {
        const c0 = (flip + offset) % 2;
        const c1 = 1 - c0;
        return [
            { ...pair[0], task: "tracing", condition: TRACING_CONDITIONS[c0] },
            { ...pair[1], task: "tracing", condition: TRACING_CONDITIONS[c1] },
        ];
    };
    const [t2a, t2b] = assignPair([deg2[0], deg2[1]], 0);
    const [t2c, t2d] = assignPair([deg2[2], deg2[3]], 1);
    const [t3a, t3b] = assignPair([deg3[0], deg3[1]], 1);
    const [t3c, t3d] = assignPair([deg3[2], deg3[3]], 0);

    let tracingTrials = [t2a, t3a, t2b, t3b, t3c, t2c, t3d, t2d];
    if (group >= 2) {
        tracingTrials = tracingTrials.toReversed();
    }

    return [...sharingTrials, ...tracingTrials];
}

export function itemKey(item) {
    return item.id;
}
