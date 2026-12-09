// Study protocol, 4-condition Williams Latin square counterbalancing, and NASA-TLX definitions.

export const LIMIT_MS = 60_000;
export const POSITION_TOLERANCE_PX = 14.0;
export const SVG_WIDTH = 760;
export const SVG_HEIGHT = 540;
export const AZIMUTH_DEG = 45;
export const ELEVATION_DEG = 35;
export const Z_BASE = -1.5;

export const CONDITIONS = [
    "planar_2d",
    "sequential_2d_z",
    "fixed_xy_25d",
    "joint_free_xy_25d",
];
export const SHARING_CONDITIONS = [...CONDITIONS];
export const TRACING_CONDITIONS = [...CONDITIONS];

// Balanced 4x4 Williams Latin square for presentation order counterbalancing.
export const WILLIAMS_4X4 = [
    [0, 1, 3, 2],
    [1, 2, 0, 3],
    [2, 3, 1, 0],
    [3, 0, 2, 1],
];

// Blinded participant-facing display descriptions (never reveal optimization method names).
export const CONDITION_UI_LABELS = {
    planar_2d: "2D 平面ポリゴン表示",
    sequential_2d_z: "2.5D 斜め投影（底面射影・層ガイド付き）",
    fixed_xy_25d: "2.5D 斜め投影（底面射影・層ガイド付き）",
    joint_free_xy_25d: "2.5D 斜め投影（底面射影・層ガイド付き）",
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

export const NASA_TLX_DIMENSIONS = [
    {
        key: "mental",
        label: "知的・知覚的要求 (Mental Demand)",
        prompt: "課題の判別や探索にどの程度の思考・集中・視覚探索が必要でしたか？",
        low: "非常に小さい",
        high: "非常に大きい",
    },
    {
        key: "physical",
        label: "身体的要求 (Physical Demand)",
        prompt: "マウス操作やクリック作業などの身体的負担はどの程度でしたか？",
        low: "非常に小さい",
        high: "非常に大きい",
    },
    {
        key: "temporal",
        label: "時間的切迫感 (Temporal Demand)",
        prompt: "60 秒の制限時間に対して、時間的な焦りや切迫感をどの程度感じましたか？",
        low: "非常に小さい",
        high: "非常に大きい",
    },
    {
        key: "performance",
        label: "作業成績への不満度 (Performance)",
        prompt: "課題全体をどの程度うまく正確にこなせなかったと感じますか？（低いほど成功・高いほど失敗感）",
        low: "非常に良好（満足）",
        high: "非常に不良（不満）",
    },
    {
        key: "effort",
        label: "努力 (Effort)",
        prompt: "この水準の成績を達成するために、精神的・身体的にどれほど努力を要しましたか？",
        low: "非常に少ない",
        high: "非常に多い",
    },
    {
        key: "frustration",
        label: "フラストレーション (Frustration)",
        prompt: "作業中にイライラやストレス、迷い・困惑をどの程度感じましたか？",
        low: "非常に低い",
        high: "非常に高い",
    },
];

export function prepareStudyDataset(raw) {
    if (raw?.schema !== 4 || !Array.isArray(raw?.members) || !raw?.layouts) {
        throw new Error("4 条件データセット形式が不正です。");
    }
    const incidence = new Map();
    for (const [eid, vs] of raw.members) {
        if (!Number.isInteger(eid) || !Array.isArray(vs)) {
            throw new Error("メンバーシップデータ形式が不正です。");
        }
        incidence.set(eid, [...new Set(vs)]);
    }

    const layouts = new Map();
    for (const cond of CONDITIONS) {
        const block = raw.layouts[cond];
        if (!block || !Array.isArray(block.vertices) || !Array.isArray(block.edges)) {
            throw new Error(`条件 ${cond} のレイアウトデータが不足しています。`);
        }
        const vertices = new Map();
        const memberships = new Map();
        let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity;
        for (const [id, x, y] of block.vertices) {
            if (!Number.isInteger(id) || !Number.isFinite(x) || !Number.isFinite(y) || vertices.has(id)) {
                throw new Error(`条件 ${cond} の頂点座標に重複または不正値があります。`);
            }
            vertices.set(id, [x, y]);
            memberships.set(id, []);
            xMin = Math.min(xMin, x);
            xMax = Math.max(xMax, x);
            yMin = Math.min(yMin, y);
            yMax = Math.max(yMax, y);
        }
        const edges = new Map();
        for (const [id, layer, nodes] of block.edges) {
            if (!Number.isInteger(id) || !Number.isInteger(layer) || !Array.isArray(nodes)) {
                throw new Error(`条件 ${cond} のハイパーエッジデータ形式が不正です。`);
            }
            const members = [...new Set(nodes)];
            edges.set(id, { id, layer, nodes: [...nodes], members });
            for (const v of members) {
                if (!memberships.has(v)) throw new Error(`条件 ${cond} で存在しない頂点が参照されています。`);
                memberships.get(v).push(id);
            }
        }
        const extent = Math.max(xMax - xMin, yMax - yMin, 1e-6);
        layouts.set(cond, {
            condition: cond,
            vertices,
            edges,
            memberships,
            extent,
            step: extent / 100.0,
        });
    }

    return {
        dataset: raw.dataset ?? "dblp_tvcg",
        conditions: [...CONDITIONS],
        incidence,
        layouts,
        getLayout(cond) {
            const layout = layouts.get(cond);
            if (!layout) throw new Error(`未知の条件: ${cond}`);
            return layout;
        },
    };
}

export function membershipTruth(pair, incidence) {
    const [a, b] = pair;
    const setB = new Set(incidence.get(b) ?? []);
    return (incidence.get(a) ?? []).some((v) => setB.has(v)) ? "shared" : "disjoint";
}

export function tracingCandidatesForCondition(item, condition) {
    if (item.candidatesByCondition && Array.isArray(item.candidatesByCondition[condition])) {
        return item.candidatesByCondition[condition];
    }
    return item.candidates ?? [];
}

export function tracingContextForCondition(item, condition) {
    if (item.contextByCondition && Array.isArray(item.contextByCondition[condition])) {
        return item.contextByCondition[condition];
    }
    return item.context ?? [];
}

export function sharingContextForCondition(item, condition) {
    if (item.contextByCondition && Array.isArray(item.contextByCondition[condition])) {
        return item.contextByCondition[condition];
    }
    return item.context ?? [];
}

export function crowdingForCondition(item, condition) {
    if (item.crowdingByCondition && Number.isInteger(item.crowdingByCondition[condition])) {
        return item.crowdingByCondition[condition];
    }
    return item.crowding ?? 0;
}

export function tracingTruth(item, incidence, condition = null) {
    const cands = condition ? tracingCandidatesForCondition(item, condition) : (item.candidates ?? []);
    return cands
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

function resolveSharingTrial(row, condition) {
    return {
        ...row,
        task: "sharing",
        condition,
        context: sharingContextForCondition(row, condition),
        crowding: crowdingForCondition(row, condition),
    };
}

function resolveTracingTrial(row, condition) {
    return {
        ...row,
        task: "tracing",
        condition,
        candidates: tracingCandidatesForCondition(row, condition),
        context: tracingContextForCondition(row, condition),
        crowding: crowdingForCondition(row, condition),
    };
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

    const byCondSharing = (quartet) => {
        const map = new Map();
        quartet.forEach((row, j) => {
            const condIdx = (j + group) % 4;
            map.set(condIdx, resolveSharingTrial(row, SHARING_CONDITIONS[condIdx]));
        });
        return map;
    };

    const mSQ0 = byCondSharing(sQ0);
    const mDQ0 = byCondSharing(dQ0);
    const mSQ1 = byCondSharing(sQ1);
    const mDQ1 = byCondSharing(dQ1);

    const w0 = WILLIAMS_4X4[group];
    const w1 = WILLIAMS_4X4[(group + 2) % 4];

    const sharingTrials = [
        mSQ0.get(w0[0]), mDQ0.get(w0[1]), mSQ0.get(w0[2]), mDQ0.get(w0[3]),
        mDQ0.get(w0[0]), mSQ0.get(w0[1]), mDQ0.get(w0[2]), mSQ0.get(w0[3]),
        mDQ1.get(w1[0]), mSQ1.get(w1[1]), mDQ1.get(w1[2]), mSQ1.get(w1[3]),
        mSQ1.get(w1[0]), mDQ1.get(w1[1]), mSQ1.get(w1[2]), mDQ1.get(w1[3]),
    ];

    const deg2 = items.tracing
        .filter((r) => tracingTruth(r, incidence, TRACING_CONDITIONS[0]).length === 2)
        .sort(byTracingOrder);
    const deg3 = items.tracing
        .filter((r) => tracingTruth(r, incidence, TRACING_CONDITIONS[0]).length === 3)
        .sort(byTracingOrder);
    if (deg2.length !== 4 || deg3.length !== 4) {
        throw new Error("追跡課題は接続数2が4問・接続数3が4問である必要があります。");
    }

    const byCondTracing = (quartet) => {
        const map = new Map();
        quartet.forEach((row, j) => {
            const condIdx = (j + group) % 4;
            map.set(condIdx, resolveTracingTrial(row, TRACING_CONDITIONS[condIdx]));
        });
        return map;
    };

    const mT2 = byCondTracing(deg2);
    const mT3 = byCondTracing(deg3);
    const wTr = WILLIAMS_4X4[group];

    const tracingTrials = [
        mT2.get(wTr[0]), mT3.get(wTr[1]), mT2.get(wTr[2]), mT3.get(wTr[3]),
        mT3.get(wTr[0]), mT2.get(wTr[1]), mT3.get(wTr[2]), mT2.get(wTr[3]),
    ];

    return [...sharingTrials, ...tracingTrials];
}

export function computeNasaTlxScore(ratings) {
    let sum = 0;
    for (const dim of NASA_TLX_DIMENSIONS) {
        const val = Number(ratings?.[dim.key]);
        if (!Number.isFinite(val) || val < 0 || val > 100) {
            throw new Error(`NASA-TLX 項目 ${dim.key} の値が不正です: ${val}`);
        }
        sum += val;
    }
    return Math.round((sum / NASA_TLX_DIMENSIONS.length) * 100) / 100;
}

export function itemKey(item) {
    return item.id;
}
