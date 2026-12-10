const byId = (id) => document.getElementById(id);
const UI = {
    status: byId("status"),
    panes: byId("panes"),
    low: byId("layer-low"),
    high: byId("layer-high"),
    spacing: byId("spacing"),
    spacingValue: byId("spacing-value"),
    expand: byId("expand"),
    expandValue: byId("expand-value"),
    query: byId("node-query"),
    results: byId("node-results"),
    details: byId("node-details"),
    clear: byId("clear-node"),
    close: byId("remove-b"),
    reset: byId("reset-view"),
    focusZoom: byId("focus-zoom"),
    all: byId("all-layers"),
    theme: byId("theme-mode"),
    lang: byId("lang-mode"),
    xray: byId("xray-toggle"),
    cues: byId("cues-toggle"),
    opaque: byId("opaque-toggle"),
    fillet: byId("fillet-toggle"),
    hubPillars: byId("hub-pillars-toggle"),
    anonymize: byId("anonymize-toggle"),
    pierce: byId("pierce-toggle"),
    zghost: byId("zghost-toggle"),
    globalStyle: byId("global-style"),
    elevationPresets: byId("elevation-presets"),
    azimuthPresets: byId("azimuth-presets"),
    framing: byId("framing-mode"),
    cooptModeTitle: byId("coopt-mode-title"),
    cooptModeGroup: byId("coopt-mode-group"),
    cooptModeHint: byId("coopt-mode-hint"),
    abPresetSelect: byId("ab-preset-dataset"),
    loadAbPreset: byId("load-ab-preset"),
    mentalHints: byId("mental-hints-toggle"),
    modeDiffPanel: byId("mode-diff-panel"),
    modeDiffBody: byId("mode-diff-body"),
    focusAlignPanel: byId("focus-align-panel"),
    modeBadgeA: byId("mode-badge-a"),
    modeBadgeB: byId("mode-badge-b"),
};

const I18N = {
    ja: {
        locale: "ja-JP",
        title: "ハイパーグラフ層配置ビューア",
        openA: "配置 A を開く",
        openB: "配置 B を開く",
        openAAria: "配置 A の JSON",
        openBAria: "配置 B の JSON",
        closeB: "配置 B を閉じる",
        resetView: "視点を戻す",
        focusZoom: "1-hop 拡大",
        theme: "テーマ",
        themeAria: "カラーテーマ",
        themeLight: "ライト",
        themeDark: "ダーク",
        lang: "言語",
        langAria: "表示言語",
        langJa: "日本語",
        langEn: "English",
        sidebarAria: "表示と選択",
        styleTitle: "描画モード",
        styleGroupAria: "全ペインの描画モード",
        modeFill: "塗り＋輪郭",
        modeOutline: "輪郭強調",
        modeFocus: "1-hop Focus+Context",
        styleHint: "Focus+Context では選択頂点の所属辺と 1-hop 近傍のみを抽出し、遠方を除きます。",
        xray: "X-ray 透視",
        xrayTitle: "非所属面の向こうの柱も最前面に透視表示",
        cues: "2.5D 手掛かり",
        cuesTitle: "台座・層枠・側面目盛・z=0 射影を表示",
        opaque: "不透明スラブ",
        opaqueTitle: "Focus スラブを不透明ソリッド表示に切替",
        fillet: "角丸め (10%)",
        filletTitle: "多角形の角を控えめ（10%）に視覚角丸め",
        hubPillars: "上位ハブ柱",
        hubPillarsTitle: "全体俯瞰時に上位 8 ハブ頂点の淡い垂直柱を表示",
        anonymize: "匿名化",
        anonymizeTitle: "頂点・辺ラベルを V_id / E_id へ匿名化",
        pierce: "貫通リング",
        pierceTitle: "選択頂点の主柱が非所属ポリゴンを貫通する交点に警告リングを表示",
        zghost: "Z 帯ゴースト",
        zghostTitle: "Z スライス範囲外の層を極薄ゴーストで残し範囲内を強調",
        cameraTitle: "推奨視点プリセット",
        elevation: "仰角",
        elevationAria: "仰角プリセット",
        azimuth: "方位",
        azimuthAria: "方位プリセット",
        topPreset: "Top 90°",
        framing: "フレーミング",
        framingAria: "フレーミング基準",
        framingFull: "全体 (Full)",
        framingCore: "主コア (5–95%)",
        layersTitle: "表示するレイヤー",
        layersHint: "各配置の最下層を 0 に揃えます。",
        low: "下限",
        high: "上限",
        allLayers: "全範囲を表示",
        spacing: "層の間隔",
        expand: "Focus 帯 Z 展開",
        vertexTitle: "頂点を追跡",
        clearNode: "解除",
        queryLabel: "名前・ID で検索",
        queryPlaceholder: "頂点名または ID…",
        resultsAria: "追跡する頂点",
        vertexHint: "3D ステージや XY マップからも選択できます。",
        layoutPrefix: "配置 ",
        renderLabel: "描画",
        renderAria: (slot) => "配置 " + slot + " の描画モード",
        stageAria: (slot) => "配置 " + slot + " の層配置図",
        xyMap: "XY マップ",
        xyMapAria: (slot) => "配置 " + slot + " の XY マップ",
        legendDegreeTitle: "所属頂点数（未選択時）",
        legendDegreeScale: "少 → 多",
        legendFocus: "Focus 辺（Okabe-Ito）",
        legendCtx: "Context 辺",
        legendSocket: "接地ソケット",
        legendPierce: "貫通警告リング",
        anonymizedDataset: (slot) => "匿名化データ " + slot,
        loadingViewer: "ビューアを読み込み中…",
        loadingSlots: (slots) => "配置 " + slots.join("・") + " を読み込み中…",
        openError: (slot, msg) => "配置 " + slot + " を開けません。 " + msg,
        bootError: (msg) => "Three.js ビューアを起動できません。ローカル HTTP サーバー、WebGL 2、および vendor/three の読み込みを確認してください。 " + msg,
        errNeedArrays: "nodes と hyperedges の配列が必要です。",
        errInvalidNode: "頂点 ID の重複または無効な座標があります。",
        errInvalidEdge: "ハイパーエッジの ID、所属頂点、または高さが無効です。",
        errMissingNode: "存在しない頂点への参照があります。",
        errHeightRange: "配置の高さ範囲が大きすぎます。",
        errXYRange: "XY 座標の範囲が大きすぎます。",
        errSameOrigin: "同じ HTTP サーバー上の JSON を指定してください。",
        errHttp: (status) => "JSON の取得に失敗しました (HTTP " + status + ")。",
        counts: (visL, totL, intL, visE, totE, outlines, focusMode) =>
            visL + " / " + totL + (intL ? " 層" : " 高さ位置") + " · "
            + visE + " 辺 / " + totE + " 辺"
            + (outlines ? " · 輪郭のみ " + outlines + " 面" : "")
            + (focusMode ? " · 1-hop 抽出" : ""),
        detailHeading: (slot, count, span) => "配置 " + slot + " · " + count + " 辺 · スパン " + span,
        layerGroupSummary: (h, count) => h + " 層 · " + count + " 辺",
        layerGroupJoin: "、",
        memberPosInt: (h) => h + " 層",
        memberPosFloat: (h) => "高さ " + h,
        spanLabel: (minL, maxL, span, expand) =>
            (minL === maxL ? "L" + minL + " (幅 0)" : "L" + minL + "–L" + maxL + " (幅 " + span + ")")
            + (expand > 1.001 ? " " + expand.toFixed(1) + "×" : ""),
        cooptModeTitle: "2.5D 最適化モード",
        cooptModeGroupAria: "2.5D 最適化モードの切替",
        cooptBtnModeA: "Mode A · XY 保持 (μ>0)",
        cooptBtnModeB: "Mode B · 自由 XY (μ=0)",
        cooptBtnCompare: "Mode A vs B 比較",
        cooptHintDefault: "Mode A（XY 保持）と Mode B（自由 XY 共最適化）の切替・2 画面比較を行います。",
        cooptHintModeA: "Mode A（有界メンタルマップ）：入力 XY 近傍を保ちながら Z 層と微調整を共最適化します。",
        cooptHintModeB: "Mode B（自由 XY 2.5D）：0-shared 重なりを XY で解消し、Z 層数を圧縮します。",
        cooptHintCompare: "2 画面 A/B 比較：左右のレイヤー数・変位・k-NN 保存率・焦点エッジの整合を確認できます。",
        abPresetLabel: "比較プリセット",
        abPresetAria: "Mode A/B 比較プリセット",
        abPresetOptDblp: "dblp_tvcg (Mode A / B)",
        abPresetOptMarseille: "marseille_fixed (Mode A / B)",
        loadPresetBtn: "読込",
        mentalHintsLabel: "変位・整合ヒント",
        mentalHintsTitle: "2 画面比較時に選択頂点の変位ベクトルと焦点エッジ整合を表示",
        modeABadge: "Mode A · XY保持",
        modeBBadge: "Mode B · 自由XY",
        modeADesc: "Mode A：有界メンタルマップ・XY 保持型 2.5D",
        modeBDesc: "Mode B：自由 XY 2.5D 共最適化",
        modeDiffTitle: "A/B 差分・メンタルマップ",
        diffLayersK: "使用層数 K",
        diffPillarB: "柱の総長 B",
        diffDispMean: "平均 XY 変位",
        diffKnn5: "k-NN(5) 保存率",
        diffFocusVertex: (label, disp, knn) => label + " · 変位 " + disp + " · kNN " + knn,
        diffFocusSpan: (spanA, spanB) => "焦点 Z スパン: A=" + spanA + " / B=" + spanB,
        alignHeading: "焦点エッジ整合（クリックで強調）",
        alignMissing: "片側のみ",
    },
    en: {
        locale: "en-US",
        title: "Layered Hypergraph Visualization Viewer",
        openA: "Open Layout A",
        openB: "Open Layout B",
        openAAria: "Layout A JSON",
        openBAria: "Layout B JSON",
        closeB: "Close Layout B",
        resetView: "Reset View",
        focusZoom: "1-hop Zoom",
        theme: "Theme",
        themeAria: "Color theme",
        themeLight: "Light",
        themeDark: "Dark",
        lang: "Lang",
        langAria: "Interface language",
        langJa: "Japanese",
        langEn: "English",
        sidebarAria: "Display and selection",
        styleTitle: "Render Mode",
        styleGroupAria: "Render mode for all panes",
        modeFill: "Fill + Outline",
        modeOutline: "Outline Focus",
        modeFocus: "1-hop Focus+Context",
        styleHint: "Focus+Context extracts incident edges of the selected vertex and its 1-hop neighborhood.",
        xray: "X-ray Pillar",
        xrayTitle: "Render occluded pillar segments in foreground",
        cues: "2.5D Cues",
        cuesTitle: "Show base plinth, layer frames, Z-axis ticks, and z=0 footprints",
        opaque: "Opaque Slabs",
        opaqueTitle: "Switch focus polygons to opaque solid architectural slabs",
        fillet: "Fillet (10%)",
        filletTitle: "Apply subtle 10% visual corner rounding to polygon faces",
        hubPillars: "Hub Pillars",
        hubPillarsTitle: "Show faint vertical pillars for top-8 hub vertices in overview",
        anonymize: "Anonymize",
        anonymizeTitle: "Replace vertex and edge labels with V_id / E_id",
        pierce: "Pierce Rings",
        pierceTitle: "Highlight intersections where the selected vertex pillar pierces non-member polygons",
        zghost: "Z-Slice Ghost",
        zghostTitle: "Keep layers outside the active Z slice as faint ghosts while emphasizing the slice band",
        cameraTitle: "View Presets",
        elevation: "Elevation",
        elevationAria: "Elevation presets",
        azimuth: "Azimuth",
        azimuthAria: "Azimuth presets",
        topPreset: "Top 90°",
        framing: "Framing",
        framingAria: "Framing mode",
        framingFull: "Full bounds",
        framingCore: "Core (5–95%)",
        layersTitle: "Layers",
        layersHint: "Aligns the lowest layer of each layout to 0.",
        low: "Min",
        high: "Max",
        allLayers: "Show All Layers",
        spacing: "Layer Spacing",
        expand: "Focus Z-Expand",
        vertexTitle: "Track Vertex",
        clearNode: "Clear",
        queryLabel: "Search by name or ID",
        queryPlaceholder: "Vertex name or ID...",
        resultsAria: "Vertex to track",
        vertexHint: "Click any vertex in the 3D stage or XY map to select.",
        layoutPrefix: "Layout ",
        renderLabel: "Mode",
        renderAria: (slot) => "Layout " + slot + " render mode",
        stageAria: (slot) => "Layout " + slot + " layered 3D view",
        xyMap: "XY Map",
        xyMapAria: (slot) => "Layout " + slot + " XY map",
        legendDegreeTitle: "Edge cardinality (idle)",
        legendDegreeScale: "Low → High",
        legendFocus: "Focus edges (Okabe-Ito)",
        legendCtx: "Context edges",
        legendSocket: "Contact socket",
        legendPierce: "Pierce warning ring",
        anonymizedDataset: (slot) => "Anonymized " + slot,
        loadingViewer: "Loading viewer...",
        loadingSlots: (slots) => "Loading Layout " + slots.join(" & ") + "...",
        openError: (slot, msg) => "Cannot open Layout " + slot + ". " + msg,
        bootError: (msg) => "Failed to start Three.js viewer. Check local HTTP server, WebGL 2, and vendor/three assets. " + msg,
        errNeedArrays: "Both nodes and hyperedges arrays are required.",
        errInvalidNode: "Duplicate vertex ID or invalid coordinates.",
        errInvalidEdge: "Invalid hyperedge ID, member list, or layer.",
        errMissingNode: "Hyperedge references an unknown vertex.",
        errHeightRange: "Layer height range is too large.",
        errXYRange: "XY coordinate span is too large.",
        errSameOrigin: "Specify a JSON file served from the same HTTP origin.",
        errHttp: (status) => "Failed to fetch JSON (HTTP " + status + ").",
        counts: (visL, totL, intL, visE, totE, outlines, focusMode) =>
            visL + " / " + totL + (intL ? " layers" : " heights") + " · "
            + visE + " / " + totE + " edges"
            + (outlines ? " · " + outlines + " outline-only" : "")
            + (focusMode ? " · 1-hop" : ""),
        detailHeading: (slot, count, span) => "Layout " + slot + " · " + count + " edges · Span " + span,
        layerGroupSummary: (h, count) => "Layer " + h + " · " + count + " edges",
        layerGroupJoin: ", ",
        memberPosInt: (h) => "Layer " + h,
        memberPosFloat: (h) => "Height " + h,
        spanLabel: (minL, maxL, span, expand) =>
            (minL === maxL ? "L" + minL + " (span 0)" : "L" + minL + "–L" + maxL + " (span " + span + ")")
            + (expand > 1.001 ? " · " + expand.toFixed(1) + "×" : ""),
        cooptModeTitle: "2.5D Optimization Mode",
        cooptModeGroupAria: "Switch 2.5D optimization mode",
        cooptBtnModeA: "Mode A · Bounded XY (μ>0)",
        cooptBtnModeB: "Mode B · Free-XY (μ=0)",
        cooptBtnCompare: "Mode A vs B Compare",
        cooptHintDefault: "Switch between Mode A (XY-preserving) and Mode B (Free-XY co-opt) or compare side-by-side.",
        cooptHintModeA: "Mode A (Bounded Mental Map): co-optimizes Z layers while anchoring near input XY.",
        cooptHintModeB: "Mode B (Free-XY 2.5D): resolves 0-shared overlaps in XY and compresses Z layers.",
        cooptHintCompare: "Side-by-Side A/B: compare layer counts, XY displacement, k-NN preservation, and focus edges.",
        abPresetLabel: "Compare Preset",
        abPresetAria: "Mode A/B comparison preset",
        abPresetOptDblp: "dblp_tvcg (Mode A / B)",
        abPresetOptMarseille: "marseille_fixed (Mode A / B)",
        loadPresetBtn: "Load",
        mentalHintsLabel: "Mental-Map Hints",
        mentalHintsTitle: "Show vertex displacement vectors and focus-edge alignment in A/B compare mode",
        modeABadge: "Mode A · Bounded XY",
        modeBBadge: "Mode B · Free-XY",
        modeADesc: "Mode A: Bounded Mental Map XY-preserving 2.5D",
        modeBDesc: "Mode B: Free-XY 2.5D co-optimization",
        modeDiffTitle: "A/B Diff & Mental Map",
        diffLayersK: "Layers K",
        diffPillarB: "Pillar Sum B",
        diffDispMean: "Mean XY Disp",
        diffKnn5: "k-NN(5) Pres.",
        diffFocusVertex: (label, disp, knn) => label + " · Disp " + disp + " · kNN " + knn,
        diffFocusSpan: (spanA, spanB) => "Focus Z Span: A=" + spanA + " / B=" + spanB,
        alignHeading: "Focus Edge Alignment (click to highlight)",
        alignMissing: "single-pane",
    },
};

let currentLang = "ja";
const FORMATTERS = {
    ja: new Intl.NumberFormat("ja-JP", { maximumFractionDigits: 3 }),
    en: new Intl.NumberFormat("en-US", { maximumFractionDigits: 3 }),
};
function t() { return I18N[currentLang] ?? I18N.ja; }
function fmt(n) { return (FORMATTERS[currentLang] ?? FORMATTERS.ja).format(n); }

const OKABE_ITO = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#6A3D9A",
    "#B2182B", "#1B9E77", "#7570B3", "#A6761D", "#33A02C",
];

const THEMES = {
    light: {
        clear: "#f8fafc",
        palette: ["#64748b", "#2563eb", "#0284c7", "#0d9488", "#4f46e5"],
        context: "#94a3b8",
        contextFill: "#cbd5e1",
        pillar: "#be123c",
        pillarSub: "#64748b",
        hubPillar: "#be123c",
        socketOuter: "#ffffff",
        socketCore: "#ffffff",
        nodeFocus: "#334155",
        nodeShared: "#0f766e",
        pointIdle: "#475569",
        pointDim: "#94a3b8",
        plinthFill: "#edf2f7",
        plinthBorder: "#cbd5e1",
        cueFrame: "#cbd5e1",
        cueFrameFocus: "#94a3b8",
        cueAxis: "#64748b",
        cueText: "#334155",
        cueFootprint: "#94a3b8",
        cueDrop: "#be123c",
        overviewFocus: "#be123c",
        overviewContext: "#cbd5e1",
        overviewIdle: "#94a3b8",
        overviewPoint: "#475569",
        overviewRay: "#0284c7",
        mentalHint: "#0284c7",
        pierceCore: "#ffffff",
        pierceInner: "#f59e0b",
        pierceOuter: "#dc2626",
        pierceEdge: "#d97706",
        hemiSky: 0xffffff,
        hemiGround: 0xe2e8f0,
        hemiIntensity: 1.05,
        keyColor: 0xffffff,
        keyIntensity: 0.78,
        fillColor: 0xdbeafe,
        fillIntensity: 0.36,
    },
    dark: {
        clear: "#0b1120",
        palette: ["#60a5fa", "#38bdf8", "#2dd4bf", "#818cf8", "#c084fc"],
        context: "#64748b",
        contextFill: "#334155",
        pillar: "#fde047",
        pillarSub: "#94a3b8",
        hubPillar: "#fde047",
        socketOuter: "#0b1120",
        socketCore: "#0b1120",
        nodeFocus: "#f1f5f9",
        nodeShared: "#2dd4bf",
        pointIdle: "#cbd5e1",
        pointDim: "#64748b",
        plinthFill: "#131c31",
        plinthBorder: "#334155",
        cueFrame: "#334155",
        cueFrameFocus: "#64748b",
        cueAxis: "#64748b",
        cueText: "#cbd5e1",
        cueFootprint: "#475569",
        cueDrop: "#fde047",
        overviewFocus: "#fde047",
        overviewContext: "#334155",
        overviewIdle: "#64748b",
        overviewPoint: "#94a3b8",
        overviewRay: "#38bdf8",
        mentalHint: "#38bdf8",
        pierceCore: "#0b1120",
        pierceInner: "#fbbf24",
        pierceOuter: "#f87171",
        pierceEdge: "#fbbf24",
        hemiSky: 0xe2e8f0,
        hemiGround: 0x1e293b,
        hemiIntensity: 0.85,
        keyColor: 0xffffff,
        keyIntensity: 0.92,
        fillColor: 0x93c5fd,
        fillIntensity: 0.42,
    },
};

const LAYER_STEP = 0.01;
const ANGLES = { azimuth: Math.PI / 4, elevation: 35 * Math.PI / 180 };
const EPSILON = 1e-8;
const FILLET_RATIO = 0.10;
const FOCUS_SLAB_DEPTH = 0.0024;
const ONE_HOP_PAD = 0.02;

const MODE_AB_PRESETS = {
    dblp_tvcg: {
        mode_a: "results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_a_mu_mid/layout.json",
        mode_b: "results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_b_free_25d/layout.json",
    },
    marseille_fixed: {
        mode_a: "results/experiments/free_xy_coopt_01/pilot_v2/marseille_fixed/mode_a_mu_mid/layout.json",
        mode_b: "results/experiments/free_xy_coopt_01/pilot_v2/marseille_fixed/mode_b_free_25d/layout.json",
    },
};

function normalizeCooptMode(raw) {
    if (typeof raw !== "string") return null;
    const key = raw.trim().toLowerCase().replace(/-/g, "_");
    if (key === "mode_a" || key === "a" || key === "bounded" || key === "bounded_xy") return "mode_a";
    if (key === "mode_b" || key === "b" || key === "free" || key === "free_xy" || key === "free_25d") return "mode_b";
    if (key === "compare_ab" || key === "compare" || key === "ab") return "compare_ab";
    return null;
}

function inferModeFromText(text) {
    if (typeof text !== "string" || !text) return null;
    const s = text.toLowerCase();
    if (/(mode[_-]?a|mu[_-]?(mid|low|high)|bounded[_-]?xy|xy[_-]?preserved|greedy-input)/.test(s)) return "mode_a";
    if (/(mode[_-]?b|free[_-]?25d|free[_-]?xy|coopt[_-]?free)/.test(s)) return "mode_b";
    return null;
}

function inferViewMode(view) {
    if (!view || !view.data) return null;
    if (view.assignedMode === "mode_a" || view.assignedMode === "mode_b") return view.assignedMode;
    const payload = view.rawPayload;
    if (payload && typeof payload === "object") {
        const direct = inferModeFromText(payload.mode)
            || inferModeFromText(payload.level_id)
            || inferModeFromText(payload.metadata?.mode)
            || inferModeFromText(payload.meta?.mode)
            || inferModeFromText(payload.settings?.level_id);
        if (direct) return direct;
        const mu = payload.settings?.mu ?? payload.metadata?.mu ?? payload.mu;
        if (Number.isFinite(mu)) return mu > 0 ? "mode_a" : "mode_b";
    }
    return inferModeFromText(view.rawFilename);
}

function computePillarLengthSum(data) {
    if (!data) return 0;
    let total = 0;
    for (const node of data.nodes.values()) {
        if (!node.edges.length) continue;
        let lo = Infinity;
        let hi = -Infinity;
        for (const edge of node.edges) {
            lo = Math.min(lo, edge.height);
            hi = Math.max(hi, edge.height);
        }
        if (hi > lo) total += hi - lo;
    }
    return total;
}

function computeKnnPreservationForIndex(idx, normA, normB, k) {
    if (k <= 0 || normA.length <= 1) return 1.0;
    const topK = (coords) => {
        const [cx, cy] = coords[idx];
        const dists = [];
        for (let j = 0; j < coords.length; j++) {
            if (j === idx) continue;
            const dx = coords[j][0] - cx;
            const dy = coords[j][1] - cy;
            dists.push([dx * dx + dy * dy, j]);
        }
        dists.sort((a, b) => a[0] - b[0]);
        return new Set(dists.slice(0, k).map((item) => item[1]));
    };
    const setA = topK(normA);
    const setB = topK(normB);
    let hits = 0;
    for (const j of setA) {
        if (setB.has(j)) hits++;
    }
    return hits / k;
}

function computeABComparison(viewA, viewB) {
    if (!viewA?.data || !viewB?.data) return null;
    const dataA = viewA.data;
    const dataB = viewB.data;
    const kA = dataA.levels.size;
    const kB = dataB.levels.size;
    const bA = computePillarLengthSum(dataA);
    const bB = computePillarLengthSum(dataB);
    const boundsA = boundsOf([dataA]);
    const boundsB = boundsOf([dataB]);
    const common = [];
    const indexById = new Map();
    for (const nodeA of dataA.nodes.values()) {
        const nodeB = dataB.nodes.get(nodeA.id);
        if (!nodeB) continue;
        const idx = common.length;
        indexById.set(nodeA.id, idx);
        common.push([nodeA, nodeB]);
    }
    const normA = common.map(([nA]) => [(nA.x - boundsA.midX) / boundsA.span, (nA.y - boundsA.midY) / boundsA.span]);
    const normB = common.map(([, nB]) => [(nB.x - boundsB.midX) / boundsB.span, (nB.y - boundsB.midY) / boundsB.span]);
    const dispById = new Map();
    let dispSum = 0;
    let dispMax = 0;
    for (let i = 0; i < common.length; i++) {
        const d = Math.hypot(normB[i][0] - normA[i][0], normB[i][1] - normA[i][1]);
        dispById.set(common[i][0].id, d);
        dispSum += d;
        dispMax = Math.max(dispMax, d);
    }
    const dispMean = common.length ? dispSum / common.length : 0;
    const k = Math.min(5, Math.max(0, common.length - 1));
    let knnMean = 1.0;
    const knnById = new Map();
    if (k > 0) {
        const maxExact = 600;
        const step = common.length <= maxExact ? 1 : Math.ceil(common.length / 400);
        let knnSum = 0;
        let knnCount = 0;
        for (let i = 0; i < common.length; i += step) {
            const val = computeKnnPreservationForIndex(i, normA, normB, k);
            knnById.set(common[i][0].id, val);
            knnSum += val;
            knnCount++;
        }
        knnMean = knnCount ? knnSum / knnCount : 1.0;
    }
    const knnForNodeId = (id) => {
        if (k <= 0) return 1.0;
        if (knnById.has(id)) return knnById.get(id);
        const idx = indexById.get(id);
        if (idx === undefined) return null;
        const val = computeKnnPreservationForIndex(idx, normA, normB, k);
        knnById.set(id, val);
        return val;
    };
    return {
        kA,
        kB,
        deltaK: kB - kA,
        bA,
        bB,
        deltaB: bB - bA,
        commonCount: common.length,
        dispMean,
        dispMax,
        dispById,
        knnK: k,
        knnMean,
        knnForNodeId,
    };
}

function adaptiveLayerStep(maxHeight) {
    if (!Number.isFinite(maxHeight) || maxHeight <= 0) return 0.03;
    if (maxHeight <= 15) return Math.min(0.055, Math.max(0.024, 0.48 / maxHeight));
    return Math.min(0.032, Math.max(0.016, 0.75 / maxHeight));
}

function compareIncidentEdges(a, b) {
    if (b.members.length !== a.members.length) return b.members.length - a.members.length;
    return String(a.id).localeCompare(String(b.id), undefined, { numeric: true });
}

function dataset(payload, anonymize = false) {
    if (!Array.isArray(payload?.nodes) || !Array.isArray(payload.hyperedges)) {
        throw new Error(t().errNeedArrays);
    }
    const validId = (id) => Number.isSafeInteger(id) || (typeof id === "string" && id.length > 0);
    const labelOf = (item, prefix) => {
        if (anonymize) return prefix + "_" + String(item.id);
        if (typeof item.label === "string") return item.label;
        return typeof item.name === "string" ? item.name : String(item.id);
    };
    const nodes = new Map();
    const selectable = new Map();
    for (const node of payload.nodes) {
        if (!validId(node?.id) || !Number.isFinite(node.x) || !Number.isFinite(node.y) || nodes.has(node.id)) {
            throw new Error(t().errInvalidNode);
        }
        const label = labelOf(node, "V");
        const key = JSON.stringify([node.id, label]);
        const entry = { id: node.id, label, key, x: node.x, y: node.y, edges: [] };
        nodes.set(node.id, entry);
        selectable.set(key, entry);
    }
    const edges = [];
    const edgeIds = new Set();
    let min = Infinity;
    let max = -Infinity;
    let maxDegree = 1;
    for (const edge of payload.hyperedges) {
        if (!validId(edge?.id) || edgeIds.has(edge.id) || !Array.isArray(edge.nodes) || !Number.isFinite(edge.layer)) {
            throw new Error(t().errInvalidEdge);
        }
        edgeIds.add(edge.id);
        const boundary = edge.nodes.map((id) => nodes.get(id));
        if (boundary.some((node) => !node)) throw new Error(t().errMissingNode);
        const members = Array.from(new Set(boundary));
        const rounded = Math.round(edge.layer);
        const level = Math.abs(edge.layer - rounded) <= EPSILON ? rounded : edge.layer;
        const renderCoords = Array.isArray(edge.render_polygon) && edge.render_polygon.length >= 3
            ? edge.render_polygon
                .filter((pt) => Array.isArray(pt) && pt.length >= 2 && Number.isFinite(pt[0]) && Number.isFinite(pt[1]))
                .map((pt) => ({ x: pt[0], y: pt[1] }))
            : null;
        const entry = {
            id: edge.id,
            label: labelOf(edge, "E"),
            level,
            members,
            boundary: members.length > 2 ? boundary : members,
            renderCoords: renderCoords && renderCoords.length >= 3 ? renderCoords : null,
        };
        edges.push(entry);
        for (const node of members) node.edges.push(entry);
        min = Math.min(min, level);
        max = Math.max(max, level);
        maxDegree = Math.max(maxDegree, members.length);
    }
    if (!edges.length) min = max = 0;
    if (!Number.isFinite(max - min)) throw new Error(t().errHeightRange);
    for (const edge of edges) edge.height = edge.level - min;
    return {
        nodes,
        selectable,
        edges,
        maxHeight: max - min,
        maxDegree,
        levels: new Set(edges.map((edge) => edge.height)),
        integerLevels: edges.every((edge) => Number.isInteger(edge.level)),
    };
}

function notify(message, isError = false) {
    UI.status.textContent = message;
    UI.status.classList.toggle("error", isError);
}

function largestComponentNodes(item) {
    const all = Array.from(item.nodes.values());
    if (all.length < 10) return all;
    const visited = new Set();
    let best = [];
    for (const start of all) {
        if (visited.has(start)) continue;
        const comp = [];
        const queue = [start];
        visited.add(start);
        while (queue.length) {
            const cur = queue.shift();
            comp.push(cur);
            for (const edge of cur.edges) {
                for (const nb of edge.members) {
                    if (!visited.has(nb)) {
                        visited.add(nb);
                        queue.push(nb);
                    }
                }
            }
        }
        if (comp.length > best.length) best = comp;
    }
    return best.length >= Math.max(4, all.length * 0.5) ? best : all;
}

function quantileSorted(sorted, q) {
    if (!sorted.length) return 0;
    const pos = (sorted.length - 1) * q;
    const lo = Math.floor(pos);
    const hi = Math.ceil(pos);
    if (lo === hi) return sorted[lo];
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
}

function boundsOf(data) {
    const bounds = { left: Infinity, right: -Infinity, bottom: Infinity, top: -Infinity, degree: 1, height: 0 };
    const coreXs = [];
    const coreYs = [];
    for (const item of data) {
        bounds.degree = Math.max(bounds.degree, item.maxDegree);
        bounds.height = Math.max(bounds.height, item.maxHeight);
        for (const point of item.nodes.values()) {
            bounds.left = Math.min(bounds.left, point.x);
            bounds.right = Math.max(bounds.right, point.x);
            bounds.bottom = Math.min(bounds.bottom, point.y);
            bounds.top = Math.max(bounds.top, point.y);
        }
        for (const point of largestComponentNodes(item)) {
            coreXs.push(point.x);
            coreYs.push(point.y);
        }
    }
    if (!Number.isFinite(bounds.left)) bounds.left = bounds.right = bounds.bottom = bounds.top = 0;
    const width = bounds.right - bounds.left;
    const height = bounds.top - bounds.bottom;
    if (!Number.isFinite(Math.max(width, height))) throw new Error(t().errXYRange);
    const span = Math.max(width, height) || 1;
    const midX = bounds.left + width / 2;
    const midY = bounds.bottom + height / 2;
    const halfX = width / (2 * span);
    const halfY = height / (2 * span);

    let core = {
        left: bounds.left,
        right: bounds.right,
        bottom: bounds.bottom,
        top: bounds.top,
        normMidX: 0,
        normMidY: 0,
        halfX,
        halfY,
        minX: -halfX,
        maxX: halfX,
        minY: -halfY,
        maxY: halfY,
        scale: 1,
    };
    if (coreXs.length >= 10 && span > EPSILON) {
        coreXs.sort((a, b) => a - b);
        coreYs.sort((a, b) => a - b);
        const qx0 = quantileSorted(coreXs, 0.05);
        const qx1 = quantileSorted(coreXs, 0.95);
        const qy0 = quantileSorted(coreYs, 0.05);
        const qy1 = quantileSorted(coreYs, 0.95);
        const qSpan = Math.max(qx1 - qx0, qy1 - qy0);
        if (qSpan > EPSILON) {
            const padCore = qSpan * 0.12;
            const cLeft = Math.max(bounds.left, qx0 - padCore);
            const cRight = Math.min(bounds.right, qx1 + padCore);
            const cBottom = Math.max(bounds.bottom, qy0 - padCore);
            const cTop = Math.min(bounds.top, qy1 + padCore);
            const cWidth = Math.max(EPSILON, cRight - cLeft);
            const cHeight = Math.max(EPSILON, cTop - cBottom);
            const cSpan = Math.max(cWidth, cHeight);
            const scale = Math.min(1, Math.max(0.12, cSpan / span));
            const cMidX = (cLeft + cRight) / 2;
            const cMidY = (cBottom + cTop) / 2;
            const normMidX = (cMidX - midX) / span;
            const normMidY = (cMidY - midY) / span;
            const cHalfX = cWidth / (2 * span);
            const cHalfY = cHeight / (2 * span);
            core = {
                left: cLeft,
                right: cRight,
                bottom: cBottom,
                top: cTop,
                normMidX,
                normMidY,
                halfX: cHalfX,
                halfY: cHalfY,
                minX: normMidX - cHalfX,
                maxX: normMidX + cHalfX,
                minY: normMidY - cHalfY,
                maxY: normMidY + cHalfY,
                scale,
            };
        }
    }
    return {
        ...bounds,
        midX,
        midY,
        span,
        halfX,
        halfY,
        core,
    };
}

function orientation(a, b, c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

function crossing(a, b, c, d) {
    if (Math.max(a.x, b.x) < Math.min(c.x, d.x) || Math.max(c.x, d.x) < Math.min(a.x, b.x)
        || Math.max(a.y, b.y) < Math.min(c.y, d.y) || Math.max(c.y, d.y) < Math.min(a.y, b.y)) {
        return false;
    }
    return orientation(a, b, c) * orientation(a, b, d) <= 0
        && orientation(c, d, a) * orientation(c, d, b) <= 0;
}

function simpleRing(points) {
    const size = points.length;
    for (let i = 0; i < size; i++) {
        for (let j = i + 2; j < size; j++) {
            if (i === 0 && j === size - 1) continue;
            if (crossing(points[i], points[(i + 1) % size], points[j], points[(j + 1) % size])) return false;
        }
    }
    return true;
}

function cleanRing(points) {
    const out = [];
    for (const pt of points) {
        if (!out.length || Math.hypot(pt.x - out.at(-1).x, pt.y - out.at(-1).y) > 1e-6) {
            out.push(pt);
        }
    }
    if (out.length > 1 && Math.hypot(out[0].x - out.at(-1).x, out[0].y - out.at(-1).y) <= 1e-6) {
        out.pop();
    }
    return out;
}

function buildFilletedRing(THREE, ring, ratio = FILLET_RATIO, steps = 3) {
    if (ring.length < 3 || ratio <= 0) return ring;
    const n = ring.length;
    const out = [];
    for (let i = 0; i < n; i++) {
        const prev = ring[(i - 1 + n) % n];
        const curr = ring[i];
        const next = ring[(i + 1) % n];
        const d1x = prev.x - curr.x;
        const d1y = prev.y - curr.y;
        const d2x = next.x - curr.x;
        const d2y = next.y - curr.y;
        const l1 = Math.hypot(d1x, d1y);
        const l2 = Math.hypot(d2x, d2y);
        if (l1 < 1e-6 || l2 < 1e-6) {
            out.push(curr);
            continue;
        }
        const u1x = d1x / l1;
        const u1y = d1y / l1;
        const u2x = d2x / l2;
        const u2y = d2y / l2;
        const cosAngle = u1x * u2x + u1y * u2y;
        if (cosAngle < -0.995) {
            out.push(curr);
            continue;
        }
        const cut = Math.min(l1, l2) * Math.min(ratio, 0.25);
        const ax = curr.x + u1x * cut;
        const ay = curr.y + u1y * cut;
        const bx = curr.x + u2x * cut;
        const by = curr.y + u2y * cut;
        for (let s = 0; s <= steps; s++) {
            const u = s / steps;
            const omt = 1 - u;
            const px = omt * omt * ax + 2 * omt * u * curr.x + u * u * bx;
            const py = omt * omt * ay + 2 * omt * u * curr.y + u * u * by;
            out.push(new THREE.Vector3(px, py, 0));
        }
    }
    const cleaned = cleanRing(out);
    if (cleaned.length >= 3 && simpleRing(cleaned)) return cleaned;
    return ring;
}

function makeShapeFromRing(THREE, ring) {
    let pts = ring.map(({ x, y }) => new THREE.Vector2(x, y));
    if (THREE.ShapeUtils.area(pts) < 0) pts = pts.reverse();
    if (typeof THREE.Shape === "function") {
        return new THREE.Shape(pts);
    }
    return null;
}

function makeLine(THREE, points, color, opacity, closed = false, dashed = false, role = null) {
    const geometry = new THREE.BufferGeometry().setFromPoints(points);
    const material = dashed
        ? new THREE.LineDashedMaterial({ color, transparent: true, opacity, depthWrite: false, dashSize: 0.011, gapSize: 0.007 })
        : new THREE.LineBasicMaterial({ color, transparent: true, opacity, depthWrite: false });
    const line = closed ? new THREE.LineLoop(geometry, material) : new THREE.Line(geometry, material);
    if (dashed) line.computeLineDistances();
    if (role) line.userData.role = role;
    return line;
}

function makeMesh(THREE, geometry, color, opacity, vertexColors = false, role = null) {
    const material = new THREE.MeshBasicMaterial({
        color: vertexColors ? 0xffffff : color,
        vertexColors,
        transparent: opacity < 1 || true,
        opacity,
        side: THREE.DoubleSide,
        depthWrite: false,
        forceSinglePass: true,
    });
    const mesh = new THREE.Mesh(geometry, material);
    if (role) mesh.userData.role = role;
    return mesh;
}

function makeStandardMaterial(THREE, opts) {
    if (typeof THREE.MeshStandardMaterial === "function") {
        return new THREE.MeshStandardMaterial(opts);
    }
    return new THREE.MeshBasicMaterial({
        color: opts.color ?? 0xffffff,
        transparent: opts.transparent ?? false,
        opacity: opts.opacity ?? 1,
        side: opts.side ?? THREE.DoubleSide,
        depthWrite: opts.depthWrite ?? true,
    });
}

function triangleGeometry(THREE, points, triangles) {
    const geometry = new THREE.BufferGeometry().setFromPoints(points);
    geometry.setIndex(triangles.flat());
    if (typeof geometry.computeVertexNormals === "function") geometry.computeVertexNormals();
    return geometry;
}

function makeFlatFaceGeometry(THREE, ring) {
    const shape = makeShapeFromRing(THREE, ring);
    if (shape && typeof THREE.ShapeGeometry === "function") {
        return new THREE.ShapeGeometry(shape);
    }
    const polygon = ring.map(({ x, y }) => new THREE.Vector2(x, y));
    const triangles = THREE.ShapeUtils.triangulateShape(polygon, []);
    return triangleGeometry(THREE, ring, triangles);
}

function makeExtrudedSlabGeometry(THREE, ring, depth = FOCUS_SLAB_DEPTH) {
    const shape = makeShapeFromRing(THREE, ring);
    if (shape && typeof THREE.ExtrudeGeometry === "function") {
        let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
        for (const p of ring) {
            minX = Math.min(minX, p.x);
            maxX = Math.max(maxX, p.x);
            minY = Math.min(minY, p.y);
            maxY = Math.max(maxY, p.y);
        }
        const minDim = Math.max(1e-4, Math.min(maxX - minX, maxY - minY));
        const bevel = Math.min(0.00042, minDim * 0.06);
        const geom = new THREE.ExtrudeGeometry(shape, {
            depth,
            bevelEnabled: bevel >= 0.00008,
            bevelThickness: bevel,
            bevelSize: bevel,
            bevelSegments: 2,
            curveSegments: 4,
        });
        if (typeof geom.translate === "function") geom.translate(0, 0, -depth / 2);
        return geom;
    }
    return makeFlatFaceGeometry(THREE, ring);
}

/**
 * Build a 3D triangle-strip outline ribbon around a closed polygon ring.
 * Avoids 1px LineBasicMaterial limitations on high-DPI displays.
 * When dualZ > 0, places ribbons at both +dualZ and -dualZ in one BufferGeometry.
 */
function makePolygonRibbonGeometry(THREE, ring, halfWidth, dualZ = 0) {
    const n = ring.length;
    if (n < 2) return new THREE.BufferGeometry();
    const normals = [];
    for (let i = 0; i < n; i++) {
        const a = ring[i];
        const b = ring[(i + 1) % n];
        const dx = b.x - a.x;
        const dy = b.y - a.y;
        const len = Math.hypot(dx, dy) || 1;
        normals.push({ x: -dy / len, y: dx / len });
    }
    const miters = [];
    for (let i = 0; i < n; i++) {
        const nPrev = normals[(i - 1 + n) % n];
        const nNext = normals[i];
        let mx = nPrev.x + nNext.x;
        let my = nPrev.y + nNext.y;
        const mLen = Math.hypot(mx, my);
        if (mLen < 1e-5) {
            mx = nNext.x;
            my = nNext.y;
        } else {
            mx /= mLen;
            my /= mLen;
        }
        const denom = Math.max(mx * nNext.x + my * nNext.y, 0.36);
        const scale = Math.min(2.4, 1 / denom) * halfWidth;
        miters.push({ x: mx * scale, y: my * scale });
    }

    const zOffsets = dualZ > 0 ? [dualZ, -dualZ] : [0.00018];
    const positions = [];
    const indices = [];
    let baseOffset = 0;
    for (const z of zOffsets) {
        for (let i = 0; i < n; i++) {
            const p = ring[i];
            const m = miters[i];
            positions.push(p.x + m.x, p.y + m.y, z);
            positions.push(p.x - m.x, p.y - m.y, z);
        }
        for (let i = 0; i < n; i++) {
            const next = (i + 1) % n;
            const a = baseOffset + i * 2;
            const b = baseOffset + i * 2 + 1;
            const c = baseOffset + next * 2;
            const d = baseOffset + next * 2 + 1;
            indices.push(a, b, d, a, d, c);
        }
        baseOffset += n * 2;
    }
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
    geometry.setIndex(indices);
    if (typeof geometry.computeVertexNormals === "function") geometry.computeVertexNormals();
    return geometry;
}

/**
 * Build a refined slender 2-vertex edge strip (correcting oversized binary edge inversion).
 */
function makeBinaryEdgeGeometry(THREE, a, b, halfWidth, depth = 0) {
    const dx = b.x - a.x;
    const dy = b.y - a.y;
    const len = Math.hypot(dx, dy) || 1;
    const nx = (-dy / len) * halfWidth;
    const ny = (dx / len) * halfWidth;
    const quad = [
        new THREE.Vector3(a.x + nx, a.y + ny, 0),
        new THREE.Vector3(b.x + nx, b.y + ny, 0),
        new THREE.Vector3(b.x - nx, b.y - ny, 0),
        new THREE.Vector3(a.x - nx, a.y - ny, 0),
    ];
    if (depth > 0) {
        const shape = makeShapeFromRing(THREE, quad);
        if (shape && typeof THREE.ExtrudeGeometry === "function") {
            const geom = new THREE.ExtrudeGeometry(shape, {
                depth,
                bevelEnabled: true,
                bevelThickness: Math.min(0.00025, halfWidth * 0.25),
                bevelSize: Math.min(0.00025, halfWidth * 0.25),
                bevelSegments: 1,
            });
            if (typeof geom.translate === "function") geom.translate(0, 0, -depth / 2);
            return geom;
        }
    }
    return triangleGeometry(THREE, quad, [[0, 1, 2], [0, 2, 3]]);
}

function makeZAlignedCylinderGeometry(THREE, radius, length, radialSegments = 16, openEnded = false) {
    if (typeof THREE.CylinderGeometry === "function") {
        const geom = new THREE.CylinderGeometry(radius, radius, length, radialSegments, 1, openEnded);
        if (typeof geom.rotateX === "function") geom.rotateX(Math.PI / 2);
        return geom;
    }
    return new THREE.BufferGeometry().setFromPoints([
        new THREE.Vector3(0, 0, -length / 2),
        new THREE.Vector3(0, 0, length / 2),
    ]);
}

function makeContactSocketGeometry(THREE) {
    const segments = 24;
    const rings = [
        { inner: 0.0, outer: 0.0022, color: "core" },
        { inner: 0.0022, outer: 0.0056, color: "ring" },
        { inner: 0.0056, outer: 0.0084, color: "outer" },
    ];
    const positions = [];
    const colors = [];
    const roles = [];
    const indices = [];
    let vertexOffset = 0;
    for (const band of rings) {
        for (let i = 0; i < segments; i++) {
            const theta = (i / segments) * 2 * Math.PI;
            const c = Math.cos(theta);
            const s = Math.sin(theta);
            positions.push(band.inner * c, band.inner * s, 0);
            positions.push(band.outer * c, band.outer * s, 0);
            colors.push(1, 1, 1, 1, 1, 1);
            roles.push(band.color, band.color);
        }
        for (let i = 0; i < segments; i++) {
            const next = (i + 1) % segments;
            const a = vertexOffset + i * 2;
            const b = vertexOffset + i * 2 + 1;
            const c = vertexOffset + next * 2;
            const d = vertexOffset + next * 2 + 1;
            indices.push(a, b, d, a, d, c);
        }
        vertexOffset += segments * 2;
    }
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
    geometry.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
    geometry.setIndex(indices);
    geometry.userData.roles = roles;
    return geometry;
}

function recolorContactSocket(THREE, geometry, outerHex, ringHex, coreHex) {
    const palette = {
        outer: new THREE.Color(outerHex),
        ring: new THREE.Color(ringHex),
        core: new THREE.Color(coreHex),
    };
    const attr = geometry.getAttribute("color");
    const roles = geometry.userData.roles;
    for (let i = 0; i < roles.length; i++) {
        const col = palette[roles[i]];
        attr.setXYZ(i, col.r, col.g, col.b);
    }
    attr.needsUpdate = true;
}

function pointOnSegment2D(px, py, ax, ay, bx, by, eps = 1e-6) {
    const abx = bx - ax;
    const aby = by - ay;
    const apx = px - ax;
    const apy = py - ay;
    const len = Math.hypot(abx, aby);
    if (len <= eps) return Math.hypot(apx, apy) <= eps;
    const cross = Math.abs(abx * apy - aby * apx);
    if (cross / len > eps) return false;
    const dot = apx * abx + apy * aby;
    return dot >= -eps * len && dot <= len * len + eps * len;
}

function pointStrictlyInRing(px, py, ring) {
    const n = ring ? ring.length : 0;
    if (n < 3) return false;
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (let i = 0; i < n; i++) {
        const p = ring[i];
        if (p.x < minX) minX = p.x;
        if (p.x > maxX) maxX = p.x;
        if (p.y < minY) minY = p.y;
        if (p.y > maxY) maxY = p.y;
    }
    if (px < minX - 1e-7 || px > maxX + 1e-7 || py < minY - 1e-7 || py > maxY + 1e-7) return false;
    let inside = false;
    for (let i = 0, j = n - 1; i < n; j = i++) {
        const a = ring[i];
        const b = ring[j];
        if (pointOnSegment2D(px, py, a.x, a.y, b.x, b.y, 1e-6)) return false;
        const intersect = ((a.y > py) !== (b.y > py))
            && (px < ((b.x - a.x) * (py - a.y)) / (b.y - a.y) + a.x);
        if (intersect) inside = !inside;
    }
    return inside;
}

function makePierceRingGeometry(THREE) {
    const segments = 32;
    const bands = [
        { inner: 0.0038, outer: 0.0050, color: "core" },
        { inner: 0.0050, outer: 0.0086, color: "inner" },
        { inner: 0.0086, outer: 0.0114, color: "outer" },
    ];
    const positions = [];
    const colors = [];
    const roles = [];
    const indices = [];
    let vertexOffset = 0;
    for (const band of bands) {
        for (let i = 0; i < segments; i++) {
            const theta = (i / segments) * 2 * Math.PI;
            const c = Math.cos(theta);
            const s = Math.sin(theta);
            positions.push(band.inner * c, band.inner * s, 0);
            positions.push(band.outer * c, band.outer * s, 0);
            colors.push(1, 1, 1, 1, 1, 1);
            roles.push(band.color, band.color);
        }
        for (let i = 0; i < segments; i++) {
            const next = (i + 1) % segments;
            const a = vertexOffset + i * 2;
            const b = vertexOffset + i * 2 + 1;
            const c = vertexOffset + next * 2;
            const d = vertexOffset + next * 2 + 1;
            indices.push(a, b, d, a, d, c);
        }
        vertexOffset += segments * 2;
    }
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
    geometry.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
    geometry.setIndex(indices);
    geometry.userData.roles = roles;
    return geometry;
}

function recolorPierceRing(THREE, geometry, coreHex, innerHex, outerHex) {
    const palette = {
        core: new THREE.Color(coreHex),
        inner: new THREE.Color(innerHex),
        outer: new THREE.Color(outerHex),
    };
    const attr = geometry.getAttribute("color");
    const roles = geometry.userData.roles;
    for (let i = 0; i < roles.length; i++) {
        const col = palette[roles[i]];
        attr.setXYZ(i, col.r, col.g, col.b);
    }
    attr.needsUpdate = true;
}

function makeCirclePoints(THREE, radius, segments = 32) {
    const pts = [];
    for (let i = 0; i < segments; i++) {
        const theta = (i / segments) * 2 * Math.PI;
        pts.push(new THREE.Vector3(radius * Math.cos(theta), radius * Math.sin(theta), 0));
    }
    return pts;
}

function makeTextSprite(THREE, text, colorHex, opts = {}) {
    const width = opts.width ?? 160;
    const height = opts.height ?? 48;
    const align = opts.align ?? "right";
    const font = opts.font ?? "600 22px 'Inter', system-ui, 'Yu Gothic UI', sans-serif";
    const canvas = document.createElement("canvas");
    canvas.width = width;
    canvas.height = height;
    const ctx = canvas.getContext("2d");
    ctx.clearRect(0, 0, width, height);
    if (opts.bg) {
        ctx.fillStyle = opts.bg;
        ctx.fillRect(2, 6, width - 4, height - 12);
    }
    ctx.font = font;
    ctx.textAlign = align;
    ctx.textBaseline = "middle";
    ctx.fillStyle = colorHex;
    const tx = align === "right" ? width - 8 : (align === "left" ? 8 : width / 2);
    ctx.fillText(text, tx, height / 2);
    const texture = new THREE.CanvasTexture(canvas);
    texture.needsUpdate = true;
    const material = new THREE.SpriteMaterial({ map: texture, transparent: true, depthWrite: false });
    const sprite = new THREE.Sprite(material);
    const scaleX = opts.scaleX ?? (0.095 * (width / 140));
    const scaleY = opts.scaleY ?? 0.032;
    sprite.scale.set(scaleX, scaleY, 1);
    sprite.userData.role = opts.role ?? "layer_bracket";
    return sprite;
}

function baseGlyphs(THREE, edge, xy, color, useFillet = false) {
    const sourcePoints = edge.renderCoords && edge.members.length > 2
        ? edge.renderCoords.map((pt) => new THREE.Vector3(...xy(pt), 0))
        : edge.boundary.map((node) => new THREE.Vector3(...xy(node), 0));
    if (!sourcePoints.length) {
        return { objects: [], outlineOnly: false, ring: [], rawRing: [], kind: "empty" };
    }
    if (sourcePoints.length === 1 || (sourcePoints.length === 2 && sourcePoints[0].equals(sourcePoints[1]))) {
        const marker = makeMesh(THREE, new THREE.RingGeometry(0.0018, 0.0044, 20), color, 0.88, false, "face_outline");
        marker.position.x = sourcePoints[0].x;
        marker.position.y = sourcePoints[0].y;
        marker.userData.facePart = "glyph";
        return { objects: [marker], outlineOnly: false, ring: [sourcePoints[0]], rawRing: [sourcePoints[0]], kind: "unary" };
    }
    if (sourcePoints.length === 2) {
        const [a, b] = sourcePoints;
        const mat = makeStandardMaterial(THREE, {
            color,
            roughness: 0.58,
            metalness: 0.04,
            transparent: true,
            opacity: 0.82,
            side: THREE.DoubleSide,
            depthWrite: false,
        });
        const ribbon = new THREE.Mesh(makeBinaryEdgeGeometry(THREE, a, b, 0.0011, 0), mat);
        ribbon.userData.facePart = "glyph";
        ribbon.userData.role = "face_outline";
        return { objects: [ribbon], outlineOnly: false, ring: sourcePoints, rawRing: sourcePoints, kind: "binary" };
    }
    const rawRing = cleanRing(sourcePoints);
    const ring = useFillet ? buildFilletedRing(THREE, rawRing, FILLET_RATIO, 3) : rawRing;
    const outlineGeom = makePolygonRibbonGeometry(THREE, ring, 0.00105, 0);
    const outlineMat = new THREE.MeshBasicMaterial({
        color,
        transparent: true,
        opacity: 0.82,
        side: THREE.DoubleSide,
        depthWrite: false,
    });
    const outline = new THREE.Mesh(outlineGeom, outlineMat);
    outline.userData.facePart = "boundary";
    outline.userData.role = "face_outline";

    const polygon = ring.map(({ x, y }) => new THREE.Vector2(x, y));
    if (ring.length >= 3 && THREE.ShapeUtils.area(polygon) !== 0 && simpleRing(ring)) {
        const fillGeom = makeFlatFaceGeometry(THREE, ring);
        const fill = makeMesh(THREE, fillGeom, color, 0.16, false, "face_fill");
        fill.userData.facePart = "fill";
        return { objects: [fill, outline], outlineOnly: false, ring, rawRing, kind: "polygon" };
    }
    return { objects: [outline], outlineOnly: true, ring, rawRing, kind: "outline" };
}

function buildFocusGlyphs(THREE, entry, color, opaqueSlab, outlineMode, zghostBand = false) {
    const { kind, ring } = entry;
    if (kind === "empty" || !ring.length) return [];
    if (kind === "unary") {
        const mat = makeStandardMaterial(THREE, {
            color,
            emissive: color,
            emissiveIntensity: 0.22,
            roughness: 0.45,
            metalness: 0.05,
            transparent: !opaqueSlab,
            opacity: 0.96,
            side: THREE.DoubleSide,
            depthWrite: opaqueSlab,
        });
        const marker = new THREE.Mesh(new THREE.RingGeometry(0.0020, 0.0052, 24), mat);
        marker.position.x = ring[0].x;
        marker.position.y = ring[0].y;
        marker.userData.facePart = "glyph";
        marker.userData.role = "face_outline";
        marker.userData.isFocus = true;
        return [marker];
    }
    if (kind === "binary") {
        const [a, b] = ring;
        const mat = makeStandardMaterial(THREE, {
            color,
            emissive: color,
            emissiveIntensity: 0.14,
            roughness: 0.56,
            metalness: 0.05,
            transparent: !opaqueSlab,
            opacity: opaqueSlab ? 1.0 : (zghostBand ? 0.96 : 0.92),
            side: THREE.DoubleSide,
            depthWrite: opaqueSlab,
        });
        const strip = new THREE.Mesh(makeBinaryEdgeGeometry(THREE, a, b, 0.00155, 0.0014), mat);
        strip.userData.facePart = "glyph";
        strip.userData.role = "face_outline";
        strip.userData.isFocus = true;
        return [strip];
    }
    const objects = [];
    const fillOpacity = opaqueSlab ? 1.0 : (zghostBand ? (outlineMode ? 0.22 : 0.62) : (outlineMode ? 0.12 : 0.36));
    if (kind === "polygon") {
        const slabGeom = makeExtrudedSlabGeometry(THREE, ring, FOCUS_SLAB_DEPTH);
        const slabMat = makeStandardMaterial(THREE, {
            color,
            emissive: color,
            emissiveIntensity: opaqueSlab ? 0.07 : 0.09,
            roughness: 0.62,
            metalness: 0.04,
            transparent: !opaqueSlab,
            opacity: fillOpacity,
            side: THREE.DoubleSide,
            depthWrite: opaqueSlab,
            polygonOffset: true,
            polygonOffsetFactor: 1,
            polygonOffsetUnits: 1,
        });
        const slab = new THREE.Mesh(slabGeom, slabMat);
        slab.userData.facePart = "fill";
        slab.userData.role = "face_fill";
        slab.userData.isFocus = true;
        objects.push(slab);
    }
    const ribbonZ = kind === "polygon" ? (FOCUS_SLAB_DEPTH / 2 + 0.00058) : 0.0002;
    const ribbonGeom = makePolygonRibbonGeometry(THREE, ring, 0.00205, ribbonZ);
    const ribbonMat = new THREE.MeshBasicMaterial({
        color,
        transparent: false,
        opacity: 1.0,
        side: THREE.DoubleSide,
        depthWrite: opaqueSlab,
    });
    const outline = new THREE.Mesh(ribbonGeom, ribbonMat);
    outline.userData.facePart = "boundary";
    outline.userData.role = "face_outline";
    outline.userData.isFocus = true;
    objects.push(outline);
    return objects;
}

function release(group) {
    group.traverse((object) => {
        if (object === group) return;
        object.geometry?.dispose?.();
        if (Array.isArray(object.material)) {
            for (const m of object.material) {
                if (m?.map) m.map.dispose();
                m?.dispose?.();
            }
        } else {
            if (object.material?.map) object.material.map.dispose();
            object.material?.dispose?.();
        }
    });
    group.clear();
}

function computeOneHopEdges(node, allEdges, xy) {
    const direct = new Set(node.edges);
    const neighborVertices = new Set();
    let fMinX = Infinity;
    let fMaxX = -Infinity;
    let fMinY = Infinity;
    let fMaxY = -Infinity;
    for (const edge of direct) {
        for (const member of edge.members) {
            neighborVertices.add(member);
            const [x, y] = xy(member);
            fMinX = Math.min(fMinX, x);
            fMaxX = Math.max(fMaxX, x);
            fMinY = Math.min(fMinY, y);
            fMaxY = Math.max(fMaxY, y);
        }
    }
    const pad = ONE_HOP_PAD;
    const context = new Set();
    for (const edge of allEdges) {
        if (direct.has(edge)) continue;
        if (edge.members.some((member) => neighborVertices.has(member))) {
            context.add(edge);
            continue;
        }
        // Include nonmember faces overlapping the focus XY footprint so false crossings remain visible.
        let eMinX = Infinity;
        let eMaxX = -Infinity;
        let eMinY = Infinity;
        let eMaxY = -Infinity;
        for (const member of edge.members) {
            const [x, y] = xy(member);
            eMinX = Math.min(eMinX, x);
            eMaxX = Math.max(eMaxX, x);
            eMinY = Math.min(eMinY, y);
            eMaxY = Math.max(eMaxY, y);
        }
        if (eMaxX >= fMinX - pad && eMinX <= fMaxX + pad && eMaxY >= fMinY - pad && eMinY <= fMaxY + pad) {
            context.add(edge);
        }
    }
    return { direct, neighborVertices, context, focusBounds: { fMinX, fMaxX, fMinY, fMaxY } };
}

class View {
    constructor(THREE, OrbitControls, slot, changeCamera, choose) {
        this.THREE = THREE;
        this.slot = slot;
        this.element = byId("pane-" + slot);
        this.stage = this.element.querySelector(".stage");
        this.overview = this.element.querySelector(".overview");
        this.context = this.overview.getContext("2d");
        this.styleSelect = byId("style-" + slot);
        this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, preserveDrawingBuffer: true });
        this.renderer.setClearColor(THEMES.light.clear, 1);
        this.renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
        this.renderer.domElement.setAttribute("aria-label", t().stageAria(slot.toUpperCase()));
        this.stage.append(this.renderer.domElement);
        this.camera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.001, 10);
        this.camera.up.set(0, 0, 1);
        this.camera.position.set(1, 1, 1);
        this.controls = new OrbitControls(this.camera, this.renderer.domElement);
        this.controls.enableDamping = false;
        this.controls.minZoom = 0.1;
        this.controls.maxZoom = 80;
        this.controls.addEventListener("change", () => changeCamera(this));

        this.scene = new THREE.Scene();
        this.objects = new THREE.Group();
        this.focusGroup = new THREE.Group();
        this.objects.add(this.focusGroup);
        this.highlight = new THREE.Group();
        this.cues = new THREE.Group();
        // Keep objects at index 0 and highlight at index 1 for external probe compatibility.
        this.scene.add(this.objects, this.highlight, this.cues);

        // Soft 3-point academic studio lighting (placed after objects/highlight/cues).
        this.lights = {};
        if (typeof THREE.HemisphereLight === "function") {
            const hemi = new THREE.HemisphereLight(THEMES.light.hemiSky, THEMES.light.hemiGround, THEMES.light.hemiIntensity);
            hemi.position.set(0, 0, 4);
            this.scene.add(hemi);
            this.lights.hemi = hemi;
        }
        if (typeof THREE.DirectionalLight === "function") {
            const key = new THREE.DirectionalLight(THEMES.light.keyColor, THEMES.light.keyIntensity);
            key.position.set(2.2, 1.8, 3.6);
            this.scene.add(key);
            this.lights.key = key;

            const fill = new THREE.DirectionalLight(THEMES.light.fillColor, THEMES.light.fillIntensity);
            fill.position.set(-2.2, -1.6, 2.0);
            this.scene.add(fill);
            this.lights.fill = fill;

            const rim = new THREE.DirectionalLight(0xffffff, 0.18);
            rim.position.set(-1.2, 2.4, -1.4);
            this.scene.add(rim);
            this.lights.rim = rim;
        }

        this.entries = [];
        this.points = [];
        this.levelPoints = [];
        this.pillarSegments = [];
        this.haloSegments = [];
        this.subPillarSegments = [];
        this.socketMeshes = [];
        this.subSocketMeshes = [];
        this.pierceRingMeshes = [];
        this.nodeSphereMesh = null;
        this.layerFrames = [];
        this.footprintObjects = [];
        this.plinthObjects = [];
        this.axisObjects = [];
        this.sortedHeights = [];
        this.ranks = new Map();
        this.bounds = boundsOf([]);
        this.focusBand = null;
        this.focusColors = new Map();
        this.focusZoomed = false;
        this.revision = 0;
        this.data = null;
        this.rawPayload = null;
        this.rawFilename = "";
        this.assignedMode = null;
        this.presetKey = null;
        this.compareOtherNodeXY = null;
        this.loading = false;
        this.error = "";
        this.builtFillet = false;

        const canvas = this.renderer.domElement;
        let press = null;
        canvas.addEventListener("pointerdown", (event) => {
            if (event.isPrimary && event.button === 0) press = { id: event.pointerId, x: event.clientX, y: event.clientY };
            else press = null;
        });
        canvas.addEventListener("pointermove", (event) => {
            if (press?.id === event.pointerId && Math.hypot(event.clientX - press.x, event.clientY - press.y) > 4) press = null;
        });
        canvas.addEventListener("pointercancel", () => { press = null; });
        canvas.addEventListener("pointerup", (event) => {
            if (!press || press.id !== event.pointerId) return;
            const distance = Math.hypot(event.clientX - press.x, event.clientY - press.y);
            press = null;
            if (distance <= 4) {
                const node = this.pick(event);
                if (node) choose(node.key);
            }
        });
        this.overview.addEventListener("click", (event) => {
            const rect = this.overview.getBoundingClientRect();
            const node = this.closest(this.mapPoints ?? [], event.clientX - rect.left, event.clientY - rect.top, 10);
            if (node) choose(node.key);
        });
    }

    updateLighting(theme) {
        if (this.lights.hemi) {
            this.lights.hemi.color.set(theme.hemiSky);
            this.lights.hemi.groundColor.set(theme.hemiGround);
            this.lights.hemi.intensity = theme.hemiIntensity;
        }
        if (this.lights.key) {
            this.lights.key.color.set(theme.keyColor);
            this.lights.key.intensity = theme.keyIntensity;
        }
        if (this.lights.fill) {
            this.lights.fill.color.set(theme.fillColor);
            this.lights.fill.intensity = theme.fillIntensity;
        }
    }

    heightToZ(h, stepOverride = null) {
        const step = stepOverride ?? (this.state ? this.state.step : LAYER_STEP);
        const expand = this.state?.expand ?? 1.0;
        const band = this.focusBand;
        if (!band || expand <= 1.001) return h * step;
        const { minH, maxH } = band;
        if (h <= minH) return h * step;
        if (h <= maxH) return (minH + (h - minH) * expand) * step;
        return (h + (maxH - minH) * (expand - 1)) * step;
    }

    setDataset(data, name, rawPayload = null, anonymize = false) {
        this.data = data;
        this.rawPayload = rawPayload;
        this.rawFilename = name;
        this.updateDatasetDisplay(anonymize);
        this.element.hidden = this.slot === "b" && !data;
    }

    updateDatasetDisplay(anonymize) {
        const label = !this.data
            ? ""
            : (anonymize ? t().anonymizedDataset(this.slot.toUpperCase()) : this.rawFilename);
        this.element.querySelector(".dataset").textContent = label;
    }

    rebuild(bounds, themeKey, useFillet = false) {
        release(this.focusGroup);
        release(this.objects);
        this.objects.add(this.focusGroup);
        release(this.highlight);
        release(this.cues);
        this.entries = [];
        this.points = [];
        this.levelPoints = [];
        this.pillarSegments = [];
        this.haloSegments = [];
        this.subPillarSegments = [];
        this.socketMeshes = [];
        this.subSocketMeshes = [];
        this.pierceRingMeshes = [];
        this.nodeSphereMesh = null;
        this.layerFrames = [];
        this.footprintObjects = [];
        this.plinthObjects = [];
        this.axisObjects = [];
        this.mapPoints = [];
        this.outlines = 0;
        this.bounds = bounds;
        this.builtFillet = useFillet;
        const theme = THEMES[themeKey] ?? THEMES.light;
        this.updateLighting(theme);
        if (!this.data) {
            this.element.querySelector(".counts").textContent = "";
            return;
        }
        const palette = theme.palette.map((color) => new this.THREE.Color(color));
        this.xy = (node) => [(node.x - bounds.midX) / bounds.span, (node.y - bounds.midY) / bounds.span];
        this.sortedHeights = Array.from(this.data.levels).sort((a, b) => a - b);
        this.ranks = new Map(this.sortedHeights.map((height, index) => [height, index]));
        const { THREE } = this;
        for (const edge of this.data.edges) {
            const fraction = bounds.degree > 1 ? Math.log(Math.max(edge.members.length, 1)) / Math.log(bounds.degree) : 0;
            const scaled = fraction * (palette.length - 1);
            const index = Math.floor(scaled);
            const baseColor = palette[index].clone().lerp(palette[Math.min(index + 1, palette.length - 1)], scaled - index);
            const { objects, outlineOnly, ring, rawRing, kind } = baseGlyphs(THREE, edge, this.xy, baseColor, useFillet);
            for (const object of objects) this.objects.add(object);
            this.entries.push({
                edge,
                rank: this.ranks.get(edge.height),
                baseObjects: objects,
                focusObjects: [],
                objects,
                baseColor,
                ring,
                rawRing,
                kind,
            });
            this.outlines += Number(outlineOnly);
        }
        const pointsByHeight = new Map();
        for (const node of this.data.nodes.values()) {
            const [x, y] = this.xy(node);
            const occupied = new Set(node.edges.map((edge) => edge.height));
            if (!occupied.size) occupied.add(0);
            for (const height of occupied) {
                const vertex = { node, x, y, height };
                this.points.push(vertex);
                if (!pointsByHeight.has(height)) pointsByHeight.set(height, []);
                pointsByHeight.get(height).push(vertex);
            }
        }
        for (const [height, vertices] of pointsByHeight) {
            const geometry = new THREE.BufferGeometry().setFromPoints(vertices.map(({ x, y }) => new THREE.Vector3(x, y, 0)));
            const material = new THREE.PointsMaterial({
                color: theme.pointIdle, size: 2.6, sizeAttenuation: false, transparent: true, opacity: 0.68, depthWrite: false,
            });
            const mesh = new THREE.Points(geometry, material);
            mesh.userData.role = "node_sphere";
            this.objects.add(mesh);
            this.levelPoints.push({ height, rank: this.ranks.get(height) ?? 0, mesh });
        }
    }

    size(unitsPerPixel) {
        const { clientWidth: width, clientHeight: height } = this.stage;
        if (!width || !height) return;
        this.renderer.setSize(width, height, false);
        Object.assign(this.camera, {
            left: -width * unitsPerPixel / 2,
            right: width * unitsPerPixel / 2,
            top: height * unitsPerPixel / 2,
            bottom: -height * unitsPerPixel / 2,
        });
        this.camera.updateProjectionMatrix();
    }

    buildLayerCues(state, node, oneHop, focusColors, theme, style) {
        release(this.cues);
        this.layerFrames = [];
        this.footprintObjects = [];
        this.plinthObjects = [];
        this.axisObjects = [];
        if (!state.cues) {
            this.cues.visible = false;
            return;
        }
        this.cues.visible = true;
        const { THREE } = this;
        const pad = 0.04;
        const minX = -this.bounds.halfX - pad;
        const maxX = this.bounds.halfX + pad;
        const minY = -this.bounds.halfY - pad;
        const maxY = this.bounds.halfY + pad;
        const rectPoints = (x0, x1, y0, y1, z) => [
            new THREE.Vector3(x0, y0, z),
            new THREE.Vector3(x1, y0, z),
            new THREE.Vector3(x1, y1, z),
            new THREE.Vector3(x0, y1, z),
        ];

        const focusSet = oneHop ? oneHop.direct : new Set();
        const visibleHeights = this.sortedHeights.filter((height) => this.visible(height));
        const K = visibleHeights.length;

        // Compute local 1-hop footprint bounds when a vertex is selected.
        let locMinX = minX, locMaxX = maxX, locMinY = minY, locMaxY = maxY;
        if (node && oneHop && Number.isFinite(oneHop.focusBounds.fMinX)) {
            const lpad = 0.036;
            locMinX = Math.max(minX, oneHop.focusBounds.fMinX - lpad);
            locMaxX = Math.min(maxX, oneHop.focusBounds.fMaxX + lpad);
            locMinY = Math.max(minY, oneHop.focusBounds.fMinY - lpad);
            locMaxY = Math.min(maxY, oneHop.focusBounds.fMaxY + lpad);
        }
        const useLocalCompact = Boolean(node) && (this.focusZoomed || (style === "focus" && this.camera.zoom > 1.45));
        const useCoreFrame = !useLocalCompact && state.framing === "core" && this.bounds.core && this.bounds.core.scale < 0.999;
        const cScale = useCoreFrame ? Math.max(0.42, this.bounds.core.scale) : 1;
        const corePad = 0.036 * cScale;
        const frameMinX = useCoreFrame ? Math.max(minX, this.bounds.core.minX - corePad) : minX;
        const frameMaxX = useCoreFrame ? Math.min(maxX, this.bounds.core.maxX + corePad) : maxX;
        const frameMinY = useCoreFrame ? Math.max(minY, this.bounds.core.minY - corePad) : minY;
        const frameMaxY = useCoreFrame ? Math.min(maxY, this.bounds.core.maxY + corePad) : maxY;

        // 1. Clean architectural plinth plate on z=0 (base reference floor).
        const px0 = useLocalCompact ? locMinX : frameMinX;
        const px1 = useLocalCompact ? locMaxX : frameMaxX;
        const py0 = useLocalCompact ? locMinY : frameMinY;
        const py1 = useLocalCompact ? locMaxY : frameMaxY;
        const plinthZ = -0.0024;
        const plinthRing = rectPoints(px0, px1, py0, py1, 0);
        const plinthGeom = makeFlatFaceGeometry(THREE, plinthRing);
        const plinthMat = new THREE.MeshBasicMaterial({
            color: theme.plinthFill,
            transparent: true,
            opacity: 0.72,
            side: THREE.DoubleSide,
            depthWrite: false,
        });
        const plinthMesh = new THREE.Mesh(plinthGeom, plinthMat);
        plinthMesh.position.z = plinthZ;
        plinthMesh.userData.role = "layer_plate";
        this.cues.add(plinthMesh);
        this.plinthObjects.push(plinthMesh);

        const baseBorder = makeLine(THREE, rectPoints(px0, px1, py0, py1, plinthZ + 0.0002), theme.plinthBorder, 0.72, true, false, "layer_plate");
        this.cues.add(baseBorder);
        this.plinthObjects.push(baseBorder);

        const midX = (px0 + px1) / 2;
        const midY = (py0 + py1) / 2;
        for (const seg of [
            [new THREE.Vector3(midX, py0, plinthZ + 0.0003), new THREE.Vector3(midX, py1, plinthZ + 0.0003)],
            [new THREE.Vector3(px0, midY, plinthZ + 0.0003), new THREE.Vector3(px1, midY, plinthZ + 0.0003)],
        ]) {
            const grid = makeLine(THREE, seg, theme.cueFrame, 0.28, false, false, "layer_plate");
            this.cues.add(grid);
            this.plinthObjects.push(grid);
        }

        // 2. Focus 2D footprints projected onto z=0 plinth.
        for (const { edge, ring, kind } of this.entries) {
            if (!this.visible(edge.height) || ring.length < 2) continue;
            const isFocus = focusSet.has(edge);
            if (node && !isFocus) continue;
            if (!node && this.entries.length > 160) continue;
            const proj = ring.map((pt) => new THREE.Vector3(pt.x, pt.y, -0.0012));
            if (node && isFocus && kind === "polygon") {
                const shadowGeom = makeFlatFaceGeometry(THREE, ring);
                const shadowFill = makeMesh(THREE, shadowGeom, theme.cueFootprint, 0.08, false, "footprint");
                shadowFill.position.z = -0.0015;
                this.cues.add(shadowFill);
                this.footprintObjects.push(shadowFill);
            }
            const footColor = (node && isFocus && focusColors.has(edge))
                ? focusColors.get(edge)
                : (node ? theme.cueFootprint : theme.cueFrame);
            const footLine = makeLine(
                THREE,
                proj,
                footColor,
                node ? 0.42 : 0.12,
                ring.length > 2,
                Boolean(node),
                "footprint",
            );
            this.cues.add(footLine);
            this.footprintObjects.push(footLine);
        }

        // 3. Adaptive layer reference frames (no blue fill; neutral hairline architectural frames).
        const focusHeights = new Set();
        if (node) {
            for (const edge of focusSet) {
                if (this.visible(edge.height)) focusHeights.add(edge.height);
            }
        }
        const addLayerFrame = (height, x0, x1, y0, y1, color, alpha) => {
            const z = this.heightToZ(height);
            const frame = makeLine(THREE, rectPoints(x0, x1, y0, y1, 0), color, alpha, true, false, "layer_plate");
            frame.position.z = z;
            this.cues.add(frame);
            this.layerFrames.push({ height, rank: this.ranks.get(height) ?? 0, object: frame });
        };

        if (useLocalCompact) {
            // 1-hop zoomed view: compact local layer frames on Focus layers only.
            for (const h of Array.from(focusHeights).sort((a, b) => a - b)) {
                addLayerFrame(h, locMinX, locMaxX, locMinY, locMaxY, theme.cueFrameFocus, 0.36);
            }
        } else if (K <= 12) {
            for (const height of visibleHeights) {
                const isFoc = focusHeights.has(height);
                addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, isFoc ? theme.cueFrameFocus : theme.cueFrame, isFoc ? 0.36 : 0.22);
            }
        } else if (K <= 25) {
            visibleHeights.forEach((height, idx) => {
                const isFoc = focusHeights.has(height);
                if (isFoc) {
                    addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, theme.cueFrameFocus, 0.34);
                } else if (idx % 5 === 0 || idx === K - 1) {
                    addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, theme.cueFrame, 0.16);
                }
            });
        } else {
            // K > 25: abolish full-width layer frames; show only compact local frames on Focus layers.
            if (node) {
                for (const h of Array.from(focusHeights).sort((a, b) => a - b)) {
                    addLayerFrame(h, locMinX, locMaxX, locMinY, locMaxY, theme.cueFrameFocus, 0.34);
                }
            }
        }

        // 4. Right-side Z-axis scale ticks & crimson Focus span bracket (synchronized with heightToZ).
        if (visibleHeights.length) {
            const axisX = useLocalCompact ? locMinX : frameMinX;
            const axisY = useLocalCompact ? locMaxY : frameMaxY;
            const axisHeights = useLocalCompact && focusHeights.size
                ? visibleHeights.filter((h) => {
                    const fh = Array.from(focusHeights);
                    const minFH = Math.min(...fh);
                    const maxFH = Math.max(...fh);
                    return h >= minFH - EPSILON && h <= maxFH + EPSILON;
                })
                : visibleHeights;
            const baseH = useLocalCompact && axisHeights.length ? axisHeights[0] : Math.min(0, visibleHeights[0]);
            const topH = axisHeights.length ? axisHeights.at(-1) : visibleHeights.at(-1);
            const z0 = this.heightToZ(baseH);
            const z1 = this.heightToZ(topH);

            const axisLine = makeLine(
                THREE,
                [new THREE.Vector3(axisX, axisY, z0), new THREE.Vector3(axisX, axisY, z1)],
                theme.cueAxis,
                0.62,
                false,
                false,
                "layer_bracket",
            );
            this.cues.add(axisLine);
            this.axisObjects.push(axisLine);

            const tickSpan = (useLocalCompact ? 0.010 : 0.013) * cScale;
            const bx = axisX - (useLocalCompact ? 0.014 : 0.018) * cScale;
            const labelBaseX = (node && focusHeights.size ? bx : axisX) - (useLocalCompact ? 0.019 : 0.024) * cScale;
            const maxLabels = useLocalCompact ? 7 : 8;
            const labelStride = Math.max(1, Math.ceil(axisHeights.length / maxLabels));
            const labelScaleX = (useLocalCompact ? 0.062 : 0.078) * cScale;
            const labelScaleY = (useLocalCompact ? 0.023 : 0.028) * cScale;
            axisHeights.forEach((height, idx) => {
                const z = this.heightToZ(height);
                const isFoc = focusHeights.has(height);
                const tick = makeLine(
                    THREE,
                    [new THREE.Vector3(axisX - tickSpan, axisY, z), new THREE.Vector3(axisX + tickSpan * 0.5, axisY, z)],
                    isFoc ? theme.pillar : theme.cueAxis,
                    isFoc ? 0.85 : 0.50,
                    false,
                    false,
                    "layer_bracket",
                );
                this.cues.add(tick);
                this.axisObjects.push(tick);
                const isLast = idx === axisHeights.length - 1;
                const tooCloseToLast = !isLast && (axisHeights.length - 1 - idx) < Math.max(1, labelStride * 0.55);
                if (isLast || (idx % labelStride === 0 && !tooCloseToLast)) {
                    const sprite = makeTextSprite(THREE, "L" + fmt(height), isFoc ? theme.pillar : theme.cueText, {
                        width: 112,
                        height: 44,
                        align: "left",
                        scaleX: labelScaleX,
                        scaleY: labelScaleY,
                        role: "layer_bracket",
                    });
                    sprite.position.set(labelBaseX - labelScaleX * 0.44, axisY, z);
                    this.cues.add(sprite);
                    this.axisObjects.push(sprite);
                }
            });

            // Crimson Focus span bracket along the right-side Z-axis.
            if (node && focusHeights.size) {
                const sortedF = Array.from(focusHeights).sort((a, b) => a - b);
                const minF = sortedF[0];
                const maxF = sortedF.at(-1);
                const fz0 = this.heightToZ(minF);
                const fz1 = this.heightToZ(maxF);
                const by = axisY;
                const bracketMat = new THREE.MeshBasicMaterial({
                    color: theme.pillar,
                    transparent: true,
                    opacity: 0.96,
                    depthWrite: false,
                });
                const spanZ = fz1 - fz0;
                const barRadius = useLocalCompact ? 0.0018 : 0.0023;
                if (spanZ > EPSILON) {
                    const bar = new THREE.Mesh(makeZAlignedCylinderGeometry(THREE, barRadius, spanZ, 12), bracketMat);
                    bar.position.set(bx, by, (fz0 + fz1) / 2);
                    bar.userData.role = "layer_bracket";
                    this.cues.add(bar);
                    this.axisObjects.push(bar);
                }
                const hookHeights = spanZ > EPSILON ? [fz0, fz1] : [fz0];
                const hookLen = Math.abs(axisX - bx);
                for (const hz of hookHeights) {
                    if (typeof THREE.CylinderGeometry === "function") {
                        const hookGeom = new THREE.CylinderGeometry(barRadius * 0.85, barRadius * 0.85, hookLen, 8);
                        if (typeof hookGeom.rotateZ === "function") hookGeom.rotateZ(Math.PI / 2);
                        const hook = new THREE.Mesh(hookGeom, bracketMat);
                        hook.position.set((axisX + bx) / 2, by, hz);
                        hook.userData.role = "layer_bracket";
                        this.cues.add(hook);
                        this.axisObjects.push(hook);
                    } else {
                        const hook = makeLine(THREE, [new THREE.Vector3(axisX, by, hz), new THREE.Vector3(bx, by, hz)], theme.pillar, 0.96, false, false, "layer_bracket");
                        this.cues.add(hook);
                        this.axisObjects.push(hook);
                    }
                }
                const spanVal = maxF - minF;
                const spanText = t().spanLabel(fmt(minF), fmt(maxF), fmt(spanVal), state.expand);
                const spanScaleX = useLocalCompact ? 0.155 : 0.195;
                const spanScaleY = useLocalCompact ? 0.022 : 0.027;
                const spanSprite = makeTextSprite(THREE, spanText, theme.pillar, {
                    width: 360,
                    height: 48,
                    align: "center",
                    font: "700 20px 'Inter', system-ui, 'Yu Gothic UI', sans-serif",
                    scaleX: spanScaleX,
                    scaleY: spanScaleY,
                    role: "layer_bracket",
                });
                // Place span badge centered strictly above and slightly left (pure screen-horizontal +x,-y) of top hook.
                const topPadZ = Math.max(0.034, (fz1 - fz0) * 0.14, state.step * 0.95);
                const inwardShift = spanScaleX * 0.14;
                spanSprite.position.set(bx + inwardShift, by - inwardShift, fz1 + topPadZ);
                this.cues.add(spanSprite);
                this.axisObjects.push(spanSprite);
            }
        }

        // 5. Drop guide from z=0 to bottom contact of the selected vertex.
        if (node) {
            const [nx, ny] = this.xy(node);
            const occupied = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
            const bottom = Math.max(occupied[0] ?? 0, state.low);
            const footRing = makeMesh(THREE, new THREE.RingGeometry(0.0022, 0.0048, 20), theme.cueDrop, 0.55, false, "footprint");
            footRing.position.set(nx, ny, -0.0008);
            this.cues.add(footRing);
            this.footprintObjects.push(footRing);
            const bottomZ = this.heightToZ(bottom);
            if (bottomZ > EPSILON) {
                const dropLine = makeLine(
                    THREE,
                    [new THREE.Vector3(nx, ny, -0.0006), new THREE.Vector3(nx, ny, bottomZ)],
                    theme.cueDrop,
                    0.42,
                    false,
                    true,
                    "footprint",
                );
                this.cues.add(dropLine);
                this.footprintObjects.push(dropLine);
            }
            if (state.mentalHints && Array.isArray(this.compareOtherNodeXY)) {
                const [ox, oy] = this.compareOtherNodeXY;
                if (Math.hypot(ox - nx, oy - ny) > 1e-4) {
                    const dispLine = makeLine(
                        THREE,
                        [new THREE.Vector3(nx, ny, -0.0007), new THREE.Vector3(ox, oy, -0.0007)],
                        theme.mentalHint,
                        0.62,
                        false,
                        true,
                        "footprint",
                    );
                    this.cues.add(dispLine);
                    this.footprintObjects.push(dispLine);
                    const targetRing = makeMesh(THREE, new THREE.RingGeometry(0.0018, 0.0038, 16), theme.mentalHint, 0.65, false, "footprint");
                    targetRing.position.set(ox, oy, -0.0007);
                    this.cues.add(targetRing);
                    this.footprintObjects.push(targetRing);
                }
            }
        }
    }

    buildVerticalCylinderSegments(x, y, bottom, top, radius, matFactory, role, targetArray, openEnded = false) {
        if (top - bottom <= EPSILON) return;
        const breaks = [bottom];
        for (const h of this.sortedHeights) {
            if (h > bottom + EPSILON && h < top - EPSILON) breaks.push(h);
        }
        breaks.push(top);
        for (let i = 0; i < breaks.length - 1; i++) {
            const lowerH = breaks[i];
            const upperH = breaks[i + 1];
            const zLow = this.heightToZ(lowerH);
            const zHigh = this.heightToZ(upperH);
            const segLen = zHigh - zLow;
            if (segLen <= EPSILON) continue;
            const geom = makeZAlignedCylinderGeometry(this.THREE, radius, segLen, 16, openEnded);
            const seg = new this.THREE.Mesh(geom, matFactory());
            seg.position.set(x, y, (zLow + zHigh) / 2);
            seg.userData.lowerHeight = lowerH;
            seg.userData.upperHeight = upperH;
            seg.userData.role = role;
            this.highlight.add(seg);
            targetArray.push(seg);
        }
    }

    buildTopHubPillars(state, theme) {
        if (!state.hubPillars || !this.data) return;
        const candidates = [];
        for (const node of this.data.nodes.values()) {
            const occ = Array.from(new Set(node.edges.filter((e) => this.visible(e.height)).map((e) => e.height))).sort((a, b) => a - b);
            if (occ.length < 2) continue;
            const span = occ.at(-1) - occ[0];
            if (span <= EPSILON) continue;
            candidates.push({ node, degree: node.edges.length, span, occ });
        }
        candidates.sort((a, b) => {
            if (b.degree !== a.degree) return b.degree - a.degree;
            if (b.span !== a.span) return b.span - a.span;
            return String(a.node.id).localeCompare(String(b.node.id), undefined, { numeric: true });
        });
        const topHubs = candidates.slice(0, 8);
        const hubScale = state.framing === "core" && this.bounds.core ? Math.max(0.42, this.bounds.core.scale) : 1;
        for (const { node, occ } of topHubs) {
            const [hx, hy] = this.xy(node);
            this.buildVerticalCylinderSegments(
                hx,
                hy,
                occ[0],
                occ.at(-1),
                0.0018 * hubScale,
                () => makeStandardMaterial(this.THREE, {
                    color: theme.hubPillar,
                    roughness: 0.45,
                    metalness: 0.05,
                    transparent: true,
                    opacity: 0.28,
                    depthWrite: false,
                }),
                "pillar_sub",
                this.subPillarSegments,
            );
            for (const h of occ) {
                const ring = makeMesh(this.THREE, new this.THREE.RingGeometry(0.0016 * hubScale, 0.0034 * hubScale, 16), theme.hubPillar, 0.38, false, "socket");
                ring.position.set(hx, hy, this.heightToZ(h));
                ring.userData.height = h;
                ring.userData.isPrimarySocket = false;
                this.highlight.add(ring);
                this.subSocketMeshes.push(ring);
            }
        }
    }

    prepare(state) {
        if (!this.data) return;
        this.state = state;
        const theme = THEMES[state.theme] ?? THEMES.light;
        this.renderer.setClearColor(theme.clear, 1);
        this.updateLighting(theme);

        const node = this.data.selectable.get(state.selected);
        const style = this.styleSelect ? this.styleSelect.value : "fill";
        const outlineMode = style === "outline";
        const focusMode = style === "focus";

        const oneHop = node ? computeOneHopEdges(node, this.data.edges, this.xy) : null;
        const selectedEdges = oneHop ? oneHop.direct : new Set();
        const oneHopContext = oneHop ? oneHop.context : new Set();

        // Update focus band for local Z-expansion (accordion stretch).
        if (node && selectedEdges.size) {
            const visFocusHeights = Array.from(selectedEdges)
                .map((e) => e.height)
                .filter((h) => this.inUserRange(h));
            if (visFocusHeights.length) {
                const minH = Math.min(...visFocusHeights);
                const maxH = Math.max(...visFocusHeights);
                this.focusBand = maxH > minH ? { minH, maxH } : { minH: minH - 0.5, maxH: minH + 0.5 };
            } else {
                this.focusBand = null;
            }
        } else {
            this.focusBand = null;
        }

        // Detect non-member polygons pierced by the selected vertex's vertical pillar (when ?pierce=1).
        const piercedEntries = new Set();
        if (state.pierce && node) {
            const [px, py] = this.xy(node);
            const occHeights = Array.from(new Set(node.edges.map((e) => e.height))).sort((a, b) => a - b);
            if (occHeights.length >= 2) {
                const pMin = occHeights[0];
                const pMax = occHeights.at(-1);
                for (const entry of this.entries) {
                    const edge = entry.edge;
                    if (selectedEdges.has(edge) || entry.kind !== "polygon") continue;
                    if (!(edge.height > pMin + EPSILON && edge.height < pMax - EPSILON)) continue;
                    if (!this.visible(edge.height)) continue;
                    if (pointStrictlyInRing(px, py, entry.rawRing || entry.ring)) {
                        piercedEntries.add(entry);
                    }
                }
            }
        }

        // Deterministic layer-independent 12-color Okabe-Ito assignment (identical across Layout A & B).
        const focusColors = new Map();
        if (node) {
            const sortedIncident = Array.from(selectedEdges).sort(compareIncidentEdges);
            sortedIncident.forEach((edge, idx) => {
                focusColors.set(edge, new this.THREE.Color(OKABE_ITO[idx % OKABE_ITO.length]));
            });
        }
        this.focusColors = focusColors;

        // Rebuild Focus architectural slabs & 3D outline ribbons.
        release(this.focusGroup);
        const contextColor = new this.THREE.Color(theme.context);
        const contextFillColor = new this.THREE.Color(theme.contextFill);
        const pierceEdgeColor = new this.THREE.Color(theme.pierceEdge);
        let visibleEdgeCount = 0;
        const visibleLevels = new Set();

        for (const entry of this.entries) {
            const { edge, baseObjects, baseColor } = entry;
            const inRange = this.visible(edge.height);
            const isGhost = Boolean(state.zghost && !inRange);
            const isFocus = selectedEdges.has(edge);
            const isOneHop = oneHopContext.has(edge);
            const isPierced = piercedEntries.has(entry);
            const inRangeVisible = inRange && (!node || !focusMode || isFocus || isOneHop || isPierced);
            const edgeVisible = isGhost || inRangeVisible;
            if (inRangeVisible) {
                visibleEdgeCount++;
                visibleLevels.add(edge.height);
            }
            const zPos = this.heightToZ(edge.height);

            if (node && isFocus && inRangeVisible) {
                for (const obj of baseObjects) {
                    obj.visible = false;
                    obj.userData.isGhost = false;
                }
                const focusColor = focusColors.get(edge);
                const focObjs = buildFocusGlyphs(this.THREE, entry, focusColor, state.opaque, outlineMode, Boolean(state.zghost));
                const alignTarget = state.highlightedEdgeId !== null && state.highlightedEdgeId !== undefined;
                const isAlignMatch = alignTarget && String(edge.id) === String(state.highlightedEdgeId);
                for (const obj of focObjs) {
                    obj.visible = true;
                    obj.position.z = zPos;
                    obj.userData.isGhost = false;
                    if (alignTarget && obj.material) {
                        if (isAlignMatch) {
                            if (obj.userData.facePart === "fill") obj.material.opacity = Math.max(obj.material.opacity, 0.56);
                            else obj.material.opacity = 1.0;
                            if ("emissiveIntensity" in obj.material) obj.material.emissiveIntensity = 0.28;
                        } else {
                            obj.material.transparent = true;
                            obj.material.opacity = obj.userData.facePart === "fill" ? 0.08 : 0.34;
                        }
                    }
                    this.focusGroup.add(obj);
                }
                entry.focusObjects = focObjs;
                entry.objects = focObjs;
            } else {
                entry.focusObjects = [];
                entry.objects = baseObjects;
                for (const object of baseObjects) {
                    object.visible = edgeVisible;
                    object.position.z = zPos;
                    object.userData.isGhost = isGhost;
                    const part = object.userData.facePart;
                    if (isGhost) {
                        object.material.color.copy(part === "fill" ? contextFillColor : contextColor);
                        object.material.transparent = true;
                        object.material.depthWrite = false;
                        object.material.opacity = part === "fill" ? 0.03 : (part === "glyph" ? 0.06 : 0.05);
                    } else if (!node) {
                        object.material.color.copy(baseColor);
                        object.material.depthWrite = false;
                        if (state.zghost) {
                            if (outlineMode) {
                                object.material.opacity = part === "fill" ? 0.06 : (part === "glyph" ? 0.88 : 0.86);
                            } else if (state.opaque) {
                                object.material.opacity = part === "fill" ? 0.88 : (part === "glyph" ? 0.96 : 0.94);
                            } else {
                                object.material.opacity = part === "fill" ? 0.42 : (part === "glyph" ? 0.94 : 0.92);
                            }
                        } else if (outlineMode) {
                            object.material.opacity = part === "fill" ? 0.035 : (part === "glyph" ? 0.72 : 0.68);
                        } else if (state.opaque) {
                            object.material.opacity = part === "fill" ? 0.78 : (part === "glyph" ? 0.94 : 0.92);
                        } else {
                            object.material.opacity = part === "fill" ? 0.16 : (part === "glyph" ? 0.84 : 0.80);
                        }
                    } else if (isPierced) {
                        object.material.color.copy(pierceEdgeColor);
                        object.material.depthWrite = false;
                        object.material.opacity = part === "fill" ? 0.14 : (part === "glyph" ? 0.56 : 0.52);
                    } else {
                        object.material.color.copy(part === "fill" ? contextFillColor : contextColor);
                        object.material.depthWrite = false;
                        if (focusMode) {
                            object.material.opacity = state.zghost
                                ? (part === "fill" ? 0.08 : (part === "glyph" ? 0.28 : 0.24))
                                : (part === "fill" ? 0.045 : (part === "glyph" ? 0.20 : 0.17));
                        } else if (outlineMode) {
                            // Explicit dimming when a vertex is selected in outline mode (Audit item 9).
                            object.material.opacity = part === "fill" ? 0.015 : (part === "glyph" ? 0.14 : 0.12);
                        } else {
                            object.material.opacity = state.zghost
                                ? (part === "fill" ? 0.10 : (part === "glyph" ? 0.26 : 0.22))
                                : (part === "fill" ? 0.05 : (part === "glyph" ? 0.16 : 0.13));
                        }
                    }
                }
            }
        }

        for (const { height, mesh } of this.levelPoints) {
            const inR = this.visible(height);
            const ghostPt = Boolean(state.zghost && !inR);
            mesh.visible = (inR || ghostPt) && (!node || !focusMode || ghostPt);
            mesh.position.z = this.heightToZ(height);
            mesh.userData.isGhost = ghostPt;
            mesh.material.color.set(ghostPt || node ? theme.pointDim : theme.pointIdle);
            mesh.material.opacity = ghostPt ? 0.04 : (node ? 0.10 : (state.zghost ? 0.82 : 0.68));
        }

        this.element.querySelector(".counts").textContent = t().counts(
            fmt(visibleLevels.size),
            fmt(this.data.levels.size),
            this.data.integerLevels,
            fmt(visibleEdgeCount),
            fmt(this.entries.length),
            this.outlines ? fmt(this.outlines) : "",
            Boolean(node && focusMode),
        );

        this.buildLayerCues(state, node, oneHop, focusColors, theme, style);

        release(this.highlight);
        this.pillarSegments = [];
        this.haloSegments = [];
        this.subPillarSegments = [];
        this.socketMeshes = [];
        this.subSocketMeshes = [];
        this.pierceRingMeshes = [];
        this.nodeSphereMesh = null;

        if (!node) {
            this.buildTopHubPillars(state, theme);
            this.highlight.visible = this.subPillarSegments.length > 0;
            return;
        }
        this.highlight.visible = true;

        const [x, y] = this.xy(node);
        const occupied = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
        if (!occupied.length) occupied.push(0);
        const { low: sliceLow, high: sliceHigh } = this.activeSliceBounds();
        const bottom = Math.max(occupied[0], sliceLow);
        const top = Math.min(occupied.at(-1), sliceHigh);

        // Main vertical crimson cylinder pillar + BackSide white halo sheath (segmented per layer).
        const mainRadius = 0.0029;
        this.buildVerticalCylinderSegments(
            x,
            y,
            bottom,
            top,
            mainRadius,
            () => makeStandardMaterial(this.THREE, {
                color: theme.pillar,
                emissive: theme.pillar,
                emissiveIntensity: 0.22,
                roughness: 0.36,
                metalness: 0.10,
                transparent: true,
                opacity: 0.98,
                depthWrite: false,
            }),
            "pillar_main",
            this.pillarSegments,
        );
        this.buildVerticalCylinderSegments(
            x,
            y,
            bottom,
            top,
            mainRadius * 1.58,
            () => new this.THREE.MeshBasicMaterial({
                color: theme.socketOuter,
                side: this.THREE.BackSide ?? this.THREE.DoubleSide,
                transparent: true,
                opacity: 0.90,
                depthWrite: false,
            }),
            "pillar_halo",
            this.haloSegments,
            true,
        );

        // Compute minimum vertical gap in Z so contact sockets never overlap.
        const visOccupied = occupied.filter((h) => this.visible(h));
        let minGapZ = state.step;
        for (let i = 1; i < visOccupied.length; i++) {
            const dz = this.heightToZ(visOccupied[i]) - this.heightToZ(visOccupied[i - 1]);
            if (dz > EPSILON) minGapZ = Math.min(minGapZ, dz);
        }
        const socketScale = Math.min(1.0, Math.max(0.42, (minGapZ * 0.36) / 0.0084));

        // Primary contact sockets per visible occupied layer.
        for (const height of visOccupied) {
            const socketGeom = makeContactSocketGeometry(this.THREE);
            recolorContactSocket(this.THREE, socketGeom, theme.socketOuter, theme.pillar, theme.socketCore);
            const socket = makeMesh(this.THREE, socketGeom, "#ffffff", 1, true, "socket");
            socket.position.set(x, y, this.heightToZ(height));
            socket.scale.set(socketScale, socketScale, 1);
            socket.userData.height = height;
            socket.userData.isPrimarySocket = true;
            this.highlight.add(socket);
            this.socketMeshes.push(socket);
        }

        // High-contrast warning rings at non-member polygon piercing intersections (?pierce=1).
        if (state.pierce && piercedEntries.size > 0) {
            const pierceScale = Math.min(1.18, Math.max(0.56, (minGapZ * 0.42) / 0.0114));
            for (const entry of piercedEntries) {
                const h = entry.edge.height;
                const zf = this.heightToZ(h);
                const ringGeom = makePierceRingGeometry(this.THREE);
                recolorPierceRing(this.THREE, ringGeom, theme.pierceCore, theme.pierceInner, theme.pierceOuter);
                const ringMesh = makeMesh(this.THREE, ringGeom, "#ffffff", 0.98, true, "pierce-ring");
                ringMesh.position.set(x, y, zf);
                ringMesh.scale.set(pierceScale, pierceScale, 1);
                ringMesh.userData.height = h;
                ringMesh.userData.edgeId = entry.edge.id;
                ringMesh.userData.isPiercePrimary = true;
                this.highlight.add(ringMesh);
                this.pierceRingMeshes.push(ringMesh);

                const haloPts = makeCirclePoints(this.THREE, 0.0145, 32);
                const haloLine = makeLine(this.THREE, haloPts, theme.pierceOuter, 0.96, true, true, "pierce-ring");
                haloLine.position.set(x, y, zf);
                haloLine.scale.set(pierceScale, pierceScale, 1);
                haloLine.userData.height = h;
                haloLine.userData.edgeId = entry.edge.id;
                haloLine.userData.isPierceHalo = true;
                this.highlight.add(haloLine);
                this.pierceRingMeshes.push(haloLine);
            }
        }

        // Secondary shared-vertex sub-pillars & mini sockets among Focus edges.
        const sharedHeightsByNode = new Map();
        for (const edge of selectedEdges) {
            if (!this.visible(edge.height)) continue;
            for (const member of edge.members) {
                if (member === node) continue;
                if (!sharedHeightsByNode.has(member)) sharedHeightsByNode.set(member, new Set());
                sharedHeightsByNode.get(member).add(edge.height);
            }
        }
        const sharedVertexSet = new Set();
        for (const [member, hSet] of sharedHeightsByNode) {
            if (hSet.size < 2) continue;
            sharedVertexSet.add(member);
            const sortedH = Array.from(hSet).sort((a, b) => a - b);
            const [sx, sy] = this.xy(member);
            this.buildVerticalCylinderSegments(
                sx,
                sy,
                sortedH[0],
                sortedH.at(-1),
                0.00145,
                () => makeStandardMaterial(this.THREE, {
                    color: theme.pillarSub,
                    roughness: 0.50,
                    metalness: 0.05,
                    transparent: true,
                    opacity: 0.62,
                    depthWrite: false,
                }),
                "pillar_sub",
                this.subPillarSegments,
            );
            for (const h of sortedH) {
                const subGeom = makeContactSocketGeometry(this.THREE);
                recolorContactSocket(this.THREE, subGeom, theme.socketOuter, theme.pillarSub, theme.socketCore);
                const subSock = makeMesh(this.THREE, subGeom, "#ffffff", 0.92, true, "socket");
                subSock.position.set(sx, sy, this.heightToZ(h));
                subSock.scale.set(socketScale * 0.62, socketScale * 0.62, 1);
                subSock.userData.height = h;
                subSock.userData.isPrimarySocket = false;
                this.highlight.add(subSock);
                this.subSocketMeshes.push(subSock);
            }
        }

        // InstancedMesh + SphereGeometry for all vertices on Focus edges (3-tier degree sizing).
        const sphereItems = [];
        const seenSphereKey = new Set();
        for (const edge of selectedEdges) {
            if (!this.visible(edge.height)) continue;
            for (const member of edge.members) {
                const sk = String(member.id) + "@" + String(edge.height);
                if (seenSphereKey.has(sk)) continue;
                seenSphereKey.add(sk);
                sphereItems.push({ member, height: edge.height });
            }
        }
        if (sphereItems.length && typeof this.THREE.InstancedMesh === "function" && typeof this.THREE.SphereGeometry === "function") {
            const sphereGeom = new this.THREE.SphereGeometry(0.0026, 14, 10);
            const sphereMat = makeStandardMaterial(this.THREE, {
                color: 0xffffff,
                roughness: 0.36,
                metalness: 0.08,
                transparent: false,
                opacity: 1.0,
                depthWrite: true,
            });
            const inst = new this.THREE.InstancedMesh(sphereGeom, sphereMat, sphereItems.length);
            inst.userData.role = "node_sphere";
            const dummyMat = new this.THREE.Matrix4();
            const posVec = new this.THREE.Vector3();
            const quat = new this.THREE.Quaternion();
            const scaleVec = new this.THREE.Vector3();
            const colPrimary = new this.THREE.Color(theme.pillar);
            const colShared = new this.THREE.Color(theme.nodeShared);
            const colRegular = new this.THREE.Color(theme.nodeFocus);
            sphereItems.forEach(({ member, height }, idx) => {
                const [mx, my] = this.xy(member);
                const deg = member.edges.length;
                const tierScale = deg >= 6 ? 1.28 : (deg >= 3 ? 1.00 : 0.76);
                const s = member === node ? Math.min(1.18, tierScale) : tierScale;
                posVec.set(mx, my, this.heightToZ(height));
                scaleVec.set(s, s, s);
                dummyMat.compose(posVec, quat, scaleVec);
                inst.setMatrixAt(idx, dummyMat);
                const col = member === node ? colPrimary : (sharedVertexSet.has(member) ? colShared : colRegular);
                if (typeof inst.setColorAt === "function") inst.setColorAt(idx, col);
            });
            inst.instanceMatrix.needsUpdate = true;
            if (inst.instanceColor) inst.instanceColor.needsUpdate = true;
            this.highlight.add(inst);
            this.nodeSphereMesh = inst;
        }
    }

    inUserRange(height) {
        return height >= this.state.low - EPSILON && height <= this.state.high + EPSILON;
    }

    activeSliceBounds() {
        if (!this.state || !this.data) return { low: 0, high: 0 };
        const low = this.state.low;
        const high = this.state.high;
        const isFullRange = low <= EPSILON && high >= this.data.maxHeight - EPSILON;
        if (this.state.zghost && isFullRange && this.focusBand) {
            const minF = Math.max(0, this.focusBand.minH);
            const maxF = Math.min(this.data.maxHeight, this.focusBand.maxH);
            if (minF > EPSILON || maxF < this.data.maxHeight - EPSILON) {
                return { low: minF, high: maxF };
            }
        }
        return { low, high };
    }

    visible(height) {
        const { low, high } = this.activeSliceBounds();
        return height >= low - EPSILON && height <= high + EPSILON;
    }

    slotForHeight(height, topToBottom) {
        const count = this.sortedHeights.length;
        if (!count) return 0;
        const exact = this.ranks.get(height);
        if (exact !== undefined) return topToBottom ? exact : (count - 1) - exact;
        let idx = 0;
        while (idx < count && this.sortedHeights[idx] < height) idx++;
        const clamped = Math.min(Math.max(idx, 0), count - 1);
        return topToBottom ? clamped : (count - 1) - clamped;
    }

    segmentBackSlot(lowerHeight, upperHeight, topToBottom) {
        const count = this.sortedHeights.length;
        if (!count) return 0;
        const mid = (lowerHeight + upperHeight) / 2;
        let belowRank = -1;
        for (let i = 0; i < count; i++) {
            if (this.sortedHeights[i] < mid) belowRank = i;
            else break;
        }
        const aboveRank = belowRank + 1;
        return topToBottom ? belowRank : (count - 1) - aboveRank;
    }

    render() {
        if (!this.data || !this.state || !this.stage.clientWidth) return;
        const direction = this.camera.getWorldDirection(new this.THREE.Vector3());
        const topToBottom = direction.z <= 0;
        const count = Math.max(this.sortedHeights.length, 1);
        const layerSlot = (rank) => (topToBottom ? rank : (count - 1) - rank);

        for (const { rank, object } of this.layerFrames) {
            object.renderOrder = layerSlot(rank) * 20 + 0;
        }
        for (const obj of this.plinthObjects) {
            obj.renderOrder = topToBottom ? -20 : (count - 1) * 20 + 18;
        }
        for (const obj of this.footprintObjects) {
            obj.renderOrder = topToBottom ? -15 : (count - 1) * 20 + 17;
        }
        for (const obj of this.axisObjects) {
            obj.renderOrder = count * 20 + 19;
        }
        for (const { rank, objects } of this.entries) {
            for (const object of objects) {
                const isFoc = Boolean(object.userData.isFocus);
                const part = object.userData.facePart;
                const sub = isFoc ? (part === "fill" ? 4 : 6) : (part === "fill" ? 2 : 3);
                object.renderOrder = layerSlot(rank) * 20 + sub;
            }
        }
        for (const { rank, mesh } of this.levelPoints) {
            mesh.renderOrder = layerSlot(rank) * 20 + 7;
        }

        // Offset contact sockets slightly toward viewer so they sit cleanly on top of extruded opaque slabs.
        const sockZShift = (topToBottom ? 1 : -1) * (FOCUS_SLAB_DEPTH / 2 + 0.00065);
        for (const sock of this.socketMeshes) {
            sock.position.z = this.heightToZ(sock.userData.height) + sockZShift;
        }
        for (const sock of this.subSocketMeshes) {
            sock.position.z = this.heightToZ(sock.userData.height) + sockZShift;
        }
        const pierceZShift = (topToBottom ? 1 : -1) * (FOCUS_SLAB_DEPTH / 2 + 0.00095);
        for (const ring of this.pierceRingMeshes) {
            ring.position.z = this.heightToZ(ring.userData.height) + pierceZShift;
        }

        if (this.state.xray) {
            for (const seg of this.subPillarSegments) {
                seg.renderOrder = 1e6 - 2;
                seg.material.depthTest = false;
            }
            for (const halo of this.haloSegments) {
                halo.renderOrder = 1e6 - 1;
                halo.material.depthTest = false;
            }
            for (const seg of this.pillarSegments) {
                seg.renderOrder = 1e6;
                seg.material.depthTest = false;
            }
            for (const sock of this.subSocketMeshes) {
                sock.renderOrder = 1e6 + 1;
                sock.material.depthTest = false;
            }
            for (const sock of this.socketMeshes) {
                sock.renderOrder = 1e6 + 2;
                sock.material.depthTest = false;
            }
            for (const ring of this.pierceRingMeshes) {
                ring.renderOrder = 1e6 + 3;
                ring.material.depthTest = false;
            }
        } else {
            for (const seg of this.subPillarSegments) {
                const backSlot = this.segmentBackSlot(seg.userData.lowerHeight, seg.userData.upperHeight, topToBottom);
                seg.renderOrder = backSlot * 20 + 11;
                seg.material.depthTest = true;
            }
            for (const halo of this.haloSegments) {
                const backSlot = this.segmentBackSlot(halo.userData.lowerHeight, halo.userData.upperHeight, topToBottom);
                halo.renderOrder = backSlot * 20 + 12;
                halo.material.depthTest = true;
            }
            for (const seg of this.pillarSegments) {
                const backSlot = this.segmentBackSlot(seg.userData.lowerHeight, seg.userData.upperHeight, topToBottom);
                seg.renderOrder = backSlot * 20 + 13;
                seg.material.depthTest = true;
            }
            for (const sock of this.subSocketMeshes) {
                const slot = this.slotForHeight(sock.userData.height, topToBottom);
                sock.renderOrder = slot * 20 + 8;
                sock.material.depthTest = true;
            }
            for (const sock of this.socketMeshes) {
                const slot = this.slotForHeight(sock.userData.height, topToBottom);
                sock.renderOrder = slot * 20 + 9;
                sock.material.depthTest = true;
            }
            for (const ring of this.pierceRingMeshes) {
                const slot = this.slotForHeight(ring.userData.height, topToBottom);
                ring.renderOrder = slot * 20 + 10;
                ring.material.depthTest = true;
            }
        }
        if (this.nodeSphereMesh) {
            this.nodeSphereMesh.renderOrder = count * 20 + 10;
        }

        this.renderer.render(this.scene, this.camera);
        this.drawOverview(direction);
    }

    drawOverview(direction) {
        const { clientWidth: width, clientHeight: height } = this.overview;
        if (!width || !height) return;
        const theme = THEMES[this.state.theme] ?? THEMES.light;
        const density = Math.min(window.devicePixelRatio || 1, 2);
        const canvasWidth = Math.round(width * density);
        const canvasHeight = Math.round(height * density);
        if (this.overview.width !== canvasWidth) this.overview.width = canvasWidth;
        if (this.overview.height !== canvasHeight) this.overview.height = canvasHeight;
        const ctx = this.context;
        ctx.setTransform(density, 0, 0, density, 0, 0);
        ctx.clearRect(0, 0, width, height);
        const scale = Math.min(width, height) - 16;
        const position = (node) => {
            const [x, y] = this.xy(node);
            return [width / 2 + x * scale, height / 2 - y * scale];
        };
        const node = this.data.selectable.get(this.state.selected);
        const selectedEdges = new Set(node?.edges ?? []);
        for (const { edge } of this.entries) {
            if (!this.visible(edge.height) || edge.members.length < 2) continue;
            ctx.beginPath();
            ctx.moveTo(...position(edge.boundary[0]));
            for (const member of edge.boundary.slice(1)) ctx.lineTo(...position(member));
            if (edge.members.length > 2) ctx.closePath();
            ctx.strokeStyle = selectedEdges.has(edge) ? theme.overviewFocus : (node ? theme.overviewContext : theme.overviewIdle);
            ctx.lineWidth = selectedEdges.has(edge) ? 1.55 : 0.7;
            ctx.stroke();
        }
        this.mapPoints = [];
        for (const candidate of this.data.nodes.values()) {
            if (candidate.edges.length ? !candidate.edges.some((edge) => this.visible(edge.height)) : !this.visible(0)) continue;
            const [x, y] = position(candidate);
            this.mapPoints.push({ node: candidate, x, y });
            ctx.fillStyle = candidate === node ? theme.overviewFocus : theme.overviewPoint;
            ctx.fillRect(x - 0.9, y - 0.9, 1.8, 1.8);
        }
        if (node) {
            const [sx, sy] = position(node);
            if (this.state.mentalHints && Array.isArray(this.compareOtherNodeXY)) {
                const ox = width / 2 + this.compareOtherNodeXY[0] * scale;
                const oy = height / 2 - this.compareOtherNodeXY[1] * scale;
                if (Math.hypot(ox - sx, oy - sy) > 1.0) {
                    ctx.beginPath();
                    ctx.moveTo(sx, sy);
                    ctx.lineTo(ox, oy);
                    ctx.strokeStyle = theme.mentalHint;
                    ctx.lineWidth = 1.25;
                    ctx.stroke();
                    ctx.beginPath();
                    ctx.arc(ox, oy, 2.8, 0, 2 * Math.PI);
                    ctx.strokeStyle = theme.mentalHint;
                    ctx.lineWidth = 1.2;
                    ctx.stroke();
                }
            }
            ctx.beginPath();
            ctx.arc(sx, sy, 4.0, 0, 2 * Math.PI);
            ctx.strokeStyle = theme.overviewFocus;
            ctx.lineWidth = 1.6;
            ctx.stroke();
        }
        const targetX = width / 2 + this.controls.target.x * scale;
        const targetY = height / 2 - this.controls.target.y * scale;
        ctx.beginPath();
        ctx.moveTo(targetX - direction.x * 15, targetY + direction.y * 15);
        ctx.lineTo(targetX, targetY);
        ctx.strokeStyle = theme.overviewRay;
        ctx.lineWidth = 1.6;
        ctx.stroke();
    }

    closest(points, x, y, tolerance) {
        let closest = null;
        let distance = tolerance ** 2;
        for (const point of points) {
            const candidate = (point.x - x) ** 2 + (point.y - y) ** 2;
            if (candidate < distance) {
                closest = point.node;
                distance = candidate;
            }
        }
        return closest;
    }

    pick(event) {
        if (!this.data || !this.state) return null;
        const rect = this.renderer.domElement.getBoundingClientRect();
        const vector = new this.THREE.Vector3();
        const projected = [];
        for (const { node, x, y, height } of this.points) {
            if (!this.visible(height)) continue;
            vector.set(x, y, this.heightToZ(height)).project(this.camera);
            if (vector.z < -1 || vector.z > 1) continue;
            projected.push({ node, x: (vector.x + 1) * rect.width / 2, y: (1 - vector.y) * rect.height / 2, z: vector.z });
        }
        projected.sort((a, b) => a.z - b.z);
        return this.closest(projected, event.clientX - rect.left, event.clientY - rect.top, 10);
    }
}

function setText(id, value) {
    const el = byId(id);
    if (el) el.textContent = value;
}

function setAttr(id, name, value) {
    const el = byId(id);
    if (el) el.setAttribute(name, value);
}

async function launch() {
    const [THREE, { OrbitControls }] = await Promise.all([
        import("three"), import("three/addons/controls/OrbitControls.js"),
    ]);
    let frames = null;
    let syncing = false;
    let bounds = boundsOf([]);
    let selected = null;
    let selectable = new Map();
    let views;
    let anonymizeLabels = false;
    let pierceEnabled = false;
    let zghostEnabled = false;
    let activeCooptMode = null;
    let highlightedEdgeId = null;
    let abComparisonCache = { key: "", data: null };
    let viewAngles = { azimuth: ANGLES.azimuth, elevation: ANGLES.elevation };

    function visibleViews() { return views.filter((view) => !view.element.hidden); }
    function activeViews() { return visibleViews().filter((view) => view.data); }
    function state() {
        const framing = UI.framing?.value === "core" ? "core" : "full";
        const coreFactor = framing === "core" ? (bounds.core?.scale ?? 1) : 1;
        const baseStep = bounds.height > 0 ? adaptiveLayerStep(bounds.height) : LAYER_STEP;
        return {
            selected,
            low: UI.low.valueAsNumber || 0,
            high: UI.high.valueAsNumber || 0,
            step: baseStep * coreFactor * UI.spacing.valueAsNumber,
            expand: UI.expand ? (UI.expand.valueAsNumber || 1.0) : 1.0,
            theme: UI.theme.value === "dark" ? "dark" : "light",
            lang: currentLang,
            framing,
            xray: UI.xray.checked,
            cues: UI.cues.checked,
            opaque: UI.opaque ? UI.opaque.checked : false,
            fillet: UI.fillet ? UI.fillet.checked : false,
            hubPillars: UI.hubPillars ? UI.hubPillars.checked : true,
            anonymize: anonymizeLabels,
            pierce: UI.pierce ? UI.pierce.checked : pierceEnabled,
            zghost: UI.zghost ? UI.zghost.checked : zghostEnabled,
            cooptMode: activeCooptMode,
            mentalHints: UI.mentalHints ? UI.mentalHints.checked : true,
            highlightedEdgeId,
        };
    }

    function applyLanguage(langKey) {
        currentLang = langKey === "en" ? "en" : "ja";
        const L = t();
        document.documentElement.setAttribute("lang", currentLang);
        document.title = L.title;
        setText("app-title", L.title);
        setText("label-file-a", L.openA);
        setText("label-file-b", L.openB);
        setAttr("file-a", "aria-label", L.openAAria);
        setAttr("file-b", "aria-label", L.openBAria);
        setText("remove-b", L.closeB);
        setText("reset-view", L.resetView);
        setText("focus-zoom", L.focusZoom);
        setText("label-theme", L.theme);
        setAttr("theme-mode", "aria-label", L.themeAria);
        if (UI.theme && UI.theme.options?.length >= 2) {
            UI.theme.options[0].textContent = L.themeLight;
            UI.theme.options[1].textContent = L.themeDark;
        }
        setText("label-lang", L.lang);
        setAttr("lang-mode", "aria-label", L.langAria);
        if (UI.lang && UI.lang.options?.length >= 2) {
            UI.lang.options[0].textContent = L.langJa;
            UI.lang.options[1].textContent = L.langEn;
            UI.lang.value = currentLang;
        }
        setAttr("sidebar", "aria-label", L.sidebarAria);
        setText("coopt-mode-title", L.cooptModeTitle);
        setAttr("coopt-mode-group", "aria-label", L.cooptModeGroupAria);
        if (UI.cooptModeGroup) {
            const cooptLabels = { mode_a: L.cooptBtnModeA, mode_b: L.cooptBtnModeB, compare_ab: L.cooptBtnCompare };
            for (const btn of UI.cooptModeGroup.querySelectorAll(".coopt-mode-btn")) {
                if (cooptLabels[btn.dataset.cooptMode]) btn.textContent = cooptLabels[btn.dataset.cooptMode];
            }
        }
        setText("label-ab-preset", L.abPresetLabel);
        setAttr("ab-preset-dataset", "aria-label", L.abPresetAria);
        if (UI.abPresetSelect && UI.abPresetSelect.options?.length >= 2) {
            UI.abPresetSelect.options[0].textContent = L.abPresetOptDblp;
            UI.abPresetSelect.options[1].textContent = L.abPresetOptMarseille;
        }
        setText("load-ab-preset", L.loadPresetBtn);
        setText("label-mental-hints", L.mentalHintsLabel);
        setAttr("chip-mental-hints", "title", L.mentalHintsTitle);
        setText("mode-diff-title", L.modeDiffTitle);
        setText("style-title", L.styleTitle);
        setAttr("global-style", "aria-label", L.styleGroupAria);
        const modeMap = { fill: L.modeFill, outline: L.modeOutline, focus: L.modeFocus };
        for (const btn of UI.globalStyle.querySelectorAll(".mode-btn")) {
            if (modeMap[btn.dataset.style]) btn.textContent = modeMap[btn.dataset.style];
        }
        setText("style-hint", L.styleHint);
        setText("label-xray", L.xray);
        setAttr("chip-xray", "title", L.xrayTitle);
        setText("label-cues", L.cues);
        setAttr("chip-cues", "title", L.cuesTitle);
        setText("label-opaque", L.opaque);
        setAttr("chip-opaque", "title", L.opaqueTitle);
        setText("label-fillet", L.fillet);
        setAttr("chip-fillet", "title", L.filletTitle);
        setText("label-hubpillars", L.hubPillars);
        setAttr("chip-hubpillars", "title", L.hubPillarsTitle);
        setText("label-anonymize", L.anonymize);
        setAttr("chip-anonymize", "title", L.anonymizeTitle);
        setText("label-pierce", L.pierce);
        setAttr("chip-pierce", "title", L.pierceTitle);
        setText("label-zghost", L.zghost);
        setAttr("chip-zghost", "title", L.zghostTitle);
        setText("camera-title", L.cameraTitle);
        setText("label-elevation", L.elevation);
        setAttr("elevation-presets", "aria-label", L.elevationAria);
        setText("label-azimuth", L.azimuth);
        setAttr("azimuth-presets", "aria-label", L.azimuthAria);
        setText("label-framing", L.framing);
        setAttr("framing-mode", "aria-label", L.framingAria);
        if (UI.framing && UI.framing.options?.length >= 2) {
            UI.framing.options[0].textContent = L.framingFull;
            UI.framing.options[1].textContent = L.framingCore;
        }
        setText("layers-title", L.layersTitle);
        setText("layers-hint", L.layersHint);
        setText("label-low", L.low);
        setText("label-high", L.high);
        setText("all-layers", L.allLayers);
        setText("label-spacing", L.spacing);
        setText("label-expand", L.expand);
        setText("vertex-title", L.vertexTitle);
        setText("clear-node", L.clearNode);
        setText("label-query", L.queryLabel);
        setAttr("node-query", "placeholder", L.queryPlaceholder);
        setAttr("node-results", "aria-label", L.resultsAria);
        setText("vertex-hint", L.vertexHint);

        for (const slot of ["a", "b"]) {
            const upper = slot.toUpperCase();
            const pane = byId("pane-" + slot);
            if (!pane) continue;
            pane.setAttribute("aria-label", L.layoutPrefix + upper);
            const nameEl = pane.querySelector(".pane-name");
            if (nameEl) nameEl.textContent = L.layoutPrefix + upper;
            const styleLbl = pane.querySelector(".pane-style-label");
            if (styleLbl) styleLbl.textContent = L.renderLabel;
            const styleSel = byId("style-" + slot);
            if (styleSel) {
                styleSel.setAttribute("aria-label", L.renderAria(upper));
                if (styleSel.options?.length >= 3) {
                    styleSel.options[0].textContent = L.modeFill;
                    styleSel.options[1].textContent = L.modeOutline;
                    styleSel.options[2].textContent = L.modeFocus;
                }
            }
            const cap = pane.querySelector(".overview-caption");
            if (cap) cap.textContent = L.xyMap;
            const ov = pane.querySelector(".overview");
            if (ov) ov.setAttribute("aria-label", L.xyMapAria(upper));
            const degT = pane.querySelector(".legend-degree-title");
            if (degT) degT.textContent = L.legendDegreeTitle;
            const degS = pane.querySelector(".legend-degree-scale");
            if (degS) degS.textContent = L.legendDegreeScale;
            const lf = pane.querySelector(".legend-focus");
            if (lf) lf.textContent = L.legendFocus;
            const lc = pane.querySelector(".legend-ctx");
            if (lc) lc.textContent = L.legendCtx;
            const ls = pane.querySelector(".legend-socket");
            if (ls) ls.textContent = L.legendSocket;
            const lp = pane.querySelector(".legend-pierce");
            if (lp) lp.textContent = L.legendPierce;
        }
        if (views) {
            for (const view of views) {
                view.renderer.domElement.setAttribute("aria-label", L.stageAria(view.slot.toUpperCase()));
                view.updateDatasetDisplay(anonymizeLabels);
            }
            updateStatus();
            refresh();
        } else {
            notify(L.loadingViewer);
        }
    }

    function requestRender() {
        if (frames !== null) return;
        frames = requestAnimationFrame(() => {
            frames = null;
            for (const view of activeViews()) view.render();
        });
    }
    function syncGlobalStyleButtons() {
        const active = activeViews();
        const modes = new Set(active.map((view) => view.styleSelect.value));
        const sharedMode = modes.size === 1 ? Array.from(modes)[0] : null;
        for (const btn of UI.globalStyle.querySelectorAll(".mode-btn")) {
            btn.setAttribute("aria-pressed", String(btn.dataset.style === sharedMode));
        }
    }
    function syncPresetButtons() {
        const elDeg = Math.round(viewAngles.elevation * 180 / Math.PI);
        const azDeg = ((Math.round(viewAngles.azimuth * 180 / Math.PI) % 360) + 360) % 360;
        if (UI.elevationPresets) {
            for (const btn of UI.elevationPresets.querySelectorAll(".preset-btn")) {
                const target = Number(btn.dataset.el);
                const pressed = target === 90 ? elDeg >= 88 : Math.abs(elDeg - target) <= 1;
                btn.setAttribute("aria-pressed", String(pressed));
            }
        }
        if (UI.azimuthPresets) {
            for (const btn of UI.azimuthPresets.querySelectorAll(".preset-btn")) {
                const target = ((Number(btn.dataset.az) % 360) + 360) % 360;
                btn.setAttribute("aria-pressed", String(Math.abs(azDeg - target) <= 1));
            }
        }
    }
    function applyTheme() {
        const themeKey = UI.theme.value === "dark" ? "dark" : "light";
        document.documentElement.setAttribute("data-theme", themeKey);
        if (!views) return;
        const useFillet = state().fillet;
        for (const view of views) view.rebuild(bounds, themeKey, useFillet);
        refresh();
    }
    function applyFillet() {
        if (!views) return;
        const st = state();
        for (const view of views) view.rebuild(bounds, st.theme, st.fillet);
        refresh();
    }
    function applyAnonymizeToggle() {
        anonymizeLabels = Boolean(UI.anonymize?.checked);
        const prevSelectedId = selected ? selectable.get(selected)?.id : null;
        for (const view of views) {
            if (!view.rawPayload) continue;
            const reparsed = dataset(view.rawPayload, anonymizeLabels);
            view.setDataset(reparsed, view.rawFilename, view.rawPayload, anonymizeLabels);
        }
        updateBounds(false);
        if (prevSelectedId !== null && prevSelectedId !== undefined) {
            const match = Array.from(selectable.values()).find((n) => n.id === prevSelectedId);
            if (match) choose(match.key);
        }
    }
    function projectedSpan(hx, hy, totalZ, pad = 0.07) {
        const ax = hx + pad;
        const ay = hy + pad;
        const sinAz = Math.abs(Math.sin(viewAngles.azimuth));
        const cosAz = Math.abs(Math.cos(viewAngles.azimuth));
        const sinEl = Math.abs(Math.sin(viewAngles.elevation));
        const cosEl = Math.abs(Math.cos(viewAngles.elevation));
        const projW = 2 * (ax * sinAz + ay * cosAz);
        const projH = 2 * (ax * sinEl * cosAz + ay * sinEl * sinAz) + totalZ * cosEl;
        return { projW, projH };
    }
    function currentMaxZ() {
        const active = activeViews();
        const step = state().step;
        if (!active.length) return bounds.height * step;
        return Math.max(...active.map((v) => v.heightToZ(bounds.height, step)));
    }
    function fit() {
        const panes = visibleViews().filter((view) => view.stage.clientWidth > 0 && view.stage.clientHeight > 0);
        if (!panes.length) return;
        const totalZ = currentMaxZ();
        const { projW, projH } = projectedSpan(bounds.halfX, bounds.halfY, totalZ);
        const minW = Math.min(...panes.map(({ stage }) => stage.clientWidth));
        const minH = Math.min(...panes.map(({ stage }) => stage.clientHeight));
        const unitsPerPixel = Math.max(projW / minW, projH / minH) * 1.06;
        for (const view of panes) view.size(unitsPerPixel);
        requestRender();
    }
    function syncCamera(source) {
        if (syncing || !views) return;
        syncing = true;
        for (const target of views) {
            if (target === source) continue;
            target.camera.position.copy(source.camera.position);
            target.camera.zoom = source.camera.zoom;
            target.camera.updateProjectionMatrix();
            target.controls.target.copy(source.controls.target);
            target.controls.update();
        }
        syncing = false;
        requestRender();
    }
    function applyCameraAnglesKeepingTarget() {
        const totalZ = currentMaxZ();
        const distance = Math.max(2, Math.hypot(1, 1, totalZ) * 2);
        syncing = true;
        for (const view of views) {
            const target = view.controls.target;
            view.camera.near = distance / 1000;
            view.camera.far = distance * 8 + totalZ * 2;
            view.camera.position.set(
                target.x + distance * Math.cos(viewAngles.azimuth) * Math.cos(viewAngles.elevation),
                target.y + distance * Math.sin(viewAngles.azimuth) * Math.cos(viewAngles.elevation),
                target.z + distance * Math.sin(viewAngles.elevation),
            );
            view.camera.updateProjectionMatrix();
            view.controls.update();
        }
        syncing = false;
        syncPresetButtons();
        requestRender();
    }
    function resetView() {
        if (views) {
            for (const view of views) view.focusZoomed = false;
        }
        fit();
        const st = state();
        const totalZ = currentMaxZ();
        const distance = Math.max(2, Math.hypot(1, 1, totalZ) * 2);
        const isCore = st.framing === "core" && bounds.core && bounds.core.scale < 0.999;
        let targetX = 0;
        let targetY = 0;
        let initialZoom = 1;
        if (isCore) {
            targetX = bounds.core.normMidX;
            targetY = bounds.core.normMidY;
            const visible = visibleViews().filter((v) => v.stage.clientWidth > 0 && v.stage.clientHeight > 0);
            if (visible.length) {
                const { projW, projH } = projectedSpan(bounds.core.halfX, bounds.core.halfY, totalZ, 0.055 * bounds.core.scale);
                const camW = visible[0].camera.right - visible[0].camera.left;
                const camH = visible[0].camera.top - visible[0].camera.bottom;
                if (projW > EPSILON && projH > EPSILON && camW > EPSILON && camH > EPSILON) {
                    initialZoom = Math.min(12, Math.max(1, Math.min(camW / projW, camH / projH) * 0.94));
                }
            }
        }
        syncing = true;
        for (const view of views) {
            const target = view.controls.target.set(targetX, targetY, totalZ / 2);
            view.camera.near = distance / 1000;
            view.camera.far = distance * 8 + totalZ * 2;
            view.camera.position.set(
                target.x + distance * Math.cos(viewAngles.azimuth) * Math.cos(viewAngles.elevation),
                target.y + distance * Math.sin(viewAngles.azimuth) * Math.cos(viewAngles.elevation),
                target.z + distance * Math.sin(viewAngles.elevation),
            );
            view.camera.zoom = initialZoom;
            view.camera.updateProjectionMatrix();
            view.controls.update();
        }
        syncing = false;
        syncPresetButtons();
        refresh();
    }
    function focusZoomSelection() {
        const active = activeViews();
        const selectedKey = selected;
        if (!selectedKey || !active.length) return;
        let minX = Infinity;
        let maxX = -Infinity;
        let minY = Infinity;
        let maxY = -Infinity;
        let minZ = Infinity;
        let maxZ = -Infinity;
        for (const view of active) {
            const node = view.data.selectable.get(selectedKey);
            if (!node) continue;
            const { direct } = computeOneHopEdges(node, view.data.edges, view.xy);
            for (const edge of direct) {
                if (!view.visible(edge.height)) continue;
                const z = view.heightToZ(edge.height);
                minZ = Math.min(minZ, z);
                maxZ = Math.max(maxZ, z);
                for (const member of edge.members) {
                    const [x, y] = view.xy(member);
                    minX = Math.min(minX, x);
                    maxX = Math.max(maxX, x);
                    minY = Math.min(minY, y);
                    maxY = Math.max(maxY, y);
                }
            }
        }
        if (!Number.isFinite(minX)) return;
        for (const view of views) view.focusZoomed = true;
        const cx = (minX + maxX) / 2;
        const cy = (minY + maxY) / 2;
        const cz = (minZ + maxZ) / 2;
        const { projW, projH } = projectedSpan((maxX - minX) / 2, (maxY - minY) / 2, Math.max(0.02, maxZ - minZ), 0.055);
        const camW = active[0].camera.right - active[0].camera.left;
        const camH = active[0].camera.top - active[0].camera.bottom;
        const zoom = Math.min(18, Math.max(1, Math.min(camW / projW, camH / projH) * 0.88));
        const totalZ = currentMaxZ();
        const distance = Math.max(2, Math.hypot(1, 1, totalZ) * 2);
        syncing = true;
        for (const view of views) {
            const target = view.controls.target.set(cx, cy, cz);
            view.camera.position.set(
                target.x + distance * Math.cos(viewAngles.azimuth) * Math.cos(viewAngles.elevation),
                target.y + distance * Math.sin(viewAngles.azimuth) * Math.cos(viewAngles.elevation),
                target.z + distance * Math.sin(viewAngles.elevation),
            );
            view.camera.zoom = zoom;
            view.camera.updateProjectionMatrix();
            view.controls.update();
        }
        syncing = false;
        refresh();
    }
    function updateResults() {
        const loc = t().locale;
        const needle = UI.query.value.trim().toLocaleLowerCase(loc);
        const options = document.createDocumentFragment();
        for (const node of selectable.values()) {
            const label = node.label + " · ID " + String(node.id);
            if (!label.toLocaleLowerCase(loc).includes(needle) && node.key !== selected) continue;
            options.append(new Option(label, node.key, false, node.key === selected));
        }
        UI.results.replaceChildren(options);
        if (selected === null) UI.results.selectedIndex = -1;
    }
    function updateDetails() {
        const node = selectable.get(selected);
        UI.clear.disabled = !node;
        UI.focusZoom.disabled = !node;
        UI.details.hidden = !node;
        UI.details.replaceChildren();
        if (!node) return;
        const L = t();
        const title = document.createElement("h3");
        title.className = "selected";
        title.textContent = node.label + " · ID " + String(node.id);
        UI.details.append(title);
        for (const view of activeViews()) {
            const candidate = view.data.selectable.get(selected);
            const edges = Array.from(candidate?.edges ?? []).sort((a, b) => a.height - b.height);
            const heights = edges.map((e) => e.height);
            const span = heights.length > 1 ? Math.max(...heights) - Math.min(...heights) : 0;
            const heading = document.createElement("p");
            heading.className = "muted";
            heading.textContent = L.detailHeading(view.slot.toUpperCase(), edges.length, fmt(span));
            UI.details.append(heading);
            if (edges.length) {
                const groups = new Map();
                for (const edge of edges) {
                    if (!groups.has(edge.height)) groups.set(edge.height, []);
                    groups.get(edge.height).push(edge.label);
                }
                for (const [height, labels] of groups) {
                    if (labels.length < 2) continue;
                    const group = document.createElement("details");
                    group.className = "layer-group";
                    const summary = document.createElement("summary");
                    summary.textContent = L.layerGroupSummary(fmt(height), labels.length);
                    const members = document.createElement("p");
                    members.textContent = labels.join(L.layerGroupJoin);
                    group.append(summary, members);
                    UI.details.append(group);
                }
                const list = document.createElement("ul");
                list.className = "memberships";
                for (const edge of edges) {
                    const item = document.createElement("li");
                    const position = view.data.integerLevels
                        ? L.memberPosInt(fmt(edge.height))
                        : L.memberPosFloat(fmt(edge.height));
                    item.textContent = position + " · " + edge.label;
                    if (!view.visible(edge.height)) item.className = "muted";
                    list.append(item);
                }
                UI.details.append(list);
            }
        }
    }
    function getABComparison() {
        if (!views || !views[0]?.data || !views[1]?.data || views[1].element.hidden) return null;
        const key = String(views[0].revision) + ":" + String(views[1].revision);
        if (abComparisonCache.key !== key) {
            abComparisonCache = { key, data: computeABComparison(views[0], views[1]) };
        }
        return abComparisonCache.data;
    }
    function syncCooptModeUI() {
        const L = t();
        if (UI.cooptModeGroup) {
            for (const btn of UI.cooptModeGroup.querySelectorAll(".coopt-mode-btn")) {
                btn.setAttribute("aria-pressed", String(btn.dataset.cooptMode === activeCooptMode));
            }
        }
        if (UI.cooptModeHint) {
            if (activeCooptMode === "mode_a") UI.cooptModeHint.textContent = L.cooptHintModeA;
            else if (activeCooptMode === "mode_b") UI.cooptModeHint.textContent = L.cooptHintModeB;
            else if (activeCooptMode === "compare_ab") UI.cooptModeHint.textContent = L.cooptHintCompare;
            else UI.cooptModeHint.textContent = L.cooptHintDefault;
        }
        if (views) {
            const badges = [UI.modeBadgeA, UI.modeBadgeB];
            views.forEach((view, idx) => {
                const badge = badges[idx];
                if (!badge) return;
                const mode = inferViewMode(view);
                badge.hidden = !mode;
                badge.dataset.mode = mode || "";
                if (mode === "mode_a") {
                    badge.textContent = L.modeABadge;
                    badge.title = L.modeADesc;
                } else if (mode === "mode_b") {
                    badge.textContent = L.modeBBadge;
                    badge.title = L.modeBDesc;
                } else {
                    badge.textContent = "";
                    badge.title = "";
                }
            });
        }
    }
    function updateComparisonHints() {
        if (!views) return;
        const ab = getABComparison();
        const showHints = Boolean(ab && selected && (UI.mentalHints ? UI.mentalHints.checked : true));
        for (const view of views) view.compareOtherNodeXY = null;
        if (showHints) {
            const nodeA = views[0].data.selectable.get(selected);
            const nodeB = views[1].data.selectable.get(selected);
            const matchA = nodeA || (nodeB ? views[0].data.nodes.get(nodeB.id) : null);
            const matchB = nodeB || (nodeA ? views[1].data.nodes.get(nodeA.id) : null);
            if (matchA && matchB) {
                views[0].compareOtherNodeXY = views[1].xy(matchB);
                views[1].compareOtherNodeXY = views[0].xy(matchA);
            }
        }
        if (UI.modeDiffPanel && UI.modeDiffBody) {
            if (!ab) {
                UI.modeDiffPanel.hidden = true;
                UI.modeDiffBody.replaceChildren();
            } else {
                const L = t();
                UI.modeDiffPanel.hidden = false;
                const dk = (ab.deltaK > 0 ? "+" : "") + fmt(ab.deltaK);
                const db = (ab.deltaB > 0 ? "+" : "") + fmt(ab.deltaB);
                const cells = [
                    [L.diffLayersK, fmt(ab.kA) + " → " + fmt(ab.kB) + " (" + dk + ")"],
                    [L.diffPillarB, fmt(ab.bA) + " → " + fmt(ab.bB) + " (" + db + ")"],
                    [L.diffDispMean, fmt(ab.dispMean) + " (max " + fmt(ab.dispMax) + ")"],
                    [L.diffKnn5, (ab.knnMean * 100).toFixed(1) + "%"],
                ];
                const frag = document.createDocumentFragment();
                for (const [kLabel, val] of cells) {
                    const box = document.createElement("div");
                    box.className = "diff-metric";
                    const lbl = document.createElement("span");
                    lbl.className = "muted";
                    lbl.textContent = kLabel;
                    const strong = document.createElement("strong");
                    strong.textContent = val;
                    box.append(lbl, strong);
                    frag.append(box);
                }
                UI.modeDiffBody.replaceChildren(frag);
            }
        }
    }
    function updateFocusAlignmentUI() {
        if (!UI.focusAlignPanel) return;
        const ab = getABComparison();
        const node = selected ? selectable.get(selected) : null;
        if (!ab || !node) {
            UI.focusAlignPanel.hidden = true;
            UI.focusAlignPanel.replaceChildren();
            return;
        }
        const L = t();
        UI.focusAlignPanel.hidden = false;
        const frag = document.createDocumentFragment();
        const disp = ab.dispById.get(node.id);
        const knn = ab.knnForNodeId(node.id);
        const dispStr = Number.isFinite(disp) ? fmt(disp) : "-";
        const knnStr = Number.isFinite(knn) ? (knn * 100).toFixed(0) + "%" : "-";
        const summary = document.createElement("p");
        summary.className = "muted";
        summary.textContent = L.diffFocusVertex(node.label, dispStr, knnStr);
        frag.append(summary);

        const nodeA = views[0].data.selectable.get(selected) || views[0].data.nodes.get(node.id);
        const nodeB = views[1].data.selectable.get(selected) || views[1].data.nodes.get(node.id);
        const spanOf = (n) => {
            if (!n || n.edges.length < 2) return 0;
            const hs = n.edges.map((e) => e.height);
            return Math.max(...hs) - Math.min(...hs);
        };
        const spanLine = document.createElement("p");
        spanLine.className = "muted";
        spanLine.textContent = L.diffFocusSpan(fmt(spanOf(nodeA)), fmt(spanOf(nodeB)));
        frag.append(spanLine);

        const heading = document.createElement("h3");
        heading.textContent = L.alignHeading;
        frag.append(heading);

        const mapA = new Map((nodeA?.edges ?? []).map((e) => [e.id, e]));
        const mapB = new Map((nodeB?.edges ?? []).map((e) => [e.id, e]));
        const allIds = Array.from(new Set([...mapA.keys(), ...mapB.keys()]));
        allIds.sort((idA, idB) => {
            const eA = mapA.get(idA) || mapB.get(idA);
            const eB = mapA.get(idB) || mapB.get(idB);
            return compareIncidentEdges(eA, eB);
        });
        const list = document.createElement("div");
        list.className = "align-list";
        for (const edgeId of allIds) {
            const eA = mapA.get(edgeId);
            const eB = mapB.get(edgeId);
            const refEdge = eA || eB;
            const col = (eA && views[0].focusColors.get(eA)) || (eB && views[1].focusColors.get(eB));
            const hex = col ? "#" + col.getHexString(THREE.SRGBColorSpace) : "#64748b";
            const btn = document.createElement("button");
            btn.type = "button";
            btn.className = "align-btn";
            if (highlightedEdgeId !== null && String(highlightedEdgeId) === String(edgeId)) {
                btn.classList.add("is-active");
            }
            const lblWrap = document.createElement("span");
            lblWrap.className = "align-label";
            const swatch = document.createElement("span");
            swatch.className = "align-swatch";
            swatch.style.backgroundColor = hex;
            const lblText = document.createElement("span");
            lblText.className = "align-label-text";
            lblText.textContent = refEdge.label;
            lblText.title = refEdge.label;
            lblText.setAttribute("title", refEdge.label);
            lblWrap.append(swatch, lblText);
            const layers = document.createElement("span");
            layers.className = "align-layers";
            let layerSummary;
            if (eA && eB) {
                const dl = eB.height - eA.height;
                layerSummary = "L" + fmt(eA.height) + "→L" + fmt(eB.height) + (dl !== 0 ? " (" + (dl > 0 ? "+" : "") + fmt(dl) + ")" : "");
            } else {
                layerSummary = L.alignMissing;
            }
            layers.textContent = layerSummary;
            const fullTooltip = refEdge.label + " (" + layerSummary + ")";
            btn.title = fullTooltip;
            btn.setAttribute("title", fullTooltip);
            btn.append(lblWrap, layers);
            btn.addEventListener("click", () => {
                highlightedEdgeId = (highlightedEdgeId !== null && String(highlightedEdgeId) === String(edgeId)) ? null : edgeId;
                refresh();
            });
            list.append(btn);
        }
        frag.append(list);
        UI.focusAlignPanel.replaceChildren(frag);
    }
    function refresh() {
        if (!views) return;
        syncCooptModeUI();
        updateComparisonHints();
        const settings = state();
        syncGlobalStyleButtons();
        for (const view of activeViews()) view.prepare(settings);
        updateDetails();
        updateFocusAlignmentUI();
        requestRender();
    }
    function choose(key) {
        selected = selectable.has(key) ? key : null;
        highlightedEdgeId = null;
        if (!selected && views) {
            for (const view of views) view.focusZoomed = false;
        }
        updateResults();
        refresh();
    }
    function resetRange() {
        UI.low.value = 0;
        UI.high.value = bounds.height;
    }
    function updateBounds(shouldResetView = true) {
        bounds = boundsOf(activeViews().map((view) => view.data));
        UI.panes.classList.toggle("compare", !views[1].element.hidden);
        UI.close.hidden = views[1].element.hidden;
        resetRange();
        selectable = new Map();
        for (const view of activeViews()) {
            for (const [key, node] of view.data.selectable) {
                if (!selectable.has(key)) selectable.set(key, node);
            }
        }
        if (!selectable.has(selected)) selected = null;
        const st = state();
        for (const view of views) view.rebuild(bounds, st.theme, st.fillet);
        updateResults();
        if (shouldResetView) resetView();
        else refresh();
    }
    function updateStatus() {
        const errors = views.map((view) => view.error).filter(Boolean);
        const loading = views.filter((view) => view.loading).map((view) => view.slot.toUpperCase());
        const message = [...errors];
        if (loading.length) message.push(t().loadingSlots(loading));
        notify(message.join(" "), errors.length > 0);
    }
    async function load(view, filename, read, meta = {}) {
        const revision = ++view.revision;
        view.loading = true;
        view.error = "";
        updateStatus();
        try {
            const payload = await read();
            const parsed = dataset(payload, anonymizeLabels);
            if (revision !== view.revision) return;
            boundsOf([parsed, ...views.filter((other) => other !== view && other.data).map((other) => other.data)]);
            view.assignedMode = meta.assignedMode ?? null;
            view.presetKey = meta.presetKey ?? null;
            view.setDataset(parsed, filename, payload, anonymizeLabels);
            updateBounds(true);
        } catch (error) {
            if (revision === view.revision) view.error = t().openError(view.slot.toUpperCase(), error.message);
        } finally {
            if (revision === view.revision) {
                view.loading = false;
                updateStatus();
            }
        }
    }
    function loadURL(view, value, meta = {}) {
        return load(view, value, async () => {
            const url = new URL(value, window.location.href);
            if (url.origin !== window.location.origin || !/^https?:$/.test(url.protocol)) {
                throw new Error(t().errSameOrigin);
            }
            const response = await fetch(url, { mode: "same-origin", redirect: "error" });
            if (!response.ok) throw new Error(t().errHttp(response.status));
            return response.json();
        }, meta);
    }
    async function loadCooptPreset(presetKey, mode) {
        const preset = MODE_AB_PRESETS[presetKey];
        if (!preset) return;
        const resolved = normalizeCooptMode(mode) || "compare_ab";
        activeCooptMode = resolved;
        if (resolved === "compare_ab") {
            await Promise.all([
                loadURL(views[0], preset.mode_a, { assignedMode: "mode_a", presetKey }),
                loadURL(views[1], preset.mode_b, { assignedMode: "mode_b", presetKey }),
            ]);
        } else {
            const targetUrl = resolved === "mode_b" ? preset.mode_b : preset.mode_a;
            views[1].revision++;
            views[1].loading = false;
            views[1].error = "";
            views[1].assignedMode = null;
            views[1].presetKey = null;
            views[1].setDataset(null, "", null, anonymizeLabels);
            await loadURL(views[0], targetUrl, { assignedMode: resolved, presetKey });
        }
    }

    views = ["a", "b"].map((slot) => new View(THREE, OrbitControls, slot, syncCamera, choose));
    const observer = new ResizeObserver(fit);
    for (const view of views) {
        view.styleSelect.addEventListener("change", refresh);
        observer.observe(view.stage);
        observer.observe(view.overview);
        const fileInput = byId("file-" + view.slot);
        fileInput.addEventListener("change", () => {
            const file = fileInput.files[0];
            fileInput.value = "";
            if (file) load(view, file.name, async () => JSON.parse(await file.text()));
        });
        fileInput.disabled = false;
    }
    for (const btn of UI.globalStyle.querySelectorAll(".mode-btn")) {
        btn.addEventListener("click", () => {
            const mode = btn.dataset.style;
            for (const view of views) view.styleSelect.value = mode;
            refresh();
        });
    }
    if (UI.cooptModeGroup) {
        for (const btn of UI.cooptModeGroup.querySelectorAll(".coopt-mode-btn")) {
            btn.addEventListener("click", () => {
                const mode = normalizeCooptMode(btn.dataset.cooptMode);
                if (!mode) return;
                activeCooptMode = mode;
                const activePreset = views[0].presetKey || views[1].presetKey;
                if (activePreset && MODE_AB_PRESETS[activePreset]) {
                    loadCooptPreset(activePreset, mode);
                    return;
                }
                if (mode === "mode_a" || mode === "mode_b") {
                    views[0].assignedMode = mode;
                } else if (mode === "compare_ab") {
                    if (!views[1].data) {
                        const chosenPreset = UI.abPresetSelect?.value;
                        if (chosenPreset && MODE_AB_PRESETS[chosenPreset]) {
                            loadCooptPreset(chosenPreset, "compare_ab");
                            return;
                        }
                    }
                    views[0].assignedMode = views[0].assignedMode || "mode_a";
                    if (views[1].data) views[1].assignedMode = views[1].assignedMode || "mode_b";
                }
                refresh();
            });
        }
    }
    if (UI.loadAbPreset) {
        UI.loadAbPreset.addEventListener("click", () => {
            const presetKey = UI.abPresetSelect?.value || "dblp_tvcg";
            const targetMode = activeCooptMode || "compare_ab";
            loadCooptPreset(presetKey, targetMode);
        });
    }
    if (UI.mentalHints) UI.mentalHints.addEventListener("change", refresh);
    if (UI.elevationPresets) {
        for (const btn of UI.elevationPresets.querySelectorAll(".preset-btn")) {
            btn.addEventListener("click", () => {
                const deg = Number(btn.dataset.el);
                viewAngles.elevation = (deg >= 90 ? 89.5 : deg) * Math.PI / 180;
                applyCameraAnglesKeepingTarget();
            });
        }
    }
    if (UI.azimuthPresets) {
        for (const btn of UI.azimuthPresets.querySelectorAll(".preset-btn")) {
            btn.addEventListener("click", () => {
                const deg = Number(btn.dataset.az);
                viewAngles.azimuth = deg * Math.PI / 180;
                applyCameraAnglesKeepingTarget();
            });
        }
    }
    UI.theme.addEventListener("change", applyTheme);
    if (UI.lang) UI.lang.addEventListener("change", () => applyLanguage(UI.lang.value));
    if (UI.framing) UI.framing.addEventListener("change", resetView);
    UI.xray.addEventListener("change", refresh);
    UI.cues.addEventListener("change", refresh);
    if (UI.opaque) UI.opaque.addEventListener("change", refresh);
    if (UI.fillet) UI.fillet.addEventListener("change", applyFillet);
    if (UI.hubPillars) UI.hubPillars.addEventListener("change", refresh);
    if (UI.anonymize) UI.anonymize.addEventListener("change", applyAnonymizeToggle);
    if (UI.pierce) UI.pierce.addEventListener("change", () => { pierceEnabled = UI.pierce.checked; refresh(); });
    if (UI.zghost) UI.zghost.addEventListener("change", () => { zghostEnabled = UI.zghost.checked; refresh(); });
    UI.focusZoom.addEventListener("click", focusZoomSelection);
    UI.close.addEventListener("click", () => {
        views[1].revision++;
        views[1].loading = false;
        views[1].error = "";
        views[1].assignedMode = null;
        views[1].presetKey = null;
        views[1].setDataset(null, "", null, anonymizeLabels);
        if (activeCooptMode === "compare_ab") activeCooptMode = views[0].assignedMode;
        updateBounds(true);
        updateStatus();
    });
    UI.low.addEventListener("change", () => {
        UI.low.value = Math.min(Math.max(UI.low.valueAsNumber || 0, 0), UI.high.valueAsNumber || 0);
        refresh();
    });
    UI.high.addEventListener("change", () => {
        UI.high.value = Math.max(Math.min(UI.high.valueAsNumber || 0, bounds.height), UI.low.valueAsNumber || 0);
        refresh();
    });
    UI.all.addEventListener("click", () => { resetRange(); refresh(); });
    UI.spacing.addEventListener("input", () => {
        UI.spacingValue.value = UI.spacing.valueAsNumber.toFixed(1) + "×";
        fit();
        const center = currentMaxZ() / 2;
        syncing = true;
        for (const view of views) {
            view.camera.position.z += center - view.controls.target.z;
            view.controls.target.z = center;
            const distance = view.camera.position.distanceTo(view.controls.target);
            view.camera.far = distance * 8 + 2 * center;
            view.camera.updateProjectionMatrix();
            view.controls.update();
        }
        syncing = false;
        refresh();
    });
    if (UI.expand) {
        UI.expand.addEventListener("input", () => {
            if (UI.expandValue) UI.expandValue.value = UI.expand.valueAsNumber.toFixed(1) + "×";
            refresh();
            if (selected && views.some((v) => v.focusZoomed)) {
                focusZoomSelection();
            } else {
                fit();
            }
        });
    }
    UI.query.addEventListener("input", updateResults);
    UI.results.addEventListener("change", () => choose(UI.results.value));
    UI.clear.addEventListener("click", () => choose(null));
    UI.reset.addEventListener("click", resetView);

    const params = new URLSearchParams(window.location.search);
    if (params.get("lang") === "en") applyLanguage("en");
    else applyLanguage("ja");
    if (params.get("anonymize") === "1") {
        anonymizeLabels = true;
        if (UI.anonymize) UI.anonymize.checked = true;
    }
    if (params.get("chromeless") === "1") document.body.classList.add("chromeless");
    const azDeg = Number.parseFloat(params.get("az"));
    const elDeg = Number.parseFloat(params.get("el"));
    if (Number.isFinite(azDeg)) viewAngles.azimuth = azDeg * Math.PI / 180;
    if (Number.isFinite(elDeg)) viewAngles.elevation = Math.min(89.5, Math.max(-89.5, elDeg)) * Math.PI / 180;
    syncPresetButtons();
    const spacingParam = Number.parseFloat(params.get("spacing"));
    if (Number.isFinite(spacingParam) && spacingParam >= 0.4 && spacingParam <= 5) {
        UI.spacing.value = String(spacingParam);
        UI.spacingValue.value = spacingParam.toFixed(1) + "×";
    }
    const expandParam = Number.parseFloat(params.get("expand"));
    if (Number.isFinite(expandParam) && UI.expand) {
        const clamped = Math.min(2.5, Math.max(1.0, expandParam));
        UI.expand.value = String(clamped);
        if (UI.expandValue) UI.expandValue.value = clamped.toFixed(1) + "×";
    }
    if (params.get("theme") === "dark") UI.theme.value = "dark";
    document.documentElement.setAttribute("data-theme", state().theme);
    if (params.get("xray") === "1") UI.xray.checked = true;
    if (params.get("cues") === "0") UI.cues.checked = false;
    if (params.get("opaque") === "1" && UI.opaque) UI.opaque.checked = true;
    if (params.get("fillet") === "1" && UI.fillet) UI.fillet.checked = true;
    if (params.get("hubpillars") === "0" && UI.hubPillars) UI.hubPillars.checked = false;
    if (params.get("pierce") === "1") {
        pierceEnabled = true;
        if (UI.pierce) UI.pierce.checked = true;
    }
    if (params.get("zghost") === "1") {
        zghostEnabled = true;
        if (UI.zghost) UI.zghost.checked = true;
    }
    if (params.get("framing") === "core" && UI.framing) UI.framing.value = "core";
    const styleParam = params.get("style");
    if (["fill", "outline", "focus"].includes(styleParam)) {
        for (const view of views) view.styleSelect.value = styleParam;
    }
    const modeParam = normalizeCooptMode(params.get("mode"));
    const modeAParam = normalizeCooptMode(params.get("mode_a"));
    const modeBParam = normalizeCooptMode(params.get("mode_b"));
    const presetParam = params.get("preset");
    const hasPreset = Boolean(presetParam && MODE_AB_PRESETS[presetParam]);
    if (hasPreset && UI.abPresetSelect) UI.abPresetSelect.value = presetParam;
    if (params.get("mentalhints") === "0" && UI.mentalHints) UI.mentalHints.checked = false;
    if (modeParam) activeCooptMode = modeParam;

    let urlA = params.get("a");
    let urlB = params.get("b");
    if (!urlA && hasPreset) {
        urlA = MODE_AB_PRESETS[presetParam][modeParam === "mode_b" ? "mode_b" : "mode_a"];
    }
    if (!urlB && hasPreset && modeParam === "compare_ab") {
        urlB = MODE_AB_PRESETS[presetParam].mode_b;
    }
    const assignedA = (modeAParam === "mode_a" || modeAParam === "mode_b")
        ? modeAParam
        : (modeParam === "compare_ab" ? "mode_a" : (modeParam === "mode_a" || modeParam === "mode_b" ? modeParam : null));
    const assignedB = (modeBParam === "mode_a" || modeBParam === "mode_b")
        ? modeBParam
        : (modeParam === "compare_ab" ? "mode_b" : null);

    const loads = [loadURL(views[0], urlA || "layered_hypergraph.json", { assignedMode: assignedA, presetKey: hasPreset ? presetParam : null })];
    if (urlB) loads.push(loadURL(views[1], urlB, { assignedMode: assignedB, presetKey: hasPreset ? presetParam : null }));
    await Promise.all(loads);
    if (!activeCooptMode && views[0].data && views[1].data) {
        const mA = inferViewMode(views[0]);
        const mB = inferViewMode(views[1]);
        if (mA && mB && mA !== mB) activeCooptMode = "compare_ab";
    }
    syncCooptModeUI();

    const rawLow = params.get("low") ?? params.get("zlow");
    const rawHigh = params.get("high") ?? params.get("zhigh");
    const parsedLow = rawLow !== null ? Number.parseFloat(rawLow) : NaN;
    const parsedHigh = rawHigh !== null ? Number.parseFloat(rawHigh) : NaN;
    if (Number.isFinite(parsedLow) || Number.isFinite(parsedHigh)) {
        const clampedLow = Number.isFinite(parsedLow) ? Math.min(Math.max(parsedLow, 0), bounds.height) : 0;
        const clampedHigh = Number.isFinite(parsedHigh) ? Math.max(Math.min(parsedHigh, bounds.height), clampedLow) : bounds.height;
        UI.low.value = String(clampedLow);
        UI.high.value = String(clampedHigh);
        refresh();
    }

    const vertexParam = params.get("vertex");
    if (vertexParam !== null) {
        const match = Array.from(selectable.values()).find((node) => String(node.id) === vertexParam);
        if (match) {
            choose(match.key);
            if (params.get("focuszoom") === "1") focusZoomSelection();
        }
    }
}

launch().catch((error) => {
    notify(t().bootError(error.message), true);
});
