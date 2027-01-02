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
    exportPng: byId("export-png"),
    all: byId("all-layers"),
    lang: byId("lang-mode"),
    pierce: byId("pierce-toggle"),
    zghost: byId("zghost-toggle"),
    dispGhost: byId("dispghost-toggle"),
    fillet: byId("fillet-toggle"),
    pillars: byId("pillars-toggle"),
    hubPillars: byId("hubpillars-toggle"),
    cues: byId("cues-toggle"),
    colorMode: byId("color-mode"),
    globalStyle: byId("global-style"),
    elevationPresets: byId("elevation-presets"),
    azimuthPresets: byId("azimuth-presets"),
    zSpacingMode: byId("zspacing-mode"),
    compareZSpacing: byId("compare-zspacing"),
    zSpacingInfo: byId("zspacing-info"),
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
        exportPng: "PNG 保存",
        exportPngTitle: "現在の WebGL ビューを高解像度 PNG（最大 4096 px）で保存",
        exportPngDone: (names) => "PNG を保存しました: " + names.join(", "),
        exportPngError: (msg) => "PNG を保存できません: " + msg,
        lang: "言語",
        langAria: "表示言語",
        langJa: "日本語",
        langEn: "English",
        sidebarAria: "表示と選択",
        styleTitle: "表示モード",
        styleGroupAria: "表示モード",
        modeFill: "2.5D 全体",
        modeOutline: "輪郭強調",
        modeFocus: "1-hop Focus",
        pierce: "貫通リング",
        pierceTitle: "選択頂点の主柱が非所属ポリゴンを貫通する交点に警告リングを表示",
        zghost: "Z 帯ゴースト",
        zghostTitle: "Z スライス範囲外の層を極薄ゴーストで残し範囲内を強調",
        dispGhost: "XY 変位線",
        dispGhostTitle: "有界 XY 緩和による初期位置から緩和後位置への変位ベクトルを底面 z=0 に表示",
        dispGhostUnavailableTitle: "初期 XY 座標情報がないため無効",
        fillet: "角丸輪郭",
        filletTitle: "ポリゴン角を凸安全フィレット（最大 7%）で丸め、元頂点に円形マーカーを表示",
        pillars: "共有柱",
        pillarsTitle: "2 層以上に跨る共有頂点を陰影付き円柱 InstancedMesh（スレート #64748b）で接続表示",
        hubPillars: "上位ハブ柱",
        hubPillarsTitle: "全範囲表示で上位ハブ頂点 8 本の共有柱を強調表示（共有柱トグルから独立動作）",
        cues: "基準スラブ・枠",
        cuesTitle: "層平面スラブ・基準枠・Z 軸目盛り・床投影ガイドを表示",
        colorModeLabel: "ポリゴン色",
        colorModeGroupAria: "ポリゴン配色モード",
        colorMonoBlue: "単色ブルー",
        colorLayerMulti: "層別ソフト多色",
        colorCoolWcag: "クール WCAG",
        cameraTitle: "視点",
        elevationAria: "仰角プリセット",
        elOblique: "2.5D (35°)",
        elTop: "Top (2D)",
        azimuth: "4方位 (35° 視点)",
        azimuthAria: "方位プリセット",
        layersTitle: "レイヤー",
        low: "下限",
        high: "上限",
        allLayers: "全範囲",
        spacing: "層の間隔",
        expand: "Focus 帯 Z 展開",
        zSpacingLabel: "Z 間隔",
        zSpacingGroupAria: "Z 間隔モード",
        zSpacingUniform: "等間隔",
        zSpacingAdaptive: "適応間隔",
        compareZSpacing: "A:等間隔 / B:適応間隔",
        compareZSpacingTitle: "配置 A を等間隔・配置 B を適応間隔で 2 画面比較",
        zSpacingTagUniform: "等間隔 Z",
        zSpacingTagAdaptive: "適応 Z",
        zSpacingInfoFallback: "適応間隔データなし（等間隔表示）",
        zSpacingInfoUniformAvail: "等間隔表示（適応間隔データ利用可）",
        zSpacingInfoAdaptive: (minDh, maxDh) => "適応間隔 (Δh: " + minDh + "–" + maxDh + ")",
        zSpacingInfoCompare: (modeA, modeB, minDh, maxDh) =>
            "2 画面比較: A=" + modeA + " / B=" + modeB + " (Δh: " + minDh + "–" + maxDh + ")",
        vertexTitle: "頂点を追跡",
        clearNode: "解除",
        queryLabel: "名前・ID で検索",
        queryPlaceholder: "頂点名または ID…",
        resultsAria: "追跡する頂点",
        vertexHint: "3D ステージや XY マップからも選択できます。",
        layoutPrefix: "配置 ",
        stageAria: (slot) => "配置 " + slot + " の層配置図",
        xyMap: "XY マップ",
        xyMapAria: (slot) => "配置 " + slot + " の XY マップ",
        legendDegreeTitle: "ポリゴン面（統一青）",
        legendDegreeScale: "青色一色・濃青輪郭",
        legendLayerMultiTitle: "層別ソフト多色（下層 → 上層）",
        legendLayerMultiScale: "セージ → オリーブ → サンド → テラコッタ",
        legendCoolWcagTitle: "クール WCAG（物理高さ: 低 → 高）",
        legendCoolWcagScale: "濃紺 → 青 → セルリアン（WCAG >= 3:1）",
        legendFocus: "Focus 辺（統一青・濃青輪郭）",
        legendFocusLayerMulti: "Focus 辺（層別ソフト多色・濃色輪郭）",
        legendFocusCoolWcag: "Focus 辺（クール WCAG・物理高さ着色）",
        legendCtx: "Context 辺（淡スレート）",
        legendPillarVert: "垂直共有柱（スレート）",
        legendSocket: "接地ソケット",
        legendPierce: "貫通警告リング",
        legendDisp: "XY 変位線",
        tooltipVertex: (label, id, deg, layers) =>
            "頂点: " + label + " (ID " + id + ")\n"
            + "次数: " + deg + " · 所属層数: " + layers,
        tooltipEdge: (label, id, layer, card, preview) =>
            "辺: " + label + " (ID " + id + ")\n"
            + "層: L" + layer + " · 頂点数: " + card + "\n"
            + "構成頂点: " + preview,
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
        counts: (visL, totL, intL, visE, totE, outlines, focusMode, zSpacingTag = "") =>
            visL + " / " + totL + (intL ? " 層" : " 高さ位置") + " · "
            + visE + " 辺 / " + totE + " 辺"
            + (outlines ? " · 輪郭のみ " + outlines + " 面" : "")
            + (focusMode ? " · 1-hop 抽出" : "")
            + (zSpacingTag ? " · " + zSpacingTag : ""),
        detailHeading: (slot, count, span, rangeText, physSpan = "") =>
            "配置 " + slot + " · " + count + " 辺 · スパン " + span
            + (physSpan ? " (Z " + physSpan + ")" : "")
            + (rangeText ? " (" + rangeText + ")" : ""),
        detailEdgesToggle: (slot, count) => "配置 " + slot + " の所属辺 (" + count + ")",
        memberPosInt: (h) => h + " 層",
        memberPosFloat: (h) => "高さ " + h,
        spanLabel: (minL, maxL, span, expand, physSpan = "") =>
            (minL === maxL ? "L" + minL + " (幅 0)" : "L" + minL + "–L" + maxL + " (幅 " + span + (physSpan ? " · Z " + physSpan : "") + ")")
            + (expand > 1.001 ? " " + expand.toFixed(1) + "×" : ""),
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
        exportPng: "Save PNG",
        exportPngTitle: "Export the current WebGL view as a high-resolution PNG (up to 4096 px)",
        exportPngDone: (names) => "Saved PNG: " + names.join(", "),
        exportPngError: (msg) => "Failed to export PNG: " + msg,
        lang: "Lang",
        langAria: "Interface language",
        langJa: "Japanese",
        langEn: "English",
        sidebarAria: "Display and selection",
        styleTitle: "View Mode",
        styleGroupAria: "View mode",
        modeFill: "2.5D Overview",
        modeOutline: "Outline",
        modeFocus: "1-hop Focus",
        pierce: "Pierce Rings",
        pierceTitle: "Highlight intersections where the selected vertex pillar pierces non-member polygons",
        zghost: "Z-Slice Ghost",
        zghostTitle: "Keep layers outside the active Z slice as faint ghosts while emphasizing the slice band",
        dispGhost: "XY Displ.",
        dispGhostTitle: "Show bounded XY relaxation displacement vectors from initial to relaxed positions on z=0",
        dispGhostUnavailableTitle: "Disabled (no initial XY coordinates in JSON)",
        fillet: "Rounded",
        filletTitle: "Apply convex-safe rounded corner fillets (up to 7% inset) with circular markers on original vertices",
        pillars: "Shared Pillars",
        pillarsTitle: "Show depth-tested InstancedMesh cylinders connecting shared vertices across layers (slate #64748b)",
        hubPillars: "Top Hubs",
        hubPillarsTitle: "Highlight top 8 hub pillars in overview (independent of the Shared Pillars toggle)",
        cues: "Slabs & Guides",
        cuesTitle: "Show translucent layer slabs, reference frames, Z-axis ticks, and floor drop guides",
        colorModeLabel: "Polygon Color",
        colorModeGroupAria: "Polygon color mode",
        colorMonoBlue: "Mono Blue",
        colorLayerMulti: "Layer Multi",
        colorCoolWcag: "Cool WCAG",
        cameraTitle: "Viewpoint",
        elevationAria: "Elevation presets",
        elOblique: "2.5D (35°)",
        elTop: "Top (2D)",
        azimuth: "4-Azimuth (35° View)",
        azimuthAria: "Azimuth presets",
        layersTitle: "Layers",
        low: "Min",
        high: "Max",
        allLayers: "All",
        spacing: "Layer Spacing",
        expand: "Focus Z-Expand",
        zSpacingLabel: "Z-Spacing",
        zSpacingGroupAria: "Z-spacing mode",
        zSpacingUniform: "Uniform",
        zSpacingAdaptive: "Adaptive",
        compareZSpacing: "Compare A:Uniform / B:Adaptive",
        compareZSpacingTitle: "Side-by-side comparison: Layout A Uniform vs. Layout B Adaptive",
        zSpacingTagUniform: "Uniform Z",
        zSpacingTagAdaptive: "Adaptive Z",
        zSpacingInfoFallback: "No adaptive layer_heights (uniform fallback)",
        zSpacingInfoUniformAvail: "Uniform spacing (adaptive heights available)",
        zSpacingInfoAdaptive: (minDh, maxDh) => "Adaptive spacing (Δh: " + minDh + "–" + maxDh + ")",
        zSpacingInfoCompare: (modeA, modeB, minDh, maxDh) =>
            "Compare: A=" + modeA + " / B=" + modeB + " (Δh: " + minDh + "–" + maxDh + ")",
        vertexTitle: "Track Vertex",
        clearNode: "Clear",
        queryLabel: "Search by name or ID",
        queryPlaceholder: "Vertex name or ID...",
        resultsAria: "Vertex to track",
        vertexHint: "Click any vertex in the 3D stage or XY map to select.",
        layoutPrefix: "Layout ",
        stageAria: (slot) => "Layout " + slot + " layered 3D view",
        xyMap: "XY Map",
        xyMapAria: (slot) => "Layout " + slot + " XY map",
        legendDegreeTitle: "Polygon faces (uniform blue)",
        legendDegreeScale: "Single-hue blue · dark blue outline",
        legendLayerMultiTitle: "Layer soft multi (low → high)",
        legendLayerMultiScale: "Sage → Olive → Sand → Terracotta",
        legendCoolWcagTitle: "Cool WCAG (physical height: low → high)",
        legendCoolWcagScale: "Deep Navy → Blue → Cerulean (WCAG >= 3:1)",
        legendFocus: "Focus edges (uniform blue)",
        legendFocusLayerMulti: "Focus edges (layer soft multi)",
        legendFocusCoolWcag: "Focus edges (cool WCAG physical height)",
        legendCtx: "Context edges (pale slate)",
        legendPillarVert: "Vertical pillar (slate)",
        legendSocket: "Contact socket",
        legendPierce: "Pierce warning ring",
        legendDisp: "XY displacement",
        tooltipVertex: (label, id, deg, layers) =>
            "Vertex: " + label + " (ID " + id + ")\n"
            + "Degree: " + deg + " · Layers: " + layers,
        tooltipEdge: (label, id, layer, card, preview) =>
            "Edge: " + label + " (ID " + id + ")\n"
            + "Layer: L" + layer + " · Size: " + card + "\n"
            + "Members: " + preview,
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
        counts: (visL, totL, intL, visE, totE, outlines, focusMode, zSpacingTag = "") =>
            visL + " / " + totL + (intL ? " layers" : " heights") + " · "
            + visE + " / " + totE + " edges"
            + (outlines ? " · " + outlines + " outline-only" : "")
            + (focusMode ? " · 1-hop" : "")
            + (zSpacingTag ? " · " + zSpacingTag : ""),
        detailHeading: (slot, count, span, rangeText, physSpan = "") =>
            "Layout " + slot + " · " + count + " edges · Span " + span
            + (physSpan ? " (Z " + physSpan + ")" : "")
            + (rangeText ? " (" + rangeText + ")" : ""),
        detailEdgesToggle: (slot, count) => "Layout " + slot + " edges (" + count + ")",
        memberPosInt: (h) => "Layer " + h,
        memberPosFloat: (h) => "Height " + h,
        spanLabel: (minL, maxL, span, expand, physSpan = "") =>
            (minL === maxL ? "L" + minL + " (span 0)" : "L" + minL + "–L" + maxL + " (span " + span + (physSpan ? " · Z " + physSpan : "") + ")")
            + (expand > 1.001 ? " · " + expand.toFixed(1) + "×" : ""),
    },
};

let currentLang = "en";
const FORMATTERS = {
    ja: new Intl.NumberFormat("ja-JP", { maximumFractionDigits: 3 }),
    en: new Intl.NumberFormat("en-US", { maximumFractionDigits: 3 }),
};
function t() { return I18N[currentLang] ?? I18N.en; }
function fmt(n) { return (FORMATTERS[currentLang] ?? FORMATTERS.en).format(n); }

const THEMES = {
    light: {
        clear: "#ffffff",
        polygonFill: "#3b82f6",
        polygonOutline: "#1d4ed8",
        focusFill: "#2563eb",
        focusOutline: "#1e3a8a",
        context: "#94a3b8",
        contextFill: "#e2e8f0",
        pillar: "#1d4ed8",
        pillarMainVert: "#334155",
        pillarSub: "#475569",
        hubPillar: "#64748b",
        obliquePillar: "#1d4ed8",
        obliquePillarSoft: "#7896c8",
        obliquePillarAccent: "#0284c7",
        haloWhite: "#ffffff",
        socketOuter: "#ffffff",
        socketCore: "#ffffff",
        nodeFocus: "#334155",
        nodeShared: "#0f766e",
        pointIdle: "#475569",
        pointDim: "#94a3b8",
        plinthFill: "#f8fafc",
        plinthBorder: "#cbd5e1",
        layerSlabFill: "#f1f5f9",
        layerSlabBorder: "#94a3b8",
        layerSlabFocusBorder: "#475569",
        cueFrame: "#94a3b8",
        cueFrameFocus: "#475569",
        cueAxis: "#64748b",
        cueText: "#334155",
        cueFootprint: "#0284c7",
        cueDrop: "#1d4ed8",
        overviewFocus: "#1d4ed8",
        overviewContext: "#cbd5e1",
        overviewIdle: "#64748b",
        overviewPoint: "#475569",
        overviewRay: "#0284c7",
        mentalHint: "#0284c7",
        dispGhostLine: "#0284c7",
        dispGhostOrigin: "#64748b",
        pierceCore: "#ffffff",
        pierceInner: "#f59e0b",
        pierceOuter: "#dc2626",
        pierceEdge: "#1e40af",
        hemiSky: 0xffffff,
        hemiGround: 0xe2e8f0,
        hemiIntensity: 1.05,
        keyColor: 0xffffff,
        keyIntensity: 0.78,
        fillColor: 0xf1f5f9,
        fillIntensity: 0.36,
    },
    dark: {
        clear: "#0b1120",
        polygonFill: "#3b82f6",
        polygonOutline: "#93c5fd",
        focusFill: "#3b82f6",
        focusOutline: "#dbeafe",
        context: "#64748b",
        contextFill: "#1e293b",
        pillar: "#38bdf8",
        pillarMainVert: "#cbd5e1",
        pillarSub: "#94a3b8",
        hubPillar: "#94a3b8",
        obliquePillar: "#38bdf8",
        obliquePillarSoft: "#5b7fb5",
        obliquePillarAccent: "#60a5fa",
        haloWhite: "#0b1120",
        socketOuter: "#0b1120",
        socketCore: "#0b1120",
        nodeFocus: "#f1f5f9",
        nodeShared: "#2dd4bf",
        pointIdle: "#cbd5e1",
        pointDim: "#64748b",
        plinthFill: "#131c31",
        plinthBorder: "#334155",
        layerSlabFill: "#1e293b",
        layerSlabBorder: "#475569",
        layerSlabFocusBorder: "#94a3b8",
        cueFrame: "#475569",
        cueFrameFocus: "#94a3b8",
        cueAxis: "#64748b",
        cueText: "#cbd5e1",
        cueFootprint: "#38bdf8",
        cueDrop: "#38bdf8",
        overviewFocus: "#38bdf8",
        overviewContext: "#334155",
        overviewIdle: "#94a3b8",
        overviewPoint: "#94a3b8",
        overviewRay: "#38bdf8",
        mentalHint: "#38bdf8",
        dispGhostLine: "#38bdf8",
        dispGhostOrigin: "#94a3b8",
        pierceCore: "#0b1120",
        pierceInner: "#fbbf24",
        pierceOuter: "#f87171",
        pierceEdge: "#93c5fd",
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
const FILLET_RATIO = 0.07;
const OBLIQUE_TILT_THRESHOLD_DEG = 0.5;
const FOCUS_SLAB_DEPTH = 0.0024;
const ONE_HOP_PAD = 0.02;

function adaptiveLayerStep(maxHeight) {
    if (!Number.isFinite(maxHeight) || maxHeight <= 0) return 0.03;
    if (maxHeight <= 15) return Math.min(0.055, Math.max(0.024, 0.48 / maxHeight));
    return Math.min(0.032, Math.max(0.016, 0.75 / maxHeight));
}

function computeSharedPillarOpacity(sharedCount, isSelectedContext = false, isGhost = false, isFocusOnly = false) {
    if (isGhost) return isSelectedContext ? 0.04 : 0.07;
    const n = Math.max(1, Number.isFinite(sharedCount) ? sharedCount : 1);
    const logLo = Math.log(25);
    const logHi = Math.log(600);
    const tNorm = Math.min(1, Math.max(0, (Math.log(n) - logLo) / (logHi - logLo)));
    // Vertical shared pillars stay calm in neutral slate [0.22, 0.38].
    const base = 0.38 - (0.38 - 0.22) * tNorm;
    if (!isSelectedContext) return base;
    if (isFocusOnly) return Math.max(0.07, base * 0.28);
    return Math.max(0.10, base * 0.40);
}

// Blue-free CVD-safe fixed polygon palette (Soft Sage -> Olive Sand -> Warm Sand -> Terracotta).
const LAYER_MULTI_STOPS = [
    "#4f8f7d",
    "#a3a86b",
    "#d4a25e",
    "#c97b5d",
];

function parseHexRgb(hex) {
    const clean = typeof hex === "string" && hex.startsWith("#") ? hex.slice(1) : "4f8f7d";
    const num = Number.parseInt(clean, 16);
    if (!Number.isFinite(num)) return { r: 0.31, g: 0.56, b: 0.49 };
    return {
        r: ((num >> 16) & 255) / 255,
        g: ((num >> 8) & 255) / 255,
        b: (num & 255) / 255,
    };
}

function rgbToHex(r, g, b) {
    const toByte = (x) => Math.round(Math.min(1, Math.max(0, x)) * 255).toString(16).padStart(2, "0");
    return "#" + toByte(r) + toByte(g) + toByte(b);
}

const LAYER_MULTI_RGB = LAYER_MULTI_STOPS.map(parseHexRgb);

// Monotonic-luminance, colorblind-safe cool palette synchronized with Track C's
// scripts/joint_layout_plot_style.py (all solid stops WCAG >= 3.0:1 on white).
const COOL_WCAG_STOPS = [
    "#0e2a5c",
    "#1e5aa8",
    "#3385c6",
];
const COOL_WCAG_RGB = COOL_WCAG_STOPS.map(parseHexRgb);
const COOL_WCAG_MIN_EDGE_ALPHA = 0.72;

// Always map against the dataset-wide absolute layer range [0, maxHeight] (never slice-renormalized).
function layerColorNormalizedT(height, maxHeight, _sliceBounds = null) {
    const h = Number.isFinite(height) ? height : 0;
    if (!Number.isFinite(maxHeight) || maxHeight <= EPSILON) return 0.5;
    return Math.min(1, Math.max(0, h / maxHeight));
}

function sampleCoolWcagColor(tNorm, themeKey = "light") {
    const u = Math.min(1, Math.max(0, Number.isFinite(tNorm) ? tNorm : 0.5));
    const n = COOL_WCAG_RGB.length;
    const pos = u * (n - 1);
    const lo = Math.floor(pos);
    const hi = Math.min(n - 1, Math.ceil(pos));
    const frac = pos - lo;
    const a = COOL_WCAG_RGB[lo];
    const b = COOL_WCAG_RGB[hi];
    const r = a.r + (b.r - a.r) * frac;
    const g = a.g + (b.g - a.g) * frac;
    const bl = a.b + (b.b - a.b) * frac;
    const fill = rgbToHex(r, g, bl);
    let outline;
    if (themeKey === "dark") {
        const lift = 0.45 + 0.15 * u;
        outline = rgbToHex(r + (1 - r) * lift, g + (1 - g) * lift, bl + (1 - bl) * lift);
    } else {
        // Match Track C joint_layout_plot_style.py rim_scale so alpha=0.72 stays WCAG >= 3.48:1 on #ffffff.
        const dark = 0.62 + 0.10 * u;
        outline = rgbToHex(r * dark, g * dark, bl * dark);
    }
    return { fill, outline, fillScale: 1.0, edgeScale: 1.0 };
}

// Restrained publication-grade categorical palette for 1-hop Focus ribbon/cluster separation.
const FOCUS_CATEGORY_PALETTE = [
    "#3f5e96", // deep indigo
    "#1f8a7d", // teal
    "#7d4e91", // plum
    "#c98829", // ochre
    "#b04444", // brick crimson
    "#608439", // muted olive
    "#4d7ea8", // steel blue
    "#b3623d", // terracotta
];

function adjustFocusFillHex(hex, satScale = 1.0) {
    if (!Number.isFinite(satScale) || satScale >= 0.999) return hex;
    const s = Math.max(0, Math.min(1.5, satScale));
    const { r, g, b } = parseHexRgb(hex);
    const lum = 0.2126 * r + 0.7152 * g + 0.0722 * b;
    const lift = s < 1 ? (1 - s) * 0.52 : 0;
    const mix = (c) => {
        const desat = Math.min(1, Math.max(0, lum + (c - lum) * s));
        return desat * (1 - lift) + lift;
    };
    return rgbToHex(mix(r), mix(g), mix(b));
}

function sampleFocusCategoryColor(edge, colorMap, themeKey = "light", satScale = 1.0) {
    let rawHex = colorMap?.get(String(edge?.id));
    if (!rawHex) {
        if (colorMap && colorMap.size > 0) {
            rawHex = themeKey === "dark" ? "#5f7596" : "#6e85a8";
        } else {
            const raw = String(edge?.id ?? "0");
            let hash = 0;
            for (let i = 0; i < raw.length; i++) hash = (hash * 31 + raw.charCodeAt(i)) >>> 0;
            rawHex = FOCUS_CATEGORY_PALETTE[hash % FOCUS_CATEGORY_PALETTE.length];
        }
    }
    const fillHex = adjustFocusFillHex(rawHex, satScale);
    const outSrc = satScale < 1 ? adjustFocusFillHex(rawHex, 1 - (1 - Math.max(0, satScale)) * 0.25) : rawHex;
    const { r, g, b } = parseHexRgb(outSrc);
    const outline = themeKey === "dark"
        ? rgbToHex(r + (1 - r) * 0.42, g + (1 - g) * 0.42, b + (1 - b) * 0.42)
        : rgbToHex(r * 0.60, g * 0.60, b * 0.60);
    return { fill: fillHex, outline, fillScale: 1.0, edgeScale: 1.0 };
}

function sampleLayerMultiColor(tNorm, themeKey = "light") {
    const u = Math.min(1, Math.max(0, Number.isFinite(tNorm) ? tNorm : 0.5));
    const n = LAYER_MULTI_RGB.length;
    const pos = u * (n - 1);
    const lo = Math.floor(pos);
    const hi = Math.min(n - 1, Math.ceil(pos));
    const frac = pos - lo;
    const a = LAYER_MULTI_RGB[lo];
    const b = LAYER_MULTI_RGB[hi];
    const r = a.r + (b.r - a.r) * frac;
    const g = a.g + (b.g - a.g) * frac;
    const bl = a.b + (b.b - a.b) * frac;
    const fill = rgbToHex(r, g, bl);
    let outline;
    if (themeKey === "dark") {
        const lift = 0.42 + 0.16 * u;
        outline = rgbToHex(
            r + (1 - r) * lift,
            g + (1 - g) * lift,
            bl + (1 - bl) * lift,
        );
    } else {
        // Airy mid-tone crisp outlines (dark = 0.58-0.70) matching static Rev. 6 figures.
        const dark = 0.58 + 0.12 * (1 - u);
        outline = rgbToHex(r * dark, g * dark, bl * dark);
    }
    const fillScale = 0.85 + 0.25 * u;
    const edgeScale = 0.65 + 0.35 * u;
    return { fill, outline, fillScale, edgeScale };
}

function parseInitialXY(payload, nodesMap, nodeOrder) {
    const origById = new Map();
    const isNum = (v) => typeof v === "number" && Number.isFinite(v);
    const record = (node, ox, oy) => {
        if (!node || !isNum(ox) || !isNum(oy)) return;
        if (!origById.has(node.id)) origById.set(node.id, { origX: ox, origY: oy });
    };
    const lookupNodeByKey = (rawKey) => {
        if (nodesMap.has(rawKey)) return nodesMap.get(rawKey);
        const asNum = Number(rawKey);
        if (Number.isSafeInteger(asNum) && nodesMap.has(asNum)) return nodesMap.get(asNum);
        const asStr = String(rawKey);
        return nodesMap.has(asStr) ? nodesMap.get(asStr) : null;
    };

    // 1. Per-node orig_x/orig_y (or initial_x/initial_y).
    if (Array.isArray(payload?.nodes)) {
        for (let i = 0; i < payload.nodes.length; i++) {
            const raw = payload.nodes[i];
            const entry = nodeOrder[i];
            if (!raw || !entry) continue;
            if (isNum(raw.orig_x) && isNum(raw.orig_y)) {
                record(entry, raw.orig_x, raw.orig_y);
            } else if (isNum(raw.initial_x) && isNum(raw.initial_y)) {
                record(entry, raw.initial_x, raw.initial_y);
            }
        }
    }

    // 2. Top-level initial_nodes (index-aligned [[x0, y0], ...], [{id, x, y}, ...], or map).
    const rawInit = payload?.initial_nodes;
    if (Array.isArray(rawInit)) {
        const indexAligned = rawInit.length === nodeOrder.length
            && rawInit.every((item) => Array.isArray(item) && item.length >= 2 && isNum(item[0]) && isNum(item[1]));
        if (indexAligned) {
            for (let i = 0; i < nodeOrder.length; i++) {
                record(nodeOrder[i], rawInit[i][0], rawInit[i][1]);
            }
        } else {
            for (const item of rawInit) {
                if (!item || typeof item !== "object" || Array.isArray(item)) continue;
                const entry = lookupNodeByKey(item.id);
                if (!entry) continue;
                if (isNum(item.orig_x) && isNum(item.orig_y)) record(entry, item.orig_x, item.orig_y);
                else if (isNum(item.x) && isNum(item.y)) record(entry, item.x, item.y);
            }
        }
    } else if (rawInit && typeof rawInit === "object") {
        for (const [k, val] of Object.entries(rawInit)) {
            const entry = lookupNodeByKey(k);
            if (!entry || !val) continue;
            if (Array.isArray(val) && val.length >= 2 && isNum(val[0]) && isNum(val[1])) {
                record(entry, val[0], val[1]);
            } else if (typeof val === "object") {
                if (isNum(val.orig_x) && isNum(val.orig_y)) record(entry, val.orig_x, val.orig_y);
                else if (isNum(val.x) && isNum(val.y)) record(entry, val.x, val.y);
            }
        }
    }

    // 3. Top-level xy_displacement (index-aligned [[dx, dy], ...], [{id, dx, dy}, ...], or map).
    const rawDisp = payload?.xy_displacement;
    const recordDisp = (entry, val) => {
        if (!entry || !val) return;
        if (Array.isArray(val) && val.length >= 2 && isNum(val[0]) && isNum(val[1])) {
            record(entry, entry.x - val[0], entry.y - val[1]);
        } else if (typeof val === "object") {
            if (isNum(val.orig_x) && isNum(val.orig_y)) record(entry, val.orig_x, val.orig_y);
            else if (isNum(val.x0) && isNum(val.y0)) record(entry, val.x0, val.y0);
            else if (isNum(val.dx) && isNum(val.dy)) record(entry, entry.x - val.dx, entry.y - val.dy);
        }
    };
    if (Array.isArray(rawDisp)) {
        const indexAligned = rawDisp.length === nodeOrder.length
            && rawDisp.every((item) => Array.isArray(item) && item.length >= 2 && isNum(item[0]) && isNum(item[1]));
        if (indexAligned) {
            for (let i = 0; i < nodeOrder.length; i++) recordDisp(nodeOrder[i], rawDisp[i]);
        } else {
            for (const item of rawDisp) {
                if (!item || typeof item !== "object" || Array.isArray(item)) continue;
                recordDisp(lookupNodeByKey(item.id), item);
            }
        }
    } else if (rawDisp && typeof rawDisp === "object") {
        for (const [k, val] of Object.entries(rawDisp)) {
            recordDisp(lookupNodeByKey(k), val);
        }
    }

    const displacements = [];
    for (const node of nodeOrder) {
        const orig = origById.get(node.id);
        if (!orig) continue;
        const dist = Math.hypot(node.x - orig.origX, node.y - orig.origY);
        if (dist > 1e-7) {
            displacements.push({ node, origX: orig.origX, origY: orig.origY, dist });
        }
    }
    return {
        hasInitialCoords: origById.size > 0,
        displacements,
        hasDisplacements: displacements.length > 0,
    };
}

function layerCoordKey(layer) {
    if (typeof layer === "number" && Number.isFinite(layer)) {
        const rounded = Math.round(layer);
        return Math.abs(layer - rounded) <= EPSILON ? String(rounded) : String(layer);
    }
    if (typeof layer === "string") {
        const trimmed = layer.trim();
        if (!trimmed) return "";
        const num = Number(trimmed);
        if (Number.isFinite(num)) {
            const rounded = Math.round(num);
            return Math.abs(num - rounded) <= EPSILON ? String(rounded) : String(num);
        }
        return trimmed;
    }
    return "";
}

function parseLayerNodeCoords(rawCoords, nodesMap) {
    const byLayer = new Map();
    let hasObliqueCoords = false;
    if (!rawCoords || typeof rawCoords !== "object" || Array.isArray(rawCoords)) {
        return { layerNodeCoords: byLayer, hasObliqueCoords };
    }
    const isNum = (v) => typeof v === "number" && Number.isFinite(v);
    const lookupNode = (rawId) => {
        if (nodesMap.has(rawId)) return nodesMap.get(rawId);
        const asNum = Number(rawId);
        if (Number.isSafeInteger(asNum) && nodesMap.has(asNum)) return nodesMap.get(asNum);
        const asStr = String(rawId);
        return nodesMap.has(asStr) ? nodesMap.get(asStr) : null;
    };
    for (const [rawLayerKey, layerEntry] of Object.entries(rawCoords)) {
        if (!layerEntry || typeof layerEntry !== "object" || Array.isArray(layerEntry)) continue;
        const lKey = layerCoordKey(rawLayerKey);
        if (!lKey) continue;
        let nodeCoords = byLayer.get(lKey);
        for (const [rawNodeId, rawPos] of Object.entries(layerEntry)) {
            const node = lookupNode(rawNodeId);
            if (!node) continue;
            let px = NaN;
            let py = NaN;
            if (Array.isArray(rawPos) && rawPos.length >= 2 && isNum(rawPos[0]) && isNum(rawPos[1])) {
                px = rawPos[0];
                py = rawPos[1];
            } else if (rawPos && typeof rawPos === "object" && isNum(rawPos.x) && isNum(rawPos.y)) {
                px = rawPos.x;
                py = rawPos.y;
            } else {
                continue;
            }
            if (!nodeCoords) {
                nodeCoords = new Map();
                byLayer.set(lKey, nodeCoords);
            }
            const idKey = String(node.id);
            nodeCoords.set(idKey, { x: px, y: py });
            if (Math.hypot(px - node.x, py - node.y) > 1e-9) {
                hasObliqueCoords = true;
            }
        }
    }
    return { layerNodeCoords: byLayer, hasObliqueCoords };
}

function parseObliqueMeta(rawMeta) {
    if (!rawMeta || typeof rawMeta !== "object" || Array.isArray(rawMeta)) return null;
    const isNum = (v) => typeof v === "number" && Number.isFinite(v);
    return {
        alpha_cap_deg: isNum(rawMeta.alpha_cap_deg) ? rawMeta.alpha_cap_deg : null,
        vpr_segments: isNum(rawMeta.vpr_segments) ? rawMeta.vpr_segments : null,
        cluster_count: Number.isInteger(rawMeta.cluster_count) ? rawMeta.cluster_count : null,
    };
}

function nodeXYAtLayer(data, node, layer) {
    if (!node) return { x: 0, y: 0 };
    if (node.id !== undefined && node.id !== null
        && data?.layerNodeCoords && data.layerNodeCoords.size > 0 && layer !== null && layer !== undefined) {
        const lKey = layerCoordKey(layer);
        const layerMap = lKey ? data.layerNodeCoords.get(lKey) : null;
        if (layerMap) {
            const pt = layerMap.get(String(node.id));
            if (pt) return pt;
        }
    }
    return { x: node.x, y: node.y };
}

function computeUnitZQuaternion(ux, uy, uz) {
    const len = Math.hypot(ux, uy, uz);
    let dx = 0;
    let dy = 0;
    let dz = 1;
    if (Number.isFinite(len) && len > EPSILON) {
        dx = ux / len;
        dy = uy / len;
        dz = uz / len;
    }
    if (dz < -0.999999) return { x: 1, y: 0, z: 0, w: 0 };
    if (Math.hypot(dx, dy) > 1e-12) {
        const halfW = 1 + dz;
        const norm = Math.hypot(-dy, dx, 0, halfW) || 1;
        return { x: -dy / norm, y: dx / norm, z: 0, w: halfW / norm };
    }
    return { x: 0, y: 0, z: 0, w: 1 };
}

function applyUnitZQuaternion(THREE, obj, ux, uy, uz) {
    const { x: qx, y: qy, z: qz, w: qw } = computeUnitZQuaternion(ux, uy, uz);
    const len = Math.hypot(ux, uy, uz);
    const dx = Number.isFinite(len) && len > EPSILON ? ux / len : 0;
    const dy = Number.isFinite(len) && len > EPSILON ? uy / len : 0;
    const dz = Number.isFinite(len) && len > EPSILON ? uz / len : 1;
    if (obj.quaternion && typeof obj.quaternion.setFromUnitVectors === "function" && typeof THREE?.Vector3 === "function") {
        obj.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), new THREE.Vector3(dx, dy, dz));
        if (!Number.isFinite(obj.quaternion.x) || !Number.isFinite(obj.quaternion.y)
            || !Number.isFinite(obj.quaternion.z) || !Number.isFinite(obj.quaternion.w)) {
            if (typeof obj.quaternion.set === "function") obj.quaternion.set(qx, qy, qz, qw);
            else Object.assign(obj.quaternion, { x: qx, y: qy, z: qz, w: qw });
        }
        return;
    }
    if (obj.quaternion && typeof obj.quaternion.set === "function") {
        obj.quaternion.set(qx, qy, qz, qw);
    } else if (typeof THREE?.Quaternion === "function") {
        const q = new THREE.Quaternion(qx, qy, qz, qw);
        if (typeof q.set === "function") q.set(qx, qy, qz, qw);
        else Object.assign(q, { x: qx, y: qy, z: qz, w: qw });
        obj.quaternion = q;
    } else {
        obj.quaternion = { x: qx, y: qy, z: qz, w: qw };
    }
}

function subtractIntervals(lo, hi, excludes) {
    if (hi - lo <= EPSILON) return [];
    if (!Array.isArray(excludes) || !excludes.length) return [{ lo, hi }];
    const clipped = [];
    for (const [exLo, exHi] of excludes) {
        const a = Math.max(lo, exLo);
        const b = Math.min(hi, exHi);
        if (b - a > EPSILON) clipped.push([a, b]);
    }
    if (!clipped.length) return [{ lo, hi }];
    clipped.sort((a, b) => a[0] - b[0]);
    const out = [];
    let cursor = lo;
    for (const [a, b] of clipped) {
        if (a - cursor > EPSILON) out.push({ lo: cursor, hi: a });
        if (b > cursor) cursor = b;
    }
    if (hi - cursor > EPSILON) out.push({ lo: cursor, hi });
    return out;
}

function subdivideDashedSegments(p0, p1, dashLen = 0.011, gapLen = 0.007) {
    const dx = p1.x - p0.x;
    const dy = p1.y - p0.y;
    const dz = p1.z - p0.z;
    const total = Math.hypot(dx, dy, dz);
    if (total <= EPSILON) return [];
    const stride = dashLen + gapLen;
    if (total <= dashLen * 1.1) return [{ p0, p1 }];
    const segs = [];
    for (let s = 0; s < total - EPSILON; s += stride) {
        const e = Math.min(total, s + dashLen);
        if (e - s <= EPSILON) continue;
        const t0 = s / total;
        const t1 = e / total;
        segs.push({
            p0: { x: p0.x + dx * t0, y: p0.y + dy * t0, z: p0.z + dz * t0 },
            p1: { x: p0.x + dx * t1, y: p0.y + dy * t1, z: p0.z + dz * t1 },
        });
    }
    return segs;
}

function compareIncidentEdges(a, b) {
    if (b.members.length !== a.members.length) return b.members.length - a.members.length;
    return String(a.id).localeCompare(String(b.id), undefined, { numeric: true });
}

function parseLayerHeights(rawHeights, minLevel, maxHeight) {
    if (!Array.isArray(rawHeights) || rawHeights.length < 2 || !Number.isFinite(maxHeight) || maxHeight <= 0) {
        return null;
    }
    for (let i = 0; i < rawHeights.length; i++) {
        const val = rawHeights[i];
        if (typeof val !== "number" || !Number.isFinite(val)) return null;
        if (i > 0 && !(val > rawHeights[i - 1] + EPSILON)) return null;
    }
    if (Math.abs(rawHeights[0]) > 1e-6) return null;
    const requiredLen = Math.ceil(maxHeight) + 1;
    let normalized = null;
    if (Number.isInteger(minLevel) && minLevel > 0 && rawHeights.length >= minLevel + requiredLen) {
        const offset = rawHeights[minLevel];
        normalized = rawHeights.slice(minLevel).map((v) => v - offset);
    } else if (rawHeights.length >= requiredLen) {
        normalized = rawHeights.slice();
    } else {
        return null;
    }
    if (!normalized || normalized.length < requiredLen) return null;
    normalized[0] = 0;
    for (let i = 1; i < normalized.length; i++) {
        if (!Number.isFinite(normalized[i]) || !(normalized[i] > normalized[i - 1] + EPSILON)) return null;
    }
    return normalized;
}

function parseZSpacing(rawZSpacing, layerHeights) {
    if (!rawZSpacing || typeof rawZSpacing !== "object" || Array.isArray(rawZSpacing)) return null;
    const finiteArray = (arr) => (
        Array.isArray(arr) && arr.length > 0 && arr.every((v) => typeof v === "number" && Number.isFinite(v))
            ? arr.slice()
            : null
    );
    const zStepRatio = (typeof rawZSpacing.z_step_ratio === "number" && Number.isFinite(rawZSpacing.z_step_ratio) && rawZSpacing.z_step_ratio > 0)
        ? rawZSpacing.z_step_ratio
        : null;
    const kRef = (Number.isInteger(rawZSpacing.k_ref) && rawZSpacing.k_ref >= 1)
        ? rawZSpacing.k_ref
        : null;
    return {
        mode: typeof rawZSpacing.mode === "string" ? rawZSpacing.mode : (layerHeights ? "adaptive" : "uniform"),
        delta_h: finiteArray(rawZSpacing.delta_h),
        congestion: finiteArray(rawZSpacing.congestion),
        pillars: finiteArray(rawZSpacing.pillars),
        z_step_ratio: zStepRatio,
        k_ref: kRef,
    };
}

function interpolateLayerHeight(h, layerHeights) {
    if (!Number.isFinite(h)) return 0;
    if (!Array.isArray(layerHeights) || layerHeights.length === 0) return h;
    const lastIdx = layerHeights.length - 1;
    if (h <= 0) return layerHeights[0];
    if (h >= lastIdx) return layerHeights[lastIdx];
    const lo = Math.floor(h);
    const hi = Math.ceil(h);
    if (lo === hi) return layerHeights[lo];
    const frac = h - lo;
    return layerHeights[lo] + (layerHeights[hi] - layerHeights[lo]) * frac;
}

function computeDeltaHRange(data) {
    if (!data?.layerHeights || data.layerHeights.length < 2) return null;
    const expectedGaps = data.layerHeights.length - 1;
    let deltas = data.zSpacing?.delta_h;
    if (!deltas || deltas.length !== expectedGaps) {
        deltas = [];
        for (let i = 0; i < expectedGaps; i++) {
            deltas.push(data.layerHeights[i + 1] - data.layerHeights[i]);
        }
    }
    let minDh = Infinity;
    let maxDh = -Infinity;
    for (const d of deltas) {
        if (d < minDh) minDh = d;
        if (d > maxDh) maxDh = d;
    }
    if (!Number.isFinite(minDh) || !Number.isFinite(maxDh)) return null;
    return { minDh, maxDh };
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
    const nodeOrder = [];
    const selectable = new Map();
    for (const node of payload.nodes) {
        if (!validId(node?.id) || !Number.isFinite(node.x) || !Number.isFinite(node.y) || nodes.has(node.id)) {
            throw new Error(t().errInvalidNode);
        }
        const label = labelOf(node, "V");
        const key = JSON.stringify([node.id, label]);
        const entry = { id: node.id, label, key, x: node.x, y: node.y, edges: [] };
        nodes.set(node.id, entry);
        nodeOrder.push(entry);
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
    const maxHeight = max - min;
    const layerHeights = parseLayerHeights(payload.layer_heights, min, maxHeight);
    const zSpacing = parseZSpacing(payload.z_spacing, layerHeights);
    const isNonUniformHeights = Boolean(
        layerHeights && layerHeights.length >= 3 && (() => {
            const d0 = layerHeights[1] - layerHeights[0];
            for (let i = 2; i < layerHeights.length; i++) {
                if (Math.abs((layerHeights[i] - layerHeights[i - 1]) - d0) > 1e-4) return true;
            }
            return false;
        })(),
    );
    const { hasInitialCoords, displacements, hasDisplacements } = parseInitialXY(payload, nodes, nodeOrder);
    const { layerNodeCoords, hasObliqueCoords } = parseLayerNodeCoords(payload.layer_node_coords, nodes);
    const obliqueMeta = parseObliqueMeta(payload.oblique_meta);
    return {
        nodes,
        selectable,
        edges,
        minLevel: min,
        maxHeight,
        maxDegree,
        levels: new Set(edges.map((edge) => edge.height)),
        integerLevels: edges.every((edge) => Number.isInteger(edge.level)),
        layerHeights,
        hasAdaptiveHeights: Boolean(layerHeights),
        isNonUniformHeights,
        zSpacing,
        hasInitialCoords,
        displacements,
        hasDisplacements,
        layerNodeCoords,
        hasObliqueCoords,
        obliqueMeta,
    };
}

function notify(message, isError = false) {
    UI.status.textContent = message;
    UI.status.hidden = !message;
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
        for (const disp of item.displacements ?? []) {
            bounds.left = Math.min(bounds.left, disp.origX);
            bounds.right = Math.max(bounds.right, disp.origX);
            bounds.bottom = Math.min(bounds.bottom, disp.origY);
            bounds.top = Math.max(bounds.top, disp.origY);
        }
        if (item.layerNodeCoords && item.layerNodeCoords.size > 0) {
            for (const layerMap of item.layerNodeCoords.values()) {
                for (const pt of layerMap.values()) {
                    bounds.left = Math.min(bounds.left, pt.x);
                    bounds.right = Math.max(bounds.right, pt.x);
                    bounds.bottom = Math.min(bounds.bottom, pt.y);
                    bounds.top = Math.max(bounds.top, pt.y);
                }
            }
        }
        const coreNodes = largestComponentNodes(item);
        const coreIdSet = new Set(coreNodes.map((p) => String(p.id)));
        for (const point of coreNodes) {
            coreXs.push(point.x);
            coreYs.push(point.y);
        }
        if (item.layerNodeCoords && item.layerNodeCoords.size > 0) {
            for (const layerMap of item.layerNodeCoords.values()) {
                for (const [idKey, pt] of layerMap.entries()) {
                    if (coreIdSet.has(idKey)) {
                        coreXs.push(pt.x);
                        coreYs.push(pt.y);
                    }
                }
            }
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

function polygonSignedArea2D(points) {
    if (!Array.isArray(points) || points.length < 3) return 0;
    let sum = 0;
    const n = points.length;
    for (let i = 0; i < n; i++) {
        const a = points[i];
        const b = points[(i + 1) % n];
        sum += a.x * b.y - b.x * a.y;
    }
    return 0.5 * sum;
}

function filletPolygonRing2D(points, ratio = FILLET_RATIO, steps = 2) {
    if (!Array.isArray(points)) return [];
    const finitePts = [];
    for (const pt of points) {
        if (pt && typeof pt.x === "number" && typeof pt.y === "number" && Number.isFinite(pt.x) && Number.isFinite(pt.y)) {
            finitePts.push({ x: pt.x, y: pt.y });
        }
    }
    if (finitePts.length < 3) return finitePts;
    const cleaned = cleanRing(finitePts);
    if (cleaned.length < 3) return cleaned;
    const baseRatio = Math.min(0.20, Math.max(0.0, Number.isFinite(ratio) ? ratio : FILLET_RATIO));
    if (baseRatio <= 0) return cleaned;
    const origArea = polygonSignedArea2D(cleaned);
    if (!Number.isFinite(origArea) || Math.abs(origArea) <= 1e-12) return cleaned;
    if (!simpleRing(cleaned)) return cleaned;

    const segSteps = Math.max(2, Math.min(6, Math.round(Number.isFinite(steps) ? steps : 2)));
    const attemptFillet = (f) => {
        const n = cleaned.length;
        const out = [];
        for (let i = 0; i < n; i++) {
            const prev = cleaned[(i - 1 + n) % n];
            const curr = cleaned[i];
            const next = cleaned[(i + 1) % n];
            const d1x = prev.x - curr.x;
            const d1y = prev.y - curr.y;
            const d2x = next.x - curr.x;
            const d2y = next.y - curr.y;
            const l1 = Math.hypot(d1x, d1y);
            const l2 = Math.hypot(d2x, d2y);
            if (!Number.isFinite(l1) || !Number.isFinite(l2) || l1 < 1e-7 || l2 < 1e-7) {
                out.push({ x: curr.x, y: curr.y });
                continue;
            }
            const u1x = d1x / l1;
            const u1y = d1y / l1;
            const u2x = d2x / l2;
            const u2y = d2y / l2;
            const cosAngle = Math.min(1, Math.max(-1, u1x * u2x + u1y * u2y));
            if (cosAngle < -0.995 || cosAngle > 0.995) {
                out.push({ x: curr.x, y: curr.y });
                continue;
            }
            // Convex-safe interior inset bounded by at most f of the shorter adjacent edge.
            const cut = Math.min(l1, l2) * f;
            const ax = curr.x + u1x * cut;
            const ay = curr.y + u1y * cut;
            const bx = curr.x + u2x * cut;
            const by = curr.y + u2y * cut;
            for (let s = 0; s <= segSteps; s++) {
                const u = s / segSteps;
                const omt = 1 - u;
                const px = omt * omt * ax + 2 * omt * u * curr.x + u * u * bx;
                const py = omt * omt * ay + 2 * omt * u * curr.y + u * u * by;
                if (!Number.isFinite(px) || !Number.isFinite(py)) return null;
                out.push({ x: px, y: py });
            }
        }
        const res = cleanRing(out);
        if (res.length < 3) return null;
        const newArea = polygonSignedArea2D(res);
        if (!Number.isFinite(newArea) || Math.abs(newArea) <= 1e-12) return null;
        if (origArea * newArea <= 0) return null;
        if (!simpleRing(res)) return null;
        return res;
    };

    const primary = attemptFillet(baseRatio);
    if (primary) return primary;
    const gentler = attemptFillet(baseRatio * 0.5);
    if (gentler) return gentler;
    return cleaned;
}

function buildFilletedRing(THREE, ring, ratio = FILLET_RATIO, steps = 2) {
    if (!Array.isArray(ring) || ring.length < 3 || ratio <= 0) return ring;
    const filleted = filletPolygonRing2D(ring, ratio, steps);
    if (!filleted || filleted.length < 3) return ring;
    return filleted.map((p) => new THREE.Vector3(p.x, p.y, 0));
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

function makeStandardMaterial(THREE, opts) {
    if (typeof THREE.MeshStandardMaterial === "function") {
        const stdOpts = {
            color: opts.vertexColors ? 0xffffff : (opts.color ?? 0xffffff),
            roughness: opts.roughness ?? 0.78,
            metalness: opts.metalness ?? 0.02,
            transparent: opts.transparent ?? false,
            opacity: opts.opacity ?? 1,
            side: opts.side ?? THREE.DoubleSide,
            depthWrite: opts.depthWrite ?? true,
            depthTest: opts.depthTest ?? true,
        };
        if (opts.vertexColors) stdOpts.vertexColors = true;
        if (opts.emissive !== undefined) stdOpts.emissive = opts.emissive;
        if (opts.emissiveIntensity !== undefined) stdOpts.emissiveIntensity = opts.emissiveIntensity;
        if (opts.polygonOffset !== undefined) stdOpts.polygonOffset = opts.polygonOffset;
        if (opts.polygonOffsetFactor !== undefined) stdOpts.polygonOffsetFactor = opts.polygonOffsetFactor;
        if (opts.polygonOffsetUnits !== undefined) stdOpts.polygonOffsetUnits = opts.polygonOffsetUnits;
        if (opts.forceSinglePass !== undefined) stdOpts.forceSinglePass = opts.forceSinglePass;
        return new THREE.MeshStandardMaterial(stdOpts);
    }
    const basicOpts = {
        color: opts.vertexColors ? 0xffffff : (opts.color ?? 0xffffff),
        transparent: opts.transparent ?? false,
        opacity: opts.opacity ?? 1,
        side: opts.side ?? THREE.DoubleSide,
        depthWrite: opts.depthWrite ?? true,
        depthTest: opts.depthTest ?? true,
    };
    if (opts.vertexColors) basicOpts.vertexColors = true;
    return new THREE.MeshBasicMaterial(basicOpts);
}

function makeMesh(THREE, geometry, color, opacity, vertexColors = false, role = null, extraOpts = {}) {
    if (vertexColors) {
        // Vertex-colored annotation glyphs (contact sockets, pierce rings) are built without normals;
        // render them unlit so their white/blue/red bands keep exact legend colors instead of going black.
        const basic = new THREE.MeshBasicMaterial({
            color: 0xffffff,
            vertexColors: true,
            transparent: true,
            opacity,
            side: extraOpts.side ?? THREE.DoubleSide,
            depthWrite: extraOpts.depthWrite ?? false,
            depthTest: extraOpts.depthTest ?? true,
        });
        const glyph = new THREE.Mesh(geometry, basic);
        if (role) glyph.userData.role = role;
        return glyph;
    }
    const matOpts = {
        color: vertexColors ? 0xffffff : color,
        vertexColors,
        roughness: extraOpts.roughness ?? (vertexColors ? 0.65 : 0.78),
        metalness: extraOpts.metalness ?? 0.02,
        transparent: opacity < 1 || true,
        opacity,
        side: extraOpts.side ?? THREE.DoubleSide,
        depthWrite: extraOpts.depthWrite ?? false,
        depthTest: extraOpts.depthTest ?? true,
        forceSinglePass: true,
    };
    if (!vertexColors && extraOpts.emissiveIntensity !== 0) {
        matOpts.emissive = extraOpts.emissive ?? color;
        matOpts.emissiveIntensity = extraOpts.emissiveIntensity ?? 0.06;
    }
    const material = makeStandardMaterial(THREE, matOpts);
    const mesh = new THREE.Mesh(geometry, material);
    if (role) mesh.userData.role = role;
    return mesh;
}

function createUnitZCylinderGeometry(THREE, radialSegments = 10, openEnded = false) {
    if (typeof THREE.CylinderGeometry === "function") {
        const geom = new THREE.CylinderGeometry(1, 1, 1, radialSegments, 1, openEnded);
        if (typeof geom.rotateX === "function") geom.rotateX(Math.PI / 2);
        return geom;
    }
    return null;
}

function createInstancedCylinderObject(THREE, segments, radius, matOpts, role, opts = {}) {
    const valid = [];
    for (const seg of segments) {
        if (!seg || !seg.p0 || !seg.p1) continue;
        const dx = seg.p1.x - seg.p0.x;
        const dy = seg.p1.y - seg.p0.y;
        const dz = seg.p1.z - seg.p0.z;
        const len = Math.hypot(dx, dy, dz);
        if (!Number.isFinite(len) || len <= EPSILON) continue;
        valid.push({
            p0: seg.p0,
            p1: seg.p1,
            dx,
            dy,
            dz,
            len,
            q: computeUnitZQuaternion(dx / len, dy / len, dz / len),
        });
    }
    if (!valid.length) return null;

    const radialSegments = opts.radialSegments ?? 10;
    const openEnded = Boolean(opts.openEnded);
    const buildMat = () => (
        opts.unlit
            ? new THREE.MeshBasicMaterial({
                color: matOpts.color ?? 0xffffff,
                transparent: matOpts.transparent ?? (matOpts.opacity !== undefined && matOpts.opacity < 1),
                opacity: matOpts.opacity ?? 1,
                side: matOpts.side ?? THREE.BackSide ?? THREE.DoubleSide,
                depthWrite: matOpts.depthWrite ?? false,
                depthTest: matOpts.depthTest ?? true,
            })
            : makeStandardMaterial(THREE, { ...matOpts, side: matOpts.side ?? THREE.FrontSide ?? THREE.DoubleSide, forceSinglePass: true })
    );

    const canInstance = typeof THREE.InstancedMesh === "function"
        && typeof THREE.CylinderGeometry === "function"
        && typeof THREE.Matrix4 === "function"
        && typeof THREE.Quaternion === "function"
        && typeof THREE.Vector3 === "function";

    if (canInstance) {
        const geom = createUnitZCylinderGeometry(THREE, radialSegments, openEnded);
        const mat = buildMat();
        const inst = new THREE.InstancedMesh(geom, mat, valid.length);
        const m = new THREE.Matrix4();
        const pos = new THREE.Vector3();
        const quat = new THREE.Quaternion();
        const scale = new THREE.Vector3();
        for (let i = 0; i < valid.length; i++) {
            const s = valid[i];
            pos.set((s.p0.x + s.p1.x) / 2, (s.p0.y + s.p1.y) / 2, (s.p0.z + s.p1.z) / 2);
            if (typeof quat.set === "function") quat.set(s.q.x, s.q.y, s.q.z, s.q.w);
            else Object.assign(quat, s.q);
            scale.set(radius, radius, s.len);
            m.compose(pos, quat, scale);
            inst.setMatrixAt(i, m);
        }
        if (inst.instanceMatrix) inst.instanceMatrix.needsUpdate = true;
        if (typeof inst.computeBoundingSphere === "function") inst.computeBoundingSphere();
        inst.userData.role = role;
        inst.userData.isInstancedCylinder = true;
        inst.userData.pillarSegmentCount = valid.length;
        inst.userData.radius = radius;
        inst.userData.segments = valid;
        if (valid.length === 1) {
            inst.userData.p0 = valid[0].p0;
            inst.userData.p1 = valid[0].p1;
        }
        if (opts.userData) Object.assign(inst.userData, opts.userData);
        return inst;
    }

    // Fallback when running under minimal mocks lacking InstancedMesh/Matrix4.
    const mat = buildMat();
    if (valid.length === 1 && typeof THREE.CylinderGeometry === "function") {
        const s = valid[0];
        const geom = makeZAlignedCylinderGeometry(THREE, radius, s.len, radialSegments, openEnded);
        const mesh = new THREE.Mesh(geom, mat);
        mesh.position.set((s.p0.x + s.p1.x) / 2, (s.p0.y + s.p1.y) / 2, (s.p0.z + s.p1.z) / 2);
        applyUnitZQuaternion(THREE, mesh, s.dx / s.len, s.dy / s.len, s.dz / s.len);
        mesh.userData.role = role;
        mesh.userData.isInstancedCylinder = false;
        mesh.userData.pillarSegmentCount = 1;
        mesh.userData.radius = radius;
        mesh.userData.segments = valid;
        mesh.userData.p0 = s.p0;
        mesh.userData.p1 = s.p1;
        if (opts.userData) Object.assign(mesh.userData, opts.userData);
        return mesh;
    }
    const pts = [];
    for (const s of valid) {
        pts.push(new THREE.Vector3(s.p0.x, s.p0.y, s.p0.z), new THREE.Vector3(s.p1.x, s.p1.y, s.p1.z));
    }
    const lineGeom = new THREE.BufferGeometry().setFromPoints(pts);
    const lineMat = new THREE.LineBasicMaterial({
        color: matOpts.color ?? 0xffffff,
        transparent: true,
        opacity: matOpts.opacity ?? 1,
        depthTest: matOpts.depthTest ?? true,
        depthWrite: false,
    });
    const obj = typeof THREE.LineSegments === "function"
        ? new THREE.LineSegments(lineGeom, lineMat)
        : new THREE.Line(lineGeom, lineMat);
    obj.userData.role = role;
    obj.userData.isInstancedCylinder = false;
    obj.userData.pillarSegmentCount = valid.length;
    obj.userData.radius = radius;
    obj.userData.segments = valid;
    if (opts.userData) Object.assign(obj.userData, opts.userData);
    return obj;
}

function createInstancedCircleDots(THREE, points, radius, color, opacity, role) {
    if (!points.length) return null;
    const canInstance = typeof THREE.InstancedMesh === "function"
        && typeof THREE.SphereGeometry === "function"
        && typeof THREE.Matrix4 === "function"
        && typeof THREE.Quaternion === "function"
        && typeof THREE.Vector3 === "function";
    if (canInstance) {
        const geom = new THREE.SphereGeometry(radius, 6, 4);
        const mat = makeStandardMaterial(THREE, {
            color,
            roughness: 0.56,
            metalness: 0.04,
            transparent: opacity < 1 || true,
            opacity,
            side: THREE.FrontSide ?? THREE.DoubleSide,
            forceSinglePass: true,
            depthWrite: false,
        });
        const inst = new THREE.InstancedMesh(geom, mat, points.length);
        const m = new THREE.Matrix4();
        const pos = new THREE.Vector3();
        const quat = new THREE.Quaternion();
        const scale = new THREE.Vector3(1, 1, 1);
        for (let i = 0; i < points.length; i++) {
            const p = points[i];
            pos.set(p.x, p.y, p.z ?? 0);
            m.compose(pos, quat, scale);
            inst.setMatrixAt(i, m);
        }
        if (inst.instanceMatrix) inst.instanceMatrix.needsUpdate = true;
        if (typeof inst.computeBoundingSphere === "function") inst.computeBoundingSphere();
        inst.userData.role = role;
        inst.userData.isInstancedDots = true;
        inst.userData.pointCount = points.length;
        return inst;
    }
    const geometry = new THREE.BufferGeometry().setFromPoints(
        points.map((p) => new THREE.Vector3(p.x, p.y, p.z ?? 0)),
    );
    const material = new THREE.PointsMaterial({
        color,
        size: Math.max(2.6, radius * 900),
        sizeAttenuation: false,
        transparent: true,
        opacity,
        depthWrite: false,
    });
    const dots = new THREE.Points(geometry, material);
    dots.userData.role = role;
    dots.userData.isInstancedDots = false;
    dots.userData.pointCount = points.length;
    return dots;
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

function pointInRing2D(px, py, ring) {
    const n = ring ? ring.length : 0;
    if (n < 3) return false;
    let inside = false;
    for (let i = 0, j = n - 1; i < n; j = i++) {
        const a = ring[i];
        const b = ring[j];
        if (pointOnSegment2D(px, py, a.x, a.y, b.x, b.y, 1e-6)) return true;
        const intersect = ((a.y > py) !== (b.y > py))
            && (px < ((b.x - a.x) * (py - a.y)) / (b.y - a.y) + a.x);
        if (intersect) inside = !inside;
    }
    return inside;
}

function pointToSegmentDistSq2D(px, py, ax, ay, bx, by) {
    const abx = bx - ax;
    const aby = by - ay;
    const lenSq = abx * abx + aby * aby;
    if (lenSq <= 1e-12) return (px - ax) ** 2 + (py - ay) ** 2;
    const u = Math.min(1, Math.max(0, ((px - ax) * abx + (py - ay) * aby) / lenSq));
    const cx = ax + abx * u;
    const cy = ay + aby * u;
    return (px - cx) ** 2 + (py - cy) ** 2;
}

function computeRingBBox2D(ring, pad = 0) {
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (let i = 0; i < ring.length; i++) {
        const p = ring[i];
        if (p.x < minX) minX = p.x;
        if (p.x > maxX) maxX = p.x;
        if (p.y < minY) minY = p.y;
        if (p.y > maxY) maxY = p.y;
    }
    if (!Number.isFinite(minX)) return { minX: 0, maxX: 0, minY: 0, maxY: 0 };
    return { minX: minX - pad, maxX: maxX + pad, minY: minY - pad, maxY: maxY + pad };
}

function extractIndexedTriBuffer(geometry, offsetX = 0, offsetY = 0, offsetZ = 0) {
    const posAttr = geometry?.getAttribute?.("position");
    if (!posAttr || !posAttr.count) return null;
    const vCount = posAttr.count;
    const positions = new Float32Array(vCount * 3);
    const normals = new Float32Array(vCount * 3);
    const normAttr = geometry.getAttribute("normal");
    for (let i = 0; i < vCount; i++) {
        positions[i * 3] = posAttr.getX(i) + offsetX;
        positions[i * 3 + 1] = posAttr.getY(i) + offsetY;
        positions[i * 3 + 2] = posAttr.getZ(i) + offsetZ;
        if (normAttr) {
            normals[i * 3] = normAttr.getX(i);
            normals[i * 3 + 1] = normAttr.getY(i);
            normals[i * 3 + 2] = normAttr.getZ(i);
        } else {
            normals[i * 3] = 0;
            normals[i * 3 + 1] = 0;
            normals[i * 3 + 2] = 1;
        }
    }
    const idxAttr = geometry.getIndex?.();
    let indices;
    if (idxAttr && idxAttr.count > 0) {
        indices = new Uint32Array(idxAttr.count);
        for (let i = 0; i < idxAttr.count; i++) indices[i] = idxAttr.getX(i);
    } else {
        indices = new Uint32Array(vCount);
        for (let i = 0; i < vCount; i++) indices[i] = i;
    }
    return { positions, normals, indices, vCount };
}

function mergeColorizedBuffers(THREE, items) {
    let totalVerts = 0;
    let totalIdx = 0;
    for (let i = 0; i < items.length; i++) {
        totalVerts += items[i].buf.vCount;
        totalIdx += items[i].buf.indices.length;
    }
    if (!totalVerts || !totalIdx) return null;
    const positions = new Float32Array(totalVerts * 3);
    const normals = new Float32Array(totalVerts * 3);
    const colors = new Float32Array(totalVerts * 3);
    const indices = new Uint32Array(totalIdx);
    let vOff = 0;
    let iOff = 0;
    for (let k = 0; k < items.length; k++) {
        const { buf, r, g, b } = items[k];
        positions.set(buf.positions, vOff * 3);
        normals.set(buf.normals, vOff * 3);
        for (let v = 0; v < buf.vCount; v++) {
            const c = (vOff + v) * 3;
            colors[c] = r;
            colors[c + 1] = g;
            colors[c + 2] = b;
        }
        const srcIdx = buf.indices;
        for (let j = 0; j < srcIdx.length; j++) {
            indices[iOff + j] = srcIdx[j] + vOff;
        }
        vOff += buf.vCount;
        iOff += srcIdx.length;
    }
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
    geometry.setAttribute("normal", new THREE.Float32BufferAttribute(normals, 3));
    geometry.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
    if (typeof THREE.Uint32BufferAttribute === "function") {
        geometry.setIndex(new THREE.Uint32BufferAttribute(indices, 1));
    } else if (typeof THREE.BufferAttribute === "function") {
        geometry.setIndex(new THREE.BufferAttribute(indices, 1));
    } else {
        geometry.setIndex(Array.from(indices));
    }
    if (typeof geometry.computeBoundingSphere === "function") geometry.computeBoundingSphere();
    return geometry;
}

function buildEdgeBatchData(THREE, edge, xy, useFillet = true, outlineScale = 1.0) {
    const sourcePoints = edge.renderCoords && edge.members.length > 2
        ? edge.renderCoords.map((pt) => new THREE.Vector3(...xy(pt, edge.level), 0))
        : edge.boundary.map((node) => new THREE.Vector3(...xy(node, edge.level), 0));
    if (!sourcePoints.length) {
        return { fillBuf: null, outlineBuf: null, outlineOnly: false, ring: [], rawRing: [], bbox: { minX: 0, maxX: 0, minY: 0, maxY: 0 }, kind: "empty" };
    }
    if (sourcePoints.length === 1 || (sourcePoints.length === 2 && sourcePoints[0].equals(sourcePoints[1]))) {
        const g = new THREE.RingGeometry(0.0018, 0.0044, 20);
        const outlineBuf = extractIndexedTriBuffer(g, sourcePoints[0].x, sourcePoints[0].y, 0.00018);
        g.dispose?.();
        const ring = [sourcePoints[0]];
        return { fillBuf: null, outlineBuf, outlineOnly: false, ring, rawRing: ring, bbox: computeRingBBox2D(ring, 0.007), kind: "unary" };
    }
    if (sourcePoints.length === 2) {
        const [a, b] = sourcePoints;
        const g = makeBinaryEdgeGeometry(THREE, a, b, 0.0011 * outlineScale, 0);
        const outlineBuf = extractIndexedTriBuffer(g, 0, 0, 0.00018);
        g.dispose?.();
        return { fillBuf: null, outlineBuf, outlineOnly: false, ring: sourcePoints, rawRing: sourcePoints, bbox: computeRingBBox2D(sourcePoints, 0.0045), kind: "binary" };
    }
    const rawRing = cleanRing(sourcePoints);
    const ring = useFillet ? buildFilletedRing(THREE, rawRing, FILLET_RATIO, 2) : rawRing;
    const outlineGeom = makePolygonRibbonGeometry(THREE, ring, 0.00105 * outlineScale, 0);
    const outlineBuf = extractIndexedTriBuffer(outlineGeom, 0, 0, 0);
    outlineGeom.dispose?.();

    const polygon = ring.map(({ x, y }) => new THREE.Vector2(x, y));
    if (ring.length >= 3 && THREE.ShapeUtils.area(polygon) !== 0 && simpleRing(ring)) {
        const fillGeom = makeFlatFaceGeometry(THREE, ring);
        const fillBuf = extractIndexedTriBuffer(fillGeom, 0, 0, 0);
        fillGeom.dispose?.();
        return { fillBuf, outlineBuf, outlineOnly: false, ring, rawRing, bbox: computeRingBBox2D(rawRing, 0.002), kind: "polygon" };
    }
    return { fillBuf: null, outlineBuf, outlineOnly: true, ring, rawRing, bbox: computeRingBBox2D(rawRing, 0.0045), kind: "outline" };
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

function baseGlyphs(THREE, edge, xy, fillColor, outlineColor = fillColor, useFillet = true) {
    const sourcePoints = edge.renderCoords && edge.members.length > 2
        ? edge.renderCoords.map((pt) => new THREE.Vector3(...xy(pt, edge.level), 0))
        : edge.boundary.map((node) => new THREE.Vector3(...xy(node, edge.level), 0));
    if (!sourcePoints.length) {
        return { objects: [], outlineOnly: false, ring: [], rawRing: [], kind: "empty" };
    }
    if (sourcePoints.length === 1 || (sourcePoints.length === 2 && sourcePoints[0].equals(sourcePoints[1]))) {
        const marker = makeMesh(THREE, new THREE.RingGeometry(0.0018, 0.0044, 20), outlineColor, 0.88, false, "face_outline");
        marker.position.x = sourcePoints[0].x;
        marker.position.y = sourcePoints[0].y;
        marker.userData.facePart = "glyph";
        marker.userData.edge = edge;
        return { objects: [marker], outlineOnly: false, ring: [sourcePoints[0]], rawRing: [sourcePoints[0]], kind: "unary" };
    }
    if (sourcePoints.length === 2) {
        const [a, b] = sourcePoints;
        const mat = makeStandardMaterial(THREE, {
            color: outlineColor,
            roughness: 0.62,
            metalness: 0.03,
            transparent: true,
            opacity: 0.86,
            side: THREE.DoubleSide,
            depthWrite: false,
        });
        const ribbon = new THREE.Mesh(makeBinaryEdgeGeometry(THREE, a, b, 0.0011, 0), mat);
        ribbon.userData.facePart = "glyph";
        ribbon.userData.role = "face_outline";
        ribbon.userData.edge = edge;
        return { objects: [ribbon], outlineOnly: false, ring: sourcePoints, rawRing: sourcePoints, kind: "binary" };
    }
    const rawRing = cleanRing(sourcePoints);
    const ring = useFillet ? buildFilletedRing(THREE, rawRing, FILLET_RATIO, 2) : rawRing;
    const outlineGeom = makePolygonRibbonGeometry(THREE, ring, 0.00105, 0);
    const outlineMat = makeStandardMaterial(THREE, {
        color: outlineColor,
        roughness: 0.68,
        metalness: 0.03,
        emissive: outlineColor,
        emissiveIntensity: 0.06,
        transparent: true,
        opacity: 0.88,
        side: THREE.DoubleSide,
        depthWrite: false,
    });
    const outline = new THREE.Mesh(outlineGeom, outlineMat);
    outline.userData.facePart = "boundary";
    outline.userData.role = "face_outline";
    outline.userData.edge = edge;

    const polygon = ring.map(({ x, y }) => new THREE.Vector2(x, y));
    if (ring.length >= 3 && THREE.ShapeUtils.area(polygon) !== 0 && simpleRing(ring)) {
        const fillGeom = makeFlatFaceGeometry(THREE, ring);
        const fill = makeMesh(THREE, fillGeom, fillColor, 0.28, false, "face_fill", { roughness: 0.82, metalness: 0.01, emissiveIntensity: 0.06 });
        fill.userData.facePart = "fill";
        fill.userData.edge = edge;
        return { objects: [fill, outline], outlineOnly: false, ring, rawRing, kind: "polygon" };
    }
    return { objects: [outline], outlineOnly: true, ring, rawRing, kind: "outline" };
}

function buildFocusGlyphs(THREE, entry, fillColor, outlineColor, opaqueSlab, outlineMode, zghostBand = false, highlightMode = "none", focusAlphaOverride = null) {
    const { kind, ring, edge } = entry;
    if (kind === "empty" || !ring.length) return [];
    const edgeOutline = outlineColor ?? fillColor;
    const isHL = highlightMode === "highlight";
    const isDim = highlightMode === "dim";
    if (kind === "unary") {
        const mat = makeStandardMaterial(THREE, {
            color: edgeOutline,
            emissive: fillColor,
            emissiveIntensity: isDim ? 0.03 : 0.18,
            roughness: 0.52,
            metalness: 0.04,
            transparent: !opaqueSlab || isDim,
            opacity: isDim ? 0.28 : 0.96,
            side: THREE.DoubleSide,
            depthWrite: opaqueSlab && !isDim,
        });
        const marker = new THREE.Mesh(new THREE.RingGeometry(0.0020, 0.0052, 24), mat);
        marker.position.x = ring[0].x;
        marker.position.y = ring[0].y;
        marker.userData.facePart = "glyph";
        marker.userData.role = "face_outline";
        marker.userData.isFocus = true;
        marker.userData.edge = edge;
        return [marker];
    }
    if (kind === "binary") {
        const [a, b] = ring;
        const mat = makeStandardMaterial(THREE, {
            color: edgeOutline,
            emissive: fillColor,
            emissiveIntensity: isDim ? 0.02 : 0.12,
            roughness: 0.60,
            metalness: 0.04,
            transparent: !opaqueSlab || isDim,
            opacity: isDim ? 0.26 : (isHL ? 1.0 : (opaqueSlab ? 1.0 : (zghostBand ? 0.96 : 0.92))),
            side: THREE.DoubleSide,
            depthWrite: (opaqueSlab || isHL) && !isDim,
        });
        const strip = new THREE.Mesh(makeBinaryEdgeGeometry(THREE, a, b, isHL ? 0.0023 : (isDim ? 0.0011 : 0.00155), 0.0014), mat);
        strip.userData.facePart = "glyph";
        strip.userData.role = "face_outline";
        strip.userData.isFocus = true;
        strip.userData.edge = edge;
        return [strip];
    }
    const objects = [];
    const baseFillOpacity = opaqueSlab ? 1.0 : (zghostBand ? (outlineMode ? 0.22 : 0.62) : (outlineMode ? 0.12 : 0.42));
    const hasCustomAlpha = Number.isFinite(focusAlphaOverride);
    const fillOpacity = hasCustomAlpha
        ? (isDim ? Math.min(0.14, focusAlphaOverride * 0.42) : focusAlphaOverride)
        : (isHL ? 0.76 : (isDim ? 0.15 : baseFillOpacity));
    if (kind === "polygon") {
        const slabGeom = makeExtrudedSlabGeometry(THREE, ring, FOCUS_SLAB_DEPTH);
        const slabMat = makeStandardMaterial(THREE, {
            color: fillColor,
            emissive: fillColor,
            emissiveIntensity: (isDim || hasCustomAlpha) ? 0.02 : (isHL ? 0.14 : (opaqueSlab ? 0.06 : 0.08)),
            roughness: hasCustomAlpha ? 0.85 : 0.72,
            metalness: 0.01,
            transparent: !opaqueSlab || isHL || isDim || hasCustomAlpha,
            opacity: fillOpacity,
            side: THREE.DoubleSide,
            depthWrite: opaqueSlab && !isDim && !hasCustomAlpha,
            polygonOffset: true,
            polygonOffsetFactor: 1,
            polygonOffsetUnits: 1,
        });
        const slab = new THREE.Mesh(slabGeom, slabMat);
        slab.userData.facePart = "fill";
        slab.userData.role = "face_fill";
        slab.userData.isFocus = true;
        slab.userData.edge = edge;
        objects.push(slab);
    }
    const ribbonZ = kind === "polygon" ? (FOCUS_SLAB_DEPTH / 2 + 0.00058) : 0.0002;
    const ribbonWidth = isHL ? (hasCustomAlpha ? 0.00235 : 0.0029) : (isDim ? 0.00125 : 0.00205);
    const ribbonGeom = makePolygonRibbonGeometry(THREE, ring, ribbonWidth, ribbonZ);
    const ribbonMat = makeStandardMaterial(THREE, {
        color: edgeOutline,
        emissive: edgeOutline,
        emissiveIntensity: isDim ? 0.02 : (hasCustomAlpha ? 0.04 : (isHL ? 0.18 : 0.12)),
        roughness: 0.58,
        metalness: 0.04,
        transparent: isDim,
        opacity: isDim ? 0.30 : 1.0,
        side: THREE.DoubleSide,
        depthWrite: opaqueSlab && !isDim,
    });
    const outline = new THREE.Mesh(ribbonGeom, ribbonMat);
    outline.userData.facePart = "boundary";
    outline.userData.role = "face_outline";
    outline.userData.isFocus = true;
    outline.userData.edge = edge;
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
            const [x, y] = xy(member, edge.level);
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
            const [x, y] = xy(member, edge.level);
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
        this.styleMode = "fill";
        this.customLabel = "";
        this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, preserveDrawingBuffer: false });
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
        this.layerGroups = [];
        this.layerGroupByRank = new Map();
        this.layerEntryIndex = [];
        this.sharedMaterialCache = new Map();
        this.lastBatchKey = "";
        this.lastSelectedEdges = null;
        this.lastInRangeVisibleEdges = null;
        this.lastFocusNeighbors = null;
        this.pickGrid = null;
        this.pickGridKey = null;
        this.pickGridCellSize = 24;
        this.points = [];
        this.levelPoints = [];
        this.pillarSegments = [];
        this.haloSegments = [];
        this.subPillarSegments = [];
        this.sharedPillarSegments = [];
        this.sharedPillarCount = 0;
        this.selectedObliqueStats = null;
        this.socketMeshes = [];
        this.subSocketMeshes = [];
        this.pierceRingMeshes = [];
        this.nodeSphereMesh = null;
        this.layerFrames = [];
        this.footprintObjects = [];
        this.plinthObjects = [];
        this.axisObjects = [];
        this.dispGhostObjects = [];
        this.sortedHeights = [];
        this.ranks = new Map();
        this.nodeHeightsMap = new Map();
        this.bounds = boundsOf([]);
        this.focusBand = null;
        this.focusColors = new Map();
        this.focusZoomed = false;
        this.revision = 0;
        this.data = null;
        this.rawPayload = null;
        this.rawFilename = "";
        this.zSpacingModeOverride = null;
        this.loading = false;
        this.error = "";
        this.builtFillet = false;
        this.tooltip = typeof this.stage.querySelector === "function"
            ? this.stage.querySelector(".hover-tooltip")
            : null;
        this.raycaster = typeof THREE.Raycaster === "function" ? new THREE.Raycaster() : null;
        this.pointerNdc = typeof THREE.Vector2 === "function" ? new THREE.Vector2() : null;
        this.hoverRaf = null;
        this.hoverEvent = null;
        this.isDragging = false;

        const canvas = this.renderer.domElement;
        let press = null;
        canvas.addEventListener("pointerdown", (event) => {
            if (event.isPrimary && event.button === 0) {
                press = { id: event.pointerId, x: event.clientX, y: event.clientY };
                this.isDragging = false;
            } else {
                press = null;
            }
            this.hideTooltip();
        });
        canvas.addEventListener("pointermove", (event) => {
            if (press?.id === event.pointerId && Math.hypot(event.clientX - press.x, event.clientY - press.y) > 4) {
                press = null;
                this.isDragging = true;
                this.hideTooltip();
                return;
            }
            if (this.isDragging) return;
            this.hoverEvent = event;
            if (this.hoverRaf === null && typeof requestAnimationFrame === "function") {
                this.hoverRaf = requestAnimationFrame(() => {
                    this.hoverRaf = null;
                    if (!this.isDragging && this.hoverEvent) this.updateHoverTooltip(this.hoverEvent);
                });
            }
        });
        canvas.addEventListener("pointerleave", () => {
            this.hoverEvent = null;
            this.hideTooltip();
        });
        canvas.addEventListener("pointercancel", () => {
            press = null;
            this.isDragging = false;
            this.hideTooltip();
        });
        canvas.addEventListener("pointerup", (event) => {
            this.isDragging = false;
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

    effectiveZSpacingMode(stateOverride = null) {
        const st = stateOverride ?? this.state;
        const requested = this.zSpacingModeOverride ?? st?.zSpacingMode ?? "uniform";
        if (requested !== "adaptive") return "uniform";
        return Boolean(this.data?.layerHeights) && Boolean(this.data?.isNonUniformHeights) ? "adaptive" : "uniform";
    }

    baseHeight(h, stateOverride = null) {
        const st = stateOverride ?? this.state;
        const requested = this.zSpacingModeOverride ?? st?.zSpacingMode ?? "uniform";
        if (requested === "adaptive" && this.data?.layerHeights) {
            return interpolateLayerHeight(h, this.data.layerHeights);
        }
        return h;
    }

    heightToZ(h, stepOverride = null, stateOverride = null) {
        const st = stateOverride ?? this.state;
        const step = stepOverride ?? (st ? st.step : LAYER_STEP);
        const expand = st?.expand ?? 1.0;
        const baseH = this.baseHeight(h, st);
        const band = this.focusBand;
        if (!band || expand <= 1.001) return baseH * step;
        const minH = this.baseHeight(band.minH, st);
        const maxH = this.baseHeight(band.maxH, st);
        if (baseH <= minH) return baseH * step;
        if (baseH <= maxH) return (minH + (baseH - minH) * expand) * step;
        return (baseH + (maxH - minH) * (expand - 1)) * step;
    }

    xyAtLayer(node, level = null) {
        if (!node) return [0, 0];
        const pt = level === null || level === undefined ? node : nodeXYAtLayer(this.data, node, level);
        return [(pt.x - this.bounds.midX) / this.bounds.span, (pt.y - this.bounds.midY) / this.bounds.span];
    }

    xyAtHeight(node, height) {
        if (!node) return [0, 0];
        const minL = this.data?.minLevel ?? 0;
        const level = minL + height;
        if (this.data?.layerNodeCoords && this.data.layerNodeCoords.size > 0 && node.id !== undefined && node.id !== null) {
            const lKey = layerCoordKey(level);
            const layerMap = lKey ? this.data.layerNodeCoords.get(lKey) : null;
            if (layerMap && layerMap.has(String(node.id))) {
                const pt = layerMap.get(String(node.id));
                return [(pt.x - this.bounds.midX) / this.bounds.span, (pt.y - this.bounds.midY) / this.bounds.span];
            }
            const occ = this.nodeHeightsMap?.get(node)
                ?? Array.from(new Set((node.edges ?? []).map((e) => e.height))).sort((a, b) => a - b);
            if (occ.some((h) => Math.abs(h - height) <= EPSILON)) {
                return [(node.x - this.bounds.midX) / this.bounds.span, (node.y - this.bounds.midY) / this.bounds.span];
            }
            if (occ.length >= 2 && height > occ[0] + EPSILON && height < occ.at(-1) - EPSILON) {
                let hLo = occ[0];
                let hHi = occ.at(-1);
                for (let i = 0; i < occ.length - 1; i++) {
                    if (height >= occ[i] - EPSILON && height <= occ[i + 1] + EPSILON) {
                        hLo = occ[i];
                        hHi = occ[i + 1];
                        break;
                    }
                }
                const [x0, y0] = this.xyAtLayer(node, minL + hLo);
                const [x1, y1] = this.xyAtLayer(node, minL + hHi);
                const z0 = this.heightToZ(hLo);
                const z1 = this.heightToZ(hHi);
                const dz = z1 - z0;
                const frac = dz > EPSILON
                    ? Math.min(1, Math.max(0, (this.heightToZ(height) - z0) / dz))
                    : ((height - hLo) / Math.max(EPSILON, hHi - hLo));
                return [x0 + (x1 - x0) * frac, y0 + (y1 - y0) * frac];
            }
        }
        return this.xyAtLayer(node, level);
    }

    referenceDeltaZ(hA, hB, stateOverride = null) {
        const st = stateOverride ?? this.state;
        const deltaH = this.baseHeight(hB, st) - this.baseHeight(hA, st);
        const refStep = this.data?.zSpacing?.z_step_ratio
            ?? (this.data?.maxHeight > 0 ? adaptiveLayerStep(this.data.maxHeight) : (st?.step ?? LAYER_STEP));
        return Math.max(EPSILON, deltaH * refStep);
    }

    segmentTiltDeg(node, hA, hB, stateOverride = null) {
        const [xA, yA] = this.xyAtHeight(node, hA);
        const [xB, yB] = this.xyAtHeight(node, hB);
        const dXY = Math.hypot(xB - xA, yB - yA);
        if (dXY <= 1e-9) return 0;
        const dZ = this.referenceDeltaZ(hA, hB, stateOverride);
        return Math.atan2(dXY, dZ) * (180 / Math.PI);
    }

    computeNodeObliqueStats(node, piercingCount = 0, stateOverride = null) {
        if (!node) return null;
        const occ = Array.from(new Set(node.edges.map((e) => e.height))).sort((a, b) => a - b);
        const segmentCount = Math.max(0, occ.length - 1);
        let obliqueSegmentCount = 0;
        let maxTiltDeg = 0;
        for (let r = 0; r < occ.length - 1; r++) {
            const tilt = this.segmentTiltDeg(node, occ[r], occ[r + 1], stateOverride);
            if (tilt > maxTiltDeg) maxTiltDeg = tilt;
            if (tilt > OBLIQUE_TILT_THRESHOLD_DEG) obliqueSegmentCount++;
        }
        return {
            segmentCount,
            obliqueSegmentCount,
            maxTiltDeg,
            piercingCount,
        };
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
            : (anonymize
                ? t().anonymizedDataset(this.slot.toUpperCase())
                : (this.customLabel || this.rawFilename));
        this.element.querySelector(".dataset").textContent = label;
    }

    getSharedBatchMaterial(part, opacity, depthWrite = false) {
        const opQ = Math.round(Math.min(1, Math.max(0, opacity)) * 100) / 100;
        const key = part + "|" + opQ.toFixed(2) + "|" + (depthWrite ? "1" : "0");
        let mat = this.sharedMaterialCache.get(key);
        if (!mat) {
            mat = new this.THREE.MeshBasicMaterial({
                color: 0xffffff,
                vertexColors: true,
                transparent: true,
                opacity: opQ,
                side: this.THREE.DoubleSide,
                depthWrite,
                depthTest: true,
            });
            this.sharedMaterialCache.set(key, mat);
        }
        return mat;
    }

    disposeLayerBatchMeshes(lg) {
        for (const mesh of lg.meshes) {
            mesh.geometry?.dispose?.();
            lg.group.remove?.(mesh);
        }
        if (typeof lg.group.remove !== "function") {
            lg.group.clear();
            if (lg.pointsMesh) lg.group.add(lg.pointsMesh);
        }
        lg.meshes = [];
    }

    disposeSharedMaterials() {
        for (const mat of this.sharedMaterialCache.values()) {
            mat?.dispose?.();
        }
        this.sharedMaterialCache.clear();
    }

    updateLayerPositions() {
        for (const lg of this.layerGroups) {
            lg.group.position.z = this.heightToZ(lg.height);
        }
        for (const child of this.focusGroup.children) {
            if (child.userData?.layerHeight !== undefined) {
                child.position.z = this.heightToZ(child.userData.layerHeight);
            }
        }
        this.pickGrid = null;
        this.pickGridKey = null;
    }

    rebuild(bounds, themeKey, useFillet = true) {
        release(this.focusGroup);
        for (const lg of this.layerGroups) {
            this.disposeLayerBatchMeshes(lg);
            if (lg.pointsMesh) {
                lg.pointsMesh.geometry?.dispose?.();
                lg.pointsMesh.material?.dispose?.();
                lg.pointsMesh = null;
            }
            lg.group.clear();
        }
        this.disposeSharedMaterials();
        this.objects.clear();
        this.objects.add(this.focusGroup);
        release(this.highlight);
        release(this.cues);
        this.entries = [];
        this.layerGroups = [];
        this.layerGroupByRank = new Map();
        this.layerEntryIndex = [];
        this.lastBatchKey = "";
        this.lastSelectedEdges = null;
        this.lastInRangeVisibleEdges = null;
        this.lastFocusNeighbors = null;
        this.pickGrid = null;
        this.pickGridKey = null;
        this.points = [];
        this.levelPoints = [];
        this.pillarSegments = [];
        this.haloSegments = [];
        this.subPillarSegments = [];
        this.sharedPillarSegments = [];
        this.sharedPillarCount = 0;
        this.selectedObliqueStats = null;
        this.socketMeshes = [];
        this.subSocketMeshes = [];
        this.pierceRingMeshes = [];
        this.nodeSphereMesh = null;
        this.layerFrames = [];
        this.footprintObjects = [];
        this.plinthObjects = [];
        this.axisObjects = [];
        this.dispGhostObjects = [];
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
        const polygonFillColor = new this.THREE.Color(theme.polygonFill);
        const polygonOutlineColor = new this.THREE.Color(theme.polygonOutline);
        this.xy = (node, level = null) => this.xyAtLayer(node, level);
        this.sortedHeights = Array.from(this.data.levels).sort((a, b) => a - b);
        this.ranks = new Map(this.sortedHeights.map((height, index) => [height, index]));
        this.nodeHeightsMap = new Map();
        for (const node of this.data.nodes.values()) {
            const occ = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
            this.nodeHeightsMap.set(node, occ);
        }
        const { THREE } = this;
        for (let rank = 0; rank < this.sortedHeights.length; rank++) {
            const height = this.sortedHeights[rank];
            const group = new THREE.Group();
            group.position.z = this.heightToZ(height);
            this.objects.add(group);
            const lg = { height, rank, group, meshes: [], pointsMesh: null };
            this.layerGroups.push(lg);
            this.layerGroupByRank.set(rank, lg);
            this.layerEntryIndex.push({
                height,
                rank,
                bbox: { minX: Infinity, maxX: -Infinity, minY: Infinity, maxY: -Infinity },
                entries: [],
            });
        }
        for (const edge of this.data.edges) {
            const baseColor = polygonFillColor.clone();
            const outlineColor = polygonOutlineColor.clone();
            const { fillBuf, outlineBuf, outlineOnly, ring, rawRing, bbox, kind } = buildEdgeBatchData(
                THREE, edge, this.xy, useFillet, this.outlineScaleOverride ?? 1.0,
            );
            const rank = this.ranks.get(edge.height) ?? 0;
            const entry = {
                edge,
                rank,
                fillBuf,
                outlineBuf,
                bbox,
                baseObjects: [],
                focusObjects: [],
                objects: [],
                baseColor,
                outlineColor,
                ring,
                rawRing,
                kind,
            };
            this.entries.push(entry);
            const layerRec = this.layerEntryIndex[rank];
            if (layerRec) {
                layerRec.entries.push(entry);
                if (kind !== "empty") {
                    layerRec.bbox.minX = Math.min(layerRec.bbox.minX, bbox.minX);
                    layerRec.bbox.maxX = Math.max(layerRec.bbox.maxX, bbox.maxX);
                    layerRec.bbox.minY = Math.min(layerRec.bbox.minY, bbox.minY);
                    layerRec.bbox.maxY = Math.max(layerRec.bbox.maxY, bbox.maxY);
                }
            }
            this.outlines += Number(outlineOnly);
        }
        const pointsByHeight = new Map();
        for (const node of this.data.nodes.values()) {
            const occupied = new Set(node.edges.map((edge) => edge.height));
            if (!occupied.size) occupied.add(0);
            for (const height of occupied) {
                const [x, y] = this.xyAtHeight(node, height);
                const vertex = { node, x, y, height };
                this.points.push(vertex);
                if (!pointsByHeight.has(height)) pointsByHeight.set(height, []);
                pointsByHeight.get(height).push(vertex);
            }
        }
        const dotRadius = (this.entries.length <= 450 ? 0.0032 : 0.0021) * (this.dotScaleOverride ?? 1.0);
        for (const [height, vertices] of pointsByHeight) {
            const dots = createInstancedCircleDots(
                THREE,
                vertices.map(({ x, y }) => ({ x, y, z: 0 })),
                dotRadius,
                theme.pointIdle,
                0.76,
                "node_sphere",
            );
            if (!dots) continue;
            const rank = this.ranks.get(height) ?? 0;
            const lg = this.layerGroupByRank.get(rank);
            if (lg) {
                lg.group.add(dots);
                lg.pointsMesh = dots;
            } else {
                this.objects.add(dots);
            }
            this.levelPoints.push({ height, rank, mesh: dots });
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

    buildDisplacementGhosts(state, theme) {
        this.dispGhostObjects = [];
        if (!state?.dispGhost || !this.data?.hasDisplacements) return;
        const displacements = this.data.displacements;
        if (!displacements.length) return;
        const { THREE } = this;
        const zBase = -0.0005;
        const segs = [];
        const originPoints = [];
        const targetPoints = [];
        for (const { node, origX, origY } of displacements) {
            const [ox, oy] = this.xy({ x: origX, y: origY });
            const [cx, cy] = this.xy(node);
            if (Math.hypot(cx - ox, cy - oy) <= 1e-6) continue;
            segs.push({ p0: { x: ox, y: oy, z: zBase }, p1: { x: cx, y: cy, z: zBase } });
            originPoints.push({ x: ox, y: oy, z: zBase + 0.0001 });
            targetPoints.push({ x: cx, y: cy, z: zBase + 0.0002 });
        }
        if (!segs.length) return;
        const lines = createInstancedCylinderObject(
            THREE,
            segs,
            0.00095,
            { color: theme.dispGhostLine, roughness: 0.56, metalness: 0.04, transparent: true, opacity: 0.86, depthWrite: false },
            "disp_ghost",
            { radialSegments: 8 },
        );
        if (lines) {
            this.cues.add(lines);
            this.dispGhostObjects.push(lines);
        }
        const origDots = createInstancedCircleDots(THREE, originPoints, 0.0028, theme.dispGhostOrigin, 0.82, "disp_ghost_origin");
        if (origDots) {
            this.cues.add(origDots);
            this.dispGhostObjects.push(origDots);
        }
        const tgtDots = createInstancedCircleDots(THREE, targetPoints, 0.0034, theme.dispGhostLine, 0.94, "disp_ghost_target");
        if (tgtDots) {
            this.cues.add(tgtDots);
            this.dispGhostObjects.push(tgtDots);
        }
    }

    buildLayerCues(state, node, oneHop, focusColors, theme, style) {
        release(this.cues);
        this.layerFrames = [];
        this.footprintObjects = [];
        this.plinthObjects = [];
        this.axisObjects = [];
        this.dispGhostObjects = [];
        if (!state.cues) {
            this.buildDisplacementGhosts(state, theme);
            this.cues.visible = this.dispGhostObjects.length > 0;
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
        const cageMode = state.cageMode ?? "full";
        const showCueLabels = state.cueLabels !== false;
        const isMinimalCage = cageMode === "minimal";
        const isRulerCage = cageMode === "ruler";
        const isNoneCage = cageMode === "none";
        if (!isNoneCage) {
            const plinthOpacity = isMinimalCage ? 0.34 : (theme.clear === "#ffffff" ? 0.56 : 0.68);
            const plinthMat = makeStandardMaterial(THREE, {
                color: theme.plinthFill,
                emissive: theme.plinthFill,
                emissiveIntensity: theme.clear === "#ffffff" ? 0.34 : 0.08,
                roughness: 0.92,
                metalness: 0.0,
                transparent: true,
                opacity: plinthOpacity,
                side: THREE.DoubleSide,
                depthWrite: false,
            });
            const plinthMesh = new THREE.Mesh(plinthGeom, plinthMat);
            plinthMesh.position.z = plinthZ;
            plinthMesh.userData.role = "layer_plate";
            this.cues.add(plinthMesh);
            this.plinthObjects.push(plinthMesh);

            const borderPts = rectPoints(px0, px1, py0, py1, plinthZ + 0.0002);
            const borderSegs = borderPts.map((p, idx) => ({ p0: p, p1: borderPts[(idx + 1) % borderPts.length] }));
            const baseBorder = createInstancedCylinderObject(
                THREE,
                borderSegs,
                0.00085,
                { color: theme.plinthBorder, roughness: 0.72, metalness: 0.02, transparent: true, opacity: 0.80, depthWrite: false },
                "layer_plate",
                { radialSegments: 6 },
            );
            if (baseBorder) {
                this.cues.add(baseBorder);
                this.plinthObjects.push(baseBorder);
            }

            // Background hairline crosshair grid (allowed to remain LineSegments/makeLine).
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

            // 2. Focus 2D footprints projected onto z=0 plinth (InstancedMesh cylinders, dashed when selected).
            const footSegBuckets = new Map();
            const pushFootSegs = (colorVal, opacity, radius, rawSegs, dashed) => {
                const colorHex = typeof colorVal === "string"
                    ? colorVal
                    : (typeof colorVal?.getHexString === "function" ? "#" + colorVal.getHexString() : theme.cueFootprint);
                const key = colorHex + "|" + String(opacity) + "|" + String(radius);
                let bucket = footSegBuckets.get(key);
                if (!bucket) {
                    bucket = { colorHex, opacity, radius, segs: [] };
                    footSegBuckets.set(key, bucket);
                }
                for (const s of rawSegs) {
                    if (dashed) bucket.segs.push(...subdivideDashedSegments(s.p0, s.p1, 0.011, 0.007));
                    else bucket.segs.push(s);
                }
            };
            for (const { edge, ring, kind } of this.entries) {
                if (!this.visible(edge.height) || ring.length < 2) continue;
                const isFocus = focusSet.has(edge);
                if (node && !isFocus) continue;
                if (!node && this.entries.length > 160) continue;
                const proj = ring.map((pt) => ({ x: pt.x, y: pt.y, z: -0.0012 }));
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
                const rawSegs = [];
                const closed = ring.length > 2;
                const limit = closed ? proj.length : proj.length - 1;
                for (let i = 0; i < limit; i++) {
                    rawSegs.push({ p0: proj[i], p1: proj[(i + 1) % proj.length] });
                }
                pushFootSegs(footColor, node ? 0.50 : 0.16, node ? 0.00082 : 0.00048, rawSegs, Boolean(node));
            }
            for (const { colorHex, opacity, radius, segs } of footSegBuckets.values()) {
                const obj = createInstancedCylinderObject(
                    THREE,
                    segs,
                    radius,
                    { color: colorHex, roughness: 0.68, metalness: 0.02, transparent: true, opacity, depthWrite: false },
                    "footprint",
                    { radialSegments: 6 },
                );
                if (obj) {
                    this.cues.add(obj);
                    this.footprintObjects.push(obj);
                }
            }
        }

        // 3. Adaptive layer reference slabs & architectural frames (including K > 25 10-layer guides).
        const focusHeights = new Set();
        if (node) {
            for (const edge of focusSet) {
                if (this.visible(edge.height)) focusHeights.add(edge.height);
            }
        }
        const sliceBounds = this.activeSliceBounds();
        const isSliced = Boolean(
            this.data
            && (sliceBounds.low > EPSILON || sliceBounds.high < this.data.maxHeight - EPSILON),
        );
        const addedSlabHeights = new Set();
        const addLayerFrame = (height, x0, x1, y0, y1, color, alpha, opts = {}) => {
            const hKey = String(Math.round(height * 1e6));
            if (addedSlabHeights.has(hKey) && !opts.allowDuplicate) return;
            addedSlabHeights.add(hKey);
            const z = this.heightToZ(height);
            const rank = this.ranks.get(height) ?? 0;
            const ringPts = rectPoints(x0, x1, y0, y1, 0);
            const frameSegs = ringPts.map((p, idx) => ({ p0: p, p1: ringPts[(idx + 1) % ringPts.length] }));
            const frameRadius = opts.isFocus ? 0.00095 : (opts.isBoundary ? 0.00088 : 0.00062);
            const frameObj = createInstancedCylinderObject(
                THREE,
                frameSegs,
                frameRadius,
                { color, roughness: 0.72, metalness: 0.02, transparent: true, opacity: alpha, depthWrite: false },
                "layer_plate",
                { radialSegments: 6 },
            );
            if (frameObj) {
                frameObj.position.z = z;
                this.cues.add(frameObj);
                this.layerFrames.push({ height, rank, object: frameObj, isSlab: false });
            }
            if (opts.slabOpacity && opts.slabOpacity > 0) {
                const slabGeom = makeFlatFaceGeometry(THREE, ringPts);
                const slabMat = makeStandardMaterial(THREE, {
                    color: opts.slabColor ?? theme.layerSlabFill,
                    roughness: 0.92,
                    metalness: 0.0,
                    transparent: true,
                    opacity: opts.slabOpacity,
                    side: THREE.DoubleSide,
                    depthWrite: false,
                });
                const slab = new THREE.Mesh(slabGeom, slabMat);
                slab.position.z = z - 0.00018;
                slab.userData.role = "layer_plate";
                this.cues.add(slab);
                this.layerFrames.push({ height, rank, object: slab, isSlab: true });
            }
            if (opts.cornerLabel && showCueLabels) {
                const tag = makeTextSprite(THREE, "L" + fmt(height), opts.isFocus ? theme.pillar : theme.cueText, {
                    width: 112,
                    height: 40,
                    align: "left",
                    font: "700 22px 'Inter', system-ui, 'Yu Gothic UI', sans-serif",
                    scaleX: 0.068 * cScale,
                    scaleY: 0.025 * cScale,
                    role: "layer_bracket",
                });
                tag.position.set(x1 + 0.020 * cScale, y0, z);
                this.cues.add(tag);
                this.axisObjects.push(tag);
            }
        };

        if (isNoneCage) {
            // Pure white figure mode (no floor/ceiling diamond frames or plinth).
        } else if (isRulerCage && visibleHeights.length) {
            // Ultra-clean publication ruler mode: only floor plinth (already drawn) + faint top H_ref frame.
            const topH = visibleHeights.at(-1);
            addLayerFrame(topH, frameMinX, frameMaxX, frameMinY, frameMaxY, theme.layerSlabBorder, 0.34, {
                isFocus: false,
                isBoundary: true,
                slabOpacity: 0.015,
                cornerLabel: false,
            });
        } else if (isMinimalCage && useLocalCompact && focusHeights.size) {
            // Publication minimal 1-hop cage: only bottom & top focus layer frames (no 25-layer wireframe cage).
            const sortedFH = Array.from(focusHeights).sort((a, b) => a - b);
            const firstFH = sortedFH[0];
            const lastFH = sortedFH.at(-1);
            addLayerFrame(firstFH, locMinX, locMaxX, locMinY, locMaxY, theme.layerSlabBorder, 0.28, {
                isFocus: false,
                slabOpacity: 0.0,
                cornerLabel: false,
            });
            if (lastFH > firstFH + EPSILON) {
                addLayerFrame(lastFH, locMinX, locMaxX, locMinY, locMaxY, theme.layerSlabBorder, 0.28, {
                    isFocus: false,
                    slabOpacity: 0.0,
                    cornerLabel: false,
                });
            }
            if (sortedFH.length > 16) {
                const midFH = sortedFH[Math.floor(sortedFH.length / 2)];
                addLayerFrame(midFH, locMinX, locMaxX, locMinY, locMaxY, theme.layerSlabBorder, 0.14, {
                    isFocus: false,
                    slabOpacity: 0.0,
                    cornerLabel: false,
                });
            }
        } else if (useLocalCompact) {
            // 1-hop zoomed view: compact local layer slabs/frames on Focus layers only (Z-axis labels each layer cleanly).
            for (const h of Array.from(focusHeights).sort((a, b) => a - b)) {
                addLayerFrame(h, locMinX, locMaxX, locMinY, locMaxY, theme.layerSlabFocusBorder, 0.44, {
                    isFocus: true,
                    slabOpacity: 0.048,
                    cornerLabel: false,
                });
            }
        } else if (K <= 12) {
            visibleHeights.forEach((height, idx) => {
                const isFoc = focusHeights.has(height);
                const isEnd = idx === 0 || idx === K - 1;
                addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, isFoc ? theme.layerSlabFocusBorder : theme.layerSlabBorder, isFoc ? 0.46 : (isEnd ? 0.34 : 0.24), {
                    isFocus: isFoc,
                    isBoundary: isEnd && isSliced,
                    slabOpacity: isFoc ? 0.055 : (isEnd ? 0.042 : 0.025),
                    cornerLabel: isEnd || idx % 2 === 0 || isFoc,
                });
            });
        } else if (K <= 25) {
            visibleHeights.forEach((height, idx) => {
                const isFoc = focusHeights.has(height);
                const isEnd = idx === 0 || idx === K - 1;
                if (isFoc) {
                    addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, theme.layerSlabFocusBorder, 0.44, {
                        isFocus: true,
                        slabOpacity: 0.05,
                        cornerLabel: true,
                    });
                } else if (isEnd || idx % 5 === 0) {
                    addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, theme.layerSlabBorder, isEnd ? 0.34 : 0.24, {
                        isBoundary: isEnd && isSliced,
                        slabOpacity: isEnd ? 0.042 : 0.032,
                        cornerLabel: true,
                    });
                }
            });
        } else {
            // K > 25: retain 10-layer-interval ultra-thin reference slabs + bottom/top frames + slice boundary frames + layer sprites.
            visibleHeights.forEach((height, idx) => {
                const isFoc = focusHeights.has(height);
                const isEnd = idx === 0 || idx === K - 1;
                const isDecade = idx % 10 === 0;
                const isSliceBound = isSliced && isEnd;
                if (isEnd || isDecade || isSliceBound) {
                    const showCornerLabel = isEnd || isSliceBound || (isDecade && (K - 1 - idx) >= 4);
                    addLayerFrame(height, frameMinX, frameMaxX, frameMinY, frameMaxY, isSliceBound ? theme.obliquePillarAccent : theme.layerSlabBorder, isSliceBound ? 0.46 : (isEnd ? 0.34 : 0.26), {
                        isBoundary: isSliceBound,
                        slabOpacity: isEnd ? 0.04 : 0.028,
                        cornerLabel: showCornerLabel,
                    });
                } else if (node && isFoc) {
                    addLayerFrame(height, locMinX, locMaxX, locMinY, locMaxY, theme.layerSlabFocusBorder, 0.38, {
                        isFocus: true,
                        slabOpacity: 0.045,
                        cornerLabel: false,
                    });
                }
            });
        }

        // 4. Right-side Z-axis scale ticks & crimson Focus span bracket (synchronized with heightToZ).
        const simpleBracket = state.bracketStyle === "simple";
        const hideBracket = state.bracketStyle === "none";
        if (!hideBracket && visibleHeights.length && (!isNoneCage || Boolean(node))) {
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

            if (!simpleBracket) {
                const axisLine = createInstancedCylinderObject(
                    THREE,
                    [{ p0: { x: axisX, y: axisY, z: z0 }, p1: { x: axisX, y: axisY, z: z1 } }],
                    0.00072,
                    { color: theme.cueAxis, roughness: 0.70, metalness: 0.02, transparent: true, opacity: 0.68, depthWrite: false },
                    "layer_bracket",
                    { radialSegments: 6 },
                );
                if (axisLine) {
                    this.cues.add(axisLine);
                    this.axisObjects.push(axisLine);
                }
            }

            const tickSpan = (useLocalCompact ? 0.010 : 0.013) * cScale;
            const bx = axisX - (useLocalCompact ? 0.014 : 0.018) * cScale;
            const labelBaseX = (node && focusHeights.size ? bx : axisX) - (useLocalCompact ? 0.019 : 0.024) * cScale;
            const maxLabels = useLocalCompact ? 7 : 8;
            const labelStride = Math.max(1, Math.ceil(axisHeights.length / maxLabels));
            const labelScaleX = (useLocalCompact ? 0.062 : 0.078) * cScale;
            const labelScaleY = (useLocalCompact ? 0.023 : 0.028) * cScale;
            const adaptiveMode = this.effectiveZSpacingMode(state) === "adaptive";
            if (!simpleBracket && adaptiveMode && this.data?.isNonUniformHeights && axisHeights.length >= 2) {
                const gapSegs = [];
                for (let i = 0; i < axisHeights.length - 1; i++) {
                    const h0 = axisHeights[i];
                    const h1 = axisHeights[i + 1];
                    const layerDiff = h1 - h0;
                    if (layerDiff <= EPSILON) continue;
                    const ratio = (this.baseHeight(h1, state) - this.baseHeight(h0, state)) / layerDiff;
                    if (ratio <= 1.15) continue;
                    const za = this.heightToZ(h0);
                    const zb = this.heightToZ(h1);
                    gapSegs.push({
                        p0: { x: axisX + tickSpan * 0.25, y: axisY, z: za },
                        p1: { x: axisX + tickSpan * 0.25, y: axisY, z: zb },
                    });
                }
                const gapObj = createInstancedCylinderObject(
                    THREE,
                    gapSegs,
                    0.0009,
                    { color: theme.mentalHint, roughness: 0.56, metalness: 0.04, transparent: true, opacity: 0.80, depthWrite: false },
                    "layer_bracket",
                    { radialSegments: 6 },
                );
                if (gapObj) {
                    this.cues.add(gapObj);
                    this.axisObjects.push(gapObj);
                }
            }
            let lastLabelZ = -Infinity;
            const zTop = axisHeights.length ? this.heightToZ(axisHeights.at(-1)) : z1;
            const minLabelGapZ = labelScaleY * 0.65;
            const normalTickSegs = [];
            const focusTickSegs = [];
            if (!simpleBracket) {
                axisHeights.forEach((height, idx) => {
                    const z = this.heightToZ(height);
                    const isFoc = focusHeights.has(height);
                    const tSeg = {
                        p0: { x: axisX - tickSpan, y: axisY, z },
                        p1: { x: axisX + tickSpan * 0.5, y: axisY, z },
                    };
                    if (isFoc) focusTickSegs.push(tSeg);
                    else normalTickSegs.push(tSeg);
                    const isFirst = idx === 0;
                    const isLast = idx === axisHeights.length - 1;
                    const tooCloseToLast = !isLast && (
                        (axisHeights.length - 1 - idx) < Math.max(1, labelStride * 0.55)
                        || (zTop - z) < minLabelGapZ
                    );
                    const tooCloseToPrev = !isFirst && !isLast && (z - lastLabelZ) < minLabelGapZ;
                    if (showCueLabels && (isFirst || isLast || (idx % labelStride === 0 && !tooCloseToLast && !tooCloseToPrev))) {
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
                        lastLabelZ = z;
                    }
                });
                const normalTickObj = createInstancedCylinderObject(
                    THREE,
                    normalTickSegs,
                    0.00058,
                    { color: theme.cueAxis, roughness: 0.72, metalness: 0.02, transparent: true, opacity: 0.55, depthWrite: false },
                    "layer_bracket",
                    { radialSegments: 6 },
                );
                if (normalTickObj) {
                    this.cues.add(normalTickObj);
                    this.axisObjects.push(normalTickObj);
                }
                const focusTickObj = createInstancedCylinderObject(
                    THREE,
                    focusTickSegs,
                    0.00086,
                    { color: theme.pillar, roughness: 0.52, metalness: 0.04, transparent: true, opacity: 0.90, depthWrite: false },
                    "layer_bracket",
                    { radialSegments: 6 },
                );
                if (focusTickObj) {
                    this.cues.add(focusTickObj);
                    this.axisObjects.push(focusTickObj);
                }
            }

            // Focus span bracket along the Z-axis (low-gloss MeshStandardMaterial).
            if (node && focusHeights.size) {
                const sortedF = Array.from(focusHeights).sort((a, b) => a - b);
                const minF = sortedF[0];
                const maxF = sortedF.at(-1);
                const fz0 = this.heightToZ(minF);
                const fz1 = this.heightToZ(maxF);
                const by = axisY;
                const bracketMat = makeStandardMaterial(THREE, {
                    color: theme.pillar,
                    emissive: theme.pillar,
                    emissiveIntensity: 0.14,
                    roughness: 0.50,
                    metalness: 0.05,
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
                const hookSegs = hookHeights.map((hz) => ({ p0: { x: axisX, y: by, z: hz }, p1: { x: bx, y: by, z: hz } }));
                const hookObj = createInstancedCylinderObject(
                    THREE,
                    hookSegs,
                    barRadius * 0.85,
                    { color: theme.pillar, emissive: theme.pillar, emissiveIntensity: 0.14, roughness: 0.50, metalness: 0.05, transparent: true, opacity: 0.96, depthWrite: false },
                    "layer_bracket",
                    { radialSegments: 8 },
                );
                if (hookObj) {
                    this.cues.add(hookObj);
                    this.axisObjects.push(hookObj);
                }
                if (showCueLabels) {
                    const spanVal = maxF - minF;
                    const physSpanVal = this.baseHeight(maxF, state) - this.baseHeight(minF, state);
                    const physSpanText = adaptiveMode && Math.abs(physSpanVal - spanVal) > 0.01 ? fmt(physSpanVal) : "";
                    const spanText = t().spanLabel(fmt(minF), fmt(maxF), fmt(spanVal), state.expand, physSpanText);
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
                    // Place span badge cleanly above and inward from the top hook so it clears both Z-axis labels and upper frames.
                    const topPadZ = Math.max(0.088, (fz1 - fz0) * 0.21, state.step * 1.9);
                    const inwardShift = spanScaleX * 0.38;
                    spanSprite.position.set(bx + inwardShift, by - inwardShift, fz1 + topPadZ);
                    this.cues.add(spanSprite);
                    this.axisObjects.push(spanSprite);
                }
            }
        }

        // 5. Drop guide(s) from z=0 to selected vertex contact(s) (dashed InstancedMesh cylinders).
        if (node) {
            const occupied = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
            const visOcc = occupied.filter((h) => this.visible(h));
            const bottom = visOcc.length ? visOcc[0] : Math.max(occupied[0] ?? 0, state.low);
            const [bx, by] = this.xyAtHeight(node, bottom);
            const footRing = makeMesh(THREE, new THREE.RingGeometry(0.0022, 0.0048, 20), theme.cueDrop, 0.62, false, "footprint");
            footRing.position.set(bx, by, -0.0008);
            this.cues.add(footRing);
            this.footprintObjects.push(footRing);
            const bottomZ = this.heightToZ(bottom);
            if (bottomZ > EPSILON) {
                const dropDashes = subdivideDashedSegments({ x: bx, y: by, z: -0.0006 }, { x: bx, y: by, z: bottomZ }, 0.011, 0.007);
                const dropLine = createInstancedCylinderObject(
                    THREE,
                    dropDashes,
                    0.00072,
                    { color: theme.cueDrop, roughness: 0.60, metalness: 0.04, transparent: true, opacity: 0.48, depthWrite: false },
                    "footprint",
                    { radialSegments: 6 },
                );
                if (dropLine) {
                    this.cues.add(dropLine);
                    this.footprintObjects.push(dropLine);
                }
            }
            // Faint on-demand vertical drop guides for displaced layers when per-layer XY coords exist.
            const [baseX, baseY] = this.xy(node);
            const seenDropXY = [[bx, by]];
            const subDropDashes = [];
            const floorLinkDashes = [];
            for (const h of visOcc) {
                const [hx, hy] = this.xyAtHeight(node, h);
                if (seenDropXY.some(([sx, sy]) => Math.hypot(hx - sx, hy - sy) <= 1e-5)) continue;
                seenDropXY.push([hx, hy]);
                const hz = this.heightToZ(h);
                const subFoot = makeMesh(THREE, new THREE.RingGeometry(0.0014, 0.0032, 16), theme.obliquePillar, 0.40, false, "footprint");
                subFoot.position.set(hx, hy, -0.0008);
                this.cues.add(subFoot);
                this.footprintObjects.push(subFoot);
                if (hz > EPSILON) {
                    subDropDashes.push(...subdivideDashedSegments({ x: hx, y: hy, z: -0.0006 }, { x: hx, y: hy, z: hz }, 0.010, 0.007));
                }
                if (Math.hypot(hx - baseX, hy - baseY) > 1e-5) {
                    floorLinkDashes.push(...subdivideDashedSegments({ x: baseX, y: baseY, z: -0.0007 }, { x: hx, y: hy, z: -0.0007 }, 0.010, 0.007));
                }
            }
            if (subDropDashes.length) {
                const subDropObj = createInstancedCylinderObject(
                    THREE,
                    subDropDashes,
                    0.00058,
                    { color: theme.obliquePillar, roughness: 0.62, metalness: 0.04, transparent: true, opacity: 0.34, depthWrite: false },
                    "footprint",
                    { radialSegments: 6 },
                );
                if (subDropObj) {
                    this.cues.add(subDropObj);
                    this.footprintObjects.push(subDropObj);
                }
            }
            if (floorLinkDashes.length) {
                const floorLinkObj = createInstancedCylinderObject(
                    THREE,
                    floorLinkDashes,
                    0.00058,
                    { color: theme.obliquePillar, roughness: 0.62, metalness: 0.04, transparent: true, opacity: 0.32, depthWrite: false },
                    "footprint",
                    { radialSegments: 6 },
                );
                if (floorLinkObj) {
                    this.cues.add(floorLinkObj);
                    this.footprintObjects.push(floorLinkObj);
                }
            }
        }

        // 6. Optional bounded XY displacement ghost vectors on z=0 floor.
        this.buildDisplacementGhosts(state, theme);
    }

    buildVerticalCylinderSegments(x, y, bottom, top, radius, matOptsOrFactory, role, targetArray, openEnded = false) {
        if (top - bottom <= EPSILON) return;
        const breaks = [bottom];
        for (const h of this.sortedHeights) {
            if (h > bottom + EPSILON && h < top - EPSILON) breaks.push(h);
        }
        breaks.push(top);
        const resolveOpts = () => (typeof matOptsOrFactory === "function" ? matOptsOrFactory() : matOptsOrFactory);
        for (let i = 0; i < breaks.length - 1; i++) {
            const lowerH = breaks[i];
            const upperH = breaks[i + 1];
            const zLow = this.heightToZ(lowerH);
            const zHigh = this.heightToZ(upperH);
            if (zHigh - zLow <= EPSILON) continue;
            const rawOpts = resolveOpts();
            const matOpts = rawOpts && typeof rawOpts === "object" && !rawOpts.isMaterial
                ? rawOpts
                : {
                    color: rawOpts?.color ?? 0x64748b,
                    roughness: rawOpts?.roughness ?? 0.52,
                    metalness: rawOpts?.metalness ?? 0.05,
                    transparent: rawOpts?.transparent ?? true,
                    opacity: rawOpts?.opacity ?? 0.8,
                    depthWrite: rawOpts?.depthWrite ?? false,
                };
            const seg = createInstancedCylinderObject(
                this.THREE,
                [{ p0: { x, y, z: zLow }, p1: { x, y, z: zHigh } }],
                radius,
                matOpts,
                role,
                { radialSegments: 12, openEnded, userData: { lowerHeight: lowerH, upperHeight: upperH } },
            );
            if (seg) {
                this.highlight.add(seg);
                targetArray.push(seg);
            }
        }
    }

    buildObliqueCylinderSegments(node, occHeights, sliceLow, sliceHigh, radius, matOptsOrFactory, role, targetArray, openEnded = false, extraOpts = {}) {
        if (!Array.isArray(occHeights) || occHeights.length < 2) return;
        const buckets = new Map();
        const resolveMatOpts = (isOblique) => {
            if (typeof extraOpts.matOptsFor === "function") return extraOpts.matOptsFor(isOblique);
            if (typeof matOptsOrFactory === "function") {
                const res = matOptsOrFactory(isOblique);
                if (res && typeof res === "object" && !res.isMaterial && typeof res.dispose !== "function") return res;
                return {
                    color: res?.color ?? 0x1d4ed8,
                    emissive: res?.emissive,
                    emissiveIntensity: res?.emissiveIntensity,
                    roughness: res?.roughness ?? 0.45,
                    metalness: res?.metalness ?? 0.08,
                    transparent: res?.transparent ?? true,
                    opacity: res?.opacity ?? 0.9,
                    side: res?.side,
                    depthWrite: res?.depthWrite ?? false,
                };
            }
            return matOptsOrFactory;
        };
        for (let r = 0; r < occHeights.length - 1; r++) {
            const hA = occHeights[r];
            const hB = occHeights[r + 1];
            if (hB - hA <= EPSILON) continue;
            const clipLo = Math.max(hA, sliceLow);
            const clipHi = Math.min(hB, sliceHigh);
            if (clipHi - clipLo <= EPSILON) continue;

            const [xA, yA] = this.xyAtHeight(node, hA);
            const [xB, yB] = this.xyAtHeight(node, hB);
            const zA = this.heightToZ(hA);
            const zB = this.heightToZ(hB);
            const dzTot = zB - zA;
            if (dzTot <= EPSILON) continue;
            const isOblique = this.segmentTiltDeg(node, hA, hB, this.state) > OBLIQUE_TILT_THRESHOLD_DEG;
            if (extraOpts.filterOblique !== undefined && isOblique !== extraOpts.filterOblique) continue;
            const interpPt = (h) => {
                const z = this.heightToZ(h);
                const frac = Math.min(1, Math.max(0, (z - zA) / dzTot));
                return { x: xA + (xB - xA) * frac, y: yA + (yB - yA) * frac, z };
            };

            const breaks = [clipLo];
            for (const h of this.sortedHeights) {
                if (h > clipLo + EPSILON && h < clipHi - EPSILON) breaks.push(h);
            }
            breaks.push(clipHi);

            for (let i = 0; i < breaks.length - 1; i++) {
                const lowerH = breaks[i];
                const upperH = breaks[i + 1];
                const p0 = interpPt(lowerH);
                const p1 = interpPt(upperH);
                if (Math.hypot(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z) <= EPSILON) continue;
                const key = String(lowerH) + "|" + String(upperH) + "|" + String(isOblique);
                let bucket = buckets.get(key);
                if (!bucket) {
                    bucket = { lowerH, upperH, isOblique, segs: [] };
                    buckets.set(key, bucket);
                }
                bucket.segs.push({ p0, p1 });
            }
        }
        for (const { lowerH, upperH, isOblique, segs } of buckets.values()) {
            const seg = createInstancedCylinderObject(
                this.THREE,
                segs,
                radius,
                resolveMatOpts(isOblique),
                role,
                {
                    radialSegments: extraOpts.radialSegments ?? 14,
                    openEnded,
                    unlit: Boolean(extraOpts.unlit),
                    userData: {
                        lowerHeight: lowerH,
                        upperHeight: upperH,
                        isOblique,
                        isHalo: Boolean(extraOpts.isHalo),
                        ...(extraOpts.userData ?? {}),
                    },
                },
            );
            if (seg) {
                this.highlight.add(seg);
                targetArray.push(seg);
            }
        }
    }

    isNarrowZSliceBand(sliceBounds) {
        if (!this.data || !sliceBounds) return false;
        if (!(this.data.maxHeight > EPSILON)) return false;
        const narrowed = sliceBounds.low > EPSILON || sliceBounds.high < this.data.maxHeight - EPSILON;
        return narrowed && (sliceBounds.high - sliceBounds.low <= 5 + EPSILON);
    }

    buildSharedVertexPillars(state, theme, sliceBounds, selectedNode = null, excludeParam = null, style = "fill") {
        this.sharedPillarSegments = [];
        this.sharedPillarCount = 0;
        if (!this.data || !sliceBounds) return;
        const { low: sLow, high: sHigh } = sliceBounds;
        const excludeSet = excludeParam instanceof Set ? excludeParam : null;
        const excludeIntervals = excludeParam instanceof Map ? excludeParam : null;
        const vertInSpans = [];
        const obqInSpans = [];
        const vertGhostSpans = [];
        const obqGhostSpans = [];
        const activeSharedNodes = new Set();

        for (const node of this.data.nodes.values()) {
            if (selectedNode && node === selectedNode) continue;
            if (excludeSet && excludeSet.has(node)) continue;
            const nodeExcludes = excludeIntervals?.get(node) ?? null;
            const occ = this.nodeHeightsMap?.get(node)
                ?? Array.from(new Set(node.edges.map((e) => e.height))).sort((a, b) => a - b);
            if (occ.length < 2) continue;

            for (let r = 0; r < occ.length - 1; r++) {
                const hA = occ[r];
                const hB = occ[r + 1];
                if (hB - hA <= EPSILON) continue;
                const [xA, yA] = this.xyAtHeight(node, hA);
                const [xB, yB] = this.xyAtHeight(node, hB);
                const zA = this.heightToZ(hA);
                const zB = this.heightToZ(hB);
                if (zB - zA <= EPSILON) continue;
                const tiltDeg = this.segmentTiltDeg(node, hA, hB, state);
                const isOblique = tiltDeg > OBLIQUE_TILT_THRESHOLD_DEG;
                const segRec = { xA, yA, zA, xB, yB, zB, hA, hB, isOblique };

                const inLo = Math.max(hA, sLow);
                const inHi = Math.min(hB, sHigh);
                if (inHi - inLo > EPSILON) {
                    const remaining = subtractIntervals(inLo, inHi, nodeExcludes);
                    for (const part of remaining) {
                        activeSharedNodes.add(node);
                        const target = isOblique ? obqInSpans : vertInSpans;
                        target.push({ ...segRec, lo: part.lo, hi: part.hi });
                    }
                }

                if (state.zghost) {
                    const gTarget = isOblique ? obqGhostSpans : vertGhostSpans;
                    if (hA < sLow - EPSILON) {
                        const gHi = Math.min(hB, sLow);
                        for (const part of subtractIntervals(hA, gHi, nodeExcludes)) {
                            gTarget.push({ ...segRec, lo: part.lo, hi: part.hi });
                        }
                    }
                    if (hB > sHigh + EPSILON) {
                        const gLo = Math.max(hA, sHigh);
                        for (const part of subtractIntervals(gLo, hB, nodeExcludes)) {
                            gTarget.push({ ...segRec, lo: part.lo, hi: part.hi });
                        }
                    }
                }
            }
        }

        this.sharedPillarCount = activeSharedNodes.size;
        const isSelectedContext = Boolean(selectedNode);
        const isFocusOnly = isSelectedContext && style === "focus";
        const ghostMul = state.ghost && this.heroNodes?.length && !isSelectedContext ? 0.40 : 1;
        const ctxMul = ghostMul * (Number.isFinite(state.ctxPillarScale) ? Math.max(0, state.ctxPillarScale) : 1);
        const hubScale = state.framing === "core" && this.bounds.core ? Math.max(0.42, this.bounds.core.scale) : 1;
        const vertRadius = 0.00088 * hubScale;
        const obqRadius = 0.00142 * hubScale;

        const emitBuckets = (spans, colorHex, opacity, role, isGhost, isOblique, radius, addHalo = false) => {
            if (!spans.length) return;
            const buckets = new Map();
            for (const { xA, yA, zA, xB, yB, zB, lo, hi } of spans) {
                const dzTot = zB - zA;
                if (dzTot <= EPSILON) continue;
                const interpXY = (z) => {
                    const frac = Math.min(1, Math.max(0, (z - zA) / dzTot));
                    return [xA + (xB - xA) * frac, yA + (yB - yA) * frac];
                };
                const breaks = [lo];
                for (const h of this.sortedHeights) {
                    if (h > lo + EPSILON && h < hi - EPSILON) breaks.push(h);
                }
                breaks.push(hi);
                for (let i = 0; i < breaks.length - 1; i++) {
                    const lowerH = breaks[i];
                    const upperH = breaks[i + 1];
                    const zLow = this.heightToZ(lowerH);
                    const zHigh = this.heightToZ(upperH);
                    if (zHigh - zLow <= EPSILON) continue;
                    const [px0, py0] = interpXY(zLow);
                    const [px1, py1] = interpXY(zHigh);
                    const key = String(lowerH) + "|" + String(upperH);
                    let bucket = buckets.get(key);
                    if (!bucket) {
                        bucket = { lowerH, upperH, segs: [] };
                        buckets.set(key, bucket);
                    }
                    bucket.segs.push({ p0: { x: px0, y: py0, z: zLow }, p1: { x: px1, y: py1, z: zHigh } });
                }
            }
            for (const { lowerH, upperH, segs } of buckets.values()) {
                if (!segs.length) continue;
                if (addHalo) {
                    const haloObj = createInstancedCylinderObject(
                        this.THREE,
                        segs,
                        radius * 1.68,
                        {
                            color: theme.haloWhite,
                            transparent: true,
                            opacity: isSelectedContext ? 0.42 : 0.78,
                            side: this.THREE.BackSide ?? this.THREE.DoubleSide,
                            depthTest: true,
                            depthWrite: false,
                        },
                        "pillar_shared_halo",
                        {
                            radialSegments: 8,
                            openEnded: true,
                            unlit: true,
                            userData: {
                                lowerHeight: lowerH,
                                upperHeight: upperH,
                                isGhost: false,
                                isOblique: true,
                                isHalo: true,
                                isSharedPillar: true,
                            },
                        },
                    );
                    if (haloObj) {
                        this.highlight.add(haloObj);
                        this.sharedPillarSegments.push(haloObj);
                    }
                }
                const segObj = createInstancedCylinderObject(
                    this.THREE,
                    segs,
                    radius,
                    {
                        color: colorHex,
                        emissive: isOblique && !isGhost ? colorHex : undefined,
                        emissiveIntensity: isOblique && !isGhost ? 0.14 : undefined,
                        roughness: isOblique ? 0.44 : 0.62,
                        metalness: isOblique ? 0.08 : 0.02,
                        transparent: true,
                        opacity,
                        depthTest: true,
                        depthWrite: false,
                    },
                    role,
                    {
                        radialSegments: isOblique ? 10 : 8,
                        userData: {
                            lowerHeight: lowerH,
                            upperHeight: upperH,
                            isGhost,
                            isOblique,
                            isHalo: false,
                            isSharedPillar: true,
                        },
                    },
                );
                if (segObj) {
                    this.highlight.add(segObj);
                    this.sharedPillarSegments.push(segObj);
                }
            }
        };

        const inOpacity = computeSharedPillarOpacity(activeSharedNodes.size, isSelectedContext, false, isFocusOnly)
            * ctxMul;
        // Subtractive aesthetics: any tilted background segments stay thin, pale blue-slate, halo-free.
        // Only hero bundles (buildHeroChains) or the selected Focus chain receive reserved royal blue + white halo.
        const baseIn = ctxMul > 0 ? inOpacity / ctxMul : 0;
        const obqOpacity = (isSelectedContext
            ? Math.max(0.18, Math.min(0.30, baseIn * 1.4))
            : Math.max(0.30, Math.min(0.42, baseIn * 1.15))) * ctxMul;
        emitBuckets(vertInSpans, theme.hubPillar, inOpacity, "pillar_shared", false, false, vertRadius, false);
        emitBuckets(obqInSpans, theme.obliquePillarSoft ?? theme.obliquePillar, obqOpacity, "pillar_shared_tilted", false, true, obqRadius * 0.74, false);
        if (vertGhostSpans.length || obqGhostSpans.length) {
            const ghostOpacity = computeSharedPillarOpacity(
                vertGhostSpans.length + obqGhostSpans.length,
                isSelectedContext,
                true,
                isFocusOnly,
            );
            emitBuckets(vertGhostSpans, theme.hubPillar, ghostOpacity, "pillar_shared_ghost", true, false, vertRadius * 0.85, false);
            emitBuckets(obqGhostSpans, theme.obliquePillar, ghostOpacity, "pillar_shared_ghost", true, true, obqRadius * 0.85, false);
        }
    }

    buildZSlicePillars(state, theme, sliceBounds) {
        if (!this.data || !sliceBounds) return;
        const { low: sLow, high: sHigh } = sliceBounds;
        const hubScale = state.framing === "core" && this.bounds.core ? Math.max(0.42, this.bounds.core.scale) : 1;
        const radius = 0.0012 * hubScale;
        for (const node of this.data.nodes.values()) {
            const occ = this.nodeHeightsMap?.get(node)
                ?? Array.from(new Set(node.edges.map((e) => e.height))).sort((a, b) => a - b);
            if (occ.length < 2) continue;
            if (occ.at(-1) < sLow - EPSILON || occ[0] > sHigh + EPSILON) continue;
            this.buildObliqueCylinderSegments(
                node,
                occ,
                sLow,
                sHigh,
                radius,
                (isOblique) => ({
                    color: isOblique ? theme.obliquePillar : theme.hubPillar,
                    emissive: isOblique ? theme.obliquePillar : undefined,
                    emissiveIntensity: isOblique ? 0.14 : undefined,
                    roughness: isOblique ? 0.44 : 0.56,
                    metalness: isOblique ? 0.08 : 0.02,
                    transparent: true,
                    opacity: isOblique ? 0.68 : 0.34,
                    depthWrite: false,
                }),
                "pillar_slice",
                this.subPillarSegments,
            );
        }
    }

    buildTopHubPillars(state, theme) {
        if (!state.hubPillars || !this.data) return;
        const sliceBounds = this.activeSliceBounds();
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
        const hubRadius = 0.0018 * hubScale;
        for (const { node, occ } of topHubs) {
            this.buildObliqueCylinderSegments(
                node,
                occ,
                sliceBounds.low,
                sliceBounds.high,
                hubRadius * 1.55,
                {
                    color: theme.haloWhite,
                    transparent: true,
                    opacity: 0.72,
                    side: this.THREE.BackSide ?? this.THREE.DoubleSide,
                    depthWrite: false,
                },
                "pillar_sub_halo",
                this.subPillarSegments,
                true,
                { filterOblique: true, unlit: true, isHalo: true, radialSegments: 10 },
            );
            this.buildObliqueCylinderSegments(
                node,
                occ,
                sliceBounds.low,
                sliceBounds.high,
                hubRadius,
                (isOblique) => ({
                    color: isOblique ? theme.obliquePillar : theme.pillarSub,
                    emissive: isOblique ? theme.obliquePillar : undefined,
                    emissiveIntensity: isOblique ? 0.14 : undefined,
                    roughness: 0.45,
                    metalness: 0.06,
                    transparent: true,
                    opacity: isOblique ? 0.76 : 0.44,
                    depthWrite: false,
                }),
                "pillar_sub",
                this.subPillarSegments,
            );
            for (const h of occ) {
                const [rx, ry] = this.xyAtHeight(node, h);
                const isObqNode = this.computeNodeObliqueStats(node, 0, state)?.obliqueSegmentCount > 0;
                const ring = makeMesh(
                    this.THREE,
                    new this.THREE.RingGeometry(0.0016 * hubScale, 0.0034 * hubScale, 16),
                    isObqNode ? theme.obliquePillar : theme.pillarSub,
                    isObqNode ? 0.62 : 0.42,
                    false,
                    "socket",
                );
                ring.position.set(rx, ry, this.heightToZ(h));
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
        const activeColorMode = (state.colorMode === "mono_blue" || state.colorMode === "cool_wcag")
            ? state.colorMode
            : "layer_multi";
        const isLayerMulti = activeColorMode === "layer_multi";
        const isCoolWcag = activeColorMode === "cool_wcag";
        const L = t();
        const degLegend = this.element.querySelector(".degree-legend");
        const swatchRow = this.element.querySelector(".swatch-row");
        if (degLegend) degLegend.hidden = Boolean(node);
        if (swatchRow) swatchRow.hidden = !node;
        const gradBar = this.element.querySelector(".gradient");
        if (typeof gradBar?.setAttribute === "function") {
            gradBar.setAttribute("data-color-mode", activeColorMode);
        }
        const focusSwatch = this.element.querySelector(".swatch-line");
        if (typeof focusSwatch?.setAttribute === "function") {
            focusSwatch.setAttribute("data-color-mode", activeColorMode);
        }
        const degTitle = this.element.querySelector(".legend-degree-title");
        if (degTitle) degTitle.textContent = isCoolWcag ? L.legendCoolWcagTitle : (isLayerMulti ? L.legendLayerMultiTitle : L.legendDegreeTitle);
        const degScale = this.element.querySelector(".legend-degree-scale");
        if (degScale) degScale.textContent = isCoolWcag ? L.legendCoolWcagScale : (isLayerMulti ? L.legendLayerMultiScale : L.legendDegreeScale);
        const focusLegend = this.element.querySelector(".legend-focus");
        if (focusLegend) focusLegend.textContent = isCoolWcag ? L.legendFocusCoolWcag : (isLayerMulti ? L.legendFocusLayerMulti : L.legendFocus);
        const dispLegendItem = this.element.querySelector(".swatch-disp-item");
        if (dispLegendItem) dispLegendItem.hidden = !(state.dispGhost && this.data.hasDisplacements);
        const style = this.styleMode || "fill";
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

        // Detect exact 3D line-plane piercing intersections along the selected vertex's pillar.
        const piercedHits = new Map();
        let allPiercingCount = 0;
        if (node) {
            const occHeights = Array.from(new Set(node.edges.map((e) => e.height))).sort((a, b) => a - b);
            const countedEntries = new Set();
            // Strict 3D piercing: segment (hA, hB) intersecting intermediate non-member polygon plane z_f.
            for (let r = 0; r < occHeights.length - 1; r++) {
                const hA = occHeights[r];
                const hB = occHeights[r + 1];
                if (hB - hA <= EPSILON) continue;
                const [xA, yA] = this.xyAtHeight(node, hA);
                const [xB, yB] = this.xyAtHeight(node, hB);
                const zA = this.heightToZ(hA);
                const zB = this.heightToZ(hB);
                const dzTot = zB - zA;
                if (dzTot <= EPSILON) continue;
                for (const entry of this.entries) {
                    const edge = entry.edge;
                    if (selectedEdges.has(edge) || entry.kind !== "polygon") continue;
                    if (!(edge.height > hA + EPSILON && edge.height < hB - EPSILON)) continue;
                    const zF = this.heightToZ(edge.height);
                    const frac = (zF - zA) / dzTot;
                    const ix = xA + (xB - xA) * frac;
                    const iy = yA + (yB - yA) * frac;
                    if (pointStrictlyInRing(ix, iy, entry.rawRing || entry.ring)) {
                        countedEntries.add(entry);
                        if (state.pierce && this.visible(edge.height) && !piercedHits.has(entry)) {
                            piercedHits.set(entry, { entry, x: ix, y: iy, height: edge.height, kind: "strict" });
                        }
                    }
                }
            }
            // Boundary 3D piercing: endpoint on layer h_k strictly inside a non-member polygon on layer h_k.
            for (const hK of occHeights) {
                const [bx, by] = this.xyAtHeight(node, hK);
                for (const entry of this.entries) {
                    const edge = entry.edge;
                    if (selectedEdges.has(edge) || entry.kind !== "polygon") continue;
                    if (Math.abs(edge.height - hK) > EPSILON) continue;
                    if (pointStrictlyInRing(bx, by, entry.rawRing || entry.ring)) {
                        countedEntries.add(entry);
                        if (state.pierce && this.visible(edge.height) && !piercedHits.has(entry)) {
                            piercedHits.set(entry, { entry, x: bx, y: by, height: edge.height, kind: "boundary" });
                        }
                    }
                }
            }
            allPiercingCount = countedEntries.size;
            this.selectedObliqueStats = this.computeNodeObliqueStats(node, allPiercingCount, state);
        } else {
            this.selectedObliqueStats = null;
        }
        const piercedEntries = new Set(piercedHits.keys());

        // Polygon color assignment: mono_blue, layer_multi, or cool_wcag (physical-height monotonic cool ramp).
        const focusFillColor = new this.THREE.Color(theme.focusFill);
        const focusOutlineColor = new this.THREE.Color(theme.focusOutline);
        const polygonFillColor = new this.THREE.Color(theme.polygonFill);
        const polygonOutlineColor = new this.THREE.Color(theme.polygonOutline);
        const sliceBounds = this.activeSliceBounds();
        const themeKey = state.theme === "dark" ? "dark" : "light";
        const physMaxHeight = this.baseHeight(this.data.maxHeight, state);
        const useFocusCategory = Boolean(node) && state.focusColor === "category";
        const focusGroupMap = state.focusGroupMap instanceof Map ? state.focusGroupMap : null;
        const edgeLayerColors = (edge) => {
            if (useFocusCategory && selectedEdges.has(edge)) {
                const { fill, outline, fillScale, edgeScale } = sampleFocusCategoryColor(edge, focusGroupMap, themeKey, state.focusSat ?? 1.0);
                const fillCol = new this.THREE.Color(fill);
                const outCol = new this.THREE.Color(outline);
                return {
                    idleFill: fillCol,
                    idleOutline: outCol,
                    focusFill: fillCol,
                    focusOutline: outCol,
                    fillScale,
                    edgeScale,
                };
            }
            if (!isLayerMulti && !isCoolWcag) {
                return {
                    idleFill: polygonFillColor,
                    idleOutline: polygonOutlineColor,
                    focusFill: focusFillColor,
                    focusOutline: focusOutlineColor,
                    fillScale: 1.0,
                    edgeScale: 1.0,
                };
            }
            const tNorm = isCoolWcag
                ? layerColorNormalizedT(this.baseHeight(edge.height, state), physMaxHeight, sliceBounds)
                : layerColorNormalizedT(edge.height, this.data.maxHeight, sliceBounds);
            const { fill, outline, fillScale, edgeScale } = isCoolWcag
                ? sampleCoolWcagColor(tNorm, themeKey)
                : sampleLayerMultiColor(tNorm, themeKey);
            const fillCol = new this.THREE.Color(fill);
            const outCol = new this.THREE.Color(outline);
            return {
                idleFill: fillCol,
                idleOutline: outCol,
                focusFill: fillCol,
                focusOutline: outCol,
                fillScale,
                edgeScale,
            };
        };
        const focusColors = new Map();
        if (node) {
            const sortedIncident = Array.from(selectedEdges).sort(compareIncidentEdges);
            for (const edge of sortedIncident) {
                const { focusOutline } = edgeLayerColors(edge);
                focusColors.set(edge, focusOutline.clone());
            }
        }
        this.focusColors = focusColors;

        // Rebuild (layer, state) batched vertex-colored BufferGeometries only when state key changes;
        // spacing-only drags update layerGroup.position.z in O(K) without re-uploading any polygon buffers.
        const contextColor = new this.THREE.Color(theme.context);
        const contextFillColor = new this.THREE.Color(theme.contextFill);
        const pierceEdgeColor = new this.THREE.Color(theme.pierceEdge);
        const studioHeroes = !node ? this.resolveHeroNodes(state.hero, state.heroCount) : [];
        this.heroNodes = studioHeroes;
        const studioGhost = Boolean(state.ghost && studioHeroes.length);
        const heroEdges = new Set();
        if (studioGhost) {
            for (const h of studioHeroes) for (const e of h.edges) heroEdges.add(e);
        }

        const batchKey = [
            themeKey,
            activeColorMode,
            style,
            node ? String(node.id) : "",
            useFocusCategory ? "fcat" : "fdef",
            state.focusAlpha ?? "def",
            state.focusSat ?? 1.0,
            state.highlightEdgeSet?.size ? Array.from(state.highlightEdgeSet).sort().join(",") : "",
            state.cageMode ?? "full",
            state.bracketStyle ?? "full",
            state.ctxPillarScale ?? 1,
            sliceBounds.low,
            sliceBounds.high,
            state.zghost ? 1 : 0,
            state.opaque ? 1 : 0,
            studioGhost ? studioHeroes.map((h) => h.id).join(",") : "",
            state.pierce ? 1 : 0,
            this.effectiveZSpacingMode(state),
            this.data.hasObliqueCoords ? (state.expand ?? 1.0) : 1.0,
        ].join("|");

        let visibleEdgeCount = 0;
        const visibleLevels = new Set();
        const inRangeVisibleEdges = new Set();
        for (const entry of this.entries) {
            const { edge } = entry;
            const inRange = this.visible(edge.height);
            const isFocus = selectedEdges.has(edge);
            const isOneHop = oneHopContext.has(edge);
            const isPierced = piercedEntries.has(entry);
            const inRangeVisible = inRange && (!node || !focusMode || isFocus || isOneHop || isPierced);
            if (inRangeVisible) {
                visibleEdgeCount++;
                visibleLevels.add(edge.height);
                inRangeVisibleEdges.add(edge);
            }
        }
        this.lastSelectedEdges = selectedEdges;
        this.lastInRangeVisibleEdges = inRangeVisibleEdges;
        this.lastFocusNeighbors = oneHop ? oneHop.neighborVertices : null;

        if (batchKey !== this.lastBatchKey) {
            release(this.focusGroup);
            for (const lg of this.layerGroups) {
                this.disposeLayerBatchMeshes(lg);
            }
            const layerBuckets = new Map();
            const getBucket = (rank, stateBucket, part) => {
                const key = rank + "|" + stateBucket + "|" + part;
                let bucket = layerBuckets.get(key);
                if (!bucket) {
                    bucket = { rank, stateBucket, part, items: [], opacity: 0.3 };
                    layerBuckets.set(key, bucket);
                }
                return bucket;
            };

            const computeBucketOpacity = (stateBucket, part, colors) => {
                const isFill = part === "fill";
                if (stateBucket === "ghost") return isFill ? 0.03 : 0.05;
                if (stateBucket === "pierced") return isFill ? 0.14 : 0.58;
                if (stateBucket === "context") {
                    if (state.cageMode === "none" && state.ctxPillarScale === 0) {
                        return isFill ? 0.0 : 0.025;
                    }
                    if (state.cageMode === "minimal" || state.cageMode === "none") {
                        return isFill ? 0.025 : 0.085;
                    }
                    if (focusMode) {
                        return state.zghost ? (isFill ? 0.08 : 0.24) : (isFill ? 0.045 : 0.17);
                    }
                    if (outlineMode) return isFill ? 0.015 : 0.12;
                    return state.zghost ? (isFill ? 0.10 : 0.22) : (isFill ? 0.05 : 0.13);
                }
                let baseAlpha;
                if (state.zghost) {
                    if (outlineMode) baseAlpha = isFill ? 0.06 : 0.86;
                    else if (state.opaque) baseAlpha = isFill ? 0.88 : 0.94;
                    else baseAlpha = isFill ? 0.42 : 0.92;
                } else if (outlineMode) {
                    baseAlpha = isFill ? 0.04 : 0.72;
                } else if (state.opaque) {
                    baseAlpha = isFill ? 0.78 : 0.92;
                } else {
                    baseAlpha = isFill ? (isLayerMulti || isCoolWcag ? 0.29 : 0.20) : 0.88;
                }
                let alpha = baseAlpha;
                if (isLayerMulti && !state.opaque) {
                    const scale = isFill ? colors.fillScale : colors.edgeScale;
                    const loClamp = isFill ? (outlineMode ? 0.03 : 0.22) : 0.56;
                    const hiClamp = isFill ? (state.zghost ? 0.44 : 0.38) : 0.94;
                    alpha = Math.min(hiClamp, Math.max(loClamp, baseAlpha * scale));
                }
                if (isCoolWcag && !isFill && stateBucket !== "hero_ctx") {
                    alpha = Math.max(COOL_WCAG_MIN_EDGE_ALPHA, alpha);
                }
                if (isFill && stateBucket === "normal" && Number.isFinite(state.fillBoost) && state.fillBoost !== 1.0) {
                    alpha = Math.min(0.60, Math.max(0.10, alpha * state.fillBoost));
                }
                if (stateBucket === "hero") return Math.min(0.92, alpha * (isFill ? 1.9 : 1.15));
                if (stateBucket === "hero_ctx") return alpha * (isFill ? 0.36 : 0.30);
                return alpha;
            };

            for (const entry of this.entries) {
                const { edge, rank, fillBuf, outlineBuf } = entry;
                const inRange = this.visible(edge.height);
                const isGhost = Boolean(state.zghost && !inRange);
                const isFocus = selectedEdges.has(edge);
                const isPierced = piercedEntries.has(entry);
                const inRangeVisible = inRangeVisibleEdges.has(edge);
                const zPos = this.heightToZ(edge.height);
                const colors = edgeLayerColors(edge);

                if (node && isFocus && inRangeVisible) {
                    const hlSet = state.highlightEdgeSet;
                    const hlMode = (hlSet && hlSet.size > 0)
                        ? (hlSet.has(String(edge.id)) ? "highlight" : "dim")
                        : "none";
                    const focObjs = buildFocusGlyphs(
                        this.THREE, entry, colors.focusFill, colors.focusOutline, state.opaque, outlineMode, Boolean(state.zghost), hlMode, state.focusAlpha,
                    );
                    for (const obj of focObjs) {
                        obj.visible = true;
                        obj.position.z = zPos;
                        obj.userData.isGhost = false;
                        obj.userData.layerHeight = edge.height;
                        obj.userData.rank = rank;
                        this.focusGroup.add(obj);
                    }
                    entry.focusObjects = focObjs;
                    entry.objects = focObjs;
                    continue;
                }
                entry.focusObjects = [];
                entry.objects = [];
                if (!isGhost && !inRangeVisible) continue;

                let stateBucket = "normal";
                let fillCol = colors.idleFill;
                let outCol = colors.idleOutline;
                if (isGhost) {
                    stateBucket = "ghost";
                    fillCol = contextFillColor;
                    outCol = contextColor;
                } else if (node) {
                    if (isPierced) {
                        stateBucket = "pierced";
                        fillCol = contextFillColor;
                        outCol = pierceEdgeColor;
                    } else {
                        stateBucket = "context";
                        fillCol = contextFillColor;
                        outCol = contextColor;
                    }
                } else if (studioGhost) {
                    stateBucket = heroEdges.has(edge) ? "hero" : "hero_ctx";
                }

                if (fillBuf) {
                    const bFill = getBucket(rank, stateBucket, "fill");
                    bFill.opacity = computeBucketOpacity(stateBucket, "fill", colors);
                    bFill.items.push({ buf: fillBuf, r: fillCol.r, g: fillCol.g, b: fillCol.b });
                }
                if (outlineBuf) {
                    const bOut = getBucket(rank, stateBucket, "outline");
                    bOut.opacity = computeBucketOpacity(stateBucket, "outline", colors);
                    bOut.items.push({ buf: outlineBuf, r: outCol.r, g: outCol.g, b: outCol.b });
                }
            }

            for (const bucket of layerBuckets.values()) {
                const lg = this.layerGroupByRank.get(bucket.rank);
                if (!lg || !bucket.items.length) continue;
                const mergedGeom = mergeColorizedBuffers(this.THREE, bucket.items);
                if (!mergedGeom) continue;
                const sharedMat = this.getSharedBatchMaterial(bucket.part, bucket.opacity, false);
                const mesh = new this.THREE.Mesh(mergedGeom, sharedMat);
                mesh.userData = {
                    role: bucket.part === "fill" ? "face_fill" : "face_outline",
                    facePart: bucket.part,
                    stateBucket: bucket.stateBucket,
                    rank: bucket.rank,
                    isGhost: bucket.stateBucket === "ghost",
                };
                lg.group.add(mesh);
                lg.meshes.push(mesh);
            }
            this.lastBatchKey = batchKey;
        }

        // O(K) Z-position sync for all batched layer groups + ~20-50 active focus meshes.
        this.updateLayerPositions();

        for (const { height, mesh } of this.levelPoints) {
            const inR = this.visible(height);
            const ghostPt = Boolean(state.zghost && !inR);
            mesh.visible = (inR || ghostPt) && (!node || !focusMode || ghostPt);
            mesh.position.z = 0;
            mesh.userData.isGhost = ghostPt;
            mesh.material.color.set(ghostPt || node || studioGhost ? theme.pointDim : theme.pointIdle);
            mesh.material.opacity = ghostPt ? 0.04 : (node ? 0.10 : (studioGhost ? 0.16 : (state.zghost ? 0.82 : 0.68)));
        }

        const effectiveZ = this.effectiveZSpacingMode(state);
        const zSpacingTag = (this.data.isNonUniformHeights || this.zSpacingModeOverride)
            ? (effectiveZ === "adaptive" ? t().zSpacingTagAdaptive : t().zSpacingTagUniform)
            : (this.data.hasAdaptiveHeights ? t().zSpacingTagUniform : "");
        this.element.querySelector(".counts").textContent = t().counts(
            fmt(visibleLevels.size),
            fmt(this.data.levels.size),
            this.data.integerLevels,
            fmt(visibleEdgeCount),
            fmt(this.entries.length),
            this.outlines ? fmt(this.outlines) : "",
            Boolean(node && focusMode),
            zSpacingTag,
        );

        this.buildLayerCues(state, node, oneHop, focusColors, theme, style);

        release(this.highlight);
        this.pillarSegments = [];
        this.haloSegments = [];
        this.subPillarSegments = [];
        this.sharedPillarSegments = [];
        this.sharedPillarCount = 0;
        this.socketMeshes = [];
        this.subSocketMeshes = [];
        this.pierceRingMeshes = [];
        this.nodeSphereMesh = null;

        if (!node) {
            const heroNodes = studioHeroes;
            if (state.pillars !== false) {
                this.buildSharedVertexPillars(
                    state, theme, sliceBounds, null, heroNodes.length ? new Set(heroNodes) : null, style,
                );
            }
            if (state.hubPillars) {
                this.buildTopHubPillars(state, theme);
            }
            if (heroNodes.length) {
                this.buildHeroChains(state, theme, heroNodes, sliceBounds);
            }
            this.highlight.visible = this.sharedPillarSegments.length > 0
                || this.subPillarSegments.length > 0
                || this.subSocketMeshes.length > 0
                || this.pillarSegments.length > 0;
            return;
        }
        this.heroNodes = [];
        this.highlight.visible = true;

        const occupied = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
        if (!occupied.length) occupied.push(0);
        const { low: sliceLow, high: sliceHigh } = this.activeSliceBounds();

        // Main 3D InstancedMesh cylinder pillar (deep slate vertical; blue accent only if tilted) + white halo casing.
        const mainRadius = 0.0029;
        this.buildObliqueCylinderSegments(
            node,
            occupied,
            sliceLow,
            sliceHigh,
            mainRadius,
            (isOblique) => ({
                color: isOblique ? theme.obliquePillar : (theme.pillarMainVert ?? theme.pillarSub),
                emissive: isOblique ? theme.obliquePillar : (theme.pillarMainVert ?? theme.pillarSub),
                emissiveIntensity: isOblique ? 0.22 : 0.10,
                roughness: 0.36,
                metalness: 0.10,
                transparent: true,
                opacity: 0.98,
                depthWrite: false,
            }),
            "pillar_main",
            this.pillarSegments,
        );
        this.buildObliqueCylinderSegments(
            node,
            occupied,
            sliceLow,
            sliceHigh,
            mainRadius * 1.58,
            {
                color: theme.haloWhite,
                side: this.THREE.BackSide ?? this.THREE.DoubleSide,
                transparent: true,
                opacity: 0.90,
                depthWrite: false,
            },
            "pillar_halo",
            this.haloSegments,
            true,
            { unlit: true, isHalo: true },
        );

        // Compute minimum vertical gap in Z so contact sockets never overlap.
        const visOccupied = occupied.filter((h) => this.visible(h));
        let minGapZ = state.step;
        for (let i = 1; i < visOccupied.length; i++) {
            const dz = this.heightToZ(visOccupied[i]) - this.heightToZ(visOccupied[i - 1]);
            if (dz > EPSILON) minGapZ = Math.min(minGapZ, dz);
        }
        const socketScale = Math.min(1.0, Math.max(0.42, (minGapZ * 0.36) / 0.0084));

        // Primary contact sockets per visible occupied layer at exact per-layer XY.
        for (const height of visOccupied) {
            const [sx, sy] = this.xyAtHeight(node, height);
            const socketGeom = makeContactSocketGeometry(this.THREE);
            recolorContactSocket(this.THREE, socketGeom, theme.socketOuter, theme.pillar, theme.socketCore);
            const socket = makeMesh(this.THREE, socketGeom, "#ffffff", 1, true, "socket");
            socket.position.set(sx, sy, this.heightToZ(height));
            socket.scale.set(socketScale, socketScale, 1);
            socket.userData.height = height;
            socket.userData.isPrimarySocket = true;
            this.highlight.add(socket);
            this.socketMeshes.push(socket);
        }

        // High-contrast warning rings at exact 3D line-plane piercing intersections (?pierce=1).
        if (state.pierce && piercedHits.size > 0) {
            const pierceScale = Math.min(1.18, Math.max(0.56, (minGapZ * 0.42) / 0.0114));
            for (const hit of piercedHits.values()) {
                const { entry, x: ix, y: iy, height: h, kind: pKind } = hit;
                const zf = this.heightToZ(h);
                const ringGeom = makePierceRingGeometry(this.THREE);
                recolorPierceRing(this.THREE, ringGeom, theme.pierceCore, theme.pierceInner, theme.pierceOuter);
                const ringMesh = makeMesh(this.THREE, ringGeom, "#ffffff", 0.98, true, "pierce-ring");
                ringMesh.position.set(ix, iy, zf);
                ringMesh.scale.set(pierceScale, pierceScale, 1);
                ringMesh.userData.height = h;
                ringMesh.userData.edgeId = entry.edge.id;
                ringMesh.userData.pierceKind = pKind;
                ringMesh.userData.isPiercePrimary = true;
                this.highlight.add(ringMesh);
                this.pierceRingMeshes.push(ringMesh);

                const haloPts = makeCirclePoints(this.THREE, 0.0145, 24);
                const haloDashSegs = [];
                for (let hi = 0; hi < haloPts.length; hi += 2) {
                    const a = haloPts[hi];
                    const b = haloPts[(hi + 1) % haloPts.length];
                    haloDashSegs.push({
                        p0: { x: a.x, y: a.y, z: 0 },
                        p1: { x: b.x, y: b.y, z: 0 },
                    });
                }
                const haloLine = createInstancedCylinderObject(
                    this.THREE,
                    haloDashSegs,
                    0.00088,
                    {
                        color: theme.pierceOuter,
                        emissive: theme.pierceOuter,
                        emissiveIntensity: 0.16,
                        roughness: 0.50,
                        metalness: 0.04,
                        transparent: true,
                        opacity: 0.96,
                        depthWrite: false,
                    },
                    "pierce-ring",
                    { radialSegments: 6, userData: { height: h, edgeId: entry.edge.id, pierceKind: pKind, isPierceHalo: true } },
                );
                if (haloLine) {
                    haloLine.position.set(ix, iy, zf);
                    haloLine.scale.set(pierceScale, pierceScale, 1);
                    this.highlight.add(haloLine);
                    this.pierceRingMeshes.push(haloLine);
                }
            }
        }

        // Secondary shared-vertex sub-pillars & mini sockets among Focus edges (batched per layer gap).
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
        const excludeIntervalsByNode = new Map();
        const subVertBuckets = new Map();
        const subObqBuckets = new Map();
        const pushSubSeg = (map, lowerH, upperH, p0, p1) => {
            const key = String(lowerH) + "|" + String(upperH);
            let bucket = map.get(key);
            if (!bucket) {
                bucket = { lowerH, upperH, segs: [] };
                map.set(key, bucket);
            }
            bucket.segs.push({ p0, p1 });
        };
        const subSockGeom = makeContactSocketGeometry(this.THREE);
        recolorContactSocket(this.THREE, subSockGeom, theme.socketOuter, theme.pillarSub, theme.socketCore);
        const subSockMat = new this.THREE.MeshBasicMaterial({
            color: 0xffffff,
            vertexColors: true,
            transparent: true,
            opacity: 0.92,
            side: this.THREE.DoubleSide,
            depthWrite: false,
            depthTest: true,
        });
        for (const [member, hSet] of sharedHeightsByNode) {
            if (hSet.size < 2) continue;
            sharedVertexSet.add(member);
            const sortedH = Array.from(hSet).sort((a, b) => a - b);
            const focusLo = sortedH[0];
            const focusHi = sortedH.at(-1);
            // Exclude only the Focus height interval [h_lo, h_hi] so Context segments remain continuous across all layers.
            excludeIntervalsByNode.set(member, [[focusLo, focusHi]]);
            // Walk member's true occupied layers within [focusLo, focusHi] so multi-layer chains stay aligned.
            const fullOcc = this.nodeHeightsMap?.get(member)
                ?? Array.from(new Set(member.edges.map((e) => e.height))).sort((a, b) => a - b);
            const spanOcc = fullOcc.filter((h) => h >= focusLo - EPSILON && h <= focusHi + EPSILON);
            const drawOcc = spanOcc.length >= 2 ? spanOcc : sortedH;
            for (let r = 0; r < drawOcc.length - 1; r++) {
                const hA = drawOcc[r];
                const hB = drawOcc[r + 1];
                if (hB - hA <= EPSILON) continue;
                const clipLo = Math.max(hA, sliceLow);
                const clipHi = Math.min(hB, sliceHigh);
                if (clipHi - clipLo <= EPSILON) continue;
                const [xA, yA] = this.xyAtHeight(member, hA);
                const [xB, yB] = this.xyAtHeight(member, hB);
                const zA = this.heightToZ(hA);
                const zB = this.heightToZ(hB);
                const dzTot = zB - zA;
                if (dzTot <= EPSILON) continue;
                const isOblique = this.segmentTiltDeg(member, hA, hB, this.state) > OBLIQUE_TILT_THRESHOLD_DEG;
                const interpPt = (h) => {
                    const z = this.heightToZ(h);
                    const frac = Math.min(1, Math.max(0, (z - zA) / dzTot));
                    return { x: xA + (xB - xA) * frac, y: yA + (yB - yA) * frac, z };
                };
                const breaks = [clipLo];
                for (const h of this.sortedHeights) {
                    if (h > clipLo + EPSILON && h < clipHi - EPSILON) breaks.push(h);
                }
                breaks.push(clipHi);
                for (let i = 0; i < breaks.length - 1; i++) {
                    const lowerH = breaks[i];
                    const upperH = breaks[i + 1];
                    const p0 = interpPt(lowerH);
                    const p1 = interpPt(upperH);
                    if (Math.hypot(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z) <= EPSILON) continue;
                    pushSubSeg(isOblique ? subObqBuckets : subVertBuckets, lowerH, upperH, p0, p1);
                }
            }
            for (const h of sortedH) {
                const [sx, sy] = this.xyAtHeight(member, h);
                const subSock = new this.THREE.Mesh(subSockGeom, subSockMat);
                subSock.userData.role = "socket";
                subSock.position.set(sx, sy, this.heightToZ(h));
                subSock.scale.set(socketScale * 0.62, socketScale * 0.62, 1);
                subSock.userData.height = h;
                subSock.userData.isPrimarySocket = false;
                this.highlight.add(subSock);
                this.subSocketMeshes.push(subSock);
            }
        }
        if (!this.subSocketMeshes.length) {
            subSockGeom.dispose?.();
            subSockMat.dispose?.();
        }
        for (const { lowerH, upperH, segs } of subObqBuckets.values()) {
            const haloSeg = createInstancedCylinderObject(
                this.THREE,
                segs,
                0.00145 * 1.56,
                {
                    color: theme.haloWhite,
                    side: this.THREE.BackSide ?? this.THREE.DoubleSide,
                    transparent: true,
                    opacity: 0.72,
                    depthWrite: false,
                },
                "pillar_sub_halo",
                {
                    radialSegments: 8,
                    openEnded: true,
                    unlit: true,
                    userData: { lowerHeight: lowerH, upperHeight: upperH, isOblique: true, isHalo: true },
                },
            );
            if (haloSeg) {
                this.highlight.add(haloSeg);
                this.subPillarSegments.push(haloSeg);
            }
            const segObj = createInstancedCylinderObject(
                this.THREE,
                segs,
                0.00145,
                {
                    color: theme.obliquePillar,
                    emissive: theme.obliquePillar,
                    emissiveIntensity: 0.14,
                    roughness: 0.48,
                    metalness: 0.06,
                    transparent: true,
                    opacity: 0.80,
                    depthWrite: false,
                },
                "pillar_sub",
                {
                    radialSegments: 10,
                    userData: { lowerHeight: lowerH, upperHeight: upperH, isOblique: true, isHalo: false },
                },
            );
            if (segObj) {
                this.highlight.add(segObj);
                this.subPillarSegments.push(segObj);
            }
        }
        for (const { lowerH, upperH, segs } of subVertBuckets.values()) {
            const boostSub = state.ctxPillarScale === 0 && style === "focus";
            const segObj = createInstancedCylinderObject(
                this.THREE,
                segs,
                boostSub ? 0.00205 : 0.00145,
                {
                    color: boostSub ? "#334155" : theme.pillarSub,
                    roughness: 0.48,
                    metalness: 0.06,
                    transparent: true,
                    opacity: boostSub ? 0.88 : 0.62,
                    depthWrite: false,
                },
                "pillar_sub",
                {
                    radialSegments: 8,
                    userData: { lowerHeight: lowerH, upperHeight: upperH, isOblique: false, isHalo: false },
                },
            );
            if (segObj) {
                this.highlight.add(segObj);
                this.subPillarSegments.push(segObj);
            }
        }

        // Attenuated depth-tested background shared-vertex pillars with interval-only Focus exclusion.
        if (state.pillars !== false && state.ctxPillarScale !== 0) {
            this.buildSharedVertexPillars(state, theme, sliceBounds, node, excludeIntervalsByNode, style);
        }
        if (state.hubPillars) {
            this.buildTopHubPillars(state, theme);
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
                const [mx, my] = this.xyAtHeight(member, height);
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

    resolveHeroNodes(spec, count = 6) {
        if (!this.data || !spec) return [];
        const raw = String(spec).trim();
        if (!raw) return [];
        if (raw !== "auto" && !raw.startsWith("auto:")) {
            const wanted = raw.split(",").map((s) => s.trim()).filter(Boolean);
            const byId = new Map();
            for (const n of this.data.nodes.values()) byId.set(String(n.id), n);
            return wanted.map((id) => byId.get(id)).filter(Boolean);
        }
        // Auto: strongest displaced multi-layer chain + nearest neighbours (when per-layer XY coords exist).
        const scored = [];
        for (const n of this.data.nodes.values()) {
            const occ = this.nodeHeightsMap?.get(n) ?? [];
            if (occ.length < 3) continue;
            let disp = 0;
            let obq = 0;
            for (let r = 0; r < occ.length - 1; r++) {
                const [xa, ya] = this.xyAtHeight(n, occ[r]);
                const [xb, yb] = this.xyAtHeight(n, occ[r + 1]);
                const d = Math.hypot(xb - xa, yb - ya);
                disp += d;
                if (this.segmentTiltDeg(n, occ[r], occ[r + 1], this.state) > OBLIQUE_TILT_THRESHOLD_DEG) obq++;
            }
            if (!obq) continue;
            scored.push({ n, score: disp * Math.log(2 + n.edges.length) * Math.sqrt(occ.length) });
        }
        if (!scored.length) return [];
        scored.sort((a, b) => b.score - a.score);
        const leadId = raw.startsWith("auto:") ? raw.slice(5).trim() : "";
        const leadEntry = leadId ? Array.from(this.data.nodes.values()).find((n) => String(n.id) === leadId) : null;
        const lead = leadEntry ?? scored[0].n;
        const [lx, ly] = this.xy(lead);
        const pool = scored.slice(0, Math.max(40, count * 6)).map(({ n, score }) => {
            const [x, y] = this.xy(n);
            return { n, score, dist: Math.hypot(x - lx, y - ly) };
        });
        pool.sort((a, b) => a.dist - b.dist || b.score - a.score);
        return pool.slice(0, Math.max(1, Math.min(12, count))).map((p) => p.n);
    }

    computeNodePiercingHits(node) {
        const hits = [];
        if (!node) return hits;
        const own = new Set(node.edges);
        const occ = this.nodeHeightsMap?.get(node)
            ?? Array.from(new Set(node.edges.map((e) => e.height))).sort((a, b) => a - b);
        const seen = new Set();
        for (let r = 0; r < occ.length - 1; r++) {
            const hA = occ[r];
            const hB = occ[r + 1];
            const [xA, yA] = this.xyAtHeight(node, hA);
            const [xB, yB] = this.xyAtHeight(node, hB);
            const zA = this.heightToZ(hA);
            const dzTot = this.heightToZ(hB) - zA;
            if (dzTot <= EPSILON) continue;
            for (const entry of this.entries) {
                const edge = entry.edge;
                if (own.has(edge) || entry.kind !== "polygon" || seen.has(entry)) continue;
                if (!(edge.height > hA + EPSILON && edge.height < hB - EPSILON)) continue;
                const frac = (this.heightToZ(edge.height) - zA) / dzTot;
                const ix = xA + (xB - xA) * frac;
                const iy = yA + (yB - yA) * frac;
                if (pointStrictlyInRing(ix, iy, entry.rawRing || entry.ring)) {
                    seen.add(entry);
                    hits.push({ entry, x: ix, y: iy, height: edge.height, kind: "strict" });
                }
            }
        }
        for (const hK of occ) {
            const [bx, by] = this.xyAtHeight(node, hK);
            for (const entry of this.entries) {
                const edge = entry.edge;
                if (own.has(edge) || entry.kind !== "polygon" || seen.has(entry)) continue;
                if (Math.abs(edge.height - hK) > EPSILON) continue;
                if (pointStrictlyInRing(bx, by, entry.rawRing || entry.ring)) {
                    seen.add(entry);
                    hits.push({ entry, x: bx, y: by, height: edge.height, kind: "boundary" });
                }
            }
        }
        return hits;
    }

    buildHeroChains(state, theme, heroNodes, sliceBounds) {
        const { THREE } = this;
        const sLow = sliceBounds.low;
        const sHigh = sliceBounds.high;
        const r = 0.0033;
        const heroColor = this.heroColorOverride || state.heroColor || theme.obliquePillar;
        for (const hero of heroNodes) {
            const occ = this.nodeHeightsMap?.get(hero) ?? [];
            if (occ.length < 2) continue;
            this.buildObliqueCylinderSegments(
                hero, occ, sLow, sHigh, r * 1.7,
                { color: theme.haloWhite, side: THREE.BackSide ?? THREE.DoubleSide, transparent: true, opacity: 0.92, depthWrite: false },
                "pillar_halo", this.haloSegments, true, { unlit: true, isHalo: true, radialSegments: 12 },
            );
            this.buildObliqueCylinderSegments(
                hero, occ, sLow, sHigh, r,
                (isOblique) => ({
                    color: isOblique ? heroColor : (theme.pillarMainVert ?? theme.pillarSub),
                    emissive: isOblique ? heroColor : (theme.pillarMainVert ?? theme.pillarSub),
                    emissiveIntensity: isOblique ? 0.24 : 0.10,
                    roughness: 0.34,
                    metalness: 0.10,
                    transparent: true,
                    opacity: 0.98,
                    depthWrite: false,
                }),
                "pillar_main", this.pillarSegments, false, { radialSegments: 14, userData: { isHero: true } },
            );
            for (const h of occ) {
                if (!this.visible(h)) continue;
                const [sx, sy] = this.xyAtHeight(hero, h);
                const geom = makeContactSocketGeometry(THREE);
                recolorContactSocket(THREE, geom, theme.socketOuter, heroColor, theme.socketCore);
                const sock = makeMesh(THREE, geom, "#ffffff", 1, true, "socket");
                sock.position.set(sx, sy, this.heightToZ(h));
                sock.scale.set(0.62, 0.62, 1);
                sock.userData.height = h;
                sock.userData.isPrimarySocket = true;
                this.highlight.add(sock);
                this.socketMeshes.push(sock);
            }
            if (!state.pierce) continue;
            for (const hit of this.computeNodePiercingHits(hero)) {
                if (!this.visible(hit.height)) continue;
                const ringGeom = makePierceRingGeometry(THREE);
                recolorPierceRing(THREE, ringGeom, theme.pierceCore, theme.pierceInner, theme.pierceOuter);
                const ringMesh = makeMesh(THREE, ringGeom, "#ffffff", 0.98, true, "pierce-ring");
                ringMesh.position.set(hit.x, hit.y, this.heightToZ(hit.height));
                ringMesh.scale.set(1.45, 1.45, 1);
                ringMesh.userData.height = hit.height;
                ringMesh.userData.edgeId = hit.entry.edge.id;
                ringMesh.userData.pierceKind = hit.kind;
                ringMesh.userData.isPiercePrimary = true;
                ringMesh.userData.heroId = hero.id;
                this.highlight.add(ringMesh);
                this.pierceRingMeshes.push(ringMesh);
            }
        }
    }

    heroBounds() {
        if (!this.heroNodes?.length) return null;
        const frameIds = Array.isArray(this.state?.frameHero) && this.state.frameHero.length
            ? new Set(this.state.frameHero)
            : null;
        const frameNodes = frameIds ? this.heroNodes.filter((n) => frameIds.has(String(n.id))) : this.heroNodes;
        let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity, minZ = Infinity, maxZ = -Infinity;
        for (const hero of (frameNodes.length ? frameNodes : this.heroNodes)) {
            for (const h of this.nodeHeightsMap?.get(hero) ?? []) {
                if (!this.visible(h)) continue;
                const [x, y] = this.xyAtHeight(hero, h);
                const z = this.heightToZ(h);
                minX = Math.min(minX, x); maxX = Math.max(maxX, x);
                minY = Math.min(minY, y); maxY = Math.max(maxY, y);
                minZ = Math.min(minZ, z); maxZ = Math.max(maxZ, z);
            }
        }
        return Number.isFinite(minX) ? { minX, maxX, minY, maxY, minZ, maxZ } : null;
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

        for (const { rank, object, isSlab } of this.layerFrames) {
            object.renderOrder = layerSlot(rank) * 20 + (isSlab ? 0 : 1);
        }
        for (const obj of this.plinthObjects) {
            obj.renderOrder = topToBottom ? -20 : (count - 1) * 20 + 18;
        }
        for (const obj of this.footprintObjects) {
            obj.renderOrder = topToBottom ? -15 : (count - 1) * 20 + 17;
        }
        for (const obj of this.dispGhostObjects) {
            obj.renderOrder = topToBottom ? -12 : (count - 1) * 20 + 18;
        }
        for (const obj of this.axisObjects) {
            obj.renderOrder = count * 20 + 19;
        }
        for (const lg of this.layerGroups) {
            const slot = layerSlot(lg.rank);
            for (const mesh of lg.meshes) {
                const st = mesh.userData.stateBucket;
                const isFill = mesh.userData.facePart === "fill";
                const sub = st === "ghost" ? 1 : (isFill ? 2 : (st === "pierced" ? 4 : 3));
                mesh.renderOrder = slot * 20 + sub;
            }
            if (lg.pointsMesh) {
                lg.pointsMesh.renderOrder = slot * 20 + 7;
            }
        }
        for (const child of this.focusGroup.children) {
            const rank = child.userData?.rank ?? 0;
            const sub = child.userData?.facePart === "fill" ? 4 : 6;
            child.renderOrder = layerSlot(rank) * 20 + sub;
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

        // Shared background pillars always remain depth-tested and interleaved between layers (never foreground birdcage).
        for (const seg of this.sharedPillarSegments) {
            const backSlot = this.segmentBackSlot(seg.userData.lowerHeight, seg.userData.upperHeight, topToBottom);
            const sub = seg.userData.isHalo ? 10 : (seg.userData.isOblique ? 11 : 9);
            seg.renderOrder = backSlot * 20 + sub;
            seg.material.depthTest = true;
        }

        if (this.state.xray) {
            for (const seg of this.subPillarSegments) {
                seg.renderOrder = 1e6 - (seg.userData.isHalo ? 3 : 2);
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
                seg.renderOrder = backSlot * 20 + (seg.userData.isHalo ? 12 : 13);
                seg.material.depthTest = true;
            }
            for (const halo of this.haloSegments) {
                const backSlot = this.segmentBackSlot(halo.userData.lowerHeight, halo.userData.upperHeight, topToBottom);
                halo.renderOrder = backSlot * 20 + 14;
                halo.material.depthTest = true;
            }
            for (const seg of this.pillarSegments) {
                const backSlot = this.segmentBackSlot(seg.userData.lowerHeight, seg.userData.upperHeight, topToBottom);
                seg.renderOrder = backSlot * 20 + 15;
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
                const isHeroRing = ring.userData.heroId !== undefined;
                ring.renderOrder = isHeroRing ? 1e6 + 3 : slot * 20 + 10;
                ring.material.depthTest = !isHeroRing;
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
        const position = (node, level = null) => {
            const [x, y] = this.xy(node, level);
            return [width / 2 + x * scale, height / 2 - y * scale];
        };
        const node = this.data.selectable.get(this.state.selected);
        const selectedEdges = new Set(node?.edges ?? []);
        const activeColorMode = (this.state.colorMode === "mono_blue" || this.state.colorMode === "cool_wcag")
            ? this.state.colorMode
            : "layer_multi";
        const isLayerMulti = activeColorMode === "layer_multi";
        const isCoolWcag = activeColorMode === "cool_wcag";
        const physMaxHeight = this.baseHeight(this.data.maxHeight, this.state);
        const useFillet = this.state.fillet !== false;
        const sliceBounds = this.activeSliceBounds();
        const singleLayerLevel = Math.abs(sliceBounds.high - sliceBounds.low) <= EPSILON
            ? (this.data.minLevel + sliceBounds.low)
            : null;
        const themeKey = this.state.theme === "dark" ? "dark" : "light";
        for (const { edge } of this.entries) {
            if (!this.visible(edge.height) || edge.members.length < 2) continue;
            const screenPts = edge.boundary.map((member) => {
                const [px, py] = position(member, edge.level);
                return { x: px, y: py };
            });
            const drawPts = (useFillet && edge.members.length > 2)
                ? filletPolygonRing2D(screenPts, FILLET_RATIO, 2)
                : screenPts;
            if (drawPts.length < 2) continue;
            ctx.beginPath();
            ctx.moveTo(drawPts[0].x, drawPts[0].y);
            for (let i = 1; i < drawPts.length; i++) ctx.lineTo(drawPts[i].x, drawPts[i].y);
            if (edge.members.length > 2) ctx.closePath();
            const isSel = selectedEdges.has(edge);
            if ((isLayerMulti || isCoolWcag) && (isSel || !node)) {
                const tNorm = isCoolWcag
                    ? layerColorNormalizedT(this.baseHeight(edge.height, this.state), physMaxHeight, sliceBounds)
                    : layerColorNormalizedT(edge.height, this.data.maxHeight, sliceBounds);
                ctx.strokeStyle = (isCoolWcag ? sampleCoolWcagColor(tNorm, themeKey) : sampleLayerMultiColor(tNorm, themeKey)).outline;
            } else {
                ctx.strokeStyle = isSel ? theme.focusOutline : (node ? theme.overviewContext : theme.overviewIdle);
            }
            ctx.lineWidth = isSel ? 1.55 : 0.7;
            ctx.stroke();
        }
        if (this.state.dispGhost && this.data.hasDisplacements) {
            ctx.strokeStyle = theme.dispGhostLine;
            ctx.lineWidth = 1.05;
            for (const { node: dispNode, origX, origY } of this.data.displacements) {
                const [ox, oy] = position({ x: origX, y: origY });
                const [cx, cy] = position(dispNode);
                ctx.beginPath();
                ctx.moveTo(ox, oy);
                ctx.lineTo(cx, cy);
                ctx.stroke();
                ctx.fillStyle = theme.dispGhostOrigin;
                ctx.fillRect(ox - 1.0, oy - 1.0, 2.0, 2.0);
            }
        }
        this.mapPoints = [];
        for (const candidate of this.data.nodes.values()) {
            if (candidate.edges.length ? !candidate.edges.some((edge) => this.visible(edge.height)) : !this.visible(0)) continue;
            const [x, y] = position(candidate, singleLayerLevel);
            this.mapPoints.push({ node: candidate, x, y });
            ctx.fillStyle = candidate === node ? theme.overviewFocus : theme.overviewPoint;
            ctx.fillRect(x - 0.9, y - 0.9, 1.8, 1.8);
        }
        if (node) {
            const [sx, sy] = position(node, singleLayerLevel);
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

    hideTooltip() {
        if (this.tooltip) this.tooltip.hidden = true;
    }

    hitTestHover(event) {
        if (!this.data || !this.state) return null;
        const hitNode = this.pick(event, 11);
        if (hitNode) return { kind: "node", node: hitNode };
        if (!this.pointerNdc || !this.layerEntryIndex.length) return null;
        const rect = this.renderer.domElement.getBoundingClientRect();
        if (!rect.width || !rect.height) return null;
        const ndcX = ((event.clientX - rect.left) / rect.width) * 2 - 1;
        const ndcY = -((event.clientY - rect.top) / rect.height) * 2 + 1;
        let ro;
        let rd;
        if (this.raycaster) {
            this.pointerNdc.set(ndcX, ndcY);
            this.raycaster.setFromCamera(this.pointerNdc, this.camera);
            ro = this.raycaster.ray.origin;
            rd = this.raycaster.ray.direction;
        } else {
            const nearPt = new this.THREE.Vector3(ndcX, ndcY, -1).unproject(this.camera);
            const farPt = new this.THREE.Vector3(ndcX, ndcY, 1).unproject(this.camera);
            ro = nearPt;
            rd = farPt.sub(nearPt).normalize();
        }
        if (!Number.isFinite(rd.z) || Math.abs(rd.z) <= 1e-8) return null;

        const order = rd.z < 0 ? [...this.layerEntryIndex].reverse() : this.layerEntryIndex;
        const selectedNode = this.data.selectable.get(this.state.selected);
        const focusMode = (this.styleMode || "fill") === "focus" && Boolean(selectedNode);
        const activeSet = focusMode ? this.lastInRangeVisibleEdges : null;
        const outlineTolSq = 0.0045 * 0.0045;
        const unaryTolSq = 0.007 * 0.007;

        const maxPass = focusMode ? 1 : 2;
        for (let pass = 0; pass < maxPass; pass++) {
            const wantFocus = pass === 0;
            if (wantFocus && !selectedNode) continue;
            for (let li = 0; li < order.length; li++) {
                const layer = order[li];
                if (!this.visible(layer.height) || !layer.entries.length) continue;
                const zK = this.heightToZ(layer.height);
                const tHit = (zK - ro.z) / rd.z;
                if (tHit < 0) continue;
                const ix = ro.x + rd.x * tHit;
                const iy = ro.y + rd.y * tHit;
                const lb = layer.bbox;
                if (ix < lb.minX || ix > lb.maxX || iy < lb.minY || iy > lb.maxY) continue;
                for (let ei = 0; ei < layer.entries.length; ei++) {
                    const entry = layer.entries[ei];
                    if (activeSet && !activeSet.has(entry.edge)) continue;
                    const isFoc = Boolean(this.lastSelectedEdges?.has(entry.edge));
                    if (wantFocus !== isFoc) continue;
                    const eb = entry.bbox;
                    if (ix < eb.minX || ix > eb.maxX || iy < eb.minY || iy > eb.maxY) continue;
                    const ring = entry.rawRing || entry.ring;
                    if (entry.kind === "polygon") {
                        if (pointInRing2D(ix, iy, ring)) return { kind: "edge", edge: entry.edge };
                    } else if (entry.kind === "outline") {
                        for (let i = 0; i < ring.length; i++) {
                            const a = ring[i];
                            const b = ring[(i + 1) % ring.length];
                            if (pointToSegmentDistSq2D(ix, iy, a.x, a.y, b.x, b.y) <= outlineTolSq) {
                                return { kind: "edge", edge: entry.edge };
                            }
                        }
                    } else if (entry.kind === "binary" && ring.length >= 2) {
                        if (pointToSegmentDistSq2D(ix, iy, ring[0].x, ring[0].y, ring[1].x, ring[1].y) <= outlineTolSq) {
                            return { kind: "edge", edge: entry.edge };
                        }
                    } else if (entry.kind === "unary" && ring.length >= 1) {
                        if ((ix - ring[0].x) ** 2 + (iy - ring[0].y) ** 2 <= unaryTolSq) {
                            return { kind: "edge", edge: entry.edge };
                        }
                    }
                }
            }
        }
        return null;
    }

    updateHoverTooltip(event) {
        if (!this.tooltip || !this.data || !this.state) return;
        const hit = this.hitTestHover(event);
        if (!hit) {
            this.hideTooltip();
            return;
        }
        const L = t();
        let text = "";
        if (hit.kind === "node") {
            const node = hit.node;
            const occ = this.nodeHeightsMap?.get(node)
                ?? Array.from(new Set(node.edges.map((e) => e.height)));
            text = L.tooltipVertex(
                node.label,
                String(node.id),
                fmt(node.edges.length),
                fmt(occ.length),
            );
        } else if (hit.kind === "edge") {
            const edge = hit.edge;
            const shown = edge.members.slice(0, 10).map((m) => m.label + "(" + String(m.id) + ")");
            const extra = edge.members.length > 10 ? " +" + String(edge.members.length - 10) : "";
            text = L.tooltipEdge(
                edge.label,
                String(edge.id),
                fmt(edge.height),
                fmt(edge.members.length),
                shown.join(", ") + extra,
            );
        }
        if (!text) {
            this.hideTooltip();
            return;
        }
        this.tooltip.textContent = text;
        this.tooltip.hidden = false;
        const rect = this.stage.getBoundingClientRect();
        const rawX = event.clientX - rect.left + 14;
        const rawY = event.clientY - rect.top + 14;
        const maxX = Math.max(8, (this.stage.clientWidth || rect.width) - 260);
        const maxY = Math.max(8, (this.stage.clientHeight || rect.height) - 96);
        this.tooltip.style.left = Math.min(maxX, Math.max(8, rawX)) + "px";
        this.tooltip.style.top = Math.min(maxY, Math.max(8, rawY)) + "px";
    }

    exportPNG(scale = 2) {
        if (!this.data || !this.state || !this.stage.clientWidth || !this.stage.clientHeight) return null;
        const width = this.stage.clientWidth;
        const height = this.stage.clientHeight;
        const prevRatio = typeof this.renderer.getPixelRatio === "function"
            ? this.renderer.getPixelRatio()
            : Math.min(window.devicePixelRatio || 1, 2);
        const gl = typeof this.renderer.getContext === "function" ? this.renderer.getContext() : null;
        const maxTex = gl && typeof gl.getParameter === "function"
            ? Math.min(4096, Number(gl.getParameter(gl.MAX_RENDERBUFFER_SIZE)) || 4096)
            : 4096;
        const maxScaleByW = maxTex / Math.max(1, width);
        const maxScaleByH = maxTex / Math.max(1, height);
        const targetRatio = Math.max(1, Math.min(scale, maxScaleByW, maxScaleByH));
        this.renderer.setPixelRatio(targetRatio);
        this.renderer.setSize(width, height, false);
        this.render();
        const dataUrl = this.renderer.domElement.toDataURL("image/png");
        this.renderer.setPixelRatio(prevRatio);
        this.renderer.setSize(width, height, false);
        this.render();

        const rawName = (this.customLabel || this.rawFilename || ("layout_" + this.slot))
            .replace(/[^a-zA-Z0-9._-]+/g, "_")
            .replace(/^_+|_+$/g, "")
            .slice(0, 64) || ("layout_" + this.slot);
        const filename = rawName + "_" + this.slot + "_" + (this.styleMode || "fill") + ".png";
        const link = document.createElement("a");
        link.href = dataUrl;
        link.download = filename;
        link.style.display = "none";
        document.body.append(link);
        link.click();
        link.remove();
        return { filename, width: Math.round(width * targetRatio), height: Math.round(height * targetRatio), pixelRatio: targetRatio };
    }

    ensurePickGrid(width, height) {
        const cam = this.camera;
        const st = this.state;
        const slice = this.activeSliceBounds();
        const key = [
            cam.position.x, cam.position.y, cam.position.z,
            cam.quaternion?.x ?? 0, cam.quaternion?.y ?? 0, cam.quaternion?.z ?? 0, cam.quaternion?.w ?? 1,
            cam.zoom, cam.left, cam.right, cam.top, cam.bottom,
            width, height,
            slice.low, slice.high,
            st.step, st.expand, this.effectiveZSpacingMode(st),
            this.styleMode, st.selected ?? "", st.zghost ? 1 : 0,
        ].join("|");
        if (this.pickGrid && this.pickGridKey === key) return this.pickGrid;

        const cellSize = this.pickGridCellSize;
        const grid = new Map();
        const vec = new this.THREE.Vector3();
        const focusMode = (this.styleMode || "fill") === "focus" && Boolean(this.data.selectable.get(st.selected));
        const focusNeighbors = focusMode ? this.lastFocusNeighbors : null;
        for (let i = 0; i < this.points.length; i++) {
            const { node, x, y, height: h } = this.points[i];
            if (!this.visible(h)) continue;
            if (focusNeighbors && !focusNeighbors.has(node)) continue;
            vec.set(x, y, this.heightToZ(h)).project(cam);
            if (vec.z < -1 || vec.z > 1) continue;
            const sx = (vec.x + 1) * width * 0.5;
            const sy = (1 - vec.y) * height * 0.5;
            const cx = Math.floor(sx / cellSize);
            const cy = Math.floor(sy / cellSize);
            const cKey = (cx + 32768) * 65536 + (cy + 32768);
            let bucket = grid.get(cKey);
            if (!bucket) {
                bucket = [];
                grid.set(cKey, bucket);
            }
            bucket.push({ node, x: sx, y: sy, z: vec.z });
        }
        this.pickGrid = grid;
        this.pickGridKey = key;
        return grid;
    }

    pick(event, tolerance = 10) {
        if (!this.data || !this.state) return null;
        const rect = this.renderer.domElement.getBoundingClientRect();
        if (!rect.width || !rect.height) return null;
        const mx = event.clientX - rect.left;
        const my = event.clientY - rect.top;
        const grid = this.ensurePickGrid(rect.width, rect.height);
        const cellSize = this.pickGridCellSize;
        const rCells = Math.max(1, Math.ceil(tolerance / cellSize));
        const cx = Math.floor(mx / cellSize);
        const cy = Math.floor(my / cellSize);
        const tolSq = tolerance * tolerance;
        let bestNode = null;
        let bestZ = Infinity;
        let bestDistSq = tolSq;
        for (let dy = -rCells; dy <= rCells; dy++) {
            for (let dx = -rCells; dx <= rCells; dx++) {
                const bucket = grid.get((cx + dx + 32768) * 65536 + (cy + dy + 32768));
                if (!bucket) continue;
                for (let i = 0; i < bucket.length; i++) {
                    const p = bucket[i];
                    const d2 = (p.x - mx) ** 2 + (p.y - my) ** 2;
                    if (d2 >= tolSq) continue;
                    if (p.z < bestZ - 1e-6 || (Math.abs(p.z - bestZ) <= 1e-6 && d2 < bestDistSq)) {
                        bestZ = p.z;
                        bestDistSq = d2;
                        bestNode = p.node;
                    }
                }
            }
        }
        return bestNode;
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
    let themeMode = "light";
    let framingMode = "full";
    let xrayEnabled = false;
    let cuesEnabled = true;
    let opaqueEnabled = false;
    let filletEnabled = true;
    let pillarsEnabled = true;
    let hubPillarsEnabled = false;
    let pierceEnabled = true;
    let zghostEnabled = false;
    let dispGhostEnabled = false;
    let colorMode = "cool_wcag";
    let zSpacingMode = "adaptive";
    let cageModeParam = "full";
    let cueLabelsParam = true;
    let focusColorParam = "default";
    let focusGroupMapParam = new Map();
    let bracketStyleParam = "full";
    let highlightEdgeSetParam = new Set();
    let focusAlphaParam = null;
    let focusSatParam = 1.0;
    let outlineScaleParam = 1.0;
    let dotScaleParam = 1.0;
    let fillBoostParam = 1.0;
    let heroSpec = "";
    let heroCount = 6;
    let ghostEnabled = false;
    let heroColorParam = "";
    let ctxPillarScaleParam = 1;
    let frameHeroParam = [];
    let viewAngles = { azimuth: ANGLES.azimuth, elevation: ANGLES.elevation };

    function visibleViews() { return views.filter((view) => !view.element.hidden); }
    function activeViews() { return visibleViews().filter((view) => view.data); }
    function state() {
        const framing = framingMode === "core" ? "core" : "full";
        const coreFactor = framing === "core" ? (bounds.core?.scale ?? 1) : 1;
        const refZSteps = activeViews()
            .map((v) => v.data?.zSpacing?.z_step_ratio)
            .filter((s) => typeof s === "number" && Number.isFinite(s) && s > 0);
        const baseStep = refZSteps.length > 0
            ? Math.min(...refZSteps)
            : (bounds.height > 0 ? adaptiveLayerStep(bounds.height) : LAYER_STEP);
        return {
            selected,
            low: UI.low.valueAsNumber || 0,
            high: UI.high.valueAsNumber || 0,
            step: baseStep * coreFactor * UI.spacing.valueAsNumber,
            expand: UI.expand ? (UI.expand.valueAsNumber || 1.0) : 1.0,
            theme: themeMode === "dark" ? "dark" : "light",
            lang: currentLang,
            framing,
            xray: xrayEnabled,
            cues: UI.cues ? UI.cues.checked : cuesEnabled,
            opaque: opaqueEnabled,
            fillet: UI.fillet ? UI.fillet.checked : filletEnabled,
            pillars: UI.pillars ? UI.pillars.checked : pillarsEnabled,
            hubPillars: UI.hubPillars ? UI.hubPillars.checked : hubPillarsEnabled,
            hero: heroSpec,
            heroCount,
            ghost: ghostEnabled,
            heroColor: heroColorParam,
            ctxPillarScale: ctxPillarScaleParam,
            frameHero: frameHeroParam,
            anonymize: anonymizeLabels,
            pierce: UI.pierce ? UI.pierce.checked : pierceEnabled,
            zghost: UI.zghost ? UI.zghost.checked : zghostEnabled,
            dispGhost: UI.dispGhost ? UI.dispGhost.checked : dispGhostEnabled,
            colorMode: (colorMode === "mono_blue" || colorMode === "cool_wcag") ? colorMode : "layer_multi",
            zSpacingMode: zSpacingMode === "uniform" ? "uniform" : "adaptive",
            cageMode: cageModeParam,
            cueLabels: cueLabelsParam,
            focusColor: focusColorParam,
            focusGroupMap: focusGroupMapParam,
            bracketStyle: bracketStyleParam,
            highlightEdgeSet: highlightEdgeSetParam,
            focusAlpha: focusAlphaParam,
            focusSat: focusSatParam,
            outlineScale: outlineScaleParam,
            dotScale: dotScaleParam,
            fillBoost: fillBoostParam,
        };
    }

    function applyLanguage(langKey) {
        currentLang = langKey === "ja" ? "ja" : "en";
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
        setText("export-png", L.exportPng);
        setAttr("export-png", "title", L.exportPngTitle);
        setText("label-lang", L.lang);
        setAttr("lang-mode", "aria-label", L.langAria);
        if (UI.lang && UI.lang.options?.length >= 2) {
            UI.lang.options[0].textContent = L.langJa;
            UI.lang.options[1].textContent = L.langEn;
            UI.lang.value = currentLang;
        }
        setAttr("sidebar", "aria-label", L.sidebarAria);
        setText("style-title", L.styleTitle);
        setAttr("global-style", "aria-label", L.styleGroupAria);
        const modeMap = { fill: L.modeFill, outline: L.modeOutline, focus: L.modeFocus };
        for (const btn of UI.globalStyle.querySelectorAll(".mode-btn")) {
            if (modeMap[btn.dataset.style]) btn.textContent = modeMap[btn.dataset.style];
        }
        setText("label-fillet", L.fillet);
        setAttr("chip-fillet", "title", L.filletTitle);
        setText("label-pillars", L.pillars);
        setAttr("chip-pillars", "title", L.pillarsTitle);
        setText("label-hubpillars", L.hubPillars);
        setAttr("chip-hubpillars", "title", L.hubPillarsTitle);
        setText("label-cues", L.cues);
        setAttr("chip-cues", "title", L.cuesTitle);
        setText("label-pierce", L.pierce);
        setAttr("chip-pierce", "title", L.pierceTitle);
        setText("label-zghost", L.zghost);
        setAttr("chip-zghost", "title", L.zghostTitle);
        setText("label-dispghost", L.dispGhost);
        setAttr("chip-dispghost", "title", L.dispGhostTitle);
        setText("label-color-mode", L.colorModeLabel);
        setAttr("color-mode", "aria-label", L.colorModeGroupAria);
        if (UI.colorMode) {
            const cMap = { mono_blue: L.colorMonoBlue, layer_multi: L.colorLayerMulti, cool_wcag: L.colorCoolWcag };
            for (const btn of UI.colorMode.querySelectorAll(".mode-btn")) {
                if (cMap[btn.dataset.color]) btn.textContent = cMap[btn.dataset.color];
            }
        }
        setText("camera-title", L.cameraTitle);
        setAttr("elevation-presets", "aria-label", L.elevationAria);
        if (UI.elevationPresets) {
            for (const btn of UI.elevationPresets.querySelectorAll(".preset-btn")) {
                const deg = Number(btn.dataset.el);
                btn.textContent = deg >= 90 ? L.elTop : L.elOblique;
            }
        }
        setText("label-azimuth", L.azimuth);
        setAttr("azimuth-presets", "aria-label", L.azimuthAria);
        setText("layers-title", L.layersTitle);
        setText("label-low", L.low);
        setText("label-high", L.high);
        setText("all-layers", L.allLayers);
        setText("label-spacing", L.spacing);
        setText("label-expand", L.expand);
        setText("label-zspacing", L.zSpacingLabel);
        setAttr("zspacing-mode", "aria-label", L.zSpacingGroupAria);
        if (UI.zSpacingMode) {
            const zMap = { uniform: L.zSpacingUniform, adaptive: L.zSpacingAdaptive };
            for (const btn of UI.zSpacingMode.querySelectorAll(".mode-btn")) {
                if (zMap[btn.dataset.zspacing]) btn.textContent = zMap[btn.dataset.zspacing];
            }
        }
        setText("compare-zspacing", L.compareZSpacing);
        setAttr("compare-zspacing", "title", L.compareZSpacingTitle);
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
            const cap = pane.querySelector(".overview-caption");
            if (cap) cap.textContent = L.xyMap;
            const ov = pane.querySelector(".overview");
            if (ov) ov.setAttribute("aria-label", L.xyMapAria(upper));
            const isCW = colorMode === "cool_wcag";
            const isLM = colorMode !== "mono_blue" && !isCW;
            const degT = pane.querySelector(".legend-degree-title");
            if (degT) degT.textContent = isCW ? L.legendCoolWcagTitle : (isLM ? L.legendLayerMultiTitle : L.legendDegreeTitle);
            const degS = pane.querySelector(".legend-degree-scale");
            if (degS) degS.textContent = isCW ? L.legendCoolWcagScale : (isLM ? L.legendLayerMultiScale : L.legendDegreeScale);
            const lf = pane.querySelector(".legend-focus");
            if (lf) lf.textContent = isCW ? L.legendFocusCoolWcag : (isLM ? L.legendFocusLayerMulti : L.legendFocus);
            const lc = pane.querySelector(".legend-ctx");
            if (lc) lc.textContent = L.legendCtx;
            const lpv = pane.querySelector(".legend-pillar-vert");
            if (lpv) lpv.textContent = L.legendPillarVert;
            const ls = pane.querySelector(".legend-socket");
            if (ls) ls.textContent = L.legendSocket;
            const lp = pane.querySelector(".legend-pierce");
            if (lp) lp.textContent = L.legendPierce;
            const ld = pane.querySelector(".legend-disp");
            if (ld) ld.textContent = L.legendDisp;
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
        const modes = new Set(active.map((view) => view.styleMode || "fill"));
        const sharedMode = modes.size === 1 ? Array.from(modes)[0] : null;
        for (const btn of UI.globalStyle.querySelectorAll(".mode-btn")) {
            btn.setAttribute("aria-pressed", String(btn.dataset.style === sharedMode));
        }
    }
    function syncColorModeControls() {
        if (!UI.colorMode) return;
        const activeColor = (colorMode === "mono_blue" || colorMode === "cool_wcag") ? colorMode : "layer_multi";
        for (const btn of UI.colorMode.querySelectorAll(".mode-btn")) {
            btn.setAttribute("aria-pressed", String(btn.dataset.color === activeColor));
        }
    }
    function syncDispGhostControl() {
        if (!UI.dispGhost) return;
        const hasAny = activeViews().some((v) => Boolean(v.data?.hasDisplacements));
        UI.dispGhost.disabled = !hasAny;
        UI.dispGhost.checked = hasAny ? dispGhostEnabled : false;
        const L = t();
        setAttr("chip-dispghost", "title", hasAny ? L.dispGhostTitle : L.dispGhostUnavailableTitle);
    }
    function syncZSpacingControls() {
        const active = activeViews();
        const L = t();
        const hasOverride = views.some((v) => v.zSpacingModeOverride !== null);
        const splitCompare = Boolean(
            views[0]?.data
            && views[1]?.data
            && !views[1].element.hidden
            && views[0].effectiveZSpacingMode() !== views[1].effectiveZSpacingMode(),
        );
        if (UI.zSpacingMode) {
            const activeGlobal = splitCompare
                ? null
                : (active.length === 1
                    ? active[0].effectiveZSpacingMode()
                    : (hasOverride ? (views[0].zSpacingModeOverride ?? zSpacingMode) : zSpacingMode));
            for (const btn of UI.zSpacingMode.querySelectorAll(".mode-btn")) {
                btn.setAttribute("aria-pressed", String(btn.dataset.zspacing === activeGlobal));
            }
        }
        const adaptiveView = active.find((v) => Boolean(v.data?.isNonUniformHeights))
            ?? active.find((v) => Boolean(v.data?.hasAdaptiveHeights))
            ?? null;
        if (UI.compareZSpacing) {
            UI.compareZSpacing.disabled = !adaptiveView;
            UI.compareZSpacing.setAttribute("aria-pressed", String(splitCompare));
        }
        if (UI.zSpacingInfo) {
            if (!active.length) {
                UI.zSpacingInfo.textContent = "";
            } else if (!adaptiveView) {
                UI.zSpacingInfo.textContent = L.zSpacingInfoFallback;
            } else {
                const range = computeDeltaHRange(adaptiveView.data);
                const minText = range ? fmt(range.minDh) : "1";
                const maxText = range ? fmt(range.maxDh) : "1";
                const anyNonUniform = active.some((v) => Boolean(v.data?.isNonUniformHeights));
                if (splitCompare) {
                    const modeA = views[0].effectiveZSpacingMode() === "adaptive" ? L.zSpacingAdaptive : L.zSpacingUniform;
                    const modeB = views[1].effectiveZSpacingMode() === "adaptive" ? L.zSpacingAdaptive : L.zSpacingUniform;
                    UI.zSpacingInfo.textContent = L.zSpacingInfoCompare(modeA, modeB, minText, maxText);
                } else if (active.some((v) => v.effectiveZSpacingMode() === "adaptive")) {
                    UI.zSpacingInfo.textContent = L.zSpacingInfoAdaptive(minText, maxText);
                } else if (!anyNonUniform) {
                    UI.zSpacingInfo.textContent = currentLang === "ja"
                        ? "等間隔表示 (H_ref 統一)"
                        : "Uniform spacing (H_ref scaled)";
                } else {
                    UI.zSpacingInfo.textContent = L.zSpacingInfoUniformAvail;
                }
            }
        }
    }
    function startAdaptiveCompare(labelOverrideB = "") {
        if (!views || !views[0]?.data) return;
        const hasA = Boolean(views[0].data.hasAdaptiveHeights);
        const hasB = Boolean(views[1]?.data?.hasAdaptiveHeights);
        if (!hasA && !hasB) return;
        if (!views[1].data) {
            if (!hasA || !views[0].rawPayload) return;
            const cloned = dataset(views[0].rawPayload, anonymizeLabels);
            views[1].customLabel = labelOverrideB || views[0].customLabel || views[0].rawFilename;
            views[1].setDataset(cloned, views[0].rawFilename, views[0].rawPayload, anonymizeLabels);
            views[0].zSpacingModeOverride = "uniform";
            views[1].zSpacingModeOverride = "adaptive";
            updateBounds(true);
            return;
        }
        if (hasB) {
            views[0].zSpacingModeOverride = "uniform";
            views[1].zSpacingModeOverride = "adaptive";
        } else {
            views[0].zSpacingModeOverride = "adaptive";
            views[1].zSpacingModeOverride = "uniform";
        }
        refresh();
        fit();
    }
    function clearPresetButtons() {
        if (UI.elevationPresets) {
            for (const btn of UI.elevationPresets.querySelectorAll(".preset-btn")) {
                btn.setAttribute("aria-pressed", "false");
            }
        }
        if (UI.azimuthPresets) {
            for (const btn of UI.azimuthPresets.querySelectorAll(".preset-btn")) {
                btn.setAttribute("aria-pressed", "false");
            }
        }
    }
    function cameraMatchesViewAngles(view, toleranceRad = 1e-3) {
        const dx = view.camera.position.x - view.controls.target.x;
        const dy = view.camera.position.y - view.controls.target.y;
        const dz = view.camera.position.z - view.controls.target.z;
        const dist = Math.hypot(dx, dy, dz);
        if (dist <= EPSILON) return true;
        const el = Math.asin(Math.max(-1, Math.min(1, dz / dist)));
        if (Math.abs(el - viewAngles.elevation) > toleranceRad) return false;
        const horiz = Math.hypot(dx, dy);
        if (horiz > EPSILON * dist) {
            const az = Math.atan2(dy, dx);
            const dAz = Math.atan2(Math.sin(az - viewAngles.azimuth), Math.cos(az - viewAngles.azimuth));
            if (Math.abs(dAz) > toleranceRad) return false;
        }
        return true;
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
        const st = state();
        if (!active.length) return bounds.height * st.step;
        return Math.max(...active.map((v) => v.heightToZ(bounds.height, st.step, st)));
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
        if (!cameraMatchesViewAngles(source)) clearPresetButtons();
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
                    const [x, y] = view.xy(member, edge.level);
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
        syncPresetButtons();
        refresh();
    }
    function frameHeroSelection(zoomMul = 1) {
        const active = activeViews();
        let box = null;
        for (const view of active) {
            const b = view.heroBounds();
            if (!b) continue;
            box = box
                ? {
                    minX: Math.min(box.minX, b.minX), maxX: Math.max(box.maxX, b.maxX),
                    minY: Math.min(box.minY, b.minY), maxY: Math.max(box.maxY, b.maxY),
                    minZ: Math.min(box.minZ, b.minZ), maxZ: Math.max(box.maxZ, b.maxZ),
                }
                : b;
        }
        if (!box) return;
        const { projW, projH } = projectedSpan((box.maxX - box.minX) / 2, (box.maxY - box.minY) / 2, Math.max(0.02, box.maxZ - box.minZ), 0.09);
        const camW = active[0].camera.right - active[0].camera.left;
        const camH = active[0].camera.top - active[0].camera.bottom;
        const zoom = Math.min(18, Math.max(1, Math.min(camW / projW, camH / projH) * 0.86)) * zoomMul;
        const totalZ = currentMaxZ();
        const distance = Math.max(2, Math.hypot(1, 1, totalZ) * 2);
        syncing = true;
        for (const view of views) {
            const target = view.controls.target.set((box.minX + box.maxX) / 2, (box.minY + box.maxY) / 2, (box.minZ + box.maxZ) / 2);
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
        const active = activeViews();
        const perView = active.map((view) => {
            const candidate = view.data.selectable.get(selected);
            const edges = Array.from(candidate?.edges ?? []).sort((a, b) => a.height - b.height);
            const heights = edges.map((e) => e.height);
            const minH = heights.length ? Math.min(...heights) : 0;
            const maxH = heights.length ? Math.max(...heights) : 0;
            const span = heights.length > 1 ? maxH - minH : 0;
            const physSpanVal = heights.length > 1
                ? view.baseHeight(maxH) - view.baseHeight(minH)
                : 0;
            const physSpan = view.effectiveZSpacingMode() === "adaptive" && Math.abs(physSpanVal - span) > 0.01
                ? fmt(physSpanVal)
                : "";
            const rangeText = heights.length
                ? (minH === maxH ? "L" + fmt(minH) : "L" + fmt(minH) + "–L" + fmt(maxH))
                : "";
            return { view, edges, span, physSpan, rangeText };
        });
        for (const { view, edges, span, physSpan, rangeText } of perView) {
            const heading = document.createElement("p");
            heading.className = "detail-summary";
            heading.textContent = L.detailHeading(view.slot.toUpperCase(), edges.length, fmt(span), rangeText, physSpan);
            UI.details.append(heading);
        }
        for (const { view, edges } of perView) {
            if (!edges.length) continue;
            const group = document.createElement("details");
            group.className = "layer-group";
            const summary = document.createElement("summary");
            summary.textContent = L.detailEdgesToggle(view.slot.toUpperCase(), edges.length);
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
            group.append(summary, list);
            UI.details.append(group);
        }
    }
    function refresh() {
        if (!views) return;
        syncDispGhostControl();
        const settings = state();
        syncGlobalStyleButtons();
        syncColorModeControls();
        const active = activeViews();
        if (UI.exportPng) UI.exportPng.disabled = active.length === 0;
        for (const view of active) view.prepare(settings);
        syncZSpacingControls();
        updateDetails();
        requestRender();
    }
    function choose(key) {
        selected = selectable.has(key) ? key : null;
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
        for (const view of views) {
            view.state = st;
            view.rebuild(bounds, st.theme, st.fillet);
        }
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
            view.customLabel = meta.customLabel ?? "";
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

    views = ["a", "b"].map((slot) => new View(THREE, OrbitControls, slot, syncCamera, choose));
    const observer = new ResizeObserver(fit);
    for (const view of views) {
        observer.observe(view.stage);
        observer.observe(view.overview);
        const fileInput = byId("file-" + view.slot);
        fileInput.addEventListener("change", () => {
            const file = fileInput.files[0];
            fileInput.value = "";
            if (file) {
                view.zSpacingModeOverride = null;
                load(view, file.name, async () => JSON.parse(await file.text()));
            }
        });
        fileInput.disabled = false;
    }
    for (const btn of UI.globalStyle.querySelectorAll(".mode-btn")) {
        btn.addEventListener("click", () => {
            const mode = btn.dataset.style;
            for (const view of views) view.styleMode = mode;
            refresh();
        });
    }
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
    if (UI.zSpacingMode) {
        for (const btn of UI.zSpacingMode.querySelectorAll(".mode-btn")) {
            btn.addEventListener("click", () => {
                const mode = btn.dataset.zspacing;
                if (mode !== "uniform" && mode !== "adaptive") return;
                zSpacingMode = mode;
                for (const view of views) view.zSpacingModeOverride = null;
                refresh();
                fit();
            });
        }
    }
    if (UI.compareZSpacing) {
        UI.compareZSpacing.addEventListener("click", () => startAdaptiveCompare());
    }
    if (UI.colorMode) {
        for (const btn of UI.colorMode.querySelectorAll(".mode-btn")) {
            btn.addEventListener("click", () => {
                const mode = btn.dataset.color;
                if (mode !== "mono_blue" && mode !== "layer_multi" && mode !== "cool_wcag") return;
                colorMode = mode;
                refresh();
            });
        }
    }
    if (UI.lang) UI.lang.addEventListener("change", () => applyLanguage(UI.lang.value));
    if (UI.fillet) {
        UI.fillet.addEventListener("change", () => {
            filletEnabled = UI.fillet.checked;
            const st = state();
            for (const view of views) view.rebuild(bounds, st.theme, st.fillet);
            refresh();
        });
    }
    if (UI.pillars) UI.pillars.addEventListener("change", () => { pillarsEnabled = UI.pillars.checked; refresh(); });
    if (UI.hubPillars) UI.hubPillars.addEventListener("change", () => { hubPillarsEnabled = UI.hubPillars.checked; refresh(); });
    if (UI.cues) UI.cues.addEventListener("change", () => { cuesEnabled = UI.cues.checked; refresh(); });
    if (UI.pierce) UI.pierce.addEventListener("change", () => { pierceEnabled = UI.pierce.checked; refresh(); });
    if (UI.zghost) UI.zghost.addEventListener("change", () => { zghostEnabled = UI.zghost.checked; refresh(); });
    if (UI.dispGhost) UI.dispGhost.addEventListener("change", () => { dispGhostEnabled = UI.dispGhost.checked; refresh(); });
    if (UI.exportPng) {
        UI.exportPng.addEventListener("click", () => {
            try {
                const exported = [];
                for (const view of activeViews()) {
                    const info = view.exportPNG(2);
                    if (info) exported.push(info.filename + " (" + info.width + "×" + info.height + ")");
                }
                if (exported.length) notify(t().exportPngDone(exported), false);
            } catch (error) {
                notify(t().exportPngError(error?.message ?? String(error)), true);
            }
        });
    }
    UI.focusZoom.addEventListener("click", focusZoomSelection);
    UI.close.addEventListener("click", () => {
        views[0].zSpacingModeOverride = null;
        views[1].zSpacingModeOverride = null;
        views[1].revision++;
        views[1].loading = false;
        views[1].error = "";
        views[1].customLabel = "";
        views[1].setDataset(null, "", null, anonymizeLabels);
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
    if (params.get("lang") === "ja") applyLanguage("ja");
    else applyLanguage("en");
    if (params.get("anonymize") === "1") anonymizeLabels = true;
    if (params.get("chromeless") === "1" || params.get("hud") === "0") document.body.classList.add("chromeless");
    heroSpec = (params.get("hero") ?? "").trim();
    ghostEnabled = params.get("ghost") === "1";
    const hexParam = (key) => {
        const raw = (params.get(key) ?? "").trim().replace(/^#/, "");
        return /^[0-9a-fA-F]{6}$/.test(raw) ? "#" + raw.toLowerCase() : "";
    };
    heroColorParam = hexParam("herocolor");
    views[0].heroColorOverride = hexParam("herocolor_a");
    views[1].heroColorOverride = hexParam("herocolor_b");
    const ctxParam = Number.parseFloat(params.get("ctxpillars") ?? "");
    if (Number.isFinite(ctxParam) && ctxParam >= 0) ctxPillarScaleParam = Math.min(2, ctxParam);
    frameHeroParam = (params.get("framehero") ?? "").split(",").map((s) => s.trim()).filter(Boolean);
    const heroCountParam = Number.parseInt(params.get("herocount") ?? "", 10);
    if (Number.isFinite(heroCountParam) && heroCountParam > 0) heroCount = Math.min(12, heroCountParam);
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
    if (params.get("theme") === "dark") themeMode = "dark";
    document.documentElement.setAttribute("data-theme", state().theme);
    if (params.get("xray") === "1") xrayEnabled = true;
    if (params.get("cues") === "0") {
        cuesEnabled = false;
        if (UI.cues) UI.cues.checked = false;
    } else if (params.get("cues") === "1") {
        cuesEnabled = true;
        if (UI.cues) UI.cues.checked = true;
    }
    if (params.get("opaque") === "1") opaqueEnabled = true;
    if (params.get("fillet") === "0") {
        filletEnabled = false;
        if (UI.fillet) UI.fillet.checked = false;
    } else if (params.get("fillet") === "1") {
        filletEnabled = true;
        if (UI.fillet) UI.fillet.checked = true;
    }
    if (params.get("pillars") === "0") {
        pillarsEnabled = false;
        if (UI.pillars) UI.pillars.checked = false;
    } else if (params.get("pillars") === "1") {
        pillarsEnabled = true;
        if (UI.pillars) UI.pillars.checked = true;
    }
    if (params.get("hubpillars") === "1") {
        hubPillarsEnabled = true;
        if (UI.hubPillars) UI.hubPillars.checked = true;
    } else if (params.get("hubpillars") === "0") {
        hubPillarsEnabled = false;
        if (UI.hubPillars) UI.hubPillars.checked = false;
    }
    if (params.get("pierce") === "0") {
        pierceEnabled = false;
        if (UI.pierce) UI.pierce.checked = false;
    } else if (params.get("pierce") === "1") {
        pierceEnabled = true;
        if (UI.pierce) UI.pierce.checked = true;
    }
    if (params.get("zghost") === "1") {
        zghostEnabled = true;
        if (UI.zghost) UI.zghost.checked = true;
    }
    if (params.get("dispghost") === "1") {
        dispGhostEnabled = true;
        if (UI.dispGhost) UI.dispGhost.checked = true;
    } else if (params.get("dispghost") === "0") {
        dispGhostEnabled = false;
        if (UI.dispGhost) UI.dispGhost.checked = false;
    }
    const colorParam = params.get("color") ?? params.get("colormode");
    if (colorParam === "layer_multi" || colorParam === "mono_blue" || colorParam === "cool_wcag") {
        colorMode = colorParam;
    }
    if (params.get("framing") === "core") framingMode = "core";
    const styleParam = params.get("style");
    if (["fill", "outline", "focus"].includes(styleParam)) {
        for (const view of views) view.styleMode = styleParam;
    }
    const zSpacingParam = params.get("zspacing");
    if (zSpacingParam === "uniform" || zSpacingParam === "adaptive") {
        zSpacingMode = zSpacingParam;
    }
    const cageParam = params.get("cagemode");
    if (cageParam === "minimal" || cageParam === "ruler" || cageParam === "full" || cageParam === "none") {
        cageModeParam = cageParam;
    }
    if (params.get("bracket") === "simple") bracketStyleParam = "simple";
    else if (params.get("bracket") === "none") bracketStyleParam = "none";
    const hlRaw = (params.get("highlightedges") || "").trim();
    if (hlRaw) {
        for (const idTok of hlRaw.split(",")) {
            const clean = idTok.trim();
            if (clean) highlightEdgeSetParam.add(clean);
        }
    }
    const clampScale = (v, lo = 0.5, hi = 3.0) => (Number.isFinite(v) ? Math.min(hi, Math.max(lo, v)) : 1.0);
    if (params.has("outlinescale")) outlineScaleParam = clampScale(Number.parseFloat(params.get("outlinescale")));
    if (params.has("dotscale")) dotScaleParam = clampScale(Number.parseFloat(params.get("dotscale")));
    if (params.has("fillboost")) fillBoostParam = clampScale(Number.parseFloat(params.get("fillboost")), 0.4, 2.5);
    if (params.has("focusalpha")) {
        const fa = Number.parseFloat(params.get("focusalpha"));
        if (Number.isFinite(fa)) focusAlphaParam = Math.min(1.0, Math.max(0.05, fa));
    }
    if (params.has("focussat")) {
        const fs = Number.parseFloat(params.get("focussat"));
        if (Number.isFinite(fs)) focusSatParam = Math.min(1.5, Math.max(0.0, fs));
    }
    for (const view of views) {
        view.outlineScaleOverride = outlineScaleParam;
        view.dotScaleOverride = dotScaleParam;
    }
    if (params.get("cuelabels") === "0") cueLabelsParam = false;
    else if (params.get("cuelabels") === "1") cueLabelsParam = true;
    if (params.get("focuscolor") === "category") focusColorParam = "category";
    const fgRaw = params.get("focusgroups") || "";
    if (fgRaw) {
        for (const pair of fgRaw.split(",")) {
            const [eid, hex] = pair.split(":");
            const clean = (hex || "").trim().replace(/^#/, "");
            if (eid && /^[0-9a-fA-F]{6}$/.test(clean)) {
                focusGroupMapParam.set(eid.trim(), "#" + clean.toLowerCase());
            }
        }
    }
    const zSpacingAParam = params.get("zspacing_a");
    if (zSpacingAParam === "uniform" || zSpacingAParam === "adaptive") {
        views[0].zSpacingModeOverride = zSpacingAParam;
    }
    const zSpacingBParam = params.get("zspacing_b");
    if (zSpacingBParam === "uniform" || zSpacingBParam === "adaptive") {
        views[1].zSpacingModeOverride = zSpacingBParam;
    }

    const urlA = params.get("a");
    const urlB = params.get("b");
    const labelA = params.get("label_a") || "";
    const labelB = params.get("label_b") || "";

    const pagesBridge = globalThis.__PAGES_VIEWER_BRIDGE__;
    let initialA = urlA;
    let initialB = urlB;
    let initialLabelA = labelA;
    let initialLabelB = labelB;
    let initialMeta = null;
    if (pagesBridge && typeof pagesBridge.resolveInitial === "function") {
        initialMeta = await pagesBridge.resolveInitial(params);
        if (!initialA && initialMeta?.urlA) {
            initialA = initialMeta.urlA;
            initialLabelA = initialLabelA || initialMeta.labelA || "";
        }
        if (!initialB && initialMeta?.urlB) {
            initialB = initialMeta.urlB;
            initialLabelB = initialLabelB || initialMeta.labelB || "";
        }
        if (initialMeta?.zSpacingA && !views[0].zSpacingModeOverride) {
            views[0].zSpacingModeOverride = initialMeta.zSpacingA;
        }
        if (initialMeta?.zSpacingB && !views[1].zSpacingModeOverride) {
            views[1].zSpacingModeOverride = initialMeta.zSpacingB;
        }
    }
    const loads = [];
    if (initialA) loads.push(loadURL(views[0], initialA, { customLabel: initialLabelA }));
    if (initialB) loads.push(loadURL(views[1], initialB, { customLabel: initialLabelB }));
    await Promise.all(loads);

    if (params.get("compare_zspacing") === "1") {
        startAdaptiveCompare(labelB);
    }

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
    const zoomParam = Number.parseFloat(params.get("zoom") ?? "");
    const zoomMul = Number.isFinite(zoomParam) && zoomParam > 0 ? Math.min(8, zoomParam) : 1;
    if (vertexParam !== null) {
        const match = Array.from(selectable.values()).find((node) => String(node.id) === vertexParam);
        if (match) {
            choose(match.key);
            if (params.get("focuszoom") === "1") focusZoomSelection();
        }
    } else if (heroSpec && params.get("heroframe") === "1") {
        frameHeroSelection(zoomMul);
    } else if (zoomMul !== 1) {
        for (const view of views) {
            view.camera.zoom *= zoomMul;
            view.camera.updateProjectionMatrix();
        }
        requestRender();
    }
    if (pagesBridge && typeof pagesBridge.attach === "function") {
        pagesBridge.attach({
            loadSingleA: async (url, label, opts = {}) => {
                views[1].revision++;
                views[1].loading = false;
                views[1].error = "";
                views[1].customLabel = "";
                views[1].zSpacingModeOverride = null;
                views[1].setDataset(null, "", null, anonymizeLabels);
                views[0].zSpacingModeOverride = opts.zSpacingModeOverride ?? null;
                selected = null;
                for (const v of views) v.focusZoomed = false;
                await loadURL(views[0], url, { customLabel: label });
            },
            loadPair: async (aCfg, bCfg) => {
                views[0].zSpacingModeOverride = aCfg.zSpacingModeOverride ?? null;
                views[1].zSpacingModeOverride = bCfg.zSpacingModeOverride ?? null;
                selected = null;
                for (const v of views) v.focusZoomed = false;
                await Promise.all([
                    loadURL(views[0], aCfg.url, { customLabel: aCfg.label }),
                    loadURL(views[1], bCfg.url, { customLabel: bCfg.label }),
                ]);
            },
            closeB: () => UI.close.click(),
            clearSelection: () => choose(null),
            getLang: () => currentLang,
            resetView,
            applyViewAngles: (azVal, elVal) => {
                if (Number.isFinite(azVal)) viewAngles.azimuth = azVal * Math.PI / 180;
                if (Number.isFinite(elVal)) viewAngles.elevation = Math.min(89.5, Math.max(-89.5, elVal)) * Math.PI / 180;
                resetView();
            },
            selectVertexById: (id) => {
                const match = Array.from(selectable.values()).find((node) => String(node.id) === String(id));
                if (match) choose(match.key);
                return Boolean(match);
            },
            setSlice: (lowVal, highVal) => {
                UI.low.value = String(Math.min(Math.max(lowVal, 0), bounds.height));
                UI.high.value = String(Math.max(Math.min(highVal, bounds.height), Number(UI.low.value)));
                refresh();
            },
            getLoadedInfo: () => ({
                slotA: views[0].data ? {
                    url: views[0].rawFilename,
                    label: views[0].customLabel,
                    zSpacingMode: views[0].effectiveZSpacingMode(),
                    nodes: views[0].data.nodes.size,
                    edges: views[0].data.edges.length,
                    layers: views[0].data.levels.size,
                } : null,
                slotB: views[1].data ? {
                    url: views[1].rawFilename,
                    label: views[1].customLabel,
                    zSpacingMode: views[1].effectiveZSpacingMode(),
                    nodes: views[1].data.nodes.size,
                    edges: views[1].data.edges.length,
                    layers: views[1].data.levels.size,
                } : null,
            }),
        });
    }
    globalThis.__viewerReady = true;
}

launch().catch((error) => {
    notify(t().bootError(error.message), true);
});
