const byId = (id) => document.getElementById(id);
const UI = {
    status: byId("status"),
    panes: byId("panes"),
    low: byId("layer-low"),
    high: byId("layer-high"),
    spacing: byId("spacing"),
    spacingValue: byId("spacing-value"),
    query: byId("node-query"),
    results: byId("node-results"),
    details: byId("node-details"),
    clear: byId("clear-node"),
    close: byId("remove-b"),
    reset: byId("reset-view"),
    focusZoom: byId("focus-zoom"),
    all: byId("all-layers"),
    theme: byId("theme-mode"),
    xray: byId("xray-toggle"),
    cues: byId("cues-toggle"),
    globalStyle: byId("global-style"),
};

const FORMAT = new Intl.NumberFormat("ja-JP", { maximumFractionDigits: 3 });
const OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#009ADE", "#6A3D9A"];
const THEMES = {
    light: {
        clear: "#f8fafc",
        palette: ["#64748b", "#2563eb", "#0284c7", "#0d9488", "#4f46e5"],
        context: "#94a3b8",
        pillar: "#be123c",
        socketOuter: "#ffffff",
        socketCore: "#ffffff",
        pointIdle: "#475569",
        pointDim: "#94a3b8",
        cueFrame: "#cbd5e1",
        cueAxis: "#64748b",
        cueText: "#334155",
        cueFootprint: "#94a3b8",
        cueDrop: "#be123c",
        overviewFocus: "#be123c",
        overviewContext: "#cbd5e1",
        overviewIdle: "#94a3b8",
        overviewPoint: "#475569",
        overviewRay: "#0284c7",
    },
    dark: {
        clear: "#0b1120",
        palette: ["#60a5fa", "#38bdf8", "#2dd4bf", "#818cf8", "#c084fc"],
        context: "#475569",
        pillar: "#fde047",
        socketOuter: "#0b1120",
        socketCore: "#0b1120",
        pointIdle: "#cbd5e1",
        pointDim: "#64748b",
        cueFrame: "#334155",
        cueAxis: "#64748b",
        cueText: "#cbd5e1",
        cueFootprint: "#475569",
        cueDrop: "#fde047",
        overviewFocus: "#fde047",
        overviewContext: "#334155",
        overviewIdle: "#64748b",
        overviewPoint: "#94a3b8",
        overviewRay: "#38bdf8",
    },
};

const LAYER_STEP = 0.01;
const ANGLES = { azimuth: Math.PI / 4, elevation: 35 * Math.PI / 180 };
const EPSILON = 1e-8;

function dataset(payload) {
    if (!Array.isArray(payload?.nodes) || !Array.isArray(payload.hyperedges)) {
        throw new Error("nodes と hyperedges の配列が必要です。");
    }
    const validId = (id) => Number.isSafeInteger(id) || (typeof id === "string" && id.length > 0);
    const labelOf = (item) => {
        if (typeof item.label === "string") return item.label;
        return typeof item.name === "string" ? item.name : String(item.id);
    };
    const nodes = new Map();
    const selectable = new Map();
    for (const node of payload.nodes) {
        if (!validId(node?.id) || !Number.isFinite(node.x) || !Number.isFinite(node.y) || nodes.has(node.id)) {
            throw new Error("頂点 ID の重複または無効な座標があります。");
        }
        const label = labelOf(node);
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
            throw new Error("ハイパーエッジの ID、所属頂点、または高さが無効です。");
        }
        edgeIds.add(edge.id);
        const boundary = edge.nodes.map((id) => nodes.get(id));
        if (boundary.some((node) => !node)) throw new Error("存在しない頂点への参照があります。");
        const members = Array.from(new Set(boundary));
        const rounded = Math.round(edge.layer);
        const level = Math.abs(edge.layer - rounded) <= EPSILON ? rounded : edge.layer;
        const entry = { id: edge.id, label: labelOf(edge), level, members, boundary: members.length > 2 ? boundary : members };
        edges.push(entry);
        for (const node of members) node.edges.push(entry);
        min = Math.min(min, level);
        max = Math.max(max, level);
        maxDegree = Math.max(maxDegree, members.length);
    }
    if (!edges.length) min = max = 0;
    if (!Number.isFinite(max - min)) throw new Error("配置の高さ範囲が大きすぎます。");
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

function boundsOf(data) {
    const bounds = { left: Infinity, right: -Infinity, bottom: Infinity, top: -Infinity, degree: 1, height: 0 };
    for (const item of data) {
        bounds.degree = Math.max(bounds.degree, item.maxDegree);
        bounds.height = Math.max(bounds.height, item.maxHeight);
        for (const point of item.nodes.values()) {
            bounds.left = Math.min(bounds.left, point.x);
            bounds.right = Math.max(bounds.right, point.x);
            bounds.bottom = Math.min(bounds.bottom, point.y);
            bounds.top = Math.max(bounds.top, point.y);
        }
    }
    if (!Number.isFinite(bounds.left)) bounds.left = bounds.right = bounds.bottom = bounds.top = 0;
    const width = bounds.right - bounds.left;
    const height = bounds.top - bounds.bottom;
    if (!Number.isFinite(Math.max(width, height))) throw new Error("XY 座標の範囲が大きすぎます。");
    const span = Math.max(width, height) || 1;
    return {
        ...bounds,
        midX: bounds.left + width / 2,
        midY: bounds.bottom + height / 2,
        span,
        halfX: width / (2 * span),
        halfY: height / (2 * span),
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

function makeLine(THREE, points, color, opacity, closed = false, dashed = false) {
    const geometry = new THREE.BufferGeometry().setFromPoints(points);
    const material = dashed
        ? new THREE.LineDashedMaterial({ color, transparent: true, opacity, depthWrite: false, dashSize: 0.012, gapSize: 0.008 })
        : new THREE.LineBasicMaterial({ color, transparent: true, opacity, depthWrite: false });
    const line = closed ? new THREE.LineLoop(geometry, material) : new THREE.Line(geometry, material);
    if (dashed) line.computeLineDistances();
    return line;
}

function makeMesh(THREE, geometry, color, opacity, vertexColors = false) {
    const material = new THREE.MeshBasicMaterial({
        color: vertexColors ? 0xffffff : color,
        vertexColors,
        transparent: true,
        opacity,
        side: THREE.DoubleSide,
        depthWrite: false,
        forceSinglePass: true,
    });
    return new THREE.Mesh(geometry, material);
}

function triangleGeometry(THREE, points, triangles) {
    const geometry = new THREE.BufferGeometry().setFromPoints(points);
    geometry.setIndex(triangles.flat());
    return geometry;
}

/**
 * Build a single-Mesh contact socket with white outer rim, colored ring, and inner core.
 * Keeping this as a single THREE.Mesh ensures 1 contact mesh per occupied layer.
 */
function makeContactSocketGeometry(THREE) {
    const segments = 20;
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

function makeTextSprite(THREE, text, colorHex) {
    const canvas = document.createElement("canvas");
    canvas.width = 128;
    canvas.height = 48;
    const ctx = canvas.getContext("2d");
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    ctx.font = "600 22px system-ui, 'Yu Gothic UI', sans-serif";
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    ctx.fillStyle = colorHex;
    ctx.fillText(text, canvas.width - 8, canvas.height / 2);
    const texture = new THREE.CanvasTexture(canvas);
    texture.needsUpdate = true;
    const material = new THREE.SpriteMaterial({ map: texture, transparent: true, depthWrite: false });
    const sprite = new THREE.Sprite(material);
    sprite.scale.set(0.09, 0.034, 1);
    return sprite;
}

function glyphs(THREE, edge, xy, color) {
    const points = edge.boundary.map((node) => new THREE.Vector3(...xy(node), 0));
    if (!points.length) return { objects: [], outlineOnly: false, ring: [] };
    if (points.length === 1 || (points.length === 2 && points[0].equals(points[1]))) {
        const marker = makeMesh(THREE, new THREE.RingGeometry(0.0024, 0.0062, 18), color, 0.90);
        marker.position.x = points[0].x;
        marker.position.y = points[0].y;
        marker.userData.facePart = "glyph";
        return { objects: [marker], outlineOnly: false, ring: [points[0]] };
    }
    if (points.length === 2) {
        const [a, b] = points;
        const normal = new THREE.Vector3(a.y - b.y, b.x - a.x, 0).normalize().multiplyScalar(0.0024);
        const vertices = [a.clone().add(normal), b.clone().add(normal), b.clone().sub(normal), a.clone().sub(normal)];
        const ribbon = makeMesh(THREE, triangleGeometry(THREE, vertices, [[0, 1, 2], [0, 2, 3]]), color, 0.88);
        ribbon.userData.facePart = "glyph";
        return { objects: [ribbon], outlineOnly: false, ring: points };
    }
    const ring = points.filter((point, i) => i === 0 || !point.equals(points[i - 1]));
    if (ring.length > 1 && ring.at(-1).equals(ring[0])) ring.pop();
    const outline = makeLine(THREE, points, color, 0.85, true);
    outline.userData.facePart = "boundary";
    const polygon = ring.map(({ x, y }) => new THREE.Vector2(x, y));
    if (ring.length >= 3 && THREE.ShapeUtils.area(polygon) !== 0 && simpleRing(ring)) {
        const triangles = THREE.ShapeUtils.triangulateShape(polygon, []);
        if (triangles.length) {
            const fill = makeMesh(THREE, triangleGeometry(THREE, ring, triangles), color, 0.20);
            fill.userData.facePart = "fill";
            return { objects: [fill, outline], outlineOnly: false, ring };
        }
    }
    return { objects: [outline], outlineOnly: true, ring };
}

function release(group) {
    group.traverse((object) => {
        object.geometry?.dispose();
        if (object.material?.map) object.material.map.dispose();
        object.material?.dispose();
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
    const pad = 0.02;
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
    return { direct, neighborVertices, context };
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
        this.renderer.domElement.setAttribute("aria-label", "配置 " + slot.toUpperCase() + " の層配置図");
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
        this.highlight = new THREE.Group();
        this.cues = new THREE.Group();
        // Keep objects at index 0 and highlight at index 1 for external probe compatibility.
        this.scene.add(this.objects, this.highlight, this.cues);
        this.entries = [];
        this.points = [];
        this.levelPoints = [];
        this.pillarSegments = [];
        this.socketMeshes = [];
        this.layerFrames = [];
        this.footprintObjects = [];
        this.axisObjects = [];
        this.sortedHeights = [];
        this.ranks = new Map();
        this.bounds = boundsOf([]);
        this.revision = 0;
        this.data = null;
        this.loading = false;
        this.error = "";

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

    setDataset(data, name) {
        this.data = data;
        this.element.querySelector(".dataset").textContent = name;
        this.element.hidden = this.slot === "b" && !data;
    }

    rebuild(bounds, themeKey) {
        release(this.objects);
        release(this.highlight);
        release(this.cues);
        this.entries = [];
        this.points = [];
        this.levelPoints = [];
        this.pillarSegments = [];
        this.socketMeshes = [];
        this.layerFrames = [];
        this.footprintObjects = [];
        this.axisObjects = [];
        this.mapPoints = [];
        this.outlines = 0;
        this.bounds = bounds;
        if (!this.data) {
            this.element.querySelector(".counts").textContent = "";
            return;
        }
        const theme = THEMES[themeKey] ?? THEMES.light;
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
            const { objects, outlineOnly, ring } = glyphs(THREE, edge, this.xy, baseColor);
            for (const object of objects) this.objects.add(object);
            this.entries.push({ edge, rank: this.ranks.get(edge.height), objects, baseColor, ring });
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
                color: theme.pointIdle, size: 2.6, sizeAttenuation: false, transparent: true, opacity: 0.72, depthWrite: false,
            });
            const mesh = new THREE.Points(geometry, material);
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

    buildLayerCues(state, node, focusSet, theme) {
        release(this.cues);
        this.layerFrames = [];
        this.footprintObjects = [];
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
        const rectPoints = (z) => [
            new THREE.Vector3(minX, minY, z),
            new THREE.Vector3(maxX, minY, z),
            new THREE.Vector3(maxX, maxY, z),
            new THREE.Vector3(minX, maxY, z),
        ];

        // 1. Bottom z=0 reference plate and 2D projection footprints.
        const baseFrame = makeLine(THREE, rectPoints(-0.0005), theme.cueAxis, 0.28, true);
        this.cues.add(baseFrame);
        this.footprintObjects.push(baseFrame);

        // Subtle 2x2 floor grid on z=0.
        const midX = (minX + maxX) / 2;
        const midY = (minY + maxY) / 2;
        for (const seg of [
            [new THREE.Vector3(midX, minY, -0.0005), new THREE.Vector3(midX, maxY, -0.0005)],
            [new THREE.Vector3(minX, midY, -0.0005), new THREE.Vector3(maxX, midY, -0.0005)],
        ]) {
            const grid = makeLine(THREE, seg, theme.cueFrame, 0.35);
            this.cues.add(grid);
            this.footprintObjects.push(grid);
        }

        // 2D shadow footprints projected onto z=0.
        for (const { edge, ring } of this.entries) {
            if (!this.visible(edge.height) || ring.length < 2) continue;
            const isFocus = focusSet.has(edge);
            if (node && !isFocus) continue;
            if (!node && this.entries.length > 160) continue;
            const proj = ring.map((pt) => new THREE.Vector3(pt.x, pt.y, -0.0002));
            const footLine = makeLine(
                THREE,
                proj,
                node ? theme.cueFootprint : theme.cueFrame,
                node ? 0.32 : 0.14,
                ring.length > 2,
                Boolean(node),
            );
            this.cues.add(footLine);
            this.footprintObjects.push(footLine);
        }

        // 2. Per-layer horizontal reference plates / thin frames.
        const visibleHeights = this.sortedHeights.filter((height) => this.visible(height));
        const step = state.step;
        const frameAlpha = visibleHeights.length > 16 ? 0.14 : 0.24;
        for (const height of visibleHeights) {
            const frame = makeLine(THREE, rectPoints(0), theme.cueFrame, frameAlpha, true);
            frame.position.z = height * step;
            this.cues.add(frame);
            this.layerFrames.push({ height, rank: this.ranks.get(height) ?? 0, object: frame });
        }

        // 3. Vertical layer axis guide with ticks & layer labels.
        if (visibleHeights.length) {
            const axisX = minX;
            const axisY = maxY;
            const z0 = Math.min(0, visibleHeights[0]) * step;
            const z1 = visibleHeights.at(-1) * step;
            const axisLine = makeLine(
                THREE,
                [new THREE.Vector3(axisX, axisY, z0), new THREE.Vector3(axisX, axisY, z1)],
                theme.cueAxis,
                0.65,
            );
            this.cues.add(axisLine);
            this.axisObjects.push(axisLine);
            const labelStride = Math.max(1, Math.ceil(visibleHeights.length / 8));
            visibleHeights.forEach((height, idx) => {
                const z = height * step;
                const tick = makeLine(
                    THREE,
                    [new THREE.Vector3(axisX - 0.015, axisY, z), new THREE.Vector3(axisX + 0.01, axisY, z)],
                    theme.cueAxis,
                    0.55,
                );
                this.cues.add(tick);
                this.axisObjects.push(tick);
                if (idx % labelStride === 0 || idx === visibleHeights.length - 1) {
                    const sprite = makeTextSprite(THREE, "L" + FORMAT.format(height), theme.cueText);
                    sprite.position.set(axisX - 0.048, axisY, z);
                    this.cues.add(sprite);
                    this.axisObjects.push(sprite);
                }
            });
        }

        // 4. Drop guide from z=0 to bottom contact of the selected vertex.
        if (node) {
            const [nx, ny] = this.xy(node);
            const occupied = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
            const bottom = Math.max(occupied[0] ?? 0, state.low);
            const footRing = makeMesh(THREE, new THREE.RingGeometry(0.0022, 0.0048, 16), theme.cueDrop, 0.42);
            footRing.position.set(nx, ny, -0.0001);
            this.cues.add(footRing);
            this.footprintObjects.push(footRing);
            if (bottom > EPSILON) {
                const dropLine = makeLine(
                    THREE,
                    [new THREE.Vector3(nx, ny, 0), new THREE.Vector3(nx, ny, bottom * step)],
                    theme.cueDrop,
                    0.35,
                    false,
                    true,
                );
                this.cues.add(dropLine);
                this.footprintObjects.push(dropLine);
            }
        }
    }

    prepare(state) {
        if (!this.data) return;
        this.state = state;
        const theme = THEMES[state.theme] ?? THEMES.light;
        this.renderer.setClearColor(theme.clear, 1);
        const node = this.data.selectable.get(state.selected);
        const step = state.step;
        const style = this.styleSelect ? this.styleSelect.value : "fill";
        const outlineMode = style === "outline";
        const focusMode = style === "focus";

        const oneHop = node ? computeOneHopEdges(node, this.data.edges, this.xy) : null;
        const selectedEdges = oneHop ? oneHop.direct : new Set();
        const oneHopContext = oneHop ? oneHop.context : new Set();

        // Assign deterministic Okabe-Ito discrete colors to incident edges sorted by layer then id.
        const focusColors = new Map();
        if (node) {
            const sortedIncident = Array.from(selectedEdges).sort((a, b) => a.height - b.height || String(a.id).localeCompare(String(b.id)));
            sortedIncident.forEach((edge, idx) => {
                focusColors.set(edge, new this.THREE.Color(OKABE_ITO[idx % OKABE_ITO.length]));
            });
        }

        const contextColor = new this.THREE.Color(theme.context);
        let visibleEdgeCount = 0;
        const visibleLevels = new Set();
        for (const entry of this.entries) {
            const { edge, objects, baseColor } = entry;
            const inRange = this.visible(edge.height);
            const isFocus = selectedEdges.has(edge);
            const isOneHop = oneHopContext.has(edge);
            const edgeVisible = inRange && (!node || !focusMode || isFocus || isOneHop);
            if (edgeVisible) {
                visibleEdgeCount++;
                visibleLevels.add(edge.height);
            }
            const targetColor = !node ? baseColor : (isFocus ? focusColors.get(edge) : contextColor);
            for (const object of objects) {
                object.visible = edgeVisible;
                object.position.z = edge.height * step;
                object.material.color.copy(targetColor);
                const part = object.userData.facePart;
                if (!node) {
                    if (outlineMode) {
                        object.material.opacity = part === "fill" ? 0.035 : (part === "glyph" ? 0.72 : 0.68);
                    } else {
                        object.material.opacity = part === "fill" ? 0.20 : (part === "glyph" ? 0.90 : 0.85);
                    }
                } else if (isFocus) {
                    if (outlineMode) {
                        object.material.opacity = part === "fill" ? 0.08 : 1.0;
                    } else {
                        object.material.opacity = part === "fill" ? 0.24 : 1.0;
                    }
                } else if (focusMode) {
                    object.material.opacity = part === "fill" ? 0.07 : (part === "glyph" ? 0.30 : 0.26);
                } else if (outlineMode) {
                    // Explicit dimming when a vertex is selected in outline mode (Audit item 9).
                    object.material.opacity = part === "fill" ? 0.015 : (part === "glyph" ? 0.14 : 0.12);
                } else {
                    object.material.opacity = part === "fill" ? 0.075 : (part === "glyph" ? 0.18 : 0.14);
                }
            }
        }

        for (const { height, mesh } of this.levelPoints) {
            mesh.visible = this.visible(height) && (!node || !focusMode);
            mesh.position.z = height * step;
            mesh.material.color.set(node ? theme.pointDim : theme.pointIdle);
            mesh.material.opacity = node ? 0.10 : 0.70;
        }

        const heightUnit = this.data.integerLevels ? " 層" : " 高さ位置";
        const modeTag = (node && focusMode) ? " · 1-hop 抽出" : "";
        this.element.querySelector(".counts").textContent =
            FORMAT.format(visibleLevels.size) + " / " + FORMAT.format(this.data.levels.size) + heightUnit + " · "
            + FORMAT.format(visibleEdgeCount) + " 辺 / " + FORMAT.format(this.entries.length) + " 辺"
            + (this.outlines ? " · 輪郭のみ " + FORMAT.format(this.outlines) + " 面" : "") + modeTag;

        this.buildLayerCues(state, node, selectedEdges, theme);

        release(this.highlight);
        this.pillarSegments = [];
        this.socketMeshes = [];
        this.highlight.visible = Boolean(node);
        if (!node) return;

        const [x, y] = this.xy(node);
        const occupied = Array.from(new Set(node.edges.map((edge) => edge.height))).sort((a, b) => a - b);
        if (!occupied.length) occupied.push(0);
        const bottom = Math.max(occupied[0], state.low);
        const top = Math.min(occupied.at(-1), state.high);

        // Segment the vertical pillar at every layer height in [bottom, top] for natural back-to-front occlusion (Audit item 1).
        if (top - bottom > EPSILON) {
            const breaks = [bottom];
            for (const h of this.sortedHeights) {
                if (h > bottom + EPSILON && h < top - EPSILON) breaks.push(h);
            }
            breaks.push(top);
            for (let i = 0; i < breaks.length - 1; i++) {
                const lowerH = breaks[i];
                const upperH = breaks[i + 1];
                if (upperH - lowerH <= EPSILON) continue;
                const seg = makeLine(
                    this.THREE,
                    [new this.THREE.Vector3(x, y, lowerH * step), new this.THREE.Vector3(x, y, upperH * step)],
                    theme.pillar,
                    0.96,
                );
                seg.userData.lowerHeight = lowerH;
                seg.userData.upperHeight = upperH;
                this.highlight.add(seg);
                this.pillarSegments.push(seg);
            }
        }

        // Single-Mesh contact socket with white outer rim per occupied visible layer (Audit item 11).
        for (const height of occupied) {
            if (!this.visible(height)) continue;
            const socketGeom = makeContactSocketGeometry(this.THREE);
            recolorContactSocket(this.THREE, socketGeom, theme.socketOuter, theme.pillar, theme.socketCore);
            const socket = makeMesh(this.THREE, socketGeom, "#ffffff", 1, true);
            socket.position.set(x, y, height * step);
            socket.userData.height = height;
            this.highlight.add(socket);
            this.socketMeshes.push(socket);
        }
    }

    visible(height) {
        return height >= this.state.low - EPSILON && height <= this.state.high + EPSILON;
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

        for (const { height, rank, object } of this.layerFrames) {
            object.renderOrder = layerSlot(rank) * 10 + 0;
        }
        for (const obj of this.footprintObjects) {
            obj.renderOrder = topToBottom ? -10 : (count - 1) * 10 + 8;
        }
        for (const obj of this.axisObjects) {
            obj.renderOrder = count * 10 + 9;
        }
        for (const { rank, objects } of this.entries) {
            for (const object of objects) {
                const sub = object.userData.facePart === "fill" ? 1 : 2;
                object.renderOrder = layerSlot(rank) * 10 + sub;
            }
        }
        for (const { rank, mesh } of this.levelPoints) {
            mesh.renderOrder = layerSlot(rank) * 10 + 3;
        }

        if (this.state.xray) {
            for (const seg of this.pillarSegments) seg.renderOrder = 1e6;
            for (const sock of this.socketMeshes) sock.renderOrder = 1e6 + 1;
        } else {
            for (const seg of this.pillarSegments) {
                const backSlot = this.segmentBackSlot(seg.userData.lowerHeight, seg.userData.upperHeight, topToBottom);
                // Place each segment strictly after the back layer and before the front blocking layer.
                seg.renderOrder = backSlot * 10 + 6;
            }
            for (const sock of this.socketMeshes) {
                const slot = this.slotForHeight(sock.userData.height, topToBottom);
                sock.renderOrder = slot * 10 + 4;
            }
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
            ctx.beginPath();
            ctx.arc(...position(node), 4.0, 0, 2 * Math.PI);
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
            vector.set(x, y, height * this.state.step).project(this.camera);
            if (vector.z < -1 || vector.z > 1) continue;
            projected.push({ node, x: (vector.x + 1) * rect.width / 2, y: (1 - vector.y) * rect.height / 2, z: vector.z });
        }
        projected.sort((a, b) => a.z - b.z);
        return this.closest(projected, event.clientX - rect.left, event.clientY - rect.top, 10);
    }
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

    function visibleViews() { return views.filter((view) => !view.element.hidden); }
    function activeViews() { return visibleViews().filter((view) => view.data); }
    function state() {
        return {
            selected,
            low: UI.low.valueAsNumber || 0,
            high: UI.high.valueAsNumber || 0,
            step: LAYER_STEP * UI.spacing.valueAsNumber,
            theme: UI.theme.value === "dark" ? "dark" : "light",
            xray: UI.xray.checked,
            cues: UI.cues.checked,
        };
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
    function applyTheme() {
        const themeKey = UI.theme.value === "dark" ? "dark" : "light";
        document.documentElement.setAttribute("data-theme", themeKey);
        if (!views) return;
        for (const view of views) view.rebuild(bounds, themeKey);
        refresh();
    }
    function projectedSpan(hx, hy, totalZ, pad = 0.07) {
        const ax = hx + pad;
        const ay = hy + pad;
        const sinAz = Math.abs(Math.sin(ANGLES.azimuth));
        const cosAz = Math.abs(Math.cos(ANGLES.azimuth));
        const sinEl = Math.abs(Math.sin(ANGLES.elevation));
        const cosEl = Math.abs(Math.cos(ANGLES.elevation));
        const projW = 2 * (ax * sinAz + ay * cosAz);
        const projH = 2 * (ax * sinEl * cosAz + ay * sinEl * sinAz) + totalZ * cosEl;
        return { projW, projH };
    }
    function fit() {
        const panes = visibleViews().filter((view) => view.stage.clientWidth > 0 && view.stage.clientHeight > 0);
        if (!panes.length) return;
        const totalZ = bounds.height * state().step;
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
    function resetView() {
        fit();
        const totalZ = bounds.height * state().step;
        const distance = Math.max(2, Math.hypot(1, 1, totalZ) * 2);
        syncing = true;
        for (const view of views) {
            const target = view.controls.target.set(0, 0, totalZ / 2);
            view.camera.near = distance / 1000;
            view.camera.far = distance * 8;
            view.camera.position.set(
                target.x + distance * Math.cos(ANGLES.azimuth) * Math.cos(ANGLES.elevation),
                target.y + distance * Math.sin(ANGLES.azimuth) * Math.cos(ANGLES.elevation),
                target.z + distance * Math.sin(ANGLES.elevation),
            );
            view.camera.zoom = 1;
            view.camera.updateProjectionMatrix();
            view.controls.update();
        }
        syncing = false;
        requestRender();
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
        const step = state().step;
        for (const view of active) {
            const node = view.data.selectable.get(selectedKey);
            if (!node) continue;
            const { direct } = computeOneHopEdges(node, view.data.edges, view.xy);
            for (const edge of direct) {
                if (!view.visible(edge.height)) continue;
                const z = edge.height * step;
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
        const cx = (minX + maxX) / 2;
        const cy = (minY + maxY) / 2;
        const cz = (minZ + maxZ) / 2;
        const { projW, projH } = projectedSpan((maxX - minX) / 2, (maxY - minY) / 2, Math.max(0.02, maxZ - minZ), 0.02);
        const camW = active[0].camera.right - active[0].camera.left;
        const camH = active[0].camera.top - active[0].camera.bottom;
        const zoom = Math.min(18, Math.max(1, Math.min(camW / projW, camH / projH) * 0.92));
        const totalZ = bounds.height * step;
        const distance = Math.max(2, Math.hypot(1, 1, totalZ) * 2);
        syncing = true;
        for (const view of views) {
            const target = view.controls.target.set(cx, cy, cz);
            view.camera.position.set(
                target.x + distance * Math.cos(ANGLES.azimuth) * Math.cos(ANGLES.elevation),
                target.y + distance * Math.sin(ANGLES.azimuth) * Math.cos(ANGLES.elevation),
                target.z + distance * Math.sin(ANGLES.elevation),
            );
            view.camera.zoom = zoom;
            view.camera.updateProjectionMatrix();
            view.controls.update();
        }
        syncing = false;
        requestRender();
    }
    function updateResults() {
        const needle = UI.query.value.trim().toLocaleLowerCase("ja");
        const options = document.createDocumentFragment();
        for (const node of selectable.values()) {
            const label = node.label + " · ID " + String(node.id);
            if (!label.toLocaleLowerCase("ja").includes(needle) && node.key !== selected) continue;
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
            heading.textContent = "配置 " + view.slot.toUpperCase() + " · " + edges.length + " 辺 · スパン " + FORMAT.format(span);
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
                    summary.textContent = FORMAT.format(height) + " 層 · " + labels.length + " 辺";
                    const members = document.createElement("p");
                    members.textContent = labels.join("、");
                    group.append(summary, members);
                    UI.details.append(group);
                }
                const list = document.createElement("ul");
                list.className = "memberships";
                for (const edge of edges) {
                    const item = document.createElement("li");
                    const position = view.data.integerLevels ? FORMAT.format(edge.height) + " 層" : "高さ " + FORMAT.format(edge.height);
                    item.textContent = position + " · " + edge.label;
                    if (!view.visible(edge.height)) item.className = "muted";
                    list.append(item);
                }
                UI.details.append(list);
            }
        }
    }
    function refresh() {
        const settings = state();
        syncGlobalStyleButtons();
        for (const view of activeViews()) view.prepare(settings);
        updateDetails();
        requestRender();
    }
    function choose(key) {
        selected = selectable.has(key) ? key : null;
        updateResults();
        refresh();
    }
    function resetRange() {
        UI.low.value = 0;
        UI.high.value = bounds.height;
    }
    function updateBounds() {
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
        const themeKey = state().theme;
        for (const view of views) view.rebuild(bounds, themeKey);
        updateResults();
        resetView();
        refresh();
    }
    function updateStatus() {
        const errors = views.map((view) => view.error).filter(Boolean);
        const loading = views.filter((view) => view.loading).map((view) => view.slot.toUpperCase());
        const message = [...errors];
        if (loading.length) message.push("配置 " + loading.join("・") + " を読み込み中…");
        notify(message.join(" "), errors.length > 0);
    }
    async function load(view, filename, read) {
        const revision = ++view.revision;
        view.loading = true;
        view.error = "";
        updateStatus();
        try {
            const parsed = dataset(await read());
            if (revision !== view.revision) return;
            boundsOf([parsed, ...views.filter((other) => other !== view && other.data).map((other) => other.data)]);
            view.setDataset(parsed, filename);
            updateBounds();
        } catch (error) {
            if (revision === view.revision) view.error = "配置 " + view.slot.toUpperCase() + " を開けません。 " + error.message;
        } finally {
            if (revision === view.revision) {
                view.loading = false;
                updateStatus();
            }
        }
    }
    function loadURL(view, value) {
        return load(view, value, async () => {
            const url = new URL(value, window.location.href);
            if (url.origin !== window.location.origin || !/^https?:$/.test(url.protocol)) {
                throw new Error("同じ HTTP サーバー上の JSON を指定してください。");
            }
            const response = await fetch(url, { mode: "same-origin", redirect: "error" });
            if (!response.ok) throw new Error("JSON の取得に失敗しました (HTTP " + response.status + ")。");
            return response.json();
        });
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
    UI.theme.addEventListener("change", applyTheme);
    UI.xray.addEventListener("change", refresh);
    UI.cues.addEventListener("change", refresh);
    UI.focusZoom.addEventListener("click", focusZoomSelection);
    UI.close.addEventListener("click", () => {
        views[1].revision++;
        views[1].loading = false;
        views[1].error = "";
        views[1].setDataset(null, "");
        updateBounds();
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
        const center = bounds.height * state().step / 2;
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
    UI.query.addEventListener("input", updateResults);
    UI.results.addEventListener("change", () => choose(UI.results.value));
    UI.clear.addEventListener("click", () => choose(null));
    UI.reset.addEventListener("click", resetView);

    const params = new URLSearchParams(window.location.search);
    if (params.get("theme") === "dark") UI.theme.value = "dark";
    document.documentElement.setAttribute("data-theme", state().theme);
    if (params.get("xray") === "1") UI.xray.checked = true;
    if (params.get("cues") === "0") UI.cues.checked = false;
    const styleParam = params.get("style");
    if (["fill", "outline", "focus"].includes(styleParam)) {
        for (const view of views) view.styleSelect.value = styleParam;
    }

    const loads = [loadURL(views[0], params.get("a") || "layered_hypergraph.json")];
    if (params.has("b")) loads.push(loadURL(views[1], params.get("b")));
    await Promise.all(loads);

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
    notify("Three.js ビューアを起動できません。ローカル HTTP サーバー、WebGL 2、および vendor/three の読み込みを確認してください。 " + error.message, true);
});
