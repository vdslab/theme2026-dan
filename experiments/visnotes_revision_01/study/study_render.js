import {
    CANDIDATE_STYLES,
    CONTEXT_STROKE,
    ELEVATION_DEG,
    PILLAR_COLOR,
    SVG_HEIGHT,
    SVG_WIDTH,
    Z_BASE,
} from "./study_protocol.js";

const NS = "http://www.w3.org/2000/svg";
let clipCounter = 0;

function el(parent, tag, attrs = {}, text = undefined) {
    const node = document.createElementNS(NS, tag);
    for (const [key, val] of Object.entries(attrs)) {
        if (val !== undefined && val !== null) {
            node.setAttribute(key, String(val));
        }
    }
    if (text !== undefined) node.textContent = text;
    parent.append(node);
    return node;
}

export function projectPointWorld(dx, dy, z, step) {
    const angle = (ELEVATION_DEG * Math.PI) / 180;
    const u = (dy - dx) * Math.SQRT1_2;
    const v = Math.sin(angle) * (dx + dy) * Math.SQRT1_2 - Math.cos(angle) * z * step;
    return [u, v];
}

export function layerOf(edge, condition) {
    return condition === "first_fit_25d" ? edge.firstFit : edge.proposed;
}

export function computeTargetBBox(data, targetFaceIds) {
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    let maxZ = 0;
    for (const fid of targetFaceIds) {
        const edge = data.edges.get(fid);
        maxZ = Math.max(maxZ, edge.firstFit, edge.proposed);
        for (const vid of edge.members) {
            const [x, y] = data.vertices.get(vid);
            minX = Math.min(minX, x);
            maxX = Math.max(maxX, x);
            minY = Math.min(minY, y);
            maxY = Math.max(maxY, y);
        }
    }
    const dx = Math.max(maxX - minX, data.step * 2.0);
    const dy = Math.max(maxY - minY, data.step * 2.0);
    const pad = Math.max(dx, dy) * 0.12;
    const gx0 = minX - pad;
    const gx1 = maxX + pad;
    const gy0 = minY - pad;
    const gy1 = maxY + pad;
    return {
        gx0, gx1, gy0, gy1,
        cxW: (gx0 + gx1) / 2.0,
        cyW: (gy0 + gy1) / 2.0,
        maxZ,
    };
}

export function make25DFrame(data, targetFaceIds) {
    const box = computeTargetBBox(data, targetFaceIds);
    const { gx0, gx1, gy0, gy1, cxW, cyW, maxZ } = box;
    let uMin = Infinity, uMax = -Infinity, vMin = Infinity, vMax = -Infinity;
    for (const x of [gx0, gx1]) {
        for (const y of [gy0, gy1]) {
            for (const z of [Z_BASE, maxZ]) {
                const [u, v] = projectPointWorld(x - cxW, y - cyW, z, data.step);
                uMin = Math.min(uMin, u);
                uMax = Math.max(uMax, u);
                vMin = Math.min(vMin, v);
                vMax = Math.max(vMax, v);
            }
        }
    }
    const scale = Math.min(
        (SVG_WIDTH - 110.0) / Math.max(uMax - uMin, data.step),
        (SVG_HEIGHT - 90.0) / Math.max(vMax - vMin, data.step),
    );
    const pcx = (uMin + uMax) / 2.0;
    const pcy = (vMin + vMax) / 2.0;
    const toSvg = (x, y, z) => {
        const [u, v] = projectPointWorld(x - cxW, y - cyW, z, data.step);
        return [SVG_WIDTH / 2.0 + (u - pcx) * scale, SVG_HEIGHT / 2.0 + (v - pcy) * scale];
    };
    return { box, scale, pcx, pcy, toSvg };
}

function make2DPanelProjector(box, rect) {
    const { gx0, gx1, gy0, gy1 } = box;
    const w = gx1 - gx0;
    const h = gy1 - gy0;
    const scale = Math.min((rect.w - 16) / w, (rect.h - 16) / h);
    const cx = rect.x + rect.w / 2.0;
    const cy = rect.y + rect.h / 2.0;
    const mx = (gx0 + gx1) / 2.0;
    const my = (gy0 + gy1) / 2.0;
    return (x, y) => [cx + (x - mx) * scale, cy - (y - my) * scale];
}

function polyPointsStr(pts) {
    return pts.map(([x, y]) => `${x.toFixed(2)},${y.toFixed(2)}`).join(" ");
}

function drawVertexMark(parent, [x, y], style) {
    if (style.symbol === "circle") {
        el(parent, "circle", {
            cx: x.toFixed(2), cy: y.toFixed(2), r: "2.8",
            fill: "#ffffff", stroke: style.color, "stroke-width": "1.6",
        });
    } else if (style.symbol === "square") {
        el(parent, "rect", {
            x: (x - 2.4).toFixed(2), y: (y - 2.4).toFixed(2), width: "4.8", height: "4.8",
            fill: "#ffffff", stroke: style.color, "stroke-width": "1.6",
        });
    }
}

function addViewportClip(svg, x, y, w, h) {
    const id = `study-clip-${++clipCounter}`;
    const defs = svg.querySelector("defs") ?? el(svg, "defs");
    const cp = el(defs, "clipPath", { id });
    el(cp, "rect", { x, y, width: w, height: h });
    return `url(#${id})`;
}

function draw2DGrid(parent, box, proj2D, showTicks = true) {
    const { gx0, gx1, gy0, gy1 } = box;
    for (let i = 0; i <= 4; i++) {
        const tx = gx0 + ((gx1 - gx0) * i) / 4.0;
        const ty = gy0 + ((gy1 - gy0) * i) / 4.0;
        const [xA, yA] = proj2D(tx, gy0);
        const [xB, yB] = proj2D(tx, gy1);
        el(parent, "line", {
            x1: xA.toFixed(2), y1: yA.toFixed(2), x2: xB.toFixed(2), y2: yB.toFixed(2),
            stroke: i === 0 || i === 4 ? "#cbd5e1" : "#e2e8f0",
            "stroke-width": i === 0 || i === 4 ? "1.0" : "0.75",
            "stroke-dasharray": i === 0 || i === 4 ? null : "3 3",
        });
        const [xC, yC] = proj2D(gx0, ty);
        const [xD, yD] = proj2D(gx1, ty);
        el(parent, "line", {
            x1: xC.toFixed(2), y1: yC.toFixed(2), x2: xD.toFixed(2), y2: yD.toFixed(2),
            stroke: i === 0 || i === 4 ? "#cbd5e1" : "#e2e8f0",
            "stroke-width": i === 0 || i === 4 ? "1.0" : "0.75",
            "stroke-dasharray": i === 0 || i === 4 ? null : "3 3",
        });
        if (showTicks && i >= 1 && i <= 3) {
            el(parent, "text", {
                x: xA.toFixed(2), y: (yA + 11).toFixed(2),
                fill: "#64748b", "font-size": "9.5", "text-anchor": "middle",
            }, `X${i}`);
            el(parent, "text", {
                x: (xC - 6).toFixed(2), y: (yC + 3).toFixed(2),
                fill: "#64748b", "font-size": "9.5", "text-anchor": "end",
            }, `Y${i}`);
        }
    }
}

function draw3DLayerPlate(parent, box, toSvg, z, { isBase = false, isTarget = false, labelText = null } = {}) {
    const { gx0, gx1, gy0, gy1 } = box;
    const corners = [
        toSvg(gx0, gy0, z),
        toSvg(gx1, gy0, z),
        toSvg(gx1, gy1, z),
        toSvg(gx0, gy1, z),
    ];
    el(parent, "polygon", {
        points: polyPointsStr(corners),
        fill: isBase ? "#f1f5f9" : isTarget ? "#ffffff" : "none",
        "fill-opacity": isBase ? "0.78" : isTarget ? "0.24" : "0",
        stroke: isBase ? "#94a3b8" : isTarget ? "#64748b" : "#cbd5e1",
        "stroke-width": isBase ? "1.15" : isTarget ? "1.0" : "0.65",
        "stroke-opacity": isBase ? "0.9" : isTarget ? "0.78" : "0.55",
    });

    if (isBase || isTarget) {
        for (let i = 1; i <= 3; i++) {
            const tx = gx0 + ((gx1 - gx0) * i) / 4.0;
            const ty = gy0 + ((gy1 - gy0) * i) / 4.0;
            const [ax, ay] = toSvg(tx, gy0, z);
            const [bx, by] = toSvg(tx, gy1, z);
            el(parent, "line", {
                x1: ax.toFixed(2), y1: ay.toFixed(2), x2: bx.toFixed(2), y2: by.toFixed(2),
                stroke: "#94a3b8", "stroke-width": "0.7",
                "stroke-opacity": isBase ? "0.45" : "0.28",
                "stroke-dasharray": "3 3",
            });
            const [cx, cy] = toSvg(gx0, ty, z);
            const [dx, dy] = toSvg(gx1, ty, z);
            el(parent, "line", {
                x1: cx.toFixed(2), y1: cy.toFixed(2), x2: dx.toFixed(2), y2: dy.toFixed(2),
                stroke: "#94a3b8", "stroke-width": "0.7",
                "stroke-opacity": isBase ? "0.45" : "0.28",
                "stroke-dasharray": "3 3",
            });
        }
    }

    // Leftmost corner is (gx1, gy0) because u = (y - x)/sqrt(2)
    const [lx, ly] = toSvg(gx1, gy0, z);
    if (labelText !== null) {
        el(parent, "line", {
            x1: (lx - 6).toFixed(2), y1: ly.toFixed(2),
            x2: lx.toFixed(2), y2: ly.toFixed(2),
            stroke: isTarget || isBase ? "#334155" : "#94a3b8",
            "stroke-width": isTarget ? "1.5" : "1.0",
        });
        el(parent, "text", {
            x: (lx - 9).toFixed(2), y: (ly + 3.5).toFixed(2),
            fill: isTarget ? "#1e293b" : "#64748b",
            "font-size": isTarget ? "10.5" : "9.5",
            "font-weight": isTarget ? "700" : "500",
            "text-anchor": "end",
        }, labelText);
    }
}

function placeLabels(svg, polygonsWithStyles, avoidPoints = [], minX = 28, maxX = SVG_WIDTH - 28, minY = 26, maxY = SVG_HEIGHT - 20) {
    const placed = [];
    for (const { pts, style } of polygonsWithStyles) {
        const cx = pts.reduce((s, p) => s + p[0], 0) / pts.length;
        const cy = pts.reduce((s, p) => s + p[1], 0) / pts.length;
        const candidates = [];
        for (const [vx, vy] of pts) {
            const dx = vx - cx;
            const dy = vy - cy;
            const norm = Math.hypot(dx, dy) || 1;
            const px = Math.min(maxX, Math.max(minX, vx + (dx / norm) * 14));
            const py = Math.min(maxY, Math.max(minY, vy + (dy / norm) * 14));
            candidates.push([px, py]);
        }
        candidates.sort((a, b) => {
            const penalty = ([x, y]) => {
                let p = 0;
                for (const [ax, ay] of avoidPoints) {
                    const d = Math.hypot(x - ax, y - ay);
                    if (d < 36) p += (36 - d) * 4;
                }
                for (const [lx, ly] of placed) {
                    const d = Math.hypot(x - lx, y - ly);
                    if (d < 38) p += (38 - d) * 6;
                }
                if (x < 68) p += (68 - x) * 2.5;
                return p;
            };
            return penalty(a) - penalty(b);
        });
        const [bx, by] = candidates[0];
        placed.push([bx, by]);
        el(svg, "text", {
            x: bx.toFixed(2), y: by.toFixed(2),
            fill: style.color,
            stroke: "#ffffff",
            "stroke-width": "4.5",
            "paint-order": "stroke",
            "stroke-linejoin": "round",
            "font-size": "15",
            "font-weight": "700",
            "text-anchor": "middle",
            "dominant-baseline": "central",
        }, style.label);
    }
}

export function drawSharingStimulus(svg, data, item, condition) {
    svg.replaceChildren();
    svg.setAttribute("viewBox", `0 0 ${SVG_WIDTH} ${SVG_HEIGHT}`);
    el(svg, "rect", { x: 0, y: 0, width: SVG_WIDTH, height: SVG_HEIGHT, fill: "#ffffff" });

    const [idA, idB] = item.pair;
    const styleA = CANDIDATE_STYLES[0];
    const styleB = CANDIDATE_STYLES[1];

    if (condition === "planar_2d") {
        const box = computeTargetBBox(data, item.pair);
        const rect = { x: 48, y: 34, w: SVG_WIDTH - 96, h: SVG_HEIGHT - 58 };
        const proj2D = make2DPanelProjector(box, rect);
        const clipUrl = addViewportClip(svg, rect.x, rect.y, rect.w, rect.h);

        el(svg, "rect", { x: rect.x, y: rect.y, width: rect.w, height: rect.h, fill: "#f8fafc", stroke: "#cbd5e1" });
        const gridGroup = el(svg, "g");
        draw2DGrid(gridGroup, box, proj2D, true);

        const ctxGroup = el(svg, "g", { "clip-path": clipUrl });
        for (const cid of item.context) {
            const pts = data.edges.get(cid).nodes.map((v) => proj2D(...data.vertices.get(v)));
            el(ctxGroup, "polygon", {
                points: polyPointsStr(pts),
                fill: "none",
                stroke: CONTEXT_STROKE,
                "stroke-width": "0.95",
                "stroke-opacity": "0.34",
            });
        }

        const fgGroup = el(svg, "g");
        const labeled = [];
        for (const [fid, style] of [[idA, styleA], [idB, styleB]]) {
            const edge = data.edges.get(fid);
            const pts = edge.nodes.map((v) => proj2D(...data.vertices.get(v)));
            el(fgGroup, "polygon", {
                points: polyPointsStr(pts),
                fill: style.color,
                "fill-opacity": "0.14",
                stroke: style.color,
                "stroke-width": "2.4",
                "stroke-dasharray": style.dash,
                "stroke-linejoin": "round",
                "data-target-face": style.label,
            });
            for (const vid of edge.members) {
                drawVertexMark(fgGroup, proj2D(...data.vertices.get(vid)), style);
            }
            labeled.push({ pts, style });
        }
        placeLabels(svg, labeled, [], rect.x + 18, rect.x + rect.w - 18, rect.y + 18, rect.y + rect.h - 18);
        return;
    }

    if (condition === "layered_2d") {
        const box = computeTargetBBox(data, item.pair);
        const allIds = [...item.context, idA, idB];
        const layers = [...new Set(allIds.map((fid) => data.edges.get(fid).proposed))].sort((a, b) => a - b);
        const n = layers.length;
        const cols = n <= 4 ? 2 : n <= 6 ? 3 : n <= 8 ? 4 : 5;
        const rows = Math.ceil(n / cols);
        const outer = { x: 18, y: 26, w: SVG_WIDTH - 36, h: SVG_HEIGHT - 42 };
        const gap = 10;
        const cellW = (outer.w - gap * (cols - 1)) / cols;
        const cellH = (outer.h - gap * (rows - 1)) / rows;

        el(svg, "text", {
            x: outer.x, y: 16, fill: "#475569", "font-size": "11.5", "font-weight": "600",
        }, "各層の 2D 平面図（共通 XY グリッド）");

        const labeled = [];
        layers.forEach((z, idx) => {
            const col = idx % cols;
            const row = Math.floor(idx / cols);
            const rx = outer.x + col * (cellW + gap);
            const ry = outer.y + row * (cellH + gap);
            const inner = { x: rx + 14, y: ry + 18, w: cellW - 22, h: cellH - 28 };
            const proj2D = make2DPanelProjector(box, inner);
            const clipUrl = addViewportClip(svg, rx + 1, ry + 1, cellW - 2, cellH - 2);

            el(svg, "rect", {
                x: rx.toFixed(2), y: ry.toFixed(2), width: cellW.toFixed(2), height: cellH.toFixed(2),
                rx: "5", fill: "#f8fafc", stroke: "#cbd5e1", "stroke-width": "1.1",
            });
            el(svg, "text", {
                x: (rx + 7).toFixed(2), y: (ry + 14).toFixed(2),
                fill: "#1e293b", "font-size": "11", "font-weight": "700",
                "data-layer-panel": String(z),
            }, `L${z}`);

            const g = el(svg, "g", { "clip-path": clipUrl });
            draw2DGrid(g, box, proj2D, false);

            for (const cid of item.context) {
                const edge = data.edges.get(cid);
                if (edge.proposed !== z) continue;
                const pts = edge.nodes.map((v) => proj2D(...data.vertices.get(v)));
                el(g, "polygon", {
                    points: polyPointsStr(pts),
                    fill: "none", stroke: CONTEXT_STROKE, "stroke-width": "0.9", "stroke-opacity": "0.38",
                });
            }
            for (const [fid, style] of [[idA, styleA], [idB, styleB]]) {
                const edge = data.edges.get(fid);
                if (edge.proposed !== z) continue;
                const pts = edge.nodes.map((v) => proj2D(...data.vertices.get(v)));
                el(g, "polygon", {
                    points: polyPointsStr(pts),
                    fill: style.color, "fill-opacity": "0.16",
                    stroke: style.color, "stroke-width": "2.2", "stroke-dasharray": style.dash,
                    "stroke-linejoin": "round",
                    "data-target-face": style.label,
                });
                for (const vid of edge.members) {
                    drawVertexMark(g, proj2D(...data.vertices.get(vid)), style);
                }
                labeled.push({
                    pts,
                    style,
                    bounds: [rx + 18, rx + cellW - 14, ry + 20, ry + cellH - 14],
                });
            }
        });
        for (const itemLabel of labeled) {
            const [x0, x1, y0, y1] = itemLabel.bounds;
            placeLabels(svg, [{ pts: itemLabel.pts, style: itemLabel.style }], [], x0, x1, y0, y1);
        }
        return;
    }

    // 2.5D Oblique Conditions: first_fit_25d or proposed_25d
    const frame = make25DFrame(data, item.pair);
    const { box, toSvg } = frame;
    const clipUrl = addViewportClip(svg, 12, 12, SVG_WIDTH - 24, SVG_HEIGHT - 24);
    const zA = layerOf(data.edges.get(idA), condition);
    const zB = layerOf(data.edges.get(idB), condition);
    const targetZSet = new Set([zA, zB]);

    // 1. Base XY floor plane (z = Z_BASE) + 2D footprints
    const baseGroup = el(svg, "g", { "data-base-footprint": "" });
    draw3DLayerPlate(baseGroup, box, toSvg, Z_BASE, { isBase: true, labelText: "底面XY" });
    for (const cid of item.context) {
        const pts = data.edges.get(cid).nodes.map((v) => toSvg(...data.vertices.get(v), Z_BASE));
        el(baseGroup, "polygon", {
            points: polyPointsStr(pts),
            fill: "none", stroke: CONTEXT_STROKE, "stroke-width": "0.7", "stroke-opacity": "0.16",
            "clip-path": clipUrl,
        });
    }
    for (const [fid, style] of [[idA, styleA], [idB, styleB]]) {
        const pts = data.edges.get(fid).nodes.map((v) => toSvg(...data.vertices.get(v), Z_BASE));
        el(baseGroup, "polygon", {
            points: polyPointsStr(pts),
            fill: style.color, "fill-opacity": "0.06",
            stroke: style.color, "stroke-width": "1.35", "stroke-opacity": "0.48",
            "stroke-dasharray": style.dash, "stroke-linejoin": "round",
            "data-footprint": style.label,
        });
    }

    // 2. Vertical bounding box rails
    const maxRailZ = Math.max(box.maxZ, zA, zB);
    const railGroup = el(svg, "g", { "data-layer-rails": "" });
    for (const x of [box.gx0, box.gx1]) {
        for (const y of [box.gy0, box.gy1]) {
            const [bx, by] = toSvg(x, y, Z_BASE);
            const [tx, ty] = toSvg(x, y, maxRailZ);
            el(railGroup, "line", {
                x1: bx.toFixed(2), y1: by.toFixed(2), x2: tx.toFixed(2), y2: ty.toFixed(2),
                stroke: "#cbd5e1", "stroke-width": "0.85", "stroke-dasharray": "3 3",
            });
        }
    }

    // 3. Back-to-front Z rendering
    const allFaces = [
        ...item.context.map((fid) => ({ fid, isTarget: false, style: null })),
        { fid: idA, isTarget: true, style: styleA },
        { fid: idB, isTarget: true, style: styleB },
    ];
    const occupiedZ = [...new Set([...allFaces.map((f) => layerOf(data.edges.get(f.fid), condition)), zA, zB])].sort((a, b) => a - b);

    const stackGroup = el(svg, "g");
    const labeled = [];
    for (const z of occupiedZ) {
        const isTargetLayer = targetZSet.has(z);
        if (z <= maxRailZ || isTargetLayer) {
            draw3DLayerPlate(stackGroup, box, toSvg, z, {
                isTarget: isTargetLayer,
                labelText: isTargetLayer || z === 0 || z === maxRailZ ? `L${z}` : "",
            });
        }
        // Context faces on layer z
        for (const entry of allFaces) {
            if (entry.isTarget) continue;
            const edge = data.edges.get(entry.fid);
            if (layerOf(edge, condition) !== z) continue;
            const pts = edge.nodes.map((v) => toSvg(...data.vertices.get(v), z));
            el(stackGroup, "polygon", {
                points: polyPointsStr(pts),
                fill: "none", stroke: CONTEXT_STROKE, "stroke-width": "0.9", "stroke-opacity": "0.30",
                "clip-path": clipUrl,
            });
        }
        // Target faces on layer z
        for (const entry of allFaces) {
            if (!entry.isTarget) continue;
            const edge = data.edges.get(entry.fid);
            if (layerOf(edge, condition) !== z) continue;
            const pts = edge.nodes.map((v) => toSvg(...data.vertices.get(v), z));
            el(stackGroup, "polygon", {
                points: polyPointsStr(pts),
                fill: entry.style.color, "fill-opacity": "0.16",
                stroke: entry.style.color, "stroke-width": "2.4",
                "stroke-dasharray": entry.style.dash, "stroke-linejoin": "round",
                "data-target-face": entry.style.label,
            });
            for (const vid of edge.members) {
                drawVertexMark(stackGroup, toSvg(...data.vertices.get(vid), z), entry.style);
            }
            labeled.push({ pts, style: entry.style });
        }
    }
    placeLabels(svg, labeled);
}

export function drawTracingStimulus(svg, data, item, condition) {
    svg.replaceChildren();
    svg.setAttribute("viewBox", `0 0 ${SVG_WIDTH} ${SVG_HEIGHT}`);
    el(svg, "rect", { x: 0, y: 0, width: SVG_WIDTH, height: SVG_HEIGHT, fill: "#ffffff" });

    const frame = make25DFrame(data, item.candidates);
    const { box, toSvg } = frame;
    const clipUrl = addViewportClip(svg, 12, 12, SVG_WIDTH - 24, SVG_HEIGHT - 24);

    const [vx, vy] = data.vertices.get(item.vertex);
    const incidentIds = data.memberships.get(item.vertex) ?? [];
    const socketLayers = [...new Set(incidentIds.map((eid) => layerOf(data.edges.get(eid), condition)))].sort((a, b) => a - b);
    const socketSet = new Set(socketLayers);
    const minSocketZ = socketLayers[0];
    const maxSocketZ = socketLayers[socketLayers.length - 1];

    // 1. Base XY floor plane & subtle footprints
    const baseGroup = el(svg, "g", { "data-base-footprint": "" });
    draw3DLayerPlate(baseGroup, box, toSvg, Z_BASE, { isBase: true, labelText: "底面XY" });
    for (const [idx, fid] of item.candidates.entries()) {
        const style = CANDIDATE_STYLES[idx];
        const pts = data.edges.get(fid).nodes.map((u) => toSvg(...data.vertices.get(u), Z_BASE));
        el(baseGroup, "polygon", {
            points: polyPointsStr(pts),
            fill: "none", stroke: style.color, "stroke-width": "1.0", "stroke-opacity": "0.26",
            "stroke-dasharray": style.dash, "clip-path": clipUrl,
        });
    }
    // Faint drop anchor from bottom socket down to base XY plane
    const [bxV, byV] = toSvg(vx, vy, Z_BASE);
    const [sxMin, syMin] = toSvg(vx, vy, minSocketZ);
    el(baseGroup, "line", {
        x1: bxV.toFixed(2), y1: byV.toFixed(2), x2: sxMin.toFixed(2), y2: syMin.toFixed(2),
        stroke: PILLAR_COLOR, "stroke-width": "1.1", "stroke-opacity": "0.28", "stroke-dasharray": "2 3",
    });
    el(baseGroup, "circle", {
        cx: bxV.toFixed(2), cy: byV.toFixed(2), r: "2.4",
        fill: PILLAR_COLOR, "fill-opacity": "0.35",
    });

    // 2. Vertical bounding rails
    const maxRailZ = Math.max(box.maxZ, maxSocketZ);
    const railGroup = el(svg, "g", { "data-layer-rails": "" });
    for (const x of [box.gx0, box.gx1]) {
        for (const y of [box.gy0, box.gy1]) {
            const [bx, by] = toSvg(x, y, Z_BASE);
            const [tx, ty] = toSvg(x, y, maxRailZ);
            el(railGroup, "line", {
                x1: bx.toFixed(2), y1: by.toFixed(2), x2: tx.toFixed(2), y2: ty.toFixed(2),
                stroke: "#cbd5e1", "stroke-width": "0.85", "stroke-dasharray": "3 3",
            });
        }
    }

    // 3. Interleaved back-to-front Z order for plates, dimmed context, candidates, pillar segments, and contact sockets
    const candLayers = new Set(item.candidates.map((fid) => layerOf(data.edges.get(fid), condition)));
    const allZ = [...new Set([
        ...item.context.map((fid) => layerOf(data.edges.get(fid), condition)),
        ...candLayers,
        ...socketLayers,
    ])].sort((a, b) => a - b);

    const stackGroup = el(svg, "g");
    const labeled = [];
    const pillarPoints = [];

    for (let i = 0; i < allZ.length; i++) {
        const z = allZ[i];
        const isSocketLayer = socketSet.has(z);
        const isCandLayer = candLayers.has(z);

        if (z <= maxRailZ || isCandLayer || isSocketLayer) {
            draw3DLayerPlate(stackGroup, box, toSvg, z, {
                isTarget: isSocketLayer,
                labelText: isSocketLayer || isCandLayer ? `L${z}` : "",
            });
        }

        // Dimmed light-background context polygons
        for (const cid of item.context) {
            const edge = data.edges.get(cid);
            if (layerOf(edge, condition) !== z) continue;
            const pts = edge.nodes.map((u) => toSvg(...data.vertices.get(u), z));
            el(stackGroup, "polygon", {
                points: polyPointsStr(pts),
                fill: "none",
                stroke: CONTEXT_STROKE,
                "stroke-width": "0.85",
                "stroke-opacity": "0.26",
                "clip-path": clipUrl,
            });
        }

        // Candidate faces on layer z (ordered strictly by slot index 0..3)
        for (let idx = 0; idx < item.candidates.length; idx++) {
            const fid = item.candidates[idx];
            const edge = data.edges.get(fid);
            if (layerOf(edge, condition) !== z) continue;
            const style = CANDIDATE_STYLES[idx];
            const pts = edge.nodes.map((u) => toSvg(...data.vertices.get(u), z));
            el(stackGroup, "polygon", {
                points: polyPointsStr(pts),
                fill: style.color,
                "fill-opacity": "0.10",
                stroke: style.color,
                "stroke-width": "2.4",
                "stroke-dasharray": style.dash,
                "stroke-linejoin": "round",
                "data-candidate": style.label,
            });
            labeled.push({ pts, style });
        }

        // Pillar shaft rising from z to nextZ inside [minSocketZ, maxSocketZ)
        if (z >= minSocketZ && z < maxSocketZ && i + 1 < allZ.length) {
            const nextZ = allZ[i + 1];
            const [x1, y1] = toSvg(vx, vy, z);
            const [x2, y2] = toSvg(vx, vy, nextZ);
            el(stackGroup, "line", {
                x1: x1.toFixed(2), y1: y1.toFixed(2), x2: x2.toFixed(2), y2: y2.toFixed(2),
                stroke: "#ffffff", "stroke-width": "6.0", "stroke-opacity": "0.85", "stroke-linecap": "butt",
            });
            el(stackGroup, "line", {
                x1: x1.toFixed(2), y1: y1.toFixed(2), x2: x2.toFixed(2), y2: y2.toFixed(2),
                stroke: PILLAR_COLOR, "stroke-width": "3.2", "stroke-linecap": "butt",
                "data-start-pillar": "",
            });
        }

        // Hollow white contact socket ONLY at layers where v actually attaches to an incident face
        if (isSocketLayer) {
            const [sx, sy] = toSvg(vx, vy, z);
            el(stackGroup, "circle", {
                cx: sx.toFixed(2), cy: sy.toFixed(2), r: "5.0",
                fill: "#ffffff",
                stroke: PILLAR_COLOR,
                "stroke-width": "2.5",
                "data-socket-layer": String(z),
            });
        }
    }

    for (let z = minSocketZ; z <= maxSocketZ; z++) {
        pillarPoints.push(toSvg(vx, vy, z));
    }
    placeLabels(svg, labeled, pillarPoints);
}

// Helper strictly for practice educational feedback (never called during main trials).
export function computePracticeFeedbackGeometry(data, item, condition) {
    const [idA, idB] = item.pair;
    const setA = new Set(data.edges.get(idA).members);
    const shared = data.edges.get(idB).members.filter((v) => setA.has(v));
    if (!shared.length) return { truth: "disjoint", points: [] };
    const v = shared[0];
    const [vx, vy] = data.vertices.get(v);
    if (condition === "planar_2d") {
        const box = computeTargetBBox(data, item.pair);
        const proj2D = make2DPanelProjector(box, { x: 48, y: 34, w: SVG_WIDTH - 96, h: SVG_HEIGHT - 58 });
        return { truth: "shared", points: [proj2D(vx, vy)] };
    }
    if (condition === "first_fit_25d" || condition === "proposed_25d") {
        const { toSvg } = make25DFrame(data, item.pair);
        const zA = layerOf(data.edges.get(idA), condition);
        const zB = layerOf(data.edges.get(idB), condition);
        return {
            truth: "shared",
            points: [toSvg(vx, vy, zA), toSvg(vx, vy, zB), toSvg(vx, vy, Z_BASE)],
        };
    }
    return { truth: "shared", points: [] };
}
