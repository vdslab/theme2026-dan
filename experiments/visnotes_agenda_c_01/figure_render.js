import { makeFrame } from "../../polygon_trace_render.js";
import { drawAgendaView } from "./trace_render.js";

const svgNS = "http://www.w3.org/2000/svg";
export const styles = { fill: "Filled faces", outline: "Highlighted outlines", dim: "Dimmed context" };
const targetColors = ["#006681", "#a54418"];
const pin = "#9f194b";

export function svgElement(parent, tag, attributes = {}, label) {
    const item = document.createElementNS(svgNS, tag);
    for (const [key, value] of Object.entries(attributes)) item.setAttribute(key, value);
    if (label !== undefined) item.textContent = label;
    parent.append(item);
    return item;
}

const level = (edge, representation) => representation === "firstFit" ? edge.firstFit : edge.proposed;

function crossesBox(start, end, left, top, right, bottom) {
    let low = 0, high = 1;
    for (const [axis, minimum, maximum] of [[0, left, right], [1, top, bottom]]) {
        const delta = end[axis] - start[axis];
        if (Math.abs(delta) < 1e-10) {
            if (start[axis] < minimum || start[axis] > maximum) return false;
            continue;
        }
        const a = (minimum - start[axis]) / delta, b = (maximum - start[axis]) / delta;
        low = Math.max(low, Math.min(a, b));
        high = Math.min(high, Math.max(a, b));
        if (high < low) return false;
    }
    return true;
}

function labelPositions(group, rings, pair, contacts) {
    const labels = [];
    for (const [index, ring] of rings.entries()) {
        const text = svgElement(group, "text", { fill: targetColors[index], "font-size": 35, "font-weight": 700,
            "paint-order": "stroke", stroke: "white", "stroke-width": 10, "stroke-linejoin": "round",
            "data-label": index }, `E${pair[index]}`);
        const preferredX = point => index === 0 ? point[0] : -point[0];
        const vertices = [...ring].sort((a, b) => preferredX(a) - preferredX(b));
        let best;
        for (const [vertexIndex, point] of vertices.entries()) {
            const [x, y] = point;
            for (const side of [-1, 1]) {
                for (const vertical of [-17, 42, -33, 58]) {
                    text.setAttribute("x", x + side * 14);
                    text.setAttribute("y", y + vertical);
                    text.setAttribute("text-anchor", side < 0 ? "end" : "start");
                    const box = text.getBBox();
                    const pad = 7;
                    const overlap = (a, b) => a.x - pad < b.x + b.width && a.x + a.width + pad > b.x &&
                        a.y - pad < b.y + b.height && a.y + a.height + pad > b.y;
                    const clip = box.x < pad || box.x + box.width > 700 - pad || box.y < pad || box.y + box.height > 520 - pad;
                    const covering = contacts.filter(([u, v]) => overlap(box, {x: u - 9, y: v - 9, width: 18, height: 18})).length;
                    const maskedSegments = rings.reduce((sum, boundary) => sum + boundary.filter((from, i) =>
                        crossesBox(from, boundary[(i + 1) % boundary.length], box.x - 5, box.y - 5,
                            box.x + box.width + 5, box.y + box.height + 5)).length, 0);
                    const score = 10000 * Number(clip) + 1000 * labels.filter(existing => overlap(box, existing)).length
                        + 1000 * covering + 100 * maskedSegments + vertexIndex + (side === (index ? 1 : -1) ? 0 : 3)
                        + Math.abs(vertical - 10) / 30;
                    if (!best || score < best.score) best = { box, score, point, side, vertical };
                }
            }
        }
        const [x, y] = best.point;
        const box = best.box;
        // A short leader ties the printed ID to the corresponding boundary end.
        const leader = svgElement(group, "line", { x1: x, y1: y, x2: Math.min(Math.max(x, box.x), box.x + box.width),
            y2: Math.min(Math.max(y, box.y), box.y + box.height), stroke: targetColors[index], "stroke-width": 1.4,
            opacity: .8, "data-leader": index });
        text.before(leader);
        text.setAttribute("x", x + best.side * 14);
        text.setAttribute("y", y + best.vertical);
        text.setAttribute("text-anchor", best.side < 0 ? "end" : "start");
        labels.push({ x: box.x, y: box.y, width: box.width, height: box.height });
    }
    return labels;
}

export function paperView(svg, data, options) {
    const { pair, vertex, style, representation = "proposed", elevation } = options;
    const mode = representation === "top" ? "top" : representation;
    const view = drawAgendaView(svg, data, { ...options, representation: mode, vertex: null, markVertices: false });
    const group = svg.querySelector("g");
    for (const label of group.querySelectorAll("text")) label.remove();
    const targets = pair.map(id => group.querySelector(`[data-edge="${id}"]`));
    const targetRings = pair.map(view.facePoints);
    for (const [index, target] of targets.entries()) {
        target.setAttribute("data-target", index);
        target.setAttribute("stroke-width", style === "fill" ? "3.8" : "4.8");
        if (index === 1) target.setAttribute("stroke-dasharray", "12 7");
        if (style === "dim") {
            // Preserve the target fill's original depth placement and lift its outline.
            const outline = target.cloneNode();
            outline.setAttribute("fill", "none");
            outline.setAttribute("stroke-width", "5.2");
            outline.removeAttribute("data-edge");
            target.setAttribute("stroke-opacity", "0");
            group.append(outline);
        }
    }
    let pillar = null;
    let contacts = [];
    if (vertex != null && pair.every(id => data.edges.get(id).members.includes(vertex))) {
        const levels = [...new Set(pair.map(id => level(data.edges.get(id), representation)))];
        const points = pair.map(id => view.projectPoint(vertex, id));
        contacts = [points[0]];
        if (mode !== "top" && levels.length === 2 && elevation < 90) {
            contacts.push(points[1]);
            pillar = points;
            const [[x1, y1], [x2, y2]] = points;
            svgElement(group, "line", { x1, y1, x2, y2, stroke: "white", "stroke-width": 8, "data-pillar": vertex });
            svgElement(group, "line", { x1, y1, x2, y2, stroke: pin, "stroke-width": 4.6, "data-pillar": vertex });
        }
        for (const [cx, cy] of contacts) {
            svgElement(group, "circle", { cx, cy, r: 9, fill: "white", stroke: pin, "stroke-width": 4.2, "data-contact": vertex });
        }
    }
    const labels = labelPositions(group, targetRings, pair, contacts);
    const shapes = [...group.querySelectorAll("[data-edge]")].map(shape => {
        const id = Number(shape.getAttribute("data-edge"));
        return { id, points: view.facePoints(id), size: data.edges.get(id).members.length,
            belongs: vertex !== null && data.edges.get(id).members.includes(vertex) };
    });
    return { pair, representation, style, elevation, vertex, frame: view.frame, targetRings, shapes, pillar, contacts, labels };
}

export function figureFrames(data, pair, elevation, modes) {
    const full = makeFrame(data, { pair, elevation, focus: false, modes });
    const crop = makeFrame(data, { pair, elevation, focus: true, modes, zoom: .86 });
    return { full, crop };
}
