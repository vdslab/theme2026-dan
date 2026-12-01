import {contactsAt, makeFrame} from "../../polygon_trace_render.js";
import {backgroundStrokeColor, backgroundStrokeOpacity, drawAgendaView} from "../visnotes_agenda_c_01/trace_render.js";
import {buildReference} from "../../polygon_trace_scoring.mjs";
import {ELEVATION} from "./protocol.mjs";

const NS = "http://www.w3.org/2000/svg";
const CANDIDATE_LABELS = "ABCD";

function element(parent, tag, attrs, label) {
    const el = document.createElementNS(NS, tag);
    for (const [name, value] of Object.entries(attrs)) el.setAttribute(name, value);
    if (label) el.textContent = label;
    parent.append(el);
    return el;
}

export function drawSharing(svg, data, item) {
    const view = drawAgendaView(svg, data, {pair: item.pair, contextIds: item.context,
        representation: "proposed", style: item.style, focus: true, blind: true,
        markVertices: false, elevation: ELEVATION});
    return buildReference(data, item.pair, view);
}

export function drawTracing(svg, data, item) {
    const frame = makeFrame(data, {pair: item.candidates, elevation: ELEVATION});
    const scratch = document.createElementNS(NS, "svg");
    const view = drawAgendaView(scratch, data, {pair: item.candidates.slice(0, 2), contextIds: [],
        representation: "proposed", style: "outline", frame, blind: true, elevation: ELEVATION});
    svg.replaceChildren();
    const outline = element(svg, "g", {"stroke-linejoin": "round", "stroke-linecap": "round"});
    const candidates = new Set(item.candidates);
    const faces = [...item.context, ...item.candidates].sort((a, b) =>
        Number(candidates.has(a)) - Number(candidates.has(b)) || a - b);
    for (const id of faces) {
        const isCandidate = candidates.has(id);
        element(outline, "polygon", {points: view.facePoints(id).join(" "), fill: "none",
            stroke: isCandidate ? "#34545e" : backgroundStrokeColor(item.style),
            "stroke-width": isCandidate ? 2.1 : .85,
            "stroke-opacity": isCandidate ? 1 : backgroundStrokeOpacity(item.style),
            ...(isCandidate ? {"data-candidate": CANDIDATE_LABELS[item.candidates.indexOf(id)]} : {})});
    }

    const stops = contactsAt(data, item.vertex, "proposed");
    if (stops.length < 2) throw Error("追跡課題の柱に高さがありません。");
    const [x1, y1] = view.projectPoint(item.vertex, stops[0][1][0]);
    const [x2, y2] = view.projectPoint(item.vertex, stops.at(-1)[1][0]);
    element(svg, "line", {x1, x2, y1, y2, stroke: "white", "stroke-width": 6, "stroke-opacity": .82});
    element(svg, "line", {x1, x2, y1, y2, stroke: "#9f194b", "stroke-width": 3, "data-start-pillar": ""});

    const anchors = [];
    for (const [index, id] of item.candidates.entries()) {
        const vertices = [...new Set(data.edges.get(id).nodes)].map(vertex => view.projectPoint(vertex, id));
        const choices = vertices.map(([x, y]) => [Math.min(681, Math.max(19, x + 9)), Math.min(501, Math.max(19, y - 8))]);
        const cost = ([x, y]) => Math.max(0, 38 - Math.abs(x - x1)) +
            anchors.reduce((sum, [a, b]) => sum + Math.max(0, 35 - Math.hypot(x - a, y - b)), 0);
        choices.sort((a, b) => cost(a) - cost(b));
        const [x, y] = choices[0];
        anchors.push([x, y]);
        element(svg, "text", {x, y, fill: "#233e44", stroke: "white", "stroke-width": 4,
            "paint-order": "stroke", "stroke-linejoin": "round", "font-size": 17,
            "font-weight": 720, "text-anchor": "middle"}, CANDIDATE_LABELS[index]);
    }
}
