import { drawView } from "../../polygon_trace_render.js";

export function backgroundStrokeOpacity(style) {
    return style === "dim" ? .18 : .46;
}

export function backgroundStrokeColor(style) {
    return style === "dim" ? "#777c80" : "#687b83";
}

/** Apply the dimming treatment without changing the camera, faces or answer cues. */
export function drawAgendaView(svg, data, options) {
    const baseStyle = options.style === "fill" ? "fill" : "outline";
    const view = drawView(svg, data, { ...options, style: baseStyle });
    if (options.style === "dim") {
        for (const shape of svg.querySelectorAll(`[stroke="${backgroundStrokeColor("outline")}"]`)) {
            shape.setAttribute("stroke", backgroundStrokeColor("dim"));
            shape.setAttribute("stroke-opacity", backgroundStrokeOpacity("dim"));
        }
    }
    if (options.markVertices === false) {
        // The baseline puts small per-vertex circle and square marks in the target group.
        // Membership contacts have their own data-contact attribute and are preserved.
        for (const mark of svg.querySelectorAll('circle[fill="white"][r="2.7"], rect[fill="white"][width="5.4"]')) {
            mark.remove();
        }
    }
    return view;
}
