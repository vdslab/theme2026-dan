import { prepareDataset } from "../../polygon_trace_render.js";
import { figureFrames, paperView, styles, svgElement } from "./figure_render.js";
import { printVisibility } from "./visibility.js";

const $ = id => document.getElementById(id);
const source = "../../results/experiments/visnotes_polygon_trace_01/";
const paragraphs = {
    fig: "The first column projects directly to XY. Both 2.5D columns share the 45° azimuth, 35° elevation, and scale within each row. The lower row frames the same two papers. Hollow symbols denote their actual contacts. In these explanatory projections the pillar and contacts are drawn above the face geometry.",
    style: "Within each row the proposed placement, target faces, camera, crop, and scale are fixed. Solid and dashed strokes identify different target faces. Hollow symbols mark contacts with the annotated pillar, which is drawn over the faces in these explanatory projections.",
    blind: "Print at actual size or inspect at 100%. For each code, follow both marked boundaries. Record where you lose a boundary, whether each hollow contact is distinguishable from incidental crossings, and which labels overlap or obscure a line. Use the answer sheet without consulting the style key.",
};
const displayNames = { dblp: "Public TVCG", original: "Internal dense example" };

function element(parent, tag, text, className) {
    const item = document.createElement(tag);
    if (text) item.textContent = text;
    if (className) item.className = className;
    parent.append(item);
    return item;
}

function group(page, title, standalone = false) {
    element(page, "h2", title);
    return element(page, "div", null, standalone ? "single" : "grid");
}

function panel(container, code, label, data, options, records) {
    const figure = element(container, "figure");
    element(figure, "figcaption", label);
    const svg = svgElement(figure, "svg", { "aria-label": label, role: "img" });
    figure.id = code;
    const geometry = paperView(svg, data, options);
    records.push({ code, svg, ...geometry });
}

function renderFigure(pages, data, settings, records) {
    const { pair, vertex, elevation } = settings;
    const page = element(pages, "section", null, "paper");
    page.id = "figure-page";
    element(page, "h1", "Following one author across two papers");
    element(page, "p", `DBLP TVCG · E${pair[0]} and E${pair[1]} share V${vertex}`, "preamble");
    const modes = ["top", "firstFit", "proposed"];
    const frames = figureFrames(data, pair, elevation, modes);
    const names = ["Planar XY", "First-fit 2.5D", "Optimized 2.5D"];
    for (const [scope, description] of [["full", "Entire input"], ["crop", "Same papers at higher magnification"]]) {
        const row = group(page, description);
        for (const [index, representation] of modes.entries()) {
            panel(row, `figure-${scope}-${representation}`, names[index], data,
                { ...settings, representation, style: "outline", frame: frames[scope] }, records);
        }
    }
    element(page, "p", paragraphs.fig);
    const hubFaces = data.memberships.get(vertex).map(id => data.edges.get(id));
    const span = key => Math.max(...hubFaces.map(edge => edge[key])) - Math.min(...hubFaces.map(edge => edge[key]));
    element(page, "p", `Across all papers incident to V${vertex}, the column spans ${span("firstFit")} layers with first-fit and ${span("proposed")} layers with optimization.`);
    panel(group(page, "Same optimized placement with dimmed context", true), "figure-dim", "Optimized 2.5D", data,
        { ...settings, style: "dim", frame: frames.crop }, records);
}

function renderComparisons(pages, data, config, internal, blind, records) {
    for (const c of config.cases.filter(item => (item.dataset === "original") === internal)) {
        const page = element(pages, "section", null, "paper");
        page.id = c.id + "-page";
        const [a, b] = c.pair;
        element(page, "h1", `${displayNames[c.dataset]} · E${a} and E${b}`);
        element(page, "p", blind ? "Boundary review" : c.vertex === null ? "Pair with no shared vertex" : `Pair shares vertex V${c.vertex}`, "preamble");
        for (const [index, elevation] of config.camera.elevations.entries()) {
            const row = group(page, `Elevation ${elevation}°`);
            const frame = figureFrames(data, c.pair, elevation, ["proposed"]).crop;
            const order = blind ? config.blinded_orders[(index + Number(c.vertex === null)) % config.blinded_orders.length] : config.display_order;
            for (const [column, style] of order.entries()) {
                const shortCode = `${c.id[0].toUpperCase()}${c.vertex === null ? 2 : 1}-${elevation}-${column + 1}`;
                panel(row, `${c.id}-${elevation}-${style}`, blind ? shortCode : styles[style], data,
                    { ...c, style, elevation, frame }, records);
                records.at(-1).blindCode = blind ? shortCode : null;
            }
        }
        element(page, "p", blind ? paragraphs.blind : paragraphs.style);
    }
}

let drawIteration = 0;
async function start() {
    const iteration = ++drawIteration;
    const params = new URLSearchParams(location.search);
    const mode = $("document-type").value;
    const internal = mode === "internal";
    const pages = $("pages");
    document.body.classList.toggle("gray", $("gray").checked);
    document.body.dataset.ready = "false";
    $("status").hidden = true;
    try {
        const [config, data] = await Promise.all([
            fetch("./cases.json").then(response => response.json()),
            fetch(`${source}${internal ? "original" : "dblp"}.json`).then(response => response.json()).then(prepareDataset),
        ]);
        if (iteration !== drawIteration) return;
        pages.replaceChildren();
        const records = [];
        if (mode === "figure") renderFigure(pages, data, config.figure_1, records);
        else renderComparisons(pages, data, config, internal, $("blind").checked, records);
        if (params.has("measure")) {
            document.body.dataset.ready = "measuring";
            window.comparisonRecords = await Promise.all(records.map(async ({ svg, shapes, ...record }) => ({
                ...record, visibleShapeCount: shapes.length, visibility: await printVisibility(svg, record.targetRings),
            })));
        }
        if (iteration === drawIteration) document.body.dataset.ready = "true";
    } catch (error) {
        if (iteration !== drawIteration) return;
        $("status").hidden = false;
        $("status").textContent = `Could not render the selected comparison. ${error.message}`;
        document.body.dataset.ready = "error";
    }
}

const params = new URLSearchParams(location.search);
if (["figure", "public", "internal"].includes(params.get("mode"))) $("document-type").value = params.get("mode");
$("blind").checked = params.has("blind");
$("gray").checked = params.has("gray");
for (const id of ["document-type", "blind", "gray"]) $(id).addEventListener("change", start);
$("print").addEventListener("click", () => window.print());
start();
