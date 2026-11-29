// The paper views use the same orthographic projection as make_visnotes_figures.py.
const NS = "http://www.w3.org/2000/svg";
const W = 700, H = 520;
const BLUE = "#006681", ORANGE = "#a54418", JOINT = "#9f194b";
let clipSequence = 0;

function element(parent, tag, attrs, label) {
    const el = document.createElementNS(NS, tag);
    for (const [key, value] of Object.entries(attrs)) el.setAttribute(key, value);
    if (label !== undefined) el.textContent = label;
    parent.append(el);
    return el;
}

export function prepareDataset(raw) {
    const vertices = new Map(), edges = new Map(), memberships = new Map();
    for (const [id, x, y] of raw.vertices) {
        if (vertices.has(id) || !Number.isFinite(x) || !Number.isFinite(y)) throw Error("頂点データが不正です。");
        vertices.set(id, [x,y]);
        memberships.set(id, []);
    }
    if (!vertices.size) throw Error("頂点がありません。");
    for (const [id, proposed, nodes] of raw.edges) {
        const firstFit = raw.first_fit[id];
        if (edges.has(id) || !Number.isInteger(proposed) || !Number.isInteger(firstFit)
            || !Array.isArray(nodes) || !nodes.every(n => vertices.has(n))) throw Error("辺データが不正です。");
        const members = [...new Set(nodes)];
        edges.set(id, {id, proposed, firstFit, nodes, members});
        for (const v of members) memberships.get(v).push(id);
    }
    const bounds = boundsOf([...vertices.values()]);
    const extent = Math.max(bounds.x1 - bounds.x0, bounds.y1 - bounds.y0, .000001);
    return {vertices, edges, memberships, extent, step: extent / 100};
}

function boundsOf(points) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [x,y] of points) {
        x0 = Math.min(x, x0); x1 = Math.max(x, x1);
        y0 = Math.min(y, y0); y1 = Math.max(y, y1);
    }
    return {x0, x1, y0, y1};
}

function level(edge, mode) { return mode === "firstFit" ? edge.firstFit : edge.proposed; }

function project(xy, z, step, mode, elevation) {
    const [x,y] = xy;
    if (mode === "top" || mode === "layers") return [x,-y];
    const pitch = elevation * Math.PI / 180;
    return [(y-x) * Math.SQRT1_2, Math.sin(pitch) * (x+y) * Math.SQRT1_2 - Math.cos(pitch) * z * step];
}

/** Fixed camera shared by all requested combinations of projection and style. */
export function makeFrame(data, {pair, focus = true, elevation = 35, modes = ["proposed"], zoom = 1}) {
    const faces = focus ? pair.map(i => data.edges.get(i)) : [...data.edges.values()];
    const reference = boundsOf(faces.flatMap(e => e.members.map(v => data.vertices.get(v))));
    const xyCenter = [(reference.x0+reference.x1)/2, (reference.y0+reference.y1)/2];
    const points = [];
    for (const mode of new Set(modes)) {
        for (const edge of faces) {
            for (const v of edge.members) {
                const [x,y] = data.vertices.get(v);
                points.push(project([x-xyCenter[0], y-xyCenter[1]], level(edge,mode), data.step, mode, elevation));
            }
        }
    }
    const bb = boundsOf(points);
    const width = modes.includes("layers") ? W/2 : W;
    const scale = Math.min((width-88)/Math.max(bb.x1-bb.x0, data.step),
        (H-92)/Math.max(bb.y1-bb.y0, data.step)) * zoom;
    return {xyCenter, cx:(bb.x0+bb.x1)/2, cy:(bb.y0+bb.y1)/2, scale};
}

export function contactsAt(data, vertex, mode) {
    const stops = new Map();
    for (const id of data.memberships.get(vertex) ?? []) {
        const z = level(data.edges.get(id), mode);
        if (!stops.has(z)) stops.set(z, []);
        stops.get(z).push(id);
    }
    return [...stops].sort(([a],[b]) => a-b);
}

/** SVG coordinates returned by projectPoint and facePoints are also the scoring coordinates. */
export function drawView(svg, data, options) {
    const {pair, representation: mode = "proposed", style = "outline", elevation = 35, focus = true,
        blind = false, contextIds, minLayer = -Infinity, maxLayer = Infinity, vertex = null} = options;
    const frame = options.frame ?? makeFrame(data, {pair, focus, elevation, modes: [mode]});
    const split = mode === "layers", width = split ? W/2 : W;
    const selected = pair.map(id => data.edges.get(id));
    const colFor = id => split && id === pair[1] ? 1 : 0;
    const position = (v,z,col) => {
        const [x,y] = data.vertices.get(v);
        const [u,w] = project([x-frame.xyCenter[0], y-frame.xyCenter[1]], z, data.step, mode, elevation);
        return [(col+.5)*width + (u-frame.cx)*frame.scale, H/2+(w-frame.cy)*frame.scale];
    };
    const projectPoint = (v,id) => position(v,level(data.edges.get(id),mode),colFor(id));
    const facePoints = id => data.edges.get(id).nodes.map(v => projectPoint(v,id));
    svg.replaceChildren();
    svg.setAttribute("viewBox", "0 0 700 520");
    const defs = element(svg,"defs",{});
    const source = contextIds == null ? [...data.edges.values()] :
        [...new Set([...pair,...contextIds])].map(id => data.edges.get(id)).filter(Boolean);
    const inRange = z => z >= minLayer && z <= maxLayer;
    const faces = source.filter(e => inRange(level(e,mode)) && e.members.length).sort((a,b) =>
        level(a,mode)-level(b,mode) || a.id-b.id);
    const visible = new Set();
    const orderedStops = blind ? [] : contactsAt(data, vertex, mode).filter(([z]) => inRange(z));
    const shownStops = split ? orderedStops.filter(([z])=>selected.some(e=>level(e,mode)===z)) : orderedStops;
    const highlighted = [];
    const marker = (g,p,index) => {
        const [x,y] = p, r=2.7;
        const outline = {stroke:index ? ORANGE:BLUE,fill:"white","stroke-width":1.3};
        if (index) element(g,"rect",{...outline,x:x-r,y:y-r,width:r*2,height:r*2});
        else element(g,"circle",{...outline,cx:x,cy:y,r});
    };
    for (let col=0; col<(split ? 2:1); col++) {
        const clipID = "trace-clip-" + (++clipSequence);
        const clip = element(defs,"clipPath",{id:clipID});
        element(clip,"rect",{x:width*col+1, y:0, width:width-2, height:H});
        const g = element(svg,"g",{"clip-path":"url(#"+clipID+")"});
        const plane = level(selected[col],mode);
        for (const edge of faces) {
            const z=level(edge,mode);
            if (split && z!==plane) continue;
            // Each small multiple presents exactly one target even for
            // two candidates assigned to the same layer.
            if (split && edge.id===pair[1-col]) continue;
            visible.add(edge.id);
            const index = pair.indexOf(edge.id), target = index>=0;
            const color = target ? (index ? ORANGE:BLUE) : "#687b83";
            const attr = {stroke:color,fill:"none","stroke-width":target ? (style==="outline" ? 2.5:1.7) : .85,
                "stroke-opacity":target ? 1:.46,"stroke-linejoin":"round","stroke-linecap":"round"};
            if (!blind) {attr["data-edge"]=edge.id;attr["data-layer"]=z;}
            if (target && style==="outline" && index===1) attr["stroke-dasharray"]="7 4";
            const ring = edge.members.length<3 ? edge.members : edge.nodes;
            const pts = ring.map(v => position(v,z,col));
            if (pts.length===1) {
                element(g,"circle",{...attr,cx:pts[0][0],cy:pts[0][1],r:target ? 4:2.2});
            } else if (pts.length===2) {
                element(g,"polyline",{...attr,points:pts.join(" "),"stroke-width":target ? 3.3:1.25});
            } else {
                element(g,"polygon",{...attr,points:pts.join(" "),fill:color,
                    "fill-opacity":target ? (style==="outline" ? .065:.47) : (style==="outline" ? 0:.15)});
            }
            if (target && (!split || index===col)) highlighted.push({index,pts,g,col});
        }
        if (!blind && vertex!=null && orderedStops.length) {
            const stops = split ? orderedStops.filter(([z])=>z===plane) : orderedStops;
            const nodes = stops.map(([z])=>position(vertex,z,col));
            if (nodes.length>1 && mode!=="top") {
                element(g,"line",{x1:nodes[0][0],y1:nodes[0][1],x2:nodes.at(-1)[0],y2:nodes.at(-1)[1],
                    stroke:JOINT,"stroke-width":2.5,"data-pillar":vertex});
            }
            for (const [i,p] of nodes.entries()) {
                element(g,"circle",{cx:p[0],cy:p[1],r:4.2,fill:"white",stroke:JOINT,"stroke-width":2,
                    "data-contact":vertex,"data-level":stops[i][0],"data-count":stops[i][1].length});
            }
        }
        if (split) {
            element(svg,"text",{x:col*width+12,y:24,"font-size":16,fill:"#34505d","font-weight":650},
                (col?"B":"A")+" の平面"+(blind?"":" · Z "+plane));
        }
    }
    if (split) element(svg,"line",{x1:width,y1:0,x2:width,y2:H,stroke:"#b6c5c8","stroke-width":1.25});
    for (const {index,pts,g,col} of highlighted) {
        if (style==="outline") for (const p of pts) marker(g,p,index);
        const edgeX=index ? Math.max(...pts.map(p=>p[0])) : Math.min(...pts.map(p=>p[0]));
        const anchor=pts.find(p=>p[0]===edgeX);
        const x=Math.min(Math.max(anchor[0]+(index?7:-7),col*width+38),(col+1)*width-38);
        element(g,"text",{x,y:Math.min(Math.max(anchor[1]-6,21),H-7),fill:index?ORANGE:BLUE,
            "font-size":17,"font-weight":720,"text-anchor":index?"start":"end",
            stroke:"white","stroke-width":4,"paint-order":"stroke","stroke-linejoin":"round"},
        blind ? (index?"B":"A") : "E"+pair[index]);
    }
    return {frame, projectPoint, facePoints, visibleEdges:visible.size, stops:shownStops};
}
