"""Generate Fig. 1 Teaser: 1-hop Focus+Context (Planar 2D vs First-fit vs Proposed).

Reads a proposed solver layout JSON (and optionally a precomputed first-fit
layout JSON via --first-fit; otherwise computes deterministic greedy-input
via solve_layers_compact.py) and computes exact global & 1-hop metrics
including K, total pillar length B, hub span, and 3D non-member pillar
penetration P(z) via Shapely STRtree. Outputs publication-ready PNG & PDF
figures plus a provenance metrics JSON.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
from itertools import groupby
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon as MplPolygon
from shapely import STRtree
from shapely.geometry import LineString, Point, Polygon as ShapelyPolygon, box as shapely_box

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PROPOSED = ROOT / "results/experiments/visnotes_agenda_a_01/measure-01/dblp/full/seed-0/layout.json"
DEFAULT_OUT = Path(__file__).resolve().parent
AREA_TOLERANCE = 1e-9

OKABE_ITO = [
    "#0072B2",  # Blue
    "#D55E00",  # Vermilion
    "#009E73",  # Bluish Green
    "#CC79A7",  # Reddish Purple
    "#E69F00",  # Orange
    "#009ADE",  # Sky Blue
    "#6A3D9A",  # Deep Purple
]

SLATE_CTX = "#94a3b8"
SLATE_LINE = "#64748b"
FRAME_COLOR = "#94a3b8"
PILLAR_COLOR = "#be123c"
BG_COLOR = "#ffffff"
STAGE_BG = "#f8fafc"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def display_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return str(resolved.relative_to(ROOT.resolve())).replace("\\", "/")
    except ValueError:
        return str(resolved).replace("\\", "/")


def edge_ring_coords(nodes_by_id: dict[int, dict], edge: dict) -> list[tuple[float, float]]:
    """Extract deduplicated vertex coordinates matching solve_layers_compact.extract_face_geometry."""
    ring = [pt for pt, _ in groupby((float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"])) for u in edge["nodes"])]
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    return ring


def compute_first_fit(proposed_payload: dict) -> dict[int, int]:
    """Run solve_layers_compact.py --method greedy-input on layer-stripped input."""
    stripped = {
        "nodes": proposed_payload["nodes"],
        "hyperedges": [
            {"id": e["id"], "label": e.get("label", ""), "nodes": e["nodes"]}
            for e in proposed_payload["hyperedges"]
        ],
    }
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        in_p = td_path / "input.json"
        out_p = td_path / "ff.json"
        rep_p = td_path / "ff_report.json"
        in_p.write_text(json.dumps(stripped), encoding="utf-8")
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "solve_layers_compact.py"),
                str(in_p),
                str(out_p),
                "--report",
                str(rep_p),
                "--method",
                "greedy-input",
            ],
            cwd=str(ROOT),
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        ff_payload = json.loads(out_p.read_text(encoding="utf-8"))
        return {e["id"]: int(e["layer"]) for e in ff_payload["hyperedges"]}


def validate_layout_pair(proposed_payload: dict, first_fit_payload: dict) -> None:
    """Verify that first-fit and proposed layouts share identical vertices, coordinates, and hyperedges."""
    pr_nodes = proposed_payload["nodes"]
    ff_nodes = first_fit_payload["nodes"]
    if len(pr_nodes) != len(ff_nodes):
        raise ValueError(f"Vertex count mismatch: first-fit={len(ff_nodes)} vs proposed={len(pr_nodes)}")
    for fn, pn in zip(ff_nodes, pr_nodes):
        if fn["id"] != pn["id"]:
            raise ValueError(f"Vertex ID/order mismatch: {fn['id']} vs {pn['id']}")
        if not (math.isclose(float(fn["x"]), float(pn["x"]), rel_tol=1e-9, abs_tol=1e-9)
                and math.isclose(float(fn["y"]), float(pn["y"]), rel_tol=1e-9, abs_tol=1e-9)):
            raise ValueError(f"Coordinate mismatch on vertex {pn['id']}")
    pr_edges = proposed_payload["hyperedges"]
    ff_edges = first_fit_payload["hyperedges"]
    if len(pr_edges) != len(ff_edges):
        raise ValueError(f"Hyperedge count mismatch: first-fit={len(ff_edges)} vs proposed={len(pr_edges)}")
    for fe, pe in zip(ff_edges, pr_edges):
        if fe["id"] != pe["id"] or fe["nodes"] != pe["nodes"]:
            raise ValueError(f"Hyperedge mismatch on edge {pe['id']}")


def total_pillar_length(edges: list[dict], layer_map: dict[int, int]) -> int:
    by_node: dict[int, list[int]] = {}
    for e in edges:
        z = layer_map[e["id"]]
        for u in set(e["nodes"]):
            by_node.setdefault(u, []).append(z)
    return sum((max(zs) - min(zs)) for zs in by_node.values() if len(zs) >= 2)


def compute_pillar_penetration(
    nodes_by_id: dict[int, dict],
    edges: list[dict],
    layer_map: dict[int, int],
    hub_id: int | None = None,
) -> tuple[int, int, int]:
    """Compute global P(z), affected pillar count, and optional hub P(z) via Shapely STRtree."""
    incident: dict[int, list[int]] = defaultdict(list)
    valid_faces: list[tuple[int, ShapelyPolygon]] = []
    for edge_idx, edge in enumerate(edges):
        for u in set(edge["nodes"]):
            incident[u].append(edge_idx)
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            continue
        poly = ShapelyPolygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            valid_faces.append((edge_idx, poly))

    if not valid_faces:
        return 0, 0, 0

    tree = STRtree([poly for _, poly in valid_faces])
    global_p = 0
    affected_pillars = 0
    hub_p = 0

    for vid, inc_list in incident.items():
        if len(inc_list) < 2:
            continue
        v_layers = [layer_map[edges[idx]["id"]] for idx in inc_list]
        v_low, v_high = min(v_layers), max(v_layers)
        if v_low >= v_high:
            continue
        inc_set = set(inc_list)
        node = nodes_by_id[vid]
        hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
        cnt = 0
        for pos in hits:
            f_idx = valid_faces[int(pos)][0]
            if f_idx in inc_set:
                continue
            fz = layer_map[edges[f_idx]["id"]]
            if v_low <= fz <= v_high:
                cnt += 1
        global_p += cnt
        if cnt > 0:
            affected_pillars += 1
        if hub_id is not None and vid == hub_id:
            hub_p = cnt

    return global_p, affected_pillars, hub_p


def compute_overlap_violations(payload: dict, layer_map: dict[int, int]) -> int:
    """Count same-layer overlap violations using saved overlaps or Shapely fallback."""
    edges = payload["hyperedges"]
    if "overlaps" in payload and payload["overlaps"] is not None:
        return sum(1 for a, b in payload["overlaps"] if layer_map[edges[a]["id"]] == layer_map[edges[b]["id"]])
    nodes_by_id = {n["id"]: n for n in payload["nodes"]}
    valid_faces: list[tuple[int, ShapelyPolygon]] = []
    for idx, edge in enumerate(edges):
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            continue
        poly = ShapelyPolygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            valid_faces.append((idx, poly))
    if not valid_faces:
        return 0
    tree = STRtree([p for _, p in valid_faces])
    violations = 0
    for i, (idx_a, poly_a) in enumerate(valid_faces):
        za = layer_map[edges[idx_a]["id"]]
        for pos in tree.query(poly_a, predicate="intersects"):
            j = int(pos)
            if j <= i:
                continue
            idx_b = valid_faces[j][0]
            if za == layer_map[edges[idx_b]["id"]]:
                inter = poly_a.intersection(valid_faces[j][1])
                if inter.area > AREA_TOLERANCE:
                    violations += 1
    return violations


def resolve_hub_id(nodes_by_id: dict[int, dict], edges: list[dict], requested_hub_id: int | None) -> int:
    """Resolve hub vertex ID, preferring V103 on DBLP TVCG when unspecified or picking top hub."""
    degree: dict[int, int] = defaultdict(int)
    for edge in edges:
        for u in set(edge["nodes"]):
            degree[u] += 1
    if requested_hub_id is not None:
        if requested_hub_id not in nodes_by_id:
            raise ValueError(f"Requested hub_id {requested_hub_id} not found in nodes.")
        if degree[requested_hub_id] < 1:
            raise ValueError(f"Requested hub_id {requested_hub_id} has no incident hyperedges.")
        return requested_hub_id
    if 103 in nodes_by_id and degree[103] >= 2:
        return 103
    if not degree:
        raise ValueError("Graph has no incident hyperedges.")
    return max(nodes_by_id, key=lambda nid: (degree[nid], -nid))


def pct_delta(new: float, old: float) -> float | None:
    if old == 0:
        return None
    return round((new - old) / old * 100.0, 2)


def fmt_pct_str(new: float, old: float) -> str:
    val = pct_delta(new, old)
    if val is None:
        return "n/a"
    return f"{val:+.1f}%"


def project_ortho(x: float, y: float, z: float, az_deg: float = 45.0, el_deg: float = 35.0) -> tuple[float, float]:
    """Orthographic 2.5D projection matching viewer_visnotes.js camera basis (az=45 deg, el=35 deg)."""
    az = math.radians(az_deg)
    el = math.radians(el_deg)
    u = -x * math.sin(az) + y * math.cos(az)
    v = -x * math.sin(el) * math.cos(az) - y * math.sin(el) * math.sin(az) + z * math.cos(el)
    return u, v


def select_1hop(
    nodes_by_id: dict[int, dict],
    edges: list[dict],
    hub_id: int,
    pad_norm: float = 0.02,
):
    focus_edges = [e for e in edges if hub_id in e["nodes"]]
    if not focus_edges:
        raise ValueError(f"Hub vertex V{hub_id} has no incident hyperedges.")
    focus_ids = {e["id"] for e in focus_edges}
    nbr_verts = {u for e in focus_edges for u in e["nodes"]}

    all_xs = [float(n["x"]) for n in nodes_by_id.values()]
    all_ys = [float(n["y"]) for n in nodes_by_id.values()]
    xy_span = max(max(all_xs) - min(all_xs), max(all_ys) - min(all_ys)) or 1.0
    pad = pad_norm * xy_span

    xs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
    ys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
    f_minx, f_maxx = min(xs), max(xs)
    f_miny, f_maxy = min(ys), max(ys)

    ctx_edges = []
    for e in edges:
        if e["id"] in focus_ids:
            continue
        if any(u in nbr_verts for u in e["nodes"]):
            ctx_edges.append(e)
            continue
        exs = [float(nodes_by_id[u]["x"]) for u in e["nodes"]]
        eys = [float(nodes_by_id[u]["y"]) for u in e["nodes"]]
        if max(exs) >= f_minx - pad and min(exs) <= f_maxx + pad and max(eys) >= f_miny - pad and min(eys) <= f_maxy + pad:
            ctx_edges.append(e)

    focus_sorted = sorted(focus_edges, key=lambda e: (len(set(e["nodes"])), e["id"]))
    focus_colors = {e["id"]: OKABE_ITO[i % len(OKABE_ITO)] for i, e in enumerate(focus_sorted)}
    return focus_edges, ctx_edges, nbr_verts, focus_colors


def draw_global_overview(
    ax,
    nodes_by_id: dict,
    edges: list[dict],
    local_box: tuple[float, float, float, float],
    hub_id: int,
    input_name: str = "DBLP TVCG",
):
    """Draw compact overview of all vertices & edges with 1-hop crop box."""
    ax.set_facecolor(STAGE_BG)
    segs = []
    for e in edges:
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 2:
            for i in range(len(pts)):
                j = (i + 1) % len(pts)
                if len(pts) == 2 and i == 1:
                    break
                segs.append([pts[i], pts[j]])
    if segs:
        lc = LineCollection(segs, colors="#cbd5e1", linewidths=0.42, alpha=0.85, zorder=1)
        ax.add_collection(lc)
    all_x = [float(n["x"]) for n in nodes_by_id.values()]
    all_y = [float(n["y"]) for n in nodes_by_id.values()]
    ax.scatter(all_x, all_y, s=1.2, c="#94a3b8", alpha=0.65, linewidths=0, zorder=2)

    xmin, xmax, ymin, ymax = local_box
    rect = plt.Rectangle(
        (xmin, ymin), xmax - xmin, ymax - ymin,
        fill=True, facecolor="#0284c7", alpha=0.10, edgecolor="#0369a1", linewidth=1.35, zorder=3,
    )
    ax.add_patch(rect)
    hx, hy = float(nodes_by_id[hub_id]["x"]), float(nodes_by_id[hub_id]["y"])
    ax.scatter([hx], [hy], s=26, c=PILLAR_COLOR, edgecolors="#ffffff", linewidths=0.8, zorder=4)

    xy_span = max(max(all_x) - min(all_x), max(all_y) - min(all_y), 1e-6)
    pad = xy_span * 0.04
    ax.set_xlim(min(all_x) - pad, max(all_x) + pad)
    ax.set_ylim(min(all_y) - pad, max(all_y) + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)
    ax.set_title(
        f"Full {input_name}\n({len(nodes_by_id):,} V, {len(edges):,} E)",
        fontsize=8.4,
        fontweight="bold",
        color="#0f172a",
        pad=5,
    )


def draw_planar_2d(
    ax,
    nodes_by_id: dict,
    focus_edges: list[dict],
    ctx_edges: list[dict],
    focus_colors: dict[int, str],
    hub_id: int,
    box: tuple[float, float, float, float],
):
    ax.set_facecolor(STAGE_BG)
    for e in ctx_edges:
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor=SLATE_CTX, edgecolor=SLATE_LINE, alpha=0.075, linewidth=0.65, zorder=2))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=SLATE_LINE, alpha=0.34, linewidth=0.75, zorder=2))
        elif len(pts) == 2:
            ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=SLATE_LINE, alpha=0.34, lw=0.9, zorder=2)

    for e in focus_edges:
        col = focus_colors[e["id"]]
        pts = edge_ring_coords(nodes_by_id, e)
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor=col, edgecolor="none", alpha=0.18, zorder=4))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=col, alpha=0.92, linewidth=1.45, zorder=5))
        elif len(pts) == 2:
            ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=col, alpha=0.95, lw=2.3, solid_capstyle="round", zorder=5)

    local_nodes = {u for e in (focus_edges + ctx_edges) for u in e["nodes"]}
    ax.scatter(
        [float(nodes_by_id[u]["x"]) for u in local_nodes if u != hub_id],
        [float(nodes_by_id[u]["y"]) for u in local_nodes if u != hub_id],
        s=10, c="#475569", edgecolors="#ffffff", linewidths=0.4, zorder=6,
    )

    hx, hy = float(nodes_by_id[hub_id]["x"]), float(nodes_by_id[hub_id]["y"])
    ax.scatter([hx], [hy], s=95, c="#ffffff", zorder=8)
    ax.scatter([hx], [hy], s=55, c=PILLAR_COLOR, zorder=9)
    ax.scatter([hx], [hy], s=14, c="#ffffff", zorder=10)

    xmin, xmax, ymin, ymax = box
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)


def _select_visible_ticks(max_layer: int, occ_set: set[int], compact: bool = False) -> set[int]:
    """Select layer tick indices with guaranteed vertical separation."""
    if max_layer <= 0:
        return {0}
    min_gap = max(2, math.ceil(max_layer / 5.5)) if compact else (1 if max_layer <= 11 else max(2, math.ceil(max_layer / 9.0)))
    selected: list[int] = []

    def try_add(k: int) -> None:
        if 0 <= k <= max_layer and all(abs(k - s) >= min_gap for s in selected):
            selected.append(k)

    if occ_set:
        try_add(min(occ_set))
        try_add(max(occ_set))
    try_add(0)
    try_add(max_layer)
    for k in sorted(occ_set):
        try_add(k)
    step = max(1, min_gap)
    for k in range(0, max_layer + 1, step):
        try_add(k)
    return set(selected)


def draw_25d_panel(
    ax,
    nodes_by_id: dict,
    focus_edges: list[dict],
    ctx_edges: list[dict],
    focus_colors: dict[int, str],
    layer_map: dict[int, int],
    hub_id: int | None,
    box: tuple[float, float, float, float],
    max_layer: int,
    z_step: float,
    highlight_band: tuple[int, int] | None = None,
    az_deg: float = 45.0,
    el_deg: float = 35.0,
    show_layer_axis: bool = True,
    show_span_bracket: bool = True,
    compact_ticks: bool = False,
    context_alpha: float = 0.06,
):
    """Draw 2.5D panel in clean light theme with crisp plates, segmented pillar occlusion, and layer cues."""
    ax.set_facecolor(STAGE_BG)
    xmin, xmax, ymin, ymax = box
    focus_ids = {e["id"] for e in focus_edges}
    all_local = ctx_edges + focus_edges

    # 1. Bottom z=0 reference plate and 2D projection footprints
    z_base = -0.10 * z_step
    plate_pts = [
        project_ortho(xmin, ymin, z_base, az_deg, el_deg),
        project_ortho(xmax, ymin, z_base, az_deg, el_deg),
        project_ortho(xmax, ymax, z_base, az_deg, el_deg),
        project_ortho(xmin, ymax, z_base, az_deg, el_deg),
    ]
    ax.add_patch(
        MplPolygon(plate_pts, closed=True, facecolor="#e2e8f0", edgecolor="#64748b", linewidth=1.0, alpha=0.58, zorder=1)
    )
    ax.add_patch(
        MplPolygon(plate_pts, closed=True, facecolor="none", edgecolor="#64748b", linewidth=1.0, alpha=0.88, zorder=1)
    )

    mx, my = (xmin + xmax) / 2, (ymin + ymax) / 2
    for p0, p1 in [((mx, ymin), (mx, ymax)), ((xmin, my), (xmax, my))]:
        u0, v0 = project_ortho(p0[0], p0[1], z_base, az_deg, el_deg)
        u1, v1 = project_ortho(p1[0], p1[1], z_base, az_deg, el_deg)
        ax.plot([u0, u1], [v0, v1], color="#94a3b8", lw=0.6, alpha=0.55, zorder=1)

    # 2D projection footprint of focus edges at z=0
    for e in focus_edges:
        ring = edge_ring_coords(nodes_by_id, e)
        pts2d = [project_ortho(px, py, z_base, az_deg, el_deg) for px, py in ring]
        if len(pts2d) >= 3:
            ax.add_patch(
                MplPolygon(pts2d, closed=True, facecolor="none", edgecolor="#94a3b8", linestyle=(0, (3, 2.5)), linewidth=0.65, alpha=0.52, zorder=2)
            )
        elif len(pts2d) == 2:
            ax.plot([pts2d[0][0], pts2d[1][0]], [pts2d[0][1], pts2d[1][1]], color="#94a3b8", ls=(0, (3, 2.5)), lw=0.65, alpha=0.52, zorder=2)

    occupied = sorted({layer_map[e["id"]] for e in focus_edges}) if focus_edges else [0]
    occ_set = set(occupied)
    min_occ, max_occ = occupied[0], occupied[-1]

    if hub_id is not None and hub_id in nodes_by_id:
        hx, hy = float(nodes_by_id[hub_id]["x"]), float(nodes_by_id[hub_id]["y"])
        hu0, hv0 = project_ortho(hx, hy, z_base, az_deg, el_deg)
        ax.scatter([hu0], [hv0], s=18, c=PILLAR_COLOR, alpha=0.48, linewidths=0, zorder=2)
        if min_occ > 0:
            hu_bot, hv_bot = project_ortho(hx, hy, min_occ * z_step, az_deg, el_deg)
            ax.plot([hu0, hu_bot], [hv0, hv_bot], color=PILLAR_COLOR, ls=(0, (2, 2)), lw=0.9, alpha=0.45, zorder=2)
    else:
        hx = hy = None

    # 2. Layer-by-layer back-to-front rendering (z = 0 .. max_layer) with segmented pillar occlusion
    edges_by_layer: dict[int, list[dict]] = {k: [] for k in range(max_layer + 1)}
    for e in all_local:
        edges_by_layer[layer_map[e["id"]]].append(e)

    clip_rect = shapely_box(xmin, ymin, xmax, ymax)
    for k in range(max_layer + 1):
        z = k * z_step
        base_zorder = 10 + k * 10

        in_band = highlight_band is not None and highlight_band[0] <= k <= highlight_band[1]
        frame_pts = [
            project_ortho(xmin, ymin, z, az_deg, el_deg),
            project_ortho(xmax, ymin, z, az_deg, el_deg),
            project_ortho(xmax, ymax, z, az_deg, el_deg),
            project_ortho(xmin, ymax, z, az_deg, el_deg),
        ]
        if in_band:
            ax.add_patch(MplPolygon(frame_pts, closed=True, facecolor="#bae6fd", edgecolor="none", alpha=0.18, zorder=base_zorder))
            ax.add_patch(MplPolygon(frame_pts, closed=True, facecolor="none", edgecolor="#0284c7", linewidth=0.88, alpha=0.72, zorder=base_zorder))
        else:
            ax.add_patch(MplPolygon(frame_pts, closed=True, facecolor="#ffffff", edgecolor="none", alpha=0.14, zorder=base_zorder))
            ax.add_patch(MplPolygon(frame_pts, closed=True, facecolor="none", edgecolor=FRAME_COLOR, linewidth=0.58, alpha=0.56, zorder=base_zorder))

        layer_edges = sorted(edges_by_layer[k], key=lambda e: (e["id"] in focus_ids, e["id"]))
        for e in layer_edges:
            is_focus = e["id"] in focus_ids
            raw_pts = edge_ring_coords(nodes_by_id, e)
            if is_focus:
                col = focus_colors[e["id"]]
                pts = [project_ortho(px, py, z, az_deg, el_deg) for px, py in raw_pts]
                if len(pts) >= 3:
                    ax.add_patch(MplPolygon(pts, closed=True, facecolor=col, edgecolor="none", alpha=0.23, zorder=base_zorder + 2))
                    ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=col, alpha=0.96, linewidth=1.45, zorder=base_zorder + 3))
                elif len(pts) == 2:
                    ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], color=col, alpha=0.98, lw=2.3, solid_capstyle="round", zorder=base_zorder + 3)
            else:
                if len(raw_pts) >= 3:
                    geom = ShapelyPolygon(raw_pts)
                    if not geom.is_valid:
                        geom = geom.buffer(0)
                    clipped = geom.intersection(clip_rect)
                    if clipped.is_empty:
                        continue
                    geoms = list(clipped.geoms) if hasattr(clipped, "geoms") else [clipped]
                    for g in geoms:
                        if g.geom_type == "Polygon" and g.area > 1e-8:
                            pts = [project_ortho(px, py, z, az_deg, el_deg) for px, py in g.exterior.coords]
                            ax.add_patch(MplPolygon(pts, closed=True, facecolor=SLATE_CTX, edgecolor="none", alpha=context_alpha, zorder=base_zorder + 1))
                            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=SLATE_LINE, alpha=0.26, linewidth=0.62, zorder=base_zorder + 1))
                elif len(raw_pts) == 2:
                    clipped = LineString([raw_pts[0], raw_pts[1]]).intersection(clip_rect)
                    if not clipped.is_empty and clipped.geom_type == "LineString":
                        pts = [project_ortho(px, py, z, az_deg, el_deg) for px, py in clipped.coords]
                        if len(pts) >= 2:
                            ax.plot([pts[0][0], pts[-1][0]], [pts[0][1], pts[-1][1]], color=SLATE_LINE, alpha=0.26, lw=0.82, zorder=base_zorder + 1)

        if hx is not None and k in occ_set:
            su, sv = project_ortho(hx, hy, z, az_deg, el_deg)
            ax.scatter([su], [sv], s=76, c="#ffffff", zorder=base_zorder + 4)
            ax.scatter([su], [sv], s=42, c=PILLAR_COLOR, zorder=base_zorder + 5)
            ax.scatter([su], [sv], s=11, c="#ffffff", zorder=base_zorder + 6)

        if hx is not None and min_occ <= k < max_occ:
            p0 = project_ortho(hx, hy, k * z_step, az_deg, el_deg)
            p1 = project_ortho(hx, hy, (k + 1) * z_step, az_deg, el_deg)
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color="#ffffff", lw=3.2, alpha=0.92, solid_capstyle="butt", zorder=base_zorder + 7)
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=PILLAR_COLOR, lw=1.95, alpha=0.98, solid_capstyle="butt", zorder=base_zorder + 8)

    # 3. Vertical Layer Axis Guide & Span Bracket
    tick_w = (xmax - xmin) * 0.025
    if show_layer_axis:
        ax_u0, ax_v0 = project_ortho(xmin, ymax, 0.0, az_deg, el_deg)
        ax_u1, ax_v1 = project_ortho(xmin, ymax, max_layer * z_step, az_deg, el_deg)
        axis_zorder = 10 + (max_layer + 2) * 10
        ax.plot([ax_u0, ax_u1], [ax_v0, ax_v1], color="#475569", lw=1.1, alpha=0.88, zorder=axis_zorder)
        visible_ticks = _select_visible_ticks(max_layer, occ_set if hx is not None else set(), compact=compact_ticks)
        tick_fs = 6.2 if compact_ticks else 7.3
        span_fs = 5.9 if compact_ticks else 6.9
        span_offset = tick_w * (6.6 if compact_ticks else 5.6)
        for k in range(max_layer + 1):
            tu, tv = project_ortho(xmin, ymax, k * z_step, az_deg, el_deg)
            is_occ = hx is not None and k in occ_set
            ax.plot([tu - tick_w * 0.25, tu + tick_w], [tv, tv], color="#475569", lw=0.85 if is_occ else 0.55, alpha=0.85 if is_occ else 0.45, zorder=axis_zorder)
            if k in visible_ticks:
                ax.text(
                    tu + tick_w * 1.45,
                    tv,
                    f"L{k}",
                    fontsize=tick_fs,
                    fontweight="bold" if is_occ else "normal",
                    color=PILLAR_COLOR if is_occ else "#64748b",
                    ha="left",
                    va="center",
                    zorder=axis_zorder,
                )

        if show_span_bracket and hx is not None:
            span_u = ax_u0 + span_offset
            span_top = project_ortho(xmin, ymax, max_occ * z_step, az_deg, el_deg)[1]
            span_bot = project_ortho(xmin, ymax, min_occ * z_step, az_deg, el_deg)[1]
            span_val = max_occ - min_occ
            if span_val > 0:
                ax.plot(
                    [span_u - tick_w * 0.45, span_u, span_u, span_u - tick_w * 0.45],
                    [span_bot, span_bot, span_top, span_top],
                    color=PILLAR_COLOR, lw=1.15, alpha=0.88, zorder=axis_zorder,
                )
            else:
                ax.scatter([span_u], [span_bot], s=14, c=PILLAR_COLOR, zorder=axis_zorder)
            ax.text(
                span_u + tick_w * 0.55,
                0.5 * (span_bot + span_top),
                f"Span\n{span_val}",
                fontsize=span_fs,
                fontweight="bold",
                color=PILLAR_COLOR,
                ha="left",
                va="center",
                bbox=dict(boxstyle="round,pad=0.10", fc=STAGE_BG, ec="none", alpha=0.85),
                zorder=axis_zorder,
            )

    corners = [
        project_ortho(x, y, z, az_deg, el_deg)
        for x in (xmin, xmax)
        for y in (ymin, ymax)
        for z in (z_base, max_layer * z_step)
    ]
    us = [c[0] for c in corners]
    vs = [c[1] for c in corners]
    u_span = max(max(us) - min(us), 1e-6)
    v_span = max(max(vs) - min(vs), 1e-6)
    right_pad = (0.31 if compact_ticks else 0.24) if show_layer_axis else 0.05
    ax.set_xlim(min(us) - u_span * 0.04, max(us) + u_span * right_pad)
    ax.set_ylim(min(vs) - v_span * 0.05, max(vs) + v_span * 0.06)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Generate Fig. 1 1-hop Focus+Context Teaser")
    parser.add_argument("--proposed", type=Path, default=DEFAULT_PROPOSED, help="Proposed solver layout JSON")
    parser.add_argument("--first-fit", type=Path, default=None, help="Optional precomputed first-fit layout JSON")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT, help="Directory for output PNG/PDF/JSON")
    parser.add_argument("--output-stem", type=str, default="fig1_teaser_1hop", help="Output filename stem")
    parser.add_argument("--hub-id", type=int, default=None, help="Vertex ID for 1-hop focus (default: 103 if present)")
    parser.add_argument("--input-name", type=str, default="DBLP TVCG", help="Dataset display name")
    parser.add_argument("--first-fit-label", type=str, default="First-fit 2.5D (Qu et al. §6)")
    parser.add_argument("--proposed-label", type=str, default="Proposed 2.5D (Compact + Coherent)")
    parser.add_argument("--proposed-report", type=Path, default=None, help="Optional solver report JSON for cross-check")
    parser.add_argument("--first-fit-report", type=Path, default=None, help="Optional baseline report JSON for cross-check")
    parser.add_argument("--az", type=float, default=45.0, help="Orthographic azimuth degrees")
    parser.add_argument("--el", type=float, default=35.0, help="Orthographic elevation degrees")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    proposed_payload = json.loads(args.proposed.read_text(encoding="utf-8-sig"))
    pr_map = {e["id"]: int(e["layer"]) for e in proposed_payload["hyperedges"]}

    if args.first_fit is not None:
        first_fit_payload = json.loads(args.first_fit.read_text(encoding="utf-8-sig"))
        validate_layout_pair(proposed_payload, first_fit_payload)
        ff_map = {e["id"]: int(e["layer"]) for e in first_fit_payload["hyperedges"]}
        ff_source = display_path(args.first_fit)
        ff_sha256 = sha256_file(args.first_fit)
        ff_violations = compute_overlap_violations(first_fit_payload, ff_map)
    else:
        ff_map = compute_first_fit(proposed_payload)
        ff_source = "computed:greedy-input"
        ff_sha256 = None
        ff_violations = compute_overlap_violations(proposed_payload, ff_map)

    pr_violations = compute_overlap_violations(proposed_payload, pr_map)
    if ff_violations != 0 or pr_violations != 0:
        raise ValueError(f"Overlap constraint violation detected: first-fit={ff_violations}, proposed={pr_violations}")

    nodes_by_id = {n["id"]: n for n in proposed_payload["nodes"]}
    edges = proposed_payload["hyperedges"]
    hub_id = resolve_hub_id(nodes_by_id, edges, args.hub_id)
    hub = nodes_by_id[hub_id]
    hub_label = str(hub.get("label", f"V{hub_id}")).replace("_", " ")

    focus_edges, ctx_edges, nbr_verts, focus_colors = select_1hop(nodes_by_id, edges, hub_id)
    fxs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
    fys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
    raw_span = max(max(fxs) - min(fxs), max(fys) - min(fys), 1e-3)
    pad_xy = max(0.35, raw_span * 0.065) if raw_span < 12.0 else raw_span * 0.065
    if abs(raw_span - 8.5) < 3.0 and min(fxs) < 0:
        pad_xy = 0.55
    local_box = (min(fxs) - pad_xy, max(fxs) + pad_xy, min(fys) - pad_xy, max(fys) + pad_xy)

    max_layer = max(max(ff_map.values()), max(pr_map.values()))
    k_ff = len(set(ff_map.values()))
    k_pr = len(set(pr_map.values()))
    xy_span = max(local_box[1] - local_box[0], local_box[3] - local_box[2], 1e-6)
    z_step = xy_span * 0.075 * (1.0 if max_layer <= 12 else 10.0 / max_layer)

    ff_layers = sorted({ff_map[e["id"]] for e in focus_edges})
    pr_layers = sorted({pr_map[e["id"]] for e in focus_edges})
    ff_span = max(ff_layers) - min(ff_layers)
    pr_span = max(pr_layers) - min(pr_layers)
    b_ff = total_pillar_length(edges, ff_map)
    b_pr = total_pillar_length(edges, pr_map)

    p_ff, aff_ff, hub_p_ff = compute_pillar_penetration(nodes_by_id, edges, ff_map, hub_id=hub_id)
    p_pr, aff_pr, hub_p_pr = compute_pillar_penetration(nodes_by_id, edges, pr_map, hub_id=hub_id)

    for rep_arg, expected_b, expected_k, expected_p, tag in (
        (args.first_fit_report, b_ff, k_ff, p_ff, "first-fit"),
        (args.proposed_report, b_pr, k_pr, p_pr, "proposed"),
    ):
        if rep_arg is not None:
            rep_m = json.loads(rep_arg.read_text(encoding="utf-8-sig")).get("metrics", {})
            if rep_m.get("pillar_length") is not None and rep_m["pillar_length"] != expected_b:
                raise ValueError(f"{tag} report pillar_length {rep_m['pillar_length']} != {expected_b}")
            if rep_m.get("used_layer_count") is not None and rep_m["used_layer_count"] != expected_k:
                raise ValueError(f"{tag} report used_layer_count {rep_m['used_layer_count']} != {expected_k}")
            if rep_m.get("pillar_penetration_count") is not None and rep_m["pillar_penetration_count"] != expected_p:
                raise ValueError(f"{tag} report pillar_penetration_count {rep_m['pillar_penetration_count']} != {expected_p}")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titleweight": "bold",
    })
    fig = plt.figure(figsize=(14.6, 5.4), dpi=300, facecolor=BG_COLOR)
    gs = fig.add_gridspec(1, 4, width_ratios=[0.78, 1.02, 1.28, 1.28], wspace=0.08, left=0.015, right=0.985, top=0.80, bottom=0.115)

    ax_ov = fig.add_subplot(gs[0, 0])
    ax_2d = fig.add_subplot(gs[0, 1])
    ax_ff = fig.add_subplot(gs[0, 2])
    ax_pr = fig.add_subplot(gs[0, 3])

    draw_global_overview(ax_ov, nodes_by_id, edges, local_box, hub_id, input_name=args.input_name)
    draw_planar_2d(ax_2d, nodes_by_id, focus_edges, ctx_edges, focus_colors, hub_id, local_box)
    draw_25d_panel(
        ax_ff, nodes_by_id, focus_edges, ctx_edges, focus_colors, ff_map, hub_id,
        local_box, max_layer, z_step, az_deg=args.az, el_deg=args.el,
    )
    draw_25d_panel(
        ax_pr, nodes_by_id, focus_edges, ctx_edges, focus_colors, pr_map, hub_id,
        local_box, max_layer, z_step, highlight_band=(min(pr_layers), max(pr_layers)),
        az_deg=args.az, el_deg=args.el,
    )

    k_summary = f"K = {k_pr} layers" if k_ff == k_pr else f"K: {k_ff} → {k_pr} layers"
    fig.text(
        0.5,
        0.955,
        f"1-hop Focus+Context Comparison on {args.input_name} (Focus Hub: {hub_label}, V{hub_id}; {len(focus_edges)} incident + {len(ctx_edges)} context edges)",
        ha="center",
        va="top",
        fontsize=11.3,
        fontweight="bold",
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.900,
        f"Global {args.input_name} ({len(nodes_by_id):,} V, {len(edges):,} E, {k_summary}): "
        f"B = {b_ff:,} → {b_pr:,} ({fmt_pct_str(b_pr, b_ff)}),  "
        f"P(z) = {p_ff:,} → {p_pr:,} ({fmt_pct_str(p_pr, p_ff)});  "
        f"Hub V{hub_id} span = {ff_span} → {pr_span} ({fmt_pct_str(pr_span, ff_span)}).",
        ha="center",
        va="top",
        fontsize=8.9,
        color="#334155",
    )

    ax_2d.set_title("(a) Planar 2D (z = 0)\nDense face overlap obscures memberships", fontsize=9.1, color="#0f172a", pad=6)
    ax_ff.set_title(
        f"(b) {args.first_fit_label}\n"
        f"Hub span = {ff_span} (L{min(ff_layers)}–L{max(ff_layers)}) · Hub P(z) = {hub_p_ff}",
        fontsize=9.1, color="#0f172a", pad=6,
    )
    ax_pr.set_title(
        f"(c) {args.proposed_label}\n"
        f"Hub span = {pr_span} (L{min(pr_layers)}–L{max(pr_layers)}) · Hub P(z) = {hub_p_pr}",
        fontsize=9.1, color="#0369a1", pad=6,
    )

    ax_ov.set_xlabel("Extracted 1-hop region\n(blue box) in full graph", fontsize=7.8, color="#475569", labelpad=4)

    legend_handles = [
        Line2D([0], [0], color=OKABE_ITO[0], lw=2.0, label=f"Focus edges (incident to V{hub_id}, Okabe-Ito discrete colors)"),
        Line2D([0], [0], color=SLATE_LINE, lw=1.2, alpha=0.5, label="1-hop & local context edges (dimmed slate gray)"),
        Line2D([0], [0], marker="o", color=PILLAR_COLOR, markerfacecolor="#ffffff", markeredgecolor=PILLAR_COLOR, markeredgewidth=1.8, markersize=6.5, lw=1.8, label=f"V{hub_id} vertical pillar & white-rimmed sockets"),
        Line2D([0], [0], color="#64748b", ls=(0, (3, 2.5)), lw=1.1, label="z = 0 projection footprint & layer plates"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.54, 0.012),
        ncol=4,
        frameon=True,
        facecolor="#f8fafc",
        edgecolor="#e2e8f0",
        fontsize=7.9,
        columnspacing=1.2,
        handlelength=1.8,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    png_path = args.output_dir / f"{args.output_stem}.png"
    pdf_path = args.output_dir / f"{args.output_stem}.pdf"
    metrics_name = "fig1_teaser_metrics.json" if args.output_stem == "fig1_teaser_1hop" else f"{args.output_stem}_metrics.json"
    metrics_path = args.output_dir / metrics_name

    fig.savefig(png_path, dpi=300, facecolor=BG_COLOR)
    fig.savefig(pdf_path, facecolor=BG_COLOR, metadata={"Title": f"Fig 1 Teaser - {args.input_name}"})
    plt.close(fig)

    metrics = {
        "dataset": args.input_name,
        "proposed_source": display_path(args.proposed),
        "proposed_sha256": sha256_file(args.proposed),
        "first_fit_source": ff_source,
        "first_fit_sha256": ff_sha256,
        "hub_id": hub_id,
        "hub_label": hub_label,
        "n_vertices": len(nodes_by_id),
        "n_edges": len(edges),
        "k_layers_first_fit": k_ff,
        "k_layers_proposed": k_pr,
        "k_layers": max_layer + 1,
        "focus_edge_count": len(focus_edges),
        "context_edge_count": len(ctx_edges),
        "global_total_pillar_first_fit": b_ff,
        "global_total_pillar_proposed": b_pr,
        "global_pillar_reduction_pct": pct_delta(b_pr, b_ff),
        "global_penetration_first_fit": p_ff,
        "global_penetration_proposed": p_pr,
        "global_penetration_reduction_pct": pct_delta(p_pr, p_ff),
        "affected_pillars_first_fit": aff_ff,
        "affected_pillars_proposed": aff_pr,
        "hub_first_fit_layers": ff_layers,
        "hub_first_fit_span": ff_span,
        "hub_first_fit_penetration": hub_p_ff,
        "hub_proposed_layers": pr_layers,
        "hub_proposed_span": pr_span,
        "hub_proposed_penetration": hub_p_pr,
        "hub_span_reduction_pct": pct_delta(pr_span, ff_span),
        "overlap_violations_first_fit": ff_violations,
        "overlap_violations_proposed": pr_violations,
        "outputs": {
            "png": display_path(png_path),
            "png_sha256": sha256_file(png_path),
            "pdf": display_path(pdf_path),
            "pdf_sha256": sha256_file(pdf_path),
        },
    }
    metrics_path.write_text(json.dumps(metrics, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("Generated Fig. 1 Teaser:", json.dumps(metrics, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
