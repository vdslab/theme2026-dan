#!/usr/bin/env python3
"""Visual Impact experiment renderer (isolated in `visnotes_rev6_visual_impact_01`).

Reads `results/experiments/visnotes_rev6_final_01/` STRICTLY read-only and
optionally consumes `results/experiments/visnotes_rev6_visual_impact_01/hero_bundles.json`
from `@algo-fixer` (with clean automatic geometric fallback when absent).

Generates native-size VGTC PDF + 300 dpi PNG figures into `--out-dir`:
  1. ab-style-comparison.{pdf,png}            (7.00 x 2.50 in): Old Rev.6 vs Focus+Context vs Studio Glass + az_opt
  2. teaser-vertical-to-oblique-impact.{pdf,png} (7.00 x 2.40 in): S1 Full -> S2 Full -> S1 Hero (piercing rings!) -> S2 Hero (cleared oblique!)
  3. anti-cobweb-matched-bundles.{pdf,png}    (7.00 x 2.75 in): Paper-ghost matched hubs (parallel ribbons vs cobweb) + paired Pareto
  4. all4-cobweb-matched-bundles.{pdf,png}    (7.00 x 4.45 in): All 4 datasets paper-ghost matched hubs
  5. visual-comparison-inset-impact.{pdf,png} (7.00 x 4.10 in): TVCG stripe-free + Vispub identical band + studio glass Z-slices
  6. all4-3stage-impact.{pdf,png}             (7.00 x 5.20 in): All 4 datasets x 3 stages (zero blue sandstorm!)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import statistics
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
from shapely.geometry import Point, Polygon as ShapelyPolygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_oblique_metrics import node_xy_at_layer
from experiments.visnotes_rev6_visual_impact_01.impact_render_core import (
    BG_WHITE,
    BUNDLE_PALETTE,
    COBWEB_PALETTE_SEL,
    COBWEB_PALETTE_UNC,
    COL_CONV,
    COL_PIERCE_RED,
    COL_STAGE1,
    COL_STAGE2,
    COL_TRACE_AMBER,
    COL_UNCONSTR,
    GRID_LIGHT,
    GRID_MID,
    INK,
    OBLIQUE_HERO_HIGH,
    TEXT_MUTED,
    TEXT_SUBTLE,
    VGTC_FULL_WIDTH_IN,
    add_impact_legend,
    auto_select_hero_oblique_vertices,
    compute_tight_25d_limits,
    compute_tight_projected_limits,
    draw_connector_arrow,
    extract_layer_clean_rings,
    find_active_xy_bbox,
    find_densest_window,
    find_optimal_azimuth,
    get_layer_heights,
    measure_dead_whitespace,
    render_studio_panel,
    save_pdf_and_png,
    setup_studio_rcparams,
)
from experiments.visnotes_visibility import extract_layers

DATASET_LABELS = {
    "marseille_fixed": "Marseilles '13",
    "dblp_tvcg": "TVCG '15–'17",
    "dblp_tpami_2020": "TPAMI '13–'20",
    "vispubdata_2010_2021_lcc": "Vispub. LCC",
    "masuta_cleaned": "Masuta (clean)",
}
CORE4 = ("marseille_fixed", "dblp_tvcg", "dblp_tpami_2020", "vispubdata_2010_2021_lcc")


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _rf(row: dict[str, Any], *keys: str, default: float = float("nan")) -> float:
    for k in keys:
        if k in row and row[k] not in (None, ""):
            try:
                return float(row[k])
            except (TypeError, ValueError):
                pass
    return default


class FinalDataAdapter:
    def __init__(self, exp_dir: Path) -> None:
        self.exp_dir = exp_dir.resolve()
        self.main_rows = _read_csv(self.exp_dir / "rev6_6method_summary.csv")
        self.main_map = {(r["dataset"], r["method"]): r for r in self.main_rows}
        self.per_run = _read_csv(self.exp_dir / "rev6_per_run.csv")
        self.par_rows = _read_csv(self.exp_dir / "pareto_alpha_cap.csv")
        self.seed_par: dict[tuple[str, float], dict[int, dict[str, str]]] = {}
        self.seed_main: dict[tuple[str, str], dict[int, dict[str, str]]] = {}
        for r in self.per_run:
            blk = r.get("block", "main")
            ds = r.get("dataset", "")
            s = int(r.get("seed", 0))
            if blk == "main":
                self.seed_main.setdefault((ds, r.get("method", "")), {})[s] = r
            elif blk == "pareto":
                self.seed_par.setdefault((ds, float(r.get("alpha_cap_deg", 0.0))), {})[s] = r

    def delta_vis(self, ds: str) -> float:
        return float(self.main_map[(ds, "proposed_selective_oblique")]["delta_vis"])

    def load_layout(self, ds: str, method: str, seed: int = 0) -> dict[str, Any]:
        p = self.exp_dir / "layouts" / ds / f"{method}_seed{seed}.json"
        if not p.is_file():
            p = self.exp_dir / "layouts" / ds / f"{method}_seed0.json"
        return _load_json(p)

    def par_seed_map(self, ds: str, alpha_cap: float, col_run: str) -> dict[int, float]:
        out: dict[int, float] = {}
        if (ds, alpha_cap) in self.seed_par:
            for s, r in self.seed_par[(ds, alpha_cap)].items():
                v = _rf(r, col_run)
                if math.isfinite(v):
                    out[s] = v
        elif abs(alpha_cap - 0.0) < 1e-6 and (ds, "proposed_vertical") in self.seed_main:
            for s, r in self.seed_main[(ds, "proposed_vertical")].items():
                v = _rf(r, col_run)
                if math.isfinite(v):
                    out[s] = v
        elif abs(alpha_cap - 35.0) < 1e-6 and (ds, "proposed_selective_oblique") in self.seed_main:
            for s, r in self.seed_main[(ds, "proposed_selective_oblique")].items():
                v = _rf(r, col_run)
                if math.isfinite(v):
                    out[s] = v
        return out


# ---------------------------------------------------------------------------
# Hero Bundle Extraction (consumes @algo-fixer's JSON when available!)
# ---------------------------------------------------------------------------
def _find_pierce_evasion_fallback(
    s1_lay: dict[str, Any],
    s2_lay: dict[str, Any],
    delta_vis: float,
    *,
    band_width: int = 5,
) -> dict[str, Any]:
    """Fast exact geometric fallback detecting S1 vertical pierce -> S2 oblique evasion."""
    lvs = extract_layers(s1_lay)
    hs = get_layer_heights(s1_lay, lvs)
    b1, lc1, r1 = extract_layer_clean_rings(s1_lay, lvs)
    b2, lc2, r2 = extract_layer_clean_rings(s2_lay, lvs)
    k_count = len(hs)

    # Build per-layer Shapely polygons & node memberships for S1 and S2
    polys1: dict[int, list[tuple[int, set[str], ShapelyPolygon]]] = {}
    polys2: dict[int, list[tuple[int, set[str], ShapelyPolygon]]] = {}
    n_lvs: dict[str, set[int]] = {}
    for e_idx, lv, ids, pts in r1:
        p = ShapelyPolygon(pts)
        if p.is_valid and p.area > 1e-9:
            polys1.setdefault(lv, []).append((e_idx, set(ids), p))
        for nid in ids:
            n_lvs.setdefault(nid, set()).add(lv)
    for e_idx, lv, ids, pts in r2:
        p = ShapelyPolygon(pts)
        if p.is_valid and p.area > 1e-9:
            polys2.setdefault(lv, []).append((e_idx, set(ids), p))

    # Candidate vertices that moved noticeably obliquely in S2 (alpha >= 18 deg)
    best: tuple[float, str, list[dict[str, Any]], list[dict[str, Any]], tuple[int, int]] | None = None
    for nid, ls in n_lvs.items():
        sl = sorted(lv for lv in ls if 0 <= lv < k_count)
        if len(sl) < 2 or sl[-1] - sl[0] < 2:
            continue
        p2_pts = [node_xy_at_layer(b2, lc2, nid, lv) for lv in sl]
        max_alpha = 0.0
        max_disp = 0.0
        for i in range(len(sl) - 1):
            dz = float(hs[sl[i + 1]] - hs[sl[i]]) * delta_vis
            dxy = math.hypot(p2_pts[i + 1][0] - p2_pts[i][0], p2_pts[i + 1][1] - p2_pts[i][1])
            ang = math.degrees(math.atan2(dxy, max(1e-12, dz)))
            max_alpha = max(max_alpha, ang)
            max_disp = max(max_disp, dxy)
        if max_alpha < 18.0:
            continue

        # Check intermediate layers for exact S1 interior piercings
        s1_pierces: list[dict[str, Any]] = []
        s2_pierces: list[dict[str, Any]] = []
        p1_base = b1[nid]
        for i in range(len(sl) - 1):
            ka, kb = sl[i], sl[i + 1]
            pa2, pb2 = p2_pts[i], p2_pts[i + 1]
            ha, hb = float(hs[ka]), float(hs[kb])
            dh = max(1e-12, hb - ha)
            pt1 = Point(p1_base[0], p1_base[1])
            for lv in range(ka + 1, kb):
                for e_idx, idset, poly in polys1.get(lv, ()):
                    if nid not in idset and poly.contains(pt1):
                        s1_pierces.append({"layer": lv, "node_id": nid, "edge_idx": e_idx})
                        break
                t = (float(hs[lv]) - ha) / dh
                pt2 = Point(pa2[0] + (pb2[0] - pa2[0]) * t, pa2[1] + (pb2[1] - pa2[1]) * t)
                for e_idx, idset, poly in polys2.get(lv, ()):
                    if nid not in idset and poly.contains(pt2):
                        s2_pierces.append({"layer": lv, "node_id": nid, "edge_idx": e_idx})
                        break
        if len(s1_pierces) == 0 or len(s2_pierces) >= len(s1_pierces):
            continue
        eliminated = len(s1_pierces) - len(s2_pierces)
        # Pick 5-layer window centered on first pierce site
        p0_lv = s1_pierces[0]["layer"]
        b_lo = max(0, min(k_count - band_width, p0_lv - band_width // 2))
        b_hi = min(k_count - 1, b_lo + band_width - 1)
        score = eliminated * 3.0 + (2.0 if len(s2_pierces) == 0 else 0.0) + max_disp * 12.0 + 0.02 * max_alpha
        if best is None or score > best[0]:
            best = (score, nid, s1_pierces, s2_pierces, (b_lo, b_hi))

    if best is None:
        # Fallback: pick densest window + top hero oblique chain
        _, _, r2_all = extract_layer_clean_rings(s2_lay, extract_layers(s2_lay))
        band = find_densest_window(r2_all, k_count, width=band_width)
        heroes = auto_select_hero_oblique_vertices(s2_lay, delta_vis, top_k=6, min_alpha_deg=12.0, z_slice=band)
        nid = heroes[0] if heroes else ""
        pts = [node_xy_at_layer(b2, lc2, nid, lv) for lv in range(band[0], band[1] + 1) if nid in b2]
        arr = np.asarray(pts or [[0.5, 0.5]])
        cx, cy = float(arr[:, 0].mean()), float(arr[:, 1].mean())
        az_opt = find_optimal_azimuth(s2_lay, delta_vis, [nid] if nid else [], elevation=26.0)
        return {"node_id": nid, "band": list(band), "xy_box": [max(0.0, cx - 0.14), min(1.0, cx + 0.14), max(0.0, cy - 0.14), min(1.0, cy + 0.14)], "az_opt": az_opt, "el_opt": 26.0, "s1_pierces": [], "s2_pierces": []}

    _, nid, s1_ps, s2_ps, band = best
    # Compute XY bbox around hero chain + pierced polygons in `band`
    pts_box = [node_xy_at_layer(b2, lc2, nid, lv) for lv in range(band[0], band[1] + 1)]
    pts_box.append(b1[nid])
    pe_set = {p["edge_idx"] for p in s1_ps if band[0] <= p["layer"] <= band[1]}
    for e_idx, lv, _, pts in r1:
        if e_idx in pe_set and band[0] <= lv <= band[1]:
            pts_box.extend(pts.tolist())
    arr = np.asarray(pts_box, dtype=np.float64)
    cx, cy = float(arr[:, 0].mean()), float(arr[:, 1].mean())
    half = max(0.11, min(0.22, 0.65 * max(float(np.ptp(arr[:, 0])), float(np.ptp(arr[:, 1])))))
    cx = min(max(cx, half), 1.0 - half)
    cy = min(max(cy, half), 1.0 - half)
    az_opt = find_optimal_azimuth(s2_lay, delta_vis, [nid], elevation=26.0)
    return {
        "node_id": nid,
        "band": [band[0], band[1]],
        "xy_box": [cx - half, cx + half, cy - half, cy + half],
        "az_opt": az_opt,
        "el_opt": 26.0,
        "s1_pierces": s1_ps,
        "s2_pierces": s2_ps,
    }


def _match_cobweb_hubs(s2_lay: dict[str, Any], uc_lay: dict[str, Any], delta_vis: float, *, k: int = 8) -> list[str]:
    """Select k identical high-span shared hub vertices contrasting Selective vs Unconstrained."""
    lvs = extract_layers(s2_lay)
    hs = get_layer_heights(s2_lay, lvs)
    b2, lc2, r2 = extract_layer_clean_rings(s2_lay, lvs)
    bu, lcu, _ = extract_layer_clean_rings(uc_lay, extract_layers(uc_lay))
    lsets: dict[str, set[int]] = {}
    for _, lv, ids, _ in r2:
        for nid in ids:
            lsets.setdefault(nid, set()).add(lv)

    # First pick high-displacement straight oblique chains in Selective
    scored = []
    for nid, ls in lsets.items():
        if nid not in bu:
            continue
        sl = sorted(lv for lv in ls if 0 <= lv < len(hs))
        if len(sl) < 3 or (sl[-1] - sl[0]) < 3:
            continue
        p2 = [node_xy_at_layer(b2, lc2, nid, lv) for lv in sl]
        pu = [node_xy_at_layer(bu, lcu, nid, lv) for lv in sl]
        d2 = sum(math.hypot(p2[i + 1][0] - p2[i][0], p2[i + 1][1] - p2[i][1]) for i in range(len(sl) - 1))
        du = sum(math.hypot(pu[i + 1][0] - pu[i][0], pu[i + 1][1] - pu[i][1]) for i in range(len(sl) - 1))
        if d2 < 0.02 or du < 0.08:
            continue
        v_s2 = np.array([p2[-1][0] - p2[0][0], p2[-1][1] - p2[0][1]])
        straight2 = float(np.linalg.norm(v_s2)) / max(1e-6, d2)
        v_u = np.array([pu[-1][0] - pu[0][0], pu[-1][1] - pu[0][1]])
        straightu = float(np.linalg.norm(v_u)) / max(1e-6, du)
        # Reward: straight calm ribbon in Selective vs huge wild wander in Unconstrained!
        score = (du / max(0.02, d2)) * (0.4 + straight2) * (1.2 - 0.5 * straightu) * math.sqrt(len(sl))
        scored.append((score, nid, v_s2 / max(1e-6, float(np.linalg.norm(v_s2)))))
    scored.sort(key=lambda t: t[0], reverse=True)
    if not scored:
        return auto_select_hero_oblique_vertices(s2_lay, delta_vis, top_k=k, min_alpha_deg=10.0)
    # Encourage coherent direction among the Selective ribbons
    d0 = scored[0][2]
    rescored = [(sc * (0.60 + 0.40 * abs(float(np.dot(uv, d0)))), nid) for sc, nid, uv in scored[:80]]
    rescored.sort(key=lambda t: t[0], reverse=True)
    return [nid for _, nid in rescored[:k]]


def _extract_hero_from_external(hero_json: dict[str, Any] | None, ds: str) -> dict[str, Any] | None:
    if not hero_json:
        return None
    ds_map = hero_json.get("datasets", hero_json)
    return ds_map.get(ds) if isinstance(ds_map, dict) else None


def _parse_algo_hero0(ext: dict[str, Any] | None) -> dict[str, Any] | None:
    """Parse @algo-fixer's `hero_bundles.json` dataset entry (`hero_chains[0]`)."""
    if not ext or not isinstance(ext.get("hero_chains"), list) or not ext["hero_chains"]:
        return None
    c0 = ext["hero_chains"][0]
    nid = str(c0.get("node_id", ""))
    band = c0.get("band_5layer") or c0.get("band")
    xy_box = c0.get("band_xy_box") or c0.get("xy_box")
    if not nid or not band or not xy_box:
        return None
    oc = c0.get("optimal_camera") or {}
    def _norm_events(raw_list: Any) -> list[dict[str, Any]]:
        out = []
        for ev in (raw_list or ()):
            e_idx = ev.get("face_eid", ev.get("edge_idx"))
            lv = ev.get("layer")
            if e_idx is None or lv is None:
                continue
            out.append({"node_id": nid, "layer": int(lv), "edge_idx": int(e_idx), "kind": str(ev.get("kind", "strict"))})
        return out
    return {
        "node_id": nid,
        "band": [int(band[0]), int(band[1])],
        "xy_box": [float(v) for v in xy_box],
        "az_opt": float(oc.get("az_opt_deg", 45.0)),
        "el_opt": float(oc.get("el_opt_deg", 26.0)),
        "max_alpha_deg": float(c0.get("band_max_alpha_deg", c0.get("max_alpha_deg", 0.0))),
        "s1_pierces": _norm_events(c0.get("s1_pen_events")),
        "s2_pierces": _norm_events(c0.get("s2_pen_events")),
    }


def _parse_algo_cobweb_hubs(ext: dict[str, Any] | None) -> tuple[list[str], float | None, float]:
    if not ext:
        return [], None, 26.0
    raw = ext.get("cobweb_hub_nodes") or []
    hubs = [str(item["node_id"] if isinstance(item, dict) else item) for item in raw if (item.get("node_id") if isinstance(item, dict) else item) is not None]
    cam = ext.get("optimal_camera_cobweb") or {}
    az = float(cam["az_opt_deg"]) if "az_opt_deg" in cam else None
    el = float(cam.get("el_opt_deg", 26.0))
    return hubs, az, el


# ---------------------------------------------------------------------------
# Figure 1: A/B Style Experiment Comparison (7.00 x 2.50 in)
# ---------------------------------------------------------------------------
def plot_ab_style_comparison(adapter: FinalDataAdapter, hero_json: dict[str, Any] | None, out_stem: Path, *, ds: str = "dblp_tpami_2020") -> None:
    dv = adapter.delta_vis(ds)
    lay_2 = adapter.load_layout(ds, "proposed_selective_oblique", 0)
    ext = _extract_hero_from_external(hero_json, ds)
    hero_chain_ids = [str(c["node_id"]) for c in (ext.get("hero_chains") or ()) if "node_id" in c] if ext else []
    heroes = list(dict.fromkeys(hero_chain_ids + auto_select_hero_oblique_vertices(lay_2, dv, top_k=6, min_alpha_deg=16.0)))[:6]
    cam_h = ((ext.get("optimal_camera_hero_combined") or ext.get("optimal_camera_global")) or {}) if ext else {}
    az_opt = float(cam_h.get("az_opt_deg", find_optimal_azimuth(lay_2, dv, heroes, elevation=26.0)))
    el_opt = float(cam_h.get("el_opt_deg", 26.0))

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.50), facecolor=BG_WHITE)
    gs = gridspec.GridSpec(1, 3, figure=fig, wspace=0.05, left=0.015, right=0.985, top=0.77, bottom=0.035)
    add_impact_legend(fig, y=0.985, include_ctx_obq=True)

    xl_45, yl_45 = compute_tight_25d_limits([lay_2], dv, azimuth=45.0, elevation=35.0, include_slab_labels=True, pad_x_frac=0.025, pad_y_frac=0.025, right_label_frac=0.115)
    xl_op, yl_op = compute_tight_25d_limits([lay_2], dv, azimuth=az_opt, elevation=el_opt, include_slab_labels=True, pad_x_frac=0.025, pad_y_frac=0.025, right_label_frac=0.115)

    ax_a = fig.add_subplot(gs[0, 0])
    render_studio_panel(
        ax_a, lay_2, delta_vis=dv, azimuth=45.0, elevation=35.0, style_mode="legacy_rev6",
        fixed_xlim=xl_45, fixed_ylim=yl_45, show_slabs=True,
        title="", callout_text="Blue sandstorm clutter", callout_pos=(0.03, 0.96),
    )

    ax_b = fig.add_subplot(gs[0, 1])
    render_studio_panel(
        ax_b, lay_2, delta_vis=dv, azimuth=45.0, elevation=35.0, style_mode="focus_context",
        hero_vertices=heroes, hero_lw=0.78, hero_halo_pad=0.44, hero_contact_size=1.8,
        fixed_xlim=xl_45, fixed_ylim=yl_45, show_slabs=True, show_drop_shadow=False,
        title="", callout_text="Top 6 ribbons + muted ctx", callout_pos=(0.03, 0.96),
    )

    ax_c = fig.add_subplot(gs[0, 2])
    render_studio_panel(
        ax_c, lay_2, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="studio_glass",
        hero_vertices=heroes, hero_lw=0.80, hero_halo_pad=0.46, hero_contact_size=1.9,
        fixed_xlim=xl_op, fixed_ylim=yl_op, show_slabs=True, show_drop_shadow=True,
        title="", callout_text="Glass slabs + shadow + fade", callout_pos=(0.03, 0.96),
    )

    # Pixel-exact horizontal title alignment across all 3 panels
    titles = [
        (ax_a, "(a) Previous Uniform Halo", "az=45°, el=35°", TEXT_MUTED),
        (ax_b, "(b) Focus+Context Subtraction", "az=45°, el=35°", COL_STAGE1),
        (ax_c, "(c) Studio Glass + Hero Cam", f"az={az_opt:.0f}°, el={el_opt:.0f}°", COL_STAGE2),
    ]
    for ax_t, main_t, sub_t, col_t in titles:
        bp = ax_t.get_position()
        cx = 0.5 * (bp.x0 + bp.x1)
        fig.text(cx, 0.855, main_t, ha="center", va="bottom", fontsize=7.1, fontweight="bold", color=col_t)
        fig.text(cx, 0.800, sub_t, ha="center", va="bottom", fontsize=6.5, color=TEXT_MUTED)

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 2: Impact Teaser (S1 Piercing -> S2 Oblique Evasion!) (7.00 x 2.40 in)
# ---------------------------------------------------------------------------
def plot_teaser_impact(adapter: FinalDataAdapter, hero_json: dict[str, Any] | None, out_stem: Path, *, ds: str = "dblp_tpami_2020", audit: dict[str, Any]) -> None:
    dv = adapter.delta_vis(ds)
    lay_1 = adapter.load_layout(ds, "proposed_vertical", 0)
    lay_2 = adapter.load_layout(ds, "proposed_selective_oblique", 0)
    r1, r2 = adapter.main_map[(ds, "proposed_vertical")], adapter.main_map[(ds, "proposed_selective_oblique")]

    ext = _extract_hero_from_external(hero_json, ds)
    info = _parse_algo_hero0(ext) or _find_pierce_evasion_fallback(lay_1, lay_2, dv, band_width=5)

    nid = str(info["node_id"])
    band = (int(info["band"][0]), int(info["band"][1]))
    xy_box = tuple(float(v) for v in info["xy_box"])
    az_opt = float(info.get("az_opt", 95.0))
    el_opt = float(info.get("el_opt", 26.0))
    s1_ps = info["s1_pierces"]
    s2_ps = info["s2_pierces"]
    pe_edges = {int(p["edge_idx"]) for p in s1_ps if band[0] <= int(p["layer"]) <= band[1]}

    hs_2 = get_layer_heights(lay_2, extract_layers(lay_2))
    heroes_full = auto_select_hero_oblique_vertices(lay_2, dv, top_k=5, min_alpha_deg=16.0)
    if nid and nid not in heroes_full:
        heroes_full = [nid] + heroes_full[:4]

    xl_full, yl_full = compute_tight_25d_limits([lay_1, lay_2], dv, azimuth=az_opt, elevation=el_opt, include_slab_labels=True, pad_x_frac=0.015, pad_y_frac=0.02, right_label_frac=0.098)
    xl_zoom, yl_zoom = compute_tight_25d_limits([lay_1, lay_2], dv, azimuth=az_opt, elevation=el_opt, xy_bbox=xy_box, z_slice=band, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.120)

    p1 = int(round(_rf(r1, "pen_3d_inclusive_mean")))
    p2 = int(round(_rf(r2, "pen_3d_inclusive_mean")))
    vpr2 = _rf(r2, "vpr_mean") * 100.0
    n_p1_band = sum(1 for p in s1_ps if band[0] <= int(p["layer"]) <= band[1])
    n_p2_band = sum(1 for p in s2_ps if band[0] <= int(p["layer"]) <= band[1])
    alpha_h = float(info.get("max_alpha_deg", 0.0))

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.34), facecolor=BG_WHITE)
    gs = gridspec.GridSpec(1, 4, figure=fig, width_ratios=[1.02, 1.02, 1.12, 1.12], wspace=0.055, left=0.008, right=0.992, top=0.810, bottom=0.025)
    add_impact_legend(fig, y=0.986, include_pierce=True, include_trace=True)

    ax_a = fig.add_subplot(gs[0, 0])
    render_studio_panel(
        ax_a, lay_1, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="studio_glass",
        fixed_xlim=xl_full, fixed_ylim=yl_full, trace_vertex=nid, trace_color=COL_PIERCE_RED,
        pierce_sites=s1_ps, pierce_ring_size=16.0,
        highlight_box_xy=xy_box, highlight_box_z_range=band,
        highlight_box_color=COL_PIERCE_RED, highlight_box_lw=0.95,
        title="", callout_text=f"$P_{{3D}}$={p1:,}", callout_pos=(0.03, 0.96),
    )

    ax_b = fig.add_subplot(gs[0, 1])
    render_studio_panel(
        ax_b, lay_2, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="studio_glass",
        hero_vertices=heroes_full, hero_lw=0.76, hero_halo_pad=0.44, hero_contact_size=1.8,
        trace_vertex=nid, fixed_xlim=xl_full, fixed_ylim=yl_full,
        highlight_box_xy=xy_box, highlight_box_z_range=band,
        highlight_box_color=COL_STAGE2, highlight_box_lw=0.95,
        title="", callout_text=f"$P_{{3D}}$={p2:,}, VPR={vpr2:.0f}%", callout_pos=(0.03, 0.96),
    )

    ax_c = fig.add_subplot(gs[0, 2])
    render_studio_panel(
        ax_c, lay_1, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="studio_glass",
        z_slice=band, xy_bbox=xy_box, fixed_xlim=xl_zoom, fixed_ylim=yl_zoom,
        trace_vertex=nid, trace_color=COL_PIERCE_RED, pierce_sites=s1_ps, pierce_ring_size=58.0,
        highlight_edge_indices=pe_edges, bg_face_alpha_scale=0.48, emphasize_true_vertices=True, hero_lw=1.75,
        inset_scale_bar_len=0.05, scale_bar_corner="right",
        title="", callout_text=f"id: {nid}", callout_pos=(0.03, 0.96),
        badge_text=f"Hub chain: {n_p1_band} pierces", badge_color=COL_PIERCE_RED,
        spine_color=COL_PIERCE_RED, spine_lw=0.80,
    )

    ax_d = fig.add_subplot(gs[0, 3])
    render_studio_panel(
        ax_d, lay_2, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="studio_glass",
        z_slice=band, xy_bbox=xy_box, fixed_xlim=xl_zoom, fixed_ylim=yl_zoom,
        trace_vertex=nid, trace_color=COL_TRACE_AMBER,
        pierce_sites=s2_ps, pierce_ring_size=58.0, highlight_edge_indices=pe_edges,
        bg_face_alpha_scale=0.48, ctx_obq_alpha=0.16, ctx_obq_lw=0.28, emphasize_true_vertices=True, hero_lw=1.75,
        inset_scale_bar_len=0.05, scale_bar_corner="right",
        title="", callout_text=f"az={az_opt:.0f}°, el={el_opt:.0f}°", callout_pos=(0.03, 0.96),
        badge_text=f"Cleared: {n_p2_band} pierces ($\\alpha$={alpha_h:.0f}°)", badge_color=COL_STAGE2,
        spine_color=COL_STAGE2, spine_lw=0.85,
    )

    # Pixel-aligned title row + arrows strictly inside title-row gaps (ZERO collision with -L29!)
    t_specs = [
        (ax_a, "(a) Stage 1 Vertical", COL_STAGE1),
        (ax_b, "(b) Stage 2 Selective", COL_STAGE2),
        (ax_c, f"(c) S1 Zoom L{band[0]}–L{band[1]}", COL_PIERCE_RED),
        (ax_d, f"(d) S2 Zoom L{band[0]}–L{band[1]}", COL_STAGE2),
    ]
    y_title = 0.850
    for ax_t, txt_t, col_t in t_specs:
        bp = ax_t.get_position()
        fig.text(0.5 * (bp.x0 + bp.x1), y_title, txt_t, ha="center", va="center", fontsize=6.9, fontweight="bold", color=col_t)
    ba, bb, bc, bd = ax_a.get_position(), ax_b.get_position(), ax_c.get_position(), ax_d.get_position()
    draw_connector_arrow(fig, 0.5 * (ba.x1 + bb.x0) - 0.014, y_title, 0.5 * (ba.x1 + bb.x0) + 0.014, y_title)
    draw_connector_arrow(fig, 0.5 * (bb.x1 + bc.x0) - 0.014, y_title, 0.5 * (bb.x1 + bc.x0) + 0.014, y_title, color=COL_PIERCE_RED)
    draw_connector_arrow(fig, 0.5 * (bc.x1 + bd.x0) - 0.014, y_title, 0.5 * (bc.x1 + bd.x0) + 0.014, y_title, color=COL_STAGE2)

    audit["teaser_impact"] = {"dataset": ds, "hero_vertex": nid, "band": list(band), "az_opt": az_opt, "el_opt": el_opt, "alpha_deg": alpha_h, "s1_pierces_in_band": n_p1_band, "s2_pierces_in_band": n_p2_band}
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 3: Paper-Ghost Anti-Cobweb Matched Bundles + Paired Pareto (7.00 x 2.75 in)
# ---------------------------------------------------------------------------
def plot_anticobweb_matched(adapter: FinalDataAdapter, hero_json: dict[str, Any] | None, out_stem: Path, *, ds: str = "dblp_tpami_2020", audit: dict[str, Any]) -> None:
    dv = adapter.delta_vis(ds)
    s2 = adapter.load_layout(ds, "proposed_selective_oblique", 0)
    uc = adapter.load_layout(ds, "unconstrained_oblique", 0)
    r2, ru = adapter.main_map[(ds, "proposed_selective_oblique")], adapter.main_map[(ds, "unconstrained_oblique")]

    ext = _extract_hero_from_external(hero_json, ds)
    hubs, az_ext, el_opt = _parse_algo_cobweb_hubs(ext)
    if len(hubs) < 4:
        hubs = _match_cobweb_hubs(s2, uc, dv, k=8)
    az_opt = az_ext if az_ext is not None else find_optimal_azimuth(s2, dv, hubs, elevation=el_opt)

    cmap_sel = {nid: COBWEB_PALETTE_SEL[i % len(COBWEB_PALETTE_SEL)] for i, nid in enumerate(hubs)}
    cmap_unc = {nid: COBWEB_PALETTE_UNC[i % len(COBWEB_PALETTE_UNC)] for i, nid in enumerate(hubs)}
    xl_f, yl_f = compute_tight_25d_limits([s2], dv, azimuth=az_opt, elevation=el_opt, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.145)

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 2.75), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.16, 1.0], wspace=0.22, left=0.012, right=0.984, top=0.83, bottom=0.245)

    leg_h = [
        Line2D([0], [0], color=COL_STAGE2, lw=1.7, label=f"Selective: {len(hubs)} matched hubs (parallel)"),
        Line2D([0], [0], color=COL_UNCONSTR, lw=1.7, label=f"Unconstrained: same {len(hubs)} hubs (tangled)"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.30, 0.985), ncol=1, frameon=False, fontsize=6.5)

    gs_l = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.05)
    ax_l = fig.add_subplot(gs_l[0, 0])
    render_studio_panel(
        ax_l, s2, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="paper_ghost",
        hero_vertices=hubs, hero_color_map=cmap_sel, hero_lw=1.35, hero_halo_pad=0.80, hero_contact_size=3.0,
        fixed_xlim=xl_f, fixed_ylim=yl_f, show_slabs=True,
        title="(a) Selective (Parallel)", title_color=COL_STAGE2,
        callout_text=f"$X_{{pil}}$={_rf(r2,'x_pil_25d_mean'):,.0f}, β={_rf(r2,'beta_mean_deg_mean'):.1f}°",
        spine_color=COL_STAGE2, spine_lw=0.70,
    )

    ax_r = fig.add_subplot(gs_l[0, 1])
    render_studio_panel(
        ax_r, uc, delta_vis=dv, azimuth=az_opt, elevation=el_opt, style_mode="paper_ghost",
        hero_vertices=hubs, hero_color_map=cmap_unc, hero_lw=1.35, hero_halo_pad=0.80, hero_contact_size=3.0,
        fixed_xlim=xl_f, fixed_ylim=yl_f, show_slabs=True, clip_to_unit_box=True,
        badge_text=f"stretch: $\\rho_B$={_rf(ru,'rho_b_mean'):.2f}", badge_color=COL_UNCONSTR,
        title="(b) Unconstrained (Cobweb)", title_color=COL_UNCONSTR,
        callout_text=f"$X_{{pil}}$={_rf(ru,'x_pil_25d_mean'):,.0f}, β={_rf(ru,'beta_mean_deg_mean'):.1f}°",
        spine_color=COL_UNCONSTR, spine_lw=0.70,
    )

    # Right: twinx-free paired same-seed 2D Pareto frontier
    gs_p = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], hspace=0.40)
    ax_p1, ax_p2 = fig.add_subplot(gs_p[0, 0]), fig.add_subplot(gs_p[1, 0])
    caps = [0.0, 15.0, 25.0, 35.0, 45.0]
    cap_colors = {0.0: COL_STAGE1, 15.0: "#64748b", 25.0: "#0284c7", 35.0: COL_STAGE2, 45.0: COL_UNCONSTR}
    ds_markers = {"marseille_fixed": "o", "dblp_tvcg": "s", "dblp_tpami_2020": "^", "vispubdata_2010_2021_lcc": "D"}
    min_vpr = 100.0
    for d in CORE4:
        p0_m = adapter.par_seed_map(d, 0.0, "pen_3d_inclusive")
        m0_m = adapter.par_seed_map(d, 0.0, "mvar")
        if not p0_m or not m0_m:
            continue
        p0_med, m0_med = max(1.0, statistics.median(p0_m.values())), statistics.median(m0_m.values())
        mk = ds_markers[d]
        xm, yp, ym = [], [], []
        for c in caps:
            vm, pm, mm = adapter.par_seed_map(d, c, "vpr"), adapter.par_seed_map(d, c, "pen_3d_inclusive"), adapter.par_seed_map(d, c, "mvar")
            if not vm or not pm or not mm:
                continue
            vprs = [100.0 * v for v in vm.values()]
            ps = [100.0 * pv / max(1.0, p0_m.get(s, p0_med)) for s, pv in pm.items()]
            dms = [mv - m0_m.get(s, m0_med) for s, mv in mm.items()]
            min_vpr = min(min_vpr, min(vprs))
            if len(vprs) > 1 and len(ps) == len(vprs) and len(dms) == len(vprs):
                ax_p1.scatter(vprs, ps, s=6, color=cap_colors[c], marker=mk, alpha=0.30, lw=0, zorder=2)
                ax_p2.scatter(vprs, dms, s=6, color=cap_colors[c], marker=mk, alpha=0.30, lw=0, zorder=2)
            vx, py, my = statistics.median(vprs), statistics.median(ps), statistics.median(dms)
            xm.append(vx); yp.append(py); ym.append(my)
            ax_p1.scatter([vx], [py], s=22 if c == 35.0 else 14, color=cap_colors[c], marker=mk, edgecolor=BG_WHITE, lw=0.4, zorder=5)
            ax_p2.scatter([vx], [my], s=22 if c == 35.0 else 14, color=cap_colors[c], marker=mk, edgecolor=BG_WHITE, lw=0.4, zorder=5)
        ax_p1.plot(xm, yp, color=GRID_MID, lw=0.75, zorder=1)
        ax_p2.plot(xm, ym, color=GRID_MID, lw=0.75, zorder=1)

    for ac in (ax_p1, ax_p2):
        ac.grid(True, color=GRID_LIGHT, ls="--", lw=0.45, zorder=0)
        ac.spines["top"].set_visible(False); ac.spines["right"].set_visible(False)
        ac.axvline(60.0, color=TEXT_SUBTLE, ls=":", lw=0.65, zorder=1)
        ac.tick_params(labelsize=6.5)
    x_lo = min(57.5, math.floor(min_vpr - 2.5))
    ax_p1.set_title(r"(c) $\alpha_{\mathrm{cap}}$ Trade-off: $P_{\mathrm{3D}}$ vs. VPR", fontsize=7.0, fontweight="bold", pad=2.5)
    ax_p1.set_ylabel(r"$P_{\mathrm{3D}}$ (% of S1)", fontsize=6.6); ax_p1.set_ylim(-5, 112); ax_p1.set_xlim(x_lo, 102.5); ax_p1.set_xticklabels([])
    ax_p2.axhline(0.0, color=TEXT_SUBTLE, ls="--", lw=0.55, zorder=1)
    ax_p2.set_title(r"(d) $\alpha_{\mathrm{cap}}$ Trade-off: $\Delta$MVAR vs. VPR", fontsize=7.0, fontweight="bold", pad=2.5)
    ax_p2.set_ylabel(r"$\Delta$MVAR vs. S1", fontsize=6.6); ax_p2.set_xlabel("Vertical Pillar Retention VPR (%)", fontsize=6.6); ax_p2.set_xlim(x_lo, 102.5)

    cap_h = [Line2D([0], [0], color=cap_colors[c], marker="o", ls="none", ms=3.8, label=f"{int(c)}°") for c in caps]
    ds_h = [Line2D([0], [0], color=TEXT_MUTED, marker=ds_markers[d], ls="none", ms=3.6, label=DATASET_LABELS[d].split(" ")[0]) for d in CORE4]
    fig.legend(handles=cap_h, ncol=5, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.76, 0.048), handletextpad=0.15, columnspacing=0.65)
    fig.legend(handles=ds_h, ncol=4, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.76, 0.004), handletextpad=0.15, columnspacing=0.65)

    audit["anticobweb_matched"] = {"dataset": ds, "hubs": hubs, "az_opt": az_opt}
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 4: All 4 Datasets Paper-Ghost Matched Hubs (7.00 x 4.45 in)
# ---------------------------------------------------------------------------
def plot_all4_cobweb_matched(adapter: FinalDataAdapter, hero_json: dict[str, Any] | None, out_stem: Path) -> None:
    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 4.45), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(2, 2, figure=fig, hspace=0.30, wspace=0.10, left=0.015, right=0.985, top=0.87, bottom=0.025)
    fig.legend(
        handles=[
            Line2D([0], [0], color=COL_STAGE2, lw=1.7, label="Selective Oblique (matched hubs: parallel ribbons)"),
            Line2D([0], [0], color=COL_UNCONSTR, lw=1.7, label="Unconstrained Oblique (same hubs: tangled cobweb)"),
        ],
        loc="upper center", bbox_to_anchor=(0.5, 0.988), ncol=2, frameon=False, fontsize=6.6,
    )

    for di, ds in enumerate(CORE4):
        dv = adapter.delta_vis(ds)
        s2 = adapter.load_layout(ds, "proposed_selective_oblique", 0)
        uc = adapter.load_layout(ds, "unconstrained_oblique", 0)
        r2, ru = adapter.main_map[(ds, "proposed_selective_oblique")], adapter.main_map[(ds, "unconstrained_oblique")]
        ext = _extract_hero_from_external(hero_json, ds)
        hubs, az_ext, el_c = _parse_algo_cobweb_hubs(ext)
        if len(hubs) < 4:
            hubs = _match_cobweb_hubs(s2, uc, dv, k=8)
        az = az_ext if az_ext is not None else find_optimal_azimuth(s2, dv, hubs, elevation=el_c)
        cmap_sel = {nid: COBWEB_PALETTE_SEL[i % len(COBWEB_PALETTE_SEL)] for i, nid in enumerate(hubs)}
        cmap_unc = {nid: COBWEB_PALETTE_UNC[i % len(COBWEB_PALETTE_UNC)] for i, nid in enumerate(hubs)}
        xl_f, yl_f = compute_tight_25d_limits([s2], dv, azimuth=az, elevation=el_c, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.145)

        gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[di // 2, di % 2], wspace=0.04)
        al = fig.add_subplot(gs_c[0, 0])
        render_studio_panel(
            al, s2, delta_vis=dv, azimuth=az, elevation=el_c, style_mode="paper_ghost",
            hero_vertices=hubs, hero_color_map=cmap_sel, hero_lw=1.30, hero_halo_pad=0.76, hero_contact_size=2.8,
            fixed_xlim=xl_f, fixed_ylim=yl_f, show_slabs=True,
            title="Selective Oblique", title_color=COL_STAGE2,
            callout_text=f"$X_{{pil}}$={_rf(r2,'x_pil_25d_mean'):,.0f}, VPR={100*_rf(r2,'vpr_mean'):.0f}%",
            spine_color=COL_STAGE2, spine_lw=0.65,
        )
        ar = fig.add_subplot(gs_c[0, 1])
        render_studio_panel(
            ar, uc, delta_vis=dv, azimuth=az, elevation=el_c, style_mode="paper_ghost",
            hero_vertices=hubs, hero_color_map=cmap_unc, hero_lw=1.30, hero_halo_pad=0.76, hero_contact_size=2.8,
            fixed_xlim=xl_f, fixed_ylim=yl_f, show_slabs=True, clip_to_unit_box=True,
            badge_text=f"$\\rho_B$={_rf(ru,'rho_b_mean'):.2f}", badge_color=COL_UNCONSTR,
            title="Unconstrained", title_color=COL_UNCONSTR,
            callout_text=f"$X_{{pil}}$={_rf(ru,'x_pil_25d_mean'):,.0f}, VPR={100*_rf(ru,'vpr_mean'):.0f}%",
            spine_color=COL_UNCONSTR, spine_lw=0.65,
        )
        bl, br = al.get_position(), ar.get_position()
        fig.text(0.5 * (bl.x0 + br.x1), max(bl.y1, br.y1) + 0.036, f"{DATASET_LABELS[ds]} ({len(hubs)} matched hubs)", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=INK)

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 5: 1:1 Inset & Studio Z-Slice (TVCG Stripe-Free, Vispub Identical Band!)
# ---------------------------------------------------------------------------
def plot_inset_impact(adapter: FinalDataAdapter, hero_json: dict[str, Any] | None, out_stem: Path, *, audit: dict[str, Any]) -> None:
    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 4.10), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(3, 1, figure=fig, height_ratios=[1.06, 1.06, 0.86], hspace=0.26, left=0.025, right=0.985, top=0.895, bottom=0.022)
    add_impact_legend(fig, y=0.985, include_ctx_obq=True)

    slice_ws = {}
    for ri, ds in enumerate(("dblp_tvcg", "vispubdata_2010_2021_lcc")):
        dv = adapter.delta_vis(ds)
        lay_c = adapter.load_layout(ds, "conventional_25d", 0)
        lay_2 = adapter.load_layout(ds, "proposed_selective_oblique", 0)
        rc, r2 = adapter.main_map[(ds, "conventional_25d")], adapter.main_map[(ds, "proposed_selective_oblique")]
        lvs_2 = extract_layers(lay_2)
        hs_2 = get_layer_heights(lay_2, lvs_2)
        _, _, r_2 = extract_layer_clean_rings(lay_2, lvs_2)

        # IDENTICAL band for BOTH Conv & Selective (honest apples-to-apples fix for Vispub!)
        band_shared = find_densest_window(r_2, len(hs_2), width=5)
        box_span = 0.24 if ds == "vispubdata_2010_2021_lcc" else 0.28
        zoom_c = find_active_xy_bbox([lay_c], z_slice=band_shared, quantile_trim=0.10, pad_frac=0.05)
        zoom_2 = find_active_xy_bbox([lay_2], z_slice=band_shared, quantile_trim=0.10, pad_frac=0.05)
        # Keep square window centered on active core
        for tag_z in (zoom_c, zoom_2):
            pass
        def _sq_center(bx):
            cx, cy = 0.5 * (bx[0] + bx[1]), 0.5 * (bx[2] + bx[3])
            h = 0.5 * box_span
            cx, cy = min(max(cx, h), 1.0 - h), min(max(cy, h), 1.0 - h)
            return (cx - h, cx + h, cy - h, cy + h)
        zoom_c, zoom_2 = _sq_center(zoom_c), _sq_center(zoom_2)
        heroes = auto_select_hero_oblique_vertices(lay_2, dv, top_k=5, min_alpha_deg=14.0, z_slice=band_shared)
        az = find_optimal_azimuth(lay_2, dv, heroes, elevation=32.0)

        xl_full, yl_full = compute_tight_25d_limits([lay_c, lay_2], dv, azimuth=az, elevation=32.0, include_slab_labels=True, pad_x_frac=0.04, pad_y_frac=0.04, right_label_frac=0.095)
        xl_zc, yl_zc = compute_tight_25d_limits([lay_c], dv, azimuth=az, elevation=32.0, xy_bbox=zoom_c, z_slice=band_shared, include_slab_labels=False, pad_x_frac=0.04, pad_y_frac=0.04)
        xl_z2, yl_z2 = compute_tight_25d_limits([lay_2], dv, azimuth=az, elevation=32.0, xy_bbox=zoom_2, z_slice=band_shared, include_slab_labels=False, pad_x_frac=0.04, pad_y_frac=0.04)
        hw = 0.5 * max(xl_zc[1] - xl_zc[0], xl_z2[1] - xl_z2[0])
        hh = 0.5 * max(yl_zc[1] - yl_zc[0], yl_z2[1] - yl_z2[0])
        xc, yc = 0.5 * (xl_zc[0] + xl_zc[1]), 0.5 * (yl_zc[0] + yl_zc[1])
        x2, y2 = 0.5 * (xl_z2[0] + xl_z2[1]), 0.5 * (yl_z2[0] + yl_z2[1])
        xl_zc_eq, yl_zc_eq = (xc - hw, xc + hw), (yc - hh, yc + hh)
        xl_z2_eq, yl_z2_eq = (x2 - hw, x2 + hw), (y2 - hh, y2 + hh)

        gs_r = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[ri], wspace=0.06)
        ch0 = chr(ord("a") + 4 * ri)

        ax0 = fig.add_subplot(gs_r[0, 0])
        render_studio_panel(ax0, lay_c, delta_vis=dv, azimuth=az, elevation=32.0, style_mode="studio_glass", fixed_xlim=xl_full, fixed_ylim=yl_full, highlight_box_xy=zoom_c, highlight_box_z_range=band_shared, highlight_box_color="#b45309", highlight_box_lw=1.18, highlight_box_halo=True, title=f"({ch0}) Conv. Full", title_color=TEXT_MUTED, callout_text=f"$r_{{med}}$={_rf(rc,'r_med_pt_mean'):.2f} pt")
        ax0.text(-0.04, 0.5, DATASET_LABELS[ds], transform=ax0.transAxes, rotation=90, va="center", ha="right", fontsize=6.9, fontweight="bold", color=INK)

        ax1 = fig.add_subplot(gs_r[0, 1])
        render_studio_panel(ax1, lay_c, delta_vis=dv, azimuth=az, elevation=32.0, style_mode="studio_glass", z_slice=band_shared, xy_bbox=zoom_c, fixed_xlim=xl_zc_eq, fixed_ylim=yl_zc_eq, show_slab_labels=False, emphasize_true_vertices=True, inset_scale_bar_len=0.05, title=f"({chr(ord(ch0)+1)}) Conv. 1:1 (L{band_shared[0]}–L{band_shared[1]})", title_color=TEXT_MUTED, spine_color="#b45309", spine_lw=0.68)

        ax2 = fig.add_subplot(gs_r[0, 2])
        render_studio_panel(ax2, lay_2, delta_vis=dv, azimuth=az, elevation=32.0, style_mode="studio_glass", hero_vertices=heroes, hero_lw=0.74, hero_halo_pad=0.44, hero_contact_size=1.6, fixed_xlim=xl_full, fixed_ylim=yl_full, highlight_box_xy=zoom_2, highlight_box_z_range=band_shared, highlight_box_color=COL_STAGE2, highlight_box_lw=1.15, highlight_box_halo=True, title=f"({chr(ord(ch0)+2)}) Selective Full", title_color=COL_STAGE2, callout_text=f"$r_{{med}}$={_rf(r2,'r_med_pt_mean'):.2f} pt")

        ax3 = fig.add_subplot(gs_r[0, 3])
        render_studio_panel(ax3, lay_2, delta_vis=dv, azimuth=az, elevation=32.0, style_mode="studio_glass", hero_vertices=heroes, hero_lw=1.02, hero_halo_pad=0.58, hero_contact_size=2.2, ctx_obq_alpha=0.22, ctx_obq_lw=0.34, z_slice=band_shared, xy_bbox=zoom_2, fixed_xlim=xl_z2_eq, fixed_ylim=yl_z2_eq, show_slab_labels=False, emphasize_true_vertices=True, inset_scale_bar_len=0.05, title=f"({chr(ord(ch0)+3)}) Sel. 1:1 (L{band_shared[0]}–L{band_shared[1]})", title_color=COL_STAGE2, spine_color=COL_STAGE2, spine_lw=0.72)

    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], wspace=0.10)
    for pi, ds in enumerate(("dblp_tpami_2020", "vispubdata_2010_2021_lcc")):
        dv = adapter.delta_vis(ds)
        s1 = adapter.load_layout(ds, "proposed_vertical", 0)
        s2 = adapter.load_layout(ds, "proposed_selective_oblique", 0)
        r1, r2 = adapter.main_map[(ds, "proposed_vertical")], adapter.main_map[(ds, "proposed_selective_oblique")]
        lvs1 = extract_layers(s1); hs1 = get_layer_heights(s1, lvs1); _, _, rr1 = extract_layer_clean_rings(s1, lvs1)
        band = find_densest_window(rr1, len(hs1), width=5)
        heroes = auto_select_hero_oblique_vertices(s2, dv, top_k=6, min_alpha_deg=14.0, z_slice=band)
        xl_s, yl_s = compute_tight_projected_limits([s1, s2], dv, azimuth=45.0, elevation=35.0, z_slice=band, pad_frac=0.012, right_label_frac=0.086)
        xy_box = find_active_xy_bbox([s1, s2], z_slice=band, quantile_trim=0.01, pad_frac=0.02)
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_b[0, pi], wspace=0.045)
        cl, cr = chr(ord("i") + 2 * pi), chr(ord("i") + 2 * pi + 1)

        axl = fig.add_subplot(sub_gs[0, 0])
        render_studio_panel(axl, s1, delta_vis=dv, azimuth=45.0, elevation=35.0, style_mode="studio_glass", z_slice=band, xy_bbox=xy_box, fixed_xlim=xl_s, fixed_ylim=yl_s, show_slabs=True, title=f"({cl}) {DATASET_LABELS[ds]} Vert. L{band[0]}–L{band[1]}", title_color=COL_STAGE1, callout_text=f"$P_{{3D}}$={int(round(_rf(r1,'pen_3d_inclusive_mean'))):,}", spine_color=COL_STAGE1, spine_lw=0.60)
        axr = fig.add_subplot(sub_gs[0, 1])
        render_studio_panel(axr, s2, delta_vis=dv, azimuth=45.0, elevation=35.0, style_mode="studio_glass", hero_vertices=heroes[:5], hero_lw=0.84, hero_halo_pad=0.48, hero_contact_size=1.8, z_slice=band, xy_bbox=xy_box, fixed_xlim=xl_s, fixed_ylim=yl_s, show_slabs=True, title=f"({cr}) {DATASET_LABELS[ds]} Sel. L{band[0]}–L{band[1]}", title_color=COL_STAGE2, callout_text=f"$P_{{3D}}$={int(round(_rf(r2,'pen_3d_inclusive_mean'))):,}", spine_color=COL_STAGE2, spine_lw=0.72)

        slice_ws[f"{ds}_s1"] = round(measure_dead_whitespace(s1, dv, xl_s, yl_s, z_slice=band), 4)
        slice_ws[f"{ds}_s2"] = round(measure_dead_whitespace(s2, dv, xl_s, yl_s, z_slice=band), 4)

    audit["zslice_impact_dead_ws"] = slice_ws
    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


# ---------------------------------------------------------------------------
# Figure 6: All 4 Datasets x 3 Stages (Zero Blue Sandstorm!) (7.00 x 5.20 in)
# ---------------------------------------------------------------------------
def plot_all4_3stage_impact(adapter: FinalDataAdapter, hero_json: dict[str, Any] | None, out_stem: Path) -> None:
    cols = [("conventional_25d", "Conv. 2.5D", TEXT_MUTED), ("proposed_vertical", "Stage 1 Vertical", COL_STAGE1), ("proposed_selective_oblique", "Stage 2 Selective Oblique", COL_STAGE2)]
    h_ratios, row_lims, row_lays, row_heroes, row_az = [], [], [], [], []
    for ds in CORE4:
        dv = adapter.delta_vis(ds)
        lays = [adapter.load_layout(ds, m, 0) for m, _, _ in cols]
        heroes = auto_select_hero_oblique_vertices(lays[2], dv, top_k=5, min_alpha_deg=14.0)
        ext = _extract_hero_from_external(hero_json, ds)
        cam_g = (ext.get("optimal_camera_global") or {}) if ext else {}
        az = float(cam_g.get("az_opt_deg", find_optimal_azimuth(lays[2], dv, heroes, elevation=30.0)))
        el_g = float(cam_g.get("el_opt_deg", 30.0))
        xl, yl = compute_tight_25d_limits(lays, dv, azimuth=az, elevation=el_g, include_slab_labels=True, pad_x_frac=0.015, pad_y_frac=0.02, right_label_frac=0.115)
        # Compact headroom so callout metrics clear L35 / L8 slab labels while enlarging models ~1.18x!
        yl = (yl[0], yl[1] + 0.11 * (yl[1] - yl[0]))
        h_ratios.append(max(0.70, min(1.22, (yl[1] - yl[0]) / max(1e-6, xl[1] - xl[0]))))
        row_lims.append((xl, yl)); row_lays.append(lays); row_heroes.append(heroes); row_az.append((az, el_g))

    fig = plt.figure(figsize=(VGTC_FULL_WIDTH_IN, 5.45), facecolor=BG_WHITE)
    outer = gridspec.GridSpec(len(CORE4), 1, figure=fig, height_ratios=h_ratios, hspace=0.10, left=0.028, right=0.992, top=0.905, bottom=0.010)
    add_impact_legend(fig, y=0.988, include_ctx_obq=True)

    col_centers = []
    for ri, ds in enumerate(CORE4):
        dv = adapter.delta_vis(ds)
        xl, yl = row_lims[ri]
        az_r, el_r = row_az[ri]
        gs_r = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[ri], wspace=0.015)
        for ci, (mkey, clbl, tcol) in enumerate(cols):
            ax = fig.add_subplot(gs_r[0, ci])
            row = adapter.main_map[(ds, mkey)]
            p3d = int(round(_rf(row, "pen_3d_inclusive_mean")))
            mv = _rf(row, "mvar_mean")
            rm = _rf(row, "r_med_pt_mean")
            sub = f"MVAR={mv:.3f}, r={rm:.2f}pt" if ci == 0 else f"$P_{{3D}}$={p3d:,}, MVAR={mv:.3f}"
            render_studio_panel(
                ax, row_lays[ri][ci], delta_vis=dv, azimuth=az_r, elevation=el_r, style_mode="studio_glass",
                hero_vertices=row_heroes[ri] if ci == 2 else None, hero_lw=0.72, hero_halo_pad=0.42, hero_contact_size=1.5,
                fixed_xlim=xl, fixed_ylim=yl, show_slabs=True,
                title="", callout_text=sub, callout_pos=(0.03, 0.97),
            )
            if ri == 0:
                bp = ax.get_position()
                col_centers.append((0.5 * (bp.x0 + bp.x1), clbl, tcol))
            if ci == 0:
                ax.text(-0.04, 0.5, DATASET_LABELS[ds], transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=6.9, fontweight="bold", color=INK)
    for cx, clbl, tcol in col_centers:
        fig.text(cx, 0.922, clbl, ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=tcol)

    save_pdf_and_png(fig, out_stem.with_suffix(".pdf"), out_stem.with_suffix(".png"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Render Visual Impact studio figures (isolated experiment).")
    parser.add_argument("--exp-dir", type=Path, default=ROOT / "results" / "experiments" / "visnotes_rev6_final_01", help="Verified final experiment directory (read-only).")
    parser.add_argument("--hero-json", type=Path, default=ROOT / "results" / "experiments" / "visnotes_rev6_visual_impact_01" / "hero_bundles.json", help="Optional hero bundles JSON from @algo-fixer.")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results" / "experiments" / "visnotes_rev6_visual_impact_01" / "figures", help="Output directory for visual impact figures.")
    parser.add_argument("--only", nargs="*", choices=("ab", "teaser", "cobweb", "all4cobweb", "inset", "all4"), default=None)
    args = parser.parse_args()

    setup_studio_rcparams(base_pt=7.0)
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    adapter = FinalDataAdapter(args.exp_dir)
    hero_json = _load_json(args.hero_json) if args.hero_json.is_file() else None
    print(f"[info] hero_json={'loaded' if hero_json else 'auto-fallback'} ({args.hero_json})")

    sel = set(args.only) if args.only else {"ab", "teaser", "cobweb", "all4cobweb", "inset", "all4"}
    audit: dict[str, Any] = {"exp_dir": str(args.exp_dir.resolve()), "hero_json_used": hero_json is not None}

    if "ab" in sel:
        plot_ab_style_comparison(adapter, hero_json, out_dir / "ab-style-comparison")
        print("[ok] ab-style-comparison")
    if "teaser" in sel:
        plot_teaser_impact(adapter, hero_json, out_dir / "teaser-vertical-to-oblique-impact", audit=audit)
        print("[ok] teaser-vertical-to-oblique-impact")
    if "cobweb" in sel:
        plot_anticobweb_matched(adapter, hero_json, out_dir / "anti-cobweb-matched-bundles", audit=audit)
        print("[ok] anti-cobweb-matched-bundles")
    if "all4cobweb" in sel:
        plot_all4_cobweb_matched(adapter, hero_json, out_dir / "all4-cobweb-matched-bundles")
        print("[ok] all4-cobweb-matched-bundles")
    if "inset" in sel:
        plot_inset_impact(adapter, hero_json, out_dir / "visual-comparison-inset-impact", audit=audit)
        print("[ok] visual-comparison-inset-impact")
    if "all4" in sel:
        plot_all4_3stage_impact(adapter, hero_json, out_dir / "all4-3stage-impact")
        print("[ok] all4-3stage-impact")

    audit_path = out_dir / "impact_render_audit.json"
    if args.only and audit_path.is_file():
        try:
            merged = _load_json(audit_path)
            merged.update(audit)
            audit = merged
        except Exception:
            pass
    audit_path.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[ok] wrote {audit_path}")


if __name__ == "__main__":
    main()
