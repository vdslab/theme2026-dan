#!/usr/bin/env python3
"""Visual readability & global layout aesthetics evaluator for visnotes_ab_comparison_01.

Integrates the perceptual metrics from
`experiments/visnotes_visual_refresh_01/evaluate_visual_metrics.py`:
  - Focus Visibility Ratio (Strict & Chromatic)
  - Sobel Edge Sharpness
  - Empirical WCAG 2.1 Focus Contrast Ratio & Figure-Ground CR Ratio
  - CVD (Vienot-Brettel 1999) & Grayscale pairwise CIEDE2000 palette audit

And adds 3 global layout aesthetic / hairball-outlier detection metrics:
  1. Effective drawing-area occupancy (non-background pixel convex hull & BB
     fraction of the full stage canvas)
  2. Outlier branch expansion ratio (`xy_span / core_span_q5_95` from layout JSON)
  3. Screen height-to-width aspect ratio (`H_screen / W_screen` of non-background
     rendered bounding box)

Can be imported by `render_ab_gallery.py` or invoked standalone via CLI.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
from itertools import groupby
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np
from PIL import Image
from shapely.geometry import MultiPoint, Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visual_refresh_01.evaluate_visual_metrics import (
    analyze_visibility_and_contrast,
    evaluate_palette_cvd_and_wcag,
    make_focus_only_layout,
    relative_luminance_srgb,
    wcag_contrast_ratio,
)

LIGHT_STAGE_RGB = np.array([248.0, 250.0, 252.0], dtype=np.float64)
DARK_STAGE_RGB = np.array([11.0, 17.0, 32.0], dtype=np.float64)


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _detect_background_rgb(im: np.ndarray, theme: str = "light") -> np.ndarray:
    """Use known viewer stage clear color (or fallback to border median)."""
    if theme == "dark":
        return DARK_STAGE_RGB.copy()
    if theme == "light":
        return LIGHT_STAGE_RGB.copy()
    border = np.concatenate([im[0, :, :], im[-1, :, :], im[:, 0, :], im[:, -1, :]], axis=0)
    return np.median(border, axis=0)


def _monotone_chain_hull_area(points_xy: np.ndarray) -> float:
    """Exact 2D convex hull area in O(m log m) via Andrew's monotone chain."""
    if len(points_xy) < 3:
        return 0.0
    pts = np.unique(points_xy, axis=0)
    if len(pts) < 3:
        return 0.0
    order = np.lexsort((pts[:, 1], pts[:, 0]))
    pts = pts[order]

    def cross(o: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
        return float((a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]))

    lower: list[np.ndarray] = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0.0:
            lower.pop()
        lower.append(p)

    upper: list[np.ndarray] = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0.0:
            upper.pop()
        upper.append(p)

    hull = np.asarray(lower[:-1] + upper[:-1], dtype=np.float64)
    if len(hull) < 3:
        return 0.0
    x = hull[:, 0]
    y = hull[:, 1]
    return float(0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _foreground_hull_area(fg_mask: np.ndarray) -> float:
    """Compute exact convex hull area of foreground pixels using per-row x extrema."""
    h, _w = fg_mask.shape
    row_has = np.any(fg_mask, axis=1)
    ys = np.nonzero(row_has)[0]
    if len(ys) == 0:
        return 0.0
    # Vectorized first/last True column per active row
    sub = fg_mask[ys]
    first_x = np.argmax(sub, axis=1)
    last_x = sub.shape[1] - 1 - np.argmax(sub[:, ::-1], axis=1)
    pts = np.vstack(
        [
            np.column_stack([first_x, ys]),
            np.column_stack([last_x, ys]),
        ]
    ).astype(np.float64)
    return _monotone_chain_hull_area(pts)


def _sobel_sharpness(im: np.ndarray, mask: np.ndarray) -> float:
    """Mean Sobel gradient magnitude over masked pixels."""
    if im.shape[0] < 3 or im.shape[1] < 3:
        return 0.0
    gray = 0.2126 * im[..., 0] + 0.7152 * im[..., 1] + 0.0722 * im[..., 2]
    gx = (
        -gray[:-2, :-2] + gray[:-2, 2:]
        - 2.0 * gray[1:-1, :-2] + 2.0 * gray[1:-1, 2:]
        - gray[2:, :-2] + gray[2:, 2:]
    ) / 4.0
    gy = (
        -gray[:-2, :-2] - 2.0 * gray[:-2, 1:-1] - gray[:-2, 2:]
        + gray[2:, :-2] + 2.0 * gray[2:, 1:-1] + gray[2:, 2:]
    ) / 4.0
    grad = np.hypot(gx, gy)
    inner = mask[1:-1, 1:-1]
    if not np.any(inner):
        return 0.0
    return float(np.mean(grad[inner]))


def compute_layout_geometry_aesthetics(payload: dict[str, Any]) -> dict[str, Any]:
    """Compute outlier branch expansion ratio and structural summary from layout JSON.

    Metric 2:
      outlier_expansion_ratio = xy_span / core_span_q5_95
    where:
      xy_span = max(max(x) - min(x), max(y) - min(y))
      core_span_q5_95 = max(q95(x) - q5(x), q95(y) - q5(y))
    """
    nodes = payload.get("nodes", [])
    edges = payload.get("hyperedges", [])
    if not nodes:
        return {
            "num_nodes": 0,
            "num_edges": len(edges),
            "num_layers": 0,
            "xy_span": 0.0,
            "core_span_q5_95": 0.0,
            "outlier_expansion_ratio": 1.0,
            "outlier_expansion_ratio_lcc": 1.0,
            "world_xy_aspect_ratio": 1.0,
        }

    xs = np.array([float(n["x"]) for n in nodes], dtype=np.float64)
    ys = np.array([float(n["y"]) for n in nodes], dtype=np.float64)
    span_x = float(xs.max() - xs.min())
    span_y = float(ys.max() - ys.min())
    xy_span = max(span_x, span_y)

    qx0, qx1 = np.percentile(xs, [5.0, 95.0])
    qy0, qy1 = np.percentile(ys, [5.0, 95.0])
    core_span_q5_95 = float(max(qx1 - qx0, qy1 - qy0))
    if core_span_q5_95 > 1e-12:
        outlier_ratio = xy_span / core_span_q5_95
    else:
        outlier_ratio = 1.0

    # Largest connected component q5-95 diagnostic (mirrors viewer_visnotes.js boundsOf().core)
    adj: dict[Any, list[Any]] = {n["id"]: [] for n in nodes}
    for e in edges:
        members = list(dict.fromkeys(e.get("nodes", [])))
        if len(members) >= 2:
            hub = members[0]
            for m in members[1:]:
                if hub in adj and m in adj:
                    adj[hub].append(m)
                    adj[m].append(hub)
    visited: set[Any] = set()
    best_comp: list[Any] = []
    for nid in adj:
        if nid in visited:
            continue
        comp: list[Any] = []
        stack = [nid]
        visited.add(nid)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        if len(comp) > len(best_comp):
            best_comp = comp
    node_xy = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    if len(best_comp) >= 4:
        cxs = np.array([node_xy[nid][0] for nid in best_comp], dtype=np.float64)
        cys = np.array([node_xy[nid][1] for nid in best_comp], dtype=np.float64)
        lqx0, lqx1 = np.percentile(cxs, [5.0, 95.0])
        lqy0, lqy1 = np.percentile(cys, [5.0, 95.0])
        lcc_core_span = float(max(lqx1 - lqx0, lqy1 - lqy0))
        outlier_ratio_lcc = xy_span / lcc_core_span if lcc_core_span > 1e-12 else 1.0
    else:
        outlier_ratio_lcc = outlier_ratio

    levels = sorted({round(float(e["layer"]), 6) for e in edges}) if edges else []
    world_aspect = (span_y / span_x) if span_x > 1e-12 else 1.0

    return {
        "num_nodes": len(nodes),
        "num_edges": len(edges),
        "num_layers": len(levels),
        "xy_span": round(xy_span, 6),
        "core_span_q5_95": round(core_span_q5_95, 6),
        "outlier_expansion_ratio": round(float(outlier_ratio), 4),
        "outlier_expansion_ratio_lcc": round(float(outlier_ratio_lcc), 4),
        "world_xy_aspect_ratio": round(float(world_aspect), 4),
    }


def count_vertex_piercings(payload: dict[str, Any], vertex_id: Any) -> dict[str, Any]:
    """Count exact non-member polygon penetrations for a given vertex pillar."""
    nodes = payload.get("nodes", [])
    edges = payload.get("hyperedges", [])
    node_map = {n["id"]: (float(n["x"]), float(n["y"])) for n in nodes}
    if vertex_id not in node_map:
        return {"vertex_id": vertex_id, "pierce_count": 0, "incident_edges": 0, "layer_span": 0, "pierced_edge_ids": []}

    vx, vy = node_map[vertex_id]
    v_pt = Point(vx, vy)
    incident = [e for e in edges if vertex_id in e.get("nodes", [])]
    if not incident:
        return {"vertex_id": vertex_id, "pierce_count": 0, "incident_edges": 0, "layer_span": 0, "pierced_edge_ids": []}

    occ_layers = sorted({float(e["layer"]) for e in incident})
    lo, hi = occ_layers[0], occ_layers[-1]
    span = hi - lo
    if span <= 1e-9:
        return {
            "vertex_id": vertex_id,
            "pierce_count": 0,
            "incident_edges": len(incident),
            "layer_span": 0,
            "pierced_edge_ids": [],
        }

    incident_ids = {e["id"] for e in incident}
    pierced_ids: list[Any] = []
    for edge in edges:
        if edge["id"] in incident_ids:
            continue
        layer = float(edge["layer"])
        if not (lo + 1e-9 < layer < hi - 1e-9):
            continue
        raw_pts = edge.get("render_polygon")
        if isinstance(raw_pts, list) and len(raw_pts) >= 3:
            ring = [(float(p[0]), float(p[1])) for p in raw_pts]
        else:
            ring = [node_map[nid] for nid in edge.get("nodes", []) if nid in node_map]
        ring = [pt for pt, _ in groupby(ring)]
        if len(ring) > 1 and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly.is_empty or poly.area <= 0.0:
            continue
        # Strictly inside (excludes boundary contact)
        if poly.contains(v_pt):
            pierced_ids.append(edge["id"])

    return {
        "vertex_id": vertex_id,
        "pierce_count": len(pierced_ids),
        "incident_edges": len(incident),
        "layer_span": int(round(span)) if abs(span - round(span)) < 1e-6 else round(span, 3),
        "min_layer": occ_layers[0],
        "max_layer": occ_layers[-1],
        "pierced_edge_ids": pierced_ids,
    }


def evaluate_overview_image(
    png_path: Path,
    layout_payload: dict[str, Any] | None = None,
    theme: str = "light",
    bg_threshold: float = 10.0,
) -> dict[str, Any]:
    """Evaluate global layout aesthetics & readability on a single rendered PNG.

    Computes:
      1. Effective drawing-area occupancy (convex hull & bounding box ratios)
      2. Outlier branch expansion ratio (`xy_span / core_span_q5_95`, if layout_payload provided)
      3. Screen height-to-width aspect ratio (`H_screen / W_screen`)
      + Sobel sharpness and empirical WCAG foreground contrast on rendered pixels.
    """
    im = np.asarray(Image.open(png_path).convert("RGB"), dtype=np.float64)
    h, w, _ = im.shape
    total_px = float(h * w)
    bg_rgb = _detect_background_rgb(im, theme=theme)
    bg_lum = float(relative_luminance_srgb(bg_rgb / 255.0))

    diff_bg = np.max(np.abs(im - bg_rgb), axis=-1)
    fg_mask = diff_bg > bg_threshold
    chroma = np.max(im, axis=-1) - np.min(im, axis=-1)
    chroma_mask = fg_mask & (chroma >= 18.0)

    ys, xs = np.nonzero(fg_mask)
    if len(xs) == 0:
        bbox_w = 0.0
        bbox_h = 0.0
        bbox_occ = 0.0
        hull_occ = 0.0
        core_bbox_occ = 0.0
        screen_aspect = 0.0
        core_screen_aspect = 0.0
        fg_med_cr = 1.0
        fg_p90_cr = 1.0
        chroma_med_cr = 1.0
        sobel_fg = 0.0
    else:
        x_min, x_max = float(xs.min()), float(xs.max())
        y_min, y_max = float(ys.min()), float(ys.max())
        bbox_w = x_max - x_min + 1.0
        bbox_h = y_max - y_min + 1.0
        bbox_occ = (bbox_w * bbox_h) / total_px
        hull_area = _foreground_hull_area(fg_mask)
        hull_occ = hull_area / total_px
        screen_aspect = bbox_h / bbox_w if bbox_w > 0.0 else 0.0

        qx0, qx1 = np.percentile(xs, [5.0, 95.0])
        qy0, qy1 = np.percentile(ys, [5.0, 95.0])
        cw = max(1.0, float(qx1 - qx0 + 1.0))
        ch = max(1.0, float(qy1 - qy0 + 1.0))
        core_bbox_occ = (cw * ch) / total_px
        core_screen_aspect = ch / cw

        lum = relative_luminance_srgb(im / 255.0)
        cr = wcag_contrast_ratio(lum, bg_lum)
        fg_crs = cr[fg_mask]
        fg_med_cr = float(np.median(fg_crs))
        fg_p90_cr = float(np.percentile(fg_crs, 90.0))
        chroma_med_cr = float(np.median(cr[chroma_mask])) if np.any(chroma_mask) else fg_med_cr
        sobel_fg = _sobel_sharpness(im, fg_mask)

    out: dict[str, Any] = {
        "image_path": str(png_path),
        "image_size_px": [int(w), int(h)],
        "foreground_pixel_ratio": round(float(len(xs) / total_px), 5),
        "effective_bbox_occupancy": round(float(bbox_occ), 4),
        "effective_hull_occupancy": round(float(hull_occ), 4),
        "core_pixel_bbox_occupancy": round(float(core_bbox_occ), 4),
        "screen_bbox_px": [round(bbox_w, 1), round(bbox_h, 1)],
        "screen_aspect_ratio": round(float(screen_aspect), 4),
        "core_screen_aspect_ratio": round(float(core_screen_aspect), 4),
        "foreground_sobel_sharpness": round(float(sobel_fg), 3),
        "empirical_wcag_fg_median_cr": round(float(fg_med_cr), 3),
        "empirical_wcag_fg_p90_cr": round(float(fg_p90_cr), 3),
        "empirical_wcag_chroma_median_cr": round(float(chroma_med_cr), 3),
    }

    if layout_payload is not None:
        geom = compute_layout_geometry_aesthetics(layout_payload)
        out.update(geom)
    else:
        out["outlier_expansion_ratio"] = None

    # Automatic hairball / outlier anomaly flags
    outlier_val = out.get("outlier_expansion_ratio")
    out["flags"] = {
        "outlier_branch_warning": bool(outlier_val is not None and outlier_val >= 2.0),
        "low_canvas_occupancy_warning": bool(hull_occ < 0.18),
        "extreme_aspect_ratio_warning": bool(screen_aspect > 1.80 or (0.0 < screen_aspect < 0.35)),
    }
    return out


def evaluate_1hop_pair(
    focus_only_png: Path,
    full_png: Path,
    layout_payload: dict[str, Any] | None = None,
    vertex_id: Any = None,
) -> dict[str, Any]:
    """Evaluate 1-hop perceptual readability reusing visnotes_visual_refresh_01 metrics."""
    vis = analyze_visibility_and_contrast(focus_only_png, full_png)
    ov = evaluate_overview_image(full_png, layout_payload=layout_payload)
    merged: dict[str, Any] = {
        "image_path": str(full_png),
        "focus_only_image_path": str(focus_only_png),
        **vis,
        "effective_bbox_occupancy": ov["effective_bbox_occupancy"],
        "effective_hull_occupancy": ov["effective_hull_occupancy"],
        "screen_aspect_ratio": ov["screen_aspect_ratio"],
        "outlier_expansion_ratio": ov.get("outlier_expansion_ratio"),
    }
    if layout_payload is not None and vertex_id is not None:
        merged["pierce_stats"] = count_vertex_piercings(layout_payload, vertex_id)
    return merged


def evaluate_gallery_manifest(manifest: dict[str, Any]) -> dict[str, Any]:
    """Score all overview and 1-hop entries listed in a render_ab_gallery manifest."""
    overview_rows: list[dict[str, Any]] = []
    one_hop_rows: list[dict[str, Any]] = []

    layout_cache: dict[str, dict[str, Any]] = {}

    def get_layout(path_str: str | None) -> dict[str, Any] | None:
        if not path_str:
            return None
        p = Path(path_str)
        if not p.is_file():
            return None
        key = str(p.resolve())
        if key not in layout_cache:
            layout_cache[key] = _load_json(p)
        return layout_cache[key]

    for item in manifest.get("overview_captures", []):
        img_p = Path(item["image_path"])
        if not img_p.is_file():
            continue
        payload = get_layout(item.get("layout_path"))
        metrics = evaluate_overview_image(img_p, layout_payload=payload, theme=item.get("theme", "light"))
        overview_rows.append(
            {
                "dataset": item["dataset"],
                "condition": item["condition"],
                "label": item.get("label", item["condition"]),
                "anonymized": bool(item.get("anonymized", False)),
                **metrics,
            }
        )

    for item in manifest.get("one_hop_captures", []):
        full_p = Path(item["full_image_path"])
        fo_p = Path(item["focus_only_image_path"]) if item.get("focus_only_image_path") else None
        if not full_p.is_file():
            continue
        payload = get_layout(item.get("layout_path"))
        hub_id = item.get("vertex_id")
        if fo_p and fo_p.is_file():
            metrics = evaluate_1hop_pair(fo_p, full_p, layout_payload=payload, vertex_id=hub_id)
        else:
            metrics = evaluate_overview_image(full_p, layout_payload=payload, theme=item.get("theme", "light"))
            if payload is not None and hub_id is not None:
                metrics["pierce_stats"] = count_vertex_piercings(payload, hub_id)
        one_hop_rows.append(
            {
                "dataset": item["dataset"],
                "condition": item["condition"],
                "label": item.get("label", item["condition"]),
                "variant": item.get("variant", "pierce_zghost"),
                "vertex_id": hub_id,
                "anonymized": bool(item.get("anonymized", False)),
                "image_path": str(full_p),
                **metrics,
            }
        )

    palette_cvd = evaluate_palette_cvd_and_wcag()

    return {
        "schema_version": "visnotes_ab_visual_eval_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_experiment_dir": manifest.get("source_experiment_dir"),
        "overview_metrics": overview_rows,
        "one_hop_metrics": one_hop_rows,
        "palette_perceptual": palette_cvd,
    }


def render_evaluation_markdown(summary: dict[str, Any]) -> str:
    """Format a concise Markdown report covering global aesthetics, 1-hop perceptual, and CVD."""
    lines: list[str] = []
    lines.append("# Visual Readability & Global Layout Aesthetics Summary (`visnotes_ab_comparison_01`)")
    lines.append("")
    lines.append(f"- Generated (UTC): `{summary['generated_utc']}`")
    if summary.get("source_experiment_dir"):
        lines.append(f"- Source directory: `{summary['source_experiment_dir']}`")
    lines.append("")

    # Section 1: Global Overview Aesthetics
    lines.append("## 1. Global Overview Aesthetics & Hairball/Outlier Detection")
    lines.append("")
    if summary.get("overview_metrics"):
        lines.append(
            "| Dataset | Condition | K | Hull Occ. | BB Occ. | Outlier Exp. (`span/q5-95`) | Screen H/W | Sobel | FG WCAG CR | Flags |"
        )
        lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
        for r in summary["overview_metrics"]:
            k_val = r.get("num_layers", "-")
            oer = r.get("outlier_expansion_ratio")
            oer_s = f"{oer:.2f}x" if isinstance(oer, (int, float)) else "-"
            flags = [k.replace("_warning", "") for k, v in (r.get("flags") or {}).items() if v]
            flag_s = ", ".join(flags) if flags else "OK"
            lines.append(
                f"| `{r['dataset']}` | `{r['condition']}` | {k_val} | "
                f"{r['effective_hull_occupancy']*100:.1f}% | {r['effective_bbox_occupancy']*100:.1f}% | "
                f"{oer_s} | {r['screen_aspect_ratio']:.2f} | "
                f"{r['foreground_sobel_sharpness']:.2f} | {r['empirical_wcag_fg_median_cr']:.2f}:1 | {flag_s} |"
            )
    else:
        lines.append("_No overview captures evaluated._")
    lines.append("")

    # Section 2: 1-Hop Perceptual Readability & Pierce Counts
    lines.append("## 2. 1-Hop Perceptual Visibility, Contrast & Pierce Diagnostics")
    lines.append("")
    if summary.get("one_hop_metrics"):
        lines.append(
            "| Dataset | Condition | Variant | Hub | Pierces | Strict Vis. | Chroma Vis. | Sobel | Focus CR | FG/BG CR | Hull Occ. |"
        )
        lines.append("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for r in summary["one_hop_metrics"]:
            ps = r.get("pierce_stats") or {}
            p_cnt = ps.get("pierce_count", "-")
            sv = f"{r['visibility_ratio_strict']:.3f}" if "visibility_ratio_strict" in r else "-"
            cv = f"{r['visibility_ratio_chromatic']:.3f}" if "visibility_ratio_chromatic" in r else "-"
            sb = f"{r.get('focus_mean_sobel_sharpness', r.get('foreground_sobel_sharpness', 0.0)):.2f}"
            fcr = (
                f"{r['empirical_wcag_focus_median_cr']:.2f}:1"
                if "empirical_wcag_focus_median_cr" in r
                else f"{r.get('empirical_wcag_fg_median_cr', 1.0):.2f}:1"
            )
            fgr = (
                f"{r['empirical_figure_ground_cr_ratio']:.2f}x"
                if "empirical_figure_ground_cr_ratio" in r
                else "-"
            )
            lines.append(
                f"| `{r['dataset']}` | `{r['condition']}` | `{r.get('variant', '-')}` | `V_{r.get('vertex_id')}` | "
                f"{p_cnt} | {sv} | {cv} | {sb} | {fcr} | {fgr} | {r['effective_hull_occupancy']*100:.1f}% |"
            )
    else:
        lines.append("_No 1-hop captures evaluated._")
    lines.append("")

    # Section 3: Palette CVD & WCAG Reference
    pal = summary.get("palette_perceptual", {})
    cvd = pal.get("cvd_and_grayscale", {}).get("after_full_12_colors", {})
    wcag = pal.get("wcag_palette", {})
    if cvd:
        lines.append("## 3. Palette CVD CIEDE2000 & WCAG 2.1 Reference (12-Color Okabe-Ito)")
        lines.append("")
        lines.append(
            f"- Crimson Pillar vs. `#f8fafc`: **{wcag.get('pillar_vs_bg_cr', 0):.2f}:1** "
            f"(vs. white halo: **{wcag.get('pillar_vs_white_halo_cr', 0):.2f}:1**)"
        )
        for mode in ("normal", "deuteranopia", "protanopia", "tritanopia", "grayscale"):
            if mode in cvd:
                m = cvd[mode]
                lines.append(
                    f"- `{mode}`: min $\\Delta E_{{00}}$ = **{m['min_delta_e2000']:.2f}**, "
                    f"median $\\Delta E_{{00}}$ = {m['median_delta_e2000']:.2f}"
                )
        lines.append("")

    return "\n".join(lines) + "\n"


def write_evaluation_summary(summary: dict[str, Any], out_dir: Path) -> dict[str, Path]:
    """Write visual evaluation summary to JSON, CSV (overview + 1-hop), and Markdown."""
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "visual_eval_summary.json"
    csv_path = out_dir / "visual_eval_summary.csv"
    md_path = out_dir / "visual_eval_summary.md"

    json_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    md_path.write_text(render_evaluation_markdown(summary), encoding="utf-8")

    # Unified flat CSV covering overview & 1-hop rows
    fieldnames = [
        "row_type",
        "dataset",
        "condition",
        "variant",
        "vertex_id",
        "num_nodes",
        "num_edges",
        "num_layers",
        "effective_hull_occupancy",
        "effective_bbox_occupancy",
        "core_pixel_bbox_occupancy",
        "outlier_expansion_ratio",
        "screen_aspect_ratio",
        "pierce_count",
        "visibility_ratio_strict",
        "visibility_ratio_chromatic",
        "sobel_sharpness",
        "wcag_focus_or_fg_median_cr",
        "wcag_figure_ground_cr_ratio",
        "outlier_branch_warning",
        "low_canvas_occupancy_warning",
        "extreme_aspect_ratio_warning",
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in summary.get("overview_metrics", []):
            fl = r.get("flags") or {}
            writer.writerow(
                {
                    "row_type": "overview",
                    "dataset": r.get("dataset"),
                    "condition": r.get("condition"),
                    "variant": "overview",
                    "vertex_id": "",
                    "num_nodes": r.get("num_nodes", ""),
                    "num_edges": r.get("num_edges", ""),
                    "num_layers": r.get("num_layers", ""),
                    "effective_hull_occupancy": r.get("effective_hull_occupancy", ""),
                    "effective_bbox_occupancy": r.get("effective_bbox_occupancy", ""),
                    "core_pixel_bbox_occupancy": r.get("core_pixel_bbox_occupancy", ""),
                    "outlier_expansion_ratio": r.get("outlier_expansion_ratio", ""),
                    "screen_aspect_ratio": r.get("screen_aspect_ratio", ""),
                    "pierce_count": "",
                    "visibility_ratio_strict": "",
                    "visibility_ratio_chromatic": "",
                    "sobel_sharpness": r.get("foreground_sobel_sharpness", ""),
                    "wcag_focus_or_fg_median_cr": r.get("empirical_wcag_fg_median_cr", ""),
                    "wcag_figure_ground_cr_ratio": "",
                    "outlier_branch_warning": fl.get("outlier_branch_warning", ""),
                    "low_canvas_occupancy_warning": fl.get("low_canvas_occupancy_warning", ""),
                    "extreme_aspect_ratio_warning": fl.get("extreme_aspect_ratio_warning", ""),
                }
            )
        for r in summary.get("one_hop_metrics", []):
            ps = r.get("pierce_stats") or {}
            writer.writerow(
                {
                    "row_type": "one_hop",
                    "dataset": r.get("dataset"),
                    "condition": r.get("condition"),
                    "variant": r.get("variant", ""),
                    "vertex_id": r.get("vertex_id", ""),
                    "num_nodes": "",
                    "num_edges": "",
                    "num_layers": "",
                    "effective_hull_occupancy": r.get("effective_hull_occupancy", ""),
                    "effective_bbox_occupancy": r.get("effective_bbox_occupancy", ""),
                    "core_pixel_bbox_occupancy": "",
                    "outlier_expansion_ratio": r.get("outlier_expansion_ratio", ""),
                    "screen_aspect_ratio": r.get("screen_aspect_ratio", ""),
                    "pierce_count": ps.get("pierce_count", ""),
                    "visibility_ratio_strict": r.get("visibility_ratio_strict", ""),
                    "visibility_ratio_chromatic": r.get("visibility_ratio_chromatic", ""),
                    "sobel_sharpness": r.get("focus_mean_sobel_sharpness", r.get("foreground_sobel_sharpness", "")),
                    "wcag_focus_or_fg_median_cr": r.get(
                        "empirical_wcag_focus_median_cr", r.get("empirical_wcag_fg_median_cr", "")
                    ),
                    "wcag_figure_ground_cr_ratio": r.get("empirical_figure_ground_cr_ratio", ""),
                    "outlier_branch_warning": "",
                    "low_canvas_occupancy_warning": "",
                    "extreme_aspect_ratio_warning": "",
                }
            )

    return {"json": json_path, "csv": csv_path, "md": md_path}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate visual readability and global layout aesthetics.")
    parser.add_argument("--manifest", type=Path, help="Gallery manifest JSON produced by render_ab_gallery.py")
    parser.add_argument("--out-dir", type=Path, help="Output directory for JSON/CSV/MD summaries")
    parser.add_argument("--image", type=Path, help="Single rendered PNG to evaluate (standalone mode)")
    parser.add_argument("--focus-only", type=Path, help="Optional Focus-Only PNG paired with --image")
    parser.add_argument("--layout", type=Path, help="Optional layout JSON for outlier expansion & pierce stats")
    parser.add_argument("--vertex", type=str, help="Optional vertex ID (int or str) for pierce counting")
    parser.add_argument("--theme", choices=("light", "dark"), default="light")
    args = parser.parse_args(argv)

    if args.manifest:
        manifest = _load_json(args.manifest)
        summary = evaluate_gallery_manifest(manifest)
        out_dir = args.out_dir or args.manifest.parent
        paths = write_evaluation_summary(summary, out_dir)
        print(f"Wrote evaluation summary: {paths['json']}")
        print(f"Wrote evaluation CSV:     {paths['csv']}")
        print(f"Wrote evaluation MD:      {paths['md']}")
        return 0

    if args.image:
        payload = _load_json(args.layout) if args.layout else None
        vid: Any = None
        if args.vertex is not None:
            try:
                vid = int(args.vertex)
            except ValueError:
                vid = args.vertex
        if args.focus_only:
            res = evaluate_1hop_pair(args.focus_only, args.image, layout_payload=payload, vertex_id=vid)
        else:
            res = evaluate_overview_image(args.image, layout_payload=payload, theme=args.theme)
            if payload is not None and vid is not None:
                res["pierce_stats"] = count_vertex_piercings(payload, vid)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0

    parser.error("Provide either --manifest or --image.")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
