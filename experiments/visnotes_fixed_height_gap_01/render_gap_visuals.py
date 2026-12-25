#!/usr/bin/env python3
"""Publication-grade visual comparison generator for visnotes_fixed_height_gap_01.

Renders strictly from saved verified JSON layouts and CSV summaries inside
`results/experiments/visnotes_fixed_height_gap_01/` (zero re-optimization, zero
modifications to raw data, existing code, or past results).

Generates 4 figures (both 300 dpi PNG and FontType-42 vector/hybrid PDF):
  1. fig1_comparison_qu_prev_fixed_height.{png,pdf}
     Exact paper Fig. 1 dataset (dblp_tpami_2020, seed0) and camera (az=45, el=18):
       (a) Qu et al., 2017 (greedy_firstfit, uniform native)
       (b) Prev. Joint (proposed_free, fixed_step_uniform, paper Fig. 1 exact)
       (c) Fixed-Height Uniform (proposed_free, H_ref)
       (d) Fixed-Height Norm. WF (proposed_free, H_ref, deff)
  2. comparison_4col_fixed_height_core.{png,pdf}
     3 core datasets (marseille_fixed, dblp_tpami_2020, dblp_tvcg; all seed0)
     x 4 columns (FixedXY H_ref | Free Fixed-Step | Free FH Unif H_ref | Free FH Norm. WF H_ref)
     paired with each stack's densest physical height band slice (dH = 0.20 * H_ref,
     global absolute-height color ramp -- zero Paradox B re-normalization).
  3. comparison_all8_overview_and_inverse.{png,pdf}
     All 8 public datasets ordered by s_ref descending (honestly showing inverse
     compression s < 1.0 on vispubdata, dblp_thms_2023, dblp_tpami, dblp_tor_2020):
     2.5D thumbnail trios (Fixed-Step | H_ref Unif | H_floor Unif) + quantitative bars.
  4. pareto_sweep_and_gap_diagnostics.{png,pdf}
     Continuous s-factor sweep curves (no twinx), Exp B1 post-hoc vs closed-loop
     fixed-K re-optimization comparisons, and sacrificial gap diagnostics (u_k profile,
     gap_max/gap_min, and dimensionless polygon-to-gap aspect ratio).
"""

from __future__ import annotations

import argparse
import csv
from itertools import groupby
import json
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, to_rgba
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np

from experiments.visnotes_visibility import extract_layers, projection_matrix

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_EXP_DIR = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_01"
DEFAULT_FIG_DIR = DEFAULT_EXP_DIR / "figures"

# ---------------------------------------------------------------------------
# Clean Blue-Free CVD-Safe Palette (synchronized with rev6 / paper Fig. 1 style)
# ---------------------------------------------------------------------------
BG_WHITE = "#ffffff"
INK = "#0f172a"
INK_PURE = "#000000"
TEXT_MUTED = "#475569"
TEXT_SUBTLE = "#64748b"
GRID_LIGHT = "#e2e8f0"
GRID_MID = "#cbd5e1"
PLATE_FILL = "#f6f6f6"
PLATE_EDGE = "#c4c4c4"
GUIDE_GRAY = "#cfd6df"

# Blue-free 4-stop absolute physical height ramp (low -> high)
LAYER_STOPS: tuple[str, ...] = ("#4f8f7d", "#a3a86b", "#d4a25e", "#c97b5d")
LAYER_CMAP = LinearSegmentedColormap.from_list("fh_blue_free_layers", list(LAYER_STOPS))

# Neutral slate vertical shared-vertex pillars (zero red birdcage!)
SLATE_PILLAR_SOFT = "#64748b"
SLATE_PILLAR = "#475569"
SLATE_PILLAR_HUB = "#334155"

# Slice band accent (muted amber, distinct from slate pillars & sage/terracotta stops)
BAND_ACCENT = "#b45309"

# Regime badge colors
COL_EXPAND = "#0f766e"
COL_MODEST = "#475569"
COL_INVERSE = "#b45309"
COL_INVERSE_STRONG = "#9f1239"

# Okabe-Ito-based quantitative chart colors (CVD-safe)
C_QU = "#64748b"        # slate
C_FX = "#7c7a57"        # olive-gray
C_FS = "#0072B2"        # blue (charts only, distinct from blue-free 2.5D faces)
C_FHU = "#009E73"       # bluish green
C_FHW = "#D55E00"       # vermilion
C_FHF = "#CC79A7"       # reddish purple
C_GOLD = "#E69F00"      # amber
C_INVERSE_BAR = "#d97706"

DATASET_LABELS: dict[str, str] = {
    "marseille_fixed": "Marseilles '13",
    "dblp_tvcg": "DBLP-TVCG '15–'17",
    "dblp_tpami": "DBLP-TPAMI '13–'15",
    "dblp_tor_2020": "DBLP-TOR '13–'20",
    "dblp_thms_2023": "DBLP-THMS+ '13–'23",
    "dblp_tpami_2020": "DBLP-TPAMI '13–'20",
    "vispubdata_2010_2021_lcc": "Vispubdata '10–'21 LCC",
    "dblp_tvcg_2013_2020": "DBLP-TVCG '13–'20",
}

DATASET_ORDER_DESC_SREF: tuple[str, ...] = (
    "marseille_fixed",
    "dblp_tpami_2020",
    "dblp_tvcg",
    "dblp_tvcg_2013_2020",
    "vispubdata_2010_2021_lcc",
    "dblp_thms_2023",
    "dblp_tpami",
    "dblp_tor_2020",
)

CORE_DATASETS: tuple[tuple[str, str], ...] = (
    ("marseille_fixed", "Marseilles '13 (seed0) — Expansion (s_ref = 4.71×)"),
    ("dblp_tpami_2020", "DBLP-TPAMI '13–'20 (seed0) — Fig. 1 Dataset (s_ref = 1.55×)"),
    ("dblp_tvcg", "DBLP-TVCG '15–'17 (seed0; Exp A single-seed) — Modest (s_ref = 1.125×)"),
)


def setup_rcparams() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "mathtext.fontset": "dejavusans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.edgecolor": GRID_MID,
            "axes.linewidth": 0.65,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "figure.facecolor": BG_WHITE,
            "axes.facecolor": BG_WHITE,
            "savefig.facecolor": BG_WHITE,
            "legend.frameon": False,
        }
    )


def save_fig(fig: plt.Figure, out_stem: Path, *, dpi: int = 300) -> tuple[Path, Path]:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_stem.with_suffix(".png")
    pdf_path = out_stem.with_suffix(".pdf")
    fig.savefig(png_path, format="png", dpi=dpi, facecolor=BG_WHITE)
    fig.savefig(pdf_path, format="pdf", dpi=dpi, facecolor=BG_WHITE)
    plt.close(fig)
    return png_path, pdf_path


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(val: str | float | None, default: float = float("nan")) -> float:
    if val is None or val == "":
        return default
    return float(val)


def _fmt_int(val: float | int) -> str:
    return f"{int(round(float(val))):,}"


# ---------------------------------------------------------------------------
# Per-panel Height-Exact 2.5D Geometry Helpers (NO single delta_vis assumption!)
# ---------------------------------------------------------------------------
def get_panel_physics(data: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (layers, unit_layer_heights, delta_ref) for one saved layout JSON.

    In visnotes_fixed_height_gap_01 layouts:
      - `layer_heights` already contains s * u_k (so z_phys = layer_heights * delta_ref).
      - `z_spacing["z_step_ratio"]` stores canonical delta_ref (NEVER double-multiplied).
    """
    layers = extract_layers(data)
    k_count = int(layers.max()) + 1 if len(layers) else 0
    raw_h = data.get("layer_heights")
    if isinstance(raw_h, list) and len(raw_h) >= k_count and k_count > 0:
        hs = np.asarray(raw_h[:k_count], dtype=np.float64)
    else:
        hs = np.arange(k_count, dtype=np.float64)
    zsp = data.get("z_spacing") or {}
    delta_ref = float(zsp["z_step_ratio"])
    return layers, hs, delta_ref


def project_unit_pts(
    xy_unit: np.ndarray,
    height_vals: np.ndarray | float,
    delta_ref: float,
    *,
    azimuth: float,
    elevation: float,
) -> np.ndarray:
    xy_c = xy_unit - 0.5
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, delta_ref)
    px = a * xy_c[:, 0] + b * xy_c[:, 1]
    py = d * xy_c[:, 0] + e * xy_c[:, 1] + np.asarray(height_vals, dtype=np.float64) * z_step
    return np.column_stack([px, py])


def project_phys_pts(
    xy_unit: np.ndarray,
    z_phys_vals: np.ndarray | float,
    *,
    azimuth: float,
    elevation: float,
) -> np.ndarray:
    """Project directly using physical height z_phys = layer_height * delta_ref."""
    return project_unit_pts(xy_unit, z_phys_vals, 1.0, azimuth=azimuth, elevation=elevation)


def fillet_polygon_ring(pts: np.ndarray, *, frac: float = 0.12) -> np.ndarray:
    n = len(pts)
    if n < 3 or frac <= 0.0:
        return pts
    f = min(0.18, max(0.0, float(frac)))
    p_prev = np.roll(pts, 1, axis=0)
    p_next = np.roll(pts, -1, axis=0)
    q_in = pts + f * (p_prev - pts)
    q_out = pts + f * (p_next - pts)
    q_mid = 0.25 * q_in + 0.50 * pts + 0.25 * q_out
    out = np.empty((n * 3, 2), dtype=np.float64)
    out[0::3], out[1::3], out[2::3] = q_in, q_mid, q_out
    return out


def extract_clean_rings(
    data: Mapping[str, Any],
) -> tuple[np.ndarray, dict[Any, int], list[tuple[int, list[int], np.ndarray]]]:
    nodes = data["nodes"]
    edges = data["hyperedges"]
    node_idx = {n["id"]: i for i, n in enumerate(nodes)}
    xy = np.asarray([(float(n["x"]), float(n["y"])) for n in nodes], dtype=np.float64)
    rings: list[tuple[int, list[int], np.ndarray]] = []
    for e_idx, edge in enumerate(edges):
        raw_ids = [node_idx[nid] for nid in edge.get("nodes", ()) if nid in node_idx]
        ring = [nid for nid, _ in groupby(raw_ids)]
        if len(ring) > 1 and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) >= 3:
            rings.append((e_idx, ring, xy[ring]))
    return xy, node_idx, rings


def extract_shared_vertex_pillars(
    rings: Sequence[tuple[int, list[int], np.ndarray]],
    layers: np.ndarray,
    k_count: int,
) -> list[tuple[int, list[int], int]]:
    vertex_layers: dict[int, set[int]] = {}
    for e_idx, ring, _ in rings:
        if e_idx >= len(layers):
            continue
        lv = int(layers[e_idx])
        if 0 <= lv < k_count:
            for vid in ring:
                vertex_layers.setdefault(vid, set()).add(lv)
    pillars: list[tuple[int, list[int], int]] = []
    for vid, lset in vertex_layers.items():
        if len(lset) >= 2:
            sl = sorted(lset)
            pillars.append((vid, sl, sl[-1] - sl[0]))
    return pillars


def compute_shared_frame(
    items: Sequence[Mapping[str, Any]],
    *,
    azimuth: float,
    elevation: float,
    xy_pad: float = 0.03,
    proj_pad_x: float = 0.035,
    proj_pad_y: float = 0.035,
    extra_left_frac: float = 0.0,
    extra_right_frac: float = 0.0,
    force_z_max: float | None = None,
    use_unit_square: bool = False,
) -> tuple[np.ndarray, tuple[float, float], tuple[float, float], float]:
    """Compute identical XY footprint, projected (xlim, ylim), and global z_max across panels."""
    xs, ys, pts = [], [], []
    z_max_obs = 0.0
    for data in items:
        layers, hs, dref = get_panel_physics(data)
        z_phys = hs * dref
        if len(z_phys):
            z_max_obs = max(z_max_obs, float(z_phys[-1]))
        _, _, rings = extract_clean_rings(data)
        for e_idx, _, ring_pts in rings:
            lv = int(layers[e_idx])
            zp = float(z_phys[lv]) if lv < len(z_phys) else 0.0
            xs.append(ring_pts[:, 0])
            ys.append(ring_pts[:, 1])
            pts.append(project_phys_pts(ring_pts, zp, azimuth=azimuth, elevation=elevation))

    z_max = max(z_max_obs, float(force_z_max) if force_z_max is not None else 0.0)
    if use_unit_square or not xs:
        base_rect = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64)
    else:
        ax_arr = np.concatenate(xs)
        ay_arr = np.concatenate(ys)
        x0 = max(0.0, float(ax_arr.min()) - xy_pad)
        x1 = min(1.0, float(ax_arr.max()) + xy_pad)
        y0 = max(0.0, float(ay_arr.min()) - xy_pad)
        y1 = min(1.0, float(ay_arr.max()) + xy_pad)
        base_rect = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], dtype=np.float64)

    pts.append(project_phys_pts(base_rect, 0.0, azimuth=azimuth, elevation=elevation))
    pts.append(project_phys_pts(base_rect, z_max, azimuth=azimuth, elevation=elevation))
    merged = np.vstack(pts)
    xmin, xmax = float(merged[:, 0].min()), float(merged[:, 0].max())
    ymin, ymax = float(merged[:, 1].min()), float(merged[:, 1].max())
    dx = max(1e-6, xmax - xmin)
    dy = max(1e-6, ymax - ymin)
    xlim = (xmin - (proj_pad_x + extra_left_frac) * dx, xmax + (proj_pad_x + extra_right_frac) * dx)
    ylim = (ymin - proj_pad_y * dy, ymax + proj_pad_y * dy)
    return base_rect, xlim, ylim, z_max


def find_densest_phys_band(
    data: Mapping[str, Any],
    band_dh: float,
) -> tuple[float, float, int, int, list[int]]:
    """Find densest physical height window [lo, lo + band_dh] containing the most faces."""
    layers, hs, dref = get_panel_physics(data)
    z_phys = hs * dref
    if len(z_phys) == 0:
        return 0.0, band_dh, 0, 0, []
    cnt = np.bincount(layers, minlength=len(z_phys))
    cands = sorted(
        set(
            [float(z) for z in z_phys]
            + [max(0.0, float(z) - band_dh + 1e-10) for z in z_phys]
        )
    )
    best = (-1, 0.0, band_dh, [])
    for lo in cands:
        hi = lo + band_dh
        in_b = [i for i, z in enumerate(z_phys) if lo - 1e-10 <= z <= hi + 1e-10]
        fc = int(sum(cnt[i] for i in in_b))
        if fc > best[0] or (fc == best[0] and lo < best[1]):
            best = (fc, lo, hi, in_b)
    return best[1], best[2], len(best[3]), best[0], best[3]


def _abs_layer_rgba(
    z_phys: float,
    h_color_max: float,
    *,
    n_faces: int,
    sliced: bool,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float], float]:
    t = float(np.clip(z_phys / max(1e-9, h_color_max), 0.0, 1.0))
    r, g, b, _ = LAYER_CMAP(t)
    if sliced:
        fa, ea, lw = 0.24, 0.78, 0.44
    elif n_faces > 650:
        fa, ea, lw = 0.145, 0.56, 0.26
    elif n_faces > 300:
        fa, ea, lw = 0.175, 0.65, 0.32
    elif n_faces > 150:
        fa, ea, lw = 0.21, 0.72, 0.38
    else:
        fa, ea, lw = 0.24, 0.80, 0.46
    dark = 0.64 - 0.08 * t
    return (r, g, b, fa), (r * dark, g * dark, b * dark, ea), lw


def render_stack_panel(
    ax: plt.Axes,
    data: Mapping[str, Any],
    *,
    azimuth: float,
    elevation: float,
    base_rect: np.ndarray,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    h_color_max: float,
    h_ref_line: float | None = None,
    h_top_ref_line: float | None = None,
    z_band: tuple[float, float] | None = None,
    is_slice_view: bool = False,
    show_z_rail: bool = False,
    z_rail_ticks: Sequence[tuple[float, str]] | None = None,
    fillet_frac: float = 0.12,
    show_pillars: bool = True,
    mini_mode: bool = False,
) -> dict[str, Any]:
    """Render one height-exact 2.5D stack using blue-free faces and slate vertical pillars."""
    xy, _, rings = extract_clean_rings(data)
    layers, hs, dref = get_panel_physics(data)
    z_phys = hs * dref
    k_count = max(1, len(z_phys))
    h_top = float(z_phys[-1]) if len(z_phys) else 0.0

    if is_slice_view and z_band is not None:
        h_lo_box, h_hi_box = float(z_band[0]), float(z_band[1])
        allowed_lvs = {i for i, z in enumerate(z_phys) if h_lo_box - 1e-10 <= z <= h_hi_box + 1e-10}
    else:
        h_lo_box, h_hi_box = 0.0, max(h_top, h_ref_line or 0.0, h_top_ref_line or 0.0)
        allowed_lvs = None

    # Base ground plate
    base_proj = project_phys_pts(base_rect, h_lo_box, azimuth=azimuth, elevation=elevation)
    ax.add_patch(
        MplPolygon(
            base_proj,
            closed=True,
            facecolor=PLATE_FILL,
            edgecolor=PLATE_EDGE,
            linewidth=0.45 if mini_mode else 0.55,
            zorder=1.0,
        )
    )

    # Outer wireframe box rails (subtle dotted light gray)
    if h_hi_box > h_lo_box:
        top_proj = project_phys_pts(base_rect, h_hi_box, azimuth=azimuth, elevation=elevation)
        back_idx = int(np.argmin(base_proj[:, 1]))
        side_idxs = sorted(range(4), key=lambda i: base_proj[i, 0])
        rail_idxs = sorted({back_idx, side_idxs[0], side_idxs[-1]})
        rails = [np.vstack([base_proj[i], top_proj[i]]) for i in rail_idxs]
        if is_slice_view:
            rails.append(np.vstack([top_proj, top_proj[:1]]))
        ax.add_collection(
            LineCollection(
                rails,
                colors=GUIDE_GRAY,
                linewidths=0.35 if mini_mode else 0.42,
                linestyles=(0, (2.0, 1.8)),
                zorder=1.15,
            )
        )

    # Reference H_ref dashed polygon ring (shows exact common height target across panels!)
    if not is_slice_view and h_ref_line is not None and h_ref_line > 0.0:
        ref_proj = project_phys_pts(base_rect, h_ref_line, azimuth=azimuth, elevation=elevation)
        ax.add_collection(
            LineCollection(
                [np.vstack([ref_proj, ref_proj[:1]])],
                colors=BAND_ACCENT if abs(h_top - h_ref_line) < 1e-4 else "#94a3b8",
                linewidths=0.70 if not mini_mode else 0.55,
                linestyles=(0, (3.2, 2.2)),
                alpha=0.80 if abs(h_top - h_ref_line) < 1e-4 else 0.65,
                zorder=1.35,
            )
        )

    # Highlighted physical height band prism on full stack (linked to slice row underneath)
    if not is_slice_view and z_band is not None:
        b_lo = project_phys_pts(base_rect, z_band[0], azimuth=azimuth, elevation=elevation)
        b_hi = project_phys_pts(base_rect, z_band[1], azimuth=azimuth, elevation=elevation)
        ax.add_collection(
            LineCollection(
                [np.vstack([b_lo, b_lo[:1]]), np.vstack([b_hi, b_hi[:1]])],
                colors=BAND_ACCENT,
                linewidths=0.68,
                linestyles="-",
                alpha=0.82,
                zorder=1.55,
            )
        )
        left_i = int(np.argmin(base_proj[:, 0]))
        right_i = int(np.argmax(base_proj[:, 0]))
        ax.add_collection(
            LineCollection(
                [np.vstack([b_lo[left_i], b_hi[left_i]]), np.vstack([b_lo[right_i], b_hi[right_i]])],
                colors=BAND_ACCENT,
                linewidths=0.78,
                alpha=0.85,
                zorder=1.56,
            )
        )

    # Subtle vertical Z scale bar at leftmost corner of Panel (a)
    if show_z_rail and z_rail_ticks:
        left_i = int(np.argmin(base_proj[:, 0]))
        lx = float(base_proj[left_i, 0]) - 0.042 * (xlim[1] - xlim[0])
        _, _, _, _, z_step1 = projection_matrix(azimuth, elevation, 1.0)
        ly0 = float(base_proj[left_i, 1])
        z_max_tick = max(t[0] for t in z_rail_ticks)
        ax.plot(
            [lx, lx],
            [ly0, ly0 + z_max_tick * z_step1],
            color=TEXT_MUTED,
            lw=0.8,
            solid_capstyle="butt",
            zorder=1800,
        )
        tick_w = 0.016 * (xlim[1] - xlim[0])
        for z_val, lbl in z_rail_ticks:
            ty = ly0 + z_val * z_step1
            is_ref = "H_ref" in lbl or "ref" in lbl.lower()
            ax.plot(
                [lx - tick_w, lx + tick_w * 0.4],
                [ty, ty],
                color=BAND_ACCENT if is_ref else TEXT_MUTED,
                lw=1.0 if is_ref else 0.7,
                zorder=1801,
            )
            ax.text(
                lx - tick_w * 1.4,
                ty,
                lbl,
                ha="right",
                va="center",
                fontsize=6.4,
                fontweight="bold" if is_ref else "normal",
                color=BAND_ACCENT if is_ref else TEXT_MUTED,
                zorder=1802,
            )

    # Collect polygon faces
    faces_by_lv: dict[int, list[tuple[float, int, np.ndarray, tuple, tuple]]] = {}
    visible_faces = 0
    for e_idx, _, pts in rings:
        lv = int(layers[e_idx])
        if allowed_lvs is not None and lv not in allowed_lvs:
            continue
        zp = float(z_phys[lv]) if lv < len(z_phys) else 0.0
        fpts = fillet_polygon_ring(pts, frac=fillet_frac)
        proj = project_phys_pts(fpts, zp, azimuth=azimuth, elevation=elevation)
        faces_by_lv.setdefault(lv, []).append((-float(proj[:, 1].mean()), e_idx, proj, (), ()))
        visible_faces += 1

    # Style faces after knowing visible_faces count
    _, _, base_lw = _abs_layer_rgba(0.0, h_color_max, n_faces=visible_faces, sliced=is_slice_view)
    if mini_mode:
        base_lw *= 0.78

    # Collect depth-sorted neutral-slate vertical shared-vertex pillars
    segs_by_lv: dict[int, list[tuple[float, np.ndarray, tuple, float]]] = {}
    contacts_by_lv: dict[int, list[np.ndarray]] = {}
    n_sh = 0
    if show_pillars and k_count >= 2:
        pillars = extract_shared_vertex_pillars(rings, layers, k_count)
        n_sh = len(pillars)
        if pillars:
            spans = sorted(p[2] for p in pillars)
            hub_thresh = max(3, spans[min(len(spans) - 1, int(0.82 * len(spans)))])
            if n_sh > 950:
                b_col, h_col = SLATE_PILLAR_SOFT, SLATE_PILLAR
                b_a, h_a = (0.18, 0.30) if not mini_mode else (0.14, 0.24)
                b_lw, h_lw = (0.30, 0.44) if not mini_mode else (0.22, 0.34)
            elif n_sh > 480:
                b_col, h_col = SLATE_PILLAR_SOFT, SLATE_PILLAR
                b_a, h_a = (0.22, 0.35) if not mini_mode else (0.17, 0.28)
                b_lw, h_lw = (0.35, 0.50) if not mini_mode else (0.26, 0.38)
            else:
                b_col, h_col = SLATE_PILLAR, SLATE_PILLAR_HUB
                b_a, h_a = (0.27, 0.42) if not mini_mode else (0.22, 0.35)
                b_lw, h_lw = (0.42, 0.58) if not mini_mode else (0.32, 0.46)
            if is_slice_view:
                b_a = min(0.55, b_a + 0.14)
                h_a = min(0.70, h_a + 0.16)
                b_lw *= 1.15
                h_lw *= 1.15

            v_idxs = np.asarray([p[0] for p in pillars], dtype=np.int64)
            b_pts = project_phys_pts(xy[v_idxs], 0.0, azimuth=azimuth, elevation=elevation)
            _, _, _, _, z_step1 = projection_matrix(azimuth, elevation, 1.0)
            for i, (_, lvs, span) in enumerate(pillars):
                bx, by = float(b_pts[i, 0]), float(b_pts[i, 1])
                depth_key = -by
                is_hub = span >= hub_thresh
                rgba = to_rgba(h_col, h_a) if is_hub else to_rgba(b_col, b_a)
                lw_p = h_lw if is_hub else b_lw
                for lv in lvs:
                    if allowed_lvs is None or lv in allowed_lvs:
                        contacts_by_lv.setdefault(lv, []).append(
                            np.array([bx, by + float(z_phys[lv]) * z_step1], dtype=np.float64)
                        )
                lo_i, hi_i = lvs[0], min(lvs[-1], k_count - 1)
                for lv in range(lo_i, hi_i):
                    if allowed_lvs is not None:
                        if lv not in allowed_lvs and (lv + 1) not in allowed_lvs:
                            continue
                        z0 = max(float(z_phys[lv]), h_lo_box)
                        z1 = min(float(z_phys[lv + 1]), h_hi_box)
                        if z1 <= z0 + 1e-12:
                            continue
                    else:
                        z0, z1 = float(z_phys[lv]), float(z_phys[lv + 1])
                    seg = np.array([[bx, by + z0 * z_step1], [bx, by + z1 * z_step1]], dtype=np.float64)
                    segs_by_lv.setdefault(lv, []).append((depth_key, seg, rgba, lw_p))

    dot_s = (1.6 if is_slice_view else (0.65 if n_sh > 600 else 1.25)) * (0.65 if mini_mode else 1.0)
    dot_a = (0.52 if is_slice_view else (0.30 if n_sh > 600 else 0.44))
    span_z = 2.2 / max(1, k_count)

    for lv in range(k_count):
        z0 = 3.0 + lv * span_z
        lf = faces_by_lv.get(lv)
        if lf:
            lf.sort(key=lambda item: (item[0], item[1]))
            fc, ec, _ = _abs_layer_rgba(float(z_phys[lv]), h_color_max, n_faces=visible_faces, sliced=is_slice_view)
            ax.add_collection(
                PolyCollection(
                    [f[2] for f in lf],
                    facecolors=[fc] * len(lf),
                    edgecolors=[ec] * len(lf),
                    linewidths=base_lw,
                    antialiaseds=True,
                    zorder=z0,
                )
            )
        cts = contacts_by_lv.get(lv)
        if cts:
            c_arr = np.asarray(cts, dtype=np.float64)
            ax.scatter(
                c_arr[:, 0],
                c_arr[:, 1],
                s=dot_s,
                c=SLATE_PILLAR_HUB,
                alpha=dot_a,
                linewidths=0.0,
                zorder=z0 + 0.4 * span_z,
            )
        sgs = segs_by_lv.get(lv)
        if sgs:
            sgs.sort(key=lambda item: item[0])
            ax.add_collection(
                LineCollection(
                    [s[1] for s in sgs],
                    colors=[s[2] for s in sgs],
                    linewidths=[s[3] for s in sgs],
                    capstyle="round",
                    zorder=z0 + 0.7 * span_z,
                )
            )

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    ax.set_rasterization_zorder(1000)
    return {"n_faces": visible_faces, "n_pillars": n_sh, "h_top": h_top, "k_count": k_count}


def add_bottom_colorbar_and_legend(
    fig: plt.Figure,
    y_fig: float,
    *,
    label_low: str = "0.00",
    label_high: str = "H_max",
    cbar_title: str = "Absolute physical height z",
    include_href_line: bool = True,
    include_band_box: bool = False,
) -> None:
    """Centered horizontal legend bar (blue-free height ramp + neutral-slate pillar glyph)."""
    fw, fh = fig.get_size_inches()
    bar_w = 0.20
    x0 = 0.17
    cax = fig.add_axes((x0, y_fig, bar_w, 0.012))
    grad = np.linspace(0.0, 1.0, 256)[None, :]
    cax.imshow(grad, aspect="auto", cmap=LAYER_CMAP, extent=(0.0, 1.0, 0.0, 1.0))
    cax.set_yticks([])
    cax.set_xticks([0.0, 0.5, 1.0])
    cax.set_xticklabels([label_low, "", label_high], fontsize=6.6, color=TEXT_MUTED)
    cax.tick_params(axis="x", length=2.0, pad=1.5, color=GRID_MID)
    for sp in cax.spines.values():
        sp.set_edgecolor(GRID_MID)
        sp.set_linewidth(0.5)
    cax.set_title(cbar_title, fontsize=6.8, color=INK, fontweight="bold", pad=2.5)

    handles: list[Any] = [
        Line2D([0], [0], color=SLATE_PILLAR, lw=1.0, marker="o", markersize=2.6, markerfacecolor=SLATE_PILLAR_HUB,
               markeredgecolor="none", label="Depth-sorted shared-vertex vertical pillar (neutral slate)"),
    ]
    if include_href_line:
        handles.append(
            Line2D([0], [0], color=BAND_ACCENT, lw=0.95, ls=(0, (3.2, 2.2)), label="Target fixed height H_ref")
        )
    if include_band_box:
        handles.append(
            Line2D([0], [0], color=BAND_ACCENT, lw=1.0, ls="-", label="Densest physical band (ΔH = 0.20 H_ref)")
        )
    fig.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(0.40, y_fig + 0.008),
        ncol=len(handles),
        fontsize=6.8,
        handlelength=2.1,
        columnspacing=1.6,
        frameon=False,
    )


# ---------------------------------------------------------------------------
# Figure 1: Paper Fig. 1 Exact Side-by-Side Comparison (4 panels, dblp_tpami_2020)
# ---------------------------------------------------------------------------
def build_fig1_comparison(
    exp_dir: Path,
    out_dir: Path,
    per_case_idx: Mapping[tuple[str, str, str, str], dict[str, str]],
) -> tuple[Path, Path]:
    ds = "dblp_tpami_2020"
    az, el = 45.0, 18.0  # Exact paper Fig. 1 camera!
    specs = [
        (
            "(a) Qu et al., 2017",
            "Greedy-FirstFit (uniform, native)",
            "greedy_firstfit",
            "fixed_step_uniform",
            "native",
            "",
        ),
        (
            "(b) Prev. Joint (Fig. 1 exact)",
            "Proposed Free-2.5D (fixed-step uniform)",
            "proposed_free",
            "fixed_step_uniform",
            "native",
            "ws_note",
        ),
        (
            "(c) Fixed-Height Uniform",
            "Proposed Free-2.5D (stretched to H_ref)",
            "proposed_free",
            "cross_layout_fixed_height_uniform",
            "H_ref",
            "",
        ),
        (
            "(d) Fixed-Height Norm. WF",
            "Proposed Free-2.5D (H_ref, δ_eff WF)",
            "proposed_free",
            "normalized_fh_wf_deff",
            "H_ref",
            "",
        ),
    ]

    layouts = []
    rows = []
    for _, _, m, reg, rk, _ in specs:
        r = per_case_idx[(ds, m, reg, rk)]
        rows.append(r)
        layouts.append(load_json(ROOT / r["layout_json_path"]))

    ws_row = per_case_idx[(ds, "proposed_free", "within_stack_adaptive", "native")]
    h_ref = float(rows[0]["H_ref"])
    h_greedy = float(rows[0]["H_greedy"])
    h_shared_max = max(h_greedy, h_ref)

    base_rect, xlim, ylim, _ = compute_shared_frame(
        layouts,
        azimuth=az,
        elevation=el,
        xy_pad=0.03,
        proj_pad_x=0.03,
        proj_pad_y=0.03,
        extra_left_frac=0.10,
        force_z_max=h_shared_max,
    )
    stack_aspect = (ylim[1] - ylim[0]) / (xlim[1] - xlim[0])

    fig_w = 14.0
    panel_gap = 0.24
    margin_l, margin_r = 0.34, 0.22
    panel_w = (fig_w - margin_l - margin_r - 3 * panel_gap) / 4.0
    panel_h = panel_w * stack_aspect
    top_space = 1.24
    bottom_space = 1.94
    fig_h = top_space + panel_h + bottom_space

    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.text(
        0.5,
        1.0 - 0.14 / fig_h,
        "Fig. 1 Comparison on DBLP-TPAMI '13–'20 (seed0, Paper Teaser Camera: az = 45°, el = 18°)",
        ha="center",
        va="top",
        fontsize=12.0,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        1.0 - 0.43 / fig_h,
        f"Identical world frame, polygon footprint, and absolute physical-height color scale (K_ref = 46, H_ref = {h_ref:.3f}, H_greedy = {h_greedy:.3f}, δ_ref = 1/60)",
        ha="center",
        va="top",
        fontsize=8.2,
        color=TEXT_MUTED,
    )

    z_ticks = [
        (0.0, "0.00"),
        (0.25, "0.25"),
        (0.50, "0.50"),
        (h_ref, f"H_ref\n{h_ref:.2f}"),
        (h_greedy, f"{h_greedy:.2f}"),
    ]

    for i, ((title, subtitle, m, reg, rk, flag), data, r) in enumerate(zip(specs, layouts, rows)):
        px = margin_l + i * (panel_w + panel_gap)
        py = bottom_space
        ax = fig.add_axes((px / fig_w, py / fig_h, panel_w / fig_w, panel_h / fig_h))
        render_stack_panel(
            ax,
            data,
            azimuth=az,
            elevation=el,
            base_rect=base_rect,
            xlim=xlim,
            ylim=ylim,
            h_color_max=h_shared_max,
            h_ref_line=h_ref,
            h_top_ref_line=h_greedy,
            show_z_rail=(i == 0),
            z_rail_ticks=z_ticks if i == 0 else None,
            fillet_frac=0.14,
        )

        cx = (px + 0.5 * panel_w) / fig_w
        # Top titles above each panel
        fig.text(cx, (py + panel_h + 0.24) / fig_h, title, ha="center", va="bottom",
                 fontsize=9.3, fontweight="bold", color=INK_PURE)
        fig.text(cx, (py + panel_h + 0.05) / fig_h, subtitle, ha="center", va="bottom",
                 fontsize=7.3, color=TEXT_MUTED)

        # Clean aligned metric card below each panel
        card_y = 0.92
        card_h = 0.92
        card = FancyBboxPatch(
            ((px + 0.06) / fig_w, card_y / fig_h),
            (panel_w - 0.12) / fig_w,
            card_h / fig_h,
            boxstyle="round,pad=0.004,rounding_size=0.008",
            transform=fig.transFigure,
            facecolor="#f8fafc",
            edgecolor=BAND_ACCENT if i >= 2 else GRID_MID,
            linewidth=0.9 if i >= 2 else 0.6,
            zorder=10,
        )
        fig.patches.append(card)

        k_v = int(r["num_layers"])
        s_v = float(r["s_factor"])
        h_v = float(r["actual_total_height_phys"])
        m35 = float(r["mvar_35"])
        m18 = float(r["mvar_18"])
        cvr = float(r["cvr80_35"])
        bint = _fmt_int(r["b_int"])
        bphys = float(r["b_phys"])
        ink = float(r["ink_ratio_35"])
        gr = float(r["gap_ratio_max_min"])

        lines = [
            f"K = {k_v}   |   H = {h_v:.3f}   |   s = {s_v:.2f}×",
            f"MVAR@35° = {m35:.3f}   (@18° = {m18:.3f})",
            f"CVR80 = {cvr:.3f}   |   gap max/min = {gr:.2f}",
            f"B_int = {bint}   |   B_phys = {bphys:.1f}   |   inkRat = {ink:.3f}",
        ]
        ly_top = card_y + card_h - 0.12
        for li, txt in enumerate(lines):
            fig.text(
                cx,
                (ly_top - li * 0.175) / fig_h,
                txt,
                ha="center",
                va="top",
                fontsize=7.3 if li != 1 else 7.6,
                fontweight="bold" if li in (0, 1) else "normal",
                color=INK_PURE if li in (0, 1) else TEXT_MUTED,
                zorder=11,
            )

        if flag == "ws_note":
            fig.text(
                cx,
                (card_y + 0.04) / fig_h,
                f"Saved Within-Stack JSON: MVAR@35°={float(ws_row['mvar_35']):.3f}, @18°={float(ws_row['mvar_18']):.3f}, B_phys={float(ws_row['b_phys']):.1f}",
                ha="center",
                va="bottom",
                fontsize=6.1,
                style="italic",
                color=TEXT_SUBTLE,
                zorder=11,
            )

    add_bottom_colorbar_and_legend(
        fig,
        y_fig=0.45 / fig_h,
        label_low="0.00",
        label_high=f"{h_shared_max:.2f}",
        cbar_title="Absolute physical height z (blue-free)",
        include_href_line=True,
        include_band_box=False,
    )
    fig.text(
        0.5,
        0.08 / fig_h,
        "Note: Paper Fig. 1 draws panel (b) with uniform delta_vis (overwriting saved Within-Stack heights) in mono_blue. Here all 4 panels share the blue-free height ramp for cross-panel height legibility; (c)(d) match H_ref = 0.750 (21% shorter than Qu et al.'s 0.950).",
        ha="center",
        va="bottom",
        fontsize=6.4,
        color=TEXT_SUBTLE,
    )

    return save_fig(fig, out_dir / "fig1_comparison_qu_prev_fixed_height")


# ---------------------------------------------------------------------------
# Figure 2: Core 3 Datasets x 4 Columns + Densest 0.20 H_ref Physical Band Slice
# ---------------------------------------------------------------------------
def build_core_4col_comparison(
    exp_dir: Path,
    out_dir: Path,
    per_case_idx: Mapping[tuple[str, str, str, str], dict[str, str]],
) -> tuple[Path, Path]:
    az, el = 45.0, 35.0  # Matches primary MVAR@35° metric
    col_specs = [
        ("FixedXY (H_ref)", "proposed_fixedxy", "cross_layout_fixed_height_uniform", "H_ref"),
        ("Free Fixed-Step", "proposed_free", "fixed_step_uniform", "native"),
        ("Free FH Uniform (H_ref)", "proposed_free", "cross_layout_fixed_height_uniform", "H_ref"),
        ("Free FH Norm. WF (H_ref)", "proposed_free", "normalized_fh_wf_deff", "H_ref"),
    ]

    fig = plt.figure(figsize=(14.4, 16.4))
    fig.text(
        0.5,
        0.986,
        "Core 4-Column Fixed-Height Comparison & Densest Physical Band Slices (az = 45°, el = 35°)",
        ha="center",
        va="top",
        fontsize=12.6,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.968,
        "Top sub-row per dataset: full 2.5D stack (shared world frame, dashed H_ref). Bottom sub-row: each stack's densest ΔH = 0.20 H_ref band (global height color scale; no re-normalization).",
        ha="center",
        va="top",
        fontsize=8.2,
        color=TEXT_MUTED,
    )

    outer_gs = gridspec.GridSpec(
        3,
        1,
        figure=fig,
        top=0.905,
        bottom=0.055,
        left=0.035,
        right=0.975,
        hspace=0.20,
    )
    # Place 4 global column headers cleanly ABOVE all dataset row banners
    col_x_centers = np.linspace(0.035, 0.975, 5)
    for c_i, (col_lbl, _, _, _) in enumerate(col_specs):
        cx_h = 0.5 * (col_x_centers[c_i] + col_x_centers[c_i + 1])
        fig.text(
            cx_h,
            0.942,
            col_lbl,
            ha="center",
            va="center",
            fontsize=9.4,
            fontweight="bold",
            color=BAND_ACCENT if c_i >= 2 else INK_PURE,
        )
    fig.add_artist(
        Line2D([0.035, 0.975], [0.931, 0.931], transform=fig.transFigure, color=GRID_MID, lw=0.8)
    )

    for r_idx, (ds, ds_title) in enumerate(CORE_DATASETS):
        rows = [per_case_idx[(ds, m, reg, rk)] for _, m, reg, rk in col_specs]
        layouts = [load_json(ROOT / r["layout_json_path"]) for r in rows]
        h_ref = float(rows[0]["H_ref"])
        band_dh = 0.20 * h_ref

        base_rect_f, xlim_f, ylim_f, z_max_f = compute_shared_frame(
            layouts,
            azimuth=az,
            elevation=el,
            xy_pad=0.025,
            proj_pad_x=0.03,
            proj_pad_y=0.03,
            extra_left_frac=0.09,
            force_z_max=h_ref,
        )
        # Band metadata per layout (each stack's densest physical band of width dH = 0.20 H_ref)
        bands = [find_densest_phys_band(d, band_dh) for d in layouts]
        # Slice shared XY footprint and fixed vertical height span = band_dh (shifted to [0, band_dh])
        s_pts = np.vstack([
            project_phys_pts(base_rect_f, 0.0, azimuth=az, elevation=el),
            project_phys_pts(base_rect_f, band_dh, azimuth=az, elevation=el),
        ])
        sdx = float(s_pts[:, 0].max() - s_pts[:, 0].min())
        sdy = float(s_pts[:, 1].max() - s_pts[:, 1].min())
        sx_lim = (float(s_pts[:, 0].min()) - 0.04 * sdx, float(s_pts[:, 0].max()) + 0.04 * sdx)
        sy_lim = (float(s_pts[:, 1].min()) - 0.05 * sdy, float(s_pts[:, 1].max()) + 0.05 * sdy)

        inner_gs = gridspec.GridSpecFromSubplotSpec(
            2,
            4,
            subplot_spec=outer_gs[r_idx],
            height_ratios=[1.80, 0.95],
            hspace=0.30,
            wspace=0.08,
        )

        # Row title banner (cleanly separated below column header rule / previous row)
        bbox_r = outer_gs[r_idx].get_position(fig)
        fig.text(
            0.038,
            bbox_r.y1 + 0.005,
            f"{ds_title}   |   H_ref = {h_ref:.3f}   |   Band ΔH = 0.20 H_ref = {band_dh:.3f}",
            ha="left",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color=INK_PURE,
        )

        z_ticks = [(0.0, "0"), (round(h_ref * 0.5, 2), f"{h_ref*0.5:.2f}"), (h_ref, f"H_ref\n{h_ref:.2f}")]
        for c_idx, ((col_lbl, _, _, _), data, r, (b_lo, b_hi, n_lv, n_f, _)) in enumerate(
            zip(col_specs, layouts, rows, bands)
        ):
            # Full stack axis
            ax_f = fig.add_subplot(inner_gs[0, c_idx])
            render_stack_panel(
                ax_f,
                data,
                azimuth=az,
                elevation=el,
                base_rect=base_rect_f,
                xlim=xlim_f,
                ylim=ylim_f,
                h_color_max=z_max_f,
                h_ref_line=h_ref,
                z_band=(b_lo, b_hi),
                show_z_rail=(c_idx == 0),
                z_rail_ticks=z_ticks if c_idx == 0 else None,
            )

            pf = ax_f.get_position()
            k_v = int(r["num_layers"])
            s_v = float(r["s_factor"])
            h_v = float(r["actual_total_height_phys"])
            m35 = float(r["mvar_35"])
            cvr = float(r["cvr80_35"])
            bp = float(r["b_phys"])
            ink = float(r["ink_ratio_35"])
            fig.text(
                pf.x0 + 0.5 * pf.width,
                pf.y0 - 0.002,
                f"K={k_v}, s={s_v:.2f}×, H={h_v:.3f}\nMVAR@35°={m35:.3f} | CVR80={cvr:.3f} | B_phys={bp:.1f} | ink={ink:.3f}",
                ha="center",
                va="top",
                fontsize=6.25,
                color=INK,
                linespacing=1.28,
            )

            # Slice axis: shift z coordinates by -b_lo ONLY for vertical framing, keeping TRUE global color z_phys / z_max_f!
            ax_s = fig.add_subplot(inner_gs[1, c_idx])
            _render_shifted_slice(
                ax_s,
                data,
                b_lo=b_lo,
                b_hi=b_hi,
                h_color_max=z_max_f,
                azimuth=az,
                elevation=el,
                base_rect=base_rect_f,
                xlim=sx_lim,
                ylim=sy_lim,
            )
            ps = ax_s.get_position()
            win_mvar = float(r["mvar_band_020h"])
            fig.text(
                ps.x0 + 0.5 * ps.width,
                ps.y0 - 0.002,
                f"Band [{b_lo:.3f}, {b_hi:.3f}] ({n_lv} L, {n_f} faces) | win-avg MVAR₀.₂H={win_mvar:.3f}",
                ha="center",
                va="top",
                fontsize=6.1,
                color=BAND_ACCENT if c_idx >= 2 else TEXT_MUTED,
            )

    add_bottom_colorbar_and_legend(
        fig,
        y_fig=0.017,
        label_low="0",
        label_high="row H_max",
        cbar_title="Global absolute physical height z (no slice re-norm)",
        include_href_line=True,
        include_band_box=True,
    )
    return save_fig(fig, out_dir / "comparison_4col_fixed_height_core")


def _render_shifted_slice(
    ax: plt.Axes,
    orig_data: Mapping[str, Any],
    *,
    b_lo: float,
    b_hi: float,
    h_color_max: float,
    azimuth: float,
    elevation: float,
    base_rect: np.ndarray,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
) -> None:
    """Render physical height slice [b_lo, b_hi] framed at [0, b_hi - b_lo] with GLOBAL absolute height color."""
    xy, _, rings = extract_clean_rings(orig_data)
    layers, hs, dref = get_panel_physics(orig_data)
    z_phys = hs * dref
    k_count = max(1, len(z_phys))
    dh = max(1e-9, b_hi - b_lo)
    allowed = {i for i, z in enumerate(z_phys) if b_lo - 1e-10 <= z <= b_hi + 1e-10}

    # Framed slab at z=0 and z=dh
    bp0 = project_phys_pts(base_rect, 0.0, azimuth=azimuth, elevation=elevation)
    bp1 = project_phys_pts(base_rect, dh, azimuth=azimuth, elevation=elevation)
    ax.add_patch(MplPolygon(bp0, closed=True, facecolor=PLATE_FILL, edgecolor=BAND_ACCENT, linewidth=0.55, alpha=0.92, zorder=1.0))
    back_idx = int(np.argmin(bp0[:, 1]))
    side_idxs = sorted(range(4), key=lambda i: bp0[i, 0])
    rails = [np.vstack([bp0[i], bp1[i]]) for i in sorted({back_idx, side_idxs[0], side_idxs[-1]})]
    rails.append(np.vstack([bp1, bp1[:1]]))
    ax.add_collection(LineCollection(rails, colors=BAND_ACCENT, linewidths=0.42, linestyles=(0, (2.2, 1.8)), alpha=0.58, zorder=1.15))

    faces_by_lv: dict[int, list[tuple[float, int, np.ndarray]]] = {}
    vis_f = 0
    for e_idx, _, pts in rings:
        lv = int(layers[e_idx])
        if lv not in allowed:
            continue
        zp_local = float(z_phys[lv]) - b_lo
        proj = project_phys_pts(fillet_polygon_ring(pts, frac=0.12), zp_local, azimuth=azimuth, elevation=elevation)
        faces_by_lv.setdefault(lv, []).append((-float(proj[:, 1].mean()), e_idx, proj))
        vis_f += 1

    segs_by_lv: dict[int, list[tuple[float, np.ndarray, tuple, float]]] = {}
    cts_by_lv: dict[int, list[np.ndarray]] = {}
    pillars = extract_shared_vertex_pillars(rings, layers, k_count)
    n_sh = len(pillars)
    if pillars:
        spans = sorted(p[2] for p in pillars)
        hub_thresh = max(3, spans[min(len(spans) - 1, int(0.82 * len(spans)))])
        v_idxs = np.asarray([p[0] for p in pillars], dtype=np.int64)
        b_pts = project_phys_pts(xy[v_idxs], 0.0, azimuth=azimuth, elevation=elevation)
        _, _, _, _, z_step1 = projection_matrix(azimuth, elevation, 1.0)
        for i, (_, lvs, span) in enumerate(pillars):
            bx, by = float(b_pts[i, 0]), float(b_pts[i, 1])
            is_hub = span >= hub_thresh
            rgba = to_rgba(SLATE_PILLAR_HUB if is_hub else SLATE_PILLAR, 0.48 if is_hub else 0.30)
            lw_p = 0.62 if is_hub else 0.42
            for lv in lvs:
                if lv in allowed:
                    cts_by_lv.setdefault(lv, []).append(
                        np.array([bx, by + (float(z_phys[lv]) - b_lo) * z_step1], dtype=np.float64)
                    )
            for lv in range(lvs[0], min(lvs[-1], k_count - 1)):
                z0 = max(float(z_phys[lv]), b_lo)
                z1 = min(float(z_phys[lv + 1]), b_hi)
                if z1 <= z0 + 1e-12:
                    continue
                seg = np.array(
                    [[bx, by + (z0 - b_lo) * z_step1], [bx, by + (z1 - b_lo) * z_step1]],
                    dtype=np.float64,
                )
                segs_by_lv.setdefault(lv, []).append((-by, seg, rgba, lw_p))

    span_z = 2.2 / max(1, k_count)
    for lv in sorted(allowed | set(segs_by_lv.keys())):
        z0 = 3.0 + lv * span_z
        lf = faces_by_lv.get(lv)
        if lf:
            lf.sort(key=lambda it: (it[0], it[1]))
            fc, ec, lw = _abs_layer_rgba(float(z_phys[lv]), h_color_max, n_faces=vis_f, sliced=True)
            ax.add_collection(PolyCollection([f[2] for f in lf], facecolors=[fc] * len(lf), edgecolors=[ec] * len(lf),
                                             linewidths=lw, antialiaseds=True, zorder=z0))
        cts = cts_by_lv.get(lv)
        if cts:
            ca = np.asarray(cts, dtype=np.float64)
            ax.scatter(ca[:, 0], ca[:, 1], s=1.5 if n_sh <= 600 else 1.0, c=SLATE_PILLAR_HUB, alpha=0.52,
                       linewidths=0.0, zorder=z0 + 0.4 * span_z)
        sgs = segs_by_lv.get(lv)
        if sgs:
            sgs.sort(key=lambda it: it[0])
            ax.add_collection(LineCollection([s[1] for s in sgs], colors=[s[2] for s in sgs],
                                             linewidths=[s[3] for s in sgs], capstyle="round", zorder=z0 + 0.7 * span_z))

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    ax.set_rasterization_zorder(1000)


# ---------------------------------------------------------------------------
# Figure 3: All 8 Public Datasets (Including Inverse Compression s < 1.0!)
# ---------------------------------------------------------------------------
def build_all8_overview(
    exp_dir: Path,
    out_dir: Path,
    per_case_idx: Mapping[tuple[str, str, str, str], dict[str, str]],
) -> tuple[Path, Path]:
    az, el = 45.0, 35.0
    fig = plt.figure(figsize=(15.4, 14.0))
    fig.text(
        0.5,
        0.986,
        "All 8 Public Datasets: Fixed-Step vs. Fixed-Height (H_ref) vs. Floor Height (H_floor) — Honest Regime Split",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.968,
        "proposed_free (seed0, az = 45°, el = 35°), ordered by s_ref descending. Four datasets undergo INVERSE COMPRESSION (s_ref < 1.0) when forced to H_ref; H_floor guarantees s ≥ 1.0.",
        ha="center",
        va="top",
        fontsize=8.2,
        color=TEXT_MUTED,
    )

    # Top: 2 x 4 grid of dataset cards (each containing 3 mini 2.5D stacks)
    card_gs = gridspec.GridSpec(
        2,
        4,
        figure=fig,
        top=0.935,
        bottom=0.395,
        left=0.025,
        right=0.975,
        hspace=0.17,
        wspace=0.09,
    )

    for idx, ds in enumerate(DATASET_ORDER_DESC_SREF):
        r_fs = per_case_idx[(ds, "proposed_free", "fixed_step_uniform", "native")]
        r_hr = per_case_idx[(ds, "proposed_free", "cross_layout_fixed_height_uniform", "H_ref")]
        r_hw = per_case_idx[(ds, "proposed_free", "normalized_fh_wf_deff", "H_ref")]
        r_hf = per_case_idx[(ds, "proposed_free", "cross_layout_fixed_height_uniform", "H_floor")]

        d_fs = load_json(ROOT / r_fs["layout_json_path"])
        d_hr = load_json(ROOT / r_hr["layout_json_path"])
        d_hf = load_json(ROOT / r_hf["layout_json_path"])
        s_ref = float(r_hr["s_factor"])
        h_ref = float(r_hr["H_ref"])
        k_v = int(r_fs["num_layers"])
        k_ref = int(r_fs["k_ref"])

        if s_ref >= 1.25:
            badge, b_col, bg_tint = "EXPANSION", COL_EXPAND, "#f0fdfa"
        elif s_ref >= 1.0 - 1e-6:
            badge, b_col, bg_tint = "MODEST", COL_MODEST, "#f8fafc"
        elif s_ref >= 0.70:
            badge, b_col, bg_tint = "INVERSE (s<1)", COL_INVERSE, "#fffbeb"
        else:
            badge, b_col, bg_tint = "STRONG INVERSE", COL_INVERSE_STRONG, "#fff1f2"

        outer_box = card_gs[idx // 4, idx % 4].get_position(fig)
        card = FancyBboxPatch(
            (outer_box.x0, outer_box.y0),
            outer_box.width,
            outer_box.height,
            boxstyle="round,pad=0.002,rounding_size=0.006",
            transform=fig.transFigure,
            facecolor=bg_tint,
            edgecolor=b_col,
            linewidth=1.0 if s_ref < 1.0 else 0.7,
            alpha=1.0,
            zorder=-2.0,
        )
        fig.patches.append(card)

        # Header inside card
        fig.text(
            outer_box.x0 + 0.007,
            outer_box.y1 - 0.006,
            f"{DATASET_LABELS[ds]}",
            ha="left",
            va="top",
            fontsize=8.0,
            fontweight="bold",
            color=INK_PURE,
            zorder=5,
        )
        fig.text(
            outer_box.x1 - 0.007,
            outer_box.y1 - 0.006,
            badge,
            ha="right",
            va="top",
            fontsize=6.0,
            fontweight="bold",
            color=b_col,
            zorder=5,
        )
        fig.text(
            outer_box.x0 + 0.007,
            outer_box.y1 - 0.024,
            f"K = {k_v} (K_ref = {k_ref})  |  s_ref = {s_ref:.2f}×  |  s_floor = {float(r_hf['s_factor']):.2f}×  |  WF MVAR@35° = {float(r_hw['mvar_35']):.3f}",
            ha="left",
            va="top",
            fontsize=5.75,
            color=TEXT_MUTED,
            zorder=5,
        )

        # 3 mini stack axes inside card
        base_rect, xlim, ylim, z_max = compute_shared_frame(
            [d_fs, d_hr, d_hf],
            azimuth=az,
            elevation=el,
            xy_pad=0.025,
            proj_pad_x=0.03,
            proj_pad_y=0.03,
            force_z_max=h_ref,
        )
        sub_specs = [("Fixed-Step", d_fs, r_fs), ("H_ref Unif", d_hr, r_hr), ("H_floor Unif", d_hf, r_hf)]
        for j, (slbl, sdata, srow) in enumerate(sub_specs):
            sw = (outer_box.width - 0.016) / 3.0
            sx = outer_box.x0 + 0.005 + j * (sw + 0.003)
            sy = outer_box.y0 + 0.037
            sh = outer_box.height - 0.080
            ax_m = fig.add_axes((sx, sy, sw, sh), facecolor="none")
            ax_m.set_zorder(2.0)
            render_stack_panel(
                ax_m,
                sdata,
                azimuth=az,
                elevation=el,
                base_rect=base_rect,
                xlim=xlim,
                ylim=ylim,
                h_color_max=z_max,
                h_ref_line=h_ref,
                mini_mode=True,
            )
            ax_m.set_title(slbl, fontsize=6.2, fontweight="bold", color=TEXT_MUTED, pad=1.8)
            fig.text(
                sx + 0.5 * sw,
                outer_box.y0 + 0.032,
                f"s={float(srow['s_factor']):.2f}× | H={float(srow['actual_total_height_phys']):.2f}\n"
                f"M35={float(srow['mvar_35']):.3f} | ink={float(srow['ink_ratio_35']):.2f}",
                ha="center",
                va="top",
                fontsize=5.45,
                color=INK if j != 1 or s_ref >= 1.0 else b_col,
                fontweight="bold" if j == 1 and s_ref < 1.0 else "normal",
                linespacing=1.22,
                zorder=5,
            )

    # Bottom: 3 quantitative horizontal-bar panels (zero twinx!)
    bot_gs = gridspec.GridSpec(
        1,
        3,
        figure=fig,
        top=0.330,
        bottom=0.095,
        left=0.105,
        right=0.975,
        wspace=0.18,
    )
    # Shared legend for (B) & (C) right above bottom charts (never overlaps bars!)
    bc_handles = [
        Patch(facecolor=C_FS, label="Fixed-Step"),
        Patch(facecolor=C_FHU, label="H_ref Uniform"),
        Patch(facecolor=C_FHW, label="H_ref Norm. WF (δ_eff)"),
        Patch(facecolor=C_FHF, label="H_floor Uniform (s ≥ 1)"),
    ]
    fig.legend(
        handles=bc_handles,
        loc="center",
        bbox_to_anchor=(0.68, 0.362),
        ncol=4,
        fontsize=6.7,
        columnspacing=1.5,
        frameon=False,
    )
    y_pos = np.arange(len(DATASET_ORDER_DESC_SREF))[::-1]
    y_labels = [DATASET_LABELS[d] for d in DATASET_ORDER_DESC_SREF]

    # (A) s_factor at H_ref vs H_floor
    ax_s = fig.add_subplot(bot_gs[0, 0])
    ax_s.axvspan(0.0, 1.0, color="#fff7ed", zorder=0)
    ax_s.axvline(1.0, color=COL_INVERSE, lw=1.0, ls="--", zorder=1)
    s_refs = [float(per_case_idx[(d, "proposed_free", "cross_layout_fixed_height_uniform", "H_ref")]["s_factor"]) for d in DATASET_ORDER_DESC_SREF]
    s_flrs = [float(per_case_idx[(d, "proposed_free", "cross_layout_fixed_height_uniform", "H_floor")]["s_factor"]) for d in DATASET_ORDER_DESC_SREF]
    bh = 0.34
    ax_s.barh(y_pos + bh * 0.5, s_refs, height=bh, color=[C_INVERSE_BAR if v < 1.0 else C_FHU for v in s_refs], label="H_ref (s_ref)")
    ax_s.barh(y_pos - bh * 0.5, s_flrs, height=bh, color=C_FHF, alpha=0.88, label="H_floor (s_floor ≥ 1)")
    for yi, sr, sf in zip(y_pos, s_refs, s_flrs):
        ax_s.text(sr + 0.06, yi + bh * 0.5, f"{sr:.2f}×", va="center", ha="left", fontsize=5.9,
                  color=COL_INVERSE_STRONG if sr < 1.0 else INK,
                  bbox=dict(facecolor=BG_WHITE, edgecolor="none", pad=0.6, alpha=0.88), zorder=4)
        ax_s.text(sf + 0.06, yi - bh * 0.5, f"{sf:.2f}×", va="center", ha="left", fontsize=5.9, color=TEXT_MUTED,
                  bbox=dict(facecolor=BG_WHITE, edgecolor="none", pad=0.6, alpha=0.88), zorder=4)
    ax_s.set_yticks(y_pos)
    ax_s.set_yticklabels(y_labels, fontsize=7.0, fontweight="bold")
    ax_s.set_xlim(0.0, 5.75)
    ax_s.set_xlabel("Gap scale factor s = Δz_eff / δ_ref", fontsize=7.6)
    ax_s.set_title("(A) Scale Factor s (shaded: s < 1 inverse)", fontsize=8.4, fontweight="bold", pad=6)
    ax_s.grid(axis="x", color=GRID_LIGHT, lw=0.6)
    ax_s.spines["top"].set_visible(False)
    ax_s.spines["right"].set_visible(False)
    ax_s.legend(loc="lower right", fontsize=6.4)

    # (B) MVAR@35° across 4 regimes
    ax_m = fig.add_subplot(bot_gs[0, 1])
    bh4 = 0.19
    series_m = [
        ("Fixed-Step", "fixed_step_uniform", "native", C_FS),
        ("H_ref Unif", "cross_layout_fixed_height_uniform", "H_ref", C_FHU),
        ("H_ref WF", "normalized_fh_wf_deff", "H_ref", C_FHW),
        ("H_floor Unif", "cross_layout_fixed_height_uniform", "H_floor", C_FHF),
    ]
    for si, (lbl, reg, rk, col) in enumerate(series_m):
        vals = [float(per_case_idx[(d, "proposed_free", reg, rk)]["mvar_35"]) for d in DATASET_ORDER_DESC_SREF]
        off = (1.5 - si) * bh4
        ax_m.barh(y_pos + off, vals, height=bh4 * 0.92, color=col, label=lbl)
    ax_m.set_yticks(y_pos)
    ax_m.set_yticklabels([""] * len(y_labels))
    ax_m.set_xlim(0.0, 0.96)
    ax_m.set_xlabel("MVAR@35° (higher = better visibility)", fontsize=7.6)
    ax_m.set_title("(B) MVAR@35° by Height Regime (proposed_free)", fontsize=8.4, fontweight="bold", pad=6)
    ax_m.grid(axis="x", color=GRID_LIGHT, lw=0.6)
    ax_m.spines["top"].set_visible(False)
    ax_m.spines["right"].set_visible(False)

    # (C) Pillar-to-contour ink ratio (inkRat@35°)
    ax_i = fig.add_subplot(bot_gs[0, 2])
    series_i = [
        ("Fixed-Step", "fixed_step_uniform", "native", C_FS),
        ("H_ref Unif", "cross_layout_fixed_height_uniform", "H_ref", C_FHU),
        ("H_ref WF", "normalized_fh_wf_deff", "H_ref", C_FHW),
        ("H_floor Unif", "cross_layout_fixed_height_uniform", "H_floor", C_FHF),
    ]
    for si, (lbl, reg, rk, col) in enumerate(series_i):
        vals = [float(per_case_idx[(d, "proposed_free", reg, rk)]["ink_ratio_35"]) for d in DATASET_ORDER_DESC_SREF]
        off = (1.5 - si) * bh4
        ax_i.barh(y_pos + off, vals, height=bh4 * 0.92, color=col, label=lbl)
    ax_i.axvline(1.0, color=TEXT_SUBTLE, lw=0.8, ls=":", zorder=1)
    ax_i.set_yticks(y_pos)
    ax_i.set_yticklabels([""] * len(y_labels))
    ax_i.set_xlim(0.0, 1.02)
    ax_i.set_xlabel("inkRat@35° = projected pillar ink / contour ink", fontsize=7.6)
    ax_i.set_title("(C) Visual Clutter Cost (inkRat@35°)", fontsize=8.4, fontweight="bold", pad=6)
    ax_i.grid(axis="x", color=GRID_LIGHT, lw=0.6)
    ax_i.spines["top"].set_visible(False)
    ax_i.spines["right"].set_visible(False)

    add_bottom_colorbar_and_legend(
        fig,
        y_fig=0.017,
        label_low="0",
        label_high="card H_max",
        cbar_title="Absolute physical height z (within each card)",
        include_href_line=True,
        include_band_box=False,
    )
    return save_fig(fig, out_dir / "comparison_all8_overview_and_inverse")


# ---------------------------------------------------------------------------
# Figure 4: Continuous s-Sweep, Exp B1 Closed-Loop, & Sacrificial Gap Diagnostics
# ---------------------------------------------------------------------------
def build_pareto_and_diagnostics(
    exp_dir: Path,
    out_dir: Path,
    per_case_idx: Mapping[tuple[str, str, str, str], dict[str, str]],
    sweep_rows: Sequence[dict[str, str]],
    b1_rows: Sequence[dict[str, str]],
) -> tuple[Path, Path]:
    fig = plt.figure(figsize=(15.0, 11.8))
    fig.text(
        0.5,
        0.985,
        "Continuous s-Factor Sweep, Exp B1 Closed-Loop Z Re-optimization & Sacrificial Gap Diagnostics",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.965,
        "All curves strictly from exp_a_sweep.csv, exp_b1_comparison.csv, exp_a_per_case.csv, and layouts_a/ (zero twinx; exact KKT-verified WF gaps u_k ∈ [0.45, 2.25]).",
        ha="center",
        va="top",
        fontsize=8.2,
        color=TEXT_MUTED,
    )

    outer = gridspec.GridSpec(3, 1, figure=fig, top=0.925, bottom=0.055, left=0.105, right=0.975, hspace=0.38)

    # ---- Row 1: Continuous s-factor sweep (4 subplots) ----
    r1 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[0], wspace=0.26)
    sweep_ds_styles = [
        ("marseille_fixed", "Marseilles '13", C_FHW),
        ("dblp_tpami_2020", "DBLP-TPAMI '20", C_FS),
        ("dblp_tvcg", "DBLP-TVCG '15–'17", C_FHU),
        ("dblp_tvcg_2013_2020", "DBLP-TVCG '13–'20", C_FHF),
        ("vispubdata_2010_2021_lcc", "Vispubdata LCC", C_GOLD),
        ("dblp_thms_2023", "DBLP-THMS+ '23", C_FX),
    ]
    sweep_metrics = [
        ("mvar_35", "MVAR@35°", "(1a) Sweep: MVAR@35° vs. s"),
        ("mvar_18", "MVAR@18°", "(1b) Sweep: MVAR@18° vs. s"),
        ("cvr80_35", "CVR80@35°", "(1c) Sweep: CVR80@35° vs. s"),
        ("ink_ratio_35", "inkRat@35°", "(1d) Sweep: inkRat@35° vs. s"),
    ]
    for ci, (col_key, y_lbl, ttl) in enumerate(sweep_metrics):
        ax = fig.add_subplot(r1[0, ci])
        ax.axvline(1.0, color=TEXT_SUBTLE, lw=0.8, ls="--", zorder=1)
        ax.axvspan(0.2, 1.0, color="#fff7ed", zorder=0)
        for ds, lbl, col in sweep_ds_styles:
            pts_u = sorted(
                [
                    (float(r["s_factor"]), float(r[col_key]), r["s_tag"])
                    for r in sweep_rows
                    if r["dataset"] == ds and r["method"] == "proposed_free" and r["spacing_kind"] == "uniform"
                ],
                key=lambda t: t[0],
            )
            pts_w = sorted(
                [
                    (float(r["s_factor"]), float(r[col_key]), r["s_tag"])
                    for r in sweep_rows
                    if r["dataset"] == ds and r["method"] == "proposed_free" and r["spacing_kind"] == "normalized_wf_1x"
                ],
                key=lambda t: t[0],
            )
            if pts_u:
                ax.plot([p[0] for p in pts_u], [p[1] for p in pts_u], color=col, lw=1.45, ls="-", label=lbl, zorder=3)
                for sv, yv, tg in pts_u:
                    if "s_ref" in tg:
                        ax.scatter([sv], [yv], s=26, color=col, edgecolor=BG_WHITE, linewidth=0.5, zorder=5)
            if pts_w:
                ax.plot([p[0] for p in pts_w], [p[1] for p in pts_w], color=col, lw=0.95, ls="--", alpha=0.72, zorder=2.5)
        if col_key == "ink_ratio_35":
            ax.axhline(1.0, color=TEXT_SUBTLE, lw=0.7, ls=":")
        ax.set_xlabel("Scale factor s (solid: unif, dashed: WF_1x, ●: s_ref)", fontsize=6.6)
        ax.set_ylabel(y_lbl, fontsize=7.4)
        ax.set_title(ttl, fontsize=8.1, fontweight="bold", pad=5)
        ax.set_xlim(0.72, 5.2)
        ax.grid(True, color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ci == 0:
            ax.legend(loc="lower right", fontsize=5.8, ncol=1)

    # ---- Row 2: Exp B1 Post-hoc Stretch vs Closed-Loop Fixed-K Z Re-optimization ----
    r2 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], width_ratios=[1.25, 1.35, 1.0], wspace=0.28)
    b1_labels = []
    for r in b1_rows:
        ds_k = r["dataset"]
        if ds_k == "marseille_fixed":
            short_ds = "Marseille"
        elif ds_k == "dblp_tpami_2020":
            short_ds = "TPAMI '20"
        elif ds_k == "dblp_tvcg_2013_2020":
            short_ds = "TVCG '20"
        else:
            short_ds = DATASET_LABELS.get(ds_k, ds_k)
        short_m = r["method"].replace("proposed_", "").replace("anchored_025", "anc025")
        b1_labels.append(f"{short_ds} / {short_m}\n{r['ref_kind']}, K={r['fixed_k']}, s={float(r['s_factor']):.2f}×")
    by = np.arange(len(b1_rows))[::-1]

    # (2a) MVAR@35° paired comparison
    ax_bm = fig.add_subplot(r2[0, 0])
    for i, r in enumerate(b1_rows):
        yi = by[i]
        u0, u1 = float(r["mvar_35_posthoc_unif"]), float(r["mvar_35_reopt_unif"])
        w0, w1 = float(r["mvar_35_posthoc_wf"]), float(r["mvar_35_reopt_wf"])
        ax_bm.plot([u0, u1], [yi + 0.14, yi + 0.14], color=C_FHU, lw=1.6, zorder=2)
        ax_bm.scatter([u0], [yi + 0.14], s=26, facecolor=BG_WHITE, edgecolor=C_FHU, lw=1.2, zorder=3,
                      label="Post-hoc Unif" if i == 0 else "")
        ax_bm.scatter([u1], [yi + 0.14], s=30, color=C_FHU, edgecolor=BG_WHITE, lw=0.4, zorder=4,
                      label="Reopt Unif" if i == 0 else "")
        ax_bm.plot([w0, w1], [yi - 0.14, yi - 0.14], color=C_FHW, lw=1.6, zorder=2)
        ax_bm.scatter([w0], [yi - 0.14], s=26, facecolor=BG_WHITE, edgecolor=C_FHW, lw=1.2, zorder=3,
                      label="Post-hoc WF" if i == 0 else "")
        ax_bm.scatter([w1], [yi - 0.14], s=30, color=C_FHW, edgecolor=BG_WHITE, lw=0.4, zorder=4,
                      label="Reopt WF" if i == 0 else "")
    ax_bm.set_yticks(by)
    ax_bm.set_yticklabels(b1_labels, fontsize=6.4)
    ax_bm.set_xlabel("MVAR@35°", fontsize=7.4)
    ax_bm.set_title("(2a) Exp B1: MVAR@35° (Post-hoc ○ → Reopt ●)", fontsize=8.1, fontweight="bold", pad=5)
    ax_bm.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_bm.spines["top"].set_visible(False)
    ax_bm.spines["right"].set_visible(False)
    ax_bm.legend(loc="lower right", fontsize=5.9, ncol=1)

    # (2b) % change in B_int, B_phys(WF), P(z)
    ax_bd = fig.add_subplot(r2[0, 1])
    ax_bd.axvline(0.0, color=INK, lw=0.75, zorder=1)
    d_bint = [100.0 * (float(r["b_int_reopt"]) - float(r["b_int_posthoc"])) / max(1e-9, float(r["b_int_posthoc"])) for r in b1_rows]
    d_bphys = [100.0 * (float(r["b_phys_reopt_wf"]) - float(r["b_phys_posthoc_wf"])) / max(1e-9, float(r["b_phys_posthoc_wf"])) for r in b1_rows]
    d_pz = [100.0 * (float(r["pz_reopt"]) - float(r["pz_posthoc"])) / max(1e-9, float(r["pz_posthoc"])) for r in b1_rows]
    bh3 = 0.25
    ax_bd.barh(by + bh3, d_bint, height=bh3 * 0.9, color=C_FS, label="ΔB_int (%)")
    ax_bd.barh(by, d_bphys, height=bh3 * 0.9, color=C_FHW, label="ΔB_phys WF (%)")
    ax_bd.barh(by - bh3, d_pz, height=bh3 * 0.9, color=C_FHF, label="ΔP(z) (%)")
    for yi, pv, r in zip(by, d_pz, b1_rows):
        p0, p1 = int(round(float(r["pz_posthoc"]))), int(round(float(r["pz_reopt"])))
        if pv >= 0:
            ax_bd.text(pv + 0.8, yi - bh3, f"{p0}→{p1}", va="center", ha="left", fontsize=5.4, color=COL_INVERSE_STRONG)
        else:
            ax_bd.text(pv - 0.8, yi - bh3, f"{p0}→{p1}", va="center", ha="right", fontsize=5.4, color=TEXT_MUTED)
    ax_bd.set_xlim(-35.0, 35.0)
    ax_bd.set_yticks(by)
    ax_bd.set_yticklabels([""] * len(b1_rows))
    ax_bd.set_xlabel("Relative change: (Reopt − Post-hoc) / Post-hoc [%]", fontsize=7.2)
    ax_bd.set_title("(2b) Exp B1: Pillar & Penetration Reduction (%)", fontsize=8.1, fontweight="bold", pad=5)
    ax_bd.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_bd.spines["top"].set_visible(False)
    ax_bd.spines["right"].set_visible(False)
    ax_bd.legend(loc="upper left", fontsize=6.0)

    # (2c) CVR80@35° paired WF comparison
    ax_bc = fig.add_subplot(r2[0, 2])
    for i, r in enumerate(b1_rows):
        yi = by[i]
        c0, c1 = float(r["cvr80_35_posthoc_wf"]), float(r["cvr80_35_reopt_wf"])
        ax_bc.plot([c0, c1], [yi, yi], color=C_FHW, lw=1.7, zorder=2)
        ax_bc.scatter([c0], [yi], s=28, facecolor=BG_WHITE, edgecolor=C_FHW, lw=1.2, zorder=3,
                      label="Post-hoc WF" if i == 0 else "")
        ax_bc.scatter([c1], [yi], s=32, color=C_FHW, edgecolor=BG_WHITE, lw=0.4, zorder=4,
                      label="Reopt WF" if i == 0 else "")
        ax_bc.text(max(c0, c1) + 0.012, yi, f"{c1 - c0:+.3f}", va="center", ha="left", fontsize=5.8,
                   color=COL_EXPAND if c1 >= c0 else COL_INVERSE_STRONG)
    ax_bc.set_yticks(by)
    ax_bc.set_yticklabels([""] * len(b1_rows))
    ax_bc.set_xlim(0.14, 0.80)
    ax_bc.set_xlabel("CVR80@35° (WF)", fontsize=7.4)
    ax_bc.set_title("(2c) Exp B1: CVR80@35° (Post-hoc ○ → Reopt ●)", fontsize=8.1, fontweight="bold", pad=5)
    ax_bc.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_bc.spines["top"].set_visible(False)
    ax_bc.spines["right"].set_visible(False)
    ax_bc.legend(loc="lower right", fontsize=6.0)

    # ---- Row 3: Sacrificial Gap Diagnostics ----
    r3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], width_ratios=[1.30, 1.10, 1.10], wspace=0.28)

    # (3a) Normalized gap u_k profile along stack (H_ref, normalized_fh_wf_deff)
    ax_u = fig.add_subplot(r3[0, 0])
    ax_u.axhline(0.45, color=COL_INVERSE_STRONG, lw=0.9, ls="--", label="α_min = 0.45 (pinched)")
    ax_u.axhline(2.25, color=COL_EXPAND, lw=0.9, ls=":", label="α_max = 2.25")
    ax_u.axhline(1.00, color=TEXT_SUBTLE, lw=0.75, ls="-.", alpha=0.7)
    u_specs = [
        ("marseille_fixed", "Marseilles '13 (K=8)", C_FHW),
        ("dblp_tpami_2020", "DBLP-TPAMI '20 (K=30)", C_FS),
        ("dblp_tvcg", "DBLP-TVCG '15–'17 (K=9)", C_FHU),
        ("dblp_thms_2023", "DBLP-THMS+ '23 (K=20)", C_FX),
    ]
    for ds, lbl, col in u_specs:
        row = per_case_idx[(ds, "proposed_free", "normalized_fh_wf_deff", "H_ref")]
        js = load_json(ROOT / row["layout_json_path"])
        u_vals = np.asarray(js["z_spacing"]["u"], dtype=np.float64)
        xs = np.linspace(0.0, 1.0, len(u_vals)) if len(u_vals) > 1 else np.array([0.5])
        ax_u.plot(xs, u_vals, color=col, lw=1.45, marker="o", markersize=2.6, label=lbl, zorder=3)
    ax_u.set_ylim(0.30, 2.42)
    ax_u.set_xlabel("Normalized gap position k / (K − 2)", fontsize=7.2)
    ax_u.set_ylabel("Normalized gap u_k = Δh_k / s", fontsize=7.4)
    ax_u.set_title("(3a) Sacrificial Gap Profile u_k (H_ref, WF_deff)", fontsize=8.1, fontweight="bold", pad=5)
    ax_u.grid(True, color=GRID_LIGHT, lw=0.55)
    ax_u.spines["top"].set_visible(False)
    ax_u.spines["right"].set_visible(False)
    ax_u.legend(loc="upper center", fontsize=5.65, ncol=2, bbox_to_anchor=(0.50, 0.89))

    # (3b) gap_max / gap_min + bound-hit annotations across all 8 datasets
    ax_g = fig.add_subplot(r3[0, 1])
    yp8 = np.arange(len(DATASET_ORDER_DESC_SREF))[::-1]
    yl8 = [DATASET_LABELS[d] for d in DATASET_ORDER_DESC_SREF]
    gr_hr = [float(per_case_idx[(d, "proposed_free", "normalized_fh_wf_deff", "H_ref")]["gap_ratio_max_min"]) for d in DATASET_ORDER_DESC_SREF]
    gr_hf = [float(per_case_idx[(d, "proposed_free", "normalized_fh_wf_deff", "H_floor")]["gap_ratio_max_min"]) for d in DATASET_ORDER_DESC_SREF]
    hits_lo = [int(per_case_idx[(d, "proposed_free", "normalized_fh_wf_deff", "H_ref")]["at_lo_count"]) for d in DATASET_ORDER_DESC_SREF]
    ax_g.barh(yp8 + 0.17, gr_hr, height=0.32, color=C_FHW, label="WF_deff @ H_ref")
    ax_g.barh(yp8 - 0.17, gr_hf, height=0.32, color=C_FHF, alpha=0.88, label="WF_deff @ H_floor")
    ax_g.axvline(1.0, color=TEXT_SUBTLE, lw=0.75, ls=":")
    for yi, gv, hl in zip(yp8, gr_hr, hits_lo):
        ax_g.text(gv + 0.06, yi + 0.17, f"{gv:.2f} (lo:{hl})", va="center", ha="left", fontsize=5.65, color=INK)
    ax_g.set_yticks(yp8)
    ax_g.set_yticklabels(yl8, fontsize=6.4)
    ax_g.set_xlim(0.0, 5.25)
    ax_g.set_xlabel("gap_max / gap_min  (max possible = 2.25/0.45 = 5.0)", fontsize=6.8)
    ax_g.set_title("(3b) Gap Asymmetry & α_min Pinches (proposed_free)", fontsize=8.1, fontweight="bold", pad=5)
    ax_g.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_g.spines["top"].set_visible(False)
    ax_g.spines["right"].set_visible(False)
    ax_g.legend(loc="lower right", fontsize=5.9)

    # (3c) Dimensionless polygon-to-gap aspect ratio sqrt(medA) / (dz * cot 35°)
    ax_a = fig.add_subplot(r3[0, 2])
    asp_fs = [float(per_case_idx[(d, "proposed_free", "fixed_step_uniform", "native")]["sqrt_medA_over_dz_cot35"]) for d in DATASET_ORDER_DESC_SREF]
    asp_hr = [float(per_case_idx[(d, "proposed_free", "cross_layout_fixed_height_uniform", "H_ref")]["sqrt_medA_over_dz_cot35"]) for d in DATASET_ORDER_DESC_SREF]
    ax_a.barh(yp8 + 0.17, asp_fs, height=0.32, color=C_FS, label="Fixed-Step")
    ax_a.barh(yp8 - 0.17, asp_hr, height=0.32, color=C_FHU, label="H_ref Uniform")
    for yi, af, ah in zip(yp8, asp_fs, asp_hr):
        ax_a.text(max(af, ah) + 0.06, yi, f"{af:.2f}→{ah:.2f}", va="center", ha="left", fontsize=5.6, color=TEXT_MUTED)
    ax_a.set_yticks(yp8)
    ax_a.set_yticklabels([""] * len(yl8))
    ax_a.set_xlim(0.0, max(max(asp_fs), max(asp_hr)) * 1.38)
    ax_a.set_xlabel("√medA / (Δz cot 35°)  (lower = easier separation)", fontsize=6.9)
    ax_a.set_title("(3c) Dimensionless Face-to-Gap Ratio", fontsize=8.1, fontweight="bold", pad=5)
    ax_a.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.legend(loc="center right", bbox_to_anchor=(0.99, 0.35), fontsize=6.0)

    return save_fig(fig, out_dir / "pareto_sweep_and_gap_diagnostics")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--exp-dir", type=Path, default=DEFAULT_EXP_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_FIG_DIR)
    parser.add_argument("--only", nargs="*", choices=["fig1", "core4", "all8", "diag"], default=None)
    args = parser.parse_args()

    setup_rcparams()
    per_case_rows = read_csv_rows(args.exp_dir / "exp_a_per_case.csv")
    per_case_idx: dict[tuple[str, str, str, str], dict[str, str]] = {
        (r["dataset"], r["method"], r["height_regime"], r["ref_kind"]): r for r in per_case_rows
    }
    sweep_rows = read_csv_rows(args.exp_dir / "exp_a_sweep.csv")
    b1_rows = read_csv_rows(args.exp_dir / "exp_b1_comparison.csv")

    targets = set(args.only) if args.only else {"fig1", "core4", "all8", "diag"}
    outputs: list[tuple[Path, Path]] = []
    if "fig1" in targets:
        p = build_fig1_comparison(args.exp_dir, args.out_dir, per_case_idx)
        print(f"[rendered] fig1 -> {p[0]} ({p[1]})")
        outputs.append(p)
    if "core4" in targets:
        p = build_core_4col_comparison(args.exp_dir, args.out_dir, per_case_idx)
        print(f"[rendered] core4 -> {p[0]} ({p[1]})")
        outputs.append(p)
    if "all8" in targets:
        p = build_all8_overview(args.exp_dir, args.out_dir, per_case_idx)
        print(f"[rendered] all8 -> {p[0]} ({p[1]})")
        outputs.append(p)
    if "diag" in targets:
        p = build_pareto_and_diagnostics(args.exp_dir, args.out_dir, per_case_idx, sweep_rows, b1_rows)
        print(f"[rendered] diag -> {p[0]} ({p[1]})")
        outputs.append(p)
    print(f"[done] rendered {len(outputs)} figure pairs.")


if __name__ == "__main__":
    main()
