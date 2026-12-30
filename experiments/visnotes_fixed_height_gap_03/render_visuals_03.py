#!/usr/bin/env python3
"""Publication-grade visual comparison generator for visnotes_fixed_height_gap_03.

Renders strictly from verified CSV/JSON artifacts inside
`results/experiments/visnotes_fixed_height_gap_03/` (plus read-only baseline
layouts referenced in those CSVs). Zero re-optimization, zero mutation of raw
data, existing code, or past results.

Visual conventions (user preferences):
  - Clean 2.5D vertical-pillar rendering reused from gap_01 style
  - NO dotted height-box rails
  - NO left Z labels
  - Shrunken shared-vertex contact dots (s=0.08, alpha=0.16)
  - Blue-free 4-stop absolute physical height ramp + neutral slate pillars
  - Shared camera az=45°, el=18° on overall 2.5D comparison
  - Crisp PDF fonts (pdf.fonttype=42) and 300 dpi PNG
  - Excludes B_phys and ink_ratio_35 from primary evaluation metrics

Generates 4 figure pairs (PNG + PDF):
  1. wf_pareto_and_top_gaps.{png,pdf}
  2. multiseed_fallback_and_sweep.{png,pdf}
  3. opt_decomp_and_sa_convergence.{png,pdf}
  4. overall_25d_comparison_gap03.{png,pdf}
"""

from __future__ import annotations

import argparse
import csv
from itertools import groupby
import json
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np

from experiments.visnotes_fixed_height_gap_03.core_fast import (
    compute_congestion_at_delta_eff_fast,
    compute_gap_pillars,
    solve_normalized_wf_custom,
)
from experiments.visnotes_visibility import extract_layers, projection_matrix

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_EXP_DIR = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_03"
DEFAULT_FIG_DIR = DEFAULT_EXP_DIR / "figures"

# ---------------------------------------------------------------------------
# Palette (blue-free 2.5D faces + CVD-safe Okabe-Ito chart accents)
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

LAYER_STOPS: tuple[str, ...] = ("#4f8f7d", "#a3a86b", "#d4a25e", "#c97b5d")
LAYER_CMAP = LinearSegmentedColormap.from_list("fh03_blue_free_layers", list(LAYER_STOPS))

SLATE_PILLAR_SOFT = "#64748b"
SLATE_PILLAR = "#475569"
SLATE_PILLAR_HUB = "#334155"
BAND_ACCENT = "#b45309"

# Quantitative chart colors (Okabe-Ito derived, CVD-safe)
C_SLATE = "#64748b"
C_OLIVE = "#7c7a57"
C_BLUE = "#0072B2"
C_GREEN = "#009E73"
C_VERMILION = "#D55E00"
C_PURPLE = "#CC79A7"
C_GOLD = "#E69F00"
C_RED = "#b91c1c"
C_TEAL = "#0f766e"
C_DARK = "#1e293b"

DATASET_LABELS: dict[str, str] = {
    "marseille_fixed": "Marseilles '13",
    "dblp_tvcg": "DBLP-TVCG '15–'17",
    "dblp_tpami": "DBLP-TPAMI '13–'15",
    "dblp_tor_2020": "DBLP-TOR '13–'20",
    "dblp_thms_2023": "DBLP-THMS+ '13–'23",
    "dblp_tpami_2020": "DBLP-TPAMI '13–'20",
    "vispubdata_2010_2021_lcc": "Vispubdata '10–'21 LCC",
    "dblp_tvcg_2013_2020": "DBLP-TVCG '13–'20",
    "masuta_cleaned": "Masuta (Cleaned)",
}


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


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(val: Any, default: float = float("nan")) -> float:
    if val is None or val == "":
        return default
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def _compute_wf_u_for_layout(
    data: Mapping[str, Any],
    *,
    h_ref: float,
    delta_ref: float,
    beta_pil: float,
    beta_reg: float,
    alpha_min: float = 0.45,
    alpha_max: float = 2.25,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute exact normalized WF (u, layer_heights, s_factor) in memory."""
    layers = extract_layers(data)
    k_count = int(layers.max()) + 1 if len(layers) else 0
    if k_count <= 1:
        return np.zeros(0, dtype=np.float64), np.zeros(k_count, dtype=np.float64), 1.0
    s_factor = float(h_ref) / (float(k_count - 1) * float(delta_ref))
    delta_eff = s_factor * float(delta_ref)
    cong_info = compute_congestion_at_delta_eff_fast(
        data,
        layers,
        delta_eff=delta_eff,
        num_layers=k_count,
    )
    pillars = compute_gap_pillars(data, layers, num_layers=k_count)
    res = solve_normalized_wf_custom(
        cong_info["congestion"],
        pillars,
        s_factor=s_factor,
        alpha_min=alpha_min,
        alpha_max=alpha_max,
        beta_pil=beta_pil,
        beta_reg=beta_reg,
    )
    u = np.asarray(res["u"], dtype=np.float64)
    dh = np.asarray(res["delta_h"], dtype=np.float64)
    hs = np.concatenate([[0.0], np.cumsum(dh)])
    return u, hs, s_factor


def _compute_multi_wf_u_for_layout(
    data: Mapping[str, Any],
    *,
    h_ref: float,
    delta_ref: float,
    configs: Sequence[tuple[float, float]],
    alpha_min: float = 0.45,
    alpha_max: float = 2.25,
) -> list[np.ndarray]:
    """Compute multiple normalized WF u vectors sharing one congestion call."""
    layers = extract_layers(data)
    k_count = int(layers.max()) + 1 if len(layers) else 0
    if k_count <= 1:
        return [np.zeros(0, dtype=np.float64) for _ in configs]
    s_factor = float(h_ref) / (float(k_count - 1) * float(delta_ref))
    delta_eff = s_factor * float(delta_ref)
    cong_info = compute_congestion_at_delta_eff_fast(
        data,
        layers,
        delta_eff=delta_eff,
        num_layers=k_count,
    )
    pillars = compute_gap_pillars(data, layers, num_layers=k_count)
    out: list[np.ndarray] = []
    for bp, br in configs:
        res = solve_normalized_wf_custom(
            cong_info["congestion"],
            pillars,
            s_factor=s_factor,
            alpha_min=alpha_min,
            alpha_max=alpha_max,
            beta_pil=bp,
            beta_reg=br,
        )
        out.append(np.asarray(res["u"], dtype=np.float64))
    return out


# ---------------------------------------------------------------------------
# Clean 2.5D Vertical-Pillar Geometry & Renderer
# (NO dotted height-box rails, NO left Z labels, contact dots s=0.08 alpha=0.16)
# ---------------------------------------------------------------------------
def get_panel_physics(data: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray, float]:
    layers = extract_layers(data)
    k_count = int(layers.max()) + 1 if len(layers) else 0
    raw_h = data.get("layer_heights")
    if isinstance(raw_h, list) and len(raw_h) >= k_count and k_count > 0:
        hs = np.asarray(raw_h[:k_count], dtype=np.float64)
    else:
        hs = np.arange(k_count, dtype=np.float64)
    zsp = data.get("z_spacing") or {}
    # Note: opt_sa layouts store delta_ref under z_spacing["delta_ref"];
    # wf_rob / gap_01 / xy_pilot layouts store z_spacing["z_step_ratio"].
    dref_val = zsp.get("z_step_ratio")
    if dref_val is None:
        dref_val = zsp.get("delta_ref")
    if dref_val is None:
        dref_val = data.get("z_step_ratio")
    if dref_val is None:
        raise ValueError("Layout JSON missing z_step_ratio and delta_ref.")
    return layers, hs, float(dref_val)


def project_phys_pts(
    xy_unit: np.ndarray,
    z_phys_vals: np.ndarray | float,
    *,
    azimuth: float,
    elevation: float,
) -> np.ndarray:
    xy_c = xy_unit - 0.5
    a, b, d, e, z_step = projection_matrix(azimuth, elevation, 1.0)
    px = a * xy_c[:, 0] + b * xy_c[:, 1]
    py = d * xy_c[:, 0] + e * xy_c[:, 1] + np.asarray(z_phys_vals, dtype=np.float64) * z_step
    return np.column_stack([px, py])


def fillet_polygon_ring(pts: np.ndarray, *, frac: float = 0.14) -> np.ndarray:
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
) -> tuple[np.ndarray, list[tuple[int, list[int], np.ndarray]]]:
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
    return xy, rings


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
    force_z_max: float | None = None,
) -> tuple[np.ndarray, tuple[float, float], tuple[float, float], float]:
    xs, ys, pts = [], [], []
    z_max_obs = 0.0
    for data in items:
        layers, hs, dref = get_panel_physics(data)
        z_phys = hs * dref
        if len(z_phys):
            z_max_obs = max(z_max_obs, float(z_phys[-1]))
        _, rings = extract_clean_rings(data)
        for e_idx, _, ring_pts in rings:
            lv = int(layers[e_idx])
            zp = float(z_phys[lv]) if lv < len(z_phys) else 0.0
            xs.append(ring_pts[:, 0])
            ys.append(ring_pts[:, 1])
            pts.append(project_phys_pts(ring_pts, zp, azimuth=azimuth, elevation=elevation))

    z_max = max(z_max_obs, float(force_z_max) if force_z_max is not None else 0.0)
    if not xs:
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
    xlim = (xmin - proj_pad_x * dx, xmax + proj_pad_x * dx)
    ylim = (ymin - proj_pad_y * dy, ymax + proj_pad_y * dy)
    return base_rect, xlim, ylim, z_max


def _abs_layer_rgba(
    z_phys: float,
    h_color_max: float,
    *,
    n_faces: int,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float], float]:
    t = float(np.clip(z_phys / max(1e-9, h_color_max), 0.0, 1.0))
    r, g, b, _ = LAYER_CMAP(t)
    if n_faces > 650:
        fa, ea, lw = 0.145, 0.56, 0.24
    elif n_faces > 300:
        fa, ea, lw = 0.175, 0.65, 0.30
    elif n_faces > 150:
        fa, ea, lw = 0.21, 0.72, 0.36
    else:
        fa, ea, lw = 0.24, 0.80, 0.44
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
    fillet_frac: float = 0.14,
    show_pillars: bool = True,
) -> dict[str, Any]:
    """Render one 2.5D stack with NO dotted box rails, NO left Z labels, and s=0.08/alpha=0.16 contact dots."""
    xy, rings = extract_clean_rings(data)
    layers, hs, dref = get_panel_physics(data)
    z_phys = hs * dref
    k_count = max(1, len(z_phys))
    h_top = float(z_phys[-1]) if len(z_phys) else 0.0

    # Clean flat base plate only (NO dotted height-box rails!)
    base_proj = project_phys_pts(base_rect, 0.0, azimuth=azimuth, elevation=elevation)
    ax.add_patch(
        MplPolygon(
            base_proj,
            closed=True,
            facecolor=PLATE_FILL,
            edgecolor=PLATE_EDGE,
            linewidth=0.55,
            zorder=1.0,
        )
    )

    # Subtle H_ref target plane ring (solid thin translucent line — NOT dotted box rails)
    if h_ref_line is not None and h_ref_line > 0.0:
        ref_proj = project_phys_pts(base_rect, h_ref_line, azimuth=azimuth, elevation=elevation)
        ax.add_collection(
            LineCollection(
                [np.vstack([ref_proj, ref_proj[:1]])],
                colors=BAND_ACCENT if abs(h_top - h_ref_line) < 1e-3 else "#94a3b8",
                linewidths=0.62,
                linestyles=(0, (3.2, 2.2)),
                alpha=0.62,
                zorder=1.35,
            )
        )

    faces_by_lv: dict[int, list[tuple[float, int, np.ndarray]]] = {}
    visible_faces = 0
    for e_idx, _, pts in rings:
        lv = int(layers[e_idx])
        zp = float(z_phys[lv]) if lv < len(z_phys) else 0.0
        proj = project_phys_pts(fillet_polygon_ring(pts, frac=fillet_frac), zp, azimuth=azimuth, elevation=elevation)
        faces_by_lv.setdefault(lv, []).append((-float(proj[:, 1].mean()), e_idx, proj))
        visible_faces += 1

    _, _, base_lw = _abs_layer_rgba(0.0, h_color_max, n_faces=visible_faces)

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
                b_a, h_a = 0.17, 0.28
                b_lw, h_lw = 0.28, 0.42
            elif n_sh > 480:
                b_col, h_col = SLATE_PILLAR_SOFT, SLATE_PILLAR
                b_a, h_a = 0.21, 0.34
                b_lw, h_lw = 0.33, 0.48
            else:
                b_col, h_col = SLATE_PILLAR, SLATE_PILLAR_HUB
                b_a, h_a = 0.26, 0.40
                b_lw, h_lw = 0.40, 0.54

            v_idxs = np.asarray([p[0] for p in pillars], dtype=np.int64)
            b_pts = project_phys_pts(xy[v_idxs], 0.0, azimuth=azimuth, elevation=elevation)
            _, _, _, _, z_step1 = projection_matrix(azimuth, elevation, 1.0)
            for i, (_, lvs, span) in enumerate(pillars):
                bx, by = float(b_pts[i, 0]), float(b_pts[i, 1])
                is_hub = span >= hub_thresh
                rgba = to_rgba(h_col, h_a) if is_hub else to_rgba(b_col, b_a)
                lw_p = h_lw if is_hub else b_lw
                for lv in lvs:
                    contacts_by_lv.setdefault(lv, []).append(
                        np.array([bx, by + float(z_phys[lv]) * z_step1], dtype=np.float64)
                    )
                for lv in range(lvs[0], min(lvs[-1], k_count - 1)):
                    z0, z1 = float(z_phys[lv]), float(z_phys[lv + 1])
                    seg = np.array([[bx, by + z0 * z_step1], [bx, by + z1 * z_step1]], dtype=np.float64)
                    segs_by_lv.setdefault(lv, []).append((-by, seg, rgba, lw_p))

    span_z = 2.2 / max(1, k_count)
    for lv in range(k_count):
        z0 = 3.0 + lv * span_z
        lf = faces_by_lv.get(lv)
        if lf:
            lf.sort(key=lambda item: (item[0], item[1]))
            fc, ec, _ = _abs_layer_rgba(float(z_phys[lv]), h_color_max, n_faces=visible_faces)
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
                s=0.08,
                c=SLATE_PILLAR_HUB,
                alpha=0.16,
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
    label_high: str = "H_ref",
    cbar_title: str = "Absolute physical height z (per-row H_ref scale)",
) -> None:
    cax = fig.add_axes((0.18, y_fig, 0.22, 0.011))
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

    handles = [
        Line2D(
            [0],
            [0],
            color=SLATE_PILLAR,
            lw=1.0,
            marker="o",
            markersize=1.8,
            markerfacecolor=SLATE_PILLAR_HUB,
            markeredgecolor="none",
            label="Shared-vertex vertical pillar (neutral slate)",
        ),
        Line2D(
            [0],
            [0],
            color=BAND_ACCENT,
            lw=0.85,
            ls=(0, (3.2, 2.2)),
            label="Common fixed height target H_ref",
        ),
    ]
    fig.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(0.44, y_fig + 0.007),
        ncol=2,
        fontsize=6.9,
        handlelength=2.2,
        columnspacing=1.8,
        frameon=False,
    )


# ---------------------------------------------------------------------------
# Figure 1: WF Pareto Trade-off & Top-Layer Spacing Profiles
# ---------------------------------------------------------------------------
def build_wf_pareto_and_top_gaps(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    wf_dir = exp_dir / "wf_rob"
    sum_rows = [r for r in read_csv_rows(wf_dir / "wf_grid_summary.csv") if r["scope"] == "all_32"]
    speed_parity = load_json(wf_dir / "speed_parity.json")
    best_sel = load_json(wf_dir / "wf_best_selection.json")
    best_cfg_id = best_sel["best_wf"]["cfg_id"]

    # Load exact u_k vectors for top-layer profiles
    tpami_ctrl_js = load_json(wf_dir / "layouts" / "dblp_tpami_2020" / "proposed_free_seed0__wf_ctrl__H_ref.json")
    tpami_best_js = load_json(wf_dir / "layouts" / "dblp_tpami_2020" / "proposed_free_seed0__wf_best__H_ref.json")
    tpami_base_js = load_json(
        ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01" / "layouts" / "dblp_tpami_2020" / "proposed_free_seed0.json"
    )
    tpami_bp0br2_u, _, _ = _compute_wf_u_for_layout(
        tpami_base_js, h_ref=0.75, delta_ref=1.0 / 60.0, beta_pil=0.0, beta_reg=2.0
    )

    vispub_base_js = load_json(
        ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01" / "layouts" / "vispubdata_2010_2021_lcc" / "proposed_free_seed0.json"
    )
    vispub_h_ref = float(
        [
            r["target_height_phys"]
            for r in read_csv_rows(wf_dir / "wf_grid_full.csv")
            if r["dataset"] == "vispubdata_2010_2021_lcc" and r["method"] == "proposed_free" and r["ref_kind"] == "H_ref"
        ][0]
    )
    _, _, vispub_dref = get_panel_physics(vispub_base_js)
    vispub_ctrl_u, vispub_bp0br2_u, vispub_best_u = _compute_multi_wf_u_for_layout(
        vispub_base_js,
        h_ref=vispub_h_ref,
        delta_ref=vispub_dref,
        configs=[(0.25, 0.0), (0.0, 2.0), (0.25, 2.0)],
    )

    fig = plt.figure(figsize=(14.4, 10.2))
    fig.text(
        0.5,
        0.978,
        "RQ-WF: Regularization Trade-off, Pinching Elimination & Top-Layer Spacing Profiles (H_ref, Full-Width 0.2H)",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    tp_cmp = speed_parity["tpami_2020_band_020h_comparison"]
    fig.text(
        0.5,
        0.953,
        f"All 642 WF rows satisfy KKT <= 1.28e-13 (4*ulp fix).  On DBLP-TPAMI '20/free/H_ref, full-width 0.2H band lifts wf_ctrl min from "
        f"{tp_cmp['truncated_wf_ctrl']['min']:.4f} (truncated) to {tp_cmp['full_width_wf_ctrl']['min']:.4f} (mean: "
        f"{tp_cmp['full_width_uniform']['mean']:.4f} -> {tp_cmp['full_width_wf_ctrl']['mean']:.4f}).",
        ha="center",
        va="top",
        fontsize=7.9,
        color=TEXT_MUTED,
    )

    gs = gridspec.GridSpec(2, 2, figure=fig, top=0.905, bottom=0.075, left=0.075, right=0.965, hspace=0.36, wspace=0.26)

    # --- (a) Pareto scatter: ΔMVAR@35° vs ΔMVAR_0.2H_min (all_32) ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axvline(0.0, color=GRID_MID, lw=0.8, ls=":")
    ax_a.axhline(0.0, color=GRID_MID, lw=0.8, ls=":")
    ax_a.axvline(-0.008, color=C_RED, lw=0.9, ls="--", alpha=0.8, label="ΔMVAR@35° = −0.008 guard")

    norm = Normalize(vmin=1.5, vmax=5.0)
    cmap = plt.get_cmap("viridis_r")
    for r in sum_rows:
        dx = _f(r["mvar_35_delta_vs_ctrl"])
        dy = _f(r["mvar_020h_min_delta_vs_ctrl"])
        gr = _f(r["gap_ratio_max"])
        lo_zero = r["crit_at_lo_zero"] == "True"
        is_best = r["cfg_id"] == best_cfg_id
        is_ctrl = r["cfg_id"] == "bp0.25_br0_umin0.45"
        col = cmap(norm(gr))
        if is_best:
            ax_a.scatter([dx], [dy], s=140, marker="*", facecolor=C_VERMILION, edgecolor=INK_PURE, lw=0.8, zorder=6)
        elif is_ctrl:
            ax_a.scatter([dx], [dy], s=75, marker="D", facecolor=BG_WHITE, edgecolor=INK_PURE, lw=1.3, zorder=5)
        elif lo_zero:
            ax_a.scatter([dx], [dy], s=52, marker="o", facecolor=col, edgecolor=INK_PURE, lw=0.5, zorder=4)
        else:
            ax_a.scatter([dx], [dy], s=44, marker="o", facecolor=BG_WHITE, edgecolor=col, lw=1.25, zorder=3)

    # Smart non-overlapping callouts
    ann_map = {
        "bp0.25_br0_umin0.45": ("ctrl (0.25, 0.0, 0.45)", (0.0002, -0.0018), "left"),
        "bp0_br0_umin0.45": ("unreg (0.0, 0.0, 0.45)", (0.0020, -0.0063), "right"),
        "bp0.25_br2_umin0.45": ("wf_best (0.25, 2.0, 0.45)\n[gr_max=1.92, lo=0]", (-0.0075, 0.0140), "left"),
        "bp0_br2_umin0.45": ("(0.0, 2.0, 0.45)\n[gr_max=2.36]", (-0.0063, 0.0040), "left"),
        "bp0.25_br1_umin0.45": ("(0.25, 1.0, 0.45)", (-0.0055, 0.0124), "left"),
    }
    by_id = {r["cfg_id"]: r for r in sum_rows}
    for cid, (lbl, (tx, ty), ha) in ann_map.items():
        if cid not in by_id:
            continue
        rx, ry = _f(by_id[cid]["mvar_35_delta_vs_ctrl"]), _f(by_id[cid]["mvar_020h_min_delta_vs_ctrl"])
        ax_a.annotate(
            lbl,
            xy=(rx, ry),
            xytext=(tx, ty),
            fontsize=6.3,
            fontweight="bold" if cid == best_cfg_id else "normal",
            color=C_VERMILION if cid == best_cfg_id else INK,
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color=TEXT_SUBTLE, lw=0.6, shrinkA=1, shrinkB=4),
        )

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax_a, pad=0.02, aspect=26)
    cbar.set_label("gap_ratio_max (max/min)", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.5)

    handles_a = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=C_TEAL, markeredgecolor=INK_PURE, ms=5.5, label="at_lo = 0"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=BG_WHITE, markeredgecolor=C_TEAL, markeredgewidth=1.2, ms=5.5, label="at_lo > 0"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=BG_WHITE, markeredgecolor=INK_PURE, markeredgewidth=1.2, ms=5.5, label="Old ctrl"),
        Line2D([0], [0], marker="*", color="none", markerfacecolor=C_VERMILION, markeredgecolor=INK_PURE, ms=8.5, label="wf_best"),
        Line2D([0], [0], color=C_RED, lw=0.9, ls="--", label="−0.008 guard"),
    ]
    ax_a.legend(handles=handles_a, loc="lower left", fontsize=6.0, ncol=2, handletextpad=0.35, columnspacing=0.9)
    ax_a.set_xlim(-0.0102, 0.0036)
    ax_a.set_ylim(-0.0095, 0.0168)
    ax_a.set_xlabel("ΔMVAR@35° vs. old ctrl (mean over 32 cases)", fontsize=8.0)
    ax_a.set_ylabel("ΔMVAR_0.2H_min vs. old ctrl (full-width)", fontsize=8.0)
    ax_a.set_title("(a) WF Grid Pareto Trade-off (8 Datasets × 4 Methods, H_ref)", fontsize=9.0, fontweight="bold", pad=7)
    ax_a.grid(True, color=GRID_LIGHT, lw=0.55)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # --- (b) Pinching count & gap ratio across 8 representative configs ---
    ax_b = fig.add_subplot(gs[0, 1])
    key_cfgs = [
        ("bp0_br0_umin0.45", "(0.00, 0.0, 0.45)"),
        ("bp0.25_br0_umin0.45", "ctrl (0.25, 0.0, 0.45)"),
        ("bp0_br0.5_umin0.45", "(0.00, 0.5, 0.45)"),
        ("bp0.25_br0.5_umin0.45", "(0.25, 0.5, 0.45)"),
        ("bp0_br1_umin0.45", "(0.00, 1.0, 0.45)"),
        ("bp0.25_br1_umin0.45", "(0.25, 1.0, 0.45)"),
        ("bp0_br2_umin0.45", "(0.00, 2.0, 0.45)"),
        ("bp0.25_br2_umin0.45", "wf_best (0.25, 2.0, 0.45)"),
    ]
    y_b = np.arange(len(key_cfgs))[::-1]
    at_lo_vals = [int(by_id[cid]["at_lo_sum"]) for cid, _ in key_cfgs]
    gr_max_vals = [_f(by_id[cid]["gap_ratio_max"]) for cid, _ in key_cfgs]
    bar_cols = [C_VERMILION if cid == best_cfg_id else (C_SLATE if cid == "bp0.25_br0_umin0.45" else C_BLUE) for cid, _ in key_cfgs]
    ax_b.barh(y_b, at_lo_vals, height=0.60, color=bar_cols, alpha=0.90)
    for yi, lo_v, gm_v, (cid, _) in zip(y_b, at_lo_vals, gr_max_vals, key_cfgs):
        ax_b.text(
            lo_v + 2.0,
            yi,
            f"lo={lo_v},  gr_max={gm_v:.2f}×",
            va="center",
            ha="left",
            fontsize=6.5,
            fontweight="bold" if cid == best_cfg_id else "normal",
            color=C_VERMILION if cid == best_cfg_id else INK,
        )
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([lbl for _, lbl in key_cfgs], fontsize=7.0)
    ax_b.set_xlim(0, 152)
    ax_b.set_xlabel("Total α_min-pinched gaps across all 32 cases (at_lo_sum)", fontsize=8.0)
    ax_b.set_title("(b) Pinching Elimination & Max Gap Ratio (β_pil, β_reg, u_min)", fontsize=9.0, fontweight="bold", pad=7)
    ax_b.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    # --- (c) Top-layer spacing profile: dblp_tpami_2020/free (K=30) ---
    ax_c = fig.add_subplot(gs[1, 0])
    u_tp_ctrl = np.asarray(tpami_ctrl_js["z_spacing"]["u"], dtype=np.float64)
    u_tp_best = np.asarray(tpami_best_js["z_spacing"]["u"], dtype=np.float64)
    xs_tp = np.arange(len(u_tp_ctrl))
    ax_c.axvspan(len(u_tp_ctrl) - 3.5, len(u_tp_ctrl) - 0.5, color="#fef3c7", alpha=0.85, zorder=0, label="Top-3 gaps")
    ax_c.axhline(1.0, color=TEXT_SUBTLE, lw=0.8, ls=":", label="Uniform (u = 1.00)")
    ax_c.axhline(0.45, color=C_RED, lw=0.85, ls="--", label="α_min = 0.45")
    ax_c.plot(xs_tp, u_tp_ctrl, color=C_SLATE, lw=1.45, marker="o", ms=2.8, label=f"wf_ctrl (0.25, 0.0): top3={','.join(f'{v:.3f}' for v in u_tp_ctrl[-3:])}")
    ax_c.plot(xs_tp, tpami_bp0br2_u, color=C_BLUE, lw=1.35, ls="-.", marker="^", ms=2.6, label=f"(0.00, 2.0): top3={','.join(f'{v:.3f}' for v in tpami_bp0br2_u[-3:])}")
    ax_c.plot(xs_tp, u_tp_best, color=C_VERMILION, lw=1.7, marker="s", ms=2.9, label=f"wf_best (0.25, 2.0): top3={','.join(f'{v:.3f}' for v in u_tp_best[-3:])}")
    ax_c.set_ylim(0.38, 1.62)
    ax_c.set_xlim(-0.5, len(u_tp_ctrl) - 0.5)
    ax_c.set_xlabel("Gap index k  (0 = bottom, 28 = top)", fontsize=8.0)
    ax_c.set_ylabel("Normalized gap u_k = Δh_k / s", fontsize=8.0)
    ax_c.set_title("(c) Gap Profile: DBLP-TPAMI '20 / free (K = 30, H_ref = 0.75)", fontsize=9.0, fontweight="bold", pad=7)
    ax_c.grid(True, color=GRID_LIGHT, lw=0.55)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.legend(loc="upper right", fontsize=6.0)

    # --- (d) Top-layer spacing profile: vispubdata/free (K=43) ---
    ax_d = fig.add_subplot(gs[1, 1])
    xs_vp = np.arange(len(vispub_ctrl_u))
    ax_d.axvspan(len(vispub_ctrl_u) - 3.5, len(vispub_ctrl_u) - 0.5, color="#fef3c7", alpha=0.85, zorder=0, label="Top-3 gaps")
    ax_d.axhline(1.0, color=TEXT_SUBTLE, lw=0.8, ls=":", label="Uniform (u = 1.00)")
    ax_d.axhline(0.45, color=C_RED, lw=0.85, ls="--", label="α_min = 0.45")
    ax_d.plot(xs_vp, vispub_ctrl_u, color=C_SLATE, lw=1.45, marker="o", ms=2.4, label=f"wf_ctrl (0.25, 0.0): top3={','.join(f'{v:.3f}' for v in vispub_ctrl_u[-3:])}")
    ax_d.plot(xs_vp, vispub_bp0br2_u, color=C_BLUE, lw=1.35, ls="-.", marker="^", ms=2.3, label=f"(0.00, 2.0): top3={','.join(f'{v:.3f}' for v in vispub_bp0br2_u[-3:])}")
    ax_d.plot(xs_vp, vispub_best_u, color=C_VERMILION, lw=1.7, marker="s", ms=2.5, label=f"wf_best (0.25, 2.0): top3={','.join(f'{v:.3f}' for v in vispub_best_u[-3:])}")
    ax_d.set_ylim(0.38, 1.62)
    ax_d.set_xlim(-0.5, len(vispub_ctrl_u) - 0.5)
    ax_d.set_xlabel("Gap index k  (0 = bottom, 41 = top)", fontsize=8.0)
    ax_d.set_ylabel("Normalized gap u_k = Δh_k / s", fontsize=8.0)
    ax_d.set_title(f"(d) Gap Profile: Vispubdata LCC / free (K = 43, H_ref = {vispub_h_ref:.2f})", fontsize=9.0, fontweight="bold", pad=7)
    ax_d.grid(True, color=GRID_LIGHT, lw=0.55)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(loc="upper right", fontsize=6.0)

    return save_fig(fig, out_dir / "wf_pareto_and_top_gaps")


# ---------------------------------------------------------------------------
# Figure 2: Multi-Seed H_ref Distribution, Fallback Guard, & Extended s Sweep
# ---------------------------------------------------------------------------
def build_multiseed_fallback_and_sweep(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    wf_dir = exp_dir / "wf_rob"
    ms_rows = read_csv_rows(wf_dir / "multiseed_h_ref.csv")
    fb_summary = load_json(wf_dir / "rq_rob_summary.json")["fallback_summary"]
    sw_rows = read_csv_rows(wf_dir / "sweep_extended.csv")
    sw_knees = load_json(wf_dir / "sweep_summary.json")["knees"]

    fig = plt.figure(figsize=(15.0, 11.4))
    fig.text(
        0.5,
        0.980,
        "RQ-ROB & Extended Sweep: Multi-Seed H_ref Robustness, Composite Fallback Guard, and s ∈ [0.85, 3.0] Curves",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.957,
        "Top: seed 0–4 under H_ref (wf_best: bp0.25_br2_umin0.45; DLL drift marked hollow where parity_ok=False).  "
        "Bottom: continuous s sweep on large-3 datasets (0/0/0 non-monotonic drops across MVAR@35°, @18°, CVR80).",
        ha="center",
        va="top",
        fontsize=7.9,
        color=TEXT_MUTED,
    )

    outer = gridspec.GridSpec(3, 1, figure=fig, top=0.892, bottom=0.058, left=0.060, right=0.975, height_ratios=[1.05, 0.85, 1.05], hspace=0.45)

    # --- Row 1: 3 datasets multi-seed distributions under wf_best (plus faint wf_ctrl median markers) ---
    r1 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.22)
    ms_ds = [
        ("dblp_tpami_2020", "(a) DBLP-TPAMI '20 (H_ref = 0.75)\nfree beats fixedxy & greedy 5/5 (★ seed3 K=38)"),
        ("marseille_fixed", "(b) Marseilles '13 (H_ref = 0.75)\nwf_best: fixedxy vs greedy 3/5 → 4/5"),
        ("dblp_thms_2023", "(c) DBLP-THMS+ '23 (H_ref = 0.66)\nwf_best: fixedxy vs greedy 0/5 → 5/5"),
    ]
    methods = [
        ("greedy_firstfit", "greedy", C_SLATE),
        ("proposed_fixedxy", "fixedxy", C_BLUE),
        ("proposed_anchored_025", "anc025", C_PURPLE),
        ("proposed_free", "free", C_VERMILION),
    ]
    rng_offsets = [-0.14, -0.07, 0.0, 0.07, 0.14]
    for ci, (ds, ttl) in enumerate(ms_ds):
        ax = fig.add_subplot(r1[0, ci])
        for mi, (mk, mlbl, mcol) in enumerate(methods):
            pts = [r for r in ms_rows if r["dataset"] == ds and r["method"] == mk and r["spacing_tag"] == "wf_best"]
            ctrl_pts = [r for r in ms_rows if r["dataset"] == ds and r["method"] == mk and r["spacing_tag"] == "wf_ctrl"]
            if ctrl_pts:
                c_med = float(np.median([_f(r["mvar_35"]) for r in ctrl_pts]))
                ax.plot([mi - 0.25, mi + 0.25], [c_med, c_med], color=mcol, lw=1.0, ls=":", alpha=0.65, zorder=1)
            ys = [_f(r["mvar_35"]) for r in pts]
            if ys:
                b_med = float(np.median(ys))
                ax.plot([mi - 0.28, mi + 0.28], [b_med, b_med], color=INK_PURE, lw=1.6, zorder=4)
            for idx_p, r in enumerate(sorted(pts, key=lambda x: int(x["seed"]))):
                sd = int(r["seed"])
                xv = mi + (0.0 if len(pts) == 1 else rng_offsets[idx_p % len(rng_offsets)])
                yv = _f(r["mvar_35"])
                parity_ok = str(r.get("parity_ok", "True")).lower() == "true"
                is_k38 = (ds == "dblp_tpami_2020" and mk == "proposed_free" and sd == 3 and int(_f(r["num_layers"])) == 38)
                if is_k38:
                    ax.scatter([xv], [yv], s=110, marker="*", facecolor=C_GOLD, edgecolor=INK_PURE, lw=0.7, zorder=6)
                    ax.annotate(
                        f"seed3 K=38\n(s=1.22×, {yv:.3f})",
                        xy=(xv, yv),
                        xytext=(mi - 0.88, yv + 0.015),
                        fontsize=6.1,
                        fontweight="bold",
                        color=INK_PURE,
                        ha="center",
                        arrowprops=dict(arrowstyle="-", color=TEXT_SUBTLE, lw=0.6),
                    )
                elif parity_ok:
                    ax.scatter([xv], [yv], s=32, marker="o", facecolor=mcol, edgecolor=BG_WHITE, lw=0.4, zorder=5)
                else:
                    ax.scatter([xv], [yv], s=36, marker="o", facecolor=BG_WHITE, edgecolor=mcol, lw=1.2, zorder=5)
        ax.set_xticks(range(len(methods)))
        ax.set_xticklabels([ml for _, ml, _ in methods], fontsize=7.6)
        ax.set_ylabel("MVAR@35° (H_ref)" if ci == 0 else "", fontsize=8.0)
        ax.set_title(ttl, fontsize=8.4, fontweight="bold", pad=6)
        ax.grid(axis="y", color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ci == 1:
            leg_h = [
                Line2D([0], [0], marker="o", color="none", markerfacecolor=C_SLATE, ms=5.0, label="wf_best (parity_ok)"),
                Line2D([0], [0], marker="o", color="none", markerfacecolor=BG_WHITE, markeredgecolor=C_SLATE, markeredgewidth=1.2, ms=5.0, label="DLL drift (parity=False)"),
                Line2D([0], [0], color=INK_PURE, lw=1.5, label="wf_best median"),
                Line2D([0], [0], color=TEXT_SUBTLE, lw=1.0, ls=":", label="wf_ctrl median"),
            ]
            ax.legend(handles=leg_h, loc="lower right", fontsize=5.9)

    # --- Row 2: Composite Fallback Guard win rates vs greedy_firstfit ---
    r2 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.22)
    fb_lookup = {(x["eval_set"], x["spacing_tag"], x["rule_id"]): x for x in fb_summary}
    sp_tags = [("uniform", "Uniform", C_SLATE), ("wf_ctrl", "wf_ctrl", C_GOLD), ("wf_best", "wf_best", C_VERMILION)]

    for ci, (ev_key, ev_denom, ttl) in enumerate([
        ("all8_seed0", 8, "(d1) Composite Fallback Guard: all8_seed0 (n = 8, rules a–d identical)"),
        ("multiseed_3ds_seed0to4", 15, "(d2) Composite Fallback Guard: 3 Datasets × seed 0–4 (n = 15, rules a–d identical)"),
    ]):
        ax = fig.add_subplot(r2[0, ci])
        cats = ["MVAR@35°\nwins vs greedy", "X_2.5D\nwins vs greedy", "free selected\nby guard"]
        x = np.arange(len(cats))
        bw = 0.24
        for si, (st, slbl, scol) in enumerate(sp_tags):
            rec = fb_lookup[(ev_key, st, "rule_a_mvar35_only")]
            vals = [
                100.0 * rec["win_greedy_mvar35"] / ev_denom,
                100.0 * rec["win_greedy_x25d"] / ev_denom,
                100.0 * rec["picked_free"] / ev_denom,
            ]
            raws = [rec["win_greedy_mvar35"], rec["win_greedy_x25d"], rec["picked_free"]]
            rects = ax.bar(x + (si - 1) * bw, vals, width=bw * 0.92, color=scol, label=slbl)
            for rect, rv in zip(rects, raws):
                ax.text(
                    rect.get_x() + rect.get_width() / 2.0,
                    rect.get_height() + 2.2,
                    f"{rv}/{ev_denom}",
                    ha="center",
                    va="bottom",
                    fontsize=6.5,
                    fontweight="bold",
                    color=INK,
                )
        ax.set_xticks(x)
        ax.set_xticklabels(cats, fontsize=7.6)
        ax.set_ylim(0, 120)
        ax.set_ylabel("Share of cases (%)" if ci == 0 else "", fontsize=8.0)
        ax.set_title(ttl, fontsize=8.4, fontweight="bold", pad=6)
        ax.grid(axis="y", color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ci == 0:
            ax.legend(loc="upper right", fontsize=6.6, ncol=3)

    # --- Row 3: Extended Continuous s Sweep (Large-3 datasets, s in [0.85, 3.0]) ---
    r3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], wspace=0.20)
    sw_ds = [
        ("dblp_tpami_2020", "(e) DBLP-TPAMI '20 (seed0)"),
        ("dblp_tvcg_2013_2020", "(f) DBLP-TVCG '13–'20 (seed0)"),
        ("vispubdata_2010_2021_lcc", "(g) Vispubdata LCC (seed0)"),
    ]
    sp_styles = [
        ("uniform", "unif", "-", 1.35),
        ("normalized_wf_1x_ctrl", "wf_ctrl", ":", 1.30),
        ("normalized_wf_1x_best", "wf_best", "--", 1.55),
    ]
    for ci, (ds, ttl) in enumerate(sw_ds):
        ax = fig.add_subplot(r3[0, ci])
        ax.axvspan(0.80, 1.00, color="#fff7ed", zorder=0)
        ax.axvline(1.0, color=TEXT_SUBTLE, lw=0.8, ls="--", zorder=1)
        for mk, mlbl, mcol in [("proposed_fixedxy", "fixedxy", C_BLUE), ("proposed_free", "free", C_VERMILION)]:
            for sk, slbl, ls, lw in sp_styles:
                pts = sorted(
                    [(_f(r["s_factor"]), _f(r["mvar_35"])) for r in sw_rows if r["dataset"] == ds and r["method"] == mk and r["spacing_kind"] == sk],
                    key=lambda t: t[0],
                )
                if not pts:
                    continue
                xs_s, ys_s = [p[0] for p in pts], [p[1] for p in pts]
                ax.plot(xs_s, ys_s, color=mcol, ls=ls, lw=lw, label=f"{mlbl} {slbl}", zorder=3)
                kkey = f"{ds}|{mk}|{sk}"
                if kkey in sw_knees and sw_knees[kkey].get("knee_s_chord_elbow") is not None:
                    ks = float(sw_knees[kkey]["knee_s_chord_elbow"])
                    ky = dict(pts).get(ks)
                    if ky is not None and sk == "normalized_wf_1x_best":
                        ax.scatter([ks], [ky], s=44, marker="D", facecolor=mcol, edgecolor=INK_PURE, lw=0.6, zorder=5)
        ax.set_xlim(0.80, 3.08)
        ax.set_xlabel("Gap scale factor s  (◆ = wf_best chord-elbow knee s*)", fontsize=7.6)
        ax.set_ylabel("MVAR@35°" if ci == 0 else "", fontsize=8.0)
        ax.set_title(ttl, fontsize=8.4, fontweight="bold", pad=6)
        ax.grid(True, color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ci == 0:
            ax.legend(loc="upper left", fontsize=5.6, ncol=2, columnspacing=0.75)

    return save_fig(fig, out_dir / "multiseed_fallback_and_sweep")


# ---------------------------------------------------------------------------
# Figure 3: 5-Term ΔJ_s Decomposition, 3-Stage Decomposition & SA Convergence
# ---------------------------------------------------------------------------
def build_opt_decomp_and_sa_convergence(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    opt_dir = exp_dir / "opt_sa"
    opt_rows = read_csv_rows(opt_dir / "opt_recalibration.csv")
    d3_rows = read_csv_rows(opt_dir / "control_1x_3decomp.csv")
    sa_rows = read_csv_rows(opt_dir / "sa_ablation.csv")
    sa_trajs = load_json(opt_dir / "sa_trajectories.json")["trajectories"]

    fig = plt.figure(figsize=(15.2, 10.6))
    fig.text(
        0.5,
        0.979,
        "Phase B RQ-OPT & RQ-SA: Objective Decomposition, 3-Stage Attribution, and SA Convergence Curves",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.955,
        "Panel (a) shows optimization-objective ΔJ_s term breakdown ONLY (s·ΔB_int is excluded from primary paper evaluation metrics).  "
        "All 43 re-optimized layouts passed empty=0, ov=0, max 5-term error <= 1.82e-12.",
        ha="center",
        va="top",
        fontsize=7.9,
        color=TEXT_MUTED,
    )

    outer = gridspec.GridSpec(2, 1, figure=fig, top=0.885, bottom=0.065, left=0.065, right=0.975, hspace=0.40)
    top_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.08, 0.96, 1.32], wspace=0.28)
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.22)

    # --- (a1) & (a2) 5-term ΔJ_s stacked bar charts ---
    cfg_order = ["current", "gamma_s", "vis_boost", "gamma_s_vis_boost", "dual_elev"]
    cfg_short = ["current", "gamma_s", "vis_boost", "gs+vis", "dual_elev"]
    term_specs = [
        ("delta_sBint", "s·ΔB_int (opt only)", C_BLUE),
        ("delta_alphaF", "α·ΔF", C_GREEN),
        ("delta_gammaP", "γ·ΔP", C_PURPLE),
        ("delta_lamCOmega", "λ_c·ΔΩ", C_VERMILION),
        ("delta_lamXXi", "λ_x·ΔΞ", C_GOLD),
    ]
    for ci, (case_id, ttl) in enumerate([
        ("tpami2020_free_s3", "(a1) 5-Term ΔJ_s: TPAMI '20 s3\n(median K=38, s=1.22×, opt obj only)"),
        ("marseille_free_s0", "(a2) 5-Term ΔJ_s: Marseilles s0\n(K=8, s=4.71×, opt obj only)"),
    ]):
        ax = fig.add_subplot(top_gs[0, ci])
        ax.axhline(0.0, color=INK, lw=0.75)
        cmap_rows = {r["config_name"]: r for r in opt_rows if r["case_id"] == case_id}
        x = np.arange(len(cfg_order))
        pos_bot = np.zeros(len(cfg_order))
        neg_bot = np.zeros(len(cfg_order))
        for col_k, lbl, tcol in term_specs:
            vals = np.array([_f(cmap_rows[c][col_k]) for c in cfg_order], dtype=np.float64)
            bots = np.where(vals >= 0.0, pos_bot, neg_bot)
            ax.bar(x, vals, width=0.62, bottom=bots, color=tcol, label=lbl if ci == 0 else "")
            pos_bot = np.where(vals >= 0.0, pos_bot + vals, pos_bot)
            neg_bot = np.where(vals < 0.0, neg_bot + vals, neg_bot)
        span_y = max(1e-6, float(pos_bot.max() - neg_bot.min()))
        ax.set_ylim(float(neg_bot.min()) - 0.14 * span_y, float(pos_bot.max()) + 0.30 * span_y)
        for xi, c in enumerate(cfg_order):
            rr = cmap_rows[c]
            dm35 = _f(rr["delta_mvar_35"])
            dpz = int(round(_f(rr["delta_pz"])))
            y_txt = pos_bot[xi] + 0.03 * span_y
            ax.text(
                xi,
                y_txt,
                f"M35:{dm35:+.3f}\nΔP:{dpz:+d}",
                ha="center",
                va="bottom",
                fontsize=5.35,
                color=C_RED if dpz > 0 else INK,
                fontweight="bold" if c == "dual_elev" else "normal",
            )
        ax.set_xticks(x)
        ax.set_xticklabels(cfg_short, fontsize=6.8, rotation=16, ha="right")
        ax.set_ylabel("Objective change ΔJ_s (lower = deeper)" if ci == 0 else "", fontsize=7.6)
        ax.set_title(ttl, fontsize=8.3, fontweight="bold", pad=6)
        ax.grid(axis="y", color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ci == 0:
            ax.legend(loc="lower left", fontsize=5.8, ncol=2, columnspacing=0.8)

    # --- (b) 3-Stage Decomposition bar chart (MVAR@35° Δ) ---
    ax_b = fig.add_subplot(top_gs[0, 2])
    case_specs = [
        ("marseille_free_s0", "Mars.\nfree s0"),
        ("marseille_anc025_s0", "Mars.\nanc s0"),
        ("tpami2020_free_s0", "TPAMI\nfree s0"),
        ("tpami2020_free_s3", "TPAMI\nfree s3\n(K=38)"),
    ]
    d3_idx = {(r["case_id"], r["stage"]): r for r in d3_rows}
    st_specs = [
        ("delta_b_to_c_z_stretch", "(b)→(c) Z stretch", C_BLUE),
        ("delta_c_to_d_wf", "(c)→(d) WF", C_GOLD),
        ("delta_d_to_b1_deff_sb", "(d)→B1 deff_sb", C_VERMILION),
        ("delta_d_to_b1_control_1x", "(d)→B1 control_1x", C_SLATE),
    ]
    x3 = np.arange(len(case_specs))
    bw3 = 0.19
    ax_b.axhline(0.0, color=INK, lw=0.75)
    for si, (stk, slbl, scol) in enumerate(st_specs):
        vals = [_f(d3_idx[(cid, stk)]["mvar_35"]) for cid, _ in case_specs]
        rects = ax_b.bar(x3 + (si - 1.5) * bw3, vals, width=bw3 * 0.92, color=scol, label=slbl)
        for rect, val in zip(rects, vals):
            if abs(val) >= 0.008 or stk in ("delta_d_to_b1_deff_sb", "delta_d_to_b1_control_1x"):
                ax_b.text(
                    rect.get_x() + rect.get_width() / 2.0,
                    val + (0.005 if val >= 0 else -0.006),
                    f"{val:+.3f}" if abs(val) < 0.05 else f"{val:+.2f}",
                    ha="center",
                    va="bottom" if val >= 0 else "top",
                    fontsize=5.0,
                    rotation=90 if abs(val) < 0.04 else 0,
                    color=INK,
                )
    ax_b.set_xticks(x3)
    ax_b.set_xticklabels([cl for _, cl in case_specs], fontsize=7.2)
    ax_b.set_ylim(-0.035, 0.285)
    ax_b.set_ylabel("ΔMVAR@35° contribution", fontsize=7.8)
    ax_b.set_title("(b) 3-Stage Attribution + Exp B1 vs. control_1x\n(MVAR@35°: Z stretch, WF, closed-loop B1)", fontsize=8.3, fontweight="bold", pad=6)
    ax_b.grid(axis="y", color=GRID_LIGHT, lw=0.55)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="upper right", fontsize=6.0)

    # --- (c) & (d) SA Convergence Curves ---
    sa_lookup = {(r["case_id"], r["config_name"]): r for r in sa_rows}
    sa_styles = [
        ("a_baseline", "a_baseline (heur 40/40/10/10)", C_SLATE, "-", 1.45),
        ("b_rebal", "b_rebal (heur 47/48/2/3)", C_BLUE, "-", 1.55),
        ("c_adapt_t0_45_rebal", "c_adapt_45% (8k)", C_GOLD, "--", 1.45),
        ("d_adapt_t0_45_rebal_16k", "d_adapt_45% (16k)", C_RED, "-.", 1.65),
        ("e_adapt_t0_warm_rebal", "e_warm_5% (8k)", C_GREEN, "-", 1.75),
    ]
    for ci, (cid, ttl) in enumerate([
        ("tvcg2013_free_s0", "(c) SA Convergence: DBLP-TVCG '13–'20 / free / H_greedy (seed0, K=41)"),
        ("tpami2020_free_s0", "(d) SA Convergence: DBLP-TPAMI '20 / free / H_ref (seed0, K=30)"),
    ]):
        ax = fig.add_subplot(bot_gs[0, ci])
        ax.axhline(0.0, color=GRID_MID, lw=0.75, ls=":")
        ax.axvline(8000, color=TEXT_SUBTLE, lw=0.75, ls="--", alpha=0.65)
        for cfg_k, cfg_lbl, col, ls, lw in sa_styles:
            tkey = f"{cid}__{cfg_k}"
            traj = sa_trajs[tkey]
            init_v = float(traj["init_value"])
            iters = [pt["iteration"] for pt in traj["curve"]]
            d_best = [pt["best_value"] - init_v for pt in traj["curve"]]
            rr = sa_lookup[(cid, cfg_k)]
            t0 = _f(rr["t0"])
            i04 = int(rr["imp_0_4k"])
            ax.plot(
                iters,
                d_best,
                color=col,
                ls=ls,
                lw=lw,
                label=f"{cfg_lbl}  [T0={t0:.1f}, imp0–4k={i04}, ΔJ={d_best[-1]:.0f}]",
            )
            ax.scatter([iters[-1]], [d_best[-1]], s=24, color=col, edgecolor=BG_WHITE, lw=0.4, zorder=5)
        ax.set_xlim(-200, 16500)
        if ci == 0:
            ax.set_ylim(-2580, 120)
        else:
            ax.set_ylim(-1280, 60)
        ax.set_xlabel("SA iteration  (dashed vertical line = 8,000 budget)", fontsize=8.0)
        ax.set_ylabel("Best ΔJ_s = best − init  (lower = better)" if ci == 0 else "", fontsize=8.0)
        ax.set_title(ttl, fontsize=8.6, fontweight="bold", pad=6)
        ax.grid(True, color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(loc="lower left", fontsize=6.05)

    return save_fig(fig, out_dir / "opt_decomp_and_sa_convergence")


# ---------------------------------------------------------------------------
# Figure 4: Overall 2.5D Visual Comparison (3 rows × 5 cols, az=45°, el=18°)
# NO dotted height-box rails, NO left Z labels, contact dots s=0.08 alpha=0.16
# NO B_phys or ink_ratio_35 in metric cards!
# ---------------------------------------------------------------------------
def build_overall_25d_comparison(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    wf_dir = exp_dir / "wf_rob"
    opt_dir = exp_dir / "opt_sa"
    xy_dir = exp_dir / "xy_pilot"
    az, el = 45.0, 18.0

    # Index verified CSV metrics (NO B_phys / ink_ratio_35!)
    wf_full_idx = {
        (r["dataset"], r["method"], r["ref_kind"], r["cfg_id"]): r
        for r in read_csv_rows(wf_dir / "wf_grid_full.csv")
        if int(r["seed"]) == 0
    }
    opt_idx = {
        (r["case_id"], r["config_name"]): r
        for r in read_csv_rows(opt_dir / "opt_recalibration.csv")
    }
    xy_idx = {
        (r["dataset"], r["method"]): r
        for r in read_csv_rows(xy_dir / "xy_pilot_summary.csv")
    }

    def _load_xy_at_href(path: Path, h_ref: float, dref: float) -> dict[str, Any]:
        d = load_json(path)
        _, hs, s_fac = _compute_wf_u_for_layout(d, h_ref=h_ref, delta_ref=dref, beta_pil=0.25, beta_reg=0.0)
        d = dict(d)
        d["layer_heights"] = hs.tolist()
        d["z_spacing"] = dict(d.get("z_spacing") or {}, z_step_ratio=dref, s_factor=s_fac)
        return d

    row_defs: list[tuple[str, float, float, list[dict[str, Any]]]] = [
        (
            "DBLP-TPAMI '13–'20  (seed0, H_ref = 0.750, K_ref = 46)",
            0.75,
            1.0 / 60.0,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tpami_2020" / "greedy_firstfit_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("dblp_tpami_2020", "greedy_firstfit", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "fixedxy (wf_best)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tpami_2020" / "proposed_fixedxy_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("dblp_tpami_2020", "proposed_fixedxy", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "free (wf_ctrl, old)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tpami_2020" / "proposed_free_seed0__wf_ctrl__H_ref.json"),
                    "r": wf_full_idx[("dblp_tpami_2020", "proposed_free", "H_ref", "bp0.25_br0_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "free (wf_best, new)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tpami_2020" / "proposed_free_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("dblp_tpami_2020", "proposed_free", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": True,
                },
                {
                    "title": "free (dual_elev reopt)",
                    "data": load_json(opt_dir / "layouts" / "opt" / "tpami2020_free_s0" / "dual_elev_seed0.json"),
                    "r": opt_idx[("tpami2020_free_s0", "dual_elev")],
                    "kind": "opt",
                    "accent": True,
                },
            ],
        ),
        (
            "Marseilles '13  (seed0, H_ref = 0.750, K_ref = 34)",
            0.75,
            1.0 / 44.0,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": load_json(wf_dir / "layouts" / "marseille_fixed" / "greedy_firstfit_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("marseille_fixed", "greedy_firstfit", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "fixedxy (wf_best)",
                    "data": load_json(wf_dir / "layouts" / "marseille_fixed" / "proposed_fixedxy_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("marseille_fixed", "proposed_fixedxy", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "free (wf_ctrl, old)",
                    "data": load_json(wf_dir / "layouts" / "marseille_fixed" / "proposed_free_seed0__wf_ctrl__H_ref.json"),
                    "r": wf_full_idx[("marseille_fixed", "proposed_free", "H_ref", "bp0.25_br0_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "free (dual_elev reopt)",
                    "data": load_json(opt_dir / "layouts" / "opt" / "marseille_free_s0" / "dual_elev_seed0.json"),
                    "r": opt_idx[("marseille_free_s0", "dual_elev")],
                    "kind": "opt",
                    "accent": True,
                },
                {
                    "title": "xy_pilot cap (NO-GO)",
                    "data": _load_xy_at_href(xy_dir / "layouts" / "marseille_fixed" / "free_aref_cap_seed0.json", 0.75, 1.0 / 44.0),
                    "r": xy_idx[("marseille_fixed", "free_aref_cap")],
                    "kind": "xy_nogo",
                    "accent": False,
                },
            ],
        ),
        (
            "DBLP-TVCG '15–'17  (seed0, H_ref = 0.480, K_ref = 10)",
            0.48,
            0.48 / 9.0,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tvcg" / "greedy_firstfit_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("dblp_tvcg", "greedy_firstfit", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "fixedxy (wf_best)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tvcg" / "proposed_fixedxy_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("dblp_tvcg", "proposed_fixedxy", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": True,
                },
                {
                    "title": "free (wf_ctrl, old)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tvcg" / "proposed_free_seed0__wf_ctrl__H_ref.json"),
                    "r": wf_full_idx[("dblp_tvcg", "proposed_free", "H_ref", "bp0.25_br0_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "free (wf_best, new)",
                    "data": load_json(wf_dir / "layouts" / "dblp_tvcg" / "proposed_free_seed0__wf_best__H_ref.json"),
                    "r": wf_full_idx[("dblp_tvcg", "proposed_free", "H_ref", "bp0.25_br2_umin0.45")],
                    "kind": "wf",
                    "accent": False,
                },
                {
                    "title": "xy_pilot cap (NO-GO)",
                    "data": _load_xy_at_href(xy_dir / "layouts" / "dblp_tvcg" / "free_aref_cap_seed0.json", 0.48, 0.48 / 9.0),
                    "r": xy_idx[("dblp_tvcg", "free_aref_cap")],
                    "kind": "xy_nogo",
                    "accent": False,
                },
            ],
        ),
    ]

    fig_w, fig_h = 16.0, 12.6
    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.text(
        0.5,
        1.0 - 0.14 / fig_h,
        "Overall 2.5D Visual Comparison — visnotes_fixed_height_gap_03 (Shared Viewpoint: az = 45°, el = 18°)",
        ha="center",
        va="top",
        fontsize=12.6,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        1.0 - 0.42 / fig_h,
        "All panels within each row share identical XY footprint, physical height H_ref, and blue-free color ramp.  "
        "Primary evaluation metrics only (B_phys and ink_ratio_35 excluded).",
        ha="center",
        va="top",
        fontsize=8.2,
        color=TEXT_MUTED,
    )

    margin_l, margin_r = 0.28, 0.28
    col_gap = 0.16
    panel_w = (fig_w - margin_l - margin_r - 4 * col_gap) / 5.0
    top_y = 0.80
    bot_y = 0.72
    row_gap = 0.34
    row_slot_h = (fig_h - top_y - bot_y - 2 * row_gap) / 3.0
    card_h = 0.68
    title_h = 0.36
    stack_h = row_slot_h - card_h - title_h - 0.08

    for ri, (row_lbl, h_ref, _, cols) in enumerate(row_defs):
        slot_top = fig_h - top_y - ri * (row_slot_h + row_gap)
        fig.text(
            margin_l / fig_w,
            (slot_top - 0.02) / fig_h,
            row_lbl,
            ha="left",
            va="top",
            fontsize=9.4,
            fontweight="bold",
            color=INK_PURE,
        )
        base_rect, xlim, ylim, z_max = compute_shared_frame(
            [c["data"] for c in cols],
            azimuth=az,
            elevation=el,
            xy_pad=0.025,
            proj_pad_x=0.03,
            proj_pad_y=0.03,
            force_z_max=h_ref,
        )
        py = slot_top - title_h - stack_h
        for ci, col in enumerate(cols):
            px = margin_l + ci * (panel_w + col_gap)
            ax = fig.add_axes((px / fig_w, py / fig_h, panel_w / fig_w, stack_h / fig_h))
            render_stack_panel(
                ax,
                col["data"],
                azimuth=az,
                elevation=el,
                base_rect=base_rect,
                xlim=xlim,
                ylim=ylim,
                h_color_max=z_max,
                h_ref_line=h_ref,
                fillet_frac=0.14,
            )
            cx = (px + 0.5 * panel_w) / fig_w
            t_col = C_RED if col["kind"] == "xy_nogo" else (C_TEAL if col["accent"] else INK_PURE)
            fig.text(
                cx,
                (py + stack_h + 0.03) / fig_h,
                col["title"],
                ha="center",
                va="bottom",
                fontsize=7.9,
                fontweight="bold",
                color=t_col,
            )

            # Aligned metric card (NO B_phys / NO ink_ratio_35!)
            cy = py - card_h - 0.03
            edge_c = C_RED if col["kind"] == "xy_nogo" else (C_TEAL if col["accent"] else GRID_MID)
            face_c = "#fff1f2" if col["kind"] == "xy_nogo" else ("#f0fdfa" if col["accent"] else "#f8fafc")
            card = FancyBboxPatch(
                ((px + 0.03) / fig_w, cy / fig_h),
                (panel_w - 0.06) / fig_w,
                card_h / fig_h,
                boxstyle="round,pad=0.003,rounding_size=0.006",
                transform=fig.transFigure,
                facecolor=face_c,
                edgecolor=edge_c,
                linewidth=0.85 if (col["accent"] or col["kind"] == "xy_nogo") else 0.55,
                zorder=10,
            )
            fig.patches.append(card)

            rr = col["r"]
            if col["kind"] == "wf":
                lines = [
                    f"K={int(_f(rr['num_layers']))}  |  s={_f(rr['s_factor']):.2f}×  |  gr={_f(rr['gap_ratio_max_min']):.2f}×",
                    f"M35={_f(rr['mvar_35']):.3f}  |  M18={_f(rr['mvar_18']):.3f}",
                    f"CVR80={_f(rr['cvr80_35']):.3f}  |  0.2H_min={_f(rr['mvar_band_020h_min']):.3f}",
                    f"X_2.5D={int(round(_f(rr['x25d']))):,}  |  P(z)={int(round(_f(rr['penetration_inclusive'])))}",
                ]
            elif col["kind"] == "opt":
                lines = [
                    f"K={int(_f(rr['fixed_k']))}  |  s={_f(rr['s_factor']):.2f}×  |  gr={_f(rr['reopt_gap_ratio']):.2f}×",
                    f"M35={_f(rr['reopt_mvar_35']):.3f}  |  M18={_f(rr['reopt_mvar_18']):.3f}",
                    f"CVR80={_f(rr['reopt_cvr80_35']):.3f}  |  0.2H_min={_f(rr['reopt_mvar_band_020h_min']):.3f}",
                    f"X_2.5D={int(round(_f(rr['reopt_x25d']))):,}  |  P(z)={int(round(_f(rr['reopt_pz'])))}",
                ]
            else:
                lines = [
                    f"K={int(_f(rr['K_used']))}  |  s={_f(rr['s_factor']):.2f}×  |  r={_f(rr['r_med_pt']):.2f}pt",
                    f"M35={_f(rr['mvar_35']):.3f}  |  M18={_f(rr['mvar_18']):.3f}",
                    f"CVR80={_f(rr['cvr80_35']):.3f}  |  0.2H_min={_f(rr['mvar_band_020h_min']):.3f}",
                    f"X_2.5D={int(round(_f(rr['X_25D']))):,}  |  θp10={_f(rr['theta_p10_deg']):.1f}°",
                ]
            ly_top = cy + card_h - 0.08
            for li, txt in enumerate(lines):
                fig.text(
                    cx,
                    (ly_top - li * 0.145) / fig_h,
                    txt,
                    ha="center",
                    va="top",
                    fontsize=6.4 if li == 1 else 6.1,
                    fontweight="bold" if li in (0, 1) else "normal",
                    color=INK_PURE if li in (0, 1) else TEXT_MUTED,
                    zorder=11,
                )

    add_bottom_colorbar_and_legend(fig, y_fig=0.37 / fig_h, label_low="0.00", label_high="row H_ref")
    fig.text(
        0.5,
        0.045 / fig_h,
        "Note: xy_pilot free_aref_cap stacks are displayed at row H_ref under normalized_fh_wf_deff (matching xy_pilot_summary.csv scoring; "
        "raw saved JSONs store native within-stack heights).  M35 = MVAR@35°, M18 = MVAR@18°, gr = gap_max/gap_min.",
        ha="center",
        va="bottom",
        fontsize=6.4,
        color=TEXT_SUBTLE,
    )
    return save_fig(fig, out_dir / "overall_25d_comparison_gap03")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--exp-dir", type=Path, default=DEFAULT_EXP_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_FIG_DIR)
    parser.add_argument("--only", nargs="*", choices=["wf", "rob", "opt", "overall"], default=None)
    args = parser.parse_args()

    setup_rcparams()
    targets = set(args.only) if args.only else {"wf", "rob", "opt", "overall"}
    if "wf" in targets:
        p = build_wf_pareto_and_top_gaps(args.exp_dir, args.out_dir)
        print(f"[rendered] wf -> {p[0]} ({p[1]})")
    if "rob" in targets:
        p = build_multiseed_fallback_and_sweep(args.exp_dir, args.out_dir)
        print(f"[rendered] rob -> {p[0]} ({p[1]})")
    if "opt" in targets:
        p = build_opt_decomp_and_sa_convergence(args.exp_dir, args.out_dir)
        print(f"[rendered] opt -> {p[0]} ({p[1]})")
    if "overall" in targets:
        p = build_overall_25d_comparison(args.exp_dir, args.out_dir)
        print(f"[rendered] overall -> {p[0]} ({p[1]})")


if __name__ == "__main__":
    main()
