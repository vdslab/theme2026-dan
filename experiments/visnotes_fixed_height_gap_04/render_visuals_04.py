#!/usr/bin/env python3
"""Publication-grade visual comparison generator for visnotes_fixed_height_gap_04.

Renders strictly from verified CSV/JSON artifacts inside
`results/experiments/visnotes_fixed_height_gap_04/` (plus read-only baseline
layouts from `visnotes_goldilocks_bench_01/` referenced in those CSVs). Zero
re-optimization, zero mutation of raw data, existing code, or past results.

Visual conventions (user preferences, reused from gap_03):
  - Clean 2.5D vertical-pillar rendering (NO dotted height-box rails, NO left Z labels)
  - Shrunken shared-vertex contact dots (s=0.08, alpha=0.16)
  - Blue-free 4-stop absolute physical height ramp + neutral slate pillars
  - Shared camera az=45°, el=18° on overall 2.5D comparison
  - Crisp PDF fonts (pdf.fonttype=42) and 300 dpi PNG
  - Excludes B_phys and ink_ratio_35 (and b_unit_h / pillar_ink_length_35) from
    all primary evaluation metrics and metric cards

Generates 3 figure pairs (PNG + PDF) in `results/experiments/visnotes_fixed_height_gap_04/figures/`:
  1. opt_all8_and_hfloor_gap04.{png,pdf}
  2. sa_all8_and_extra3_rob_gap04.{png,pdf}
  3. overall_25d_comparison_gap04.{png,pdf}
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
from matplotlib.colors import LinearSegmentedColormap, to_rgba
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon as MplPolygon
import matplotlib.pyplot as plt
import numpy as np

from experiments.visnotes_fixed_height_gap_03.core_fast import (
    compute_congestion_at_delta_eff_fast,
    compute_gap_pillars,
    solve_normalized_wf_custom,
)
from experiments.visnotes_visibility import extract_layers, projection_matrix

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_EXP_DIR = ROOT / "results" / "experiments" / "visnotes_fixed_height_gap_04"
DEFAULT_FIG_DIR = DEFAULT_EXP_DIR / "figures"
BENCH01_LAYOUTS = ROOT / "results" / "experiments" / "visnotes_goldilocks_bench_01" / "layouts"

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
LAYER_CMAP = LinearSegmentedColormap.from_list("fh04_blue_free_layers", list(LAYER_STOPS))

SLATE_PILLAR_SOFT = "#64748b"
SLATE_PILLAR = "#475569"
SLATE_PILLAR_HUB = "#334155"
BAND_ACCENT = "#b45309"

C_SLATE = "#64748b"
C_BLUE = "#0072B2"
C_GREEN = "#009E73"
C_VERMILION = "#D55E00"
C_PURPLE = "#CC79A7"
C_GOLD = "#E69F00"
C_RED = "#b91c1c"
C_TEAL = "#0f766e"
C_DARK = "#1e293b"

DS_SHORT: dict[str, str] = {
    "dblp_tpami": "TPAMI '13–'15",
    "dblp_tor_2020": "TOR '13–'20",
    "dblp_tvcg": "TVCG '15–'17",
    "dblp_thms_2023": "THMS+ '13–'23",
    "marseille_fixed": "Mars. '13",
    "dblp_tpami_2020": "TPAMI '13–'20",
    "vispubdata_2010_2021_lcc": "Vispub LCC",
    "dblp_tvcg_2013_2020": "TVCG '13–'20",
}

DS_SHORT_NL: dict[str, str] = {
    "dblp_tpami": "TPAMI\n'13–'15",
    "dblp_tor_2020": "TOR\n'13–'20",
    "dblp_tvcg": "TVCG\n'15–'17",
    "dblp_thms_2023": "THMS+\n'13–'23",
    "marseille_fixed": "Mars.\n'13",
    "dblp_tpami_2020": "TPAMI\n'13–'20",
    "vispubdata_2010_2021_lcc": "Vispub\nLCC",
    "dblp_tvcg_2013_2020": "TVCG\n'13–'20",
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


# ---------------------------------------------------------------------------
# In-memory WF helper (aligns baseline & xy_vispubdata JSONs to row H_ref)
# ---------------------------------------------------------------------------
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
    # opt_full layouts store delta_ref under z_spacing["delta_ref"];
    # goldilocks_bench_01 / xy_vispubdata layouts store z_spacing["z_step_ratio"].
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
    xy_pad: float = 0.025,
    proj_pad_x: float = 0.03,
    proj_pad_y: float = 0.03,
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
    label_high: str = "row H_ref",
    cbar_title: str = "Absolute physical height z (per-row H_ref scale)",
) -> None:
    cax = fig.add_axes((0.18, y_fig, 0.22, 0.0095))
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
        bbox_to_anchor=(0.44, y_fig + 0.006),
        ncol=2,
        fontsize=6.9,
        handlelength=2.2,
        columnspacing=1.8,
        frameon=False,
    )


# ---------------------------------------------------------------------------
# Figure 1: All-8 RQ-OPT (dual_elev vs current / gs+vis), H_floor & Fallback
# ---------------------------------------------------------------------------
def build_opt_all8_and_hfloor(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    opt_dir = exp_dir / "opt_full"
    merged = read_csv_rows(opt_dir / "opt_all8_merged_summary.csv")
    winloss = load_json(opt_dir / "opt_all8_winloss.json")
    idx = {(r["dataset"], r["ref_kind"], r["method"], r["config_name"]): r for r in merged}

    # Sort all 8 datasets by proposed_free s_factor ascending (compressive -> stretched)
    all8 = sorted(
        {r["dataset"] for r in merged if r["ref_kind"] == "H_ref"},
        key=lambda ds: _f(idx[(ds, "H_ref", "proposed_free", "dual_elev")]["s_factor"]),
    )

    fig = plt.figure(figsize=(15.6, 10.9))
    fig.text(
        0.5,
        0.980,
        "RQ-OPT Full 8-Dataset Validation: dual_elev vs. current / gamma_s_vis_boost, H_floor & Fallback Guard",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.956,
        "All 42 new runs pass audit (empty=0, ov=0, KKT ≤ 8.08e−14, 5-term err ≤ 6.82e−12; Marseilles & TPAMI '20 free reused from gap_03).  "
        "Evaluated at wf_best (0.25, 2.0, 0.45); H_floor band width fixed at 0.20 × H_ref.",
        ha="center",
        va="top",
        fontsize=7.8,
        color=TEXT_MUTED,
    )

    outer = gridspec.GridSpec(
        2, 2, figure=fig, top=0.895, bottom=0.068, left=0.062, right=0.975, hspace=0.38, wspace=0.25
    )

    # --- (a) Split top/bottom: free @ H_ref ΔMVAR@35° and ΔMVAR@18° (vs posthoc, wf_best) ---
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 0], hspace=0.14)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[1, 0], sharex=ax_a1)
    x8 = np.arange(len(all8))
    bw = 0.255
    cfg_specs_free = [
        ("current", "current", C_SLATE),
        ("gamma_s_vis_boost", "gamma_s_vis_boost", C_GOLD),
        ("dual_elev", "dual_elev", C_VERMILION),
    ]
    for ax_sub, metric_col, ylbl in [
        (ax_a1, "wf_best_mvar_35", "ΔMVAR@35°"),
        (ax_a2, "wf_best_mvar_18", "ΔMVAR@18°"),
    ]:
        ax_sub.axhline(0.0, color=INK, lw=0.75)
        for ci, (ck, clbl, ccol) in enumerate(cfg_specs_free):
            vals = [
                _f(idx[(ds, "H_ref", "proposed_free", ck)][metric_col])
                - _f(idx[(ds, "H_ref", "proposed_free", "posthoc_baseline")][metric_col])
                for ds in all8
            ]
            rects = ax_sub.bar(x8 + (ci - 1) * bw, vals, width=bw * 0.90, color=ccol, label=clbl)
            if ax_sub is ax_a1 and ck == "dual_elev":
                for rect, ds, val in zip(rects, all8, vals):
                    dp = int(round(_f(idx[(ds, "H_ref", "proposed_free", ck)]["delta_pz"])))
                    ax_sub.text(
                        rect.get_x() + rect.get_width() / 2.0,
                        max(val, 0.0) + 0.0012,
                        f"{dp:+d}",
                        ha="center",
                        va="bottom",
                        fontsize=4.75,
                        color=INK,
                        rotation=0,
                    )
        ax_sub.set_ylabel(ylbl, fontsize=7.6)
        ax_sub.grid(axis="y", color=GRID_LIGHT, lw=0.55)
        ax_sub.spines["top"].set_visible(False)
        ax_sub.spines["right"].set_visible(False)

    ax_a1.set_ylim(-0.006, 0.046)
    ax_a2.set_ylim(-0.033, 0.036)
    ax_a1.tick_params(axis="x", labelbottom=False)
    ax_a2.set_xticks(x8)
    ax_a2.set_xticklabels(
        [f"{DS_SHORT_NL[ds]}\n({ _f(idx[(ds,'H_ref','proposed_free','dual_elev')]['s_factor']):.2f}×)" for ds in all8],
        fontsize=6.2,
    )
    ax_a1.set_title(
        "(a) free @ H_ref vs. posthoc (wf_best) — dual_elev > current: 8/8 on 35° & 18°\n"
        "On 6 new opt_full: gs+vis wins 35° (6/6), dual_elev wins 18° (6/6); bar labels = ΔP(z) (regressed 0/8)",
        fontsize=7.8,
        fontweight="bold",
        pad=6,
    )
    ax_a1.legend(loc="upper left", fontsize=6.0, ncol=3, columnspacing=0.9)

    # --- (b) fixedxy @ H_ref ΔMVAR@35° (current vs dual_elev vs posthoc, wf_best) ---
    ax_b = fig.add_subplot(outer[0, 1])
    ax_b.axhline(0.0, color=INK, lw=0.75)
    bw_fx = 0.33
    for ci, (ck, clbl, ccol) in enumerate([("current", "current", C_SLATE), ("dual_elev", "dual_elev", C_BLUE)]):
        vals = [
            _f(idx[(ds, "H_ref", "proposed_fixedxy", ck)]["wf_best_mvar_35"])
            - _f(idx[(ds, "H_ref", "proposed_fixedxy", "posthoc_baseline")]["wf_best_mvar_35"])
            for ds in all8
        ]
        rects = ax_b.bar(x8 + (ci - 0.5) * bw_fx, vals, width=bw_fx * 0.90, color=ccol, label=clbl)
        for rect, ds, val in zip(rects, all8, vals):
            dp = int(round(_f(idx[(ds, "H_ref", "proposed_fixedxy", ck)]["delta_pz"])))
            is_reg = dp > 0
            if abs(val) > 0.0005 or is_reg:
                y_pos = val + 0.0006 if val >= 0 else val - 0.0006
                ax_b.text(
                    rect.get_x() + rect.get_width() / 2.0,
                    y_pos,
                    f"{val:+.3f}" + (f"\n(P{dp:+d})" if is_reg else ""),
                    ha="center",
                    va="bottom" if val >= 0 else "top",
                    fontsize=5.2,
                    fontweight="bold" if is_reg else "normal",
                    color=C_RED if is_reg else INK,
                )
    ax_b.set_xticks(x8)
    ax_b.set_xticklabels(
        [f"{DS_SHORT_NL[ds]}\n(K={idx[(ds,'H_ref','proposed_fixedxy','dual_elev')]['fixed_k']})" for ds in all8],
        fontsize=6.3,
    )
    ax_b.set_ylim(-0.0125, 0.0145)
    ax_b.set_ylabel("ΔMVAR@35° vs. posthoc (wf_best)", fontsize=7.8)
    ax_b.set_title(
        "(b) fixedxy @ H_ref vs. posthoc (wf_best) — dual_elev > current: 7/8 (+0.0056)\n"
        "P(z) regressed 1/8: TVCG '15–'17 only (current +2, dual_elev +1; red labels)",
        fontsize=8.0,
        fontweight="bold",
        pad=6,
    )
    ax_b.grid(axis="y", color=GRID_LIGHT, lw=0.55)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="lower right", fontsize=6.4, ncol=2)

    # --- (c) H_floor (4 inverse-compression datasets, free, fixed 0.20 * H_ref band) ---
    ax_c = fig.add_subplot(outer[1, 0])
    hf_ds = ["dblp_tor_2020", "dblp_tpami", "dblp_thms_2023", "vispubdata_2010_2021_lcc"]
    xh = np.arange(len(hf_ds))
    hf_specs = [
        ("greedy_firstfit", "posthoc_baseline", "greedy @ H_floor", C_SLATE),
        ("proposed_free", "posthoc_baseline", "free posthoc", "#94a3b8"),
        ("proposed_free", "current", "free current", C_BLUE),
        ("proposed_free", "dual_elev", "free dual_elev", C_VERMILION),
    ]
    bw_h = 0.195
    for si, (meth, cfg, lbl, col) in enumerate(hf_specs):
        vals = [_f(idx[(ds, "H_floor", meth, cfg)]["wf_best_mvar_35"]) for ds in hf_ds]
        rects = ax_c.bar(xh + (si - 1.5) * bw_h, vals, width=bw_h * 0.90, color=col, label=lbl)
        for rect, val in zip(rects, vals):
            ax_c.text(
                rect.get_x() + rect.get_width() / 2.0,
                val + 0.012,
                f"{val:.3f}",
                ha="center",
                va="bottom",
                fontsize=5.2,
                rotation=90,
                color=INK,
            )
    ax_c.set_xticks(xh)
    ax_c.set_xticklabels(
        [
            f"{DS_SHORT_NL[ds]}\nmedAr={_f(idx[(ds,'H_floor','proposed_free','dual_elev')]['med_area_ratio_free_vs_greedy']):.1f}×, "
            f"s={_f(idx[(ds,'H_floor','proposed_free','dual_elev')]['s_factor']):.2f}×"
            for ds in hf_ds
        ],
        fontsize=6.5,
    )
    ax_c.set_ylim(0.0, 1.19)
    ax_c.set_ylabel("MVAR@35° at H_floor (wf_best)", fontsize=7.8)
    ax_c.set_title(
        "(c) H_floor (4 Inverse-Compression Datasets, Fixed 0.20×H_ref Band)\n"
        "dual_elev > posthoc 3/4 (+0.0042), > current 3/4 (+0.0065), vs greedy 0/4 (area bloat)",
        fontsize=8.0,
        fontweight="bold",
        pad=6,
    )
    ax_c.grid(axis="y", color=GRID_LIGHT, lw=0.55)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.legend(loc="upper right", fontsize=6.0, ncol=2, columnspacing=0.9)

    # --- (d) Label-free fallback (== oracle) after dual_elev on all 8 @ H_ref ---
    ax_d = fig.add_subplot(outer[1, 1])
    fb_detail = winloss["fallback_detail_href"]
    fb_sorted = sorted(
        fb_detail,
        key=lambda d: (0 if d["rule_choice"] == "free" else 1, d["wf_best_mvar35_rule"]),
    )
    y_d = np.arange(len(fb_sorted))
    for yi, rec in enumerate(fb_sorted):
        g_v = rec["wf_best_mvar35_greedy"]
        fx_v = rec["wf_best_mvar35_fx_dual"]
        fr_v = rec["wf_best_mvar35_free_dual"]
        sel_v = rec["wf_best_mvar35_rule"]
        # Connector line spanning candidates
        ax_d.plot([min(g_v, fx_v, fr_v), max(g_v, fx_v, fr_v)], [yi, yi], color=GRID_MID, lw=1.2, zorder=1)
        ax_d.scatter([g_v], [yi], s=40, marker="s", facecolor=C_SLATE, edgecolor=BG_WHITE, lw=0.4, zorder=3)
        ax_d.scatter([fx_v], [yi], s=44, marker="o", facecolor=C_BLUE, edgecolor=BG_WHITE, lw=0.4, zorder=4)
        ax_d.scatter([fr_v], [yi], s=44, marker="^", facecolor=C_VERMILION, edgecolor=BG_WHITE, lw=0.4, zorder=4)
        ax_d.scatter([sel_v], [yi], s=130, marker="*", facecolor="none", edgecolor=INK_PURE, lw=1.05, zorder=5)
        diff = sel_v - g_v
        ax_d.text(
            1.022,
            yi,
            f"{rec['rule_choice']:>7s}  ({diff:+.3f})",
            va="center",
            ha="left",
            fontsize=5.8,
            fontweight="bold" if diff > 0 else "normal",
            color=C_TEAL if diff > 0 else C_RED,
        )

    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels(
        [
            f"{DS_SHORT[r['dataset']]}  [K:{r['k_fixedxy']}/{r['k_free']}, A:{r['medA_free_vs_greedy']:.2f}×]"
            for r in fb_sorted
        ],
        fontsize=6.4,
    )
    ax_d.set_xlim(0.29, 1.24)
    ax_d.set_ylim(-1.18, 7.62)
    ax_d.set_xlabel("MVAR@35° at H_ref (wf_best, after dual_elev)", fontsize=7.8)
    ax_d.set_title(
        "(d) Label-Free Fallback (K_free < K_fx ∧ medAr ≤ 1.75) == Oracle 8/8\n"
        "wf_ctrl: 7/8 M35, 6/2 CVR, 6/2/0 b0.2H  |  wf_best: 6/8 M35 (6/6 K>3)",
        fontsize=8.0,
        fontweight="bold",
        pad=6,
    )
    ax_d.axvline(1.0, color=GRID_MID, lw=0.7, ls=":")
    ax_d.grid(axis="x", color=GRID_LIGHT, lw=0.55)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    leg_d = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=C_SLATE, ms=5.5, label="greedy"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=C_BLUE, ms=5.8, label="fixedxy (dual)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=C_VERMILION, ms=5.8, label="free (dual)"),
        Line2D([0], [0], marker="*", color="none", markerfacecolor="none", markeredgecolor=INK_PURE, ms=8.5, label="rule == oracle"),
    ]
    ax_d.legend(handles=leg_d, loc="lower center", fontsize=6.0, ncol=4, columnspacing=1.1, bbox_to_anchor=(0.48, 0.015))

    return save_fig(fig, out_dir / "opt_all8_and_hfloor_gap04")


# ---------------------------------------------------------------------------
# Figure 2: All-8 RQ-SA & Extra-3 Multi-Seed Robustness + 6-DS Fallback
# ---------------------------------------------------------------------------
def build_sa_all8_and_extra3_rob(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    sa_dir = exp_dir / "sa_rob_missing"
    sa_rows = read_csv_rows(sa_dir / "sa_ablation_all8_merged.csv")
    ms_rows = read_csv_rows(sa_dir / "multiseed_h_ref_extra3.csv")
    fb_sum = load_json(sa_dir / "fallback_all6_merged_summary.json")

    sa_idx = {(r["dataset"], r["config_name"]): r for r in sa_rows}
    all8_sa = sorted(
        {r["dataset"] for r in sa_rows},
        key=lambda ds: _f(sa_idx[(ds, "a_baseline")]["t0"]),
    )

    fig = plt.figure(figsize=(15.6, 10.8))
    fig.text(
        0.5,
        0.980,
        "RQ-SA (All 8 Datasets, wf_ctrl Parity) & Extra-3 Multi-Seed H_ref Robustness / 6-Dataset Fallback",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        0.956,
        "Top: 8/8 SA ablation at budget=8,000 (evaluated at wf_ctrl to match gap_03 1:1; Mars./TPAMI '20/TVCG '13–'20 reused from gap_03).  "
        "Bottom: extra-3 seed 0–4 under H_ref (144 rows, KKT ≤ 3.98e−14; hollow = DLL drift) & merged 6-dataset fallback (n=30).",
        ha="center",
        va="top",
        fontsize=7.75,
        color=TEXT_MUTED,
    )

    outer = gridspec.GridSpec(
        2, 1, figure=fig, top=0.892, bottom=0.068, left=0.055, right=0.975, height_ratios=[1.02, 1.06], hspace=0.42
    )
    r1 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.22)
    r2 = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=outer[1], width_ratios=[1.0, 1.0, 1.0, 1.38], wspace=0.22)

    sa_cfgs = [
        ("a_baseline", "a_baseline (heur 40/40/10/10)", C_SLATE),
        ("b_rebal", "b_rebal (heur 47/48/2/3)", C_BLUE),
        ("e_adapt_t0_warm_rebal", "e_warm_5% (target_acc=0.05)", C_GREEN),
    ]
    x8 = np.arange(len(all8_sa))
    bw = 0.255

    # --- (a) imp_0_4k (early search progress) ---
    ax_a = fig.add_subplot(r1[0, 0])
    # Split divider between low-T0 (<10) and high-T0 (>=10)
    n_low = sum(_f(sa_idx[(ds, "a_baseline")]["t0"]) < 10.0 for ds in all8_sa)
    ax_a.axvline(n_low - 0.5, color=BAND_ACCENT, lw=0.95, ls="--", alpha=0.85)
    ax_a.text(n_low - 0.56, 224, "Low T0\n(<10)", ha="right", va="top", fontsize=6.0, color=BAND_ACCENT, fontweight="bold")
    ax_a.text(n_low - 0.44, 224, "High T0\n(≥10)", ha="left", va="top", fontsize=6.0, color=BAND_ACCENT, fontweight="bold")

    for ci, (ck, clbl, col) in enumerate(sa_cfgs):
        vals = [int(round(_f(sa_idx[(ds, ck)]["imp_0_4k"]))) for ds in all8_sa]
        rects = ax_a.bar(x8 + (ci - 1) * bw, vals, width=bw * 0.90, color=col, label=clbl)
        for rect, val in zip(rects, vals):
            ax_a.text(
                rect.get_x() + rect.get_width() / 2.0,
                val + 3.0,
                str(val),
                ha="center",
                va="bottom",
                fontsize=5.2,
                color=INK,
            )
    ax_a.set_xticks(x8)
    ax_a.set_xticklabels(
        [f"{DS_SHORT_NL[ds]}\nT0={_f(sa_idx[(ds,'a_baseline')]['t0']):.1f}" for ds in all8_sa],
        fontsize=6.2,
    )
    ax_a.set_ylim(0, 234)
    ax_a.set_ylabel("Improving moves in iters 0–4,000", fontsize=7.8)
    ax_a.set_title(
        "(a) RQ-SA Early Search Progress (imp_0_4k, All 8 Datasets)\n"
        "e_warm_5% wins 6/8; eliminates hot-stall on Vispub (0→164), TVCG'13 (42→117), Mars. (0→35)",
        fontsize=8.0,
        fontweight="bold",
        pad=6,
    )
    ax_a.grid(axis="y", color=GRID_LIGHT, lw=0.55)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.legend(loc="upper left", fontsize=5.8)

    # --- (b) Reached objective drop normalized to per-dataset best |ΔJ_s| ---
    ax_b = fig.add_subplot(r1[0, 1])
    ax_b.axvline(n_low - 0.5, color=BAND_ACCENT, lw=0.95, ls="--", alpha=0.85)
    for ci, (ck, clbl, col) in enumerate(sa_cfgs):
        pct_vals = []
        raw_vals = []
        for ds in all8_sa:
            best_drop = max(max(0.0, -_f(sa_idx[(ds, c)]["delta_obj_js"])) for c, _, _ in sa_cfgs)
            cur_drop = max(0.0, -_f(sa_idx[(ds, ck)]["delta_obj_js"]))
            pct_vals.append(100.0 * cur_drop / best_drop if best_drop > 0 else 0.0)
            raw_vals.append(cur_drop)
        rects = ax_b.bar(x8 + (ci - 1) * bw, pct_vals, width=bw * 0.90, color=col, label=clbl)
        for rect, pv, rv in zip(rects, pct_vals, raw_vals):
            lbl = "0" if rv < 1e-6 else (f"-{rv:.1f}" if rv < 100 else f"-{rv:.0f}")
            ax_b.text(
                rect.get_x() + rect.get_width() / 2.0,
                pv + 2.2,
                lbl,
                ha="center",
                va="bottom",
                fontsize=4.9,
                rotation=90,
                color=INK,
            )
    ax_b.set_xticks(x8)
    ax_b.set_xticklabels(
        [
            f"{DS_SHORT_NL[ds]}\nΔM35(e)={_f(sa_idx[(ds,'e_adapt_t0_warm_rebal')]['delta_mvar_35']):+.3f}"
            for ds in all8_sa
        ],
        fontsize=6.0,
    )
    ax_b.set_ylim(0, 142)
    ax_b.set_ylabel("% of per-dataset best |ΔJ_s| (labels = raw ΔJ_s)", fontsize=7.6)
    ax_b.set_title(
        "(b) RQ-SA Objective Drop ΔJ_s (best: a=4, b=1, e=3; e>b: 7/8, e>a: 4/8)\n"
        "Low-T0 regime favors a_baseline; high-T0 large/hot cases favor e_warm_5% & b_rebal",
        fontsize=8.0,
        fontweight="bold",
        pad=6,
    )
    ax_b.grid(axis="y", color=GRID_LIGHT, lw=0.55)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="upper center", fontsize=5.65, ncol=3, columnspacing=0.9)

    # --- (c1–c3) Extra-3 multi-seed H_ref distributions (wf_best) ---
    ms_ds = [
        ("dblp_tpami", "(c1) DBLP-TPAMI '13–'15\nH_ref=0.11 (fx vs g: 0/5)"),
        ("dblp_tor_2020", "(c2) DBLP-TOR '13–'20\nH_ref=0.11 (fx vs g: 0/5*)"),
        ("dblp_tvcg", "(c3) DBLP-TVCG '15–'17\nH_ref=0.48 (fx vs g: 5/5)"),
    ]
    methods = [
        ("greedy_firstfit", "greedy", C_SLATE),
        ("proposed_fixedxy", "fixedxy", C_BLUE),
        ("proposed_anchored_025", "anc025", C_PURPLE),
        ("proposed_free", "free", C_VERMILION),
    ]
    offsets = [-0.14, -0.07, 0.0, 0.07, 0.14]
    for ci, (ds, ttl) in enumerate(ms_ds):
        ax = fig.add_subplot(r2[0, ci])
        for mi, (mk, _, mcol) in enumerate(methods):
            pts = [r for r in ms_rows if r["dataset"] == ds and r["method"] == mk and r["spacing_tag"] == "wf_best"]
            ctrl_pts = [r for r in ms_rows if r["dataset"] == ds and r["method"] == mk and r["spacing_tag"] == "wf_ctrl"]
            if ctrl_pts:
                c_med = float(np.median([_f(r["mvar_35"]) for r in ctrl_pts]))
                ax.plot([mi - 0.25, mi + 0.25], [c_med, c_med], color=mcol, lw=1.0, ls=":", alpha=0.65, zorder=1)
            if pts:
                b_med = float(np.median([_f(r["mvar_35"]) for r in pts]))
                ax.plot([mi - 0.28, mi + 0.28], [b_med, b_med], color=INK_PURE, lw=1.55, zorder=4)
            for idx_p, r in enumerate(sorted(pts, key=lambda x: int(x["seed"]))):
                xv = mi + (0.0 if len(pts) == 1 else offsets[idx_p % len(offsets)])
                yv = _f(r["mvar_35"])
                parity_ok = str(r.get("parity_ok", "True")).lower() == "true"
                if parity_ok:
                    ax.scatter([xv], [yv], s=32, marker="o", facecolor=mcol, edgecolor=BG_WHITE, lw=0.4, zorder=5)
                else:
                    ax.scatter([xv], [yv], s=36, marker="o", facecolor=BG_WHITE, edgecolor=mcol, lw=1.2, zorder=5)
        ax.set_xticks(range(len(methods)))
        ax.set_xticklabels([ml for _, ml, _ in methods], fontsize=7.0)
        ax.set_ylabel("MVAR@35° (H_ref, wf_best)" if ci == 0 else "", fontsize=7.8)
        ax.set_title(ttl, fontsize=7.8, fontweight="bold", pad=6)
        ax.grid(axis="y", color=GRID_LIGHT, lw=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ci == 0:
            ax.set_ylim(0.56, 1.04)
        elif ci == 1:
            ax.set_ylim(0.46, 1.04)
            ax.text(
                0.03,
                0.03,
                "*wf_ctrl: 5/5\nunif/best: 0/5",
                transform=ax.transAxes,
                fontsize=5.7,
                color=TEXT_MUTED,
                va="bottom",
                ha="left",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor=GRID_MID, lw=0.5),
            )
        else:
            ax.set_ylim(0.60, 0.85)
            leg_h = [
                Line2D([0], [0], marker="o", color="none", markerfacecolor=C_SLATE, ms=4.8, label="parity_ok"),
                Line2D([0], [0], marker="o", color="none", markerfacecolor=BG_WHITE, markeredgecolor=C_SLATE, markeredgewidth=1.2, ms=4.8, label="DLL drift"),
                Line2D([0], [0], color=INK_PURE, lw=1.4, label="wf_best med."),
                Line2D([0], [0], color=TEXT_SUBTLE, lw=1.0, ls=":", label="wf_ctrl med."),
            ]
            ax.legend(handles=leg_h, loc="lower left", fontsize=5.5, ncol=2, columnspacing=0.6)

    # --- (d) Merged Fallback Guard summary: all6_30seeds (+ extra3_15seeds note) ---
    ax_d = fig.add_subplot(r2[0, 3])
    fb_all6 = {x["spacing_tag"]: x for x in fb_sum["all6_30seeds"] if x["rule_id"] == "rule_a_mvar35_only"}
    fb_ex3 = {x["spacing_tag"]: x for x in fb_sum["extra3_15seeds"] if x["rule_id"] == "rule_a_mvar35_only"}
    cats = ["MVAR@35°\nwins vs greedy", "X_2.5D\nwins vs greedy", "free picked\nby guard"]
    xc = np.arange(len(cats))
    bw_d = 0.245
    sp_tags = [("uniform", "Uniform", C_SLATE), ("wf_ctrl", "wf_ctrl", C_GOLD), ("wf_best", "wf_best", C_VERMILION)]
    for si, (st, slbl, scol) in enumerate(sp_tags):
        rec = fb_all6[st]
        raws = [rec["win_greedy_mvar35"], rec["win_greedy_x25d"], rec["picked_free"]]
        vals = [100.0 * rv / 30.0 for rv in raws]
        rects = ax_d.bar(xc + (si - 1) * bw_d, vals, width=bw_d * 0.90, color=scol, label=slbl)
        for rect, rv in zip(rects, raws):
            ax_d.text(
                rect.get_x() + rect.get_width() / 2.0,
                rect.get_height() + 1.8,
                f"{rv}/30",
                ha="center",
                va="bottom",
                fontsize=5.8,
                fontweight="bold",
                color=INK,
            )
    ax_d.text(
        0.50,
        0.87,
        f"extra3 (n=15): free picked 0/15;  M35 wins u={fb_ex3['uniform']['win_greedy_mvar35']}/15, "
        f"ctrl={fb_ex3['wf_ctrl']['win_greedy_mvar35']}/15, best={fb_ex3['wf_best']['win_greedy_mvar35']}/15\n"
        f"all6 mean ΔM35 vs fx: u={fb_all6['uniform']['mean_delta_vs_fx_mvar35']:+.4f}, "
        f"ctrl={fb_all6['wf_ctrl']['mean_delta_vs_fx_mvar35']:+.4f}, best={fb_all6['wf_best']['mean_delta_vs_fx_mvar35']:+.4f}",
        transform=ax_d.transAxes,
        ha="center",
        va="top",
        fontsize=5.4,
        color=TEXT_MUTED,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8fafc", edgecolor=GRID_MID, lw=0.55),
    )
    ax_d.set_xticks(xc)
    ax_d.set_xticklabels(cats, fontsize=6.9)
    ax_d.set_ylim(0, 126)
    ax_d.set_ylabel("Share of 30 seeds (%)", fontsize=7.8)
    ax_d.set_title(
        "(d) Merged Fallback Guard: all6_30seeds\n(rules a–d identical; Vispub & TVCG'13 deferred)",
        fontsize=7.8,
        fontweight="bold",
        pad=6,
    )
    ax_d.grid(axis="y", color=GRID_LIGHT, lw=0.55)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(loc="upper center", fontsize=6.1, ncol=3, columnspacing=0.9)

    return save_fig(fig, out_dir / "sa_all8_and_extra3_rob_gap04")


# ---------------------------------------------------------------------------
# Figure 3: Overall 2.5D Visual Comparison (4 rows × 5 cols, az=45°, el=18°)
# Focus: previously-degraded / newly-completed gap_04 datasets
# NO dotted box rails, NO left Z labels, contact dots s=0.08 alpha=0.16
# NO B_phys or ink_ratio_35 in metric cards!
# ---------------------------------------------------------------------------
def build_overall_25d_comparison(exp_dir: Path, out_dir: Path) -> tuple[Path, Path]:
    opt_dir = exp_dir / "opt_full"
    xy_dir = exp_dir / "xy_vispubdata"
    az, el = 45.0, 18.0

    merged_idx = {
        (r["dataset"], r["ref_kind"], r["method"], r["config_name"]): r
        for r in read_csv_rows(opt_dir / "opt_all8_merged_summary.csv")
    }
    xy_idx = {
        (r["dataset"], r["method"], r["wf_profile"]): r
        for r in read_csv_rows(xy_dir / "xy_vispubdata_summary.csv")
    }

    def _load_wf_best_at_href(path: Path, h_ref: float) -> dict[str, Any]:
        d = load_json(path)
        _, _, dref = get_panel_physics(d)
        _, hs, s_fac = _compute_wf_u_for_layout(d, h_ref=h_ref, delta_ref=dref, beta_pil=0.25, beta_reg=2.0)
        d = dict(d)
        d["layer_heights"] = hs.tolist()
        d["z_spacing"] = dict(d.get("z_spacing") or {}, z_step_ratio=dref, s_factor=s_fac)
        return d

    def _load_opt_panel(ds: str, meth: str, cfg: str, h_ref: float) -> dict[str, Any]:
        path = opt_dir / "layouts" / ds / f"{meth}__H_ref__{cfg}_seed0.json"
        d = load_json(path)
        _, hs, dref = get_panel_physics(d)
        assert abs(float(hs[-1]) * dref - h_ref) < 1e-4, f"Height mismatch on {path}: {hs[-1]*dref} vs {h_ref}"
        return d

    row_defs: list[tuple[str, float, list[dict[str, Any]]]] = [
        (
            "Vispubdata '10–'21 LCC  (seed0, H_ref = 0.750, K_ref = 38, wf_best)",
            0.75,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": _load_wf_best_at_href(BENCH01_LAYOUTS / "vispubdata_2010_2021_lcc" / "greedy_firstfit_seed0.json", 0.75),
                    "r": merged_idx[("vispubdata_2010_2021_lcc", "H_ref", "greedy_firstfit", "posthoc_baseline")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "fixedxy (dual_elev) ★sel",
                    "data": _load_opt_panel("vispubdata_2010_2021_lcc", "proposed_fixedxy", "dual_elev", 0.75),
                    "r": merged_idx[("vispubdata_2010_2021_lcc", "H_ref", "proposed_fixedxy", "dual_elev")],
                    "kind": "opt",
                    "accent": True,
                },
                {
                    "title": "free (current)",
                    "data": _load_opt_panel("vispubdata_2010_2021_lcc", "proposed_free", "current", 0.75),
                    "r": merged_idx[("vispubdata_2010_2021_lcc", "H_ref", "proposed_free", "current")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (dual_elev)",
                    "data": _load_opt_panel("vispubdata_2010_2021_lcc", "proposed_free", "dual_elev", 0.75),
                    "r": merged_idx[("vispubdata_2010_2021_lcc", "H_ref", "proposed_free", "dual_elev")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "xy_pilot cap (NO-GO, K=73)",
                    "data": _load_wf_best_at_href(xy_dir / "layouts" / "vispubdata_2010_2021_lcc_free_aref_cap_seed0.json", 0.75),
                    "r": xy_idx[("vispubdata_2010_2021_lcc", "free_aref_cap", "wf_best")],
                    "kind": "xy_nogo",
                    "accent": False,
                },
            ],
        ),
        (
            "DBLP-TVCG '13–'20  (seed0, H_ref = 0.750, K_ref = 42, wf_best)",
            0.75,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": _load_wf_best_at_href(BENCH01_LAYOUTS / "dblp_tvcg_2013_2020" / "greedy_firstfit_seed0.json", 0.75),
                    "r": merged_idx[("dblp_tvcg_2013_2020", "H_ref", "greedy_firstfit", "posthoc_baseline")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "fixedxy (dual_elev) ★sel",
                    "data": _load_opt_panel("dblp_tvcg_2013_2020", "proposed_fixedxy", "dual_elev", 0.75),
                    "r": merged_idx[("dblp_tvcg_2013_2020", "H_ref", "proposed_fixedxy", "dual_elev")],
                    "kind": "opt",
                    "accent": True,
                },
                {
                    "title": "free (current)",
                    "data": _load_opt_panel("dblp_tvcg_2013_2020", "proposed_free", "current", 0.75),
                    "r": merged_idx[("dblp_tvcg_2013_2020", "H_ref", "proposed_free", "current")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (gs+vis_boost)",
                    "data": _load_opt_panel("dblp_tvcg_2013_2020", "proposed_free", "gamma_s_vis_boost", 0.75),
                    "r": merged_idx[("dblp_tvcg_2013_2020", "H_ref", "proposed_free", "gamma_s_vis_boost")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (dual_elev)",
                    "data": _load_opt_panel("dblp_tvcg_2013_2020", "proposed_free", "dual_elev", 0.75),
                    "r": merged_idx[("dblp_tvcg_2013_2020", "H_ref", "proposed_free", "dual_elev")],
                    "kind": "opt",
                    "accent": False,
                },
            ],
        ),
        (
            "DBLP-TVCG '15–'17  (seed0, H_ref = 0.480, K_ref = 10, wf_best)",
            0.48,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": _load_wf_best_at_href(BENCH01_LAYOUTS / "dblp_tvcg" / "greedy_firstfit_seed0.json", 0.48),
                    "r": merged_idx[("dblp_tvcg", "H_ref", "greedy_firstfit", "posthoc_baseline")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "fixedxy (dual_elev) ★sel",
                    "data": _load_opt_panel("dblp_tvcg", "proposed_fixedxy", "dual_elev", 0.48),
                    "r": merged_idx[("dblp_tvcg", "H_ref", "proposed_fixedxy", "dual_elev")],
                    "kind": "opt",
                    "accent": True,
                },
                {
                    "title": "free (current)",
                    "data": _load_opt_panel("dblp_tvcg", "proposed_free", "current", 0.48),
                    "r": merged_idx[("dblp_tvcg", "H_ref", "proposed_free", "current")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (gs+vis_boost)",
                    "data": _load_opt_panel("dblp_tvcg", "proposed_free", "gamma_s_vis_boost", 0.48),
                    "r": merged_idx[("dblp_tvcg", "H_ref", "proposed_free", "gamma_s_vis_boost")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (dual_elev)",
                    "data": _load_opt_panel("dblp_tvcg", "proposed_free", "dual_elev", 0.48),
                    "r": merged_idx[("dblp_tvcg", "H_ref", "proposed_free", "dual_elev")],
                    "kind": "opt",
                    "accent": False,
                },
            ],
        ),
        (
            "DBLP-THMS+ '13–'23  (seed0, H_ref = 0.512, K_ref = 17, wf_best)",
            0.512,
            [
                {
                    "title": "greedy (wf_best)",
                    "data": _load_wf_best_at_href(BENCH01_LAYOUTS / "dblp_thms_2023" / "greedy_firstfit_seed0.json", 0.512),
                    "r": merged_idx[("dblp_thms_2023", "H_ref", "greedy_firstfit", "posthoc_baseline")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "fixedxy (dual_elev) ★sel",
                    "data": _load_opt_panel("dblp_thms_2023", "proposed_fixedxy", "dual_elev", 0.512),
                    "r": merged_idx[("dblp_thms_2023", "H_ref", "proposed_fixedxy", "dual_elev")],
                    "kind": "opt",
                    "accent": True,
                },
                {
                    "title": "free (current)",
                    "data": _load_opt_panel("dblp_thms_2023", "proposed_free", "current", 0.512),
                    "r": merged_idx[("dblp_thms_2023", "H_ref", "proposed_free", "current")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (gs+vis_boost)",
                    "data": _load_opt_panel("dblp_thms_2023", "proposed_free", "gamma_s_vis_boost", 0.512),
                    "r": merged_idx[("dblp_thms_2023", "H_ref", "proposed_free", "gamma_s_vis_boost")],
                    "kind": "opt",
                    "accent": False,
                },
                {
                    "title": "free (dual_elev)",
                    "data": _load_opt_panel("dblp_thms_2023", "proposed_free", "dual_elev", 0.512),
                    "r": merged_idx[("dblp_thms_2023", "H_ref", "proposed_free", "dual_elev")],
                    "kind": "opt",
                    "accent": False,
                },
            ],
        ),
    ]

    fig_w, fig_h = 16.2, 15.6
    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.text(
        0.5,
        1.0 - 0.14 / fig_h,
        "Overall 2.5D Visual Comparison — visnotes_fixed_height_gap_04 (Shared Viewpoint: az = 45°, el = 18°)",
        ha="center",
        va="top",
        fontsize=12.8,
        fontweight="bold",
        color=INK_PURE,
    )
    fig.text(
        0.5,
        1.0 - 0.42 / fig_h,
        "All panels within each row share identical XY footprint, physical height H_ref, wf_best spacing (0.25, 2.0, 0.45), and blue-free ramp.  "
        "Primary evaluation metrics only (B_phys and ink_ratio_35 excluded).  ★sel = label-free fallback choice.",
        ha="center",
        va="top",
        fontsize=8.0,
        color=TEXT_MUTED,
    )

    margin_l, margin_r = 0.28, 0.28
    col_gap = 0.16
    panel_w = (fig_w - margin_l - margin_r - 4 * col_gap) / 5.0
    top_y = 0.80
    bot_y = 0.72
    row_gap = 0.30
    row_slot_h = (fig_h - top_y - bot_y - 3 * row_gap) / 4.0
    card_h = 0.67
    title_h = 0.35
    stack_h = row_slot_h - card_h - title_h - 0.08

    for ri, (row_lbl, h_ref, cols) in enumerate(row_defs):
        slot_top = fig_h - top_y - ri * (row_slot_h + row_gap)
        fig.text(
            margin_l / fig_w,
            (slot_top - 0.01) / fig_h,
            row_lbl,
            ha="left",
            va="top",
            fontsize=9.2,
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
                fontsize=7.75,
                fontweight="bold",
                color=t_col,
            )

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
            if col["kind"] == "opt":
                lines = [
                    f"K={int(_f(rr['fixed_k']))}  |  s={_f(rr['s_factor']):.2f}×  |  gr={_f(rr['wf_best_gap_ratio']):.2f}×",
                    f"M35={_f(rr['wf_best_mvar_35']):.3f}  |  M18={_f(rr['wf_best_mvar_18']):.3f}",
                    f"CVR80={_f(rr['wf_best_cvr80_35']):.3f}  |  0.2H_min={_f(rr['wf_best_b020_min']):.3f}",
                    f"X_2.5D={int(round(_f(rr['wf_best_x25d']))):,}  |  P(z)={int(round(_f(rr['pz_reopt'])))}",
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
                    fontsize=6.35 if li == 1 else 6.0,
                    fontweight="bold" if li in (0, 1) else "normal",
                    color=INK_PURE if li in (0, 1) else TEXT_MUTED,
                    zorder=11,
                )

    add_bottom_colorbar_and_legend(fig, y_fig=0.37 / fig_h, label_low="0.00", label_high="row H_ref")
    fig.text(
        0.5,
        0.045 / fig_h,
        "Note: Baseline greedy_firstfit and xy_pilot free_aref_cap stacks are displayed at row H_ref under wf_best (0.25, 2.0, 0.45) matching CSV scoring "
        "(raw JSONs store native heights).  M35 = MVAR@35°, M18 = MVAR@18°, gr = gap_max/gap_min, gs+vis_boost = gamma_s_vis_boost.",
        ha="center",
        va="bottom",
        fontsize=6.3,
        color=TEXT_SUBTLE,
    )
    return save_fig(fig, out_dir / "overall_25d_comparison_gap04")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--exp-dir", type=Path, default=DEFAULT_EXP_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_FIG_DIR)
    parser.add_argument("--only", nargs="*", choices=["opt", "sarob", "overall"], default=None)
    args = parser.parse_args()

    setup_rcparams()
    targets = set(args.only) if args.only else {"opt", "sarob", "overall"}
    if "opt" in targets:
        p = build_opt_all8_and_hfloor(args.exp_dir, args.out_dir)
        print(f"[rendered] opt -> {p[0]} ({p[1]})")
    if "sarob" in targets:
        p = build_sa_all8_and_extra3_rob(args.exp_dir, args.out_dir)
        print(f"[rendered] sarob -> {p[0]} ({p[1]})")
    if "overall" in targets:
        p = build_overall_25d_comparison(args.exp_dir, args.out_dir)
        print(f"[rendered] overall -> {p[0]} ({p[1]})")


if __name__ == "__main__":
    main()
