"""Generate publication-quality figures for visnotes_revision_bench_01 from summary.json.

Produces light-theme, Okabe-Ito compliant, grayscale-distinguishable PNG & PDF figures:
  - fig2_benchmark_comparison.{png,pdf}: K, B, P(z), and runtime across all datasets.
  - fig3_penetration_pareto.{png,pdf}: gamma trade-off (B vs P(z)) & 35/75/90 deg projections.
  - fig4_organ_and_marseille_gallery.{png,pdf}: Marseille repair (200:1 -> 1.37:1) & organ 2.5D gallery.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon as MplPolygon, Rectangle
from matplotlib.ticker import NullFormatter, ScalarFormatter

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.visnotes_revision_01.render.generate_fig1_teaser import (
    BG_COLOR,
    OKABE_ITO,
    PILLAR_COLOR,
    SLATE_CTX,
    SLATE_LINE,
    STAGE_BG,
    compute_pillar_penetration,
    draw_25d_panel,
    edge_ring_coords,
    resolve_hub_id,
    select_1hop,
    total_pillar_length,
    validate_layout_pair,
)

DEFAULT_SUMMARY = REPO_ROOT / "results/experiments/visnotes_revision_bench_01/summary.json"
DEFAULT_OUT_DIR = REPO_ROOT / "results/experiments/visnotes_revision_bench_01/figures"
DEFAULT_PUBLIC_SUMMARY = REPO_ROOT / "experiments/visnotes_revision_01/data/public_benchmarks_summary.json"
DEFAULT_LEGACY_MARSEILLE = (
    REPO_ROOT / "results/experiments/visnotes_agenda_a_01/measure-01/marseille/full/seed-0/layout.json"
)

DATASET_ORDER = (
    "dblp_tvcg",
    "dblp_tpami",
    "marseille_fixed",
    "cleaned_masuta",
    "organ_hematolymphoid",
    "organ_urologic",
    "organ_gynecologic",
    "original",
)

DATASET_META = {
    "dblp_tvcg": {"label": "DBLP TVCG", "group": "Public"},
    "dblp_tpami": {"label": "DBLP TPAMI", "group": "Public"},
    "marseille_fixed": {"label": "Marseille (fixed)", "group": "Public"},
    "cleaned_masuta": {"label": "Cleaned Masuta", "group": "Pathology"},
    "organ_hematolymphoid": {"label": "Hematolymphoid", "group": "Organs"},
    "organ_urologic": {"label": "Urologic", "group": "Organs"},
    "organ_gynecologic": {"label": "Gynecologic", "group": "Organs"},
    "original": {"label": "Legacy Original", "group": "Reference"},
}

DATASET_ALIASES = {
    "dblp_tvcg": "dblp_tvcg",
    "dblp": "dblp_tvcg",
    "dblp_tpami": "dblp_tpami",
    "dblp-medium": "dblp_tpami",
    "marseille_fixed": "marseille_fixed",
    "marseille": "marseille_fixed",
    "cleaned_masuta": "cleaned_masuta",
    "masuta": "cleaned_masuta",
    "organ_hematolymphoid": "organ_hematolymphoid",
    "hematolymphoid": "organ_hematolymphoid",
    "organ_urologic": "organ_urologic",
    "urologic": "organ_urologic",
    "organ_gynecologic": "organ_gynecologic",
    "gynecologic": "organ_gynecologic",
    "original": "original",
}

CONDITION_ORDER = (
    "greedy-input",
    "greedy-size",
    "greedy-degree",
    "dsatur",
    "proposed_gamma0",
    "proposed_gamma025",
    "proposed_gamma10",
)

CONDITION_STYLES = {
    "greedy-input": {
        "label": "First-fit (input)",
        "color": "#64748b",
        "mfc": "none",
        "mec": "#475569",
        "marker": "o",
        "ls": ":",
        "ms": 5.8,
        "mew": 1.4,
        "offset": -0.27,
    },
    "greedy-size": {
        "label": "First-fit (size)",
        "color": "#475569",
        "mfc": "none",
        "mec": "#334155",
        "marker": "s",
        "ls": "--",
        "ms": 5.5,
        "mew": 1.4,
        "offset": -0.18,
    },
    "greedy-degree": {
        "label": "First-fit (degree)",
        "color": "#0f172a",
        "mfc": "none",
        "mec": "#0f172a",
        "marker": "^",
        "ls": "-.",
        "ms": 5.8,
        "mew": 1.4,
        "offset": -0.09,
    },
    "dsatur": {
        "label": "DSatur",
        "color": "#E69F00",
        "mfc": "#E69F00",
        "mec": "#7c2d12",
        "marker": "D",
        "ls": "-",
        "ms": 5.5,
        "mew": 0.9,
        "offset": 0.0,
    },
    "proposed_gamma0": {
        "label": "Proposed (γ=0)",
        "color": "#0072B2",
        "mfc": "#0072B2",
        "mec": "#ffffff",
        "marker": "o",
        "ls": "-",
        "ms": 6.6,
        "mew": 0.85,
        "offset": 0.09,
    },
    "proposed_gamma025": {
        "label": "Proposed (γ=0.25)",
        "color": "#009E73",
        "mfc": "#009E73",
        "mec": "#ffffff",
        "marker": "P",
        "ls": "-",
        "ms": 7.0,
        "mew": 0.85,
        "offset": 0.18,
    },
    "proposed_gamma10": {
        "label": "Proposed (γ=1.0)",
        "color": "#D55E00",
        "mfc": "#D55E00",
        "mec": "#ffffff",
        "marker": "X",
        "ls": "-",
        "ms": 6.8,
        "mew": 0.85,
        "offset": 0.27,
    },
}

DATASET_PALETTE = {
    "dblp_tvcg": ("#0072B2", "o", "-"),
    "dblp_tpami": ("#56B4E9", "s", "--"),
    "marseille_fixed": ("#009E73", "^", "-"),
    "cleaned_masuta": ("#D55E00", "D", "-"),
    "organ_hematolymphoid": ("#CC79A7", "v", "-."),
    "organ_urologic": ("#E69F00", "P", ":"),
    "organ_gynecologic": ("#6A3D9A", "X", "--"),
    "original": ("#64748b", "h", ":"),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def display_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return str(resolved.relative_to(REPO_ROOT.resolve())).replace("\\", "/")
    except ValueError:
        return str(resolved).replace("\\", "/")


def canonical_dataset(name: str) -> str:
    stem = Path(str(name)).stem.lower().strip()
    return DATASET_ALIASES.get(stem, stem)


def canonical_condition(name: str) -> str:
    raw = str(name).strip()
    low = raw.lower().replace(" ", "_")
    mapping = {
        "greedy-input": "greedy-input",
        "greedy_input": "greedy-input",
        "first-fit": "greedy-input",
        "greedy-size": "greedy-size",
        "greedy_size": "greedy-size",
        "greedy-degree": "greedy-degree",
        "greedy_degree": "greedy-degree",
        "dsatur": "dsatur",
        "proposed_gamma0": "proposed_gamma0",
        "proposed_gamma0.0": "proposed_gamma0",
        "proposed-gamma0": "proposed_gamma0",
        "gamma0": "proposed_gamma0",
        "gamma_0": "proposed_gamma0",
        "proposed_gamma025": "proposed_gamma025",
        "proposed_gamma0.25": "proposed_gamma025",
        "proposed-gamma025": "proposed_gamma025",
        "gamma025": "proposed_gamma025",
        "gamma_0.25": "proposed_gamma025",
        "proposed_gamma10": "proposed_gamma10",
        "proposed_gamma1.0": "proposed_gamma10",
        "proposed-gamma10": "proposed_gamma10",
        "gamma10": "proposed_gamma10",
        "gamma_1.0": "proposed_gamma10",
    }
    return mapping.get(low, raw)


def _pick(d: dict[str, Any], *keys: str, default: Any = None) -> Any:
    for k in keys:
        if k in d and d[k] is not None:
            return d[k]
    return default


def _parse_projections(row: dict[str, Any], metrics: dict[str, Any] | None = None) -> dict[int, dict[str, float]]:
    out: dict[int, dict[str, float]] = {}
    sources = [row] + ([metrics] if isinstance(metrics, dict) else [])
    for src in sources:
        raw = _pick(src, "projections", "projection")
        if isinstance(raw, list):
            for entry in raw:
                if not isinstance(entry, dict):
                    continue
                deg = _pick(entry, "elevation_degrees", "elevation", "angle")
                if deg is not None:
                    out[int(round(float(deg)))] = _extract_proj_fields(entry)
        elif isinstance(raw, dict):
            if "elevation_degrees" in raw:
                deg = int(round(float(raw["elevation_degrees"])))
                out[deg] = _extract_proj_fields(raw)
            else:
                for k, v in raw.items():
                    if isinstance(v, dict):
                        digits = "".join(ch for ch in str(k) if ch.isdigit())
                        if digits:
                            out[int(digits)] = _extract_proj_fields(v)
        for deg in (35, 75, 90):
            for flat_key in (f"projection_{deg}deg", f"projection_{deg}", f"proj_{deg}"):
                if isinstance(src.get(flat_key), dict):
                    out[deg] = _extract_proj_fields(src[flat_key])
    return out


def _extract_proj_fields(entry: dict[str, Any]) -> dict[str, float]:
    res: dict[str, float] = {}
    ov = _pick(entry, "overdraw_pixel_count", "overdraw_pixels", "overdraw")
    if ov is not None:
        res["overdraw_pixel_count"] = float(ov)
    cr = _pick(
        entry,
        "projected_crossing_pairs",
        "projected_crossings",
        "projected_overlap_pairs",
        "crossing_count",
        "projected_pair_count",
    )
    if cr is not None:
        res["projected_crossings"] = float(cr)
    pl = _pick(entry, "projected_pillar_length_px", "projected_pillar_length", "pillar_px")
    if pl is not None:
        res["projected_pillar_length_px"] = float(pl)
    return res


def _resolve_layout_path(summary_dir: Path, row: dict[str, Any], raw_input: str, raw_cond: str, seed: int | None) -> Path | None:
    search_roots = (summary_dir, *summary_dir.parents, REPO_ROOT)
    explicit = _pick(row, "layout_path", "output_path", "layout")
    if isinstance(explicit, str) and explicit:
        exp_p = Path(explicit)
        if exp_p.is_file():
            return exp_p
        for root in search_roots:
            cand = root / exp_p
            if cand.is_file():
                return cand
    case_dir = row.get("case_directory")
    if isinstance(case_dir, str) and case_dir:
        cd_p = Path(case_dir)
        if (cd_p / "layout.json").is_file():
            return cd_p / "layout.json"
        for root in search_roots:
            cand = root / cd_p / "layout.json"
            if cand.is_file():
                return cand
    cases_dir = summary_dir / "cases"
    if not cases_dir.is_dir():
        return None
    input_candidates = list(dict.fromkeys([raw_input, Path(raw_input).stem, canonical_dataset(raw_input)]))
    cond_candidates = list(dict.fromkeys([raw_cond, canonical_condition(raw_cond)]))
    seed_candidates = (
        [f"seed-{seed}", f"seed_{seed}", str(seed)]
        if seed is not None
        else ["deterministic", "det", "seed-0", "seed-None"]
    )
    for inp in input_candidates:
        for cond in cond_candidates:
            for stag in seed_candidates:
                cand = cases_dir / inp / cond / stag / "layout.json"
                if cand.is_file():
                    return cand
    return None


def load_summary(summary_path: Path) -> dict[str, Any]:
    """Load and normalize benchmark summary.json into canonical records."""
    raw = json.loads(summary_path.read_text(encoding="utf-8-sig"))
    summary_dir = summary_path.resolve().parent

    raw_rows: list[dict[str, Any]] = []
    if isinstance(raw, dict):
        for list_key in ("cases", "records", "results"):
            if isinstance(raw.get(list_key), list):
                raw_rows = raw[list_key]
                break
        if not raw_rows and isinstance(raw.get("datasets"), dict):
            for ds_name, cond_map in raw["datasets"].items():
                if isinstance(cond_map, dict):
                    for cond_name, entry in cond_map.items():
                        if isinstance(entry, list):
                            for item in entry:
                                raw_rows.append({"input": ds_name, "condition": cond_name, **item})
                        elif isinstance(entry, dict):
                            raw_rows.append({"input": ds_name, "condition": cond_name, **entry})
    elif isinstance(raw, list):
        raw_rows = raw

    if not raw_rows:
        raise ValueError(f"No case records found in {summary_path}")

    records: list[dict[str, Any]] = []
    skipped = 0
    for row in raw_rows:
        status = str(row.get("status", "verified")).lower()
        if status not in ("verified", "ok", "completed", "success"):
            skipped += 1
            continue
        raw_input = _pick(row, "input", "dataset", "input_name", default="")
        raw_cond = _pick(row, "condition", "method", "name", default="")
        if not raw_input or not raw_cond:
            continue
        ds = canonical_dataset(raw_input)
        cond = canonical_condition(raw_cond)
        seed = row.get("seed")
        if seed is not None:
            seed = int(seed)
        metrics = dict(row.get("metrics") or {})
        k_val = _pick(metrics, "used_layer_count", "layer_count", "K", default=_pick(row, "used_layer_count", "K"))
        b_val = _pick(metrics, "pillar_length", "B", default=_pick(row, "pillar_length", "B"))
        f_val = _pick(metrics, "l2_scaled_qp", "F_scaled", default=_pick(row, "l2_scaled_qp", "F_scaled"))
        p_val = _pick(
            metrics,
            "pillar_penetration_count",
            "penetration_count",
            "P_z",
            "P(z)",
            default=_pick(row, "pillar_penetration_count", "penetration_count", "P_z", "P(z)"),
        )
        wall = _pick(
            row,
            "wall_seconds",
            "solver_wall_seconds",
            "elapsed_seconds",
            default=_pick(metrics, "wall_seconds", "elapsed_seconds"),
        )
        if k_val is None or b_val is None:
            skipped += 1
            continue
        records.append({
            "dataset": ds,
            "raw_input": str(raw_input),
            "condition": cond,
            "raw_condition": str(raw_cond),
            "seed": seed,
            "K": int(k_val),
            "B": float(b_val),
            "F_scaled": float(f_val) if f_val is not None else None,
            "P_z": float(p_val) if p_val is not None else 0.0,
            "has_p_z": p_val is not None,
            "top5_hub_span": _pick(metrics, "top5_constrained_hub_mean_span", default=row.get("top5_constrained_hub_mean_span")),
            "worst_span": _pick(metrics, "worst_vertex_span", default=row.get("worst_vertex_span")),
            "wall_seconds": max(float(wall), 1e-4) if wall is not None else None,
            "overlap_violations": int(_pick(metrics, "overlap_violation_count", default=row.get("overlap_violation_count", 0))),
            "projections": _parse_projections(row, metrics),
            "layout_path": _resolve_layout_path(summary_dir, row, str(raw_input), str(raw_cond), seed),
        })

    if not records:
        raise ValueError(f"No valid verified records extracted from {summary_path}")

    datasets_present = [d for d in DATASET_ORDER if any(r["dataset"] == d for r in records)]
    for r in records:
        if r["dataset"] not in datasets_present:
            datasets_present.append(r["dataset"])

    dataset_profiles = {}
    for prof_key in ("input_profiles", "datasets", "inputs"):
        if isinstance(raw, dict) and isinstance(raw.get(prof_key), dict):
            for k, v in raw[prof_key].items():
                if isinstance(v, dict):
                    dataset_profiles[canonical_dataset(k)] = v

    return {
        "records": records,
        "datasets": datasets_present,
        "dataset_profiles": dataset_profiles,
        "skipped_count": skipped,
        "meta": raw if isinstance(raw, dict) else {},
    }


def group_by_ds_cond(records: list[dict[str, Any]]) -> dict[tuple[str, str], list[dict[str, Any]]]:
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in records:
        grouped[(r["dataset"], r["condition"])].append(r)
    return grouped


def best_first_fit_record(grouped: dict[tuple[str, str], list[dict[str, Any]]], dataset: str) -> dict[str, Any] | None:
    """Select best first-fit across (greedy-input, greedy-size, greedy-degree): min K, then min B."""
    cands = []
    for cond in ("greedy-input", "greedy-size", "greedy-degree"):
        rows = grouped.get((dataset, cond))
        if rows:
            cands.append(rows[0])
    if not cands:
        return None
    return min(cands, key=lambda r: (r["K"], r["B"]))


def best_first_fit_with_projection(
    grouped: dict[tuple[str, str], list[dict[str, Any]]],
    dataset: str,
    elevation: int,
    metric_key: str,
) -> dict[str, Any] | None:
    """Select best first-fit record that actually carries the requested elevation metric."""
    cands = []
    for cond in ("greedy-input", "greedy-size", "greedy-degree"):
        for r in grouped.get((dataset, cond), ()):
            if metric_key in r["projections"].get(elevation, {}):
                cands.append(r)
    if not cands:
        return None
    return min(cands, key=lambda r: (r["K"], r["B"]))


def _safe_count(prof: dict[str, Any], *keys: str) -> int | None:
    for k in keys:
        val = prof.get(k)
        if isinstance(val, bool):
            continue
        if isinstance(val, int):
            return val
        if isinstance(val, list):
            return len(val)
    return None


def _stat_summary(rows: list[dict[str, Any]], key: str) -> tuple[float, float, float] | None:
    vals = [float(r[key]) for r in rows if r.get(key) is not None]
    if not vals:
        return None
    return float(median(vals)), min(vals), max(vals)


def style_axes_clean(ax, *, grid_axis: str = "x"):
    ax.set_facecolor(BG_COLOR)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#cbd5e1")
    ax.spines["bottom"].set_color("#cbd5e1")
    ax.set_axisbelow(True)
    if grid_axis in ("x", "both"):
        ax.grid(axis="x", color="#e2e8f0", linewidth=0.7, linestyle="-")
    if grid_axis in ("y", "both"):
        ax.grid(axis="y", color="#e2e8f0", linewidth=0.7, linestyle="-")
    ax.tick_params(colors="#334155", labelsize=8.6)


def _plot_horizontal_stat(ax, yy: float, stats: tuple[float, float, float] | None, st: dict[str, Any], *, scale: float = 1.0, shift: float = 0.0) -> None:
    if not stats:
        return
    med, lo, hi = stats
    ax.plot([lo * scale - shift, hi * scale - shift], [yy, yy], color=st["color"], lw=1.4, alpha=0.65, zorder=2)
    ax.plot(
        med * scale - shift, yy, marker=st["marker"], markersize=st["ms"],
        markerfacecolor=st["mfc"], markeredgecolor=st["mec"], markeredgewidth=st["mew"],
        linestyle="none", zorder=3,
    )


def render_fig2_benchmark(data: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    """Fig. 2: K overhead, B (% of best FF), P(z), and wall runtime across all datasets."""
    datasets = data["datasets"]
    grouped = group_by_ds_cond(data["records"])
    n_ds = len(datasets)

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titleweight": "bold"})
    fig_h = max(7.4, 2.5 + 0.92 * n_ds)
    fig = plt.figure(figsize=(15.4, fig_h), dpi=300, facecolor=BG_COLOR)
    gs = GridSpec(
        2, 2, figure=fig,
        hspace=0.30, wspace=0.14,
        left=0.165, right=0.975, top=0.805, bottom=0.075,
    )
    ax_k = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_p = fig.add_subplot(gs[1, 0])
    ax_t = fig.add_subplot(gs[1, 1])

    y_positions = list(range(n_ds))[::-1]
    ds_to_y = {ds: y for ds, y in zip(datasets, y_positions)}

    # Prepare y-axis labels with group & DSatur K reference
    y_labels = []
    for ds in datasets:
        meta = DATASET_META.get(ds, {"label": ds, "group": "Dataset"})
        ds_row = grouped.get((ds, "dsatur"), [None])[0]
        k_ds_str = f"K_DS={ds_row['K']}" if ds_row else ""
        prof = data["dataset_profiles"].get(ds, {})
        v_cnt = _safe_count(prof, "vertex_count", "nodes")
        e_cnt = _safe_count(prof, "hyperedge_count", "hyperedges")
        sub = f"{v_cnt}V/{e_cnt}E, {k_ds_str}" if (v_cnt and e_cnt and k_ds_str) else k_ds_str
        y_labels.append(f"[{meta['group']}]\n{meta['label']}" + (f"\n({sub})" if sub else ""))

    for ax in (ax_k, ax_b, ax_p, ax_t):
        style_axes_clean(ax, grid_axis="x")
        ax.set_ylim(-0.55, n_ds - 0.45)
        ax.set_yticks(y_positions)
        for idx, y in enumerate(y_positions):
            if idx % 2 == 1:
                ax.axhspan(y - 0.5, y + 0.5, color="#f8fafc", zorder=0)
            if idx < n_ds - 1:
                g_cur = DATASET_META.get(datasets[idx], {}).get("group")
                g_nxt = DATASET_META.get(datasets[idx + 1], {}).get("group")
                sep_col = "#94a3b8" if g_cur != g_nxt else "#e2e8f0"
                sep_lw = 0.9 if g_cur != g_nxt else 0.55
                ax.axhline(y - 0.5, color=sep_col, linewidth=sep_lw, zorder=0.5)

    ax_k.set_yticklabels(y_labels, fontsize=8.0, color="#0f172a")
    ax_p.set_yticklabels(y_labels, fontsize=8.0, color="#0f172a")
    ax_b.set_yticklabels([])
    ax_t.set_yticklabels([])

    summary_rows = []
    for ds in datasets:
        y0 = ds_to_y[ds]
        ds_row = grouped.get((ds, "dsatur"), [None])[0]
        k_ds = ds_row["K"] if ds_row else min(r["K"] for r in data["records"] if r["dataset"] == ds)
        ff_best = best_first_fit_record(grouped, ds)
        b_ref = ff_best["B"] if ff_best and ff_best["B"] > 0 else 1.0

        ds_summary: dict[str, Any] = {"dataset": ds, "k_dsatur": k_ds, "best_ff_B": b_ref}
        for cond in CONDITION_ORDER:
            rows = grouped.get((ds, cond), [])
            if not rows:
                continue
            st = CONDITION_STYLES[cond]
            yy = y0 + st["offset"]

            k_stats = _stat_summary(rows, "K")
            b_stats = _stat_summary(rows, "B")
            p_stats = _stat_summary(rows, "P_z")
            t_stats = _stat_summary(rows, "wall_seconds")

            _plot_horizontal_stat(ax_k, yy, k_stats, st, shift=float(k_ds))
            _plot_horizontal_stat(ax_b, yy, b_stats, st, scale=100.0 / b_ref)
            _plot_horizontal_stat(ax_p, yy, p_stats, st)
            _plot_horizontal_stat(ax_t, yy, t_stats, st)

            ds_summary[cond] = {
                "K_median": k_stats[0] if k_stats else None,
                "B_median": b_stats[0] if b_stats else None,
                "P_z_median": p_stats[0] if p_stats else None,
                "wall_median": t_stats[0] if t_stats else None,
            }
        summary_rows.append(ds_summary)

    ax_k.axvline(0, color="#64748b", ls="--", lw=1.1, zorder=1)
    ax_k.set_xlabel("Layer overhead vs DSatur (K − K_DSatur)", fontsize=9.0, fontweight="bold")
    ax_k.set_title("(a) Layer Count Overhead (ΔK)", loc="left", fontsize=10.2, color="#0f172a", pad=6)
    k_xlim = ax_k.get_xlim()
    ax_k.set_xlim(min(-0.6, k_xlim[0] - 0.3), max(1.2, k_xlim[1] + 0.4))

    ax_b.axvline(100.0, color="#64748b", ls="--", lw=1.1, zorder=1)
    ax_b.set_xlabel("Total pillar length B (% of best first-fit)", fontsize=9.0, fontweight="bold")
    ax_b.set_title("(b) Total Pillar Length B (normalized)", loc="left", fontsize=10.2, color="#0f172a", pad=6)
    b_xlim = ax_b.get_xlim()
    ax_b.set_xlim(max(0.0, b_xlim[0] - 5.0), max(108.0, b_xlim[1] + 5.0))

    ax_p.set_xscale("symlog", linthresh=5.0, linscale=0.65)
    p_max = max((r["P_z"] for r in data["records"]), default=10.0)
    p_ticks = [t for t in (0, 2, 5, 10, 25, 100, 300, 1000, 3000, 10000) if t <= max(p_max * 1.4, 10)]
    ax_p.set_xticks(p_ticks)
    ax_p.get_xaxis().set_major_formatter(ScalarFormatter())
    ax_p.xaxis.set_minor_formatter(NullFormatter())
    ax_p.set_xlim(-0.5, max(p_max * 1.35, 12.0))
    ax_p.set_xlabel("3D non-member pillar penetration P(z) [symlog scale]", fontsize=9.0, fontweight="bold")
    ax_p.set_title("(c) 3D Pillar Penetration Count P(z)", loc="left", fontsize=10.2, color="#0f172a", pad=6)

    ax_t.set_xscale("log")
    t_vals = [r["wall_seconds"] for r in data["records"] if r["wall_seconds"] is not None]
    t_min = min(t_vals, default=1e-3)
    t_max = max(t_vals, default=10.0)
    ax_t.set_xlim(min(5e-4, t_min * 0.6), max(60.0, t_max * 1.4))
    wall_budget = (
        data["meta"].get("case_budget_seconds")
        or data["meta"].get("default_case_budget_seconds")
        or data["meta"].get("wall_budget")
        or max((float(r["wall_budget_seconds"]) for r in data["meta"].get("cases", []) if isinstance(r, dict) and r.get("wall_budget_seconds")), default=None)
    )
    if wall_budget:
        ax_t.axvline(float(wall_budget), color="#be123c", ls=":", lw=1.1, zorder=1)
    ax_t.set_xlabel("Wall-clock runtime (s, log10 scale)", fontsize=9.0, fontweight="bold")
    ax_t.set_title("(d) Wall-Clock Execution Time", loc="left", fontsize=10.2, color="#0f172a", pad=6)

    handles = [
        Line2D(
            [0], [0],
            color=CONDITION_STYLES[c]["color"],
            marker=CONDITION_STYLES[c]["marker"],
            markerfacecolor=CONDITION_STYLES[c]["mfc"],
            markeredgecolor=CONDITION_STYLES[c]["mec"],
            markeredgewidth=CONDITION_STYLES[c]["mew"],
            markersize=CONDITION_STYLES[c]["ms"],
            lw=1.4,
            label=CONDITION_STYLES[c]["label"],
        )
        for c in CONDITION_ORDER
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.55, 0.916),
        ncol=4,
        frameon=True,
        facecolor="#f8fafc",
        edgecolor="#cbd5e1",
        fontsize=8.1,
        columnspacing=1.2,
        handlelength=1.6,
    )

    fig.suptitle(
        "Comprehensive Layer-Assignment Benchmark Across Public, Cleaned Pathology, and Organ Subgraphs",
        x=0.5, y=0.976, fontsize=12.4, fontweight="bold", color="#0f172a",
    )
    fig.text(
        0.5, 0.944,
        "Comparison of First-fit (3 deterministic orders), DSatur, and Proposed SA (γ ∈ {0, 0.25, 1.0}; median and min–max whiskers across seeds).",
        ha="center", va="top", fontsize=9.1, color="#475569",
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "fig2_benchmark_comparison.png"
    pdf_path = out_dir / "fig2_benchmark_comparison.pdf"
    fig.savefig(png_path, dpi=300, facecolor=BG_COLOR)
    fig.savefig(pdf_path, facecolor=BG_COLOR, metadata={"Title": "Fig 2 Benchmark Comparison"})
    plt.close(fig)
    return {
        "png": display_path(png_path),
        "png_sha256": sha256_file(png_path),
        "pdf": display_path(pdf_path),
        "pdf_sha256": sha256_file(pdf_path),
        "datasets": summary_rows,
    }


def _plot_elevation_panel(
    ax,
    proj_datasets: list[str],
    grouped: dict[tuple[str, str], list[dict[str, Any]]],
    metric_key: str,
    elevations: tuple[int, ...],
    cond_styles: tuple[tuple[str, str, str], ...],
    *,
    relative_pct: bool,
    ylabel: str,
    title: str,
    empty_msg: str,
    ls_handles: list[Line2D],
) -> None:
    ax.axhline(0.0, color="#64748b", ls="--", lw=1.0, zorder=1)
    has_data = False
    for ds in proj_datasets:
        col, mk, _ = DATASET_PALETTE.get(ds, ("#0072B2", "o", "-"))
        for cond, cond_ls, _ in cond_styles:
            rows = [r for r in grouped.get((ds, cond), []) if r["projections"]]
            if not rows:
                continue
            xs, ys = [], []
            for el in elevations:
                ff_ref = best_first_fit_with_projection(grouped, ds, el, metric_key)
                if not ff_ref:
                    continue
                ff_val = ff_ref["projections"][el][metric_key]
                vals = [r["projections"][el][metric_key] for r in rows if el in r["projections"] and metric_key in r["projections"][el]]
                if vals and ff_val is not None:
                    if relative_pct:
                        if ff_val <= 0:
                            continue
                        ys.append(100.0 * (median(vals) - ff_val) / ff_val)
                    else:
                        ys.append(median(vals) - ff_val)
                    xs.append(el)
            if xs:
                has_data = True
                ax.plot(xs, ys, marker=mk, ls=cond_ls, color=col, lw=1.6, markersize=5.8, alpha=0.88)

    ax.set_xticks(elevations)
    ax.set_xticklabels([f"{el}°" if el != 90 else "90° (top-down)" for el in elevations])
    ax.set_xlabel("Camera elevation angle", fontsize=9.0, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=9.0, fontweight="bold")
    ax.set_title(title, loc="left", fontsize=10.2, color="#0f172a", pad=6)
    if has_data:
        ax.legend(handles=ls_handles, loc="lower right", fontsize=8.0, frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Line style (γ)", title_fontsize=7.8)
    else:
        ax.text(0.5, 0.5, empty_msg, transform=ax.transAxes, ha="center", va="center", color="#64748b", fontsize=9)


def render_fig3_pareto_and_projections(data: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    """Fig. 3: gamma Pareto trade-off (B vs P(z)) & 35/75/90 deg projection comparison."""
    datasets = data["datasets"]
    grouped = group_by_ds_cond(data["records"])
    gammas = ("proposed_gamma0", "proposed_gamma025", "proposed_gamma10")
    gamma_markers = {"proposed_gamma0": ("o", "γ = 0"), "proposed_gamma025": ("P", "γ = 0.25"), "proposed_gamma10": ("X", "γ = 1.0")}

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titleweight": "bold"})
    fig = plt.figure(figsize=(14.8, 10.0), dpi=300, facecolor=BG_COLOR)
    gs = GridSpec(2, 2, figure=fig, hspace=0.33, wspace=0.25, left=0.075, right=0.975, top=0.790, bottom=0.075)
    ax_traj = fig.add_subplot(gs[0, 0])
    ax_norm = fig.add_subplot(gs[0, 1])
    ax_ov = fig.add_subplot(gs[1, 0])
    ax_cr = fig.add_subplot(gs[1, 1])

    for ax in (ax_traj, ax_norm, ax_ov, ax_cr):
        style_axes_clean(ax, grid_axis="both")

    # Shared dataset legend handles
    ds_handles = []
    for ds in datasets:
        col, mk, _ = DATASET_PALETTE.get(ds, ("#0072B2", "o", "-"))
        lbl = DATASET_META.get(ds, {}).get("label", ds)
        ds_handles.append(Line2D([0], [0], color=col, marker=mk, markersize=6.0, lw=1.8, label=lbl))

    # Panel (a): Trade-off trajectory relative to gamma=0 (100%, 100%)
    ax_traj.axhline(100.0, color="#94a3b8", ls="--", lw=0.95, zorder=1)
    ax_traj.axvline(100.0, color="#94a3b8", ls="--", lw=0.95, zorder=1)
    traj_records = []
    for ds in datasets:
        g0 = _stat_summary(grouped.get((ds, "proposed_gamma0"), []), "B")
        p0 = _stat_summary(grouped.get((ds, "proposed_gamma0"), []), "P_z")
        if not g0 or not p0 or g0[0] <= 0 or p0[0] <= 0:
            continue
        col, _, ls = DATASET_PALETTE.get(ds, ("#0072B2", "o", "-"))
        xs, ys = [], []
        for cond in gammas:
            bs = _stat_summary(grouped.get((ds, cond), []), "B")
            ps = _stat_summary(grouped.get((ds, cond), []), "P_z")
            if bs and ps:
                xs.append(100.0 * bs[0] / g0[0])
                ys.append(100.0 * ps[0] / p0[0])
                mk, _ = gamma_markers[cond]
                ax_traj.plot(
                    xs[-1], ys[-1], marker=mk, markersize=6.8, color=col,
                    markeredgecolor="#ffffff", markeredgewidth=0.75, zorder=4,
                )
        if len(xs) >= 2:
            ax_traj.plot(xs, ys, color=col, ls="-", lw=1.7, alpha=0.88, zorder=3)
            traj_records.append({"dataset": ds, "b_rel_pct": xs, "p_rel_pct": ys})

    gamma_handles = [
        Line2D([0], [0], color="#334155", marker=mk, markersize=6.5, lw=0, label=lbl)
        for mk, lbl in gamma_markers.values()
    ]
    ax_traj.legend(handles=gamma_handles, loc="lower left", fontsize=8.0, frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", title="Penalty γ", title_fontsize=8.0)
    ax_traj.set_xlabel("Relative pillar length B (% of γ = 0)", fontsize=9.0, fontweight="bold")
    ax_traj.set_ylabel("Relative penetration P(z) (% of γ = 0)", fontsize=9.0, fontweight="bold")
    ax_traj.set_title("(a) γ Trade-off Trajectory (γ: 0 → 0.25 → 1.0)", loc="left", fontsize=10.2, color="#0f172a", pad=6)

    # Panel (b): Normalized vs Best First-fit (100%, 100%)
    ax_norm.axhline(100.0, color="#94a3b8", ls="--", lw=0.95, zorder=1)
    ax_norm.axvline(100.0, color="#94a3b8", ls="--", lw=0.95, zorder=1)
    ax_norm.add_patch(Rectangle((0.0, 0.0), 100.0, 100.0, facecolor="#ecfdf5", edgecolor="none", alpha=0.50, zorder=0))
    ax_norm.scatter([100.0], [100.0], marker="*", s=130, color="#475569", edgecolor="#ffffff", zorder=5)
    norm_xs, norm_ys = [100.0], [100.0]
    for ds in datasets:
        ff_best = best_first_fit_record(grouped, ds)
        if not ff_best or ff_best["B"] <= 0 or ff_best["P_z"] <= 0:
            continue
        col, _, _ = DATASET_PALETTE.get(ds, ("#0072B2", "o", "-"))
        ds_row = grouped.get((ds, "dsatur"), [None])[0]
        if ds_row:
            dx = 100.0 * ds_row["B"] / ff_best["B"]
            dy = 100.0 * ds_row["P_z"] / ff_best["P_z"]
            norm_xs.append(dx)
            norm_ys.append(dy)
            ax_norm.scatter([dx], [dy], marker="D", s=34, color="#E69F00", edgecolor="#7c2d12", linewidths=0.7, zorder=3)
        for cond in gammas:
            rows = grouped.get((ds, cond), [])
            if not rows:
                continue
            mk, _ = gamma_markers[cond]
            for r in rows:
                sx = 100.0 * r["B"] / ff_best["B"]
                sy = 100.0 * r["P_z"] / ff_best["P_z"]
                norm_xs.append(sx)
                norm_ys.append(sy)
                ax_norm.scatter([sx], [sy], marker=mk, s=18, color=col, alpha=0.28, linewidths=0, zorder=2)
            bx = 100.0 * median([r["B"] for r in rows]) / ff_best["B"]
            py = 100.0 * median([r["P_z"] for r in rows]) / ff_best["P_z"]
            ax_norm.scatter([bx], [py], marker=mk, s=56, color=col, edgecolor="#ffffff", linewidths=0.8, zorder=4)
    ax_norm.set_xlim(0.0, max(108.0, max(norm_xs) * 1.08))
    ax_norm.set_ylim(0.0, max(110.0, max(norm_ys) * 1.08))
    b_leg = [
        Line2D([0], [0], marker="*", color="#475569", markersize=8.5, lw=0, label="Best First-fit (100%, 100%)"),
        Line2D([0], [0], marker="D", color="#E69F00", markeredgecolor="#7c2d12", markersize=5.8, lw=0, label="DSatur"),
        *gamma_handles,
    ]
    ax_norm.legend(handles=b_leg, loc="upper left", fontsize=7.6, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")
    ax_norm.set_xlabel("Pillar length B (% of Best First-fit)", fontsize=9.0, fontweight="bold")
    ax_norm.set_ylabel("3D Penetration P(z) (% of Best First-fit)", fontsize=9.0, fontweight="bold")
    ax_norm.set_title("(b) Joint Pareto Dominance vs Best First-fit", loc="left", fontsize=10.2, color="#0f172a", pad=6)

    # Panels (c) & (d): 35° / 75° / 90° Orthographic View Elevation Metrics
    elevations = (35, 75, 90)
    proj_datasets = [
        ds for ds in datasets
        if any(len(r["projections"]) > 0 for r in data["records"] if r["dataset"] == ds)
    ]
    cond_styles_3d = (("proposed_gamma0", "--", "γ = 0"), ("proposed_gamma025", "-", "γ = 0.25"), ("proposed_gamma10", ":", "γ = 1.0"))
    ls_handles = [Line2D([0], [0], color="#334155", ls=cls, lw=1.8, label=clbl) for _, cls, clbl in cond_styles_3d]

    _plot_elevation_panel(
        ax_ov, proj_datasets, grouped, "overdraw_pixel_count", elevations, cond_styles_3d,
        relative_pct=True,
        ylabel="Overdraw pixel change vs Best FF (%)",
        title="(c) Elevation Sensitivity: Overdraw Pixels (35°/75°/90°)",
        empty_msg="No 35°/75°/90° overdraw metrics in summary.json",
        ls_handles=ls_handles,
    )

    has_crossings = any(
        "projected_crossings" in proj
        for r in data["records"]
        for proj in r["projections"].values()
    )
    if has_crossings:
        _plot_elevation_panel(
            ax_cr, proj_datasets, grouped, "projected_crossings", elevations, cond_styles_3d,
            relative_pct=False,
            ylabel="Projected crossings Δ vs Best FF",
            title="(d) Elevation Sensitivity: Projected Crossings (35°/75°/90°)",
            empty_msg="No 35°/75°/90° projected crossings in summary.json",
            ls_handles=ls_handles,
        )
    else:
        _plot_elevation_panel(
            ax_cr, proj_datasets, grouped, "projected_pillar_length_px", elevations, cond_styles_3d,
            relative_pct=True,
            ylabel="Projected pillar length Δ vs Best FF (%)",
            title="(d) Elevation Sensitivity: Projected Pillar Length (35°/75°/90°)",
            empty_msg="No 35°/75°/90° projection metrics in summary.json",
            ls_handles=ls_handles,
        )

    if ds_handles:
        fig.legend(
            handles=ds_handles, loc="upper center", bbox_to_anchor=(0.52, 0.912),
            ncol=min(4, len(ds_handles)), frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1",
            fontsize=8.0, columnspacing=1.2, handlelength=1.6,
        )

    fig.suptitle(
        "Pillar-Penetration Trade-off (γ Sensitivity) and Orthographic View-Angle Analysis",
        x=0.5, y=0.974, fontsize=12.4, fontweight="bold", color="#0f172a",
    )
    fig.text(
        0.5, 0.942,
        "Top: γ = 0 → 0.25 → 1.0 Pareto curves showing penetration reduction vs pillar length B. Bottom: 35° / 75° / 90° camera projections (90° is Z-invariant).",
        ha="center", va="top", fontsize=9.1, color="#475569",
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "fig3_penetration_pareto.png"
    pdf_path = out_dir / "fig3_penetration_pareto.pdf"
    fig.savefig(png_path, dpi=300, facecolor=BG_COLOR)
    fig.savefig(pdf_path, facecolor=BG_COLOR, metadata={"Title": "Fig 3 Penetration Pareto and Projections"})
    plt.close(fig)
    return {
        "png": display_path(png_path),
        "png_sha256": sha256_file(png_path),
        "pdf": display_path(pdf_path),
        "pdf_sha256": sha256_file(pdf_path),
        "trajectories": traj_records,
    }


def _draw_planar_components(ax, payload: dict, *, aspect_mode: str = "equal", show_inset: bool = False):
    """Draw planar 2D layout colored by edge/component for Marseille repair gallery."""
    ax.set_facecolor(STAGE_BG)
    nodes_by_id = {n["id"]: n for n in payload["nodes"]}
    edges = payload["hyperedges"]
    segs = []
    for idx, e in enumerate(edges):
        pts = edge_ring_coords(nodes_by_id, e)
        col = OKABE_ITO[idx % len(OKABE_ITO)]
        if len(pts) >= 3:
            ax.add_patch(MplPolygon(pts, closed=True, facecolor=col, edgecolor="none", alpha=0.14, zorder=2))
            ax.add_patch(MplPolygon(pts, closed=True, facecolor="none", edgecolor=col, alpha=0.80, linewidth=0.9, zorder=3))
        elif len(pts) == 2:
            segs.append([pts[0], pts[1]])
    if segs:
        ax.add_collection(LineCollection(segs, colors=SLATE_LINE, linewidths=0.85, alpha=0.75, zorder=3))
    xs = [float(n["x"]) for n in nodes_by_id.values()]
    ys = [float(n["y"]) for n in nodes_by_id.values()]
    ax.scatter(xs, ys, s=5.5, c="#1e293b", alpha=0.75, linewidths=0, zorder=4)

    x_min, x_max = min(xs), max(xs)
    y_min, y_max = min(ys), max(ys)
    x_span = max(x_max - x_min, 1e-6)
    y_span = max(y_max - y_min, 1e-6)
    ax.set_xlim(x_min - x_span * 0.04, x_max + x_span * 0.04)
    if aspect_mode == "equal":
        ax.set_ylim(y_min - y_span * 0.08, y_max + y_span * 0.08)
        ax.set_aspect("equal", adjustable="box")
    else:
        ax.set_ylim(y_min - y_span * 0.35, y_max + y_span * 0.35)
        ax.set_aspect("auto")

    if show_inset:
        c0_x = [x for x in xs if x < 50.0]
        c0_y = [ys[i] for i, x in enumerate(xs) if x < 50.0]
        if c0_x and c0_y:
            inset = ax.inset_axes([0.04, 0.56, 0.36, 0.38])
            inset.set_facecolor("#ffffff")
            for idx, e in enumerate(edges):
                pts = edge_ring_coords(nodes_by_id, e)
                if pts and all(px < 50.0 for px, _ in pts):
                    col = OKABE_ITO[idx % len(OKABE_ITO)]
                    if len(pts) >= 3:
                        inset.add_patch(MplPolygon(pts, closed=True, facecolor=col, edgecolor=col, alpha=0.22, lw=0.75))
            inset.scatter(c0_x, c0_y, s=4, c="#0f172a", zorder=4)
            cx0, cx1 = min(c0_x), max(c0_x)
            cy0, cy1 = min(c0_y), max(c0_y)
            pad = max(cx1 - cx0, cy1 - cy0, 0.5) * 0.15
            inset.set_xlim(cx0 - pad, cx1 + pad)
            inset.set_ylim(cy0 - pad, cy1 + pad)
            inset.set_aspect("equal", adjustable="box")
            inset.set_xticks([])
            inset.set_yticks([])
            inset.set_title("Comp 0 (x≈0)", fontsize=6.8, color="#0f172a", pad=2)
            for sp in inset.spines.values():
                sp.set_edgecolor("#0284c7")
                sp.set_linewidth(0.9)

    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)


def _pick_representative_record(
    grouped: dict[tuple[str, str], list[dict[str, Any]]],
    dataset: str,
    preferred_conds: tuple[str, ...] = ("proposed_gamma025", "proposed_gamma0", "proposed_gamma10"),
) -> dict[str, Any] | None:
    for cond in preferred_conds:
        rows = [r for r in grouped.get((dataset, cond), []) if r.get("layout_path") and r["layout_path"].is_file()]
        if rows:
            seed0 = [r for r in rows if r["seed"] in (0, None)]
            return seed0[0] if seed0 else rows[0]
    return None


def _pick_best_first_fit_with_layout(
    grouped: dict[tuple[str, str], list[dict[str, Any]]],
    dataset: str,
) -> dict[str, Any] | None:
    """Pick best first-fit record (min K, then min B) that actually has an existing layout.json."""
    cands = []
    for cond in ("greedy-input", "greedy-size", "greedy-degree"):
        for r in grouped.get((dataset, cond), ()):
            lp = r.get("layout_path")
            if lp is not None and Path(lp).is_file():
                cands.append(r)
    if not cands:
        return None
    return min(cands, key=lambda r: (r["K"], r["B"]))


def _load_marseille_public_meta(public_summary_path: Path) -> dict[str, Any]:
    if not public_summary_path.is_file():
        return {}
    raw = json.loads(public_summary_path.read_text(encoding="utf-8-sig"))
    return raw.get("datasets", {}).get("marseille_fixed.json", {})


def _full_graph_box(nodes_by_id: dict[int, dict]) -> tuple[float, float, float, float]:
    xs = [float(n["x"]) for n in nodes_by_id.values()]
    ys = [float(n["y"]) for n in nodes_by_id.values()]
    span = max(max(xs) - min(xs), max(ys) - min(ys), 1e-3)
    pad = span * 0.06
    return min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad


def _truncate_label(label: str, max_len: int = 26) -> str:
    clean = label.replace("_", " ").strip()
    return clean if len(clean) <= max_len else clean[: max_len - 1] + "…"


def render_fig4_gallery(
    data: dict[str, Any],
    out_dir: Path,
    legacy_marseille_path: Path = DEFAULT_LEGACY_MARSEILLE,
    public_summary_path: Path = DEFAULT_PUBLIC_SUMMARY,
) -> dict[str, Any]:
    """Fig. 4: Marseille repair (200:1 -> 1.37:1) + Organ subgraphs full & 1-hop 2.5D gallery."""
    grouped = group_by_ds_cond(data["records"])
    marseille_meta = _load_marseille_public_meta(public_summary_path)

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titleweight": "bold"})
    fig = plt.figure(figsize=(15.4, 13.6), dpi=300, facecolor=BG_COLOR)
    gs = GridSpec(
        3, 3, figure=fig,
        height_ratios=[0.95, 1.05, 0.92],
        hspace=0.25, wspace=0.14,
        left=0.025, right=0.985, top=0.885, bottom=0.048,
    )

    gallery_stats: dict[str, Any] = {}

    # --- Row 1: Marseille Repair ---
    ax_m_old = fig.add_subplot(gs[0, 0])
    ax_m_fix = fig.add_subplot(gs[0, 1])
    ax_m_25d = fig.add_subplot(gs[0, 2])

    if legacy_marseille_path.is_file():
        old_m = json.loads(legacy_marseille_path.read_text(encoding="utf-8-sig"))
        xs = [float(n["x"]) for n in old_m["nodes"]]
        ys = [float(n["y"]) for n in old_m["nodes"]]
        old_ar = (max(xs) - min(xs)) / max(max(ys) - min(ys), 1e-9)
        _draw_planar_components(ax_m_old, old_m, aspect_mode="auto", show_inset=True)
        before_ov = marseille_meta.get("projection_35deg_seed0_before_fix", {}).get("overdraw_pixel_count")
        ov_note = f" · 35° overdraw = {before_ov} px" if before_ov is not None else ""
        ax_m_old.set_title(
            f"(a) Legacy Marseille (Before Repair)\nAspect = {old_ar:.1f}:1{ov_note}",
            fontsize=9.0, color="#991b1b", pad=5,
        )
        ax_m_old.set_xlabel(f"12 components along X ∈ [{min(xs):.0f}, {max(xs):.0f}]", fontsize=7.8, color="#475569", labelpad=3)
    else:
        ax_m_old.text(0.5, 0.5, "Legacy Marseille JSON unavailable", ha="center", va="center", color="#64748b")
        ax_m_old.set_title("(a) Legacy Marseille (Before Repair)", fontsize=9.0)

    m_prop_rec = _pick_representative_record(grouped, "marseille_fixed")
    m_ff_rec = best_first_fit_record(grouped, "marseille_fixed")
    if m_prop_rec and m_prop_rec["layout_path"]:
        m_payload = json.loads(m_prop_rec["layout_path"].read_text(encoding="utf-8-sig"))
        m_nodes = {n["id"]: n for n in m_payload["nodes"]}
        m_edges = m_payload["hyperedges"]
        m_map = {e["id"]: int(e["layer"]) for e in m_edges}
        xs = [float(n["x"]) for n in m_nodes.values()]
        ys = [float(n["y"]) for n in m_nodes.values()]
        new_ar = (max(xs) - min(xs)) / max(max(ys) - min(ys), 1e-9)
        _draw_planar_components(ax_m_fix, m_payload, aspect_mode="equal", show_inset=False)
        drift_val = marseille_meta.get("packing", {}).get("max_intracomponent_pairwise_distance_drift")
        drift_note = f", drift={drift_val:.1e}" if isinstance(drift_val, (int, float)) else ""
        ax_m_fix.set_title(
            f"(b) Repaired Marseille 2D Grid Packing\nAspect = {new_ar:.2f}:1 · {len(m_nodes)} V, {len(m_edges)} E{drift_note}",
            fontsize=9.0, color="#0f172a", pad=5,
        )
        ax_m_fix.set_xlabel("4×3 packed grid preserving exact component shapes", fontsize=7.8, color="#475569", labelpad=3)

        hub_m = resolve_hub_id(m_nodes, m_edges, None)
        focus_e, ctx_e, _, f_cols = select_1hop(m_nodes, m_edges, hub_m)
        m_box = _full_graph_box(m_nodes)
        m_span = max(m_box[1] - m_box[0], m_box[3] - m_box[2], 1e-6)
        m_max_l = max(m_map.values())
        m_zstep = m_span * 0.075 * (1.0 if m_max_l <= 12 else 10.0 / m_max_l)
        draw_25d_panel(
            ax_m_25d, m_nodes, focus_e, ctx_e, f_cols, m_map, hub_m,
            m_box, m_max_l, m_zstep, show_span_bracket=False,
        )
        b_m = int(round(m_prop_rec["B"]))
        p_m = int(round(m_prop_rec["P_z"]))
        ff_str = f" (FF: B={int(round(m_ff_rec['B']))}, P={int(round(m_ff_rec['P_z']))})" if m_ff_rec else ""
        ax_m_25d.set_title(
            f"(c) Repaired Marseille (Proposed 2.5D)\nK = {m_prop_rec['K']}, B = {b_m}, P(z) = {p_m}{ff_str}",
            fontsize=9.0, color="#0369a1", pad=5,
        )
        gallery_stats["marseille_fixed"] = {"K": m_prop_rec["K"], "B": b_m, "P_z": p_m, "aspect": round(new_ar, 3)}
    else:
        for ax, t in ((ax_m_fix, "(b) Repaired Marseille 2D"), (ax_m_25d, "(c) Repaired Marseille 2.5D")):
            ax.text(0.5, 0.5, "marseille_fixed layout unavailable", ha="center", va="center", color="#64748b")
            ax.set_title(t, fontsize=9.0)

    # --- Rows 2 & 3: Organ Subgraphs (Hematolymphoid, Urologic, Gynecologic) ---
    organs = (
        ("organ_hematolymphoid", "Hematolymphoid", "d", "g"),
        ("organ_urologic", "Urologic", "e", "h"),
        ("organ_gynecologic", "Gynecologic", "f", "i"),
    )
    for col, (ds_key, ds_title, lbl_full, lbl_1hop) in enumerate(organs):
        ax_full = fig.add_subplot(gs[1, col])
        sub_gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2, col], wspace=0.06)
        ax_ff1 = fig.add_subplot(sub_gs[0, 0])
        ax_pr1 = fig.add_subplot(sub_gs[0, 1])

        prop_rec = _pick_representative_record(grouped, ds_key)
        ff_rec = _pick_best_first_fit_with_layout(grouped, ds_key) or best_first_fit_record(grouped, ds_key)
        if not prop_rec or not prop_rec["layout_path"]:
            ax_full.text(0.5, 0.5, f"{ds_title} layout unavailable", ha="center", va="center", color="#64748b")
            ax_full.set_title(f"({lbl_full}) {ds_title} — Full 2.5D", fontsize=9.2)
            ax_ff1.set_axis_off()
            ax_pr1.set_axis_off()
            continue

        pr_payload = json.loads(prop_rec["layout_path"].read_text(encoding="utf-8-sig"))
        nodes_by_id = {n["id"]: n for n in pr_payload["nodes"]}
        edges = pr_payload["hyperedges"]
        pr_map = {e["id"]: int(e["layer"]) for e in edges}

        ff_map: dict[int, int] | None = None
        if ff_rec and ff_rec.get("layout_path") and Path(ff_rec["layout_path"]).is_file():
            ff_payload = json.loads(Path(ff_rec["layout_path"]).read_text(encoding="utf-8-sig"))
            validate_layout_pair(pr_payload, ff_payload)
            ff_map = {e["id"]: int(e["layer"]) for e in ff_payload["hyperedges"]}

        hub_id = resolve_hub_id(nodes_by_id, edges, None)
        hub_label_raw = str(nodes_by_id[hub_id].get("label", f"V{hub_id}"))
        focus_edges, ctx_edges, nbr_verts, focus_colors = select_1hop(nodes_by_id, edges, hub_id)

        # Row 2: Full subgraph 2.5D
        full_box = _full_graph_box(nodes_by_id)
        full_span = max(full_box[1] - full_box[0], full_box[3] - full_box[2], 1e-6)
        pr_max_l = max(pr_map.values())
        full_zstep = full_span * 0.075 * (1.0 if pr_max_l <= 12 else 10.0 / pr_max_l)
        draw_25d_panel(
            ax_full, nodes_by_id, focus_edges, ctx_edges, focus_colors, pr_map, hub_id,
            full_box, pr_max_l, full_zstep, show_span_bracket=False,
        )
        b_pr = total_pillar_length(edges, pr_map)
        p_pr, _, hub_p_pr = compute_pillar_penetration(nodes_by_id, edges, pr_map, hub_id=hub_id)
        if ff_map is not None:
            b_ff = total_pillar_length(edges, ff_map)
            p_ff, _, hub_p_ff = compute_pillar_penetration(nodes_by_id, edges, ff_map, hub_id=hub_id)
            b_cmp = f"B: {b_ff} → {b_pr}"
            p_cmp = f"P(z): {p_ff} → {p_pr}"
        else:
            b_ff = int(round(ff_rec["B"])) if ff_rec else None
            p_ff = int(round(ff_rec["P_z"])) if ff_rec else None
            hub_p_ff = None
            b_cmp = f"B: {b_ff} → {b_pr}" if b_ff is not None else f"B: {b_pr}"
            p_cmp = f"P(z): {p_ff} → {p_pr}" if p_ff is not None else f"P(z): {p_pr}"

        ax_full.set_title(
            f"({lbl_full}) {ds_title} Full 2.5D ({len(nodes_by_id)} V, {len(edges)} E, K={len(set(pr_map.values()))})\n"
            f"{b_cmp} · {p_cmp}",
            fontsize=8.9, color="#0f172a", pad=5,
        )

        # Row 3: 1-hop Hub Focus+Context (First-fit vs Proposed)
        fxs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
        fys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
        hop_span = max(max(fxs) - min(fxs), max(fys) - min(fys), 1e-3)
        pad_xy = hop_span * 0.09
        hop_box = (min(fxs) - pad_xy, max(fxs) + pad_xy, min(fys) - pad_xy, max(fys) + pad_xy)
        both_max_l = max(max(ff_map.values()), max(pr_map.values())) if ff_map is not None else max(pr_map.values())
        hop_zstep = (hop_span + 2 * pad_xy) * 0.075 * (1.0 if both_max_l <= 12 else 10.0 / both_max_l)

        pr_layers = sorted({pr_map[e["id"]] for e in focus_edges})
        if ff_map is not None:
            ff_layers = sorted({ff_map[e["id"]] for e in focus_edges})
            ff_span_val = max(ff_layers) - min(ff_layers)
            draw_25d_panel(
                ax_ff1, nodes_by_id, focus_edges, ctx_edges, focus_colors, ff_map, hub_id,
                hop_box, both_max_l, hop_zstep, show_layer_axis=True, show_span_bracket=True, compact_ticks=True,
            )
            ax_ff1.set_title(
                f"({lbl_1hop}1) First-fit 1-hop\nSpan={ff_span_val}, Hub P(z)={hub_p_ff}",
                fontsize=8.0, color="#334155", pad=4,
            )
        else:
            ff_span_val = None
            ax_ff1.set_facecolor(STAGE_BG)
            ax_ff1.text(0.5, 0.5, "First-fit layout\nunavailable", ha="center", va="center", color="#64748b", fontsize=8.0)
            ax_ff1.set_xticks([])
            ax_ff1.set_yticks([])
            for sp in ax_ff1.spines.values():
                sp.set_edgecolor("#cbd5e1")
                sp.set_linewidth(0.9)
            ax_ff1.set_title(f"({lbl_1hop}1) First-fit 1-hop\n(layout missing)", fontsize=8.0, color="#64748b", pad=4)

        draw_25d_panel(
            ax_pr1, nodes_by_id, focus_edges, ctx_edges, focus_colors, pr_map, hub_id,
            hop_box, both_max_l, hop_zstep, highlight_band=(min(pr_layers), max(pr_layers)),
            show_layer_axis=True, show_span_bracket=True, compact_ticks=True,
        )
        ax_pr1.set_title(
            f"({lbl_1hop}2) Proposed 1-hop\nSpan={max(pr_layers) - min(pr_layers)}, Hub P(z)={hub_p_pr}",
            fontsize=8.0, color="#0369a1", pad=4,
        )
        ax_ff1.set_xlabel(f"Hub V{hub_id}:\n{_truncate_label(hub_label_raw, 18)}", fontsize=7.2, color="#475569", labelpad=3)
        ax_pr1.set_xlabel(f"{len(focus_edges)} incident\nfaces", fontsize=7.2, color="#475569", labelpad=3)

        gallery_stats[ds_key] = {
            "hub_id": hub_id,
            "hub_label": _truncate_label(hub_label_raw, 40),
            "b_ff": b_ff,
            "b_pr": b_pr,
            "p_ff": p_ff,
            "p_pr": p_pr,
            "hub_span_ff": ff_span_val,
            "hub_span_pr": max(pr_layers) - min(pr_layers),
        }

    fig.suptitle(
        "Marseille Layout Repair (200:1 → 1.37:1) and Pathology Organ Subgraph 2.5D Gallery",
        x=0.5, y=0.976, fontsize=12.6, fontweight="bold", color="#0f172a",
    )
    fig.text(
        0.5, 0.945,
        "Top: Marseille coordinate repair & 2.5D layout. Middle: Organ full-graph 2.5D stacks. Bottom: 1-hop hub Focus+Context (First-fit vs Proposed).",
        ha="center", va="top", fontsize=9.1, color="#475569",
    )

    legend_handles = [
        Line2D([0], [0], color=OKABE_ITO[0], lw=2.0, label="Top-hub incident hyperedges (Okabe-Ito colors)"),
        Line2D([0], [0], color=SLATE_LINE, lw=1.2, alpha=0.5, label="Context hyperedges (slate gray)"),
        Line2D([0], [0], marker="o", color=PILLAR_COLOR, markerfacecolor="#ffffff", markeredgecolor=PILLAR_COLOR, markeredgewidth=1.6, markersize=6.0, lw=1.6, label="Hub vertical pillar & contact sockets"),
        Patch(facecolor="#bae6fd", edgecolor="#0284c7", alpha=0.45, label="Proposed hub-occupied layer band"),
    ]
    fig.legend(
        handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, 0.008),
        ncol=4, frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.0,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "fig4_organ_and_marseille_gallery.png"
    pdf_path = out_dir / "fig4_organ_and_marseille_gallery.pdf"
    fig.savefig(png_path, dpi=300, facecolor=BG_COLOR)
    fig.savefig(pdf_path, facecolor=BG_COLOR, metadata={"Title": "Fig 4 Marseille and Organ Subgraph Gallery"})
    plt.close(fig)
    return {
        "png": display_path(png_path),
        "png_sha256": sha256_file(png_path),
        "pdf": display_path(pdf_path),
        "pdf_sha256": sha256_file(pdf_path),
        "gallery_stats": gallery_stats,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY, help="Path to benchmark summary.json")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory for figures")
    parser.add_argument("--legacy-marseille", type=Path, default=DEFAULT_LEGACY_MARSEILLE, help="Legacy Marseille layout.json before packing")
    parser.add_argument("--public-summary", type=Path, default=DEFAULT_PUBLIC_SUMMARY, help="Public benchmarks summary JSON for Marseille drift/overdraw metadata")
    parser.add_argument(
        "--only",
        nargs="+",
        choices=("fig2", "fig3", "fig4"),
        default=("fig2", "fig3", "fig4"),
        help="Subset of figures to generate",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    data = load_summary(args.summary)
    results: dict[str, Any] = {
        "summary_source": display_path(args.summary),
        "summary_sha256": sha256_file(args.summary),
        "datasets": data["datasets"],
        "record_count": len(data["records"]),
        "skipped_count": data["skipped_count"],
        "figures": {},
    }
    if "fig2" in args.only:
        results["figures"]["fig2"] = render_fig2_benchmark(data, args.output_dir)
    if "fig3" in args.only:
        results["figures"]["fig3"] = render_fig3_pareto_and_projections(data, args.output_dir)
    if "fig4" in args.only:
        results["figures"]["fig4"] = render_fig4_gallery(
            data, args.output_dir,
            legacy_marseille_path=args.legacy_marseille,
            public_summary_path=args.public_summary,
        )

    manifest_path = args.output_dir / "figures_manifest.json"
    manifest_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("Generated figures:", json.dumps(results["figures"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
