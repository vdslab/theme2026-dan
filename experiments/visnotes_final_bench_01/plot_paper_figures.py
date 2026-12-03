#!/usr/bin/env python3
"""Generate publication-quality PNG/PDF figures, C3 counterfactual JSON, and Three.js screenshots."""

from __future__ import annotations

import argparse
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import math
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon as MplPolygon
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import make_geometry, read_json
from experiments.visnotes_options_study_01.option1_focus_context import (
    OPTION1_DATASETS,
    evaluate_counterfactual_1hop,
)
from experiments.visnotes_revision_01.render import generate_fig1_teaser as fig1_mod
from experiments.visnotes_revision_bench_01.run_experiment import REG, prepare_projection_context
from solve_polygon_layout import PolygonProblem, face_metrics

OKABE_BLUE = "#0072B2"
OKABE_ORANGE = "#D55E00"
OKABE_GREEN = "#009E73"
OKABE_PURPLE = "#6A3D9A"
OKABE_SKY = "#56B4E9"
OKABE_GOLD = "#E69F00"
OKABE_PINK = "#CC79A7"
SLATE_DARK = "#0f172a"
SLATE_MID = "#475569"
SLATE_LIGHT = "#94a3b8"
STAGE_BG = "#f8fafc"

DEFAULT_AGENDA_B_REPORT = (
    ROOT / "results" / "experiments" / "visnotes_agenda_b_01" / "run-02" / "exp05-audit" / "report.json"
)
DEFAULT_C2_SUMMARY = ROOT / "results" / "experiments" / "visnotes_c2_repair_01" / "summary.json"
DEFAULT_C2_CASES = ROOT / "results" / "experiments" / "visnotes_c2_repair_01" / "cases"
DEFAULT_MILP_SUMMARY = ROOT / "results" / "experiments" / "visnotes_milp_probe_01" / "summary.json"
DEFAULT_HGPOLYVIS_SUMMARY = (
    ROOT / "experiments" / "visnotes_revision_01" / "data" / "hgpolyvis_benchmarks_summary.json"
)
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / "visnotes_final_bench_01"
DEFAULT_FIG_DIR = DEFAULT_OUT_DIR / "figures"


def _apply_paper_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.5,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _save_fig_pair(fig: plt.Figure, out_dir: Path, stem: str, title: str) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / f"{stem}.png"
    pdf_path = out_dir / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, facecolor="#ffffff", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(pdf_path, facecolor="#ffffff", bbox_inches="tight", pad_inches=0.06, metadata={"Title": title})
    plt.close(fig)
    return png_path, pdf_path


def _find_best_repaired_face(orig_path: Path, rep_path: Path) -> dict[str, Any]:
    """Locate a clean representative polygon in DBLP TVCG improved by C2 repair."""
    orig = read_json(orig_path)
    rep = read_json(rep_path)
    prob_o = PolygonProblem(orig)
    prob_r = PolygonProblem(rep)
    fm_o = {f["id"]: f for f in face_metrics(prob_o, prob_o.initial, reorder=False)}
    fm_r = {f["id"]: f for f in face_metrics(prob_r, prob_r.initial, reorder=False)}

    best_score = -1.0
    best_info: dict[str, Any] = {}
    for edge_idx, oe in enumerate(orig["hyperedges"]):
        eid = oe["id"]
        if eid not in fm_o or eid not in fm_r:
            continue
        uniq = len(set(oe["nodes"]))
        if uniq < 5 or uniq > 8:
            continue
        ro = float(fm_o[eid]["regularity_ratio"])
        rr = float(fm_r[eid]["regularity_ratio"])
        if not (2.8 <= ro <= 14.0 and rr < ro * 0.65):
            continue
        score = (ro - rr) / max(ro, 1.0) + 0.08 * (ro - rr)
        if score > best_score:
            best_score = score
            pts_o = prob_o.initial[prob_o.members[edge_idx]]
            pts_r = prob_r.initial[prob_r.members[edge_idx]]
            best_info = {
                "edge_index": edge_idx,
                "edge_id": oe["id"],
                "label": oe.get("label", f"E{oe['id']}"),
                "n_verts": uniq,
                "reg_before": ro,
                "reg_after": rr,
                "pts_before": pts_o.tolist(),
                "pts_after": pts_r.tolist(),
            }
    if not best_info:
        raise RuntimeError("Could not find representative C2 repaired face.")
    return best_info


def generate_fig3_xy_z_c2(
    out_dir: Path = DEFAULT_FIG_DIR,
    agenda_b_report_path: Path = DEFAULT_AGENDA_B_REPORT,
    c2_summary_path: Path = DEFAULT_C2_SUMMARY,
    c2_cases_dir: Path = DEFAULT_C2_CASES,
) -> dict[str, Any]:
    """Generate Fig. 3: XY-Z Paradox (a) + C2 3-Constraint Safe Local Repair (b, c)."""
    _apply_paper_style()
    agenda_b = read_json(agenda_b_report_path)
    c2_sum = read_json(c2_summary_path)
    c2_by_ds = {r["dataset"]: r for r in c2_sum["rows"]}

    paradox_order = ["original", "paper", "scalable", "arranged"]
    paradox_labels = ["Original\n(Input XY)", "Paper\n(2D Reg.)", "Scalable\n(2D Reg.)", "Arranged\n(2D Adj.)"]
    cases = agenda_b["cases"]

    orig_reg = float(cases["original"]["shape"]["regular_polygon_ratio"]["mean"])
    orig_ov0 = float(cases["original"]["overlaps_by_shared_count"]["0"])
    orig_k = float(cases["original"]["bounds"]["dsatur_upper_bound"])
    orig_b = float(cases["original"]["solver_medians"]["pillar_length"])

    reg_vals = [float(cases[k]["shape"]["regular_polygon_ratio"]["mean"]) for k in paradox_order]
    ov0_vals = [float(cases[k]["overlaps_by_shared_count"]["0"]) for k in paradox_order]
    k_vals = [float(cases[k]["bounds"]["dsatur_upper_bound"]) for k in paradox_order]
    b_vals = [float(cases[k]["solver_medians"]["pillar_length"]) for k in paradox_order]

    reg_rel = [v / orig_reg for v in reg_vals]
    ov0_rel = [v / orig_ov0 for v in ov0_vals]
    k_rel = [v / orig_k for v in k_vals]
    b_rel = [v / orig_b for v in b_vals]

    fig = plt.figure(figsize=(14.4, 4.75), dpi=300, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.18, 1.18, 0.90], wspace=0.44)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): XY-Z Paradox
    x = np.arange(len(paradox_order))
    w = 0.19
    bars_reg = ax_a.bar(x - 1.5 * w, reg_rel, w, color=OKABE_GREEN, label="2D Mean Reg. Ratio (↓ better)")
    bars_ov0 = ax_a.bar(x - 0.5 * w, ov0_rel, w, color=OKABE_ORANGE, label="0-Shared Overlaps (↑ worse)")
    bars_k = ax_a.bar(x + 0.5 * w, k_rel, w, color=OKABE_PURPLE, label="Layers K (DSatur, ↑ worse)")
    bars_b = ax_a.bar(x + 1.5 * w, b_rel, w, color=OKABE_BLUE, label="Total Pillar B (↑ worse)")
    ax_a.axhline(1.0, color=SLATE_MID, ls="--", lw=0.9, zorder=0)

    raw_groups = [
        (bars_reg, [f"{v:.2f}" for v in reg_vals], 0.04),
        (bars_ov0, [f"{int(v):,}" for v in ov0_vals], 0.04),
        (bars_k, [f"{int(v)}" for v in k_vals], 0.04),
        (bars_b, [f"{int(v):,}" for v in b_vals], 0.04),
    ]
    for bars, txts, dy in raw_groups:
        for bar, txt in zip(bars, txts):
            h = bar.get_height()
            ax_a.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + dy,
                txt,
                ha="center",
                va="bottom",
                fontsize=6.4,
                rotation=90,
                color=SLATE_DARK,
            )

    ax_a.set_xticks(x)
    ax_a.set_xticklabels(paradox_labels, fontsize=7.8)
    ax_a.set_ylabel("Ratio Relative to Original (1.0×)")
    ax_a.set_ylim(0.0, 3.18)
    ax_a.set_title("(a) XY–Z Paradox on Masuta: 2D Regularity vs. Z Cost")
    ax_a.legend(loc="upper left", fontsize=7.0, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", ncol=2)

    # Panel (b): C2 3-Constraint Safe Repair
    ds_keys = ["cleaned_masuta_separated", "dblp_tvcg"]
    ds_short = ["Masuta-Sep", "DBLP TVCG"]
    metrics_spec = [
        ("Mean Reg. (↓)", "mean_reg_before", "mean_reg_after", lambda v: f"{v:.2f}"),
        ("Med. Min Angle (↑)", "median_min_angle_before", "median_min_angle_after", lambda v: f"{v:.1f}°"),
        ("Non-Mbr Cont. (↓)", "nonmember_containment_before", "nonmember_containment_after", lambda v: f"{int(v):,}"),
    ]

    y_pos = np.arange(len(ds_keys) * len(metrics_spec))
    before_pct = []
    after_pct = []
    tick_labels = []
    before_txt = []
    after_txt = []
    for ds_k, ds_lbl in zip(ds_keys, ds_short):
        row = c2_by_ds[ds_k]
        for m_lbl, kb, ka, fmt in metrics_spec:
            vb = float(row[kb])
            va = float(row[ka])
            before_pct.append(100.0)
            after_pct.append((va / vb) * 100.0 if vb else 100.0)
            tick_labels.append(f"{ds_lbl}\n{m_lbl}")
            before_txt.append(fmt(vb))
            after_txt.append(f"{fmt(va)} ({(va - vb) / vb * 100.0:+.1f}%)")

    bh = 0.34
    ax_b.barh(y_pos - bh / 2.0, before_pct, bh, color=SLATE_LIGHT, label="Before C2 Repair (100%)")
    ax_b.barh(y_pos + bh / 2.0, after_pct, bh, color=OKABE_BLUE, label="After 3-Constraint Safe Repair")
    ax_b.axvline(100.0, color=SLATE_MID, ls="--", lw=0.85, zorder=0)

    for yi, bt, at, ap in zip(y_pos, before_txt, after_txt, after_pct):
        ax_b.text(102.5, yi - bh / 2.0, bt, va="center", ha="left", fontsize=7.0, color=SLATE_MID)
        ax_b.text(max(ap, 100.0) + 2.5 if ap < 100.0 else ap + 2.5, yi + bh / 2.0, at, va="center", ha="left", fontsize=7.0, fontweight="bold", color=OKABE_BLUE)

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(tick_labels, fontsize=7.5)
    ax_b.set_ylim(len(y_pos) + 0.65, -1.25)
    ax_b.set_xlabel("Relative Value (% of Input Baseline)")
    ax_b.set_xlim(0.0, 232.0)
    ax_b.set_title("(b) C2 Safe Local Repair (Zero Regression)", pad=10)
    ax_b.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", ncol=2)
    ax_b.text(
        0.50,
        0.02,
        "Verified on both: ΔC = 0 · ΔK = 0 (0 conflicts) · Worsened = 0 · Added cont. = 0",
        transform=ax_b.transAxes,
        fontsize=6.9,
        fontweight="bold",
        color="#065f46",
        va="bottom",
        ha="center",
        bbox=dict(boxstyle="round,pad=0.28", fc="#ecfdf5", ec="#10b981", lw=0.8),
    )

    # Panel (c): Actual repaired polygon geometry on DBLP TVCG
    rep_face = _find_best_repaired_face(
        ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tvcg.json",
        c2_cases_dir / "dblp_tvcg" / "repaired_layout.json",
    )
    pts_b = np.array(rep_face["pts_before"], dtype=float)
    pts_a = np.array(rep_face["pts_after"], dtype=float)
    all_pts = np.vstack([pts_b, pts_a])

    ax_c.set_facecolor(STAGE_BG)
    ax_c.add_patch(
        MplPolygon(pts_b, closed=True, facecolor=OKABE_ORANGE, edgecolor=OKABE_ORANGE, alpha=0.10, lw=1.4, ls="--", zorder=2)
    )
    ax_c.add_patch(
        MplPolygon(pts_b, closed=True, facecolor="none", edgecolor=OKABE_ORANGE, lw=1.5, ls="--", zorder=3)
    )
    ax_c.add_patch(
        MplPolygon(pts_a, closed=True, facecolor=OKABE_BLUE, edgecolor="none", alpha=0.18, zorder=4)
    )
    ax_c.add_patch(
        MplPolygon(pts_a, closed=True, facecolor="none", edgecolor=OKABE_BLUE, lw=1.8, zorder=5)
    )
    ax_c.scatter(pts_b[:, 0], pts_b[:, 1], s=18, c=OKABE_ORANGE, alpha=0.85, zorder=6)
    ax_c.scatter(pts_a[:, 0], pts_a[:, 1], s=22, c=OKABE_BLUE, zorder=7)
    for (xb, yb), (xa, ya) in zip(pts_b, pts_a):
        if math.hypot(xa - xb, ya - yb) > 1e-3:
            ax_c.annotate(
                "",
                xy=(xa, ya),
                xytext=(xb, yb),
                arrowprops=dict(arrowstyle="->", color=SLATE_MID, lw=0.9, shrinkA=2, shrinkB=2),
                zorder=8,
            )

    xmin, ymin = all_pts.min(axis=0)
    xmax, ymax = all_pts.max(axis=0)
    span = max(xmax - xmin, ymax - ymin, 1e-4)
    pad = span * 0.16
    ax_c.set_xlim(xmin - pad, xmax + pad)
    ax_c.set_ylim(ymin - pad, ymax + pad)
    ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xticks([])
    ax_c.set_yticks([])
    for sp in ax_c.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)
    ax_c.set_title(
        f"(c) Repaired Face Example (DBLP E{rep_face['edge_id']}, |e|={rep_face['n_verts']})\n"
        f"Reg: {rep_face['reg_before']:.2f} → {rep_face['reg_after']:.2f} (C, K unchanged)"
    )
    legend_c = [
        Line2D([0], [0], color=OKABE_ORANGE, ls="--", lw=1.5, label="Input XY"),
        Line2D([0], [0], color=OKABE_BLUE, lw=1.8, label="C2 Repaired XY"),
    ]
    ax_c.legend(handles=legend_c, loc="lower right", fontsize=7.0, frameon=True, facecolor="#ffffff", edgecolor="#cbd5e1")

    png_path, pdf_path = _save_fig_pair(fig, out_dir, "fig3_xy_z_paradox_c2_repair", "Fig 3 XY-Z Paradox and C2 Safe Repair")
    return {
        "png": str(png_path),
        "pdf": str(pdf_path),
        "rep_face": rep_face,
    }


def _resolve_layout_file(search_roots: list[Path], dataset: str, condition: str) -> Path | None:
    for root_dir in search_roots:
        for tag in ("seed-0", "deterministic", ""):
            cand = (root_dir / dataset / condition / tag / "layout.json") if tag else (root_dir / dataset / condition / "layout.json")
            if cand.is_file():
                return cand
    return None


def compute_c3_counterfactual(
    bench_dir: Path | None = None,
    pre_layouts_dir: Path | None = None,
    out_path: Path = DEFAULT_OUT_DIR / "c3_counterfactual.json",
) -> dict[str, Any]:
    """Run C3 1-hop counterfactual & mental map preservation verification via option1_focus_context."""
    search_roots: list[Path] = []
    if bench_dir is not None and (bench_dir / "cases").is_dir():
        search_roots.append(bench_dir / "cases")
    if pre_layouts_dir is not None and pre_layouts_dir.is_dir():
        search_roots.append(pre_layouts_dir)
    opt2_cases = ROOT / "results" / "experiments" / "visnotes_options_study_01" / "option2" / "cases"
    bench01_cases = ROOT / "results" / "experiments" / "visnotes_revision_bench_01" / "cases"
    if opt2_cases.is_dir():
        search_roots.append(opt2_cases)
    if bench01_cases.is_dir():
        search_roots.append(bench01_cases)

    targets = [
        ("dblp_tvcg", OPTION1_DATASETS["dblp_tvcg"]),
        ("cleaned_masuta_separated", (90, 181, 385, 2, 182)),
    ]
    condition_aliases = [
        ("greedy-input", ("greedy-input",)),
        ("base", ("base_3d", "base_py", "proposed_gamma025")),
        ("proj35_4dir_w10", ("proj35_4dir_w10",)),
    ]

    results_by_dataset: dict[str, Any] = {}
    for ds_name, hubs in targets:
        source_path = ROOT / "experiments" / "visnotes_revision_01" / "data" / f"{ds_name}.json"
        geom = make_geometry(source_path, REG)
        proj_ctx = prepare_projection_context(geom)

        layouts_by_cond: dict[str, list[int]] = {}
        payloads_by_cond: dict[str, dict] = {}
        sources_used: dict[str, str] = {}

        for canonical_name, aliases in condition_aliases:
            found_path: Path | None = None
            for alias in aliases:
                found_path = _resolve_layout_file(search_roots, ds_name, alias)
                if found_path is not None:
                    break
            if found_path is None:
                raise FileNotFoundError(
                    f"Missing layout for dataset={ds_name}, condition={canonical_name} in {search_roots}"
                )
            payload = read_json(found_path)
            layouts_by_cond[canonical_name] = [int(e["layer"]) for e in payload["hyperedges"]]
            payloads_by_cond[canonical_name] = payload
            try:
                sources_used[canonical_name] = str(found_path.resolve().relative_to(ROOT.resolve())).replace("\\", "/")
            except ValueError:
                sources_used[canonical_name] = str(found_path.resolve()).replace("\\", "/")

        cf = evaluate_counterfactual_1hop(
            geom,
            proj_ctx,
            layouts_by_cond,
            hub_id=hubs[0],
            switch_hub_ids=hubs,
            candidate_payloads=payloads_by_cond,
            local_recolor_method="dsatur",
            pad_norm=0.02,
        )
        # Drop tuple-keyed dict for clean JSON serialization
        cf_clean = {k: v for k, v in cf.items() if k != "by_condition_scope"}
        cf_clean["sources"] = sources_used
        cf_clean["switch_hub_ids"] = list(hubs)
        results_by_dataset[ds_name] = cf_clean

    out_payload = {
        "experiment_id": "visnotes_final_bench_01_c3_counterfactual",
        "pad_norm": 0.02,
        "local_recolor_method": "dsatur",
        "datasets": results_by_dataset,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return out_payload


def _find_chrome_binary() -> str:
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    prog = os.environ.get("ProgramFiles", r"C:\Program Files")
    cand = Path(prog) / "Google" / "Chrome" / "Application" / "chrome.exe"
    if cand.is_file():
        return str(cand)
    raise FileNotFoundError("Chrome binary not found; set CHROME_BIN.")


def _capture_single_viewer_shot(
    base_url: str,
    url_query: str,
    expected_edge_count: int,
    out_paths: list[Path],
    chrome_bin: str,
) -> None:
    """Launch headless Chrome via Node WebSocket CDP and capture side-by-side viewer screenshot."""
    node_script = """
import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdir, mkdtemp, readFile, realpath, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { setTimeout as delay } from "node:timers/promises";

const [chromeBin, targetUrl, expectedEdgesStr, ...outFiles] = process.argv.slice(2);
const expectedEdges = Number(expectedEdgesStr);
const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-c3-shot-"));
let child, socket;

async function wait(test, label) {
    const deadline = Date.now() + 45000;
    while (Date.now() < deadline) {
        if (child?.exitCode !== null) throw Error(`Chrome exited with code ${child.exitCode}`);
        const value = await test();
        if (value) return value;
        await delay(150);
    }
    throw Error(`Timed out waiting for: ${label}`);
}

try {
    child = spawn(
        chromeBin,
        [
            "--headless=new",
            "--remote-debugging-port=0",
            "--remote-debugging-address=127.0.0.1",
            "--disable-background-networking",
            "--use-angle=swiftshader",
            "--enable-unsafe-swiftshader",
            `--user-data-dir=${profile}`,
            "about:blank",
        ],
        { windowsHide: true, stdio: "ignore" },
    );
    const portFile = await wait(() => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null), "DevToolsActivePort");
    const port = portFile.split("\\n")[0].trim();
    const tabs = await fetch(`http://127.0.0.1:${port}/json/list`).then((r) => r.json());
    socket = new WebSocket(tabs.find((t) => t.type === "page").webSocketDebuggerUrl);
    await once(socket, "open");

    let seq = 0;
    const pending = new Map();
    socket.addEventListener("message", ({ data }) => {
        const msg = JSON.parse(data);
        if (pending.has(msg.id)) {
            pending.get(msg.id)(msg);
            pending.delete(msg.id);
        }
    });
    const send = (method, params = {}) => {
        const id = ++seq;
        return new Promise((res, rej) => {
            const timer = setTimeout(() => { pending.delete(id); rej(Error(`${method} timed out`)); }, 20000);
            pending.set(id, (msg) => {
                clearTimeout(timer);
                if (msg.error) rej(Error(`${method}: ${msg.error.message}`));
                else res(msg.result);
            });
            socket.send(JSON.stringify({ id, method, params }));
        });
    };
    const evaluate = async (expression) => {
        const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
        if (r.exceptionDetails) throw Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
        return r.result.value;
    };

    await send("Page.enable");
    await send("Emulation.setDeviceMetricsOverride", { width: 1600, height: 1020, deviceScaleFactor: 1, mobile: false });
    await send("Page.navigate", { url: targetUrl });
    await wait(
        () => evaluate(`(() => {
            const st = document.querySelector("#status");
            if (st?.classList.contains("error")) throw Error(st.textContent);
            const ca = document.querySelector("#pane-a .counts")?.textContent || "";
            const cb = document.querySelector("#pane-b .counts")?.textContent || "";
            return ca.includes("${expectedEdges}") && cb.includes("${expectedEdges}") && document.querySelectorAll("#node-details .memberships").length === 2;
        })()`),
        "viewer rendered both panes",
    );
    await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))");
    const shot = await send("Page.captureScreenshot", { format: "png" });
    const buf = Buffer.from(shot.data, "base64");
    for (const outPath of outFiles) {
        await mkdir(dirname(outPath), { recursive: true });
        await writeFile(outPath, buf);
    }
} finally {
    socket?.close();
    child?.kill();
    await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
}
"""
    with tempfile.TemporaryDirectory() as td:
        mjs_path = Path(td) / "cap.mjs"
        mjs_path.write_text(node_script, encoding="utf-8")
        subprocess.run(
            ["node", "--experimental-websocket", str(mjs_path), chrome_bin, f"{base_url}/viewer_visnotes.html{url_query}", str(expected_edge_count)]
            + [str(p) for p in out_paths],
            check=True,
        )


def capture_viewer_screenshots(
    bench_dir: Path | None = None,
    pre_layouts_dir: Path | None = None,
    fig_dir: Path = DEFAULT_FIG_DIR,
    brain_dir: Path | None = None,
) -> list[dict[str, Any]]:
    """Capture side-by-side Three.js viewer comparison screenshots (greedy-input vs proj35_4dir_w10)."""
    search_roots: list[Path] = []
    if bench_dir is not None and (bench_dir / "cases").is_dir():
        search_roots.append(bench_dir / "cases")
    if pre_layouts_dir is not None and pre_layouts_dir.is_dir():
        search_roots.append(pre_layouts_dir)
    opt2_cases = ROOT / "results" / "experiments" / "visnotes_options_study_01" / "option2" / "cases"
    bench01_cases = ROOT / "results" / "experiments" / "visnotes_revision_bench_01" / "cases"
    if opt2_cases.is_dir():
        search_roots.append(opt2_cases)
    if bench01_cases.is_dir():
        search_roots.append(bench01_cases)

    targets = [
        ("dblp_tvcg", 103, 429, "viewer_dblp_v103_compare.png", "DBLP V103 greedy vs proj35_4dir_w10"),
        ("cleaned_masuta_separated", 90, 375, "viewer_masuta_sep_v90_compare.png", "Masuta-Sep V90 greedy vs proj35_4dir_w10"),
        ("organ_urologic", 1, 31, "viewer_organ_uro_v1_compare.png", "Urologic V1 greedy vs proj35_4dir_w10"),
    ]

    chrome_bin = _find_chrome_binary()
    with tempfile.TemporaryDirectory() as td:
        stage_dir = Path(td)
        # Copy viewer assets & layouts into staging dir or serve ROOT + staged layouts
        layout_stage = stage_dir / "_staged_layouts"
        layout_stage.mkdir(parents=True, exist_ok=True)
        jobs: list[tuple[str, int, int, str, str, str, str]] = []
        for ds, hub, edge_cnt, fname, desc in targets:
            pa = _resolve_layout_file(search_roots, ds, "greedy-input")
            pb = _resolve_layout_file(search_roots, ds, "proj35_4dir_w10")
            if pa is None or pb is None:
                raise FileNotFoundError(f"Missing greedy-input or proj35_4dir_w10 layout for {ds}")
            a_name = f"{ds}_greedy.json"
            b_name = f"{ds}_proj4.json"
            shutil.copy2(pa, layout_stage / a_name)
            shutil.copy2(pb, layout_stage / b_name)
            jobs.append((ds, hub, edge_cnt, fname, desc, f"/_staged/{a_name}", f"/_staged/{b_name}"))

        class DualRootHandler(SimpleHTTPRequestHandler):
            def translate_path(self, path: str) -> str:
                clean = path.split("?", 1)[0]
                if clean.startswith("/_staged/"):
                    return str(layout_stage / clean[len("/_staged/"):])
                return str(ROOT / clean.lstrip("/"))

            def log_message(self, fmt: str, *args: Any) -> None:
                return

        DualRootHandler.extensions_map = {
            **SimpleHTTPRequestHandler.extensions_map,
            ".js": "text/javascript; charset=utf-8",
            ".mjs": "text/javascript; charset=utf-8",
            ".json": "application/json; charset=utf-8",
            ".html": "text/html; charset=utf-8",
        }

        server = ThreadingHTTPServer(("127.0.0.1", 0), DualRootHandler)
        port = server.server_address[1]
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        results: list[dict[str, Any]] = []
        try:
            base_url = f"http://127.0.0.1:{port}"
            for ds, hub, edge_cnt, fname, desc, qa, qb in jobs:
                outs = [fig_dir / fname]
                if brain_dir is not None:
                    outs.append(brain_dir / fname)
                query = f"?a={qa}&b={qb}&theme=light&style=focus&vertex={hub}&focuszoom=1"
                _capture_single_viewer_shot(base_url, query, edge_cnt, outs, chrome_bin)
                results.append(
                    {
                        "dataset": ds,
                        "hub_id": hub,
                        "summary": desc,
                        "fig_path": str((fig_dir / fname).resolve()),
                        "brain_path": str((brain_dir / fname).resolve()) if brain_dir is not None else None,
                    }
                )
        finally:
            server.shutdown()
            server.server_close()
    return results


def _extract_az_series(bench_dir: Path | None) -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, list[dict[str, float]]], str]:
    """Load 4-azimuth FP medians and per-run FP rows from visnotes_final_bench_01 or option2 fallback."""
    az_medians: dict[tuple[str, str], dict[int, float]] = {}
    per_run_by_cond: dict[str, list[dict[str, float]]] = {}
    source_tag = "option2_prototype"

    if bench_dir is not None and (bench_dir / "summary.json").is_file():
        summary = read_json(bench_dir / "summary.json")
        source_tag = "visnotes_final_bench_01"
        for row in summary.get("aggregated", []):
            ds = row.get("input", row.get("dataset"))
            cond = row.get("condition")
            p4 = row.get("proj35_4dir", {})
            if ds and cond and all(f"az{az}_fp" in p4 for az in (45, 135, 225, 315)):
                az_medians[(ds, cond)] = {
                    az: float(p4[f"az{az}_fp"]["median"])
                    for az in (45, 135, 225, 315)
                }

        for case in summary.get("cases", []):
            if case.get("status") not in (None, "verified", "ok"):
                continue
            ds = case.get("input", case.get("dataset"))
            cond = case.get("condition")
            p4 = case.get("proj35_4dir", {})
            if not ds or not cond or not all(f"az{az}_fp" in p4 for az in (45, 135, 225, 315)):
                continue
            az_vals = [float(p4[f"az{az}_fp"]) for az in (45, 135, 225, 315)]
            per_run_by_cond.setdefault(cond, []).append(
                {
                    "dataset": ds,
                    "mean_fp": float(p4.get("mean_fp", np.mean(az_vals))),
                    "max_fp": float(p4.get("max_fp", max(az_vals))),
                    "az45": az_vals[0],
                    "az135": az_vals[1],
                    "az225": az_vals[2],
                    "az315": az_vals[3],
                }
            )

    if not az_medians:
        opt2_path = ROOT / "results" / "experiments" / "visnotes_options_study_01" / "option2" / "option2_summary.json"
        opt2 = read_json(opt2_path)
        for row in opt2.get("aggregated", []):
            ds = row["dataset"]
            cond = row["condition"]
            if all(f"proj35_az{az}_fp" in row for az in (45, 135, 225, 315)):
                az_medians[(ds, cond)] = {
                    az: float(row[f"proj35_az{az}_fp"]["median"])
                    for az in (45, 135, 225, 315)
                }
        for row in opt2.get("rows", []):
            if row.get("status") != "verified":
                continue
            az_vals = [float(row[f"proj35_az{az}_fp"]) for az in (45, 135, 225, 315)]
            per_run_by_cond.setdefault(row["condition"], []).append(
                {
                    "dataset": row["dataset"],
                    "mean_fp": float(np.mean(az_vals)),
                    "max_fp": float(max(az_vals)),
                    "az45": az_vals[0],
                    "az135": az_vals[1],
                    "az225": az_vals[2],
                    "az315": az_vals[3],
                }
            )
    return az_medians, per_run_by_cond, source_tag


def generate_fig1_from_bench(
    bench_dir: Path | None = None,
    pre_layouts_dir: Path | None = None,
    out_dir: Path = DEFAULT_FIG_DIR,
) -> dict[str, Any]:
    """Generate Fig. 1 Teaser (Planar 2D vs greedy-input vs proj35_4dir_w10, pad=0.02*xy_span 87 edges)."""
    search_roots: list[Path] = []
    if bench_dir is not None and (bench_dir / "cases").is_dir():
        search_roots.append(bench_dir / "cases")
    if pre_layouts_dir is not None and pre_layouts_dir.is_dir():
        search_roots.append(pre_layouts_dir)
    opt2_cases = ROOT / "results" / "experiments" / "visnotes_options_study_01" / "option2" / "cases"
    if opt2_cases.is_dir():
        search_roots.append(opt2_cases)

    proposed_path = _resolve_layout_file(search_roots, "dblp_tvcg", "proj35_4dir_w10")
    ff_path = _resolve_layout_file(search_roots, "dblp_tvcg", "greedy-input")
    if proposed_path is None:
        raise FileNotFoundError("Missing dblp_tvcg proj35_4dir_w10 layout for Fig. 1")

    argv = [
        "--proposed",
        str(proposed_path),
        "--output-dir",
        str(out_dir),
        "--output-stem",
        "fig1_teaser_1hop",
        "--hub-id",
        "103",
        "--input-name",
        "DBLP TVCG",
        "--first-fit-label",
        "Greedy First-Fit (Qu et al. §6)",
        "--proposed-label",
        "Proposed 2.5D (proj35_4dir_w10)",
    ]
    if ff_path is not None:
        argv.extend(["--first-fit", str(ff_path)])
    rc = fig1_mod.main(argv)
    if rc != 0:
        raise RuntimeError(f"generate_fig1_teaser failed with code {rc}")
    return {
        "png": str(out_dir / "fig1_teaser_1hop.png"),
        "pdf": str(out_dir / "fig1_teaser_1hop.pdf"),
        "metrics": str(out_dir / "fig1_teaser_metrics.json"),
    }


def generate_fig2_viewpoint_azimuth(
    bench_dir: Path | None = None,
    out_dir: Path = DEFAULT_FIG_DIR,
) -> dict[str, Any]:
    """Generate Fig. 2: 4-azimuth 35-deg symmetry schematic (a) + real azimuth sensitivity (b, c)."""
    _apply_paper_style()
    az_medians, _, source_tag = _extract_az_series(bench_dir)

    fig = plt.figure(figsize=(14.4, 4.55), dpi=300, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.05, 1.05], wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): 4-Azimuth Oblique Symmetry Schematic
    ax_a.set_facecolor(STAGE_BG)
    ax_a.set_xlim(-1.45, 1.45)
    ax_a.set_ylim(-1.35, 1.35)
    ax_a.set_aspect("equal", adjustable="box")
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)

    theta_ring = np.linspace(0, 2 * np.pi, 120)
    ax_a.plot(0.95 * np.cos(theta_ring), 0.95 * np.sin(theta_ring), color="#cbd5e1", ls=":", lw=1.0, zorder=1)
    # Two disjoint polygons separated along 45-225 axis
    poly_i = np.array([[-0.48, -0.18], [-0.15, -0.45], [-0.08, -0.08], [-0.38, 0.05]])
    poly_j = np.array([[0.12, 0.14], [0.46, 0.08], [0.38, 0.44], [0.08, 0.36]])
    ax_a.add_patch(MplPolygon(poly_i, closed=True, facecolor=OKABE_BLUE, edgecolor=OKABE_BLUE, alpha=0.24, lw=1.6, zorder=3))
    ax_a.add_patch(MplPolygon(poly_j, closed=True, facecolor=OKABE_ORANGE, edgecolor=OKABE_ORANGE, alpha=0.24, lw=1.6, zorder=3))
    ax_a.text(-0.29, -0.19, r"$e_i\,(z_i)$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=OKABE_BLUE, zorder=4)
    ax_a.text(0.27, 0.27, r"$e_j\,(z_j)$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=OKABE_ORANGE, zorder=4)

    ray_specs = [
        (45, "45°\n(Primary)", OKABE_BLUE, "-"),
        (135, "135°", OKABE_PURPLE, "-"),
        (225, "225°\n(Opposite)", OKABE_ORANGE, "--"),
        (315, "315°", OKABE_PURPLE, "-"),
    ]
    for az_deg, lbl, col, ls in ray_specs:
        rad = math.radians(az_deg)
        ux, uy = math.cos(rad), math.sin(rad)
        ax_a.add_patch(
            FancyArrowPatch(
                (1.06 * ux, 1.06 * uy),
                (0.56 * ux, 0.56 * uy),
                arrowstyle="-|>,head_length=5,head_width=3.2",
                color=col,
                linestyle=ls,
                linewidth=1.55,
                zorder=5,
            )
        )
        lx, ly = 1.24 * ux, 1.19 * uy
        ax_a.text(lx, ly, lbl, ha="center", va="center", fontsize=7.0, fontweight="bold", color=col, zorder=6)

    ax_a.text(
        0.5,
        0.03,
        "180° reflection pairs (45°,225°) & (135°,315°)\n"
        "→ penalty depends only on |zᵢ − zⱼ| (Z-inv. symmetric)",
        transform=ax_a.transAxes,
        ha="center",
        va="bottom",
        fontsize=6.7,
        color=SLATE_DARK,
        bbox=dict(boxstyle="round,pad=0.26", fc="#ffffff", ec="#cbd5e1", alpha=0.92),
        zorder=7,
    )
    ax_a.set_title("(a) 35° Four-Azimuth Symmetry Schematic")

    # Helper to plot 4-azimuth sensitivity on a dataset
    def _plot_az_panel(ax, ds_candidates: tuple[str, ...], title: str) -> None:
        ds_used = next((d for d in ds_candidates if (d, "proj35_4dir_w10") in az_medians), None)
        if ds_used is None:
            raise KeyError(f"No azimuth data found for {ds_candidates}")
        cond_specs = [
            (("base_3d", "base_py"), "Base 3D (λ=0)", SLATE_MID, "--", "o"),
            (("proj35_single_w05", "proj35_w05"), "Single-Az (45° only, w=0.5)", OKABE_ORANGE, "-.", "^"),
            (("proj35_4dir_w05",), "4-Dir (w=0.5)", OKABE_SKY, "-", "s"),
            (("proj35_4dir_w10",), "4-Dir (w=1.0, ours)", OKABE_BLUE, "-", "D"),
        ]
        azs = [45, 135, 225, 315]
        xs = np.arange(len(azs))
        all_vals: list[float] = []
        for aliases, lbl, col, ls, mk in cond_specs:
            matched_cond = next((c for c in aliases if (ds_used, c) in az_medians), None)
            if matched_cond is None:
                continue
            ys = [az_medians[(ds_used, matched_cond)][a] for a in azs]
            all_vals.extend(ys)
            lw = 2.2 if "ours" in lbl else 1.55
            ms = 6.2 if "ours" in lbl else 5.0
            ax.plot(xs, ys, color=col, linestyle=ls, marker=mk, linewidth=lw, markersize=ms, label=lbl, zorder=4 if "ours" in lbl else 3)
            # Mark worst azimuth (max_dir) with subtle ring for Base vs 4-Dir w=1.0
            if "Base" in lbl or "ours" in lbl:
                imax = int(np.argmax(ys))
                ax.scatter([xs[imax]], [ys[imax]], s=85, facecolors="none", edgecolors=col, linewidths=1.3, zorder=5)

        ax.set_xticks(xs)
        ax.set_xticklabels([f"{a}°" for a in azs], fontsize=8.0)
        ax.set_xlabel("Camera Azimuth (35° Elevation)")
        ax.set_ylabel("False Crossings FP (median)")
        if all_vals:
            lo, hi = min(all_vals), max(all_vals)
            pad = max((hi - lo) * 0.24, 12.0)
            ax.set_ylim(max(0.0, lo - pad * 0.65), hi + pad * 1.55)
        ax.set_title(title)
        ax.legend(loc="upper left", fontsize=6.7, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")

    _plot_az_panel(ax_b, ("dblp_tvcg",), "(b) DBLP TVCG: Single-Az Overfit vs. 4-Dir")
    _plot_az_panel(ax_c, ("cleaned_masuta_separated", "cleaned_masuta"), "(c) Masuta: Worst-Direction (max_dir) Cut")

    png_path, pdf_path = _save_fig_pair(fig, out_dir, "fig2_viewpoint_4dir", "Fig 2 Viewpoint 4-Azimuth Symmetry and Sensitivity")
    return {"png": str(png_path), "pdf": str(pdf_path), "source": source_tag}


def generate_fig4_viewer_case_study(
    c3_json_path: Path = DEFAULT_OUT_DIR / "c3_counterfactual.json",
    fig_dir: Path = DEFAULT_FIG_DIR,
) -> dict[str, Any]:
    """Generate Fig. 4: Interactive Viewer Case Study + 1-hop Mental Map & TP/FP Counterfactual."""
    _apply_paper_style()
    cf = read_json(c3_json_path)
    masuta_shot = fig_dir / "viewer_masuta_sep_v90_compare.png"
    dblp_shot = fig_dir / "viewer_dblp_v103_compare.png"
    shot_path = masuta_shot if masuta_shot.is_file() else dblp_shot

    fig = plt.figure(figsize=(14.4, 4.75), dpi=300, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 0.98, 1.02], wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): Real Three.js 1-hop Viewer Comparison (cropped side-by-side stages)
    masuta_rows = {
        (r["condition"], r["scope"]): r
        for r in cf["datasets"]["cleaned_masuta_separated"]["rows"]
    }
    g_full = masuta_rows[("greedy-input", "full")]
    g_1h = masuta_rows[("greedy-input", "1hop")]
    p_full = masuta_rows[("proj35_4dir_w10", "full")]
    p_1h = masuta_rows[("proj35_4dir_w10", "1hop")]
    ax_a.axis("off")
    if shot_path.is_file():
        im = Image.open(shot_path)
        w_im, h_im = im.size
        crop_a = im.crop((int(w_im * 0.205), int(h_im * 0.145), int(w_im * 0.585), int(h_im * 0.745)))
        crop_b = im.crop((int(w_im * 0.602), int(h_im * 0.145), int(w_im * 0.982), int(h_im * 0.745)))
        combined = Image.new("RGB", (crop_a.width + crop_b.width + 18, crop_a.height), (255, 255, 255))
        combined.paste(crop_a, (0, 0))
        combined.paste(crop_b, (crop_a.width + 18, 0))
        ax_a.imshow(combined)
        ax_a.text(
            0.22, 1.03,
            f"greedy-input (K={g_full['used_layer_count']}, Span={g_1h['hub_span']})",
            transform=ax_a.transAxes, ha="center", va="bottom", fontsize=6.7, fontweight="bold",
            color=SLATE_DARK, bbox=dict(boxstyle="round,pad=0.18", fc="#ffffff", ec="#cbd5e1"),
        )
        ax_a.text(
            0.78, 1.03,
            f"proj35_4dir_w10 (K={p_full['used_layer_count']}, Span={p_1h['hub_span']})",
            transform=ax_a.transAxes, ha="center", va="bottom", fontsize=6.7, fontweight="bold",
            color=OKABE_BLUE, bbox=dict(boxstyle="round,pad=0.18", fc="#ffffff", ec=OKABE_BLUE),
        )
        ax_a.text(
            0.50, -0.05,
            f"V90 (Clear cell carcinoma): {g_1h['focus_edge_count']} focus + {g_1h['context_edge_count']} context edges · XY 100% preserved",
            transform=ax_a.transAxes, ha="center", va="top", fontsize=7.0, color=SLATE_MID,
        )
        ax_a.set_title("(a) Three.js 1-hop Focus+Context (Masuta-Sep V90)", pad=22)
    else:
        ax_a.text(0.5, 0.5, "Viewer screenshot missing", ha="center", va="center")

    # Panel (b): Hub-Switch Mental Map Consistency (Global 2.5D vs Independent 1-hop Re-layout)
    ds_order = [("dblp_tvcg", "DBLP TVCG\n(6 hubs)"), ("cleaned_masuta_separated", "Masuta-Sep\n(5 hubs)")]
    x = np.arange(len(ds_order))
    w = 0.25
    global_z_pct = []
    indep_z_pct = []
    indep_ord_pct = []
    max_shifts = []
    for ds_k, _ in ds_order:
        mm = cf["datasets"][ds_k]["mental_map_by_condition"]["proj35_4dir_w10"]["summary"]
        global_z_pct.append(mm["global_local_exact_z_match_rate"] * 100.0)
        indep_z_pct.append(mm["independent_local_mean_z_match_rate"] * 100.0)
        indep_ord_pct.append(mm["independent_pairwise_order_match_rate"] * 100.0)
        max_shifts.append(mm["independent_max_abs_z_shift"])

    b1 = ax_b.bar(x - w, global_z_pct, w, color=OKABE_BLUE, label="Global Z (ours): Exact Z Match")
    b2 = ax_b.bar(x, indep_z_pct, w, color=OKABE_ORANGE, label="Indep. 1-hop DSatur: Exact Z Match")
    b3 = ax_b.bar(x + w, indep_ord_pct, w, color=OKABE_GOLD, label="Indep. 1-hop DSatur: Pairwise Order")
    for bars, fmt in ((b1, "{:.0f}%"), (b2, "{:.1f}%"), (b3, "{:.1f}%")):
        for bar in bars:
            hv = bar.get_height()
            ax_b.text(bar.get_x() + bar.get_width() / 2.0, hv + 1.8, fmt.format(hv), ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    for xi, ms in zip(x, max_shifts):
        ax_b.text(xi + 0.08, 12.0, f"max |ΔZ|={ms}", ha="center", va="bottom", fontsize=6.8, color="#7c2d12", bbox=dict(boxstyle="round,pad=0.18", fc="#fff7ed", ec="#fdba74"))

    ax_b.set_xticks(x)
    ax_b.set_xticklabels([lbl for _, lbl in ds_order], fontsize=8.0)
    ax_b.set_ylim(0.0, 134.0)
    ax_b.set_ylabel("Context Z Consistency (%)")
    ax_b.set_title("(b) Mental Map Preservation on Hub Switch")
    ax_b.legend(loc="upper right", fontsize=6.6, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")

    # Panel (c): 1-hop Counterfactual TP/FP & P(z) across greedy-input -> base -> proj35_4dir_w10
    conds = ["greedy-input", "base", "proj35_4dir_w10"]
    cond_lbls = ["Greedy", "Base 3D", "4-Dir (ours)"]
    bar_cols = [SLATE_LIGHT, OKABE_SKY, OKABE_BLUE]

    # Plot normalized 1-hop metrics on Masuta-Sep V90 and DBLP V103
    groups = [
        ("dblp_tvcg", "DBLP V103\n4-Dir FP", "four_dir_mean_fp"),
        ("dblp_tvcg", "DBLP V103\nP(z)", "penetration_count"),
        ("cleaned_masuta_separated", "Masuta V90\n4-Dir FP", "four_dir_mean_fp"),
        ("cleaned_masuta_separated", "Masuta V90\nP(z)", "penetration_count"),
    ]
    gx = np.arange(len(groups))
    gw = 0.25
    for ci, (cname, clbl, col) in enumerate(zip(conds, cond_lbls, bar_cols)):
        vals = []
        raw_strs = []
        for ds_k, _, mkey in groups:
            rows_1h = {r["condition"]: r for r in cf["datasets"][ds_k]["rows"] if r["scope"] == "1hop"}
            base_v = float(rows_1h["greedy-input"][mkey])
            cur_v = float(rows_1h[cname][mkey])
            vals.append((cur_v / base_v) * 100.0 if base_v > 0 else 100.0)
            raw_strs.append(f"{cur_v:.0f}" if cur_v >= 20 or cur_v == int(cur_v) else f"{cur_v:.1f}")
        bars = ax_c.bar(gx + (ci - 1) * gw, vals, gw, color=col, label=clbl)
        for bar, rtxt in zip(bars, raw_strs):
            hv = bar.get_height()
            ax_c.text(bar.get_x() + bar.get_width() / 2.0, hv + 1.8, rtxt, ha="center", va="bottom", fontsize=6.4, color=SLATE_DARK)

    ax_c.axhline(100.0, color=SLATE_MID, ls="--", lw=0.8, zorder=0)
    ax_c.set_xticks(gx)
    ax_c.set_xticklabels([g[1] for g in groups], fontsize=7.2)
    ax_c.set_ylim(0.0, 136.0)
    ax_c.set_ylabel("1-hop Cost (% of Greedy-Input)")
    ax_c.set_title("(c) 1-hop Counterfactual Gains (Focus FP = 0)")
    ax_c.legend(loc="upper right", fontsize=6.7, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0", ncol=3)

    png_path, pdf_path = _save_fig_pair(fig, fig_dir, "fig4_viewer_case_study", "Fig 4 Viewer Case Study and 1-hop Mental Map")
    return {"png": str(png_path), "pdf": str(pdf_path)}


def generate_fig5_eval_scaling(
    bench_dir: Path | None = None,
    out_dir: Path = DEFAULT_FIG_DIR,
    milp_summary_path: Path = DEFAULT_MILP_SUMMARY,
    hgpolyvis_summary_path: Path = DEFAULT_HGPOLYVIS_SUMMARY,
) -> dict[str, Any]:
    """Generate Fig. 5: 4-dir FP & max_dir Boxplot (a) + MILP Gap (b) + STRtree Scaling (c)."""
    _apply_paper_style()
    _, per_run_by_cond, source_tag = _extract_az_series(bench_dir)
    milp_sum = read_json(milp_summary_path)
    hg_sum = read_json(hgpolyvis_summary_path)

    fig = plt.figure(figsize=(14.4, 4.55), dpi=300, facecolor="#ffffff")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.10, 1.05, 1.00], wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel (a): 4-Azimuth Mean & max_dir FP relative to Base 3D (1.0x)
    base_key = "base_3d" if "base_3d" in per_run_by_cond else "base_py"
    base_mean_by_ds: dict[str, float] = {}
    base_max_by_ds: dict[str, float] = {}
    for rec in per_run_by_cond.get(base_key, []):
        ds = str(rec["dataset"])
        base_mean_by_ds.setdefault(ds, []).append(rec["mean_fp"])
        base_max_by_ds.setdefault(ds, []).append(rec["max_fp"])
    base_mean_med = {ds: float(np.median(vs)) for ds, vs in base_mean_by_ds.items()}
    base_max_med = {ds: float(np.median(vs)) for ds, vs in base_max_by_ds.items()}

    box_specs = [
        (("greedy-input",), "Greedy"),
        (("dsatur",), "DSatur"),
        (("base_3d", "base_py"), "Base 3D"),
        (("proj35_4dir_w05",), "4-Dir w=0.5"),
        (("proj35_4dir_w10",), "4-Dir w=1.0"),
    ]
    mean_boxes: list[list[float]] = []
    max_boxes: list[list[float]] = []
    box_labels: list[str] = []
    for aliases, lbl in box_specs:
        ckey = next((c for c in aliases if c in per_run_by_cond), None)
        if ckey is None:
            continue
        m_ratios = [
            rec["mean_fp"] / base_mean_med[str(rec["dataset"])]
            for rec in per_run_by_cond[ckey]
            if base_mean_med.get(str(rec["dataset"]), 0.0) >= 5.0
        ]
        x_ratios = [
            rec["max_fp"] / base_max_med[str(rec["dataset"])]
            for rec in per_run_by_cond[ckey]
            if base_max_med.get(str(rec["dataset"]), 0.0) >= 5.0
        ]
        if m_ratios and x_ratios:
            mean_boxes.append(m_ratios)
            max_boxes.append(x_ratios)
            box_labels.append(lbl)

    pos = np.arange(len(box_labels))
    bp1 = ax_a.boxplot(
        mean_boxes,
        positions=pos - 0.18,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        boxprops=dict(facecolor=OKABE_SKY, edgecolor=OKABE_BLUE, alpha=0.8),
        medianprops=dict(color=SLATE_DARK, lw=1.4),
    )
    bp2 = ax_a.boxplot(
        max_boxes,
        positions=pos + 0.18,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        boxprops=dict(facecolor="#fed7aa", edgecolor=OKABE_ORANGE, alpha=0.88),
        medianprops=dict(color=SLATE_DARK, lw=1.4),
    )
    ax_a.axhline(1.0, color=SLATE_MID, ls="--", lw=0.85, zorder=0)
    for i, (mb, xb) in enumerate(zip(mean_boxes, max_boxes)):
        med_m = float(np.median(mb))
        med_x = float(np.median(xb))
        ax_a.text(
            i - 0.18,
            med_m,
            f"{med_m:.2f}",
            ha="center",
            va="center",
            fontsize=5.8,
            fontweight="bold",
            color=OKABE_BLUE,
            bbox=dict(boxstyle="round,pad=0.12", fc="#ffffff", ec="none", alpha=0.92),
            zorder=5,
        )
        ax_a.text(
            i + 0.18,
            med_x,
            f"{med_x:.2f}",
            ha="center",
            va="center",
            fontsize=5.8,
            fontweight="bold",
            color=OKABE_ORANGE,
            bbox=dict(boxstyle="round,pad=0.12", fc="#ffffff", ec="none", alpha=0.92),
            zorder=5,
        )
    ax_a.set_xticks(pos)
    ax_a.set_xticklabels(box_labels, fontsize=7.2)
    ax_a.set_ylabel("FP Ratio Relative to Base 3D (1.0×)")
    ax_a.set_title("(a) 4-Azimuth Mean & Worst-Dir (max_dir) FP")
    ax_a.legend(
        [bp1["boxes"][0], bp2["boxes"][0]],
        ["4-Dir Mean FP", "Worst-Dir max_dir FP"],
        loc="upper right",
        fontsize=6.9,
        frameon=True,
        facecolor="#ffffff",
        edgecolor="#e2e8f0",
    )

    # Panel (b): MILP Gap Reduction (visnotes_milp_probe_01)
    milp_ds = [
        ("organ_hematolymphoid", "Hema\n(E=24)"),
        ("organ_urologic", "Uro\n(E=31)"),
        ("organ_gynecologic", "Gyn\n(E=41)"),
        ("dblp_tpami", "TPAMI\n(E=126)"),
    ]
    milp_lookup = {(r["dataset"], r["condition"]): r for r in milp_sum["rows"]}
    mx = np.arange(len(milp_ds))
    mw = 0.25
    legacy_gap = [float(milp_lookup[(d, "legacy_ext_g0")]["certified_gap_vs_best_ub"]) * 100.0 for d, _ in milp_ds]
    enh_solver_gap = [float(milp_lookup[(d, "enh_cgl_g025_incl")]["solver_relative_gap"]) * 100.0 for d, _ in milp_ds]
    enh_cert_gap = [float(milp_lookup[(d, "enh_cgl_g025_incl")]["certified_gap_vs_best_ub"]) * 100.0 for d, _ in milp_ds]

    mb1 = ax_b.bar(mx - mw, legacy_gap, mw, color=SLATE_LIGHT, label="Legacy EXT (Root LP ≈ 0)")
    mb2 = ax_b.bar(mx, enh_solver_gap, mw, color=OKABE_ORANGE, label="Enhanced CGL Solver Gap")
    mb3 = ax_b.bar(mx + mw, enh_cert_gap, mw, color=OKABE_BLUE, label="Enhanced CGL Cert Gap vs. SA")
    for idx in range(len(milp_ds)):
        for b_idx, bar in enumerate((mb1[idx], mb2[idx], mb3[idx])):
            hv = bar.get_height()
            dx = 0.0
            dy = 1.5
            if b_idx == 1 and abs(mb2[idx].get_height() - mb3[idx].get_height()) < 5.0:
                dy = 7.2
                dx = -0.02
            elif b_idx == 2 and abs(mb2[idx].get_height() - mb3[idx].get_height()) < 5.0:
                dx = 0.04
            ax_b.text(
                bar.get_x() + bar.get_width() / 2.0 + dx,
                hv + dy,
                f"{hv:.1f}%",
                ha="center",
                va="bottom",
                fontsize=6.3,
                color=SLATE_DARK,
            )
    ax_b.set_xticks(mx)
    ax_b.set_xticklabels([lbl for _, lbl in milp_ds], fontsize=7.6)
    ax_b.set_ylim(0.0, 134.0)
    ax_b.set_ylabel("Optimality Gap (%)")
    ax_b.set_title("(b) Enhanced MILP Lower Bound Gap")
    ax_b.legend(loc="upper right", fontsize=6.6, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")

    # Panel (c): STRtree vs Brute-Force Scaling
    str_ds = [
        ("dblp_tor_2020.json", "TOR\n(E=232)"),
        ("dblp_thms_2023.json", "THMS\n(E=635)"),
        ("dblp_tpami_2020.json", "TPAMI-20\n(E=947)"),
    ]
    sx = np.arange(len(str_ds))
    sw = 0.34
    bf_times = [float(hg_sum["datasets"][k]["strtree_benchmark"]["bruteforce_seconds"]) for k, _ in str_ds]
    st_times = [float(hg_sum["datasets"][k]["strtree_benchmark"]["strtree_seconds"]) for k, _ in str_ds]
    speedups = [float(hg_sum["datasets"][k]["strtree_benchmark"]["speedup_vs_bruteforce"]) for k, _ in str_ds]

    sb1 = ax_c.bar(sx - sw / 2.0, bf_times, sw, color=OKABE_ORANGE, label="Brute-force O(E²)")
    sb2 = ax_c.bar(sx + sw / 2.0, st_times, sw, color=OKABE_GREEN, label="STRtree Spatial Index")
    for i, (b_bf, b_st, sp) in enumerate(zip(sb1, sb2, speedups)):
        ax_c.text(b_bf.get_x() + b_bf.get_width() / 2.0, b_bf.get_height() + 0.08, f"{b_bf.get_height():.2f}s", ha="center", va="bottom", fontsize=6.7, color=SLATE_DARK)
        ax_c.text(b_st.get_x() + b_st.get_width() / 2.0, b_st.get_height() + 0.08, f"{b_st.get_height():.2f}s\n({sp:.2f}×)", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=OKABE_GREEN)

    ax_c.set_xticks(sx)
    ax_c.set_xticklabels([lbl for _, lbl in str_ds], fontsize=7.6)
    ax_c.set_ylim(0.0, max(bf_times) * 1.24)
    ax_c.set_ylabel("Overlap Extraction Time (s)")
    ax_c.set_title("(c) STRtree Overlap Indexing Scaling")
    ax_c.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="#ffffff", edgecolor="#e2e8f0")
    if bench_dir is not None and (bench_dir / "summary.json").is_file():
        summary = read_json(bench_dir / "summary.json")
        search_lookup = {
            (r["input"], r["condition"]): float(r["metrics"]["search_elapsed_seconds"]["median"])
            for r in summary.get("aggregated", [])
            if "search_elapsed_seconds" in r.get("metrics", {})
        }
        parts = []
        for ds_k, ds_lbl in (("dblp_tvcg", "TVCG"), ("cleaned_masuta_separated", "Masuta-Sep"), ("dblp_tpami_2020", "TPAMI-20")):
            if (ds_k, "proj35_4dir_w10") in search_lookup:
                parts.append(f"{ds_lbl}: {search_lookup[(ds_k, 'proj35_4dir_w10')]:.2f}s")
        if parts:
            ax_c.text(
                0.03,
                0.78,
                "C++ CSR search (4-dir w1.0):\n" + "\n".join(parts),
                transform=ax_c.transAxes,
                ha="left",
                va="top",
                fontsize=6.4,
                color=SLATE_DARK,
                bbox=dict(boxstyle="round,pad=0.22", fc="#f8fafc", ec="#cbd5e1"),
            )

    png_path, pdf_path = _save_fig_pair(fig, out_dir, "fig5_eval_milp_strtree", "Fig 5 4-Azimuth FP Boxplots, MILP Gap, and STRtree Scaling")
    return {"png": str(png_path), "pdf": str(pdf_path), "source": source_tag}


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Generate paper figures, C3 counterfactual JSON, and viewer screenshots")
    p.add_argument("--phase", choices=("pre", "screenshots", "proto", "post", "all"), default="pre")
    p.add_argument("--bench-dir", type=Path, default=None, help="Path to results/experiments/visnotes_final_bench_01")
    p.add_argument("--pre-layouts-dir", type=Path, default=None, help="Optional scratch pre-bench layouts directory")
    p.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    p.add_argument("--brain-dir", type=Path, default=None)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.phase in ("pre", "all"):
        res3 = generate_fig3_xy_z_c2(out_dir=args.fig_dir)
        print("Generated Fig. 3:", json.dumps(res3, ensure_ascii=False))
        cf = compute_c3_counterfactual(
            bench_dir=args.bench_dir,
            pre_layouts_dir=args.pre_layouts_dir,
            out_path=args.out_dir / "c3_counterfactual.json",
        )
        print("Generated C3 counterfactual:", args.out_dir / "c3_counterfactual.json", "datasets=", list(cf["datasets"].keys()))
    if args.phase in ("screenshots", "all"):
        shots = capture_viewer_screenshots(
            bench_dir=args.bench_dir,
            pre_layouts_dir=args.pre_layouts_dir,
            fig_dir=args.fig_dir,
            brain_dir=args.brain_dir,
        )
        print("Captured viewer screenshots:", json.dumps(shots, ensure_ascii=False))
    if args.phase in ("proto", "post", "all"):
        res1 = generate_fig1_from_bench(bench_dir=args.bench_dir, pre_layouts_dir=args.pre_layouts_dir, out_dir=args.fig_dir)
        print("Generated Fig. 1:", json.dumps(res1, ensure_ascii=False))
        res2 = generate_fig2_viewpoint_azimuth(bench_dir=args.bench_dir, out_dir=args.fig_dir)
        print("Generated Fig. 2:", json.dumps(res2, ensure_ascii=False))
        res4 = generate_fig4_viewer_case_study(c3_json_path=args.out_dir / "c3_counterfactual.json", fig_dir=args.fig_dir)
        print("Generated Fig. 4:", json.dumps(res4, ensure_ascii=False))
        res5 = generate_fig5_eval_scaling(bench_dir=args.bench_dir, out_dir=args.fig_dir)
        print("Generated Fig. 5:", json.dumps(res5, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
