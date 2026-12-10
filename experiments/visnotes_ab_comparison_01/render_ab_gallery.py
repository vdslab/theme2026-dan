#!/usr/bin/env python3
"""Visual comparison gallery & blind-review sheet generator for visnotes_ab_comparison_01.

Accepts any `results/experiments/visnotes_ab_comparison_01/` output directory
(or legacy benchmark case directory such as
`results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/`) and generates:

  1. Global Overview Comparison Sheet(s):
     Medium-scale (`dblp_tvcg`, `organ_urologic_from_csv`, `organ_gynecologic_from_csv`)
     and Dense (`marseille_fixed`, `dblp_tpami_2020`, `masuta_from_csv`) side-by-side
     across conditions (A0 / A1 / B1 / B0 / B2), annotated with K, Hull Occupancy,
     Outlier Expansion Ratio (`xy_span / core_span_q5_95`), and Screen H/W Aspect Ratio.
  2. 1-Hop Focus+Context Comparison Sheet(s):
     Identical camera (`az=45 deg, el=35 deg`), 2x DPR, WP3/WP4+ renderer, Edge-ID
     color lock, `?pierce=1` warning rings, `?zghost=1` Z-slice ghosting, and
     Accordion Z-Expanded (`expand=2.0`, `opaque=1`) bottom row.
  3. Blind Visual Review Anonymous Sheet(s):
     Conditions randomly permuted and anonymized to `M1..Mk` with zero method-name
     leakage; exact mapping table saved separately to `blind_review_key.json`.
  4. Automated Perceptual & Global Aesthetic Scoring:
     Invokes `evaluate_ab_visuals.py` to output `visual_eval_summary.{json,csv,md}`.

Completely offline: serves local `vendor/three/` assets via ephemeral 127.0.0.1
HTTP server and drives headless Chrome/Edge over DevTools Protocol (CDP).
Never overwrites original data, existing `paper/`, or past `results/`.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_visual_refresh_01.evaluate_visual_metrics import (
    make_focus_only_layout,
)
from experiments.visnotes_ab_comparison_01.evaluate_ab_visuals import (
    count_vertex_piercings,
    evaluate_gallery_manifest,
    write_evaluation_summary,
)

DEFAULT_MEDIUM_DATASETS = (
    "dblp_tvcg",
    "organ_urologic_from_csv",
    "organ_gynecologic_from_csv",
)
DEFAULT_DENSE_DATASETS = (
    "marseille_fixed",
    "dblp_tpami_2020",
    "masuta_from_csv",
)
DEFAULT_CONDITION_ORDER = (
    "A0_greedy",
    "A1_fixed_l0",
    "B1_l05_l1",
    "B1_mode_a_mid",
    "B0_sfdp_4dir",
    "B2_coopt_mode_b",
    # Fallback ordering for legacy benchmark directories (smoke runs)
    "greedy-input",
    "dsatur",
    "base_3d",
    "proj35_4dir_w05",
    "proj35_4dir_w10",
    "mode_a_mu_mid",
    "mode_b_free_25d",
)
CONDITION_DISPLAY_LABELS = {
    "A0_greedy": "A0 · Greedy (First-fit)",
    "A1_fixed_l0": "A1 · Fixed-XY L0 + 4-Dir",
    "B1_l05_l1": "B1 · L0.5+L1 + 4-Dir",
    "B1_mode_a_mid": "B1* · Mode A (μ-mid)",
    "B0_sfdp_4dir": "B0 · SFDP + 4-Dir",
    "B2_coopt_mode_b": "B2 · CoOpt Mode B",
    "greedy-input": "First-fit (Greedy)",
    "dsatur": "DSatur",
    "base_3d": "Base 3D (λ=0)",
    "proj35_4dir_w05": "4-Dir (w=0.5)",
    "proj35_4dir_w10": "4-Dir (w=1.0)",
    "mode_a_mu_mid": "Mode A (μ-mid)",
    "mode_b_free_25d": "Mode B (Free-XY)",
}

ANONYMIZE_DATASET_KEYWORDS = ("masuta", "organ_", "original")

NODE_BATCH_CAPTURE_MJS = r"""
import { spawn } from "node:child_process";
import { once } from "node:events";
import { existsSync } from "node:fs";
import { mkdir, mkdtemp, readFile, realpath, rm, stat, writeFile } from "node:fs/promises";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { dirname, extname, join, normalize, resolve } from "node:path";
import { setTimeout as delay } from "node:timers/promises";

const MIME = {
    ".html": "text/html; charset=utf-8",
    ".js": "text/javascript; charset=utf-8",
    ".mjs": "text/javascript; charset=utf-8",
    ".css": "text/css; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".svg": "image/svg+xml",
    ".png": "image/png",
};

function findChrome() {
    const candidates = [
        process.env.CHROME_BIN,
        join(process.env.ProgramFiles || "", "Google/Chrome/Application/chrome.exe"),
        join(process.env["ProgramFiles(x86)"] || "", "Microsoft/Edge/Application/msedge.exe"),
        join(process.env.ProgramFiles || "", "Microsoft/Edge/Application/msedge.exe"),
    ].filter(Boolean);
    for (const c of candidates) {
        if (existsSync(c)) return c;
    }
    throw new Error("Chrome or Edge executable not found. Set CHROME_BIN.");
}

async function main() {
    const cfgPath = process.argv[2];
    const cfg = JSON.parse(await readFile(cfgPath, "utf8"));
    const root = resolve(cfg.root);
    const shots = cfg.shots;

    let currentShot = null;
    const jsonCache = new Map();
    const viewerHtmlBytes = await readFile(join(root, "viewer_visnotes.html"));
    const viewerJsBytes = await readFile(join(root, "viewer_visnotes.js"));

    async function loadJsonBytes(filePath) {
        if (!jsonCache.has(filePath)) jsonCache.set(filePath, await readFile(filePath));
        return jsonCache.get(filePath);
    }

    const server = createServer(async (req, res) => {
        try {
            const pathname = new URL(req.url, "http://127.0.0.1").pathname;
            if (!currentShot) {
                res.writeHead(503).end("no active shot");
                return;
            }
            if (pathname === "/viewer_visnotes.html") {
                res.writeHead(200, { "Content-Type": MIME[".html"] }).end(viewerHtmlBytes);
                return;
            }
            if (pathname === "/viewer_visnotes.js") {
                res.writeHead(200, { "Content-Type": MIME[".js"] }).end(viewerJsBytes);
                return;
            }
            if (pathname === "/layout_a.json") {
                const body = await loadJsonBytes(currentShot.layout_a);
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(body);
                return;
            }
            if (pathname === "/layout_b.json" && currentShot.layout_b) {
                const body = await loadJsonBytes(currentShot.layout_b);
                res.writeHead(200, { "Content-Type": MIME[".json"] }).end(body);
                return;
            }
            if (pathname.startsWith("/vendor/three/")) {
                const rel = normalize(pathname).replace(/^[/\\]+/, "");
                const abs = resolve(root, rel);
                if (!abs.startsWith(root)) {
                    res.writeHead(403).end();
                    return;
                }
                const info = await stat(abs).catch(() => null);
                if (!info || !info.isFile()) {
                    res.writeHead(404).end();
                    return;
                }
                const ext = extname(abs).toLowerCase();
                res.writeHead(200, { "Content-Type": MIME[ext] || "application/octet-stream" }).end(await readFile(abs));
                return;
            }
            res.writeHead(404).end();
        } catch (err) {
            res.writeHead(500).end(String(err));
        }
    });

    await once(server.listen(0, "127.0.0.1"), "listening");
    const base = `http://127.0.0.1:${server.address().port}`;
    const chrome = findChrome();
    const profile = await mkdtemp(join(await realpath(tmpdir()), "visnotes-ab-gallery-"));
    let child, socket;

    async function wait(test, label, timeoutMs = 45_000) {
        const deadline = Date.now() + timeoutMs;
        while (Date.now() < deadline) {
            if (child?.exitCode !== null) throw Error(`Chrome exited with code ${child.exitCode}`);
            const value = await test();
            if (value) return value;
            await delay(100);
        }
        throw Error(`Timed out waiting for: ${label}`);
    }

    try {
        child = spawn(
            chrome,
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
        const portFile = await wait(
            () => readFile(join(profile, "DevToolsActivePort"), "utf8").catch(() => null),
            "DevToolsActivePort",
        );
        const port = portFile.split("\n")[0].trim();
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
        function send(method, params = {}) {
            const id = ++seq;
            return new Promise((resolveCall, rejectCall) => {
                const timer = setTimeout(() => {
                    pending.delete(id);
                    rejectCall(Error(`${method} timed out`));
                }, 30_000);
                pending.set(id, (msg) => {
                    clearTimeout(timer);
                    if (msg.error) rejectCall(Error(`${method}: ${msg.error.message}`));
                    else resolveCall(msg.result);
                });
                socket.send(JSON.stringify({ id, method, params }));
            });
        }
        async function evaluate(expression) {
            const r = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
            if (r.exceptionDetails) throw Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
            return r.result.value;
        }

        await send("Page.enable");

        for (const shot of shots) {
            currentShot = shot;
            await send("Emulation.setDeviceMetricsOverride", {
                width: shot.width,
                height: shot.height,
                deviceScaleFactor: shot.dpr,
                mobile: false,
            });
            const qp = new URLSearchParams();
            qp.set("a", "/layout_a.json");
            if (shot.layout_b) qp.set("b", "/layout_b.json");
            for (const [k, v] of Object.entries(shot.params || {})) {
                if (v !== null && v !== undefined) qp.set(k, String(v));
            }
            const url = `${base}/viewer_visnotes.html?${qp.toString()}`;
            await send("Page.navigate", { url });

            const expectA = JSON.stringify(String(shot.expected_edges_a));
            const expectB = shot.expected_edges_b ? JSON.stringify(String(shot.expected_edges_b)) : "null";
            const expectMemberships = shot.expect_vertex ? (shot.layout_b ? 2 : 1) : 0;

            await wait(
                () => evaluate(`(() => {
                    const st = document.querySelector("#status");
                    if (st?.classList.contains("error")) throw Error(st.textContent);
                    const ca = document.querySelector("#pane-a .counts")?.textContent || "";
                    if (!ca.includes(${expectA})) return false;
                    if (${expectB} !== null) {
                        const cb = document.querySelector("#pane-b .counts")?.textContent || "";
                        if (!cb.includes(${expectB})) return false;
                    }
                    if (${expectMemberships} > 0) {
                        return document.querySelectorAll("#node-details .memberships").length === ${expectMemberships};
                    }
                    return true;
                })()`),
                `render ${shot.id}`,
            );

            await evaluate("new Promise(r => requestAnimationFrame(() => requestAnimationFrame(() => requestAnimationFrame(r))))");
            await mkdir(dirname(shot.out), { recursive: true });
            const png = await send("Page.captureScreenshot", { format: "png" });
            await writeFile(shot.out, Buffer.from(png.data, "base64"));
            console.log(`Captured [${shot.id}]: ${shot.out}`);
        }
    } finally {
        socket?.close();
        child?.kill();
        server.close();
        await rm(profile, { recursive: true, force: true, maxRetries: 3, retryDelay: 150 }).catch(() => {});
    }
}

main().catch((err) => {
    console.error(err);
    process.exit(1);
});
"""


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _should_anonymize(dataset_name: str, force_all: bool = False) -> bool:
    if force_all:
        return True
    low = dataset_name.lower()
    return any(kw in low for kw in ANONYMIZE_DATASET_KEYWORDS)


def _find_layout_in_cond_dir(cond_dir: Path) -> Path | None:
    """Locate a representative layout.json inside a condition directory."""
    direct = cond_dir / "layout.json"
    if direct.is_file():
        return direct
    for sub in ("seed-0", "deterministic", "best", "run-0"):
        cand = cond_dir / sub / "layout.json"
        if cand.is_file():
            return cand
    cands = sorted(cond_dir.glob("*/layout.json"))
    if cands:
        return cands[0]
    return None


def _sort_conditions(cond_names: list[str]) -> list[str]:
    order_idx = {name: i for i, name in enumerate(DEFAULT_CONDITION_ORDER)}
    return sorted(cond_names, key=lambda c: (order_idx.get(c, 999), c))


def discover_cases(
    input_dir: Path,
    requested_datasets: list[str] | None = None,
    requested_conditions: list[str] | None = None,
) -> dict[str, dict[str, Path]]:
    """Discover `{dataset: {condition: layout_json_path}}` under any experiment directory."""
    input_dir = input_dir.resolve()
    discovered: dict[str, dict[str, Path]] = {}

    # Pattern 1: `<input_dir>/cases/<dataset>/<condition>/.../layout.json`
    # Pattern 2: `<input_dir>/<dataset>/<condition>/.../layout.json`
    cases_root = input_dir / "cases" if (input_dir / "cases").is_dir() else input_dir

    # Check if `cases_root` itself is a single-dataset directory containing condition subdirs
    direct_conds: dict[str, Path] = {}
    for child in sorted(cases_root.iterdir()):
        if not child.is_dir():
            continue
        lay = _find_layout_in_cond_dir(child)
        if lay is not None:
            direct_conds[child.name] = lay

    if direct_conds and not any(
        any(_find_layout_in_cond_dir(sub) is not None for sub in d.iterdir() if sub.is_dir())
        for d in cases_root.iterdir()
        if d.is_dir() and d.name not in direct_conds
    ):
        discovered[cases_root.name] = direct_conds
    else:
        for ds_dir in sorted(cases_root.iterdir()):
            if not ds_dir.is_dir():
                continue
            conds: dict[str, Path] = {}
            for cond_dir in sorted(ds_dir.iterdir()):
                if not cond_dir.is_dir():
                    continue
                lay = _find_layout_in_cond_dir(cond_dir)
                if lay is not None:
                    conds[cond_dir.name] = lay
            if conds:
                discovered[ds_dir.name] = conds

    # Filter datasets if requested
    if requested_datasets:
        filtered: dict[str, dict[str, Path]] = {}
        for ds in requested_datasets:
            if ds in discovered:
                filtered[ds] = discovered[ds]
        discovered = filtered

    # Filter & order conditions
    out: dict[str, dict[str, Path]] = {}
    for ds, cond_map in discovered.items():
        if requested_conditions:
            keys = [c for c in requested_conditions if c in cond_map]
        else:
            keys = _sort_conditions(list(cond_map.keys()))
        if keys:
            out[ds] = {k: cond_map[k] for k in keys}
    return out


def select_representative_hub(
    cond_payloads: dict[str, dict[str, Any]],
    preferred_vertex: str | None = None,
) -> tuple[Any, dict[str, dict[str, Any]]]:
    """Choose a hub vertex present across all conditions that clearly shows penetration contrast."""
    cond_names = list(cond_payloads.keys())
    common_ids: set[Any] | None = None
    for payload in cond_payloads.values():
        ids = {n["id"] for n in payload.get("nodes", [])}
        common_ids = ids if common_ids is None else (common_ids & ids)
    if not common_ids:
        raise ValueError("No common vertex IDs across conditions.")

    if preferred_vertex is not None:
        target_id: Any = preferred_vertex
        if target_id not in common_ids:
            try:
                as_int = int(preferred_vertex)
                if as_int in common_ids:
                    target_id = as_int
            except ValueError:
                pass
        if target_id not in common_ids:
            raise ValueError(f"Requested vertex {preferred_vertex!r} not found in all conditions.")
        stats = {c: count_vertex_piercings(p, target_id) for c, p in cond_payloads.items()}
        return target_id, stats

    # Pick baseline (prefer greedy) and proposed (prefer A1 / 4-Dir) for penetration contrast ranking
    base_cond = next(
        (c for c in cond_names if "greedy" in c.lower() or c.startswith("A0")),
        cond_names[0],
    )
    prop_cond = next(
        (c for c in cond_names if "4dir" in c.lower() or c.startswith("A1")),
        cond_names[-1],
    )
    base_payload = cond_payloads[base_cond]
    prop_payload = cond_payloads[prop_cond]

    # Degree map from baseline
    deg_map: dict[Any, int] = {nid: 0 for nid in common_ids}
    for e in base_payload.get("hyperedges", []):
        for nid in set(e.get("nodes", [])):
            if nid in deg_map:
                deg_map[nid] += 1

    # Candidate top hubs (check top 40 by degree for speed)
    ranked_ids = sorted(common_ids, key=lambda nid: (-deg_map[nid], str(nid)))
    candidates = [nid for nid in ranked_ids if 4 <= deg_map[nid] <= 18][:40]
    if not candidates:
        candidates = ranked_ids[:30]

    best_id = candidates[0]
    best_score = (-1, -1, -1, -1, "")
    for nid in candidates:
        b_st = count_vertex_piercings(base_payload, nid)
        p_st = count_vertex_piercings(prop_payload, nid)
        pierce_cut = b_st["pierce_count"] - p_st["pierce_count"]
        ideal_deg = 1 if 5 <= deg_map[nid] <= 11 else 0
        score = (
            1 if (b_st["pierce_count"] > 0 and p_st["pierce_count"] == 0) else 0,
            pierce_cut,
            b_st["pierce_count"],
            ideal_deg * 100 + min(deg_map[nid], 12) * 5 + int(b_st["layer_span"]),
            -len(str(nid)),
        )
        if score > best_score:
            best_score = score
            best_id = nid

    stats = {c: count_vertex_piercings(p, best_id) for c, p in cond_payloads.items()}
    return best_id, stats


def capture_batch(shot_specs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Capture all viewer shots in a single offline headless Chrome session."""
    if not shot_specs:
        return []

    with tempfile.TemporaryDirectory(prefix="visnotes_ab_cdp_") as td:
        td_path = Path(td)
        runner_path = td_path / "runner.mjs"
        runner_path.write_text(NODE_BATCH_CAPTURE_MJS, encoding="utf-8")

        prepared = []
        edge_count_cache: dict[str, int] = {}
        for spec in shot_specs:
            la = Path(spec["layout_a"]).resolve()
            if str(la) not in edge_count_cache:
                raw = json.loads(la.read_text(encoding="utf-8-sig"))
                edge_count_cache[str(la)] = len(raw.get("hyperedges", []))
            edges_a = edge_count_cache[str(la)]
            lb_str = None
            edges_b = None
            if spec.get("layout_b"):
                lb = Path(spec["layout_b"]).resolve()
                if str(lb) not in edge_count_cache:
                    raw_b = json.loads(lb.read_text(encoding="utf-8-sig"))
                    edge_count_cache[str(lb)] = len(raw_b.get("hyperedges", []))
                lb_str = str(lb)
                edges_b = edge_count_cache[str(lb)]

            params = dict(spec.get("params", {}))
            prepared.append(
                {
                    "id": spec["id"],
                    "layout_a": str(la),
                    "layout_b": lb_str,
                    "expected_edges_a": edges_a,
                    "expected_edges_b": edges_b,
                    "expect_vertex": "vertex" in params and params["vertex"] is not None,
                    "params": params,
                    "width": int(spec.get("width", 780)),
                    "height": int(spec.get("height", 580)),
                    "dpr": float(spec.get("dpr", 2)),
                    "out": str(Path(spec["out"]).resolve()),
                }
            )

        cfg_path = td_path / "config.json"
        cfg_path.write_text(
            json.dumps({"root": str(ROOT), "shots": prepared}, indent=2),
            encoding="utf-8",
        )
        subprocess.run(["node", str(runner_path), str(cfg_path)], cwd=str(ROOT), check=True)

    # Sanity-check every PNG is non-empty and non-blank
    reports = []
    for spec in shot_specs:
        out_p = Path(spec["out"])
        im = Image.open(out_p).convert("RGB")
        arr = np.asarray(im, dtype=np.float32)
        non_bg = float(np.mean(np.max(np.abs(arr - np.array([248.0, 250.0, 252.0])), axis=-1) > 8.0))
        if non_bg < 0.002:
            raise RuntimeError(f"Captured screenshot appears blank ({non_bg:.4f}): {out_p}")
        reports.append({"id": spec["id"], "out": str(out_p), "size_px": [im.width, im.height], "non_bg": round(non_bg, 4)})
    return reports


def _style_panel_ax(ax, img_path: Path, border_color: str = "#cbd5e1", lw: float = 1.2) -> None:
    im = Image.open(img_path).convert("RGB")
    ax.imshow(im)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(border_color)
        sp.set_linewidth(lw)


def _draw_badge(ax, text: str, bg: str, fg: str = "#ffffff", x: float = 0.02, y: float = 0.97, ha: str = "left") -> None:
    ax.text(
        x,
        y,
        text,
        transform=ax.transAxes,
        ha=ha,
        va="top",
        fontsize=8.2,
        fontweight="bold",
        color=fg,
        bbox=dict(boxstyle="round,pad=0.26", facecolor=bg, edgecolor="none", alpha=0.92),
    )


def compose_overview_sheet(
    sheet_title: str,
    datasets: list[str],
    conditions: list[str],
    overview_lookup: dict[tuple[str, str], dict[str, Any]],
    out_path: Path,
) -> Path:
    """Compose rows=datasets x cols=conditions Global Overview comparison PNG."""
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    n_rows = len(datasets)
    n_cols = len(conditions)
    fig_w = max(7.2, 3.55 * n_cols + 0.8)
    fig_h = max(4.2, 3.15 * n_rows + 1.35)
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=220, facecolor="#ffffff")
    top_margin = 1.0 - (0.85 / fig_h)
    bot_margin = 0.35 / fig_h
    gs = fig.add_gridspec(
        n_rows,
        n_cols,
        wspace=0.06,
        hspace=0.22,
        left=0.04,
        right=0.985,
        top=top_margin,
        bottom=bot_margin,
    )
    fig.text(0.5, 0.985, sheet_title, ha="center", va="top", fontsize=12.5, fontweight="bold", color="#0f172a")
    fig.text(
        0.5,
        0.985 - (0.34 / fig_h),
        "Identical camera (az = 45 deg, el = 35 deg) · 2x DPR · WP3/WP4+ offline WebGL renderer",
        ha="center",
        va="top",
        fontsize=8.6,
        color="#475569",
    )

    for r_idx, ds in enumerate(datasets):
        for c_idx, cond in enumerate(conditions):
            ax = fig.add_subplot(gs[r_idx, c_idx])
            rec = overview_lookup.get((ds, cond))
            if not rec:
                ax.text(0.5, 0.5, "N/A", ha="center", va="center", fontsize=10, color="#94a3b8")
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            flags = rec.get("flags") or {}
            warn = flags.get("outlier_branch_warning") or flags.get("low_canvas_occupancy_warning")
            border_col = "#dc2626" if warn else ("#0f766e" if "4dir" in cond.lower() or cond.startswith("A1") else "#94a3b8")
            _style_panel_ax(ax, Path(rec["image_path"]), border_color=border_col, lw=1.5 if warn else 1.1)

            disp_cond = CONDITION_DISPLAY_LABELS.get(cond, cond)
            if r_idx == 0:
                ax.set_title(disp_cond, fontsize=9.2, fontweight="bold", color="#0f172a", pad=6)
            if c_idx == 0:
                ds_lbl = ds + (" (anon)" if rec.get("anonymized") else "")
                ax.set_ylabel(ds_lbl, fontsize=8.8, fontweight="bold", color="#0f172a", labelpad=6)

            k_val = rec.get("num_layers", "?")
            hull_pct = rec.get("effective_hull_occupancy", 0.0) * 100.0
            oer = rec.get("outlier_expansion_ratio")
            oer_txt = f"{oer:.2f}x" if isinstance(oer, (int, float)) else "-"
            asp = rec.get("screen_aspect_ratio", 0.0)

            _draw_badge(ax, f"K={k_val}", "#0f766e" if not warn else "#b91c1c")
            if flags.get("outlier_branch_warning"):
                _draw_badge(ax, f"Outlier {oer_txt}", "#dc2626", x=0.98, ha="right")
            elif flags.get("low_canvas_occupancy_warning"):
                _draw_badge(ax, f"Low Occ {hull_pct:.0f}%", "#d97706", x=0.98, ha="right")

            ax.set_xlabel(
                f"Hull Occ: {hull_pct:.1f}% · Out.Exp: {oer_txt} · H/W: {asp:.2f}",
                fontsize=7.6,
                color="#334155",
                labelpad=4,
            )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=220, facecolor="#ffffff")
    plt.close(fig)
    return out_path


def compose_1hop_sheet(
    dataset: str,
    vertex_id: Any,
    conditions: list[str],
    one_hop_lookup: dict[tuple[str, str], dict[str, Any]],
    out_path: Path,
    anonymized: bool = False,
) -> Path:
    """Compose 2-row 1-hop comparison sheet:
       Row 0: 1-hop Focus+Context with ?pierce=1 & ?zghost=1
       Row 1: Accordion Z-Expanded (expand=2.0) + Opaque Slabs + ?pierce=1 & ?zghost=1
    """
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    n_cols = len(conditions)
    fig_w = max(7.4, 3.75 * n_cols + 0.7)
    fig_h = 7.4
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=220, facecolor="#ffffff")
    gs = fig.add_gridspec(2, n_cols, wspace=0.055, hspace=0.22, left=0.035, right=0.985, top=0.87, bottom=0.055)

    ds_title = f"{dataset} (Anonymized)" if anonymized else dataset
    fig.text(
        0.5,
        0.975,
        f"1-Hop Focus+Context Comparison — {ds_title} · Hub V_{vertex_id}",
        ha="center",
        va="top",
        fontsize=12.6,
        fontweight="bold",
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.932,
        "Edge-ID color lock (Okabe-Ito 12) · Pierce warning rings (?pierce=1) · Z-slice ghosting (?zghost=1) · az = 45 deg, el = 35 deg, 2x DPR",
        ha="center",
        va="top",
        fontsize=8.6,
        color="#475569",
    )

    row_specs = [
        ("pierce_zghost", "Row 1 · 1-hop (?pierce=1 & ?zghost=1)"),
        ("accordion_opaque", "Row 2 · Accordion 2.0x + Opaque Slabs"),
    ]

    for r_idx, (variant, row_label) in enumerate(row_specs):
        for c_idx, cond in enumerate(conditions):
            ax = fig.add_subplot(gs[r_idx, c_idx])
            rec = one_hop_lookup.get((cond, variant))
            if not rec:
                ax.text(0.5, 0.5, "N/A", ha="center", va="center", fontsize=10, color="#94a3b8")
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            ps = rec.get("pierce_stats") or {}
            p_cnt = ps.get("pierce_count", 0)
            span = ps.get("layer_span", "-")
            has_pierce = isinstance(p_cnt, int) and p_cnt > 0
            border_col = "#dc2626" if has_pierce else "#0f766e"
            _style_panel_ax(ax, Path(rec["image_path"]), border_color=border_col, lw=1.4)

            if r_idx == 0:
                ax.set_title(CONDITION_DISPLAY_LABELS.get(cond, cond), fontsize=9.2, fontweight="bold", color="#0f172a", pad=6)
            if c_idx == 0:
                ax.set_ylabel(row_label, fontsize=8.2, fontweight="bold", color="#334155", labelpad=6)

            badge_txt = f"Pierces: {p_cnt} (Span {span})"
            _draw_badge(ax, badge_txt, "#dc2626" if has_pierce else "#0f766e")

            sv = rec.get("visibility_ratio_strict")
            fcr = rec.get("empirical_wcag_focus_median_cr")
            sb = rec.get("focus_mean_sobel_sharpness")
            if isinstance(sv, (int, float)) and isinstance(fcr, (int, float)):
                sub = f"Vis: {sv*100:.1f}% · Focus CR: {fcr:.2f}:1 · Sobel: {sb:.1f}"
            else:
                sub = f"Hull Occ: {rec.get('effective_hull_occupancy', 0.0)*100:.1f}% · Span: {span}"
            ax.set_xlabel(sub, fontsize=7.6, color="#334155", labelpad=4)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=220, facecolor="#ffffff")
    plt.close(fig)
    return out_path


def compose_blind_review_sheet(
    dataset: str,
    mode_tag: str,
    ordered_slots: list[tuple[str, Path]],
    out_path: Path,
    anonymized: bool = False,
) -> Path:
    """Compose anonymous blind-review sheet labeled ONLY with M1..Mk (zero method leakage)."""
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    n_cols = len(ordered_slots)
    fig_w = max(7.2, 3.65 * n_cols + 0.6)
    fig_h = 4.35
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=220, facecolor="#ffffff")
    gs = fig.add_gridspec(1, n_cols, wspace=0.055, left=0.025, right=0.985, top=0.82, bottom=0.08)

    ds_title = f"{dataset} (Anonymized)" if anonymized else dataset
    fig.text(
        0.5,
        0.965,
        f"Blind Visual Review Sheet ({mode_tag}) — {ds_title}",
        ha="center",
        va="top",
        fontsize=12.4,
        fontweight="bold",
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.90,
        "Methods are randomly permuted and masked as M1..Mk. Rate overall clarity, spatial balance, and readability before consulting blind_review_key.json.",
        ha="center",
        va="top",
        fontsize=8.3,
        color="#475569",
    )

    for idx, (code, img_path) in enumerate(ordered_slots):
        ax = fig.add_subplot(gs[0, idx])
        _style_panel_ax(ax, img_path, border_color="#64748b", lw=1.15)
        ax.set_title(code, fontsize=11.0, fontweight="bold", color="#0f172a", pad=6)
        _draw_badge(ax, code, "#334155")
        ax.set_xlabel("Score (1-5): ____  Notes: ____________", fontsize=7.6, color="#64748b", labelpad=5)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=220, facecolor="#ffffff")
    plt.close(fig)
    return out_path


def run_gallery(
    input_dir: Path,
    out_dir: Path,
    datasets: list[str] | None = None,
    conditions: list[str] | None = None,
    vertex_override: str | None = None,
    blind_seed: int = 20260410,
    dpr: float = 2.0,
    expand_val: float = 2.0,
    anonymize_all: bool = False,
    skip_1hop: bool = False,
    reuse_shots: bool = False,
) -> dict[str, Any]:
    """End-to-end gallery generation + automated visual scoring pipeline."""
    discovered = discover_cases(input_dir, requested_datasets=datasets, requested_conditions=conditions)
    if not discovered:
        raise FileNotFoundError(f"No valid layout.json cases found under: {input_dir}")

    out_dir = out_dir.resolve()
    raw_dir = out_dir / "raw_shots"
    sheets_dir = out_dir / "sheets"
    blind_dir = out_dir / "blind_review"
    raw_dir.mkdir(parents=True, exist_ok=True)
    sheets_dir.mkdir(parents=True, exist_ok=True)
    blind_dir.mkdir(parents=True, exist_ok=True)

    # Pre-load payloads and choose representative hub vertex per dataset
    payloads: dict[str, dict[str, dict[str, Any]]] = {}
    hub_choices: dict[str, Any] = {}
    hub_pierce_stats: dict[str, dict[str, dict[str, Any]]] = {}
    for ds, cond_map in discovered.items():
        payloads[ds] = {c: json.loads(p.read_text(encoding="utf-8-sig")) for c, p in cond_map.items()}
        if not skip_1hop:
            vid, pstats = select_representative_hub(payloads[ds], preferred_vertex=vertex_override)
            hub_choices[ds] = vid
            hub_pierce_stats[ds] = pstats

    # Plan all headless Chrome shots in one unified batch
    shot_specs: list[dict[str, Any]] = []
    manifest_overviews: list[dict[str, Any]] = []
    manifest_1hops: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="visnotes_ab_fo_") as fo_td:
        fo_root = Path(fo_td)

        for ds, cond_map in discovered.items():
            anon = _should_anonymize(ds, force_all=anonymize_all)
            common_params: dict[str, Any] = {
                "theme": "light",
                "az": "45",
                "el": "35",
                "chromeless": "1",
                "cues": "1",
                "lang": "en",
            }
            if anon:
                common_params["anonymize"] = "1"

            for cond, layout_p in cond_map.items():
                # 1) Global overview shot
                ov_out = raw_dir / ds / f"{cond}_overview.png"
                shot_specs.append(
                    {
                        "id": f"{ds}__{cond}__overview",
                        "layout_a": layout_p,
                        "params": {**common_params, "style": "fill"},
                        "width": 780,
                        "height": 580,
                        "dpr": dpr,
                        "out": ov_out,
                    }
                )
                manifest_overviews.append(
                    {
                        "dataset": ds,
                        "condition": cond,
                        "label": CONDITION_DISPLAY_LABELS.get(cond, cond),
                        "layout_path": str(layout_p),
                        "image_path": str(ov_out),
                        "anonymized": anon,
                        "theme": "light",
                    }
                )

                if skip_1hop:
                    continue

                hub_id = hub_choices[ds]
                # 2) Focus-Only ground-truth shot for exact Visibility Ratio & WCAG Contrast
                fo_payload = make_focus_only_layout(payloads[ds][cond], hub_id)
                fo_json = fo_root / f"{ds}__{cond}__focus_only.json"
                fo_json.write_text(json.dumps(fo_payload, ensure_ascii=False), encoding="utf-8")
                fo_out = raw_dir / ds / f"{cond}_1hop_focus_only.png"
                shot_specs.append(
                    {
                        "id": f"{ds}__{cond}__1hop_focus_only",
                        "layout_a": fo_json,
                        "params": {
                            **common_params,
                            "style": "focus",
                            "vertex": str(hub_id),
                            "focuszoom": "1",
                            "zghost": "1",
                        },
                        "width": 780,
                        "height": 580,
                        "dpr": dpr,
                        "out": fo_out,
                    }
                )

                # 3) 1-hop full Focus+Context with ?pierce=1 & ?zghost=1
                h1_out = raw_dir / ds / f"{cond}_1hop_pierce_zghost.png"
                shot_specs.append(
                    {
                        "id": f"{ds}__{cond}__1hop_pierce_zghost",
                        "layout_a": layout_p,
                        "params": {
                            **common_params,
                            "style": "focus",
                            "vertex": str(hub_id),
                            "focuszoom": "1",
                            "pierce": "1",
                            "zghost": "1",
                        },
                        "width": 780,
                        "height": 580,
                        "dpr": dpr,
                        "out": h1_out,
                    }
                )
                manifest_1hops.append(
                    {
                        "dataset": ds,
                        "condition": cond,
                        "label": CONDITION_DISPLAY_LABELS.get(cond, cond),
                        "variant": "pierce_zghost",
                        "vertex_id": hub_id,
                        "layout_path": str(layout_p),
                        "full_image_path": str(h1_out),
                        "focus_only_image_path": str(fo_out),
                        "anonymized": anon,
                        "theme": "light",
                    }
                )

                # 4) 1-hop Accordion Z-Expanded + Opaque Slabs + ?pierce=1 & ?zghost=1
                h2_fo_out = raw_dir / ds / f"{cond}_1hop_accordion_focus_only.png"
                h2_out = raw_dir / ds / f"{cond}_1hop_accordion_opaque.png"
                shot_specs.append(
                    {
                        "id": f"{ds}__{cond}__1hop_accordion_focus_only",
                        "layout_a": fo_json,
                        "params": {
                            **common_params,
                            "style": "focus",
                            "vertex": str(hub_id),
                            "focuszoom": "1",
                            "zghost": "1",
                            "expand": f"{expand_val:.2f}",
                            "opaque": "1",
                        },
                        "width": 780,
                        "height": 580,
                        "dpr": dpr,
                        "out": h2_fo_out,
                    }
                )
                shot_specs.append(
                    {
                        "id": f"{ds}__{cond}__1hop_accordion_opaque",
                        "layout_a": layout_p,
                        "params": {
                            **common_params,
                            "style": "focus",
                            "vertex": str(hub_id),
                            "focuszoom": "1",
                            "pierce": "1",
                            "zghost": "1",
                            "expand": f"{expand_val:.2f}",
                            "opaque": "1",
                        },
                        "width": 780,
                        "height": 580,
                        "dpr": dpr,
                        "out": h2_out,
                    }
                )
                manifest_1hops.append(
                    {
                        "dataset": ds,
                        "condition": cond,
                        "label": CONDITION_DISPLAY_LABELS.get(cond, cond),
                        "variant": "accordion_opaque",
                        "vertex_id": hub_id,
                        "layout_path": str(layout_p),
                        "full_image_path": str(h2_out),
                        "focus_only_image_path": str(h2_fo_out),
                        "anonymized": anon,
                        "theme": "light",
                    }
                )

        if reuse_shots:
            missing_specs = [s for s in shot_specs if not Path(s["out"]).is_file()]
            capture_reports = capture_batch(missing_specs) if missing_specs else []
        else:
            capture_reports = capture_batch(shot_specs)

    manifest = {
        "schema_version": "visnotes_ab_gallery_manifest_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_experiment_dir": str(input_dir.resolve()),
        "camera": {"az_deg": 45, "el_deg": 35, "dpr": dpr, "expand": expand_val},
        "datasets": list(discovered.keys()),
        "hub_vertices": {k: v for k, v in hub_choices.items()},
        "overview_captures": manifest_overviews,
        "one_hop_captures": manifest_1hops,
        "capture_reports": capture_reports,
    }
    manifest_path = out_dir / "gallery_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Run automated perceptual & global aesthetic evaluation
    eval_summary = evaluate_gallery_manifest(manifest)
    eval_paths = write_evaluation_summary(eval_summary, out_dir)

    overview_lookup = {(r["dataset"], r["condition"]): r for r in eval_summary["overview_metrics"]}
    one_hop_by_ds: dict[str, dict[tuple[str, str], dict[str, Any]]] = {}
    for r in eval_summary["one_hop_metrics"]:
        one_hop_by_ds.setdefault(r["dataset"], {})[(r["condition"], r["variant"])] = r

    # Collect union of conditions preserving canonical order
    all_conds = _sort_conditions(list({c for cmap in discovered.values() for c in cmap}))
    all_ds = list(discovered.keys())
    generated_sheets: dict[str, list[str]] = {"overview": [], "one_hop": [], "blind_review": []}

    # 1) Overview comparison sheet(s)
    med_ds = [d for d in DEFAULT_MEDIUM_DATASETS if d in discovered]
    den_ds = [d for d in DEFAULT_DENSE_DATASETS if d in discovered]
    if med_ds and den_ds:
        p_med = compose_overview_sheet(
            "Global Overview Comparison — Medium-Scale Datasets",
            med_ds,
            all_conds,
            overview_lookup,
            sheets_dir / "overview_comparison_medium.png",
        )
        p_den = compose_overview_sheet(
            "Global Overview Comparison — Dense / High-Overlap Datasets",
            den_ds,
            all_conds,
            overview_lookup,
            sheets_dir / "overview_comparison_dense.png",
        )
        generated_sheets["overview"].extend([str(p_med), str(p_den)])
    else:
        p_all = compose_overview_sheet(
            "Global Overview Comparison",
            all_ds,
            all_conds,
            overview_lookup,
            sheets_dir / "overview_comparison_all.png",
        )
        generated_sheets["overview"].append(str(p_all))

    # 2) 1-hop comparison sheet(s)
    if not skip_1hop:
        for ds in all_ds:
            ds_conds = list(discovered[ds].keys())
            p_1h = compose_1hop_sheet(
                ds,
                hub_choices[ds],
                ds_conds,
                one_hop_by_ds.get(ds, {}),
                sheets_dir / f"one_hop_comparison_{ds}.png",
                anonymized=_should_anonymize(ds, force_all=anonymize_all),
            )
            generated_sheets["one_hop"].append(str(p_1h))

    # 3) Blind visual review anonymous sheets + separate mapping key JSON
    rng = random.Random(blind_seed)
    blind_key: dict[str, Any] = {
        "schema_version": "visnotes_ab_blind_review_key_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "blind_seed": blind_seed,
        "datasets": {},
    }
    for ds in all_ds:
        ds_conds = list(discovered[ds].keys())
        anon = _should_anonymize(ds, force_all=anonymize_all)

        # Overview blind sheet
        perm_ov = list(ds_conds)
        rng.shuffle(perm_ov)
        ov_slots = [(f"M{i + 1}", Path(overview_lookup[(ds, c)]["image_path"])) for i, c in enumerate(perm_ov)]
        ov_blind_path = compose_blind_review_sheet(
            ds,
            "Global Overview",
            ov_slots,
            blind_dir / f"blind_overview_{ds}.png",
            anonymized=anon,
        )
        generated_sheets["blind_review"].append(str(ov_blind_path))

        ds_key_entry: dict[str, Any] = {
            "anonymized_labels": anon,
            "overview_sheet": str(ov_blind_path),
            "overview_sheet_sha256": _sha256_file(ov_blind_path),
            "overview_mapping": {f"M{i + 1}": c for i, c in enumerate(perm_ov)},
        }

        if not skip_1hop:
            perm_1h = list(ds_conds)
            rng.shuffle(perm_1h)
            h1_map = one_hop_by_ds.get(ds, {})
            h1_slots = [(f"M{i + 1}", Path(h1_map[(c, "pierce_zghost")]["image_path"])) for i, c in enumerate(perm_1h)]
            h1_blind_path = compose_blind_review_sheet(
                ds,
                f"1-Hop Hub V_{hub_choices[ds]}",
                h1_slots,
                blind_dir / f"blind_1hop_{ds}.png",
                anonymized=anon,
            )
            generated_sheets["blind_review"].append(str(h1_blind_path))
            ds_key_entry["one_hop_vertex_id"] = hub_choices[ds]
            ds_key_entry["one_hop_sheet"] = str(h1_blind_path)
            ds_key_entry["one_hop_sheet_sha256"] = _sha256_file(h1_blind_path)
            ds_key_entry["one_hop_mapping"] = {f"M{i + 1}": c for i, c in enumerate(perm_1h)}

        blind_key["datasets"][ds] = ds_key_entry

    blind_key_path = blind_dir / "blind_review_key.json"
    blind_key_path.write_text(json.dumps(blind_key, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    result = {
        "manifest": str(manifest_path),
        "blind_review_key": str(blind_key_path),
        "evaluation": {k: str(v) for k, v in eval_paths.items()},
        "sheets": generated_sheets,
        "hub_vertices": hub_choices,
    }
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Render overview, 1-hop (?pierce=1, ?zghost=1, Accordion), and blind-review comparison galleries."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        required=True,
        help="Experiment output directory (e.g. results/experiments/visnotes_ab_comparison_01)",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Output directory for gallery sheets, blind review, and visual_eval_summary.{json,csv,md}",
    )
    parser.add_argument("--datasets", nargs="*", default=None, help="Optional subset of dataset names")
    parser.add_argument("--conditions", nargs="*", default=None, help="Optional ordered subset of condition names")
    parser.add_argument("--vertex", type=str, default=None, help="Optional hub vertex ID override for 1-hop sheets")
    parser.add_argument("--blind-seed", type=int, default=20260410, help="Deterministic RNG seed for blind review M1..Mk")
    parser.add_argument("--dpr", type=float, default=2.0, help="Device pixel ratio (default: 2.0)")
    parser.add_argument("--expand", type=float, default=2.0, help="Accordion Z-expand multiplier (default: 2.0)")
    parser.add_argument("--anonymize-all", action="store_true", help="Force ?anonymize=1 on all datasets")
    parser.add_argument("--skip-1hop", action="store_true", help="Only render global overview & blind overview sheets")
    parser.add_argument("--reuse-shots", action="store_true", help="Reuse existing raw PNG captures if present")
    args = parser.parse_args(argv)

    run_gallery(
        input_dir=args.input_dir,
        out_dir=args.out_dir,
        datasets=args.datasets,
        conditions=args.conditions,
        vertex_override=args.vertex,
        blind_seed=args.blind_seed,
        dpr=args.dpr,
        expand_val=args.expand,
        anonymize_all=args.anonymize_all,
        skip_1hop=args.skip_1hop,
        reuse_shots=args.reuse_shots,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
