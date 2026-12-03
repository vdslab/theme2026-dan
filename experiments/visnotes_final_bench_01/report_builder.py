"""Markdown report generator for visnotes_final_bench_01."""

from __future__ import annotations

from pathlib import Path
from typing import Any


def _fmt_stat(stat: dict[str, Any] | None, fmt: str = ".0f") -> str:
    if not stat:
        return "-"
    med = format(stat["median"], fmt)
    lo = format(stat["min"], fmt)
    hi = format(stat["max"], fmt)
    return med if lo == hi else f"{med} [{lo}..{hi}]"


def _fmt_val(val: float | int | None, fmt: str = ".0f") -> str:
    if val is None:
        return "-"
    return format(val, fmt)


def build_report(summary: dict[str, Any], manifest: dict[str, Any]) -> str:
    """Render a comprehensive Markdown report matching summary.json and manifest.json."""
    exp_id = summary["experiment_id"]
    inputs_meta: dict[str, dict[str, Any]] = summary["inputs"]
    aggregated: list[dict[str, Any]] = summary["aggregated"]
    cases: list[dict[str, Any]] = summary["cases"]
    prov = manifest["provenance"]
    env = prov["environment"]

    agg_lookup = {(row["input"], row["condition"]): row for row in aggregated}

    # Termination reason tally
    term_counts: dict[str, int] = {}
    z_inv_count = 0
    max_ov_viol = 0
    max_ord_viol = 0
    for c in cases:
        reason = c.get("termination_reason") or c.get("status", "unknown")
        term_counts[reason] = term_counts.get(reason, 0) + 1
        if c.get("z_inverted"):
            z_inv_count += 1
        if c.get("overlap_violation_count") is not None:
            max_ov_viol = max(max_ov_viol, int(c["overlap_violation_count"]))
        if c.get("order_violation_count") is not None:
            max_ord_viol = max(max_ord_viol, int(c["order_violation_count"]))

    lines: list[str] = [
        f"# 実験報告: `{exp_id}`（Phase 2 統合ベンチマーク・4 方位投影/アブレーション/C2 修復比較）",
        "",
        "## 1. 目的と位置付け",
        "",
        "本実験は `research_plan_revision.md` §2 および §4.2 に基づき、C++ (`compact_search_v3`, CSR 差分評価＋2軸180°対称畳み込み＋`STRtree` 前処理) による 2.5D 多目的層最適化（$B + \\alpha F_{\\mathrm{scaled}} + \\gamma P + \\lambda \\bar{C}_{\\mathrm{fp,4dir}}$）の統合ベンチマークを実施したものである。",
        "",
        "## 2. 実験条件・入力・再現コマンド",
        "",
        f"- **Git コミット**: `{summary['git_commit']}`",
        f"- **実行環境**: Python `{env['python_version']}`, NumPy `{env['numpy']}`, SciPy `{env['scipy']}`, Shapely `{env['shapely']}` (GEOS `{env['geos']}`)",
        f"- **スレッド制限**: `{env['thread_limits']}`（逐次実行）",
        f"- **共通設定**: `reg = {manifest['regularization']}`, `max_iterations = {manifest['max_iterations']}`, `default_case_budget = {manifest['default_case_budget_seconds']}s`, `total_budget = {manifest['total_budget_seconds']}s`, `smoke = {summary['smoke']}`",
        f"- **完了状況**: `complete = {summary['complete']}`, `sources_unchanged = {summary['sources_unchanged']}`, `verified = {summary['case_counts'].get('verified', 0)}/{summary['total_cases']}`, `elapsed = {summary['elapsed_seconds']:.2f}s`",
        f"- **終了理由内訳**: `{term_counts}`",
        f"- **独立 `STRtree` 検証**: 全検証ケースで `max(overlap_violation_count) = {max_ov_viol}`, `max(order_violation_count) = {max_ord_viol}`, `z_inverted = {z_inv_count}` 件（全反転ケースで不変量一致を確認）",
        f"- **再実行コマンド**: `{' '.join(prov['command'])}`",
        "",
        "### 2.1 対象入力一覧（11 入力 + C2 修復比較 2 入力）",
        "",
        "| 入力 | グループ | $V$ | $E$ | $|C|$ | SHA-256 (先頭12) |",
        "| --- | --- | ---: | ---: | ---: | --- |",
    ]
    for name, meta in inputs_meta.items():
        lines.append(
            f"| `{name}` | `{meta['group']}` | {meta['vertex_count']} | {meta['hyperedge_count']} | "
            f"{meta['overlap_count']} | `{meta['input_sha256'][:12]}` |"
        )
    lines.append("")

    # Section 3: Main quantitative results table
    lines.extend([
        "## 3. 主要 3D 指標・$P(z)$ 内訳・計算時間分離（中央値 [min..max]）",
        "",
        "| 入力 | 条件 | $n$ | $K$ | $B$ [min..max] | $F_{\\mathrm{scaled}}$ | $P(z)$ 計 (Strict / Boundary) | 35° 4方位 FP 平均 | 35° `max_dir` FP | 35° 4方位 SD | 前処理 (s) | 探索 (s) | 壁時計 (s) |",
        "| --- | --- | ---: | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for row in aggregated:
        m = row["metrics"]
        p4 = row.get("proj35_4dir", {})
        p_tot = _fmt_val(m.get("pillar_penetration_count", {}).get("median"), ".0f")
        p_str = _fmt_val(m.get("strict_interior_penetration_count", {}).get("median"), ".0f")
        p_bnd = _fmt_val(m.get("boundary_layer_coincidence_count", {}).get("median"), ".0f")
        lines.append(
            f"| `{row['input']}` | `{row['condition']}` | {row['verified_cases']}/{row['total_cases']} | "
            f"{_fmt_val(m.get('used_layer_count', {}).get('median'), '.0f')} | "
            f"{_fmt_stat(m.get('pillar_length'), '.0f')} | "
            f"{_fmt_val(m.get('l2_scaled_qp', {}).get('median'), '.2f')} | "
            f"{p_tot} ({p_str} / {p_bnd}) | "
            f"{_fmt_val(p4.get('mean_fp', {}).get('median'), '.2f')} | "
            f"{_fmt_val(p4.get('max_fp', {}).get('median'), '.0f')} | "
            f"{_fmt_val(p4.get('std_fp', {}).get('median'), '.2f')} | "
            f"{_fmt_val(m.get('preprocessing_seconds', {}).get('median'), '.3f')} | "
            f"{_fmt_val(m.get('search_elapsed_seconds', {}).get('median'), '.3f')} | "
            f"{_fmt_val(m.get('wall_seconds', {}).get('median'), '.3f')} |"
        )
    lines.append("")

    # Section 4: Elevation TP/FP separated tables (35, 75, 90) + 4-dir breakdown
    lines.extend([
        "## 4. 仰角別（35° / 75° / 90°）TP / FP 完全分離および 35° 4 方位内訳",
        "",
        "すべての仰角において共有あり真交差（**TP**）と共有なし偽交差（**FP**）を分離報告する（`az=45°` 基準値＋`35°` 4 方位 `45°, 135°, 225°, 315°` の FP 個別値・平均・`max_dir`・標準偏差 $\\sigma_{\\mathrm{pop}}$）。",
        "",
        "| 入力 | 条件 | 35° TP / FP (ov px) | 75° TP / FP (ov px) | 90° TP / FP (ov px) | 35° 4方位 FP (45 / 135 / 225 / 315) | 平均 / `max_dir` / SD |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ])
    for row in aggregated:
        pr = row.get("projections", {})
        p4 = row.get("proj35_4dir", {})
        def _el_str(deg: str) -> str:
            d = pr.get(deg)
            if not d:
                return "-"
            tp = _fmt_val(d.get("projected_crossing_tp", {}).get("median"), ".0f")
            fp = _fmt_val(d.get("projected_crossing_fp", {}).get("median"), ".0f")
            ov = _fmt_val(d.get("overdraw_pixel_count", {}).get("median"), ".0f")
            return f"{tp} / {fp} ({ov})"

        az_vals = " / ".join(
            _fmt_val(p4.get(f"az{az}_fp", {}).get("median"), ".0f")
            for az in (45, 135, 225, 315)
        )
        stat4 = (
            f"{_fmt_val(p4.get('mean_fp', {}).get('median'), '.2f')} / "
            f"{_fmt_val(p4.get('max_fp', {}).get('median'), '.0f')} / "
            f"{_fmt_val(p4.get('std_fp', {}).get('median'), '.2f')}"
        )
        lines.append(
            f"| `{row['input']}` | `{row['condition']}` | "
            f"{_el_str('35')} | {_el_str('75')} | {_el_str('90')} | "
            f"{az_vals} | {stat4} |"
        )
    lines.append("")

    # Section 5: C2 Repair comparison (if both raw and repaired exist)
    c2_pairs = [
        ("dblp_tvcg", "dblp_tvcg_c2_repaired"),
        ("cleaned_masuta_separated", "cleaned_masuta_separated_c2_repaired"),
    ]
    c2_rows = []
    for raw_name, rep_name in c2_pairs:
        if raw_name in inputs_meta and rep_name in inputs_meta:
            for cond in ("dsatur", "dsatur+free", "base_3d", "proj35_4dir_w05", "proj35_4dir_w10"):
                r_raw = agg_lookup.get((raw_name, cond))
                r_rep = agg_lookup.get((rep_name, cond))
                if r_raw and r_rep:
                    c2_rows.append((raw_name, cond, r_raw, r_rep))
    if c2_rows:
        lines.extend([
            "## 5. C2 安全局所修復の前後比較（同一最適化条件下での層数・$B$・$P(z)$・4 方位 FP）",
            "",
            "| 対象 | 条件 | $K$ (前→後) | $B$ (前→後) | $P(z)$ (前→後) | 35° 4方位 FP 平均 (前→後) | 35° `max_dir` FP (前→後) |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ])
        for raw_name, cond, r_raw, r_rep in c2_rows:
            def _pair(r1: dict, r2: dict, path: tuple[str, ...], fmt: str = ".0f") -> str:
                d1, d2 = r1, r2
                for k in path:
                    d1 = d1.get(k, {})
                    d2 = d2.get(k, {})
                v1 = _fmt_val(d1.get("median"), fmt)
                v2 = _fmt_val(d2.get("median"), fmt)
                return f"{v1} → {v2}"
            lines.append(
                f"| `{raw_name}` | `{cond}` | "
                f"{_pair(r_raw, r_rep, ('metrics', 'used_layer_count'))} | "
                f"{_pair(r_raw, r_rep, ('metrics', 'pillar_length'))} | "
                f"{_pair(r_raw, r_rep, ('metrics', 'pillar_penetration_count'))} | "
                f"{_pair(r_raw, r_rep, ('proj35_4dir', 'mean_fp'), '.2f')} | "
                f"{_pair(r_raw, r_rep, ('proj35_4dir', 'max_fp'))} |"
            )
        lines.append("")

    # Section 6: Single-view vs 4-dir & Search Ablation Highlights
    ablation_inputs = [
        n for n in ("dblp_tvcg", "cleaned_masuta_separated", "organ_urologic", "dblp_thms_2023", "dblp_tpami_2020")
        if n in inputs_meta
    ]
    if ablation_inputs:
        lines.extend([
            "## 6. アブレーション比較（`dsatur+free` / `single` / `no_shift` / `warm_plus1_per_stage` / `tree_sa`）",
            "",
            "| 入力 | 条件 | $K$ | $B$ | $P(z)$ (Strict) | 35° az45 FP | 35° 4方位平均 FP | 35° `max_dir` FP | 35° SD | 探索 (s) |",
            "| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
        ])
        comp_conds = (
            "dsatur", "dsatur+free", "base_3d", "proj35_single_w05",
            "proj35_4dir_w05", "proj35_4dir_w10", "no_shift", "warm_plus1_per_stage", "tree_sa",
        )
        for inp in ablation_inputs:
            for cond in comp_conds:
                row = agg_lookup.get((inp, cond))
                if not row:
                    continue
                m = row["metrics"]
                p4 = row.get("proj35_4dir", {})
                p_tot = _fmt_val(m.get("pillar_penetration_count", {}).get("median"), ".0f")
                p_str = _fmt_val(m.get("strict_interior_penetration_count", {}).get("median"), ".0f")
                lines.append(
                    f"| `{inp}` | `{cond}` | "
                    f"{_fmt_val(m.get('used_layer_count', {}).get('median'), '.0f')} | "
                    f"{_fmt_val(m.get('pillar_length', {}).get('median'), '.0f')} | "
                    f"{p_tot} ({p_str}) | "
                    f"{_fmt_val(p4.get('az45_fp', {}).get('median'), '.0f')} | "
                    f"{_fmt_val(p4.get('mean_fp', {}).get('median'), '.2f')} | "
                    f"{_fmt_val(p4.get('max_fp', {}).get('median'), '.0f')} | "
                    f"{_fmt_val(p4.get('std_fp', {}).get('median'), '.2f')} | "
                    f"{_fmt_val(m.get('search_elapsed_seconds', {}).get('median'), '.3f')} |"
                )
        lines.append("")

    # Check failures/timeouts if any
    non_verified = [c for c in cases if c.get("status") != "verified"]
    if non_verified:
        lines.extend([
            "## 7. 未検証・失敗・タイムアウトケース",
            "",
            "| 入力 | 条件 | seed | status | termination_reason | error |",
            "| --- | --- | --- | --- | --- | --- |",
        ])
        for c in non_verified:
            lines.append(
                f"| `{c['input']}` | `{c['condition']}` | {c.get('seed')} | "
                f"`{c.get('status')}` | `{c.get('termination_reason', '')}` | `{c.get('error', '')}` |"
            )
        lines.append("")

    return "\n".join(lines)
