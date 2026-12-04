# Phase 3 監査報告: `visnotes_phase3_gate`（2026-12-14 Go / No-Go 判定）

## 0. 総合判定サマリー

- **実験 ID**: `visnotes_phase3_gate`
- **判定対象**: [research_plan_revision.md](../../../research_plan_revision.md) §4.2「2026-12-14 厳格 Go / No-Go 判定基準（全 5 条件）」
- **総合ステータス**: **`GO`**（2026-12-04 時点 `--require-full-phase4` 再監査にて、**全 5 条件 PASS**。Phase 4 成果物の 6 ページ英語 PDF および 1 分補足動画も完了・統合済み）
- **監査スクリプト / 構造化結果**: [run_audit.py](../../../experiments/visnotes_phase3_gate/run_audit.py) / [audit.json](audit.json)
- **esa 実験報告**: https://vdslab.esa.io/posts/9338

| No. | 判定基準（§4.2） | 判定 | 要約根拠（プログラム監査実測値） |
| --- | --- | --- | --- |
| 1 | **C1-C++ 達成** | **PASS** | `cleaned_masuta_separated` `proj35_4dir_w10` 探索 `0.858s`（`<= 2.0s`）、非ゼロ FP 12 入力の `max_dir` FP 比中央値 `0.8931x`（`base_mean_fp >= 5.0` の 11 入力で `0.9000x`）、全 `344 / 344` ケースで TP/FP 分離・4 方位統計出力済み |
| 2 | **MILP 強化達成** | **PASS** | 小規模 3 例 `0.00%` 厳密解、`organ_hematolymphoid` ($E=24$) で `root_lp: 0.001 -> 78.729`, Solver/Cert Gap `97.71%/97.01% -> 21.36%/17.21%`、`organ_urologic` `30.00%`（`proj4: 29.36%`）、`organ_gynecologic` `27.76%`、`dblp_tpami` `1.52%` |
| 3 | **公開データ凍結・計測完了** | **PASS** | `dblp_tvcg`＋CC0 1.0 新規公開 3 件（`dblp_tor_2020`, `dblp_thms_2023`, `dblp_tpami_2020` $E=947$）の固定 XY 凍結・`STRtree` 高速化（`2.38x〜6.59x`）・全 13 入力 SHA-256 一致・`344 / 344` ケース完走（違反 `0`） |
| 4 | **C2 安全性実証完了** | **PASS** | `visnotes_c2_repair_01` 全 4 対象で $\Delta C = 0$・$\Delta K = 0$・彩色競合 `0`・悪化面 `0`・新規非メンバー包含 `0`・`min_node_dist > 0`（`0.0 -> 1.0e-4`）を検証、修復後入力の C1 ベンチでも破綻なし |
| 5 | **C3 整合完了** | **PASS** | `pad = 0.02 * xy_span` 統一（`87` 辺整合）、`three@0.180.0` 同梱（外部 CDN 0）、1-hop XY 100% 保存・共有 Z 100% 一致・Fig. 1〜5 完備に加え、[paper/build/main.pdf](../../../paper/build/main.pdf)（6 ページ）および [paper/video/visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4)（60.0 秒）の実装・独立検証を完了 |

---

## 1. 監査の目的・対象・実行条件

### 1.1 目的
[research_plan_revision.md](../../../research_plan_revision.md) §4.2 に定められた 5 項目の Go / No-Go 判定基準について、Phase 1〜2 で凍結されたコード・入力・実験 JSON・図表成果物・ビューア資産をプログラム（`run_audit.py`）によって直接照合・再計算し、Phase 4（6 ページ論文執筆・1 分補足動画収録）へ進むための客観的根拠を確定する。

### 1.2 比較手法・入力・予算・終了条件（凍結成果物の監査対象）
- **C1 統合ベンチマーク（[visnotes_final_bench_01](../../../results/experiments/visnotes_final_bench_01/summary.json)）**:
  - 比較手法：`greedy-input`, `greedy-size`, `greedy-degree`, `dsatur`, `dsatur+free`, `base_3d`, `proj35_4dir_w05`, `proj35_4dir_w10`, `proj35_single_w05`, `no_shift`, `warm_plus1_per_stage`, `tree_sa`
  - 入力：13 入力（`masuta` 系 4、`public` 6、`legacy` 1、`c2_repaired` 2）、seed `0..4`（決定論的初期化は単一実行、`tree_sa` は `0..2`）
  - 予算・終了状況：1 ケース上限 `90.0s` / 全体予算 `3600.0s`、実測 `2086.66s`、`complete = True`, `sources_unchanged = True`, `interrupted = False`, `344 / 344` ケース `verified`
- **MILP 厳密下界（[visnotes_milp_probe_01](../../../results/experiments/visnotes_milp_probe_01/summary.json)）**:
  - 比較手法：`legacy_ext_g0` vs `ablation_ext_cuts_g025`, `enh_cgl_g025_incl`, `enh_cgl_g025_strict`, `enh_cgl_g025_proj4`, `enh_cgl_g025_p4`
  - 入力：小規模 3 例（`four-path`, `five-cycle`, `six-mixed`）＋中規模 4 例（`organ_hematolymphoid`, `organ_urologic`, `organ_gynecologic`, `dblp_tpami`）、予算 `15〜90s`
- **C2 安全局所修復（[visnotes_c2_repair_01](../../../results/experiments/visnotes_c2_repair_01/summary.json)）**:
  - 入力：4 対象（`cleaned_masuta_separated`, `cleaned_masuta`, `dblp_tvcg`, `original`）、各 `35.0s`・`shape_tolerance = 0.0`
- **C3 ビューア・反実仮想（[c3_counterfactual.json](../../../results/experiments/visnotes_final_bench_01/c3_counterfactual.json)）**:
  - 比較手法：独立 1-hop DSatur 再配置 vs 大域共有 Z 固定＋局所強調（`greedy-input`, `base`, `proj35_4dir_w10`）
  - 入力：`dblp_tvcg`（`6` ハブ / `15` ペア）、`cleaned_masuta_separated`（`5` ハブ / `10` ペア）

### 1.3 再実行コマンド

```powershell
C:\Users\shink\evico\layered-hyper-graph-visualization\.venv\Scripts\python.exe -B experiments/visnotes_phase3_gate/run_audit.py
```

Phase 4 の 6p PDF と 1 分補足動画が生成された後は、`--require-full-phase4` を付けて最終ゲート閉鎖を確認できる：

```powershell
C:\Users\shink\evico\layered-hyper-graph-visualization\.venv\Scripts\python.exe -B experiments/visnotes_phase3_gate/run_audit.py --require-full-phase4
```

---

## 2. 基準別 プログラム監査結果

### 2.1 基準 1：C1-C++ 達成（**PASS**）
- **実装確認**: [compact_search.cpp](../../../native/compact_search.cpp) に CSR 隣接リスト差分更新（`proj_adj_offsets`, `proj_table`, `d_proj_sum`）が実装されており、[solve_layers_compact.py](../../../solve_layers_compact.py) に `STRtree` 前処理（`extract_overlaps_strtree`）および 180° 対称畳み込み（`180-deg reflection symmetry`）が実装されていることを確認。`visnotes_final_bench_01` の `solve_layers_compact.py` 対象全 `335 / 335` ケースで `--backend native` が使用された。
- **速度確認（`cleaned_masuta_separated` `proj35_4dir_w10`）**: 探索時間中央値 **`0.858s`**（目標 `<= 2.0s` 達成、前処理 `1.398s`、壁時計 `4.188s`）。
- **4 方位 `max_dir` FP 削減**:
  - `cleaned_masuta_separated`: 4 方位平均 FP `1173.75 -> 1107.75`（`0.9438x`, `-5.6%`）、`max_dir` FP `1337.0 -> 1244.0`（`0.9304x`, `-7.0%`）、$P(z)$ `1371 -> 1321`。
  - 非ゼロ FP 全 12 入力での `proj35_4dir_w10 / base_3d` 比中央値：平均 FP **`0.9050x`**、`max_dir` FP **`0.8931x`**（`base_mean_fp >= 5.0` の 11 入力では平均 FP **`0.9158x`**、`max_dir` FP **`0.9000x`**）。
  - 主な個別入力の `max_dir` FP 削減（`base_3d -> proj35_4dir_w10`）：`dblp_tvcg` `720 -> 629` (`-12.6%`)、`marseille_fixed` `762 -> 636` (`-16.5%`)、`dblp_thms_2023` `574 -> 450` (`-21.6%`)、`dblp_tpami_2020` `13390 -> 11866` (`-11.4%`)、`dblp_tvcg_c2_repaired` `807 -> 709` (`-12.1%`)、`cleaned_masuta_separated_c2_repaired` `1333 -> 1258` (`-5.6%`)。なお小規模の `organ_urologic` (`49 -> 49`)・`organ_gynecologic` (`53 -> 55`) では `max_dir` が横ばい〜微増となったが、4 方位平均 FP は全非ゼロ入力で削減（`42.50 -> 41.25`, `43.00 -> 41.75`）している。
- **TP / FP 分離・4 方位統計**: 全 `344 / 344` ケースの JSON および [visnotes_final_bench_01/report.md](../../../results/experiments/visnotes_final_bench_01/report.md)（§3・§4）に 35°/75°/90° の TP / FP 分離値および 4 方位個別値・平均・`max_dir`・SD が出力済み。

### 2.2 基準 2：MILP 強化達成（**PASS**）
- **実装確認**: [visnotes_exact.py](../../../experiments/visnotes_exact.py) に CGL 累積順序定式化・$P(z)$ 線形化・極大クリーク二次和カット（`maximal_cliques`, `max_clique_size_induced`）・対称性除去が実装されていることを確認。
- **定量改善（[visnotes_milp_probe_01/summary.json](../../../results/experiments/visnotes_milp_probe_01/summary.json) 全 17 行）**:
  - **小規模 3 例（`enh_cgl_g025_p4`, `proj4_weight=1.0`）**: `four-path` ($E=4$, `0.008s`), `five-cycle` ($E=5$, `0.086s`), `six-mixed` ($E=6$, `0.030s`) の全件で厳密最適解（`solver_relative_gap = 0.00%`, `certified_gap = 0.00%`）。
  - **`organ_hematolymphoid` ($E=24$)**: `legacy_ext_g0` (`root_lp = 0.001`, `solver_gap = 97.71%`, `cert_gap = 97.01%`) → `enh_cgl_g025_incl` (`root_lp = 78.729`, `solver_gap = 21.36%`, `cert_gap = 17.21%`, `90.03s`)、`enh_cgl_g025_proj4` (`root_lp = 84.479`, `cert_gap = 19.03%`, `45.06s`)。
  - **`organ_urologic` ($E=31$)**: `legacy_ext_g0` (`root_lp = 0.001`, `cert_gap = 97.70%`) → `enh_cgl_g025_incl` (`root_lp = 132.032`, `solver_gap = 35.58%`, `cert_gap = 30.00%`, `90.03s`)、`enh_cgl_g025_proj4` (`root_lp = 162.286`, `cert_gap = 29.36%`, `30.07s`)。
  - **`organ_gynecologic` ($E=41$)**: `legacy_ext_g0` (`root_lp = 0.003`, `cert_gap = 97.68%`) → `enh_cgl_g025_incl` (`root_lp = 214.245`, `solver_gap = 49.84%`, `cert_gap = 27.76%`, `60.06s`)。
  - **`dblp_tpami` ($E=126$)**: `legacy_ext_g0` (`root_lp = 0.000`, `cert_gap = 100.00%`) → `enh_cgl_g025_incl` (`root_lp = 22.285`, `solver_gap = 2.32%`, `cert_gap = 1.52%`, `60.08s`)、`enh_cgl_g025_proj4` (`cert_gap = 1.58%`, `45.08s`)。

### 2.3 基準 3：公開データ凍結・計測完了（**PASS**）
- **固定 XY 凍結・`STRtree` 前処理（[hgpolyvis_benchmarks_summary.json](../../../experiments/visnotes_revision_01/data/hgpolyvis_benchmarks_summary.json)）**:
  - 新規 CC0 1.0 公開 3 件がいずれも `published_2d_coordinates_frozen_verbatim` で凍結され、ディスク上の実ファイル SHA-256 が一致：
    - `dblp_tor_2020` ($E=232, V=527, |C|=28$): `STRtree` `0.0394s` vs Brute-force `0.0937s`（**`2.38x`**）
    - `dblp_thms_2023` ($E=635, V=1754, |C|=1164$): `STRtree` `0.1893s` vs Brute-force `1.2473s`（**`6.59x`**）
    - `dblp_tpami_2020` ($E=947, V=2054, |C|=21127$): `STRtree` `1.5139s` vs Brute-force `4.2013s`（**`2.78x`**）
- **統合ベンチマーク完走（[manifest.json](../../../results/experiments/visnotes_final_bench_01/manifest.json), [summary.json](../../../results/experiments/visnotes_final_bench_01/summary.json)）**:
  - `dblp_tvcg`＋上記新規 3 件を含む全 `13` 入力の SHA-256 がディスク実ファイルと一致。
  - `344 / 344` ケースすべてが `status = "verified"`、`max(overlap_violation_count) = 0`、`max(order_violation_count) = 0` で完走。

### 2.4 基準 4：C2 安全性実証完了（**PASS**）
- **3 制約修復・退化点分離（[visnotes_c2_repair_01/summary.json](../../../results/experiments/visnotes_c2_repair_01/summary.json)）**:
  - `all_cases_passed = True`、全 4 対象（`cleaned_masuta_separated`, `cleaned_masuta`, `dblp_tvcg`, `original`）および出力 `repaired_layout.json` の SHA-256 一致を確認：
    - 重なりグラフ変化（`c_added`, `c_removed`）：全 4 対象で **`0 / 0`**
    - 層数 $K$ 変化・彩色競合：全 4 対象で **$K$ 不変**（`40->40`, `40->40`, `10->10`, `39->39`）・競合 **`0`**
    - 悪化面数（`worsened_faces`）：全 4 対象で **`0`**（改善面 `115`, `115`, `351`, `121`）
    - 新規非メンバー包含（`added_nonmember_containments`）：全 4 対象で **`0`**（削減 `70`, `62`, `89`, `59`）
    - 最小頂点間距離（`min_node_dist_after`）：全 4 対象で **`> 0`**（`cleaned_masuta` と `original` は `0.0 -> 1.0e-4` へ分離）
- **修復後 C1 統合検証**: `visnotes_final_bench_01` の `dblp_tvcg_c2_repaired` ($K=10$, `proj35_4dir_w10` `max_dir=709`) および `cleaned_masuta_separated_c2_repaired` ($K=40$, `max_dir=1258`) でも違反 `0` で動作。

### 2.5 基準 5：C3 整合完了（**PASS**）
- **エンジニアリング・定量・図表（PASS）**:
  - **パディング統一**: [viewer_visnotes.js](../../../viewer_visnotes.js) (`const pad = 0.02;`)、[plot_paper_figures.py](../../../experiments/visnotes_final_bench_01/plot_paper_figures.py) (`pad_norm=0.02`)、[option1_focus_context.py](../../../experiments/visnotes_options_study_01/option1_focus_context.py) (`pad_norm: float = 0.02`)、[generate_fig1_teaser.py](../../../experiments/visnotes_revision_01/render/generate_fig1_teaser.py) (`pad_norm: float = 0.02`)、および [c3_counterfactual.json](../../../results/experiments/visnotes_final_bench_01/c3_counterfactual.json) (`pad_norm = 0.02`, `dblp_tvcg` `hub_id=103`: `12 + 75 = 87` 辺) で全統一・整合を確認（旧 `72` vs `87` 齟齬は解消済み）。
  - **オフライン Three.js 同梱**: [viewer_visnotes.html](../../../viewer_visnotes.html) に外部 URL（`http://`, `https://`, `cdn.jsdelivr.net`）は存在せず、`importmap` が `./vendor/three/build/three.module.js` と `./vendor/three/examples/jsm/` を指し、[vendor/three/package.json](../../../vendor/three/package.json) (`three@0.180.0`)・`three.core.js`・`OrbitControls.js`・`LICENSE` がすべて同梱済み。
  - **1-hop 反実仮想メンタルマップ＆論文図版**: `c3_counterfactual.json` で全行 `xy_preservation_pct = 100.0%`・`membership_preserved = True`、提案法（大域共有 Z＋局所抽出）のハブ切替時共有辺 Z 一致率 `100.0%`（最大変位 `0` 層）を確認。一方、対照の独立 1-hop DSatur 再配置では `dblp_tvcg` で一致率 `43.75%`（最大変位 `5` 層）、`cleaned_masuta_separated` で一致率 `76.62%`（最大変位 `34` 層）と破綻することを確認。Fig. 1〜Fig. 5（`.png` / `.pdf`）およびビューア実画面比較スクショ 3 枚も生成・確認済み。
- **Phase 4 成果物（PASS — `--require-full-phase4` 検証済み）**:
  - `research_plan_revision.md` §4.2 基準 5 末尾の **「実寸 6p PDF で確認可能」**（[paper/build/main.pdf](../../../paper/build/main.pdf), 6 ページ, `884,913 bytes`）および **「1 分動画シナリオ」**（[paper/video/visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4), 60.0 秒, `1920x1080`, `45,555,176 bytes`）が Phase 4 にて作成・統合・独立検証され、`run_audit.py --require-full-phase4` で `phase4_deliverables_status = "PASS"` を確認済み（Phase 4 詳報: `visnotes_phase4_report`）。

---

## 3. 実行コードと成果物の参照先

- 監査実行コード：[experiments/visnotes_phase3_gate/run_audit.py](../../../experiments/visnotes_phase3_gate/run_audit.py)
- 監査出力 JSON：[results/experiments/visnotes_phase3_gate/audit.json](audit.json)
- 本レポート：[results/experiments/visnotes_phase3_gate/report.md](report.md)
- 参照凍結成果物：
  - [results/experiments/visnotes_final_bench_01/manifest.json](../../../results/experiments/visnotes_final_bench_01/manifest.json) / [summary.json](../../../results/experiments/visnotes_final_bench_01/summary.json) / [c3_counterfactual.json](../../../results/experiments/visnotes_final_bench_01/c3_counterfactual.json)
  - [results/experiments/visnotes_milp_probe_01/summary.json](../../../results/experiments/visnotes_milp_probe_01/summary.json)
  - [results/experiments/visnotes_c2_repair_01/summary.json](../../../results/experiments/visnotes_c2_repair_01/summary.json)
  - [experiments/visnotes_revision_01/data/hgpolyvis_benchmarks_summary.json](../../../experiments/visnotes_revision_01/data/hgpolyvis_benchmarks_summary.json)
  - [viewer_visnotes.html](../../../viewer_visnotes.html) / [vendor/three/package.json](../../../vendor/three/package.json)

---

## 結論と今後の展望

2026-12-14 Go / No-Go 判定基準（`research_plan_revision.md` §4.2）に対するプログラム監査（`run_audit.py --require-full-phase4`）の結果、**技術・実装・ベンチマーク・安全性・図表材料（基準 1〜4）に加えて、基準 5 の実寸 6 ページ英語論文 PDF（[paper/build/main.pdf](../../../paper/build/main.pdf)）および 1 分補足動画（[paper/video/visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4)）を含む全 5 条件が完全合格（`PASS`）となり、総合判定は「`GO`」** と確定した。全 165 件の単体・統合テストも通過し、PacificVis 2027 VisNotes 投稿に向けた研究・エンジニアリング上の残ブロッカーは解消されている。

今後の展望として、次の Phase 5（12/26 〜 01/04 23:59 AoE）では、模擬査読、論文本文・表・図キャプション・動画字幕の最終数値突合、および PCS 二重盲検提出パッケージの最終確認を実施して投稿を完了させる。
