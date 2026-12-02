# 実験報告: `visnotes_revision_bench_01`（改訂ソルバー・公開/クリーン/臓器別8入力ベンチマーク）

## 1. 目的と背景

本実験（実験 ID: `visnotes_revision_bench_01`）は、2.5D ポリゴン層割り当てソルバー `solve_layers_compact.py`（および `native/compact_search.cpp`）の 4 点の改修（適応的初期温度 $T_0$、warm-start 予算配分・空層即詰め是正、探索中の自由辺定期更新・ブロック移動、視点不変な 3D 非所属面貫通ペナルティ $P(z)$ と Z 反転整列 `z -> K-1-z`）およびデータセット整備（公開 3 入力・Marseille 座標修復・`masuta.csv` クリーニング・臓器別サブグラフ 3 種）の統合効果を定量・視覚の両面から検証するために実施した。

## 2. 実験条件と再現手順

- **対象入力（全 8 入力）**: すべて `reg = 1e-5`、同一 XY 座標・境界頂点順・交差面積閾値 `1e-9` の重なり判定で統一した。
  - **公開データ（3 件）**: `dblp_tvcg` ($V=1008, E=429, |C|=973$, SHA-256 `01ae9296...`), `dblp_tpami` ($V=314, E=126, |C|=16$, SHA-256 `54b13b28...`), `marseille_fixed` ($V=137, E=126, |C|=2243$, SHA-256 `cd241230...`, 12 連結成分の 4×3 格子パッキングにより縦横比を `200.5:1` から `1.37:1` へ修復、成分内距離ドリフト `4.09e-14`)。
  - **クリーン病理データ（1 件）**: `cleaned_masuta` ($V=454, E=375, |C|=4320$, SHA-256 `4c6e6e48...`, `masuta.csv` からメタ 4 行分離・文字化け/日付化修復・表記ゆれ統合・決定的 2D 埋め込み 47 頂点を適用)。
  - **臓器別サブグラフ（3 件）**: `organ_hematolymphoid` ($V=22, E=24, |C|=107$, SHA-256 `ae6c83c4...`), `organ_urologic` ($V=57, E=31, |C|=165$, SHA-256 `3c9e11f2...`), `organ_gynecologic` ($V=57, E=41, |C|=272$, SHA-256 `0d438ca1...`)。
  - **旧データ参考（1 件）**: `original` ($V=627, E=383, |C|=4431$, SHA-256 `bc21935c...`)。
- **比較手法**:
  - 決定的ベースライン（各 1 回）: `greedy-input`, `greedy-size`, `greedy-degree`, `dsatur`（いずれも `solve_layers_compact.py`）。
  - 提案法（`anneal`, `alpha=0.25`, `z-align` 有効, seeds `0..4`）: `proposed_gamma0` ($\gamma=0.0$), `proposed_gamma025` ($\gamma=0.25$), `proposed_gamma10` ($\gamma=1.0$)。
  - 追加対照（`dblp_tvcg` のみ）: `proposed_alpha1_gamma025` (`alpha=1.0, gamma=0.25`, seeds `0..4`)、`tree_sa` (`solve_layers_tree.py`, `objective=squared`, 内部予算 `30.0s` / ケース予算 `34.0s`, seeds `0..2`)。
- **計算予算・実行環境**:
  - Python 3.11.5 (`.venv/Scripts/python.exe`), NumPy 2.4.6, SciPy 1.17.1, Shapely 2.1.2 (GEOS 3.13.1), native DLL (`compact_search.dll` SHA-256 `06abacf8...`)。
  - スレッド数固定（`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`）、逐次実行、全体予算 `1200.0s`（実測 `695.73s`）、標準ケース予算 `45.0s`（ソルバー内部上限 `41.4s`）、`max_iterations = 20,000`。
  - 計測時 Git コミット: `89849877e6503845c4dacaa38c7ba4acbdc6b185`。

### 再実行コマンド

```powershell
# 1. 定量本計測（親リポジトリ直下）
.\.venv\Scripts\python.exe -B experiments/visnotes_revision_bench_01/run_experiment.py --include-extras --total-budget 1200

# 2. Fig. 1 生成（DBLP TVCG: greedy-input vs proposed_gamma025 seed-4）
.\.venv\Scripts\python.exe -B experiments/visnotes_revision_01/render/generate_fig1_teaser.py `
  --proposed results/experiments/visnotes_revision_bench_01/cases/dblp_tvcg/proposed_gamma025/seed-4/layout.json `
  --first-fit results/experiments/visnotes_revision_bench_01/cases/dblp_tvcg/greedy-input/deterministic/layout.json `
  --proposed-report results/experiments/visnotes_revision_bench_01/cases/dblp_tvcg/proposed_gamma025/seed-4/report.json `
  --first-fit-report results/experiments/visnotes_revision_bench_01/cases/dblp_tvcg/greedy-input/deterministic/report.json `
  --output-dir results/experiments/visnotes_revision_bench_01/figures `
  --hub-id 103 --input-name "DBLP TVCG" --proposed-label "Proposed 2.5D (γ=0.25, seed 4)"

# 3. Fig. 2〜4 生成
.\.venv\Scripts\python.exe -B experiments/visnotes_revision_bench_01/plot_results.py `
  --summary results/experiments/visnotes_revision_bench_01/summary.json `
  --output-dir results/experiments/visnotes_revision_bench_01/figures `
  --legacy-marseille results/experiments/visnotes_agenda_a_01/measure-01/marseille/full/seed-0/layout.json `
  --public-summary experiments/visnotes_revision_01/data/public_benchmarks_summary.json
```

## 3. 検証と終了理由

- **全 160 ケース完全検証 (`complete=True`, `sources_unchanged=True`)**:
  - `verified = 160 / 160`。`overlap_violation_count` は全 160 件で `0` 件。
  - `termination_reason`: `initialization_only = 32`（決定的 4 手法 × 8 入力）、`iteration_budget = 125`（`solve_layers_compact.py` の SA 全 125 件が 45s 制限内で 20,000 試行完走）、`time_budget_exhausted = 3`（`dblp_tvcg` 上の `tree_sa` 3 seeds が 30s 上限到達）。
  - `z_align` 適用 125 件のうち 24 件で Z 反転（`z_inverted=True`）が発動し、独立 `STRtree` 再計算により $K, B, F_{\mathrm{scaled}}, P(z)$ の厳密不変性と制約違反 `0` を確認済み。

## 4. 主要評価結果

### 4.1 全体ベンチマーク集計（中央値と最小–最大範囲）

| 入力 | 条件 | $n$ | $K$ | 柱総長 $B$ [min..max] | $F_{\mathrm{scaled}}$ | 貫通数 $P(z)$ [min..max] | Top-5 ハブ平均スパン | 最悪頂点スパン | 実行時間 (s) |
| --- | --- | ---: | ---: | --- | ---: | --- | ---: | ---: | ---: |
| `dblp_tvcg` | `greedy-input` | 1 | 10 | 704 [704..704] | 860.56 | 81 [81..81] | 6.2 | 9 | 3.016 |
| `dblp_tvcg` | `greedy-size` | 1 | 10 | 682 [682..682] | 897.52 | 77 [77..77] | 6.2 | 9 | 2.734 |
| `dblp_tvcg` | `greedy-degree` | 1 | 10 | 712 [712..712] | 725.37 | 87 [87..87] | 6.0 | 9 | 3.469 |
| `dblp_tvcg` | `dsatur` | 1 | 10 | 675 [675..675] | 703.28 | 79 [79..79] | 6.2 | 9 | 3.719 |
| `dblp_tvcg` | `proposed_gamma0` | 5 | 10 | 386 [370..399] | 353.27 | 20 [15..25] | 5.4 | 7 | 3.765 |
| `dblp_tvcg` | `proposed_gamma025` | 5 | 10 | 386 [378..393] | 375.66 | 19 [13..20] | 6.0 | 7 | 2.781 |
| `dblp_tvcg` | `proposed_gamma10` | 5 | 10 | 400 [392..402] | 365.72 | 13 [7..15] | 5.0 | 7 | 2.516 |
| `dblp_tvcg` | `proposed_alpha1_gamma025` | 5 | 10 | 399 [387..401] | 283.56 | 18 [12..26] | 5.0 | 7 | 2.843 |
| `dblp_tvcg` | `tree_sa` (30s) | 3 | 13 | 686 [626..719] | 460.62 | 44 [30..44] | 5.0 | 8 | 32.281 |
| `dblp_tpami` | `greedy-input` | 1 | 3 | 23 [23..23] | 18.00 | 0 [0..0] | 1.6 | 2 | 2.375 |
| `dblp_tpami` | `dsatur` | 1 | 3 | 26 [26..26] | 22.50 | 0 [0..0] | 1.6 | 2 | 2.141 |
| `dblp_tpami` | `proposed_gamma025` | 5 | 3 | 20 [20..20] | 11.75 | 0 [0..0] | 1.6 | 2 | 1.984 |
| `marseille_fixed` | `greedy-input` | 1 | 36 | 1041 [1041..1041] | 5774.66 | 0 [0..0] | 13.8 | 34 | 2.031 |
| `marseille_fixed` | `greedy-degree` | 1 | 35 | 1088 [1088..1088] | 5296.48 | 0 [0..0] | 13.4 | 32 | 2.078 |
| `marseille_fixed` | `dsatur` | 1 | 34 | 989 [989..989] | 4864.08 | 0 [0..0] | 13.4 | 33 | 2.297 |
| `marseille_fixed` | `proposed_gamma025` | 5 | 34 | 331 [317..398] | 636.52 | 0 [0..0] | 7.6 | 18 | 2.203 |
| `cleaned_masuta` | `greedy-input` | 1 | 45 | 9180 [9180..9180] | 9060.69 | 2158 [2158..2158] | 39.0 | 44 | 2.891 |
| `cleaned_masuta` | `greedy-degree` | 1 | 42 | 8934 [8934..8934] | 8229.57 | 2477 [2477..2477] | 34.4 | 41 | 2.734 |
| `cleaned_masuta` | `dsatur` | 1 | 40 | 9142 [9142..9142] | 8640.53 | 2439 [2439..2439] | 34.4 | 39 | 3.000 |
| `cleaned_masuta` | `proposed_gamma0` | 5 | 40 | 5473 [5293..5562] | 3615.75 | 1434 [1330..1515] | 29.4 | 38 | 3.406 |
| `cleaned_masuta` | `proposed_gamma025` | 5 | 40 | 5404 [5177..5514] | 3603.62 | 1371 [1308..1448] | 30.6 | 37 | 3.500 |
| `cleaned_masuta` | `proposed_gamma10` | 5 | 40 | 5493 [5405..5515] | 3791.94 | 1326 [1227..1339] | 30.8 | 39 | 3.297 |
| `organ_hematolymphoid` | `greedy-size` | 1 | 10 | 108 [108..108] | 105.00 | 4 [4..4] | 6.6 | 9 | 1.797 |
| `organ_hematolymphoid` | `dsatur` | 1 | 10 | 117 [117..117] | 119.70 | 10 [10..10] | 7.2 | 9 | 1.734 |
| `organ_hematolymphoid` | `proposed_gamma025` | 5 | 10 | 80 [80..80] | 72.98 | 2 [2..2] | 6.6 | 9 | 2.968 |
| `organ_urologic` | `greedy-size` | 1 | 10 | 218 [218..218] | 138.03 | 28 [28..28] | 7.6 | 9 | 2.172 |
| `organ_urologic` | `dsatur` | 1 | 10 | 221 [221..221] | 152.07 | 39 [39..39] | 7.8 | 9 | 1.891 |
| `organ_urologic` | `proposed_gamma0` | 5 | 10 | 166 [165..168] | 86.00 | 15 [13..18] | 6.0 | 7 | 1.828 |
| `organ_urologic` | `proposed_gamma025` | 5 | 10 | 169 [166..173] | 84.24 | 13 [9..16] | 6.2 | 7 | 1.938 |
| `organ_urologic` | `proposed_gamma10` | 5 | 10 | 170 [169..173] | 85.10 | 9 [8..15] | 6.4 | 7 | 2.125 |
| `organ_gynecologic` | `greedy-degree` | 1 | 14 | 360 [360..360] | 296.70 | 38 [38..38] | 9.4 | 13 | 2.000 |
| `organ_gynecologic` | `dsatur` | 1 | 14 | 361 [361..361] | 306.40 | 39 [39..39] | 9.0 | 13 | 1.813 |
| `organ_gynecologic` | `proposed_gamma025` | 5 | 14 | 251 [248..254] | 178.54 | 13 [13..15] | 8.4 | 11 | 2.860 |
| `original` | `greedy-degree` | 1 | 41 | 9117 [9117..9117] | 7706.17 | 2547 [2547..2547] | 35.4 | 40 | 5.297 |
| `original` | `dsatur` | 1 | 39 | 9013 [9013..9013] | 7375.94 | 2544 [2544..2544] | 32.2 | 38 | 4.078 |
| `original` | `proposed_gamma025` | 5 | 39 | 5519 [5472..5753] | 3338.68 | 1395 [1357..1510] | 30.2 | 37 | 4.140 |

（`dblp_tpami` の `greedy-size/greedy-degree` は $K=3, B=26$、`marseille_fixed` の `proposed_gamma0/025/10` はいずれも中央値 $K=34, B=331, P(z)=0$、`organ_hematolymphoid` の `greedy-input/greedy-degree` は $B=116/117, P=4/10$、`organ_gynecologic` の `greedy-input/greedy-size` は $K=16/15, B=495/377, P=45/35$。全 160 ケースの詳細は `summary.json` / `summary.csv` を参照。）

### 4.2 正射影カメラ仰角比較（35° / 75° / 90°）

`90°`（真上俯瞰）では層割り当てによらず交差対数が元の XY 平面の重なりペア数 $|C|$（例: `dblp_tvcg=973`, `marseille_fixed=2243`, `cleaned_masuta=4320`）および多重被覆画素数と厳密一致し、投影柱長は `0.0 px` となる。一方、`35°` と `75°` では $B$ および $P(z)$ の削減が投影柱長や多重被覆に反映される。代表例として `dblp_tvcg`（`greedy-input` vs `proposed_gamma025` 中央値）と `cleaned_masuta` を示す:

| 入力 | 条件 | 35° 多重被覆 px / 交差対 / 柱長 px | 75° 多重被覆 px / 交差対 / 柱長 px | 90° 多重被覆 px / 交差対 / 柱長 px |
| --- | --- | --- | --- | --- |
| `dblp_tvcg` | `greedy-input` | 7,826 / 1,061 / 2,214.5 | 12,962 / 1,221 / 699.7 | 13,246 / 973 / 0.0 |
| `dblp_tvcg` | `proposed_gamma025` | 8,124 / 1,081 / 1,214.2 | 12,927 / 1,183 / 383.6 | 13,246 / 973 / 0.0 |
| `dblp_tvcg` | `proposed_gamma10` | 7,886 / 1,106 / 1,258.2 | 12,786 / 1,179 / 397.5 | 13,246 / 973 / 0.0 |
| `marseille_fixed` | `greedy-degree` | 9,943 / 925 / 3,422.4 | 10,619 / 2,101 / 1,081.3 | 9,653 / 2,243 / 0.0 |
| `marseille_fixed` | `proposed_gamma025` | 9,368 / 889 / 1,041.2 | 10,451 / 1,919 / 329.0 | 9,653 / 2,243 / 0.0 |
| `cleaned_masuta` | `greedy-input` | 14,624 / 1,590 / 28,876.1 | 13,644 / 3,788 / 9,123.7 | 12,047 / 4,320 / 0.0 |
| `cleaned_masuta` | `proposed_gamma025` | 13,263 / 1,924 / 16,998.5 | 12,657 / 4,044 / 5,370.8 | 12,047 / 4,320 / 0.0 |

## 5. 可視化図版と主な知見

- **Fig. 1（1-hop Focus+Context 比較）**: [fig1_teaser_1hop.png](figures/fig1_teaser_1hop.png) / [fig1_teaser_1hop.pdf](figures/fig1_teaser_1hop.pdf)
  - `dblp_tvcg` の注目ハブ `Min Chen (V103)`（接続 12 辺＋周辺文脈 60 辺）において、`greedy-input` から `proposed_gamma025 (seed 4)` により全体の総柱長 $B$ が `704 → 391 (-44.5%)`、3D 柱貫通数 $P(z)$ が `81 → 19 (-76.5%)`、影響柱数が `60 → 15` に減少し、ハブ `V103` の層スパンも `9 (L0–L9) → 2 (L1–L3, -77.8%)` へ圧縮された。
- **Fig. 2（8 入力全体ベンチマーク比較）**: [fig2_benchmark_comparison.png](figures/fig2_benchmark_comparison.png) / [fig2_benchmark_comparison.pdf](figures/fig2_benchmark_comparison.pdf)
  - 提案法（`γ = 0, 0.25, 1.0`）は全 8 入力で `DSatur` と同等の最小層数 $K$ を維持しつつ（`first-fit` 3 順を上回るか同水準）、最良 `first-fit` 比で柱総長 $B$ を `30.4–87.0%` 水準へ短縮し（`marseille_fixed` を除く 7 入力では `56.6–87.0%`、`marseille_fixed` は `1088 → 331`、`cleaned_masuta` は `8934 → 5404`）、$P(z)$ も大幅に削減した。実行時間の中央値は全 8 入力・全提案条件で `1.8–7.8s`（7 新入力では `1.8–3.8s`、`γ=0.25/1.0` では全 8 入力で `1.9–4.1s`、45s 上限内で全件完走）であり、`tree_sa` (`32.28s`, $K=13, B=686$) より大幅に高速かつ高品質であった。
- **Fig. 3（$\gamma$ パレート曲線と 35°/75°/90° 投影分析）**: [fig3_penetration_pareto.png](figures/fig3_penetration_pareto.png) / [fig3_penetration_pareto.pdf](figures/fig3_penetration_pareto.pdf)
  - $\gamma = 0 \to 0.25 \to 1.0$ の変化で、`dblp_tvcg` は $B$ の微小増（`386 → 400`, `+3.6%`）のみで $P(z)$ を `20 → 13 (-35.0%)`、`organ_urologic` は `166 → 170 (+2.4%)` で `15 → 9 (-40.0%)` へ低減した。$\gamma=0.25$ は $B$ を悪化させず（`cleaned_masuta` では `5473 → 5404` と同時改善）$P(z)$ を削減する実用的バランス点となった。
- **Fig. 4（Marseille 修復および臓器別サブグラフ 2.5D ギャラリー）**: [fig4_organ_and_marseille_gallery.png](figures/fig4_organ_and_marseille_gallery.png) / [fig4_organ_and_marseille_gallery.pdf](figures/fig4_organ_and_marseille_gallery.pdf)
  - Marseille の `200.5:1 → 1.37:1` パッキング（成分内形状ドリフト `4.1e-14`）により 2.5D 表示崩壊（`35° overdraw = 0 px`）が解消され（`B: 1088→331`、代表例 `seed 0: 317`）、臓器別 3 種でも代表配置（`seed 0`）にて全体 $B$（`108→80`, `218→166`, `360→253`；5-seed 中央値は `80`, `169`, `251`）および $P(z)$（`seed 0`: `4→2`, `28→13`, `38→14`；5-seed 中央値は `2`, `13`, `13`）の大幅低減を視覚的に確認した。

## 6. 参照成果物と投稿記録・残項目

- **実験実行コード**: `experiments/visnotes_revision_bench_01/run_experiment.py`, `experiments/visnotes_revision_01/render/generate_fig1_teaser.py`, `experiments/visnotes_revision_bench_01/plot_results.py`, `experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs`
- **データ・結果**: `results/experiments/visnotes_revision_bench_01/{manifest.json, summary.json, summary.csv, cases/, figures/, report.md, esa_draft.md}`
- **Viewer 実レンダリング比較画像**: [viewer_dblp_v103_comparison.png](figures/viewer_dblp_v103_comparison.png)（`dblp_tvcg` 注目頂点 `V103 Min_Chen`, light テーマ・1-hop Focus+Context で `greedy-input` `Span 9` と `proposed_gamma025/seed-4` `Span 2` を実ブラウザ WebGL にて撮影・確認済み）
- **esa 報告記事**: https://vdslab.esa.io/posts/9315 （チーム `vdslab` / カテゴリ `ゼミ/大学院/dan` / タイトル `実験報告 visnotes_revision_bench_01`、`fig1_teaser_1hop.png`, `viewer_dblp_v103_comparison.png`, `fig2_benchmark_comparison.png`, `fig3_penetration_pareto.png`, `fig4_organ_and_marseille_gallery.png` の計 5 枚を添付・表示確認済み）
- **残項目**: 外部被験者を用いたユーザースタディアプリ（`experiments/visnotes_revision_01/study/study.html`）の本実験運用、および必要に応じたリモートへの `git push`・PR 作成。
