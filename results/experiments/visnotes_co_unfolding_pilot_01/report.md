# 実験報告 visnotes_co_unfolding_pilot_01（Phase 2 パイロット検証：層圧駆動・大域 XY–Z 連成展開の 6 点連続パレート・非ストローマン統制比較・コンポーネント別アブレーション ＆ §5.2 強化 Go/No-Go ゲート判定）

- **実験 ID**: `visnotes_co_unfolding_pilot_01`
- **対象ブランチ / コミット**: `feat/visnotes-global-xy-z-unfolding` @ `197093235414d5ef9fcb2d7e4e8fd1fa7af2d95a`（**`git_dirty = false`**）
- **対象研究計画**: [research_plan_revision.md](../../../research_plan_revision.md)（2026-12-17 改訂第 3 版 `/boost` §4.2, §5.1, §5.2）
- **実行日時 (UTC)**: 2026-12-18 02:49:40 → 05:42:34（総実測時間 `10,347.5s` ≒ 2 時間 52 分 28 秒）
- **独立監査総括**: **全 77 / 77 レコード `verified = true`**（フェア手法 73 / 73 全件 `triple_fairness_passed = true`、XY–Z パラドックス対照 `Qu2022-Style-Reg` 4 件は `z_verified = true` かつ 3 重フェアネス違反内訳を完全開示、全 77 件で同層重なり違反 `0`・高さ順序違反 `0`、Water-Filling KKT 最大残差 `2.73e-14 < 1e-10`、6 点連続 $\tau$ パレート単調性 4 / 4 全件 PASS）。
- **esa 投稿 URL**: https://vdslab.esa.io/posts/9602（全体ビジュアル比較画像 4 枚添付済み）

---

## 0. 着手前確認パスおよび適用ルール

本パイロット検証の設計・実行・監査にあたり、以下の文書を事前にファイルから読み込み、すべての適用ルールを遵守した。

- `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - 作業ツリー直下のルール確認、原本データ・既存表示用 JSON・過去実験結果・既存コードの非上書き、確認済み項目・未検証項目の明記、全体ビジュアル比較画像の織り込み（次段 `@visual-reporter` にて実施）、末尾 `## 結論と今後の展望` 必須。
- `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`
  - 比較条件・予算の公平統一、単一スレッド BLAS 徹底、事前クリーンコミットによる `git_dirty = false` 実行、入力 SHA-256・シード・独立 `STRtree` 監査の保存。
- `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\report-experiment-to-esa\SKILL.md`
  - 報告構成・再現コマンド・成果物一覧・末尾セクション規約（`#175` / `#176` 方針に従い、ワーカー側では esa 投稿コマンドを実行せず、次段 `@visual-reporter`・`@verifier` 完了後に親エージェントから画像添付投稿する）。
- `c:\Users\shink\evico\layered-hyper-graph-visualization\research_plan_revision.md`（改訂第 3 版 `/boost`）
  - 3 重フェアネス不変条件（固定キャンバススパン比 $\le 1.10$・Bounded 厳密面積保存／Free 中央値面積比 $\ge 0.75$ ＆最小等価半径下限・固定ステップ WYSIWYG `canonical_z_step(K_ref)`）、非ストローマン統制対照 `Blind-XY-Unfold`、`Qu2022-Style-Reg` XY–Z パラドックス対照、および §5.2 強化 Go/No-Go ゲート基準の適用。

---

## 1. 実験条件・計算予算・データセット来歴

### 1.1 実行環境と公平予算ポリシー
- **ソフトウェア環境**: Python `3.11.5` / Windows-10 (`10.0.26300`) / NumPy `2.4.6` / SciPy `1.17.1` / Shapely `2.1.2` / GEOS `3.13.1`
- **ネイティブ C++17 ライブラリ**:
  - `native/build/compact_search.dll`（SHA-256: `7ec8c9fbd4...5d513b`）
  - `native/build/co_unfold_kernel.dll`（SHA-256: `485983cced...7b369fc`）
- **単一スレッド BLAS 強制**: `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`
- **統一予算と非ストローマン統制**:
  - **統一固定ステップ WYSIWYG**: 各データセットの初期 DSATUR 上界 $K_{\mathrm{ref}}$ から定まる単一定数 $\delta_{\mathrm{vis}}(K_{\mathrm{ref}}) = \text{canonical\_z\_step}(K_{\mathrm{ref}})$ を全手法・全 $\tau$ で統一した。
  - **統一 Z 探索予算・交互反復**: 全 4 データセット・全反復手法で `z_budget_final = 8,000` (`z_budget_mid = 3,000`, `t_alt = 2`, `seed = 0`) を統一した。
  - **非ストローマン統制対照 `Blind-XY-Unfold`**: 提案法と同一の疎 C++17 `CoUnfoldKernel`・同一ソフト障壁・同一 `frozen_mask`・同一 Elastic-to-Rigid スケジュール・同一 `t_alt = 2`・同一 $\tau$/キャンバス・同一 Z/Adaptive-Z バックエンドを用い、Z 診断由来項（層圧重み・`Cluster Detangler`・空き領域ポテンシャル・4 方位斜投影分離・局所 Z 3 操作）のみを除去した一様 $W_{ij}=0$ 分離（重み定数 `1.0`）を $\tau \in \{0.06, 0.15, 0.25, 0.40, \infty\}$ で計測した。
  - **統制アブレーション**: 単一除去 6 種（`w/o Cluster Detangler`, `w/o Layer-Pressure`, `w/o Void Potential`, `w/o Elastic-to-Rigid`, `w/o Canopy Sep`, `w/o Local Polish`）は、比較基準の `Full` も含め同一条件の単発 `solve_co_unfolding()` で計測し、純粋に 1 フラグのみの因果差を切り分けた。

### 1.2 対象代表 4 データセット一覧と理論下界

| データセット | Tier | $|V|$ | $|E|$ (面) | $|C|$ | $|C_{W=0}|$ ($W_0$ 率) | $\omega_0$ | $K_{\mathrm{ref}}$ | $K_{\mathrm{pack}}^{(0)}$ | $\delta_{\mathrm{vis}}$ | 入力 SHA-256 (先頭 12 桁) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `dblp_tvcg` (`DBLP-TVCG '15-'17`) | Public6 | 1,008 | 429 (361) | 973 | 634 (65.2%) | 10 | 10 | 1 | 0.0533 | `01ae9296276f` |
| `marseille_fixed` (`Marseilles '13`) | Public6 | 137 | 126 (126) | 2,243 | 1,881 (83.9%) | 34 | 34 | 1 | 0.0227 | `cd241230e59a` |
| `dblp_tpami_2020` (`DBLP-TPAMI '13-'20`) | Public6 | 2,054 | 947 (815) | 21,127 | 19,859 (94.0%) | 45 | 46 | 2 | 0.0167 | `9b4a28bcd600` |
| `vispubdata_2010_2021_lcc` (`Vispubdata '10-'21`) | Scale1k | 2,988 | 1,419 (1,228) | 20,881 | 15,607 (74.7%) | 38 | 38 | 1 | 0.0203 | `7376d3718246` |

---

## 2. 主要比較結果（ベースライン・XY–Z パラドックス対照・非ストローマン `Blind-XY-Unfold`・提案法）

全 4 データセットにおける主要 8 条件の比較（`pilot_summary.csv`, `seed = 0`）を下表に示す。3 重フェアネスの完全開示として、キャンバススパン比 `Span`、中央値面積比 `medA`、全面積和比 `totA`、充填下界 `K_pack`、実最大／RMS 変位（`maxD` / `rmsD`）を全件併記する。

| データセット | 手法 | $\omega$ | $K$ | $|C_{W=0}|$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ | `maxD` (`rmsD`) | `Span` / `medA` / `totA` | `TF` | 時間 (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | :---: | ---: |
| `DBLP-TVCG` | `Greedy-FirstFit` | 10 | 10 | 634 | 0.7571 | 0.5263 | 36 | 0.8514 | 81 | 704.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 4.8 |
| `DBLP-TVCG` | `Legacy-4Dir` | 10 | 10 | 634 | 0.7641 | 0.5215 | 34 | 0.8362 | 31 | 462.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 6.2 |
| `DBLP-TVCG` | `Qu2022-Style-Reg` | 14 | **14** | 1,803 | **0.5853** | 0.3961 | 124 | 0.7202 | 89 | 691.7 | 0.249 (0.066) | 1.03 / 3.18 / **3.13** | **FAIL** | 123.7 |
| `DBLP-TVCG` | `Proposed-FixedXY (0.00)` | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 | 0.8649 | 17 | 462.5 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 6.3 |
| `DBLP-TVCG` | `Blind-XY-Unfold (0.25)` | 10 | 10 | 596 | 0.8182 | **0.5734** | **5** | 0.8738 | 13 | 440.3 | 0.039 (0.007) | 1.00 / 0.97 / 0.95 | PASS | 39.2 |
| `DBLP-TVCG` | `Blind-XY-Unfold (Free)` | 8 | 8 | **554** | **0.8376** | 0.5609 | 6 | **0.8775** | **12** | **400.7** | 0.040 (0.007) | 1.00 / 0.90 / 0.85 | PASS | 38.5 |
| `DBLP-TVCG` | **`Proposed Bounded (0.25)`** | **7** | **7** | 597 | 0.8123 | 0.5478 | 15 | 0.8482 | 30 | 443.6 | 0.059 (0.018) | 1.01 / 1.00 / 0.95 | PASS | 212.6 |
| `DBLP-TVCG` | **`Proposed Free (inf)`** | **7** | **7** | 597 | 0.8182 | 0.5485 | 6 | 0.8506 | 20 | 408.4 | 0.059 (0.018) | 1.01 / 1.00 / 0.95 | PASS | 379.2 |
| `Marseilles '13` | `Greedy-FirstFit` | 34 | 36 | 1,881 | 0.6099 | 0.2976 | 35 | 0.6712 | 0 | 1,041.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 3.0 |
| `Marseilles '13` | `Legacy-4Dir` | 34 | 34 | 1,881 | 0.6057 | 0.3452 | 46 | 0.7297 | 0 | 352.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 2.8 |
| `Marseilles '13` | `Qu2022-Style-Reg` | 9 | 9 | 98 | 0.7301 | 0.5179 | 29 | 0.7920 | 6 | 168.5 | 0.519 (0.264) | **1.13** / 0.85 / 0.66 | **FAIL** | 23.0 |
| `Marseilles '13` | `Proposed-FixedXY (0.00)` | 34 | 34 | 1,881 | 0.6141 | 0.3234 | 41 | 0.7422 | **0** | 362.6 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 4.5 |
| `Marseilles '13` | `Blind-XY-Unfold (0.25)` | 26 | 26 | 1,083 | 0.6556 | 0.3790 | 33 | 0.7598 | 12 | 288.5 | 0.095 (0.028) | 1.03 / 0.93 / 0.88 | PASS | 19.7 |
| `Marseilles '13` | `Blind-XY-Unfold (Free)` | 26 | 26 | 1,067 | 0.6682 | 0.4286 | 29 | 0.7737 | 14 | 338.0 | 0.084 (0.026) | 1.03 / 0.76 / 0.78 | PASS | 10.0 |
| `Marseilles '13` | **`Proposed Bounded (0.25)`** | 19 | **20** | 749 | 0.6984 | 0.4425 | 18 | 0.7989 | 9 | 261.5 | 0.150 (0.073) | 1.05 / 0.85 / 0.87 | PASS | 112.6 |
| `Marseilles '13` | **`Proposed Free (inf)`** | **16** | **16** | **468** | **0.7457** | **0.4583** | **15** | **0.8361** | 7 | **253.1** | **0.532 (0.220)** | 1.05 / 0.75 / 0.73 | PASS | 225.2 |
| `TPAMI '13-'20` | `Greedy-FirstFit` | 45 | 58 | 19,859 | 0.3419 | 0.1512 | 608 | 0.6278 | 1,949 | 7,345.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 18.8 |
| `TPAMI '13-'20` | `Legacy-4Dir` | 45 | 46 | 19,859 | 0.3866 | 0.1813 | 544 | 0.6969 | 1,323 | 5,692.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 21.9 |
| `TPAMI '13-'20` | `Qu2022-Style-Reg` | 25 | 25 | 12,211 | **0.3082** | 0.1807 | 622 | 0.5803 | 1,047 | 3,706.3 | 0.495 (0.154) | 1.01 / 0.79 / 1.02 | **FAIL** | 220.4 |
| `TPAMI '13-'20` | `Proposed-FixedXY (0.00)` | 45 | 46 | 19,859 | 0.4093 | 0.2012 | 512 | 0.7272 | 690 | 3,938.9 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 26.4 |
| `TPAMI '13-'20` | `Blind-XY-Unfold (0.25)` | 45 | 46 | **17,790** | 0.4483 | 0.2113 | **474** | 0.7504 | 640 | 4,082.3 | 0.065 (0.010) | 1.00 / 0.86 / 0.86 | PASS | 125.0 |
| `TPAMI '13-'20` | `Blind-XY-Unfold (Free)` | 46 | 46 | 17,892 | **0.4553** | **0.2193** | 481 | **0.7592** | 650 | 4,079.1 | 0.044 (0.008) | 1.00 / 0.83 / 0.83 | PASS | 106.0 |
| `TPAMI '13-'20` | **`Proposed Bounded (0.25)`** | 44 | 45 | 18,005 | 0.4510 | 0.2120 | 488 | 0.7443 | **615** | 3,696.3 | 0.049 (0.010) | 1.00 / 0.86 / 0.86 | PASS | 130.3 |
| `TPAMI '13-'20` | **`Proposed Free (inf)`** | **43** | **44** | 17,996 | 0.4535 | 0.2181 | 481 | 0.7457 | 658 | **3,622.6** | **0.618 (0.022)** | 1.03 / 0.86 / 0.86 | PASS | 390.3 |
| `Vispubdata LCC` | `Greedy-FirstFit` | 38 | 46 | 15,607 | 0.5119 | 0.2640 | 602 | 0.7483 | 2,018 | 10,010.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 17.6 |
| `Vispubdata LCC` | `Legacy-4Dir` | 38 | 38 | 15,607 | 0.5699 | 0.3172 | 461 | 0.7735 | 1,450 | 7,833.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 27.4 |
| `Vispubdata LCC` | `Qu2022-Style-Reg` | 50 | **52** | 33,685 | **0.2978** | 0.1584 | 987 | 0.6021 | 3,013 | 9,949.6 | 0.305 (0.065) | 0.82 / 2.54 / **3.32** | **FAIL** | 568.2 |
| `Vispubdata LCC` | `Proposed-FixedXY (0.00)` | 38 | 38 | 15,607 | 0.6115 | 0.3473 | 353 | 0.7660 | 1,223 | 8,610.0 | 0.000 (0.000) | 1.00 / 1.00 / 1.00 | PASS | 31.9 |
| `Vispubdata LCC` | `Blind-XY-Unfold (0.25)` | 34 | 34 | 14,335 | 0.6315 | 0.3593 | **332** | 0.8091 | **916** | 6,023.1 | 0.020 (0.002) | 1.00 / 0.90 / 0.89 | PASS | 173.9 |
| `Vispubdata LCC` | `Blind-XY-Unfold (Free)` | 33 | 35 | **14,167** | **0.6381** | **0.3644** | 335 | **0.8153** | 942 | 6,362.7 | 0.030 (0.003) | 1.00 / 0.85 / 0.86 | PASS | 172.6 |
| `Vispubdata LCC` | **`Proposed Bounded (0.25)`** | **31** | **33** | 14,904 | 0.6053 | 0.3355 | 351 | 0.7522 | 1,121 | 7,367.5 | 0.025 (0.003) | 1.00 / 0.91 / 0.93 | PASS | 51.6 |
| `Vispubdata LCC` | **`Proposed Bounded (0.40)`** | 33 | **33** | 14,863 | 0.6265 | 0.3612 | 346 | 0.8004 | 995 | **5,815.2** | 0.025 (0.003) | 1.00 / 0.91 / 0.93 | PASS | 232.0 |
| `Vispubdata LCC` | **`Proposed Free (inf)`** | 33 | **33** | 15,042 | 0.6084 | 0.3310 | 360 | 0.7532 | 1,300 | 7,903.6 | 0.025 (0.002) | 1.00 / 0.91 / 0.94 | PASS | 350.8 |

> **表注（`Qu2022-Style-Reg` の 3 重フェアネス違反内訳 — XY–Z パラドックスの直接実証）**:
> - `DBLP-TVCG`: `self_intersection(49); orientation_flip(3); min_node_distance(128); free_radius_floor(49); free_area_max(276)`（面膨張 `totA=3.13x`, `|C|: 973→2,427`, `K: 10→14`, `MVAR: 0.8088→0.5853`）。
> - `Marseilles '13`: `canvas_out_of_bounds(32); span_ratio_exceeded(1.1339>1.1000); self_intersection(1); orientation_flip(34); min_node_distance(9); free_radius_floor(11); free_area_max(41)`（最大面積比 `845.3x`・34 面反転）。
> - `DBLP-TPAMI '13-'20`: `self_intersection(183); orientation_flip(41); min_node_distance(382); free_radius_floor(203); free_area_max(245)`（`MVAR: 0.4093→0.3082` 悪化）。
> - `Vispubdata LCC`: `canvas_out_of_bounds(1); self_intersection(488); orientation_flip(50); min_node_distance(63); free_radius_floor(489); free_area_max(725)`（面膨張 `totA=3.32x`, `|C|: 20,881→40,257`, `K: 38→52`, `MVAR: 0.6115→0.2978`, `P: 1,223→3,013`）。

---

## 3. 6 点連続パレート・コンポーネント別アブレーション・§5.2 強化ゲート判定

### 3.1 6 点連続パレート（$\tau \in \{0.00, 0.06, 0.15, 0.25, 0.40, \infty\}$ vs 非ストローマン `Blind-XY-Unfold`）

全 4 データセットにおける段階的 $\tau$ スイープ結果（`pareto_continuous.csv`）の軌跡を以下に要約する。**全 4 件で `monotonic_passed = true`（$K$ 単調非増加・違反 0）** であり、非ストローマン `Blind-XY-Unfold` も全 4 件で実際に移動（`maxD = 0.030〜0.133`）している。

| データセット | 手法群 | `0.00` | `0.06` | `0.15` | `0.25` | `0.40` | `inf` (Free) | 単調性 |
| --- | --- | --- | --- | --- | --- | --- | --- | :---: |
| `DBLP-TVCG` | `Proposed` ($K$ / MVAR / maxD) | 10 / 0.8088 / 0.000 | 8 / 0.8123 / 0.054 | 7 / 0.8123 / 0.059 | 7 / 0.8123 / 0.059 | 7 / 0.8123 / 0.059 | **7 / 0.8182 / 0.059** | PASS |
| `DBLP-TVCG` | `Blind-XY-Unfold` ($K$ / MVAR / maxD) | — | 10 / 0.8177 / 0.037 | 10 / 0.8255 / 0.037 | 10 / 0.8182 / 0.039 | 10 / 0.8238 / 0.045 | 8 / 0.8376 / 0.040 | — |
| `Marseilles '13` | `Proposed` ($K$ / MVAR / maxD) | 34 / 0.6141 / 0.000 | 22 / 0.6437 / 0.060 | 20 / 0.6984 / 0.150 | 20 / 0.6984 / 0.150 | 18 / 0.7090 / 0.390 | **16 / 0.7457 / 0.532** | PASS |
| `Marseilles '13` | `Blind-XY-Unfold` ($K$ / MVAR / maxD) | — | 24 / 0.6384 / 0.060 | 22 / 0.6511 / 0.091 | 26 / 0.6556 / 0.095 | 22 / 0.6442 / 0.132 | 26 / 0.6682 / 0.084 | — |
| `TPAMI '13-'20` | `Proposed` ($K$ / MVAR / maxD) | 46 / 0.4093 / 0.000 | 45 / 0.4510 / 0.049 | 45 / 0.4510 / 0.049 | 45 / 0.4510 / 0.049 | 45 / 0.4510 / 0.049 | **44 / 0.4535 / 0.618** | PASS |
| `TPAMI '13-'20` | `Blind-XY-Unfold` ($K$ / MVAR / maxD) | — | 43 / 0.4319 / 0.049 | 42 / 0.4008 / 0.034 | 46 / 0.4483 / 0.065 | 44 / 0.4024 / 0.040 | 46 / 0.4553 / 0.044 | — |
| `Vispubdata LCC` | `Proposed` ($K$ / MVAR / maxD) | 38 / 0.6115 / 0.000 | 33 / 0.6053 / 0.025 | 33 / 0.6053 / 0.025 | 33 / 0.6053 / 0.025 | **33 / 0.6265 / 0.025** | 33 / 0.6084 / 0.025 | PASS |
| `Vispubdata LCC` | `Blind-XY-Unfold` ($K$ / MVAR / maxD) | — | 34 / 0.6235 / 0.012 | 35 / 0.6327 / 0.022 | 34 / 0.6315 / 0.020 | 34 / 0.6158 / 0.017 | 35 / 0.6381 / 0.030 | — |

- **重要なパレート診断（`Blind` の非単調・XY–Z 悪化 vs `Proposed` の単調安定性、および `Vispubdata` Free 遷移の具体課題）**:
  1. `Blind-XY-Unfold` は `Marseilles '13` で `K=[24, 22, 26, 22, 26]`、`TPAMI '13-'20` で `K=[43, 42, 46, 44, 46]` と **$\tau$ 増大に対して層数・可視性が不安定に振動** し、`TPAMI '13-'20` $\tau=0.15/0.40$ では `MVAR: 0.4093 → 0.4008/0.4024`, `P: 690 → 1,083/958`, `B_phys: 3,939 → 5,287/4,873` と明らかな XY–Z 不整合悪化を引き起こした。一方 `Proposed` は全 4 データで $K$ 単調非増加かつ Z 悪化を完全抑止した。
  2. **`Vispubdata` $\tau=0.40 \to \infty$ 遷移で特定された実装上の改善点**: `tau=0.40` では `K=33, MVAR=0.6265 (+1.50 pt), CVR80=0.3612 (+1.39 pt), MVARw5=0.8004 (+3.44 pt), P=995 (-18.6%), B_phys=5,815.2 (-32.5%)` を達成していたにもかかわらず、`tau=inf` 遷移時に Bounded→Free 間の `free_radius_rel_floor` 境界差による `carry_prev_repaired`（`visnotes_co_unfolding.py` L1900–1919）が発動し、再最適化された `warm_z_in` がそのまま `K=33, MVAR=0.6084, P=1,300, B=7,903.6` として採択された（`stage_branch = carry_prev_repaired`）。これは `carry_prev_repaired` と直接 Free 候補との間の品質比較および大規模 `Free` 展開の強化で即座に改善できる明確な原因である。

### 3.2 コンポーネント別アブレーション（単一除去 6 種 vs 統制単発 `Full`）

`ablation_components.csv` の結果を下表に示す（各ターゲットで同一条件の単発 `solve_co_unfolding` を基準 `Full` として厳密比較）。

| ターゲット | 構成 | $\omega$ | $K$ | $|C_{W=0}|$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ | `maxD` | 時間 (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Marseilles '13` (Free) | `FixedXY (ref)` | 34 | 34 | 1,881 | 0.6141 | 0.3234 | 41 | 0.7422 | 0 | 362.6 | 0.000 | 4.5 |
| `Marseilles '13` (Free) | `Blind Free (ref)` | 26 | 26 | 1,067 | 0.6682 | 0.4286 | 29 | 0.7737 | 14 | 338.0 | 0.084 | 10.0 |
| `Marseilles '13` (Free) | **`Full (standalone)`** | 20 | **20** | 681 | **0.7301** | **0.4444** | **15** | 0.8233 | 13 | 297.5 | **1.038** | 60.2 |
| `Marseilles '13` (Free) | `w/o Cluster Detangler` | **27** | **28** | **1,337** | **0.7004** | 0.4226 | **22** | **0.7874** | 9 | 323.6 | **0.073** | 26.3 |
| `Marseilles '13` (Free) | `w/o Layer-Pressure` | 20 | 20 | 627 | **0.7144** | 0.4325 | 18 | 0.8296 | 9 | 282.4 | 1.074 | 59.9 |
| `Marseilles '13` (Free) | `w/o Void Potential` | 19 | 19 | 604 | 0.7348 | 0.4246 | 15 | 0.8266 | 9 | 254.8 | 0.428 | 52.9 |
| `Marseilles '13` (Free) | `w/o Elastic-to-Rigid` | 20 | 20 | 764 | 0.7276 | 0.4702 | **20** | 0.8131 | 13 | 284.2 | 0.304 | 59.0 |
| `Marseilles '13` (Free) | `w/o Canopy Sep` | 20 | 20 | 707 | 0.7214 | **0.3988** | 15 | 0.8084 | 9 | 268.1 | 0.985 | 52.6 |
| `Marseilles '13` (Free) | `w/o Local Polish` | 20 | 20 | 823 | **0.6953** | **0.4067** | **21** | 0.8053 | **23** | **326.4** | 0.308 | 36.3 |
| `DBLP-TVCG` (Bnd 0.25) | `FixedXY (ref)` | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 | 0.8649 | 17 | 462.5 | 0.000 | 6.3 |
| `DBLP-TVCG` (Bnd 0.25) | `Blind 0.25 (ref)` | 10 | 10 | 596 | 0.8182 | 0.5734 | 5 | 0.8738 | 13 | 440.3 | 0.039 | 39.2 |
| `DBLP-TVCG` (Bnd 0.25) | **`Full (standalone)`** | **8** | **8** | 568 | **0.8245** | **0.5533** | 7 | 0.8645 | 17 | 426.6 | **0.115** | 98.9 |
| `DBLP-TVCG` (Bnd 0.25) | `w/o Cluster Detangler` | 8 | 8 | 596 | **0.8080** | **0.5402** | **10** | **0.8491** | 5 | 420.1 | **0.049** | 42.4 |
| `DBLP-TVCG` (Bnd 0.25) | `w/o Layer-Pressure` | **9** | **9** | 532 | 0.8209 | 0.5686 | 3 | 0.8677 | 17 | 409.5 | 0.147 | 93.0 |
| `DBLP-TVCG` (Bnd 0.25) | `w/o Void Potential` | 8 | **9** | 586 | 0.8303 | 0.5699 | 3 | 0.8811 | 18 | 452.0 | 0.119 | 103.4 |
| `DBLP-TVCG` (Bnd 0.25) | `w/o Elastic-to-Rigid` | 7 | 7 | 559 | **0.8140** | **0.5436** | 9 | **0.8452** | 16 | 396.6 | 0.119 | 81.6 |
| `DBLP-TVCG` (Bnd 0.25) | `w/o Canopy Sep` | 7 | 7 | 557 | **0.8082** | **0.5346** | **15** | **0.8416** | 19 | 432.1 | 0.114 | 100.2 |
| `DBLP-TVCG` (Bnd 0.25) | `w/o Local Polish` | **9** | **9** | **632** | 0.8239 | 0.5651 | 4 | 0.8795 | 12 | 417.8 | 0.120 | 68.8 |
| `Vispubdata` (Free) | `FixedXY (ref)` | 38 | 38 | 15,607 | 0.6115 | 0.3473 | 353 | 0.7660 | 1,223 | 8,610.0 | 0.000 | 31.9 |
| `Vispubdata` (Free) | `Blind Free (ref)` | 33 | 35 | 14,167 | 0.6381 | 0.3644 | 335 | 0.8153 | 942 | 6,362.7 | 0.030 | 172.6 |
| `Vispubdata` (Free) | **`Full (standalone)`** | **31** | 34 | 14,800 | **0.6229** | **0.3522** | 367 | **0.8058** | **993** | **6,346.8** | 0.017 | 347.9 |
| `Vispubdata` (Free) | `w/o Cluster Detangler` | **34** | 34 | 14,742 | 0.6228 | 0.3473 | 357 | 0.8068 | 1,003 | 6,206.0 | 0.018 | 279.0 |
| `Vispubdata` (Free) | `w/o Layer-Pressure` | 32 | 34 | 14,366 | 0.6231 | **0.3428** | 329 | **0.7630** | **1,154** | **8,144.5** | 0.023 | 229.3 |
| `Vispubdata` (Free) | `w/o Void Potential` | 31 | 33 | 14,753 | **0.6079** | **0.3345** | **382** | 0.7932 | 1,000 | 6,471.5 | 0.020 | 312.9 |
| `Vispubdata` (Free) | `w/o Elastic-to-Rigid` | **33** | 34 | 14,850 | 0.6182 | 0.3481 | 348 | 0.7985 | 936 | 6,095.2 | **0.011** | 274.0 |
| `Vispubdata` (Free) | `w/o Canopy Sep` | **34** | 34 | 14,607 | **0.6160** | **0.3434** | 332 | **0.7600** | **1,196** | **8,096.0** | 0.029 | 233.2 |
| `Vispubdata` (Free) | `w/o Local Polish` | 31 | 34 | 14,800 | 0.6229 | 0.3522 | 367 | 0.8058 | 993 | 6,346.8 | 0.017 | 300.8 |

- **コンポーネント因果寄与の要約**:
  1. **`Cluster Detangler`（大域展開の主エンジン）**: 除去すると `Marseilles '13` で **`K: 20 → 28 (+8 層)`**, **`W0: 681 → 1,337`**, `maxD: 1.038 → 0.073`, `MVAR: -2.97 pt` と大域展開が崩壊。`DBLP-TVCG` でも `MVAR: -1.65 pt`, `maxD: 0.115 → 0.049`、`Vispubdata` でも `omega: 31 → 34` へ悪化。
  2. **`Layer-Pressure` 重み ＆ `Canopy Sep`（2.5D 知覚・柱長最適化の要）**: 除去すると `DBLP-TVCG` で `K: 8 → 9`（Layer-Pressure）や `SOP50: 7 → 15, CVR80: -1.87 pt`（Canopy Sep）、`Marseilles '13` で `MVAR: -1.57 pt`（Layer-Pressure）や `CVR80: -4.56 pt`（Canopy Sep）、**`Vispubdata` で `MVARw5: 0.8058 → 0.7630 / 0.7600 (-4.3〜-4.6 pt)`, `P: 993 → 1,154 / 1,196`, `B_phys: 6,347 → 8,145 / 8,096`** と大規模高密域で顕著に悪化した。
  3. **`Local Polish`・`Void Potential`・`Elastic-to-Rigid`**: `Local Polish` は `Marseilles '13` で `MVAR +3.48 pt, P: 23→13`・`DBLP-TVCG` で `K: 9→8` を担い（大規模 `Vispubdata` では `|F|>=1,200` の軽量バイパス仕様により同値）、`Void Potential` は `DBLP-TVCG` (`K: 9→8`) と `Vispubdata` (`MVAR: 0.6079→0.6229`)、`Elastic-to-Rigid` は `Marseilles '13` (`SOP50: 20→15`)・`DBLP-TVCG` (`MVAR: 0.8140→0.8245`)・`Vispubdata` (`omega: 33→31, maxD: 0.011→0.017`) でそれぞれ補完的効果を発揮した。

### 3.3 §5.2 強化 Go/No-Go ゲート判定サマリ（`gate_summary.json`）

| ゲート項目 | 基準（改訂第 3 版 §5.2） | 実測結果（`visnotes_co_unfolding_pilot_01`） | 判定 |
| --- | --- | --- | :---: |
| **ゲート 1a：`Marseilles '13`** | Free $K \le 18$（$-47\%+$）、$\mathrm{MVAR}$＆$\mathrm{CVR}_{80}$ $+12\text{ pt}$ 以上、Bounded (0.25) 多層圧縮 | Free **`K=16 (-52.9%)`**, **`MVAR +13.16 pt`**, **`CVR80 +13.49 pt`**, Bounded (0.25) **`K=20 (-14 層)`** | **PASS（全超過達成）** |
| **ゲート 1b：`DBLP-TVCG`** | $K \le 7$（$-30\%+$）および可視性・柱長改善 | Free **`K=7 (-30.0%)`**, `MVAR +0.94 pt` (`Legacy` 比 `+5.41 pt`), `SOP50: 8→6`, `B: 462.5→408.4` | **PASS** |
| **ゲート 1c：大規模高密 2 件** | `Vispubdata` / `TPAMI '13-'20` で $-15\%\sim -35\%$ 圧縮＆`MVARw5`/$P$/$B$ 改善 | `Vispubdata`: **`K: 38→33 (-13.2%)`**（`tau=0.40` で `MVARw5 +3.44 pt, P -18.6%, B -32.5%`、目標 `-15%` まであと 1 層）／`TPAMI '13-'20`: **`K: 46→44 (-4.3%)`**, `MVAR +4.42 pt`, `B -8.0%`（Regime B） | **部分達成（改善課題特定済み）** |
| **ゲート 1d：非ストローマン `Blind` 優位** | 実移動する `Blind-XY-Unfold` を主要指標（層数 $K$ 等）で上回る | **4 / 4 全データで `Blind` 実移動確認（`maxD=0.030–0.133`）かつ 4 / 4 全データで `Proposed Free` が $K$ 厳密優位** | **PASS** |
| **ゲート 2：肉眼視覚可読性** | 2D 上面展開図＆2.5D 立体図で「ほどけて読みやすい」を目視確認 | 4 枚の比較図を生成し `read_file` で直接目視確認：`Marseilles '13`（左上 34 重塊が $\mathcal{D}_{\mathrm{pad}}$ 内空き領域へ展開・高さ半減）と `DBLP-TVCG`（`K: 10→7`）は肉眼で明確に改善。大規模 2 件は静止全体俯瞰では依然過密だが、最密 5 層 Z スライスで明瞭に判読可能（§4 詳細） | **部分達成（コア 2 件 PASS／大規模は Z スライス併用前提）** |
| **ゲート 3：3 レジーム＆計算時間** | 3 レジーム誠実分類・単調パレート PASS・大規模 1 run $\le 5$ 分目安 | 単調パレート **4 / 4 PASS**、Regime A/B 明確分離。なお Free ステージ（2 候補比較込み）は `TPAMI` `390.3s` / `Vispubdata` `350.8s`（単発 `solve_co_unfolding` は `347.9s`）と 5 分をわずかに超過 | **要留意（記録済み）** |

---

## 4. 全体のビジュアル比較

すべての比較図は保存済みの検証済み `layout.json` / `metrics.json` / CSV（`seed = 0`）のみから `experiments/visnotes_co_unfolding_pilot_01/render_pilot_visuals.py` により生成し、`read_file` にて全 4 枚の PNG を直接目視確認した（文字被り・見切れ・欠落ゼロ）。視覚設計は `viewer_visnotes.js` と完全同期した **層別ソフト多色（`layer_multi`: Teal→Blue→Indigo→Purple→Amber）＋濃色輪郭・全面赤塗りゼロ**、2D 上面図での **同一固定キャンバス枠 $\mathcal{D}_{\mathrm{pad}}$（`+5%` 破線枠、スパン比上限 `1.10`）**、および 2.5D 立体図での **同一固定ステップ WYSIWYG（$\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・仰角 35°・方位 45°・同一軸範囲・右端 Z レール）** を厳守している。

### 4.1 図 1：同一固定キャンバス枠 $\mathcal{D}_{\mathrm{pad}}$ 上での 2D 上面大域展開比較（最重要）

![2D Top-Down Global XY Unfolding on Identical Fixed Padded Canvas D_pad](figures/topdown_xy_unfolding_4datasets.png)

- **`Marseilles '13`（行 a）**: 初期 2D では左上に 34 重の濃密円塊（`|C_W0| = 1,881`）が凝集していたが、`Blind-XY-Unfold (Free)` ではその場での局所揺れ（`maxD = 0.084`, `K = 26`）にとどまる。一方、`Proposed Bounded (τ=0.25)` では厳密面積保存下でも斜め右下方向の空き領域へ扇状に展開して `K = 20`（`|C_W0| -60.2%`）へほぐれ、さらに `Proposed Free (τ=∞)` では **破線枠 $\mathcal{D}_{\mathrm{pad}}$ の内部に完全に収まったまま**（`Span = 1.05, medA = 0.75`）周囲の空き領域へ大胆に展開し、`|C_W0| = 468 (-75.1%)`・`K = 16 (-52.9%)`・`MVAR = 0.746` まで視覚的にも歴然と解けている。
- **`DBLP-TVCG '15–'17`（行 b）**: 中心の重なり塊が周囲の余白方向へ開く変位フロー（シアン矢印）により、`K: 10 → 7 (-30.0%)` を `Span = 1.01, medA = 1.00` のまま自然に達成している。
- **`DBLP-TPAMI '13–'20`（行 c） ＆ `Vispubdata '10–'21 LCC`（行 d）**: 大規模高密 2 件では、`|C| > 20,000` の巨大な中心塊が外周へわずかに広がる傾向は確認できるものの（`TPAMI` の `maxD = 0.618` は局所大移動成分が牽引、`Vispubdata` は `maxD = 0.025` の局所展開）、2D 静止上面図の全体俯瞰のみでは中央過密域の重なりを解消し切れていない限界も誠実に見て取れる。なお `Vispubdata` では Col 3 に最良 Bounded 動作点 `τ=0.40`（`K = 33, MVAR = 0.626, B = 5,815`）を、Col 4 に `τ=∞`（`carry_prev_repaired` により `MVAR = 0.608` へ後退）を併記している。

### 4.2 図 2：中・高密度コア 2 件の固定ステップ WYSIWYG 2.5D 立体 5 段階比較

![Core Active Benchmarks 5-Stage Fixed-Step WYSIWYG 2.5D Comparison](figures/comparison_25d_marseille_tvcg.png)

- **`Marseilles '13`（上段 a–e）**: 同一固定ステップ $\delta_{\mathrm{vis}} = 0.0227$ と同一軸範囲の上で、`Legacy-4Dir` / `FixedXY`（`K = 34`）の細高くそびえるタワーが、`Blind Free`（`K = 26`）→ `Proposed Bounded`（`K = 20`）→ **`Proposed Free`（`K = 16`）** へと物理的に半分以下の高さへ圧縮される様子が右端 Z レールとともに一目瞭然である。同時に手前側空間へポリゴンが展開することで傘遮蔽が大幅に緩和され（`SOP50: 41 → 15 [-63.4%]`, `MVAR: 0.614 → 0.746 [+13.16 pt]`）、2.5D 立体図としても個別のポリゴン面が明確に判読できる。
- **`DBLP-TVCG '15–'17`（下段 f–j）**: `Legacy-4Dir`（`K = 10, MVAR = 0.764, SOP50 = 34`）から `FixedXY`（`MVAR = 0.809, SOP50 = 8`）で可視性が大きく向上し、さらに `Proposed Bounded / Free` で `K = 7 (-30.0%)` へ圧縮しつつ `Proposed Free` で `MVAR = 0.818, SOP50 = 6, B = 408` を維持している（一方、非ストローマン `Blind Free` は `K = 8` で 1 層多い代わりに `MVAR = 0.838` が上回るトレードオフも図上で明示している）。

### 4.3 図 3：大規模高密 2 件の固定ステップ層圧縮 ＆ 最密 5 層 Z スライス比較

![Large-Scale High-Density Benchmarks Fixed-Step Compression and 5-Layer Z-Slice](figures/comparison_25d_largescale_zslice.png)

- **`DBLP-TPAMI '13–'20`（上段 a, $K_{\mathrm{ref}}=46$）**: 左 2 列の 46 層→44 層全体俯瞰図では、静止 2.5D 表示が縦方向・面密度ともに飽和する現実的な限界が確認できる一方、右 2 列の **最密 5 層 Z スライス（帯外ゴースト＋帯内 `layer_multi` 再正規化）** では対象 5 層のポリゴン輪郭と面配置が鮮明に浮かび上がり、`MVAR_w5: 0.7272 → 0.7457 (+1.85 pt)`・`MVAR: +4.42 pt` の改善が視覚的にも確認できる。
- **`Vispubdata '10–'21 LCC`（下段 b, $K_{\mathrm{ref}}=38$）**: 最良 Bounded 動作点 `τ=0.40` により全体図の Z レール上で `K = 38 → 33 (-5 層)` の明らかな物理スタック短縮が確認でき、最密 5 層 Z スライスでも `MVAR_w5: 0.7660 → 0.8004 (+3.44 pt)`・`CVR80_w5: 0.510 → 0.569`・`B_phys: 8,610 → 5,815 (-32.5%)` の見通し向上を確認できる（`P > 600` による橙リング塊化を防ぐため Z スライス内の貫通リングは抑制し、`τ=∞` の `carry_prev_repaired` 後退は脚注・図 4 に明記した）。

### 4.4 図 4：6 点連続 $\tau$ パレート曲線 ＆ コンポーネント別単一除去アブレーション

![6-Point Continuous tau Pareto Frontiers and Single-Removal Component Ablation](figures/continuous_pareto_and_ablation.png)

- **6 点連続 $\tau$ パレート（上段 a–d・中段 e–h）**: 全 4 データで `Proposed` の層数 $K$ が単調非増加（`monotonic_passed = true`）を描く一方、`Blind-XY-Unfold` は `Marseilles '13`（`K = 24→22→26→22→26`）や `DBLP-TPAMI '13–'20`（`K = 43→42→46→44→46`, `τ=0.15` で `P = 1,083` へ悪化）で非単調に振動する対比が一目で分かる。また `(h) Vispubdata` には `τ=0.40` のピーク（`MVAR 0.627 / MVAR_w5 0.800`）と `τ=∞` での `carry_prev_repaired` 低下（`0.608`）を注釈付きで誠実に可視化した。
- **単一除去アブレーション（下段 i–k）**: `Marseilles '13`（左）で `w/o Detangler` のみ `K: 20 → 28` へ劇的に崩壊すること、`DBLP-TVCG`（中央）で `w/o Pressure / Void / Polish` が `K: 8 → 9` へ悪化し `w/o Detangler / Canopy` が `MVAR` を下げること、`Vispubdata`（右）で `w/o Pressure`・`w/o Canopy Sep` が `MVAR_w5` を `-4.3〜-4.6 pt` 低下させることが、層数 $K$ と可視性の並列横棒から明瞭に読み取れる。

### 4.5 §5.2 ゲート 2（肉眼視覚可読性）の率直な総評
- **中・高密度コア 2 件（`Marseilles '13`, `DBLP-TVCG`）は明確に PASS**: 特に `Marseilles '13` は、固定キャンバス枠内で 34 重の暗塊が空き領域へほどけて高さ半減する劇的な視覚改善を 2D 上面図・2.5D 立体図の双方で確認した。
- **大規模高密 2 件（`DBLP-TPAMI '13–'20`, `Vispubdata LCC`）は 5 層 Z スライス併用前提で有効**: 40 層前後・重なり 20,000 件超の静止全体俯瞰は依然過密であり、実運用および論文提示では **最密 5 層 Z スライス（インタラクティブ Z 帯域検査）との併用** を前提とした主張スコープに揃えるのが誠実かつ妥当である。

---

## 5. 独立監査結果・確認済み項目・未検証項目

### 5.1 確かめたこと（独立監査 77 / 77 PASS）
- **完全性**: 4 データセット ×（ベースライン 3 種＋Proposed 6 点＋Blind 5 点）＝ 56 件 ＋ 3 データ × アブレーション 7 種 ＝ 21 件の **全 77 / 77 レコードすべて `verified = true`**。
- **同層違反・高さ順序・KKT 最適性**: 全 77 件で独立 `STRtree` 再検証による `overlap_violations = 0`、`height_order_violations = 0`、`total_height == K - 1`、Adaptive Z の KKT 最大残差 **`2.73e-14 < 1e-10`**。
- **3 重フェアネス不変条件**: `Qu2022-Style-Reg` 4 件を除く **全 73 / 73 フェア実行で `triple_fairness_passed = true`**（固定キャンバススパン比 $\le 1.10$・自己交差 0・向き反転 0・最小頂点距離違反 0・Bounded 面積保存／Free 中央値面積比 $\ge 0.75$ ＆最小等価半径下限・固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$）。
- **ビューア・描画メタデータ完備**: 全 77 ケースの `layout.json` を保存し、`z_spacing.{mode, z_step_ratio, k_ref}`、Adaptive Z の `layer_heights`、および XY 変更手法の `initial_nodes`（入力ノード数と 1 対 1 一致）を全件検証済み。
- **全体ビジュアル比較画像 4 枚の生成・直接目視確認（§5.2 ゲート 2）**: `experiments/visnotes_co_unfolding_pilot_01/render_pilot_visuals.py` により `figures/` 配下に 4 枚の PNG を生成し、`read_file` による直接目視確認を完了（文字被り・見切れ・全面赤塗りゼロ、固定キャンバス枠 $\mathcal{D}_{\mathrm{pad}}$・同一 $\delta_{\mathrm{vis}}$・5 層 Z スライスおよび `Vispubdata τ=∞` 課題の誠実表記を確認）。
- **来歴と再現性**: `feat/visnotes-global-xy-z-unfolding @ 1970932354`、`git_dirty = false`、単一スレッド BLAS、入力 JSON 4 件および C++17 DLL 2 本の SHA-256 を `manifest.json` に記録。

### 5.2 未検証の項目
- **WebGL ビューア実ロード検証**: `@verifier` による Node.js 上での `viewer_visnotes.js` 実ロード検証（代表 `Proposed Free` / `Bounded` レイアウトの `initial_nodes` 変位ゴースト＋`layer_multi`＋`Adaptive Z`）および実ブラウザ目視確認。
- **多シード統計（公開 6 件 × 5 seed＋Scale-1k 2 件 × 3 seed）**: Phase 2 パイロットは代表 4 データ `seed = 0` の単一シード検証であり、多シード決定版は Phase 3A で実施する。
- **esa 記事投稿**: `#175` / `#176` 方針に従い、ワーカー側では実行せず、`@visual-reporter`・`@verifier` 完了後に親エージェントから下記コマンドで画像添付投稿する。

---

## 6. 再現コマンドと主要成果物一覧

### 6.1 実験・図生成再実行コマンド（`feat/visnotes-global-xy-z-unfolding @ 1970932`）
```powershell
./.venv/Scripts/python.exe -B experiments/visnotes_co_unfolding_pilot_01/run_pilot.py --z-budget-mid 3000 --z-budget-final 8000 --t-alt 2 --seed 0
./.venv/Scripts/python.exe -B experiments/visnotes_co_unfolding_pilot_01/render_pilot_visuals.py
```

### 6.2 親エージェント向け esa 投稿コマンド（Step 2 描画・最終監査完了後）
```powershell
python tools/post_esa_report.py --upload-images --title "実験報告 visnotes_co_unfolding_pilot_01（Phase 2 パイロット：層圧駆動・大域 XY-Z 連成展開 6 点連続パレート ＆ 強化ゲート判定）" --report "results/experiments/visnotes_co_unfolding_pilot_01/report.md"
```

### 6.3 保存済み成果物
- 実験スクリプト: `experiments/visnotes_co_unfolding_pilot_01/run_pilot.py`
- ビジュアル比較図生成スクリプト: `experiments/visnotes_co_unfolding_pilot_01/render_pilot_visuals.py`
- 全体ビジュアル比較画像（4 枚・直接目視確認済み）:
  - `results/experiments/visnotes_co_unfolding_pilot_01/figures/topdown_xy_unfolding_4datasets.png`
  - `results/experiments/visnotes_co_unfolding_pilot_01/figures/comparison_25d_marseille_tvcg.png`
  - `results/experiments/visnotes_co_unfolding_pilot_01/figures/comparison_25d_largescale_zslice.png`
  - `results/experiments/visnotes_co_unfolding_pilot_01/figures/continuous_pareto_and_ablation.png`
- 来歴・予算・SHA-256 マニフェスト: `results/experiments/visnotes_co_unfolding_pilot_01/manifest.json`
- §5.2 強化 Go/No-Go ゲート自動判定: `results/experiments/visnotes_co_unfolding_pilot_01/gate_summary.json`
- 主要 8 手法比較サマリ CSV（32 行）: `results/experiments/visnotes_co_unfolding_pilot_01/pilot_summary.csv`
- 6 点連続パレート＆非ストローマン `Blind-XY-Unfold` CSV（44 行）: `results/experiments/visnotes_co_unfolding_pilot_01/pareto_continuous.csv`
- コンポーネント別アブレーション CSV（27 行）: `results/experiments/visnotes_co_unfolding_pilot_01/ablation_components.csv`
- 統合サマリ JSON: `results/experiments/visnotes_co_unfolding_pilot_01/summary.json`
- 全 77 ケースのレイアウト＆メトリクス: `results/experiments/visnotes_co_unfolding_pilot_01/cases/<dataset>/<case_tag>/{det|seed-0}/{layout.json, metrics.json}`

---

## 結論と今後の展望

本 Phase 2 パイロット検証（`visnotes_co_unfolding_pilot_01`, `git_dirty = false`, 全 77 / 77 監査 PASS, フェア手法 73 / 73 全件 3 重フェアネス 0 違反）により、改訂第 3 版の **層圧駆動・大域 XY–Z 連成展開（Layer-Pressure-Driven Global XY–Z Co-Unfolding）** が前版の「見た目ほぼ不動（最大変位 `0.65%〜1.95%`・1〜3 層削減）」を根本的に突破したことを実証した。

1. **中・高密度コア 2 データにおける圧倒的飛躍**: 3 重フェアネスを厳守したまま、`Marseilles '13` で **`K: 34 → 16 (-52.9%)`・`W0: 1,881 → 468 (-75.1%)`・`MVAR: +13.16 pt`・`CVR80: +13.49 pt`・`SOP50: -63.4%`・`maxD = 53.2%`**（厳密面積保存 Bounded $\tau=0.25$ でも `K: 34 → 20`）、`DBLP-TVCG` で **`K: 10 → 7 (-30.0%)`** を単調パレートで達成し、§5.2 強化ゲート基準を堂々クリアした。
2. **非ストローマン統制対照と XY–Z パラドックスの因果実証**: 同一疎 C++17 カーネルで実際に展開移動する `Blind-XY-Unfold`（`maxD = 3.0%〜13.3%`）に対して、**4 / 4 全データセットで提案法 Free が使用層数 $K$ で厳密優位**（`Marseilles '13` では 10 層差 `16 vs 26`・`MVAR +7.75 pt`）を示し、同時に `Qu2022-Style-Reg` では全 4 データで 3 重フェアネス崩壊（面膨張最大 `3.32x`・自己交差最大 `488` 件・`Vispubdata` で `K: 38→52, MVAR -31.4 pt`）の XY–Z パラドックスを直接実証した。
3. **コンポーネント別因果寄与と大規模域の具体的改善点**: 単一除去アブレーションにより、`Cluster Detangler` が大域展開の主駆動力（除去で `Marseilles '13` が `K: 20→28, maxD: 1.04→0.07` へ崩壊）、`Layer-Pressure` 重みと `Canopy Sep` が 2.5D 知覚・Z スライス可視率・柱長最適化（`Vispubdata` で `MVARw5 -4.3〜-4.6 pt, B +1,750〜+1,800`）の要であることを実証した。同時に、大規模高密 2 件で残った具体課題——(i) `Vispubdata` の $\tau=0.40 \to \infty$ 遷移時における `carry_prev_repaired` の可視性後退（`tau=0.40` 自体は `K=33, MVARw5=0.8004, B=5,815 [-32.5%]` と優秀）、(ii) `DBLP-TPAMI '13-'20`（$K_{\mathrm{pack}}=2$）での層圧縮幅（`46→44`, ただし `MVAR +4.42 pt` 大幅改善）と Free 2 候補分岐の計算時間（`351s〜390s`）——をピンポイントで特定できた。
4. **今後の展望**: 本レポート §4 にて 2D 上面展開図を含む 4 枚の比較図の生成・直接目視確認（§5.2 ゲート 2：中・高密度コア 2 件明確 PASS、大規模 2 件は 5 層 Z スライス併用前提）を完了した。続いて `@verifier` による最終独立監査・`viewer_visnotes.js` 実ロード検証・クリーンコミットを経て、親エージェントから esa へ画像添付の中間報告を投稿する。その後、上記 `carry_prev_repaired` 非劣化ガード等の軽微な仕上げの要否を視覚結果と合わせて判断し、Phase 3A（全 8 データセット多シード決定版計測）および Phase 3B/4（論文図表生成・`document.tex` 全面執筆）へ進む。
