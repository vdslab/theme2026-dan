# 実験報告 `visnotes_ab_comparison_01`：方針 A（XY 固定＋視覚改修）vs 方針 B（XY 緩和・共最適化）の統一比較検証

## 1. 実験の目的

本実験（`visnotes_ab_comparison_01`）では、2.5D 平行平面ハイパーグラフ可視化における以下の 2 方針を、同一の Z 最適化計算予算・同一の評価式・同一の 2× DPR レンダリング条件の下で統一比較し、データ特性（レジーム R1–R4）ごとの定量・視覚性能を明らかにすることを目的とした。

- **方針 A（入力 XY 保持＋多目的 Z 最適化＋ビューア視覚改修）**: 入力の 2D 座標とメンタルマップを保持したまま、厳密 C2 局所修復＋4 方位対称投影ペナルティ付き Z 層最適化（`A1_fixed_l0`）、および 1-hop 貫通警告リング（`?pierce=1`）・Z スライス帯ゴースト表示（`?zghost=1`）・Accordion 2.0× 展開による視覚可読性向上を検証する。
- **方針 B（XY 緩和・再配置・2.5D 共最適化）**: 有界な剛体パッキング＋単調 XY 緩和（`B1_l05_l1`）、素朴な 2D 再配置対照（`B0_sfdp_4dir`）、および自由 XY–Z 共最適化（`B2_coopt_mode_b`）を比較し、**「2D 再配置単体（`B0`）の効果」と「共最適化（`B2`）の純増効果」を分離計測**する。

あわせて、従来の計測基盤に存在した 3 つの交絡要因を解消した：
1. **`solve_layers_compact.py` の探索タイマー分離（`budget_mode="search"`）**: 前処理（`STRtree` 重なり抽出・4 方位投影テーブル構築）後に探索用 `deadline` を再設定し、大規模データで Z-SA が 0 反復終了する不具合を解消（実反復数 `sa_iterations`・`search_seconds` を記録）。
2. **`experiments/free_xy_coopt_01/coopt_v2.py` の大規模・中規模クランプ解除（`disable_large_graph_clamp=True`）**: 既存挙動の後方互換（既定 `False`）を保ちつつ、統一最終 Z 反復数 `20,000` を全データへ公平適用。
3. **`masuta.csv` 単独データ生成（`prepare_masuta_fresh.py`）**: `original.json`・`original.txt` を一切参照せず、`masuta.csv` のみから決定論的クリーニング＋bipartite `sfdp`＋`safe_starrize` により `masuta_from_csv.json` および臓器別サブグラフ 2 種を新規生成。

---

## 2. 実験条件・比較手法・入力データ・計算予算

### 2.1 比較手法（核心 5 条件）

| 条件 ID | 位置づけ | 2D XY 処理 | Z 層割り当て |
| --- | --- | --- | --- |
| `A0_greedy` | 比較起点（軽量ベースライン） | 入力 XY 無変更 | `greedy-input`（SA 0 反復） |
| `A1_fixed_l0` | 方針 A（XY 保持） | `L0_c2_fixed`（厳密 C2 修復） | 統一 C1 `proj35_4dir_w10`（20,000 反復） |
| `B1_l05_l1` | 方針 A+ / 有界 XY 緩和 | `L0.5` 剛体パッキング＋`L1` 単調緩和 C2+ | 統一 C1 `proj35_4dir_w10`（20,000 反復） |
| `B0_sfdp_4dir` | 方針 B 素朴対照（Free-XY 単体） | bipartite `sfdp` 2D 再配置＋`safe_starrize` | 統一 C1 `proj35_4dir_w10`（20,000 反復） |
| `B2_coopt_mode_b` | 方針 B 共最適化 | `CoOpt_v2_ModeB`（`disable_large_graph_clamp=True`） | 統一最終 Z 最適化（20,000 反復） |

### 2.2 入力データセット（8 種・4 レジーム R1–R4）

| Tier | データセット | 頂点数 $V$ | 辺数 $E$ | 面数（$\ge 3$） | 入力重なり総数 | 共有 0 重なり（比率） | 入力 SHA-256（先頭 12 桁） |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| **R1**（疎・準平面） | `dblp_tpami` | 314 | 126 | 106 | 16 | 0 (0.0%) | `54b13b28b6dd` |
| **R1**（疎・準平面） | `dblp_tor_2020` | 527 | 232 | 174 | 28 | 0 (0.0%) | `e6ca831a5294` |
| **R2**（中規模） | `dblp_tvcg` | 1,008 | 429 | 361 | 973 | 634 (65.2%) | `01ae9296276f` |
| **R2**（中規模・CSV 単独） | `organ_urologic_from_csv` | 57 | 31 | 31 | 161 | 48 (29.8%) | `72fc96d9b675` |
| **R2**（中規模・CSV 単独） | `organ_gynecologic_from_csv` | 57 | 41 | 41 | 284 | 48 (16.9%) | `7a550ccfba0e` |
| **R3**（破綻入力・極密集） | `marseille_fixed` | 137 | 126 | 126 | 2,243 | 1,881 (83.9%) | `cd241230e59a` |
| **R3**（破綻入力・極密集） | `dblp_tpami_2020` | 2,054 | 947 | 815 | 21,127 | 19,859 (94.0%) | `9b4a28bcd600` |
| **R4**（内在高クリーク・CSV 単独） | `masuta_from_csv` | 454 | 375 | 159 | 3,712 | 1,894 (51.0%) | `5346679a95f3` |

### 2.3 Seed・計算予算・実行環境

- **総ケース数**: 8 データセット × 5 条件 × 3 seeds（`seed = 0, 1, 2`）＝ **120 ケース**（逐次実行）。
- **統一 Z-SA 予算**: `z_max_iterations = 20,000`、`search_time_budget = 60.0s`、`budget_mode = "search"`（0 反復打ち切り禁止および厳密 20,000 反復アサーション、`reference_re_eval` 非流用）。
- **実行環境**: `.venv\Scripts\python.exe`（Python `3.11.5`, NumPy `2.4.6`, SciPy `1.17.1`, Shapely `2.1.2`）、単スレッド BLAS 固定（`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`）、ネイティブ DLL 3 種（`compact_search.dll`, `coopt_25d_kernel.dll`, `xy_repair_kernel.dll`）。
- **評価尺度**: 4 方位投影誤交差（FP）は **`core_q5_95`**（`FP4_core`）を主尺度、`median_edge`（`FP4_med`）を副尺度、`span` を参考尺度として真交差（`TP_core`）と分離報告。あわせて 2D 多角形品質（正多角形比 `Reg`、鋭角 `<15°` 面数、誤包含 `FI`）、メンタルマップ（`kNN5`, `kNN10`, 正規化変位 `Disp`）、外れ枝膨張比（`Infl = xy_span / core_span_q5_95`）を統一算出した。

---

## 3. 主要な定量評価結果

### 3.1 全 8 データセット × 5 条件（3 seeds 中央値［最小–最大］）

| Tier | Dataset | Method | K | B | P(z) | 0-Sh | FP4_core (Med / Max) | TP_core | FP4_med | Reg | `<15°` | FI | kNN5 | kNN10 | Disp | Infl | Time(s) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **R1** | `dblp_tpami` | `A0_greedy` | 3 | 23 | 0 | 0 | 0.0 / 0 | 18.2 | 0.0 | 1.85 | 7 | 4 | 1.000 | 1.000 | 0.0000 | 1.15 | 1.4 |
| R1 | `dblp_tpami` | `A1_fixed_l0` | **3** | 20 | **0** | **0** | 0.2 / 1 | 25.0 | **0.0** | 1.28 | 3 | 4 | 0.811 | 0.886 | 0.0059 | 1.16 | 18.7 |
| R1 | `dblp_tpami` | **`B1_l05_l1`** | **3** | **17** | **0** | **0** | 0.2 / 1 | 17.8 | **0.0** | 1.19 | **1** | **0** | 0.792 | 0.868 | 0.0100 | **1.14** | 6.8 |
| R1 | `dblp_tpami` | `B0_sfdp_4dir` | 3 | 27 | 0 | 2 | 2.5 / 3 | 24.5 | 2.0 | 1.73 | 9 | 9 | 0.715 | 0.742 | 0.7376 | 1.15 | 3.0 |
| R1 | `dblp_tpami` | `B2_coopt_mode_b` | 4 | 62 | 0 | 1 | 7.2 / 10 | 75.0 | 3.5 | **1.16** | **1** | 11 | 0.466 | 0.612 | 0.8340 | 1.24 | 4.4 |
| **R1** | `dblp_tor_2020` | `A0_greedy` | 3 | 67 | 0 | 0 | 0.2 / 1 | 34.5 | 0.0 | 2.31 | 11 | 9 | 1.000 | 1.000 | 0.0000 | 1.17 | 2.5 |
| R1 | `dblp_tor_2020` | `A1_fixed_l0` | **3** | 57 | **0** | **0** | 2.0 / 3 | 44.8 | 0.5 | 1.49 | 5 | 8 | 0.817 | 0.884 | 0.0045 | 1.17 | 20.9 |
| R1 | `dblp_tor_2020` | **`B1_l05_l1`** | **3** | **51** | **0** | **0** | 2.0 / 3 | 33.8 | 0.5 | 1.16 | **0** | **0** | 0.763 | 0.847 | 0.0082 | **1.16** | 29.2 |
| R1 | `dblp_tor_2020` | `B0_sfdp_4dir` | 3 [3–4] | 72 | 0 | 2 | 3.2 / 6 | 42.8 | 2.0 | 1.92 | 18 | 13 | 0.684 | 0.717 | 0.4089 | 1.20 | 4.8 |
| R1 | `dblp_tor_2020` | `B2_coopt_mode_b` | 5 [4–5] | 114 | 0 | 4 | 12.2 / 16 | 126.8 | 7.5 | **1.10** | 1 | 6 | 0.419 | 0.536 | 0.5700 | 1.27 | 7.3 |
| **R2** | `dblp_tvcg` | `A0_greedy` | 10 | 704 | 81 | 634 | 660.0 / 704 | 472.2 | 642.5 | 3.41 | 66 | 663 | 1.000 | 1.000 | 0.0000 | 1.49 | 8.6 |
| R2 | `dblp_tvcg` | `A1_fixed_l0` | 10 | 397 | 14 | 634 | 634.2 / 655 | 507.2 | 646.2 | 2.43 | 39 | 627 | **0.878** | **0.900** | **0.0028** | 1.49 | 34.4 |
| R2 | `dblp_tvcg` | **`B1_l05_l1`** | 9 | **372** | 7 | **484** | 591.8 / **597** | 482.0 | 582.0 | **1.93** | **34** | 163 | 0.617 | 0.717 | 0.0139 | 1.43 | 51.2 |
| R2 | `dblp_tvcg` | `B0_sfdp_4dir` | 8 [7–10] | 389 | 18 | 664 | 634.0 / 671 | 446.0 | 649.5 | 2.89 | 113 | 576 | 0.404 | 0.410 | 0.4411 | **1.41** | 14.3 |
| R2 | `dblp_tvcg` | **`B2_coopt_mode_b`** | **8** [7–8] | 381 | **4** | 507 | **577.0** / 603 | 464.8 | **577.2** | 2.56 | 97 | **133** | 0.479 | 0.585 | 0.0239 | 1.48 | 19.8 |
| **R2** | `organ_urologic_from_csv` | `A0_greedy` | 11 | 243 | 20 | 48 | 50.8 / 56 | 120.5 | 50.8 | 19.12 | 10 | 39 | 1.000 | 1.000 | 0.0000 | 1.46 | 1.0 |
| R2 | `organ_urologic_from_csv` | `A1_fixed_l0` | 10 | 157 | 8 | 48 | 50.0 / 57 | 118.2 | 50.5 | 18.74 | 9 | 36 | **0.860** | **0.891** | **0.0166** | 1.35 | 15.5 |
| R2 | `organ_urologic_from_csv` | `B1_l05_l1` | **7** | 126 | 7 | 29 | 35.2 / 41 | 114.2 | 34.5 | 5.10 | 4 | **13** | 0.758 | 0.809 | 0.0402 | 1.36 | 8.8 |
| R2 | `organ_urologic_from_csv` | `B0_sfdp_4dir` | **7** [6–7] | **119** | **4** | 15 | 13.0 / 15 | 104.5 | 13.8 | 2.43 | 7 | 25 | 0.498 | 0.560 | 1.5790 | **1.14** | 1.9 |
| R2 | `organ_urologic_from_csv` | **`B2_coopt_mode_b`** | **7** | 129 | **4** | **11** | **11.5 / 14** | 120.2 | **12.2** | **1.68** | **2** | 34 | 0.344 | 0.460 | 1.5110 | 1.42 | 2.5 |
| **R2** | `organ_gynecologic_from_csv` | `A0_greedy` | 14 | 443 | 36 | 48 | 46.2 / 49 | 219.2 | 46.8 | 5.88 | 21 | 63 | 1.000 | 1.000 | 0.0000 | 1.58 | 1.6 |
| R2 | `organ_gynecologic_from_csv` | `A1_fixed_l0` | 13 | 274 | 15 | 48 | 46.0 / 52 | 225.8 | 47.2 | 3.12 | 19 | 57 | **0.944** | **0.970** | **0.0139** | **1.18** | 18.1 |
| R2 | `organ_gynecologic_from_csv` | `B1_l05_l1` | **10** | 217 | 7 | 33 | 34.8 / 43 | 226.5 | 36.5 | 3.08 | 4 | 17 | 0.765 | 0.832 | 0.0330 | 1.52 | 16.3 |
| R2 | `organ_gynecologic_from_csv` | `B0_sfdp_4dir` | **10** [9–10] | 216 | 7 | 26 | 20.5 / 23 | 198.8 | 22.0 | 2.75 | 9 | 39 | 0.481 | 0.539 | 1.6779 | 1.63 | 2.3 |
| R2 | `organ_gynecologic_from_csv` | **`B2_coopt_mode_b`** | **10** | **210** | **2** | **9** | **8.2 / 10** | 230.0 | **10.5** | **1.74** | **2** | **14** | 0.386 | 0.482 | 1.5073 | 1.27 | 3.4 |
| **R3** | `marseille_fixed` | `A0_greedy` | 36 | 1041 | 0 | 1881 | 737.8 / 966 | 179.8 | 592.2 | 3.25 | 57 | 0 | 1.000 | 1.000 | 0.0000 | 1.10 | 5.6 |
| R3 | `marseille_fixed` | `A1_fixed_l0` | 34 | 355 | 0 | 1881 | 659.0 / 725 | 283.5 | 519.0 | 2.68 | 50 | **0** | **0.896** | **0.969** | **0.0087** | **1.11** | 25.2 |
| R3 | `marseille_fixed` | `B1_l05_l1` | 34 | 317 | 0 | 1797 | 879.8 / 945 | 325.0 | 469.0 | 2.23 | 41 | **0** | 0.616 | 0.684 | 0.2876 | 1.28 | 18.3 |
| R3 | `marseille_fixed` | **`B0_sfdp_4dir`** | **6** [6–7] | **92** | 0 [0–1] | 25 | **22.0 / 25** | 144.5 | 21.5 | 3.07 | 44 | 12 | 0.175 | 0.231 | 0.4309 | 1.19 | 3.3 |
| R3 | `marseille_fixed` | **`B2_coopt_mode_b`** | 7 [6–7] | 102 | 0 [0–1] | **19** | 22.2 / 26 | 192.8 | **21.0** | **1.40** | **8** | 10 | 0.232 | 0.282 | 0.4192 | 1.13 | 4.8 |
| **R3** | `dblp_tpami_2020` | `A0_greedy` | 58 | 7345 | 1949 | 19859 | 15555.5 / 16158 | 1174.8 | 16012.5 | 3.05 | 230 | 12511 | 1.000 | 1.000 | 0.0000 | 1.66 | 87.4 |
| R3 | `dblp_tpami_2020` | `A1_fixed_l0` | 46 | 4782 | 1038 | 19859 | 14888.0 / 15396 | 1302.8 | 15354.2 | 2.79 | 229 | 12502 | **0.997** | **0.997** | **0.0000** | 1.66 | 182.6 |
| R3 | `dblp_tpami_2020` | `B1_l05_l1` | 44 | 4314 | 803 | 17994 | 14425.8 / 15420 | 1297.8 | 15234.0 | **2.60** | **196** | 8576 | 0.616 | 0.709 | 0.0091 | 1.64 | 188.1 |
| R3 | `dblp_tpami_2020` | **`B0_sfdp_4dir`** | **13** [12–15] | **1210** | 87 | 2107 | 2088.2 / **2129** | 956.0 | 2103.8 | 3.65 | 324 | 1506 | 0.160 | 0.152 | 0.2794 | 1.60 | 43.2 |
| R3 | `dblp_tpami_2020` | **`B2_coopt_mode_b`** | **13** [12–15] | 1413 | **44** | **1744** | **2061.5** / 2178 | 1173.8 | **1970.5** | 3.11 | 245 | **397** | 0.101 | 0.114 | 0.2715 | **1.44** | 57.1 |
| **R4** | `masuta_from_csv` | `A0_greedy` | 43 | 8046 | 1706 | 1894 | 1610.0 / 1882 | 1441.5 | 1769.8 | 5.34 | 62 | 2834 | 1.000 | 1.000 | 0.0000 | 5.35 | 19.4 |
| R4 | `masuta_from_csv` | `A1_fixed_l0` | 38 | 4729 | 1057 | 1894 | 1617.8 / 1709 | 1605.2 | 1743.2 | 5.29 | 62 | 2831 | **0.991** | **0.991** | **0.0001** | 5.35 | 53.7 |
| R4 | `masuta_from_csv` | **`B1_l05_l1`** | **37** [36–37] | **4528** | **826** | **1758** | 1617.5 / 1686 | 1617.0 | 1723.8 | **4.28** | **49** | **2234** | 0.747 | 0.820 | 0.0241 | **3.08** | 73.6 |
| R4 | `masuta_from_csv` | `B0_sfdp_4dir` | 39 [38–39] | 4808 | 1120 | 1945 | 1618.0 / 1701 | 1608.2 | 1753.8 | 5.34 | 68 | 2902 | 0.408 | 0.474 | 0.1308 | 5.35 | 20.3 |
| R4 | `masuta_from_csv` | `B2_coopt_mode_b` | 38 [38–39] | 4747 | 1046 | 1821 | **1567.8 / 1676** | 1594.8 | **1699.5** | 4.87 | 51 | 2648 | 0.721 | 0.804 | 0.0050 | 5.64 | 34.0 |

### 3.2 `B0_sfdp_4dir` vs `B2_coopt_mode_b` の純粋な共最適化効果分解

素朴な Free-XY 対照（`B0_sfdp_4dir`）に対する `B2_coopt_mode_b` の中央値変化率：

| Tier | Dataset | `K` | `B` | `P(z)` | `0-Sh` | `FP4_core` | `Reg` | `<15°` | `FI` | 傾向 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| R1 | `dblp_tpami` | `3→4` (+33%) | +129.6% | 0→0 | -50.0% | +190.0% | -33.2% | 9→1 | 9→11 | 3D 指標が大幅悪化 |
| R1 | `dblp_tor_2020` | `3→5` (+67%) | +58.3% | 0→0 | +100.0% | +276.9% | -42.7% | 18→1 | 13→6 | 3D 指標が大幅悪化 |
| R2 | `dblp_tvcg` | `8→8` (0%) | -2.1% | **-77.8%** | **-23.6%** | **-9.0%** | -11.6% | 113→97 | **-76.9%** | `B0` に対し明確な純増改善 |
| R2 | `organ_urologic_from_csv` | `7→7` (0%) | +8.4% | 0.0% | **-26.7%** | **-11.5%** | **-31.0%** | **7→2** | +36.0% | `0-sh`/FP/2D 形状で純増改善 |
| R2 | `organ_gynecologic_from_csv` | `10→10` (0%) | -2.8% | **-71.4%** | **-65.4%** | **-59.8%** | **-36.9%** | **9→2** | **-64.1%** | 全 8 データ中最大の純増改善 |
| R3 | `marseille_fixed` | `6→7` (+17%) | +10.9% | 0→0 | **-24.0%** | +1.1% | **-54.5%** | **44→8** | -16.7% | 3D 削減の 97% は `B0` 由来；`B2` は 2D 形状を上乗せ |
| R3 | `dblp_tpami_2020` | `13→13` (0%) | +16.8% | **-49.4%** | **-17.2%** | -1.3% | **-14.8%** | **324→245** | **-73.6%** | 3D 削減の 86–92% は `B0` 由来；`B2` は `P`/`FI`/形状を上乗せ |
| R4 | `masuta_from_csv` | `39→38` (-2.6%) | -1.3% | -6.6% | -6.4% | -3.1% | -8.8% | 68→51 | -8.8% | 小幅改善に留まり `B1_l05_l1` に及ばず |

### 3.3 4 レジーム別の定量傾向

1. **R1（疎・準平面：`dblp_tpami`, `dblp_tor_2020`）**: **`B1_l05_l1` と `A1_fixed_l0` が全指標で優位**。`B1_l05_l1` は最小層数 `K=3`、最小柱長 `B=17 / 51`、`P=0`、`0-sh=0`、`FI=0`、`<15°=0–1`、高いメンタルマップ（`kNN10=0.847–0.868`）を両立。一方 `B2_coopt_mode_b` は `B` を 2.0–3.6 倍、`FP4_core` を 6–36 倍悪化させた。
2. **R2（中規模：`dblp_tvcg`, `organ_urologic_from_csv`, `organ_gynecologic_from_csv`）**: 入力配置の質で二分される。既存の 2D 配置が整っている `dblp_tvcg` では `B1_l05_l1`（最小 `B=372`, 最小 `0-sh=484`, 最良 `Reg=1.93`, `<15°=34`, `kNN10=0.717`）と `B2_coopt_mode_b`（`K=8`, `P=4`, `FP4_core=577.0`, `FI=133`）が拮抗。全体グラフから切り出した臓器サブグラフ 2 種では Free-XY が局所引き伸ばしを解消でき、`B2_coopt_mode_b` が `B0_sfdp_4dir` に対しても `P` 最大 `-71.4%`・`FP4_core` 最大 `-59.8%`・`Reg` 最大 `-36.9%` の純増効果を示した（メンタルマップ保持重視の場合は `B1_l05_l1` が `A1` 比で `K` 10→7 / 13→10・`FI` `-64〜-70%` を達成しつつ `kNN10=0.81–0.83` を維持）。
3. **R3（破綻入力・極密集：`marseille_fixed`, `dblp_tpami_2020`）**: 入力 XY 自体が 84–94% の共有 0 重なりを含むため、固定 XY（`A1`/`B1`）は `K=34` / `K=44–46` の高層化を避けられない。Free-XY により `K=6–7` / `K=13`・`B` `-70〜-75%`・`FP4_core` `-86〜-97%` へ大幅削減されるが、**その 86–97% は `B0_sfdp_4dir`（素朴な 2D 再配置）由来**であり、`B2_coopt_mode_b` の純増効果は `P(z)` 半減（`87→44`）・`FI` `-73.6%`・2D 多角形正則化にある（代償として `kNN10` は `0.97–1.00 → 0.11–0.28` へ低下）。
4. **R4（内在高クリーク：`masuta_from_csv`、CSV 単独生成 $\omega=38$）**: 高層性の要因が位相的なクリーク下界にあるため、`B0`・`B2` ともに `K=38–39` の壁を崩せない。**`B1_l05_l1` が `K=37`, `B=4,528`, `P=826`, `0-sh=1,758`, `Reg=4.28`, `<15°=49`, `FI=2,234`, `Infl=3.08x` で全条件中最良**となり、`L0.5` 剛体パッキング＋`L1` 単調修復の有効性が際立った。

---

## 4. 2× DPR 統一ギャラリー＆自動視覚・美観評価結果

中規模 3 データ（`dblp_tvcg`, `organ_urologic_from_csv`, `organ_gynecologic_from_csv`）および密集 3 データ（`marseille_fixed`, `dblp_tpami_2020`, `masuta_from_csv`）の計 6 データ × 5 条件（seed-0）に対し、同一カメラ（`az=45°, el=35°`）・2× DPR・WP3/WP4+ オフライン WebGL レンダラ・Edge-ID 色ロック・`masuta`/`organ_*` 自動匿名化（`?anonymize=1`）で全体俯瞰・1-hop（`?pierce=1`, `?zghost=1`, Accordion 2.0×）・ブラインド視覚評価シートを一括撮影し、`evaluate_ab_visuals.py` で自動採点した。

### 4.1 6 データセット横断サマリー（自動視覚・美観指標）

| 条件 | 全体俯瞰 中央値 Hull Occ | 全体俯瞰 中央値 Out.Exp (`span/q5-95`) | 全体俯瞰 中央値 `H/W` | 1-hop 合計貫通数（6 Hubs） | 1-hop (`pierce+zghost`) 中央値 Strict Vis / Focus CR | 1-hop (`Accordion 2.0x`) 中央値 Strict Vis / Focus CR |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `A0_greedy` | 33.3% | 1.54x | 0.75 | 16 | 93.2% / 3.97:1 | 93.7% / 4.42:1 |
| `A1_fixed_l0` | 36.6% | 1.42x | 0.75 | **0** | 96.3% / 4.08:1 | 94.2% / 4.36:1 |
| `B1_l05_l1` | 38.3% | 1.48x | 0.77 | 9 | 90.8% / 3.93:1 | 95.9% / 4.30:1 |
| `B0_sfdp_4dir` | 38.3% | 1.53x | **0.68** | 1 | **96.7%** / **4.19:1** | 96.4% / **4.93:1** |
| `B2_coopt_mode_b` | **40.5%** | **1.37x** | **0.68** | 9 | 94.6% / 4.18:1 | **97.9%** / **4.93:1** |

### 4.2 全体俯瞰 2× DPR 比較シート

#### 密集 3 データ（`marseille_fixed`, `dblp_tpami_2020`, `masuta_from_csv`［匿名化］）

![全体俯瞰比較（密集 3 データ：marseille_fixed, dblp_tpami_2020, masuta_from_csv）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/2acf89aa-e584-419d-a394-4220c6c9820b.png)

- `marseille_fixed`: `A0/A1/B1` の縦長積層（Hull Occ `26.2–30.0%`, `H/W=0.70–0.80`）に対し、`B0`（`45.5%`, `H/W=0.67`）・`B2`（`47.7%`, `H/W=0.70`）が水平に展開し、特に `B2` は多角形形状（`Reg=1.40`）も整う。
- `dblp_tpami_2020`: `A0/A1/B1`（`H/W=0.79–0.86`, `K=44–58`）から `B0/B2`（`H/W=0.63–0.64`, `K=13–15`）へ扁平化し、`B2` が最小外れ枝比 `1.49x` を記録。
- `masuta_from_csv`: 全 5 条件で `outlier_branch` 警告が出たが、**`B1_l05_l1` のみが外れ枝膨張比を `5.35x → 3.08x` へ圧縮**し主コアの画面占有を拡大した（`B2` は `5.46x` に微増）。

#### 中規模 3 データ（`dblp_tvcg`, `organ_urologic_from_csv`［匿名化］, `organ_gynecologic_from_csv`［匿名化］）

![全体俯瞰比較（中規模 3 データ：dblp_tvcg, organ_urologic_from_csv, organ_gynecologic_from_csv）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/9d42a562-121a-4614-b355-7d82b441f0e0.png)

- `dblp_tvcg`: `B1_l05_l1` が最高 Hull Occ `46.1%`・最小 `Out.Exp 1.44x`（`B2` は `38.8%`）。
- `organ_urologic_from_csv` / `organ_gynecologic_from_csv`: `B2_coopt_mode_b` が鋭角細長ポリゴンを解消し `Out.Exp=1.14x / 1.26x`・Hull Occ `45.3% / 42.2%` を達成。

### 4.3 1-hop フォーカス 2× DPR 比較シート（`?pierce=1` 貫通警告リング・`?zghost=1`・Accordion 2.0×）

全 6 代表ハブの合計貫通数は **`A0_greedy` 16 件 → `A1_fixed_l0` 0 件（-100%）** となり、貫通警告リングと Z スライス帯ゴースト表示により条件差が静止画でも明確に判別できた。

#### `masuta_from_csv`（匿名化・Hub `V_179`）

![1-hop 比較：masuta_from_csv（Hub V_179、匿名化）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/45f62f16-26b0-465f-978e-21f6a4e8baa4.png)

- `A0`（Pierces 7, Span 39）→ **`A1`（Pierces 0, Span 7, Accordion Vis 88.6%, Focus CR 4.25:1）** と劇的に改善。一方 `B2` は同ハブで Pierces 8・Span 29 と局所的に悪化（`B1` も同ハブでは Pierces 6・Span 21 だが全頂点合計 `P(z)` は全条件最小 `826`）。

#### `dblp_tvcg`（Hub `V_38`）

![1-hop 比較：dblp_tvcg（Hub V_38）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/67ae7400-5659-4caf-8531-724008c2178d.png)

- `A0`（Pierces 3, Span 7, Vis 93.4%）→ **`A1`（Pierces 0, Span 2, Vis 96.7% / Accordion 98.5%）**・`B0`（Pierces 0, Span 2, Accordion Vis 99.4%）・`B2`（Pierces 0, Span 3, Accordion Vis 98.8%）。

#### `dblp_tpami_2020`（Hub `V_1346`）

![1-hop 比較：dblp_tpami_2020（Hub V_1346）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/1cc1e6c6-5cfa-47b6-855c-1ff9c909c786.png)

- `A0`（Pierces 1, Span 24, Vis 57.1%）→ `A1`/`B1`（Pierces 0, Span 5–6, Vis 83.1–84.0%）→ `B0`/`B2`（Pierces 0, Span 2–3, Accordion Vis 96.4–97.0%, Focus CR 4.93–4.96:1）。

#### `marseille_fixed`（Hub `V_871`）

![1-hop 比較：marseille_fixed（Hub V_871）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/8e058c05-996a-4e60-bdda-f93f3dd44a71.png)

- 全 5 条件で貫通 0。`A1`/`B1` でも 1-hop 抽出＋Z ゴーストにより Strict Vis `96.9–98.7%` を確保し、`B0`（Focus CR `5.76:1`）・`B2`（`4.93:1`）でコントラストがさらに向上。

#### `organ_urologic_from_csv`（匿名化・Hub `V_38`）

![1-hop 比較：organ_urologic_from_csv（Hub V_38、匿名化）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/fb480896-be03-48a8-b60c-109bffcb03ba.png)

- `A0`（Pierces 2, Vis 93.1%）→ **`A1`（Pierces 0, Vis 99.5% / Accordion 99.6%）**。`B1`/`B0`/`B2` は Pierces 1 ながら、`B2` が Accordion で Vis `99.0%`・Focus CR `4.93:1`。

#### `organ_gynecologic_from_csv`（匿名化・Hub `V_31`）

![1-hop 比較：organ_gynecologic_from_csv（Hub V_31、匿名化）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/f8045bea-c329-4a30-ace0-f28e55b6c5b7.png)

- `A0`（Pierces 3, Vis 93.7%）→ `A1`/`B1`/`B0`/`B2` すべて **Pierces 0**。`B2` が最高 Vis `99.0%`（Accordion `99.4%`）・Focus CR `4.93:1`。

---

## 5. 独立検証結果・未検証項目・終了理由

### 5.1 終了理由

- 予定した全 **120 / 120 ケース**（8 データ × 5 条件 × 3 seeds）および全 **150 枚 raw キャプチャ＋8 比較シート＋12 ブラインドシート**が例外・中断なく正常完了したため終了。

### 5.2 独立検証で確認済み項目

- **本計測 120 ケースの独立再検証**: ディスク上の全 120 `layout.json` に対し独立 Shapely `STRtree` を再実行し、**120/120 で `same_layer_overlap_violations == 0`、`invalid_faces == 0`、`pinched_faces == 0`、`K` 値一致**、入力・出力 SHA-256 完全一致、全 **96/96** Z-SA ケースで **`z_iterations == 20000`**、`reference_re_eval_used == False` を確認。
- **`masuta.csv` 単独生成の非依存性**: `masuta_from_csv.json` と `original.json` の座標一致数 **0**、`uses_original_json == false`、再実行時の全 3 JSON バイト一致を確認。
- **自動テスト・ビューア監査（統合ブランチ `exp/visnotes-ab-comparison-01` 上で実行）**:
  - `.venv\Scripts\python.exe -B -m unittest tests.test_visnotes_ab_comparison tests.test_viewer_visnotes_offline tests.test_viewer_mode_ab -v`: **13/13 OK**
  - `node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs`: **PASS**（`?pierce=1`、`?zghost=1`、`?lang=en` 145 文字列 0 リーク、`?anonymize=1` 0 リーク、オフライン 0 外部通信）
  - `node experiments/visnotes_revision_01/render/technical_audit.mjs`: **24/24 PASS**（既存 #1–#22＋新規 #23 `?pierce=1`＋#24 `?zghost=1`）
- **ブラインド視覚評価資材**: 全 12 枚（`blind_{overview,1hop}_*.png`）に手法名・指標リークがないこと、および `blind_review_key.json` の全 12 シート SHA-256 一致・全単射マッピングを確認。
- **原本・過去成果物の非改変**: `original.json`, `original.txt`, `masuta.csv`, `layered_hypergraph.json`, `layers_hypergraph.json`, 既存 `paper/`, 過去 `results/` に一切の変更がないことを確認。

### 5.3 未検証項目

- ブラインド視覚評価シート 12 枚（`M1..M5`）を用いた人間評価者による定性スコア採点および `blind_review_key.json` との突合。
- 任意オプション条件 `B1_mode_a_mid`（`L0.5`＋`CoOpt_v2 mode_a_mu_mid`）の 8 データ × 3 seeds 追加計測。

---

## 6. 実行コード・再実行コマンド・成果物参照先

- **作業ブランチ / コミット**: `exp/visnotes-ab-comparison-01` / `5583f4a0dcd149fbfb11f28c9c76ce0770bf68a4`（フェーズ 1 統合元：`befa1e1`, `95d57ad`）
- **主要コード**:
  - `solve_layers_compact.py`（`budget_mode="search"` 追加）
  - `experiments/free_xy_coopt_01/coopt_v2.py`（`disable_large_graph_clamp` / `z_budget_mode` 追加）
  - `experiments/visnotes_ab_comparison_01/prepare_masuta_fresh.py`
  - `experiments/visnotes_ab_comparison_01/run_experiment.py`
  - `experiments/visnotes_ab_comparison_01/render_ab_gallery.py`
  - `experiments/visnotes_ab_comparison_01/evaluate_ab_visuals.py`
  - `viewer_visnotes.html`, `viewer_visnotes.js`（`?pierce=1`, `?zghost=1` 追加）
  - `tests/test_visnotes_ab_comparison.py`
- **主要成果物（`results/experiments/visnotes_ab_comparison_01/` 配下）**:
  - `data/{masuta_from_csv.json,organ_urologic_from_csv.json,organ_gynecologic_from_csv.json,masuta_fresh_manifest.json}`
  - `ab_summary.{json,csv,md}` および `cases/<dataset>/<method>/seed-{0,1,2}/{layout.json,case_summary.json,solver_report.json}`
  - `gallery/visual_eval_summary.{json,csv,md}`, `gallery/gallery_manifest.json`
  - `gallery/sheets/overview_comparison_{medium,dense}.png`
  - `gallery/sheets/one_hop_comparison_{dblp_tvcg,organ_urologic_from_csv,organ_gynecologic_from_csv,marseille_fixed,dblp_tpami_2020,masuta_from_csv}.png`
  - `gallery/blind_review/blind_{overview,1hop}_*.png` および `gallery/blind_review/blind_review_key.json`

### リポジトリ直下からの再実行コマンド

```powershell
# 1. masuta.csv 単独データ生成（original.json 非依存）
.venv\Scripts\python.exe -B experiments/visnotes_ab_comparison_01/prepare_masuta_fresh.py

# 2. 120 ケース統一本計測（単スレッド BLAS + ネイティブ DLL）
$env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:BLIS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'
.venv\Scripts\python.exe -B experiments/visnotes_ab_comparison_01/run_experiment.py `
  --datasets dblp_tpami dblp_tor_2020 dblp_tvcg organ_urologic_from_csv organ_gynecologic_from_csv marseille_fixed dblp_tpami_2020 masuta_from_csv `
  --methods A0_greedy A1_fixed_l0 B1_l05_l1 B0_sfdp_4dir B2_coopt_mode_b `
  --seeds 0 1 2 --z-max-iterations 20000 --search-time-budget 60.0

# 3. 2x DPR 統一比較ギャラリー撮影＆自動視覚・美観採点
.venv\Scripts\python.exe -B experiments/visnotes_ab_comparison_01/render_ab_gallery.py `
  --input-dir results/experiments/visnotes_ab_comparison_01 `
  --out-dir results/experiments/visnotes_ab_comparison_01/gallery `
  --datasets dblp_tvcg organ_urologic_from_csv organ_gynecologic_from_csv marseille_fixed dblp_tpami_2020 masuta_from_csv `
  --conditions A0_greedy A1_fixed_l0 B1_l05_l1 B0_sfdp_4dir B2_coopt_mode_b `
  --dpr 2.0 --expand 2.0
```

---

## 結論と今後の展望

本統一比較実験（8 データ × 5 条件 × 3 seeds = 120 ケース、全件 `z_iterations == 20,000`・独立 `STRtree` 違反 0、および 2× DPR 自動視覚・美観評価）から、以下の技術的結論が得られた。

1. **優位手法は入力の幾何学的レジーム（R1–R4）によって明確に分岐する**:
   - **R1（疎・準平面）および R4（内在高クリーク `masuta_from_csv`, $\omega=38$）**では、方針 A/A+（`A1_fixed_l0`・`B1_l05_l1`）が Free-XY 系を上回った。特に `masuta_from_csv` では `B1_l05_l1` が全条件中最小の `K=37`・`B=4,528`・`P=826`・`0-sh=1,758`・`Reg=4.28`・外れ枝比 `3.08x` を達成し、`A1_fixed_l0` は全 6 代表ハブの 1-hop 貫通数を `16 → 0` へ完全に解消した。
   - **R3（入力 XY の共有 0 重なり比率が 84–94% に達する極密集データ）**では、2D 再配置による大幅な層数・柱長・FP 削減が不可欠である一方、その削減分の **86–97% は素朴な 2D 再配置 `B0_sfdp_4dir` 単独による効果**であることが判明した。
   - **`B2_coopt_mode_b` 固有の純粋な共最適化効果**は、① **R2（特に臓器サブグラフ）での `P`（最大 -71.4%）・`0-sh`（最大 -65.4%）・`FP4_core`（最大 -59.8%）の追加削減**、および ② **R3 での `P(z)` 半減（-49.4%）・誤包含 `FI` 削減（-73.6%）・2D 多角形正則化（`Reg` -15〜-55%, `<15°` -24〜-82%）**として観測された。
2. **計測基盤の健全化と視覚手がかりの有効性**:
   - `budget_mode="search"` と `disable_large_graph_clamp=True` により大規模データでも全ケース 20,000 反復を完走でき、`masuta.csv` 単独生成によって `original.json` 非依存の再現パイプラインを確立した。
   - ビューアへ追加した `?pierce=1`（貫通警告リング）と `?zghost=1`（Z スライス帯ゴースト）は、`A0_greedy` と最適化後レイアウトの貫通差および注目層帯を静止画でも即座に判別可能にし、全 24 項目の自動技術監査を通過した。

### 今後の展望

- **ブラインド視覚評価の実施**: 生成済みの匿名シート 12 枚（`M1..M5`）を用いて複数評価者による定性採点を行い、自動指標（Hull Occ, 外れ枝膨張比, Strict Vis, Focus CR）との相関を検証する。
- **有界共最適化（`B1_mode_a_mid`）の補完検証**: `B1_l05_l1` と `B2_coopt_mode_b` の中間に位置する有界共最適化条件を同一 8 データ × 3 seeds で追加計測し、R2・R4 におけるメンタルマップと 3D 指標のパレート境界を精緻化する。
- **レジーム適応型パイプラインと外れ枝対策の改良**: 入力の `0-shared` 比率とクリーク下界推定に基づき `A1`/`B1` と `B0`/`B2` を自動選択する制御、および `masuta_from_csv` で残存する外れ枝（`Out.Exp = 3.08–5.64x`）に対するコンポーネント配置・ハブ貫通抑止のさらなる改善を検討する。
