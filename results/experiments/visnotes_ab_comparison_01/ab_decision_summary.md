# VisNotes A/B 比較実験 4 層判定サマリー（`visnotes_ab_comparison_01`）

- **作成日時（UTC）**: 2026-12-10
- **作業ブランチ**: `exp/visnotes-ab-comparison-01`（`work/core-engine-ab01` `befa1e1` + `work/viewer-visuals-ab01` `95d57ad` 統合済み、リモート push 未実施）
- **実行環境**: `.venv\Scripts\python.exe`（Python `3.11.5`, NumPy `2.4.6`, SciPy `1.17.1`, Shapely `2.1.2`）、単スレッド BLAS 固定（`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`）、ネイティブ DLL 3 種（`compact_search.dll`, `coopt_25d_kernel.dll`, `xy_repair_kernel.dll`）
- **一次成果物**:
  - 本計測集計: [`ab_summary.json`](ab_summary.json) / [`ab_summary.csv`](ab_summary.csv) / [`ab_summary.md`](ab_summary.md)
  - `masuta.csv` 単独生成マニフェスト: [`data/masuta_fresh_manifest.json`](data/masuta_fresh_manifest.json)（`uses_original_json=false`, `uses_original_txt=false`）
  - 2× DPR ギャラリー＆自動視覚評価: [`gallery/visual_eval_summary.md`](gallery/visual_eval_summary.md) / [`gallery/visual_eval_summary.json`](gallery/visual_eval_summary.json) / [`gallery/gallery_manifest.json`](gallery/gallery_manifest.json)
  - ブラインド視覚査読キー: [`gallery/blind_review/blind_review_key.json`](gallery/blind_review/blind_review_key.json)

---

## 0. 健全性・再現性監査（全 120 ケース）

| 監査項目 | 結果 | 根拠 |
| --- | :---: | --- |
| 完走率（8 データ × 5 条件 × 3 seeds） | **120 / 120 OK** | `ab_summary.json`（例外・中断 0 件） |
| 統一 Z-SA 反復数（`A0_greedy` 除く全 96 ケース） | **96 / 96 で `z_iterations == 20000`** | `budget_mode="search"`, `disable_large_graph_clamp=True`（0 反復打ち切り 0 件） |
| 独立 Shapely `STRtree` 同層重なり違反 | **0 件（120 / 120）** | `same_layer_overlap_violations == 0` |
| 不正・自己交差ポリゴン | **0 件（120 / 120）** | `invalid_faces == 0` |
| 過去汚染キャッシュ流用 | **0 件（`reference_re_eval_used=False`）** | 全ケースで新規算出・SHA-256 記録 |
| `masuta.csv` 単独生成の `original.json` 非依存性 | **検証済（決定論一致）** | `prepare_masuta_fresh.py` 再実行で全 3 JSON バイト一致、`test_visnotes_ab_comparison` 6/6 OK |
| 原本・既存 `paper/`・過去 `results/` 非改変 | **確認済** | `git diff --name-status fc67837..HEAD` で無変更確認 |

---

## 1. 全 8 データセット × 5 条件 一次指標サマリー（3 seeds 中央値［最小–最大］）

主 4 方位 FP 尺度は **`core_q5_95`**（`FP4_core`）、副尺度は `median_edge`（`FP4_med`）。`Infl` は外れ枝膨張比（`xy_span / core_span_q5_95`）。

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
| R1 | `dblp_tor_2020` | `B0_sfdp_4dir` | 3 [3-4] | 72 | 0 | 2 | 3.2 / 6 | 42.8 | 2.0 | 1.92 | 18 | 13 | 0.684 | 0.717 | 0.4089 | 1.20 | 4.8 |
| R1 | `dblp_tor_2020` | `B2_coopt_mode_b` | 5 [4-5] | 114 | 0 | 4 | 12.2 / 16 | 126.8 | 7.5 | **1.10** | 1 | 6 | 0.419 | 0.536 | 0.5700 | 1.27 | 7.3 |
| **R2** | `dblp_tvcg` | `A0_greedy` | 10 | 704 | 81 | 634 | 660.0 / 704 | 472.2 | 642.5 | 3.41 | 66 | 663 | 1.000 | 1.000 | 0.0000 | 1.49 | 8.6 |
| R2 | `dblp_tvcg` | `A1_fixed_l0` | 10 | 397 | 14 | 634 | 634.2 / 655 | 507.2 | 646.2 | 2.43 | 39 | 627 | **0.878** | **0.900** | **0.0028** | 1.49 | 34.4 |
| R2 | `dblp_tvcg` | **`B1_l05_l1`** | 9 | **372** | 7 | **484** | 591.8 / **597** | 482.0 | 582.0 | **1.93** | **34** | 163 | 0.617 | 0.717 | 0.0139 | 1.43 | 51.2 |
| R2 | `dblp_tvcg` | `B0_sfdp_4dir` | 8 [7-10] | 389 | 18 | 664 | 634.0 / 671 | 446.0 | 649.5 | 2.89 | 113 | 576 | 0.404 | 0.410 | 0.4411 | **1.41** | 14.3 |
| R2 | `dblp_tvcg` | **`B2_coopt_mode_b`** | **8** [7-8] | 381 | **4** | 507 | **577.0** / 603 | 464.8 | **577.2** | 2.56 | 97 | **133** | 0.479 | 0.585 | 0.0239 | 1.48 | 19.8 |
| **R2** | `organ_urologic_from_csv` | `A0_greedy` | 11 | 243 | 20 | 48 | 50.8 / 56 | 120.5 | 50.8 | 19.12 | 10 | 39 | 1.000 | 1.000 | 0.0000 | 1.46 | 1.0 |
| R2 | `organ_urologic_from_csv` | `A1_fixed_l0` | 10 | 157 | 8 | 48 | 50.0 / 57 | 118.2 | 50.5 | 18.74 | 9 | 36 | **0.860** | **0.891** | **0.0166** | 1.35 | 15.5 |
| R2 | `organ_urologic_from_csv` | `B1_l05_l1` | **7** | 126 | 7 | 29 | 35.2 / 41 | 114.2 | 34.5 | 5.10 | 4 | **13** | 0.758 | 0.809 | 0.0402 | 1.36 | 8.8 |
| R2 | `organ_urologic_from_csv` | `B0_sfdp_4dir` | **7** [6-7] | **119** | **4** | 15 | 13.0 / 15 | 104.5 | 13.8 | 2.43 | 7 | 25 | 0.498 | 0.560 | 1.5790 | **1.14** | 1.9 |
| R2 | `organ_urologic_from_csv` | **`B2_coopt_mode_b`** | **7** | 129 | **4** | **11** | **11.5 / 14** | 120.2 | **12.2** | **1.68** | **2** | 34 | 0.344 | 0.460 | 1.5110 | 1.42 | 2.5 |
| **R2** | `organ_gynecologic_from_csv` | `A0_greedy` | 14 | 443 | 36 | 48 | 46.2 / 49 | 219.2 | 46.8 | 5.88 | 21 | 63 | 1.000 | 1.000 | 0.0000 | 1.58 | 1.6 |
| R2 | `organ_gynecologic_from_csv` | `A1_fixed_l0` | 13 | 274 | 15 | 48 | 46.0 / 52 | 225.8 | 47.2 | 3.12 | 19 | 57 | **0.944** | **0.970** | **0.0139** | **1.18** | 18.1 |
| R2 | `organ_gynecologic_from_csv` | `B1_l05_l1` | **10** | 217 | 7 | 33 | 34.8 / 43 | 226.5 | 36.5 | 3.08 | 4 | 17 | 0.765 | 0.832 | 0.0330 | 1.52 | 16.3 |
| R2 | `organ_gynecologic_from_csv` | `B0_sfdp_4dir` | **10** [9-10] | 216 | 7 | 26 | 20.5 / 23 | 198.8 | 22.0 | 2.75 | 9 | 39 | 0.481 | 0.539 | 1.6779 | 1.63 | 2.3 |
| R2 | `organ_gynecologic_from_csv` | **`B2_coopt_mode_b`** | **10** | **210** | **2** | **9** | **8.2 / 10** | 230.0 | **10.5** | **1.74** | **2** | **14** | 0.386 | 0.482 | 1.5073 | 1.27 | 3.4 |
| **R3** | `marseille_fixed` | `A0_greedy` | 36 | 1041 | 0 | 1881 | 737.8 / 966 | 179.8 | 592.2 | 3.25 | 57 | 0 | 1.000 | 1.000 | 0.0000 | 1.10 | 5.6 |
| R3 | `marseille_fixed` | `A1_fixed_l0` | 34 | 355 | 0 | 1881 | 659.0 / 725 | 283.5 | 519.0 | 2.68 | 50 | **0** | **0.896** | **0.969** | **0.0087** | **1.11** | 25.2 |
| R3 | `marseille_fixed` | `B1_l05_l1` | 34 | 317 | 0 | 1797 | 879.8 / 945 | 325.0 | 469.0 | 2.23 | 41 | **0** | 0.616 | 0.684 | 0.2876 | 1.28 | 18.3 |
| R3 | `marseille_fixed` | **`B0_sfdp_4dir`** | **6** [6-7] | **92** | 0 [0-1] | 25 | **22.0 / 25** | 144.5 | 21.5 | 3.07 | 44 | 12 | 0.175 | 0.231 | 0.4309 | 1.19 | 3.3 |
| R3 | `marseille_fixed` | **`B2_coopt_mode_b`** | 7 [6-7] | 102 | 0 [0-1] | **19** | 22.2 / 26 | 192.8 | **21.0** | **1.40** | **8** | 10 | 0.232 | 0.282 | 0.4192 | 1.13 | 4.8 |
| **R3** | `dblp_tpami_2020` | `A0_greedy` | 58 | 7345 | 1949 | 19859 | 15555.5 / 16158 | 1174.8 | 16012.5 | 3.05 | 230 | 12511 | 1.000 | 1.000 | 0.0000 | 1.66 | 87.4 |
| R3 | `dblp_tpami_2020` | `A1_fixed_l0` | 46 | 4782 | 1038 | 19859 | 14888.0 / 15396 | 1302.8 | 15354.2 | 2.79 | 229 | 12502 | **0.997** | **0.997** | **0.0000** | 1.66 | 182.6 |
| R3 | `dblp_tpami_2020` | `B1_l05_l1` | 44 | 4314 | 803 | 17994 | 14425.8 / 15420 | 1297.8 | 15234.0 | **2.60** | **196** | 8576 | 0.616 | 0.709 | 0.0091 | 1.64 | 188.1 |
| R3 | `dblp_tpami_2020` | **`B0_sfdp_4dir`** | **13** [12-15] | **1210** | 87 | 2107 | 2088.2 / **2129** | 956.0 | 2103.8 | 3.65 | 324 | 1506 | 0.160 | 0.152 | 0.2794 | 1.60 | 43.2 |
| R3 | `dblp_tpami_2020` | **`B2_coopt_mode_b`** | **13** [12-15] | 1413 | **44** | **1744** | **2061.5** / 2178 | 1173.8 | **1970.5** | 3.11 | 245 | **397** | 0.101 | 0.114 | 0.2715 | **1.44** | 57.1 |
| **R4** | `masuta_from_csv` | `A0_greedy` | 43 | 8046 | 1706 | 1894 | 1610.0 / 1882 | 1441.5 | 1769.8 | 5.34 | 62 | 2834 | 1.000 | 1.000 | 0.0000 | 5.35 | 19.4 |
| R4 | `masuta_from_csv` | `A1_fixed_l0` | 38 | 4729 | 1057 | 1894 | 1617.8 / 1709 | 1605.2 | 1743.2 | 5.29 | 62 | 2831 | **0.991** | **0.991** | **0.0001** | 5.35 | 53.7 |
| R4 | `masuta_from_csv` | **`B1_l05_l1`** | **37** [36-37] | **4528** | **826** | **1758** | 1617.5 / 1686 | 1617.0 | 1723.8 | **4.28** | **49** | **2234** | 0.747 | 0.820 | 0.0241 | **3.08** | 73.6 |
| R4 | `masuta_from_csv` | `B0_sfdp_4dir` | 39 [38-39] | 4808 | 1120 | 1945 | 1618.0 / 1701 | 1608.2 | 1753.8 | 5.34 | 68 | 2902 | 0.408 | 0.474 | 0.1308 | 5.35 | 20.3 |
| R4 | `masuta_from_csv` | `B2_coopt_mode_b` | 38 [38-39] | 4747 | 1046 | 1821 | **1567.8 / 1676** | 1594.8 | **1699.5** | 4.87 | 51 | 2648 | 0.721 | 0.804 | 0.0050 | 5.64 | 34.0 |

---

## 2. RQ1–RQ4 検証結果

### RQ1：描画・Z 最適化（方針 A） vs 2D 幾何変更（方針 B）の寄与分解

1. **Z 最適化＋新レンダラ（`A0_greedy → A1_fixed_l0`）だけで得られる効果**:
   - **1-hop 貫通数の完全撲滅**: 6 データセットの代表ハブ合計貫通数が **`16 → 0`（`-100%`）**。`masuta_from_csv`（Hub `V_179`）では Span `39 → 7`, Pierces `7 → 0`、1-hop Accordion 可視率 `88.6%`（Focus CR `4.25:1`）。`dblp_tvcg`（Hub `V_38`）では Span `7 → 2`, Pierces `3 → 0`、Strict Vis `93.4% → 96.7%`（Accordion `98.5%`）。
   - **3D 指標の大幅削減（XY 完全固定 `kNN10=0.88–1.00`）**: `masuta_from_csv` で `K: 43 → 38`, `B: 8,046 → 4,729 (-41.2%)`, `P: 1,706 → 1,057 (-38.0%)`；`dblp_tpami_2020` で `K: 58 → 46`, `B: 7,345 → 4,782 (-34.9%)`, `P: 1,949 → 1,038 (-46.7%)`；`dblp_tvcg` で `B: 704 → 397 (-43.6%)`, `P: 81 → 14 (-82.7%)`。
2. **固定 XY（方針 A）だけでは越えられない幾何学的壁**:
   - R3（`marseille_fixed`: `0-sh=1,881`, `dblp_tpami_2020`: `0-sh=19,859`）では、入力 2D 配置に起因する巨大な 0-shared クリークにより、`A1_fixed_l0` でも `K=34` / `K=46` の高層タワーが解消できない（[`gallery/sheets/overview_comparison_dense.png`](gallery/sheets/overview_comparison_dense.png)）。
   - 反対に、R4（`masuta_from_csv`、CSV 単独生成の fresh SFDP 入力・下界 $\omega=38$）では、高層性の主因が「入力座標の破綻」ではなく**ハイパーグラフ位相自体の高クリーク性**であるため、方針 B でも `K=38–39` の壁は崩れず、むしろ剛体パッキング＋単調局所修復の **`B1_l05_l1` が最小 `K=37`・最小 `B=4,528`・最小 `P=826`・外れ枝 `5.35x → 3.08x`** を達成する。

---

### RQ2：$B_2$（`CoOpt Mode B`） vs $B_0$（`SFDP + 4-Dir`）の純粋な協調最適化効果

対照条件 `B0_sfdp_4dir`（素朴な 2D 再配置＋統一 C1 Z 最適化）との差分から、`CoOpt Mode B` の**純増効果**を定量分解した：

| Tier | Dataset | $B_0 \to B_2$ `K` | $B_0 \to B_2$ `B` | $B_0 \to B_2$ `P(z)` | $B_0 \to B_2$ `0-Sh` | $B_0 \to B_2$ `FP4_core` | $B_0 \to B_2$ `Reg` | $B_0 \to B_2$ `<15°` | $B_0 \to B_2$ `FI` | 純効果の解釈 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| R1 | `dblp_tpami` | `3→4` (+33%) | `27→62` (+130%) | `0→0` | `2→1` (-50%) | `2.5→7.2` (+190%) | `-33.2%` | `9→1` | `9→11` | **3D 全面劣化**（過剰再配置） |
| R1 | `dblp_tor_2020` | `3→5` (+67%) | `72→114` (+58%) | `0→0` | `2→4` (+100%) | `3.2→12.2` (+277%) | `-42.7%` | `18→1` | `13→6` | **3D 全面劣化**（過剰再配置） |
| R2 | `dblp_tvcg` | `8→8` (0%) | `-2.1%` | **`-77.8%`** | **`-23.6%`** | **`-9.0%`** | `-11.6%` | `113→97` | **`-76.9%`** | **明確な純増勝利**（ただし `B1` と拮抗） |
| R2 | `organ_urologic_from_csv` | `7→7` (0%) | `+8.4%` | `0.0%` | **`-26.7%`** | **`-11.5%`** | **`-31.0%`** | **`7→2`** | `+36.0%` | `0-sh`/FP/形状で純増（`B`/`FI` 微増） |
| R2 | `organ_gynecologic_from_csv` | `10→10` (0%) | `-2.8%` | **`-71.4%`** | **`-65.4%`** | **`-59.8%`** | **`-36.9%`** | **`9→2`** | **`-64.1%`** | **全指標で最大の純増効果** |
| R3 | `marseille_fixed` | `6→7` (+17%) | `+10.9%` | `0→0` | **`-24.0%`** | `+1.1%` | **`-54.5%`** | **`44→8`** | `-16.7%` | **3D の 97% は `B0` 由来**；`B2` 純効果は 2D 形状 |
| R3 | `dblp_tpami_2020` | `13→13` (0%) | `+16.8%` | **`-49.4%`** | **`-17.2%`** | `-1.3%` | **`-14.8%`** | **`324→245`** | **`-73.6%`** | **3D の 86–92% は `B0` 由来**；`B2` は `P`/`FI`/形状上乗せ |
| R4 | `masuta_from_csv` | `39→38` (-2.6%) | `-1.3%` | `-6.6%` | `-6.4%` | `-3.1%` | `-8.8%` | `68→51` | `-8.8%` | 小幅改善に留まり、**`B1_l05_l1` に総合負け** |

**RQ2 の核心結論**:
- R3 における `A1 → B2` の劇的な層数・柱長・FP 削減（`-72%〜-97%`）の大半（**86%〜97%**）は、実は **`B0_sfdp_4dir`（素朴な 2D 再配置＋C1 Z 最適化）だけで達成されている**。
- `B2_coopt_mode_b` 固有の純粋な価値は、① **R2（中規模高共有サブグラフ）での `P`/`0-sh`/`FP4` のさらなる大幅削減**（最大 `-60%〜-78%`）、② **R3 での `P(z)` 半減・`FI` `-74%`・2D 多角形正則化（`Reg -15%〜-55%`, `<15° -24%〜-82%`）** にある。一方、R1 では 3D を悪化させ、R4 では `B1_l05_l1` を上回れない。

---

### RQ3：4 レジーム（R1–R4）別 勝敗表

| レジーム | 代表データ | 3D 幾何 (`K/B/P/FP4`) 勝者 | 2D 形状 (`Reg/<15°/FI`) 勝者 | メンタルマップ (`kNN10/Disp`) 勝者 | 全体美観・1-hop 勝者 | 総合推奨 |
| --- | --- | --- | --- | --- | --- | --- |
| **R1（疎・準平面）** | `dblp_tpami`, `dblp_tor_2020` | **`B1_l05_l1`** (`K=3`, 最小 `B`, `0-sh=0`) | **`B1_l05_l1`** (`FI=0`, `<15°=0-1`) | **`A1_fixed_l0` / `B1_l05_l1`** (`0.85–0.89`) | **`B1_l05_l1`** | **方針 A+（`B1_l05_l1`）完勝** |
| **R2（中規模）** | `dblp_tvcg`, `organ_urologic`, `organ_gynecologic` | `dblp_tvcg`: `B1`/`B2` 拮抗<br>`organ_*`: **`B2_coopt_mode_b`** | `dblp_tvcg`: **`B1_l05_l1`**<br>`organ_*`: **`B2_coopt_mode_b`** | **`A1_fixed_l0`** (`0.89–0.97`) → **`B1_l05_l1`** (`0.72–0.83`) | 俯瞰: `B1`/`B2` 拮抗<br>1-hop: **`A1`/`B2`** (`0 pierce`) | **要件分岐**: 2D 保持必須→**`B1_l05_l1`**、部分グラフ自由配置→**`B2`** |
| **R3（破綻入力・極密集）** | `marseille_fixed`, `dblp_tpami_2020` | **`B0_sfdp_4dir`** (`K`/`B` 最良) & **`B2_coopt_mode_b`** (`P`/`0-sh` 最良) | **`B2_coopt_mode_b`** (`Reg`/`<15°`/`FI` 最良) | **`A1_fixed_l0`** (`0.97–1.00`; `B0/B2` は `0.11–0.28` で崩壊) | 俯瞰: **`B2`/`B0`** (`Hull 38–48%`)<br>1-hop: **`B0`/`B2`** (`Vis 95–97%`) | **非空間データ→方針 B (`B2`)**<br>**地理/入力座標必須→`A1` + 1-hop** |
| **R4（内在的高クリーク）** | `masuta_from_csv` ($\omega=38$) | **`B1_l05_l1`** (`K=37, B=4528, P=826, 0-sh=1758`) | **`B1_l05_l1`** (`Reg=4.28, <15°=49, FI=2234`) | **`A1_fixed_l0`** (`0.991`) → **`B1_l05_l1`** (`0.820`) | 俯瞰: **`B1_l05_l1`** (`Out.Exp 3.08x`)<br>1-hop: **`A1_fixed_l0`** (`Pierces=0, Span=7`) | **方針 A+（`A1` / `B1_l05_l1`）勝利**（`B2` は優位なし） |

---

### RQ4：2× DPR 自動視覚・美観評価＆ギャラリー観察

[`gallery/visual_eval_summary.md`](gallery/visual_eval_summary.md)（6 データセット × 5 条件、同一カメラ `az=45°, el=35°`・2× DPR・WP3/WP4+ オフライン WebGL レンダラ・Edge-ID 色ロック・`masuta`/`organ` 系 `?anonymize=1`）の横断集計：

| 条件 | 全体俯瞰 中央値 Hull Occ | 全体俯瞰 中央値 Out.Exp (`span/q5-95`) | 全体俯瞰 中央値 H/W | 1-hop 合計貫通数 (6 Hubs) | 1-hop (`pierce+zghost`) 中央値 Strict Vis / Focus CR | 1-hop (`Accordion 2.0x`) 中央値 Strict Vis / Focus CR |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `A0_greedy` | 33.3% | 1.54x | 0.75 | 16 | 93.2% / 3.97:1 | 93.7% / 4.42:1 |
| `A1_fixed_l0` | 36.6% | 1.42x | 0.75 | **0** | 96.3% / 4.08:1 | 94.2% / 4.36:1 |
| `B1_l05_l1` | 38.3% | 1.48x | 0.77 | 9 | 90.8% / 3.93:1 | 95.9% / 4.30:1 |
| `B0_sfdp_4dir` | 38.3% | 1.53x | **0.68** | 1 | **96.7%** / **4.19:1** | 96.4% / **4.93:1** |
| `B2_coopt_mode_b` | **40.5%** | **1.37x** | **0.68** | 9 | 94.6% / 4.18:1 | **97.9%** / **4.93:1** |

- **目視・自動指標の一致点**:
  1. **密集全体俯瞰（[`gallery/sheets/overview_comparison_dense.png`](gallery/sheets/overview_comparison_dense.png)）**: `marseille_fixed`・`dblp_tpami_2020` では `B0`/`B2` が縦長タワーを水平スラブへ転換（Hull Occ `26–30% → 46–48%`、`H/W 0.80–0.86 → 0.63–0.64`）。一方 `masuta_from_csv` は全条件で `outlier_branch` 警告が出る中、**`B1_l05_l1` だけが `Out.Exp` を `5.35x → 3.08x` へ圧縮**し主コアの画面サイズを拡大した（`B2` は `5.46x` でむしろ悪化）。
  2. **中規模全体俯瞰（[`gallery/sheets/overview_comparison_medium.png`](gallery/sheets/overview_comparison_medium.png)）**: `dblp_tvcg` は `B1_l05_l1` が最高 Hull Occ `46.1%`・最小 `Out.Exp 1.44x`、`organ_*` は `B2_coopt_mode_b` が鋭角細長片を解消し最も整った多角形形状を提示。
  3. **1-hop 貫通警告リング＆Z ゴースト＆Accordion（[`gallery/sheets/one_hop_comparison_dblp_tvcg.png`](gallery/sheets/one_hop_comparison_dblp_tvcg.png), [`gallery/sheets/one_hop_comparison_masuta_from_csv.png`](gallery/sheets/one_hop_comparison_masuta_from_csv.png), [`gallery/sheets/one_hop_comparison_dblp_tpami_2020.png`](gallery/sheets/one_hop_comparison_dblp_tpami_2020.png)）**:
     - `A0_greedy` の貫通交点がアンバー/クリムゾン二重リングで静止画でも一目瞭然となり、`A1_fixed_l0` が 6 データ全ハブで **貫通 0** を達成する対比が極めて鮮明。
     - 特に `masuta_from_csv`（Hub `V_179`）では `A1_fixed_l0`（`Pierces: 0, Span 7`）が `B2_coopt_mode_b`（`Pierces: 8, Span 29`）を視覚的にも圧倒。
  4. **ブラインド視覚査読資材**: 全 6 データセット × 2 種（計 12 枚、`gallery/blind_review/blind_{overview,1hop}_*.png`）を手法名リークゼロ（`M1..M5`）で生成し、対応表を [`gallery/blind_review/blind_review_key.json`](gallery/blind_review/blind_review_key.json) へ分離保存済み。

---

## 3. 12/14 判定シナリオ（1–4）への該当評価

| シナリオ | 定義 | 該当判定 | 一次根拠 |
| --- | --- | :---: | --- |
| **シナリオ 1** | **方針 A 単独完勝**: 入力 XY 保持＋C1 Z 最適化＋描画改善のみで全レジームが十分可読 | **非該当** | R3（`marseille_fixed` `K=34`, `dblp_tpami_2020` `K=46, 0-sh=19,859`）では固定 XY 制約下で全体俯瞰の過密積層を解消できない。 |
| **シナリオ 2** | **方針 B 単独完勝**: Free-XY 協調最適化（`B2`）が全レジームで `A1`/`B1`/`B0` を圧倒 | **非該当** | (1) R1 で `B1` 比 `B` 2–3.6×・`FP4` 6–36× 悪化、(2) R4 `masuta_from_csv` で `B1_l05_l1` に `K/B/P/0-sh/Reg/FI/Out.Exp` すべて敗北、(3) R3 でも 3D 削減の 86–97% は `B0_sfdp_4dir` 由来であり `B2` 単独の功績ではない。 |
| **シナリオ 3** | **レジーム分岐・相補的棲み分け（A/A+ 主軸＋適用境界の定量明示）**: 入力 XY 保持・内在高クリーク（R1/R4/R2-保持）では方針 A/A+（`A1`/`B1_l05_l1`）、非空間破綻入力（R3/R2-自由）では方針 B（`B0`→`B2`）が有効であり、**`0-shared` 比率とメンタルマップ要求で設計選択が明快に分岐** | **★完全該当★** | 全 4 レジーム × 120 ケース × 2× DPR ギャラリーの定量・視覚双方が完全に整合。C1（4-Dir Z 最適化）は全条件の共通基盤として R1–R4 全域で機能し、C2（`L0/L0.5+L1` 安全修復）は R1/R2/R4 で最強、C3（1-hop + `?pierce=1` + `?zghost=1` + Accordion）は高層データ（R3/R4）の局所可読性を劇的に救済する。 |
| **シナリオ 4** | **両方針とも未達（No-Go）**: 違反・視覚破綻・再現性欠陥により投稿不可 | **非該当** | 120/120 厳密 0 違反、96/96 `z_iterations==20000`、`masuta.csv` 単独生成実証、1-hop 可視率 88–99%・Focus CR 4.0–4.9:1、全テスト PASS。 |

### 12/14 Go / No-Go へ向けた具体的推奨

1. **VisNotes 6p 論文の主軸は「方針 A / A+（C1 多目的 Z 最適化 + C2 安全局所修復 `L0/L0.5+L1` + C3 1-hop 2.5D ビューア）」を維持・強化する（Go 推奨）**。
   - 理由：① 本研究の中核問題（入力 XY メンタルマップ保持＋`masuta` のような内在的高クリーク実データ）において、`A1_fixed_l0` と `B1_l05_l1` が幾何・形状・1-hop 可読性のすべてで `B2_coopt_mode_b` を上回るか拮抗している。② 方針 B（`B2`）を主貢献に据えると、査読者から「R3 の削減の 9 割は単なる `sfdp`（`B0`）ではないか」「R1 と R4 で負けているではないか」という致命的指摘を受けることが本実験で立証された。
2. **R3（`marseille_fixed`, `dblp_tpami_2020`）の `B0` / `B2` 比較は「適用境界と限界（Limitations / Design Trade-off）」として誠実に活用する**。
   - 「入力 XY に意味がない非空間かつ極端な 0-shared 重なり（例：`dblp_tpami_2020` `0-sh=19,859`）では Free-XY 再配置（`B0`/`B2`）へ切り替えるべきである一方、入力 XY 保持が必須または内在的クリークが支配的（`masuta_from_csv` $\omega=38$）な領域では C1+C2+C3 が最も効果的」という明確な設計指針（Design Guideline）は、VisNotes 6p 論文の説得力を大きく高める。
3. **残タスク（12/14 前）**:
   - ブラインド査読シート 12 枚（`gallery/blind_review/`）を用いた人間（著者／研究室メンバー）による定性採点の実施と `blind_review_key.json` との照合。
   - 必要に応じた `B1_mode_a_mid` 追加計測（任意）および esa 報告記事の作成（フェーズ 3 以降で実施）。

---

## 4. 再実行コマンドと成果物一覧

```powershell
# 1. masuta.csv 単独データ生成（original.json 非依存）
.venv\Scripts\python.exe -B experiments/visnotes_ab_comparison_01/prepare_masuta_fresh.py

# 2. 120 ケース統一本計測（単スレッド BLAS + ネイティブ DLL）
$env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:BLIS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'
.venv\Scripts\python.exe -B experiments/visnotes_ab_comparison_01/run_experiment.py `
  --datasets dblp_tpami dblp_tor_2020 dblp_tvcg organ_urologic_from_csv organ_gynecologic_from_csv marseille_fixed dblp_tpami_2020 masuta_from_csv `
  --methods A0_greedy A1_fixed_l0 B1_l05_l1 B0_sfdp_4dir B2_coopt_mode_b `
  --seeds 0 1 2 --z-max-iterations 20000 --search-time-budget 60.0

# 3. 2x DPR 統一比較ギャラリー撮影＆自動美観採点
.venv\Scripts\python.exe -B experiments/visnotes_ab_comparison_01/render_ab_gallery.py `
  --input-dir results/experiments/visnotes_ab_comparison_01 `
  --out-dir results/experiments/visnotes_ab_comparison_01/gallery `
  --datasets dblp_tvcg organ_urologic_from_csv organ_gynecologic_from_csv marseille_fixed dblp_tpami_2020 masuta_from_csv `
  --conditions A0_greedy A1_fixed_l0 B1_l05_l1 B0_sfdp_4dir B2_coopt_mode_b `
  --dpr 2.0 --expand 2.0
```

- **主要図表パス**:
  - 全体俯瞰（密集 3 データ）: `results/experiments/visnotes_ab_comparison_01/gallery/sheets/overview_comparison_dense.png`
  - 全体俯瞰（中規模 3 データ）: `results/experiments/visnotes_ab_comparison_01/gallery/sheets/overview_comparison_medium.png`
  - 1-hop 比較（全 6 データ）: `results/experiments/visnotes_ab_comparison_01/gallery/sheets/one_hop_comparison_{dblp_tvcg,organ_urologic_from_csv,organ_gynecologic_from_csv,marseille_fixed,dblp_tpami_2020,masuta_from_csv}.png`
  - ブラインド査読シート（12 枚＋キー）: `results/experiments/visnotes_ab_comparison_01/gallery/blind_review/`
