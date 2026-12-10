# 実験・実装報告 `free_xy_coopt_01`（Phase 2-5 完了）：C++17共最適化・156ケースベンチマーク・4条件評価基盤・論文9p PDF

## 1. 目的・計画参照・統合ブランチ概要

本報告は、研究計画 `free_xy_coopt_plan_20261208`（[esa #9423](https://vdslab.esa.io/posts/9423)）および Phase 0-1 報告（[esa #9424](https://vdslab.esa.io/posts/9424)）に続き実施した **Phase 2（マルチレベル初期化・境界堅牢化・C++17 ネイティブ共最適化エンジン統合）**、**Phase 3（156 ケース統合ベンチマーク・アブレーション・出版図版作成）**、**Phase 4（Mode A/B インタラクティブビューア統合・4 条件読者評価実験基盤構築）**、および **Phase 5（IEEE VGTC 9 ページ英語論文初稿執筆・組版）** の全工程と独立検証の結果をまとめた総合報告である。

- **実験 ID**: `free_xy_coopt_01`
- **関連 esa 記事**:
  - 研究計画: [esa #9423](https://vdslab.esa.io/posts/9423)（`results/reports/free_xy_research_plan_20261208.md`）
  - Phase 0-1 報告: [esa #9424](https://vdslab.esa.io/posts/9424)（`results/experiments/free_xy_coopt_01/report_phase0_1.md`）
- **統合ブランチ**: `exp/coopt-25d-v2-01`（基点: `main` / `bb8b4aa`、HEAD: `5d70485`）
- **Phase 2〜5 コミット一覧（時系列）**:
  - `9bcd423`: `feat(phase4-viewer): integrate Mode A/B UI, comparison metrics, and offline tests`
  - `21695b5`: `feat(phase2-multilevel): add structure-aware multilevel XY init and harden metrics bounds`
  - `e1b7931`: `feat(phase4-study): add 4-condition Free-XY Co-Opt reading study, NASA-TLX, analysis, and tests`
  - `70db535`: `feat(phase2-cpp-kernel): add native C++17 coopt_25d kernel, wrapper, build target, and unit tests`
  - `1758396`: `feat(phase2-integrate): integrate multilevel init, native coopt_25d kernel, Mode A tuning, boundary hardening, and unified metrics into coopt_v2`
  - `105d4b3`: `feat(phase3-bench): add unified benchmark, ablations, publication figures, and tests`
  - `5d70485`: `Add IEEE VGTC Free-XY Co-Optimization manuscript and compiled PDF (paper_free_xy)`
- **非改変制約の遵守**: 原本データ（`original.json`, `original.txt`, `masuta.csv`, `layered_hypergraph.json`, `layers_hypergraph.json`）、既存 `paper/`、既存 `experiments/visnotes_revision_01/study/`、過去 `results/`、凍結済み `results/experiments/visnotes_phase3_gate/audit.json` はすべて非改変であることを独立検証で確認済みである。

---

## 2. Phase 2：マルチレベル初期化・境界堅牢化・C++17 ネイティブカーネル・`coopt_v2.py` 統合

### 2.1 構造認識型マルチレベル初期化（`21695b5`）

- **実行コード・テスト**: `experiments/free_xy_coopt_01/multilevel_init.py`, `tests/test_free_xy_multilevel.py`
- **実装内容**: `multilevel_initialize_xy` / `multilevel_initialize_payload` を新規実装し、連結成分分解 → Twin/Degree-1 Pendant 縮約＋重み付き Heavy-Edge Jaccard 縮約 → 最粗骨格スペクトル配置＋`0-shared` 分離 → 構造認識型逆展開＋`cKDTree` による $O(m \log m)$ 局所調整 → シェルフパッキング＋`d_min` 保証＋単純非交差多角形整形を一貫パイプライン化した。全頂点 ID・全ハイパーエッジ ID・全所属多重集合（重複頂点含む）の 100% 復元と自己交差ゼロを保証し、複数候補比較（`return_candidates`, `n_candidates`）に対応する。
- **性能実測**: 最大データセット `dblp_tpami_2020`（$V=2,054, E=947$）において単体 **`0.491s`** を記録（7 階層縮約 `(2054,933)->...->(44,131)`、`ov0_estimate: 3222`、`invalid_faces_after_repair: 0`）。

### 2.2 #12 境界堅牢化および位相下界強化（`21695b5`）

- **実行コード・テスト**: `experiments/free_xy_coopt_01/metrics_and_bounds.py`, `tests/test_free_xy_metrics.py`
- **実装内容**:
  1. **スパン正規化許容閾値**: `compute_area_tolerance`（`max(1e-18, min(1e-9, 1e-12 * span^2))`）および `compute_coord_tolerance` を導入し、一辺 `1e-5` / `1e-4` の極小スケール同層重なりを厳密に捕捉。
  2. **退化ピンチ多角形・重複頂点 ID 検出**: `detect_pinched_or_degenerate_ring` と `inspect_polygon_validity` により、隣接同座標ピンチ四角形や重複頂点 ID を検出し `all_valid=False` として拒否。
  3. **空入力整合**: `_validate_payload_references` と `evaluate_layout_unified` の `nodes=[]` 処理を整合（空グラフは `empty_input=True` で整合返却、欠損ノード参照時は一貫して `ValueError`）。
  4. **Oliver (2024/2025) 禁止構造診断**: `diagnose_oliver_forbidden_structures`（2-core＋長さ $\ge 6$ 真部分集合二部サイクル、3-adjacent 2-bundle、2-adjacent 3-bundle）および統合位相下界 `combined_topo_lower_bound` を追加。
- **単体テスト**: `tests.test_free_xy_metrics` + `tests.test_free_xy_multilevel` 計 15 テスト全 PASS（既存 `pilot_v2/marseille_fixed/mode_b_free_25d` の数値完全一致も確認）。

### 2.3 C++17 ネイティブ共最適化カーネル（`70db535`）

- **実行コード・テスト**: `native/coopt_25d_kernel.{h,cpp}`, `native/coopt_25d.py`, `native/build.py`, `tests/test_native_coopt_25d.py`
- **実装内容**:
  - `coopt_v2` の XY 共最適化定式化（スケール不変 `E_shape`、`E_sep` 8 軸 LSE 凸包分離＋同層共有厳密交差分離、`E_{FI+P}` Z 柱ブースト＋ファンイン減衰、`E_coh` 異層共有重心引力、`E_{proj,4dir}` 4 方位アフィン射影分離、`E_scale`、`E_edge2`、`E_anchor`）を C++17 で実装し、C ABI（`coopt_25d_abi_version` [ABI v1], `coopt_25d_eval_xy`, `coopt_25d_optimize_xy`）を公開。
  - `SpatialHashGrid2D` による $O(m)$ 近傍ペア抽出、分岐レス 8 軸 LSE＋2 段階ホットセット＋Verlet スキン枝刈り、Jacobi 前処理付き L-BFGS / BB-Jacobi / Adam-momentum、適応ステップ縮小付き Armijo 自己交差防止ラインサーチ、軽量 2-opt 境界順入れ替え＋`safe_starrize` 修復、および #12 スパン正規化相対面積閾値・退化ピンチ幾何ガードを搭載。
  - `native/build.py`（`--target {compact_search,xy_repair_kernel,coopt_25d_kernel,all}`）で `g++ -O3 -DNDEBUG -std=c++17 -shared -static-libstdc++ -static-libgcc` による 3 ターゲット全実機ビルドと、`coopt_25d.py` での自動ロード・`backend="auto"|"native"|"python"` フォールバックを実装。
- **性能・検証**: `tests.test_native_coopt_25d` 6 テスト全 PASS。`dblp_tpami_2020`（2,054 頂点 / 947 辺 / 815 面 / 118 二項辺）の XY 単体実測は **`1.32s〜1.63s`**（単体ベンチ `inner_steps=20` で `1.6251s` [native `1.6129s`]、`E: 688,675.5 -> 266,246.4`, `invalid=0, deg=0`、`coopt_v2` 統合スモークで XY 計 `1.32s`）。

### 2.4 `coopt_v2.py` 統合（`1758396`）

- **実行コード・テスト**: `experiments/free_xy_coopt_01/coopt_v2.py`, `tests/test_free_xy_coopt_v2.py`
- **実装内容**:
  - `initialize_mode_b_spectral_25d` の `multilevel_initialize_xy` 委譲と `_select_mode_b_initial_layout`（`multilevel` / `input_xy` / `raw_xy` / ウォームスタート候補の $O(m \log m)$ 比較選定）を統合。
  - `native.coopt_25d.optimize_xy_coopt_25d` を `run_coopt_v2` および CLI（`--backend auto|native|python`, `--optimizer-mode lbfgs|bb|adam`）へ統合（Python フォールバック・既存シグネチャ互換を維持）。
  - Mode A（$\mu > 0$）プリセット（`mode_a_mu_high`, `mode_a_mu_mid`, `mode_a_mu_low`）の分離圧・面積下限を調整。
  - `verify_same_layer_zero_overlaps` に #12 共通ヘルパー＋ベクトル化 `STRtree` 検証を組み込み、`evaluate_25d_layout` / `run_coopt_v2` に `--unified-eval {auto,full,fast,off}` による統一評価指標（`proj4_median_edge_mean_fp`, `proj4_core_q5_95_mean_fp`, `bounds_summary`）を併記。
- **検証**: 4 テストスイート（`test_free_xy_coopt_v2`, `test_free_xy_multilevel`, `test_free_xy_metrics`, `test_native_coopt_25d`）計 30 テスト全 PASS。

---

## 3. Phase 3：156 ケース統合ベンチマーク・アブレーション・図版作成（`105d4b3`）

### 3.1 実験条件・比較手法・予算・再現性

- **実行コード・テスト**: `experiments/free_xy_coopt_01/run_experiment.py`, `experiments/free_xy_coopt_01/plot_benchmark_figures.py`, `tests/test_free_xy_benchmark.py`（3 テスト全 PASS）
- **成果物参照先**: `results/experiments/free_xy_coopt_01/benchmark/`（`benchmark_summary.{json,csv,md}`, `manifest.json`, 各ケース `layout.json` / `report.json`, `figures/`）
- **入力データセット（計 14 種）**:
  - 公開 DBLP 5 種: `dblp_tpami` ($V=314, E=126$), `dblp_tor_2020` ($V=527, E=232$), `dblp_tvcg` ($V=1,008, E=429$), `dblp_thms_2023` ($V=1,754, E=635$), `dblp_tpami_2020` ($V=2,054, E=947$)
  - 高密度実ハイパーグラフ 2 種: `marseille_fixed` ($V=137, E=126$), `cleaned_masuta_separated` ($V=454, E=375$)
  - 臓器サブグラフ 3 種（固定 XY 厳密 MILP 対照あり）: `organ_hematolymphoid` ($V=22, E=24$), `organ_urologic` ($V=57, E=31$), `organ_gynecologic` ($V=57, E=41$)
  - 決定論的合成スケーリング 4 種: `synth_e40`, `synth_e80`, `synth_e160`, `synth_e320`（$E \in \{40, 80, 160, 320\}$）
- **比較手法**:
  - ベースライン: `B1_sfdp_greedy`, `B2_published`, `B2_scratch_paper`, `B2_scratch_scalable`, `B3_L0_c2`, `B3_L1_mono`
  - 提案法: `CoOpt_v2_ModeB` ($\mu=0$), `CoOpt_v2_ModeA_mid` ($\mu=2.5$), `CoOpt_v2_ModeA_low` ($\mu=0.25$) に加え、Pareto スイープ（$\mu \in \{16, 6, 1.0, 0.05\}$）および 5 種アブレーション
- **シード・予算・実行環境**:
  - 通常・合成・スイープ・アブレーションは `seed=0`、臓器 3 種の確率的手法は `seed=0, 1, 2`（3-seed 中央値を集計）。
  - 全体壁時計予算 `3600.0s`（実測完走 **`758.4s`**）、2D スクラッチ段の上限 `20〜25s`、`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`、`coopt_25d_kernel.dll` + `compact_search.dll` 使用。
  - 小スパン入力（`cleaned_masuta_separated` 等）における Z 抽出（`1e-9`）と `verify_same_layer_zero_overlaps`（`area_tol`）の閾値差を解消するため、`run_experiment.py` 内の `_aligned_area_tol_overlaps_ctx()` で Z 抽出閾値を `compute_area_tolerance` に整合させた。
- **総合実行・検証結果**:
  - **全 156 ケース完走**: **`ok=145`**, **`timeout=11`**, **`failed=0`**。
  - タイムアウト 11 件はすべて 2D スクラッチ逐次ベースラインに限定（`B2_scratch_paper` 4 件: `dblp_tvcg`, `dblp_thms_2023`, `dblp_tpami_2020`, `cleaned_masuta_separated`、`B2_scratch_scalable` 7 件: `dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `dblp_thms_2023`, `dblp_tpami_2020`, `cleaned_masuta_separated`, `synth_e320`）。`Co-Opt v2` はタイムアウト 0 件。
  - **独立検証**: 全 **145/145** OK ケースで `evaluate_layout_unified`（`all_valid=True`）、独立 Shapely `STRtree`（`same_layer_overlap_violations=0`, `invalid_faces=0`, `pinched_faces=0`, `degenerate_faces=0`）、および `output_sha256` 100% 一致を通過。

### 3.2 主要実データ比較（`seed=0`, 代表 5 手法抜粋）

| Dataset ($\mathrm{LB}_{\mathrm{topo}}$) | Method | Time(s) | K | B | P(z) | 0-Sh | 4D-FP (Span / Med / Core) | FI (Cov) | Reg | kNN5 | Valid |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | :---: |
| `dblp_tpami_2020` (5) | `B1_sfdp_greedy` | 13.58 | 17 | 1,881 | 216 | 2,108 | 2199.75 / 2077.5 / 2160.5 | 1,507 | 3.512 | 0.158 | PASS |
| `dblp_tpami_2020` (5) | `B2_published` | 41.61 | 46 | 7,646 | 2,546 | 19,859 | 13839.25 / 17199.25 / 16882.25 | 12,511 | 3.050 | 1.000 | PASS |
| `dblp_tpami_2020` (5) | `B3_L1_mono` | 25.34 | 44 | 6,944 | 1,859 | 17,957 | 13485.25 / 17018.0 / 16373.25 | 8,506 | 2.578 | 0.607 | PASS |
| `dblp_tpami_2020` (5) | `CoOpt_v2_ModeA_mid` | 43.47 | 51 | 8,815 | 1,468 | 15,500 | 10356.25 / 13762.75 / 12945.5 | 7,235 | 4.847 | 0.462 | PASS |
| `dblp_tpami_2020` (5) | **`CoOpt_v2_ModeB`** | **19.38** | **19** | **2,311** | **126** | **2,353** | **2887.25 / 2559.5 / 2778.25** | **1,442** | **2.985** | 0.095 | PASS |
| `dblp_tvcg` (3) | `B1_sfdp_greedy` | 5.91 | 9 | 671 | 71 | 629 | 588.0 / 606.75 / 581.0 | 539 | 3.897 | 0.404 | PASS |
| `dblp_tvcg` (3) | `B2_published` | 9.59 | 10 | 420 | 19 | 634 | 598.75 / 629.5 / 622.0 | 663 | 3.413 | 1.000 | PASS |
| `dblp_tvcg` (3) | `B3_L1_mono` | 62.49 | 9 | 367 | 5 | 483 | 577.5 / 590.75 / 590.25 | 162 | 1.929 | 0.616 | PASS |
| `dblp_tvcg` (3) | **`CoOpt_v2_ModeA_mid`** | 23.39 | **8** | 391 | 10 | 526 | **544.75 / 560.25 / 555.5** | 186 | 2.851 | 0.448 | PASS |
| `dblp_tvcg` (3) | **`CoOpt_v2_ModeB`** | 22.28 | **8** | 378 | **3** | 503 | 552.5 / 572.5 / 561.75 | **143** | 2.562 | 0.491 | PASS |
| `marseille_fixed` (4) | `B1_sfdp_greedy` | 2.91 | 6 | 111 | 1 | 19 | 23.0 / 20.75 / 24.0 | 14 | 3.071 | 0.175 | PASS |
| `marseille_fixed` (4) | `B2_published` | 2.98 | 34 | 340 | 0 | 1,881 | 557.25 / 488.75 / 613.25 | 0 | 3.251 | 1.000 | PASS |
| `marseille_fixed` (4) | `B3_L1_mono` | 2.97 | 34 | 309 | 0 | 1,797 | 684.25 / 474.25 / 904.75 | 0 | 2.230 | 0.616 | PASS |
| `marseille_fixed` (4) | `CoOpt_v2_ModeA_mid` | 6.47 | 14 | 222 | 7 | 353 | 197.0 / 268.75 / 230.5 | 25 | 2.512 | 0.410 | PASS |
| `marseille_fixed` (4) | **`CoOpt_v2_ModeB`** | **5.04** | **7** | **104** | 2 | **18** | **21.0 / 17.5 / 21.25** | 13 | **1.525** | 0.251 | PASS |
| `dblp_tpami` (2) | `B2_published` | 1.51 | 3 | 20 | 0 | 0 | 0.0 / 0.0 / 0.0 | 4 | 1.849 | 1.000 | PASS |
| `dblp_tpami` (2) | **`CoOpt_v2_ModeA_mid`** | 10.11 | **3** | 21 | 0 | 0 | 0.75 / 0.0 / 0.75 | **0** | **1.053** | 0.743 | PASS |
| `dblp_tor_2020` (3) | `B2_published` | 2.52 | 3 | 57 | 0 | 0 | 2.25 / 0.25 / 1.0 | 9 | 2.309 | 1.000 | PASS |
| `dblp_tor_2020` (3) | **`CoOpt_v2_ModeA_mid`** | 16.45 | **3** | **54** | 0 | 0 | **1.0 / 0.0 / 0.5** | **2** | **1.065** | 0.724 | PASS |
| `dblp_thms_2023` (11) | `B2_published` | 9.69 | 17 | 766 | 19 | 382 | 403.75 / 391.5 / 451.0 | 612 | 7.645 | 1.000 | PASS |
| `dblp_thms_2023` (11) | **`CoOpt_v2_ModeA_mid`** | 9.97 | 17 | **702** | **13** | 316 | 389.25 / 355.25 / 447.0 | **233** | 3.127 | 0.803 | PASS |
| `dblp_thms_2023` (11) | `CoOpt_v2_ModeB` | 21.03 | **14** | 887 | 25 | 469 | 712.75 / 544.0 / 693.25 | 627 | **2.328** | 0.263 | PASS |
| `cleaned_masuta_separated` (10) | `B2_published` | 19.24 | 40 | 9,142 | 2,439 | 2,384 | 1107.75 / 2202.75 / 2090.25 | 3,797 | 5.476 | 1.000 | PASS |
| `cleaned_masuta_separated` (10) | `CoOpt_v2_ModeA_mid` | 41.60 | **39** | 5,387 | 1,322 | 2,276 | 1015.75 / 2097.25 / 1905.75 | 3,561 | 4.725 | 0.668 | PASS |
| `cleaned_masuta_separated` (10) | `CoOpt_v2_ModeB` | 62.67 | **39** | 8,304 | 1,839 | **1,820** | 1702.75 / 1870.75 / 1874.0 | 3,494 | **4.402** | 0.116 | PASS |

- `dblp_tpami_2020` で `CoOpt_v2_ModeB` は `B2_published` に対し $K: 46 \to 19$（$-58.7\%$）、$B: 7,646 \to 2,311$（$-69.8\%$）、$P(z): 2,546 \to 126$（$-95.1\%$）、$\mathrm{FP}_{\mathrm{core}}: 16,882.25 \to 2,778.25$（$-83.5\%$）、$\mathrm{FI}: 12,511 \to 1,442$（$-88.5\%$）を達成（`solve` 時間は `7.89s`、評価・検証込み全体 `19.38s`）。
- `marseille_fixed` で `CoOpt_v2_ModeB` は固定 XY の壁（$K=34$, `0-Sh=1,881`）を $K=7$（$-79.4\%$）、`0-Sh=18`（$-99.0\%$）、$\mathrm{FP}_{\mathrm{core}}=21.25$（$-96.5\%$）へ突破し、Mode A の $\mu$-スイープ（$\mu \in \{16, 6, 2.5, 1.0, 0.25, 0.05\}$）でも `marseille_fixed` で $K: 17 \to 11$、$\mathrm{FP}_{\mathrm{core}}: 249.0 \to 207.75$ の連続パレート境界を形成した。
- 一方、元々ほぼ平面的な `dblp_tpami` / `dblp_tor_2020` では `CoOpt_v2_ModeA_mid` が $K=3$ と高い $k\text{-NN}(5)$（`0.724〜0.743`）を保ちつつ `Reg=1.053〜1.065`・`FI=0〜2` まで整形した。

### 3.3 臓器 3 種（固定 XY 厳密 MILP 最適対照、確率的手法は 3-seed 中央値）

| Organ ($\omega_{\mathrm{topo}}$ / 固定 XY MILP $K, B$) | Method | K | $\Delta K_{\mathrm{MILP}}$ | B | P(z) | 4D-FP ($\mathrm{core}$) | FI | kNN5 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `organ_hematolymphoid` ($\omega_{\mathrm{t}}=7$ / MILP $10, 84$) | `B2_published` | 10 | 0 | 82 | 2 | 7.50 | 15 | 1.000 |
| `organ_hematolymphoid` | `B2_scratch_paper` | 16 | +6 | 116 | 10 | 60.50 | 44 | 0.318 |
| `organ_hematolymphoid` | `B1_sfdp_greedy` | 8 | -2 | 102 | 3 | 5.50 | 5 | 0.591 |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_mid` | 10 (s1: 9) | 0 (-1) | 87 | 0 | 7.50 | 3 | 0.873 |
| `organ_hematolymphoid` | `CoOpt_v2_ModeB` | 10 | 0 | 87 | 1 | 2.50 | 4 | 0.536 |
| `organ_urologic` ($\omega_{\mathrm{t}}=7$ / MILP $10, 183$) | `B2_published` | 10 | 0 | 167 | 13 | 44.25 | 59 | 1.000 |
| `organ_urologic` | `B2_scratch_paper` | 13 | +3 | 169 | 13 | 44.50 | 76 | 0.291 |
| `organ_urologic` | `B1_sfdp_greedy` | 7 | -3 | 163 | 10 | 14.00 | 25 | 0.453 |
| `organ_urologic` | `CoOpt_v2_ModeA_mid` | 9 | -1 | 154 | 7 | 36.00 | 24 | 0.702 |
| `organ_urologic` | **`CoOpt_v2_ModeB`** | **7** (s0: **6**) | **-3** (-4) | **125** (s0: **121**) | **3** | **9.75** | 26 | 0.302 |
| `organ_gynecologic` ($\omega_{\mathrm{t}}=10$ / MILP $14, 340$) | `B2_published` | 14 | 0 | 252 | 17 | 41.00 | 74 | 1.000 |
| `organ_gynecologic` | `B2_scratch_paper` | 17 | +3 | 348 | 38 | 98.50 | 124 | 0.232 |
| `organ_gynecologic` | `B1_sfdp_greedy` | 10 | -4 | 322 | 23 | 22.50 | 39 | 0.372 |
| `organ_gynecologic` | `CoOpt_v2_ModeA_mid` | 12 | -2 | 240 | 7 | 41.50 | 44 | 0.754 |
| `organ_gynecologic` | **`CoOpt_v2_ModeB`** | **10** ($=\omega_{\mathrm{t}}$) | **-4** | **210** | **5** | **10.50** | **37** | 0.333 |

2D スクラッチ逐次ベースラインは 3 臓器すべてで固定 XY MILP 最適 $K$ より悪化（$+3 \sim +6$ 層）したのに対し、`CoOpt_v2_ModeB` は `organ_urologic` で $K=7$（seed 0 は $K=6, B=121$）、`organ_gynecologic` で XY 非依存位相下界と一致する $K=10=\omega_{\mathrm{topo}}$（$B=210$, $\mathrm{FP}_{\mathrm{core}}=10.50$）を達成し、有界な `CoOpt_v2_ModeA_mid` でも `organ_urologic`（$K=9$）・`organ_gynecologic`（$K=12$）で固定 XY MILP 最適値を突破した。

### 3.4 5 種アブレーション（`seed=0`, 基準: `CoOpt_v2_ModeB`）

| Dataset | Variant | Time(s) | K | B | P(z) | 0-Sh | 4D-FP ($\mathrm{core}$) | FI (Cov) | Reg |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `marseille_fixed` | Full `CoOpt_v2_ModeB` | 5.04 | 7 | 104 | 2 | 18 | 21.25 | 13 | 1.525 |
| `marseille_fixed` | `ablation_no_multilevel` | 6.85 | **33** | 297 | 5 | **819** | **202.00** | **67** | 2.767 |
| `marseille_fixed` | `ablation_no_selective_0sh` | 4.10 | 7 | 101 | 0 | 16 | 21.50 | 5 | 1.469 |
| `marseille_fixed` | `ablation_no_4dir_xy` | 4.04 | 7 | 102 | 1 | 18 | 20.25 | 14 | 1.589 |
| `marseille_fixed` | `ablation_no_fi_barrier` | 5.06 | 8 | 105 | 1 | 12 | 30.25 | **25** | 1.181 |
| `marseille_fixed` | `ablation_no_z_warmstart` | 3.07 | 7 | 100 | 1 | 18 | 21.50 | 13 | 1.525 |
| `dblp_tvcg` | Full `CoOpt_v2_ModeB` | 22.28 | 8 | 378 | 3 | 503 | 561.75 | 143 | 2.562 |
| `dblp_tvcg` | `ablation_no_multilevel` | 17.74 | 8 | 405 | 4 | 537 | 606.75 | 137 | 2.571 |
| `dblp_tvcg` | `ablation_no_selective_0sh` | 21.40 | 8 | 418 | 3 | **632** | **731.50** | 113 | 2.100 |
| `dblp_tvcg` | `ablation_no_4dir_xy` | 23.69 | 8 | 398 | **11** | 542 | **623.00** | 118 | 2.477 |
| `dblp_tvcg` | `ablation_no_fi_barrier` | 25.68 | 8 | 427 | **16** | 523 | 534.25 | **696** | 1.892 |
| `dblp_tvcg` | `ablation_no_z_warmstart` | **28.35** | 8 | 383 | 2 | 514 | 573.50 | 139 | 2.512 |

マルチレベル初期化除去で `marseille_fixed` の `0-Sh` が $45.5\times$（$18 \to 819$）・$K$ が $7 \to 33$ に劣化し、FI 障壁除去で `dblp_tvcg` の `FI` が $4.87\times$（$143 \to 696$）、選択的 `0-sh` 除去で `dblp_tvcg` の $\mathrm{FP}_{\mathrm{core}}$ が $+30.2\%$（$561.75 \to 731.50$）、Z ウォームスタート除去で `dblp_tvcg` の実行時間が $+27.2\%$ 増加することを確認した。

### 3.5 合成スケーリング（`synth_e40` 〜 `synth_e320`, `seed=0`）

| Dataset | Method | Status | Time(s) | K | B | P(z) | 0-Sh | 4D-FP ($\mathrm{core}$) | FI |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `synth_e40` | `B2_scratch_scalable` | ok | 8.61 | 7 | 84 | 3 | 8 | 10.00 | 19 |
| `synth_e40` | `CoOpt_v2_ModeB` | ok | 1.77 | 6 | 77 | 0 | 2 | 3.75 | 2 |
| `synth_e80` | `B2_scratch_scalable` | ok | 9.86 | 10 | 219 | 19 | 68 | 68.00 | 76 |
| `synth_e80` | `CoOpt_v2_ModeB` | ok | 4.05 | 8 | 179 | 7 | 24 | 27.75 | 34 |
| `synth_e160` | `B2_scratch_scalable` | ok | 18.99 | 10 | 442 | 42 | 216 | 230.25 | 138 |
| `synth_e160` | `CoOpt_v2_ModeB` | ok | 6.76 | 9 | 361 | 5 | 118 | 138.25 | 26 |
| `synth_e320` | `B1_sfdp_greedy` | ok | 4.21 | 23 | 1,630 | 254 | 745 | 730.50 | 307 |
| `synth_e320` | `B2_published` | ok | 7.72 | 26 | 1,585 | 147 | 2,078 | 1,985.25 | 430 |
| `synth_e320` | `B2_scratch_scalable` | **timeout** | 25.05 | — | — | — | — | — | — |
| `synth_e320` | `CoOpt_v2_ModeA_mid` | ok | 21.49 | 25 | 1,396 | 134 | 1,258 | 898.50 | 315 |
| `synth_e320` | **`CoOpt_v2_ModeB`** | ok | 19.40 | **19** | **1,027** | **53** | **522** | **521.25** | **111** |

### 3.6 生成図版 3 種（PDF + PNG 計 6 ファイル）

本記事には画像を直接添付していない（`post_esa_report.py` は本文投稿専用であり、`write:attachment` による添付は未実施のため、主要な定量的値は上表に記載した）。生成済み図版は以下のリポジトリ内成果物として保存されている。

1. `results/experiments/free_xy_coopt_01/benchmark/figures/fig_main_comparison.{pdf,png}` — 主要 7 データセット比較（$K$ と $\mathrm{LB}_{\mathrm{topo}}$, $B$, $\mathrm{FP}_{\mathrm{core}}$, $\mathrm{FI}_{\mathrm{cov}}$）
2. `results/experiments/free_xy_coopt_01/benchmark/figures/fig_pareto_mu_sweep.{pdf,png}` — Mode A $\mu$-スイープ対 Mode B パレート曲線（`marseille_fixed`, `dblp_tvcg`, `dblp_tpami`）
3. `results/experiments/free_xy_coopt_01/benchmark/figures/fig_ablation_and_scaling.{pdf,png}` — 5 種アブレーション相対比および合成スケーリング実行時間比較

---

## 4. Phase 4：Mode A/B ビューア統合および 4 条件読者評価基盤

### 4.1 Phase 4a：ビューア Mode A/B 統合（`9bcd423`）

- **実行コード・テスト**: `viewer_visnotes.html`, `viewer_visnotes.js`, `tests/test_viewer_mode_ab.py`
- **実装内容**:
  - Mode A（有界メンタルマップ・XY 保持型 2.5D）、Mode B（自由 XY 2.5D 共最適化）、および同期 Side-by-Side A/B 比較モードを追加。
  - A/B 比較プリセット（`dblp_tvcg`, `marseille_fixed`）、URL クエリ（`?mode=mode_a|mode_b|compare_ab`, `?preset=...`, `?mode_a=`, `?mode_b=`, `?mentalhints=0`）、ペイン毎モードバッジ、リアルタイム A/B 差分メトリクス表示（$K$, $B$, 正規化平均/最大 XY 変位, $k\text{-NN}(5)$ 保存率）、3D 台座・XY マップ上の変位ヒント描画、焦点エッジ整合ハイライトを実装。
  - 既存の日英 i18n、`anonymize=1`、完全オフライン `three@0.180.0`、`ONE_HOP_PAD = 0.02`、および audit seam をすべて維持。
- **検証結果**:
  - `tests.test_viewer_visnotes_offline` + `tests.test_viewer_mode_ab`: 6 tests OK
  - `node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs`: **PASSED**
  - `node --experimental-websocket experiments/visnotes_revision_01/render/technical_audit.mjs`: **22/22 PASS**
  - `experiments/visnotes_phase3_gate/run_audit.py --require-full-phase4`: **`overall_decision: "GO"`**

### 4.2 Phase 4b：4 条件読者評価実験基盤（`e1b7931`）

- **実行コード・テスト**: `experiments/free_xy_coopt_01/study/`（`generate_items.py`, `data/dblp_tvcg_conditions.json`, `items.json`, `generation_manifest.json`, `study_protocol.js`, `study_render.js`, `study.js`, `study.html`, `study.css`, `package.json`, `README.md`, `analyze_study.py`, `check_browser.mjs`）および `tests/test_free_xy_study.py`
- **実装内容**:
  - 実在 4 条件レイアウト（`dblp_tvcg` 匿名化: `planar_2d`, `sequential_2d_z` [`B2_scratch_paper`], `fixed_xy_25d` [`B2_published`], `joint_free_xy_25d` [`mode_b_free_25d`]）から、無情報漏れ設問を決定論的生成し SHA-256 マニフェストを記録。
  - **4×4 ウィリアムズ・ラテン方格**（本試行 24 問: Sharing 16 問＋練習 1、Tracing 8 問＋練習 1）、全 2.5D 条件での近接ディストラクタ `<= 7.5 px` 統制・最小共有重なり率 `0.05`、Okabe-Ito 4 色＋4 線種、ブラインド化 2.5D UI ラベル、NASA-TLX 負荷記録（6 尺度＋2D/2.5D 比較）、`localStorage` 自動保存・再開、JSON 書き出しを実装。
  - `analyze_study.py` による SHA-256 検証・幾何学的独立採点・対応のある $t$ 検定 / Wilcoxon 符号順位検定・Cohen's $d_z$ / rank-biserial $r$・NASA-TLX 集計（6 種 CSV/JSON 出力）を実装。
- **検証結果**:
  - `tests.test_free_xy_study` + `tests.test_visnotes_revision_study`: 11 tests OK
  - `check_browser.mjs` → `analyze_study.py` の E2E 検証: **`BROWSER_CHECK_OK`**（24 trials, 4 条件 Sharing/Tracing 全 8 種撮影, `nasaTlxOverall: 32.5`）→ **`Analyzed 1 sessions (1 complete)`**（6 種 CSV/JSON 生成確認）。
- **実施範囲の明記**: 上記は実験アプリケーション・統計解析パイプライン・自動 E2E 検証までの構築完了であり、**実被験者の募集および人間被験者による本計測は未実施**である。

---

## 5. Phase 5：IEEE VGTC 9 ページ英語論文初稿（`5d70485`）

- **成果物（14 ファイル、既存 `paper/` は非改変）**:
  - `paper_free_xy/{main.tex, vgtc.cls, abbrv-doi-hyperref-narrow.bst, references.bib}`
  - `paper_free_xy/sections/{sec1_intro, sec2_related, sec3_formulation, sec4_coopt_method, sec5_eval, sec6_conclusion}.tex`
  - `paper_free_xy/figures/{fig_main_comparison, fig_pareto_mu_sweep, fig_ablation_and_scaling}.pdf`
  - `paper_free_xy/build/main.pdf`
- **組版・検証結果**:
  - TeX Live 2025 `pdflatex + bibtex + pdflatex + pdflatex` 全パス exit 0。
  - **9 ページ**、**`354,201 bytes`**、二重盲検（`Author: anonymous authors`）。
  - LaTeX エラー `0`、警告 `0`、Overfull hbox `0`、`pdftotext` 上の未解決引用（`[?]`, `??`, `TODO`, `FIXME`, `undefined`）`0`。
  - **全 315+15 セル数値突合 0 不一致**: `sec5_eval.tex` Table 1 全 35 行（315 セル）・Table 2 臓器 3-seed median 全 15 行（15 エントリ）・5 種アブレーション 10 件・合成スケーリング・`sequential_summary.md` を一次成果物と突合し不一致 0 を確認。独立再ビルドでも同一 `354,201 bytes` を再現した。
  - 論文内でも 4 条件読者評価プロトコルは「実装・E2E 検証済み／実人間被験者実験は今後の課題」と明記している。

---

## 6. 独立検証結果（`qa-verifier`）および未達・残課題

統合ブランチ `exp/coopt-25d-v2-01`（`5d70485`, 作業ツリー clean）に対し、実装担当とは独立した検証担当（`qa-verifier`）が全 5 項目＋E2E/独立 `STRtree`/LaTeX 再ビルドを実施し、**全項目 PASS** を確認した。

| 検証項目 | 実行コマンド / 対象 | 結果 |
| --- | --- | --- |
| 全単体テスト | `.venv\Scripts\python.exe -B -m unittest discover -s tests -v` | **`Ran 212 tests in 327.929s` / `OK`**（`coopt_25d_kernel.dll` ABI v1 確認） |
| Phase 3/4 ゲート監査 | `run_audit.py --require-full-phase4` | **`overall_decision: "GO"`**（`criterion_1`〜`5` 全 PASS） |
| ビューア・スタディ E2E | `verify_viewer_logic.mjs` / `technical_audit.mjs` / `check_browser.mjs` + `analyze_study.py` | **PASSED** / **22/22 PASS** / **`BROWSER_CHECK_OK`** + **6 種 CSV/JSON 生成** |
| ベンチマーク・幾何・ハッシュ | 156 ケース要約 + 保存済み `layout.json` 全 145 件の独立 `STRtree`・SHA-256 照合 | **145/145 PASS**（違反 0, 無効面 0, ピンチ 0, SHA-256 100% 一致） |
| 論文 PDF 突合・再ビルド | `paper_free_xy/build/main.pdf` + 一次成果物突合 + `$env:TEMP` 独立再ビルド | **9 ページ / 354,201 bytes / 0 不一致 / 0 エラー・警告・Overfull** |
| 非改変確認 | `git diff --name-status main...HEAD` | 原本データ・既存 `paper/`・既存 `visnotes_revision_01/study/`・過去 `results/`・凍結 `audit.json` すべて非改変 |

### 正直な未達事項・残課題と軽微注記

1. **`dblp_tpami_2020` の全体実行時間 $\le 10\text{s}$ 目標に対する未達**:
   - C++17 ネイティブ XY カーネル単体は **`1.32s〜1.63s`**（ベンチマーク本計測 `solve` 内 XY は `1.08s`、`solve` 全体は `7.89s`）と高速化目標を満たしたが、複数サイクルの Z 探索呼び出し（スモーク計測時 3 回計 `9.11s`）および統一評価・検証処理を含めた全体実行時間はベンチマーク本計測で **`19.38s`**（統合スモークでは `total=33.56s`, `solve=19.04s`）となり、エンドツーエンド $\le 10\text{s}$ 目標には未達である。
2. **実人間被験者による読者評価実験の未実施**:
   - 4 条件評価プロトコル・Web アプリ・統計解析基盤は構築・E2E 検証済みだが、実被験者の募集・倫理審査手続き・本計測は未実施である。
3. **独立検証で報告された軽微注記（非ブロッキング）3 点**:
   - **(a)** `tests/test_free_xy_multilevel.py` の `<= 2.0s` 実行時間閾値が、高並列負荷下では `2.128s` となりフレークを 1 回観測した（無負荷単独および全 212 テスト単独実行では安定 PASS）。
   - **(b)** `results/experiments/free_xy_coopt_01/benchmark/benchmark_summary.json` の `output_layout_path`（145 件）にベンチマーク実行時の一時 worktree 絶対パスが残存している（リポジトリ内相対パス解決により実ファイル全 145 件の存在および SHA-256 一致は確認済み）。
   - **(c)** `experiments/free_xy_coopt_01/study/check_browser.mjs` は未作成の出力ディレクトリを自動作成しないため、実行前に出力ディレクトリの事前作成が必要である。
4. **終了理由・未実施の運用操作**:
   - Phase 2〜5 の実装・156 ケース本計測・4 条件評価基盤・9 ページ論文初稿および独立検証が計画通り完了したため、ここで総合報告として区切りを付けた。なお、`exp/coopt-25d-v2-01` のリモート push およびレビュー用 PR 作成は本報告作成時点では未実施である。

---

## 結論と今後の展望

Phase 2〜5 の一貫した実装と検証により、構造認識型マルチレベル初期化（`dblp_tpami_2020` `0.491s`）・#12 境界堅牢化・C++17 ネイティブ XY 共最適化カーネル（同 XY 単体 `1.32s〜1.63s`）を統合した `Co-Opt v2` を確立し、14 データセット・156 ケースの統一ベンチマーク（`ok=145`, `timeout=11`, `failed=0`、全 145/145 独立 `STRtree`・SHA-256 検証 PASS）によって、高密度平面ボトルネックの大幅な圧縮（`marseille_fixed` で $K: 34 \to 7$, `0-Sh`: $1,881 \to 18$、`dblp_tpami_2020` で $K: 46 \to 19$, $\mathrm{FP}_{\mathrm{core}}$ $-83.5\%$）と臓器サブグラフにおける固定 XY 厳密 MILP 最適値の突破（`organ_gynecologic` で $K=10=\omega_{\mathrm{topo}}$）を実証した。あわせて Mode A/B 比較ビューア（`technical_audit.mjs` 22/22 PASS）、4 条件読者評価基盤（`BROWSER_CHECK_OK`）、および一次データと完全突合された IEEE VGTC 9 ページ英語論文初稿（`354,201 bytes`、警告・エラー・不一致 0）まで完成し、独立検証でも全 212 単体テスト OK・Phase 3/4 ゲート `GO` を確認した。

今後の展望として、第一に `dblp_tpami_2020` のエンドツーエンド $\le 10\text{s}$ 達成に向けて、中間 Z 探索呼び出し時の問題準備・射影テーブル再利用と評価フェーズの C++ 化・増分化を進める。第二に、構築・検証済みの 4 条件読者評価基盤を用いて実被験者による本実験を実施し、得られた行動指標（正答率・反応時間）と NASA-TLX 結果を論文第 5 節へ組み込んで投稿版を仕上げる。第三に、独立検証で挙げられた軽微注記 3 点（マルチレベル時間閾値の負荷耐性、`benchmark_summary.json` の相対パス正規化、`check_browser.mjs` の出力ディレクトリ自動作成）を整備したうえで、`exp/coopt-25d-v2-01` のリモート push・PR レビューへと進める。
