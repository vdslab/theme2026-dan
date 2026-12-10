# 実験報告 `free_xy_coopt_01` 高速化（TPAMI-20 2.65s）・`benchmark_v2`・残課題解消

## 1. 目的・背景と対象ブランチ概要

前回の完了報告（[esa #9437](https://vdslab.esa.io/posts/9437)：Phase 2〜5 完了報告、[esa #9438](https://vdslab.esa.io/posts/9438)：Three.js ビューア視覚比較報告）において特定された残課題・軽微注記・退避スタッシュをすべて解消するとともに、VisNotes 投稿に向けた **準インタラクティブ化**（最大データセット `dblp_tpami_2020` [$V=2,054, E=947$] における `CoOpt_v2_ModeB` の純ソルバー計算時間 `solve_s` を v1 の `7.89s` から 2〜3 秒台へ短縮）を実現した。あわせて、全 156 ケース統合ベンチマークの再計測（`benchmark_v2`）、英語論文 `paper_free_xy/` の完全同期・再ビルド、および独立 QA 検証を実施した結果を報告する。

- **実験 ID**: `free_xy_coopt_01`
- **関連 esa 記事**:
  - 研究計画: [esa #9423](https://vdslab.esa.io/posts/9423)
  - Phase 0-1 報告: [esa #9424](https://vdslab.esa.io/posts/9424)
  - Phase 2-5 完了報告: [esa #9437](https://vdslab.esa.io/posts/9437)
  - ビューア視覚比較報告: [esa #9438](https://vdslab.esa.io/posts/9438)
- **統合ブランチ**: `exp/coopt-25d-v2-01`（基点: `main` / `bb8b4aa`、検証時点 HEAD: `39aafc6`）
- **前回報告（`960e76c` / `b46c12c`）以降の追加コミット（時系列）**:
  - `5667115`: `fix(ui,study,plot): ellipsis+tooltip in focus-align-panel, auto-mkdir in check_browser, mathtext+solve_s+CLI in plot_benchmark_figures`
  - `89776ad`: `perf(coopt_v2): accelerate 2.5D co-optimization with C++17 overlap/projection/FI/DSatur kernels`
  - `fc67837`: `exp(benchmark_v2): rerun 156-case Phase 3 benchmark with C++17 speedups, relative POSIX paths, solve_s/eval_s split, and regenerated figures`
  - `39aafc6`: `docs(paper_free_xy): sync figures, metrics, C++17 speedup narrative, and 9-page PDF with benchmark_v2`
- **退避保全ブランチ**: `archive/user-rooted-tree-20261209`（`c4a31dc`, `main` / `bb8b4aa` 基点）
- **非改変制約の遵守**: 原本データ（`original.json`, `original.txt`, `masuta.csv`, `layered_hypergraph.json`, `layers_hypergraph.json`）、既存 `paper/`、既存 `experiments/visnotes_revision_01/study/`、過去 `results/experiments/free_xy_coopt_01/benchmark/`、および `main`（`bb8b4aa`）はすべて非改変である。

---

## 全体ビジュアル（`benchmark_v2` 3D ビューア外観比較・ベンチマーク全体図）

### A. 主要 4 データセットの 3D 全体外観比較（`B2_published` vs. `CoOpt_v2_ModeB`）

![benchmark_v2 主要 4 データセット 3D 全体外観比較（左: B2_published / 右: CoOpt_v2_ModeB）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/e2a923bd-a1b7-4c56-a4f8-0d0b41ef4a39.png)

- **(a) `marseille_fixed`**: `B2_published` の垂直タワー構造（$K=34, B=340, \text{0-sh}=1,881$）が `CoOpt_v2_ModeB` では平らな空間配置（$K=7, B=106, \text{0-sh}=19, \text{solve\_s}=1.97\text{s}$）へ解消。
- **(b) `dblp_tvcg`**: 層数 $K: 10 \to 8$、誤包含 $\text{FI}: 663 \to 248$（$-62.6\%$）を `solve_s = 1.67s` で達成。
- **(c) `dblp_tpami_2020`**: 最大規模データセットで $K: 46 \to 14$（$-69.6\%$）、$B: 7,646 \to 1,745$（$-77.2\%$）、$P: 2,546 \to 123$（$-95.2\%$）を **`solve_s = 2.65s`** で達成。
- **(d) `cleaned_masuta_separated`（匿名化表示）**: 高密度ハブ構造でも $K: 40 \to 37$、$B: 9,142 \to 5,467$（$-40.2\%$）、$P: 2,439 \to 1,233$（$-49.4\%$）へ圧縮（独立 Shapely `STRtree` 違反 0）。

### B. フラッグシップ拡大：`dblp_tpami_2020`（$V=2,054, E=947$）3D 全体比較

![dblp_tpami_2020 全体 3D 比較（左: B2_published K=46 vs 右: CoOpt_v2_ModeB K=14, solve_s=2.65s）](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/9569fd5b-4beb-4734-ad9f-d15b59ef0242.png)

左の `B2_published` に見られる 46 層の高密度円錐状ヘアボールが、右の `CoOpt_v2_ModeB` では 14 層の平坦・低重なり構造へと大幅に改善されている。

### C. `benchmark_v2` 定量評価 全体図（全 156 ケース）

#### 1. 全データセット・手法比較（層数 $K$・総支柱長 $B$・4 方位 `4D-FP_core`・誤包含 $\text{FI}_{\text{cov}}$）

![benchmark_v2 全データセット・手法比較 4 パネル](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/02b4f193-6837-4c61-af0b-8e322efd49e4.png)

#### 2. Mode A / Mode B メンタルマップ保存率（$k$-NN(5)）vs. 2.5D 品質パレートフロンティア

![Mode A / Mode B パレートフロンティア](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/58cfab50-f1d0-42d5-b81e-28c6c68215c3.png)

#### 3. アブレーション分析＆合成スケーリング純計算時間（`solve_s`）

![アブレーション分析および合成スケーリング純計算時間 solve_s](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/852934e1-b129-4e54-8a28-9eb85db1f555.png)

---

## 2. 高速化アーキテクチャ（`89776ad`）

`dblp_tpami_2020` でボトルネックとなっていた Python 側の幾何前処理・Z 探索準備・多段階初期化を C++17 ネイティブ化およびキャッシュ設計により抜本的に高速化した。

- **実行コード・テスト**: `native/coopt_25d_kernel.{h,cpp}`, `native/coopt_25d.py`, `native/build.py`, `experiments/free_xy_coopt_01/multilevel_init.py`, `experiments/free_xy_coopt_01/coopt_v2.py`, `tests/test_native_coopt_25d.py`, `tests/test_free_xy_multilevel.py`, `tests/test_free_xy_coopt_v2.py`

### 2.1 C++17 ネイティブカーネル拡張（`coopt_25d_kernel` + `compact_search`）

1. **演算・枝刈りの高速化**:
   - コンパイルフラグに `-fno-math-errno` を追加し、`fast_exp_neg`・LSE 早期終了・SAT 早期棄却・`skin_pad` 調整を導入。
   - DLL パス解決をキャッシュし、呼び出しごとの `git rev-parse` 重複起動を廃止。
   - 層割り当て探索には C++ `compact_search` を引き続き併用。
2. **新規 C++17 カーネル 5 関数の実装**:
   - `coopt_25d_extract_overlaps`: 厳密重なりペア抽出
   - `coopt_25d_build_projection_tables`: 4 方位＋単方位の投影ペアテーブル構築
   - `coopt_25d_build_proj_csr`: 投影テーブルの CSR 圧縮構築
   - `coopt_25d_point_in_faces`: 点包含および False Inclusion（FI）判定
   - `coopt_25d_dsatur_coloring`: DSatur グラフ彩色による初期層割り当て
   - 境界不確定ペアのみ Shapely フォールバックとするハイブリッド設計により、Python 参照版との 100% 厳密一致を単体テストで検証済み。

### 2.2 多段階初期化の高速化（`multilevel_init.py`）

- `np.bincount` 活用・単位テンプレートキャッシュ・`k==3` 高速パス・C++ 厳密重なり抽出・細粒化反復最適化により、`dblp_tpami_2020` の `init_s` を従来の `1.12s` から **`0.38s`**（単体ベンチ実測）〜 **`0.65s`**（`benchmark_v2` 156 ケース一括計測時）へ短縮した。
- 高負荷時に稀に発生していた `tests/test_free_xy_multilevel.py` の時間閾値フレークも解消した。

### 2.3 外側ループキャッシュ・単独整合・独立幾何監査（`coopt_v2.py`）

- トポロジ重みキャッシュ、C++ 化した高速 `LayerObjective` 構築（`prepare_problem`・投影表・FI）、中間サイクルでの `Problem`/`LayerObjective` 共有と重複 fresh 探索削減、および Z 探索締切の構築後開始化を実装した。
- 小スパン入力（`cleaned_masuta_separated` 等）における Z 重なり抽出閾値を `coopt_v2` 単独で `compute_area_tolerance` に整合させ、`run_experiment.py` 側に一時導入していたモンキーパッチ（`_aligned_area_tol_overlaps_ctx`）を不要化・撤廃した。
- **独立 Shapely `STRtree` 監査の維持**: 内部最適化は C++17 で高速化しつつ、最終出力は従来どおり独立 Shapely `STRtree` で同層重なり違反・無効面・退化面・ピンチ面・所属一致を全件監査する設計を維持した。

---

## 3. `benchmark_v2` 結果（全 156 ケース, `fc67837`）

### 3.1 実験条件・比較手法・予算・再現性

- **実行コマンド**: `experiments/free_xy_coopt_01/run_experiment.py --mode full --seeds 0 1 2 --scratch-timeout 25.0`
- **計測時点コミット / 記録コミット**: `89776ad` 上で計測、`fc67837` に成果物を記録
- **成果物参照先**: `results/experiments/free_xy_coopt_01/benchmark_v2/`（`benchmark_summary.{json,csv,md}`, `manifest.json`, 各ケース `layout.json` / `report.json`, `figures/{fig_main_comparison,fig_pareto_mu_sweep,fig_ablation_and_scaling}.{pdf,png}`）
- **入力・比較手法・シード・予算**:
  - Phase 3 と同一プロトコル（14 データセット: DBLP 5 種、高密度実データ 2 種、臓器 3 種、合成スケーリング 4 種；比較手法 `B1_sfdp_greedy`, `B2_published`, `B2_scratch_paper`, `B2_scratch_scalable`, `B3_L0_c2`, `B3_L1_mono`, `CoOpt_v2_ModeB`, `CoOpt_v2_ModeA_mid`, `CoOpt_v2_ModeA_low`＋$\mu$ スイープ 4 種＋アブレーション 5 種）。
  - 通常・合成・スイープ・アブレーションは `seed=0`、臓器 3 種の確率的手法は `seed=0, 1, 2`（3-seed 中央値集計）。
  - 全体壁時計予算 `3600.0s`（実測 `1254.868s` 完走、終了理由: `completed`）、2D スクラッチ上限 `25.0s`、`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`、`coopt_25d_kernel.dll` + `compact_search.dll` 使用。
- **総合完走・監査結果**:
  - **全 156 ケース**: **`ok=149 / timeout=7 / failed=0`**（v1 の `145 / 11 / 0` から 4 件改善）。タイムアウト 7 件はすべて 2D スクラッチ逐次ベースライン（`B2_scratch_paper` 2 件、`B2_scratch_scalable` 5 件）であり、提案法 `Co-Opt v2` はタイムアウト `0` 件。
  - **独立 Shapely `STRtree` 全件監査**: 全 **149 OK ケース（26,677 ポリゴン面）**で `same_layer_violations=0`, `invalid_faces=0`, `degenerate_faces=0`, `pinched_faces=0`, `membership_mismatches=0`。
  - **ネイティブ実行率**: `CoOpt_v2_*` + `ablation_*` 全 **78/78 件**で `xy_backend_used == "native"` を確認。

### 3.2 `solve_s`（純計算時間）と `eval_s`（事後 Shapely 評価時間）の分離比較

`benchmark_v2` より、アルゴリズム本体の計算時間 `solve_s` と事後の統一評価・Shapely 検証時間 `eval_s` を全ケースで分離記録した（臓器 3 種は 3-seed 中央値、その他は `seed=0`）。

| Dataset | Method | `solve_s` (s) | `eval_s` (s) | `init/xy/z` (s) | K | B | P(z) | 0-Sh | `4D-FP_core` | FI (Cov) | Reg | kNN5 |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tpami_2020` | `B1_sfdp_greedy` | 4.84 | 7.99 | 0.00/4.22/0.62 | 17 | 1,881 | 216 | 2,108 | 2,160.50 | 1,507 | 3.512 | 0.158 |
| `dblp_tpami_2020` | `B2_published` | 10.71 | 47.32 | 0.00/0.00/10.71 | 46 | 7,646 | 2,546 | 19,859 | 16,882.25 | 12,511 | 3.050 | 1.000 |
| `dblp_tpami_2020` | `B3_L1_mono` | 115.55 | 38.10 | 0.00/90.77/24.78 | 44 | 6,944 | 1,859 | 17,957 | 16,373.25 | 8,506 | 2.578 | 0.607 |
| `dblp_tpami_2020` | **`CoOpt_v2_ModeB`** | **2.65** | 14.59 | 0.65/0.76/0.93 | **14** | **1,745** | **123** | **2,188** | **2,553.00** | **1,379** | 2.738 | 0.090 |
| `dblp_tpami_2020` | `CoOpt_v2_ModeA_mid` | 5.40 | 34.02 | 0.00/0.91/3.64 | 40 | 5,434 | 1,321 | 16,610 | 14,003.75 | 8,446 | 3.603 | 0.502 |
| `dblp_tvcg` | `B2_published` | 1.10 | 3.06 | 0.00/0.00/1.10 | 10 | 420 | 19 | 634 | 622.00 | 663 | 3.413 | 1.000 |
| `dblp_tvcg` | `B3_L1_mono` | 45.53 | 2.03 | 0.00/41.71/3.82 | 9 | 367 | 5 | 483 | 590.25 | 162 | 1.929 | 0.616 |
| `dblp_tvcg` | **`CoOpt_v2_ModeB`** | **1.67** | 2.64 | 0.26/0.82/0.41 | **8** | 446 | 10 | 552 | 597.25 | **248** | 2.597 | 0.538 |
| `dblp_tvcg` | `CoOpt_v2_ModeA_mid` | **1.11** | 2.30 | 0.00/0.70/0.29 | **8** | 430 | 13 | 598 | 606.00 | 313 | 2.681 | 0.579 |
| `marseille_fixed` | `B2_published` | 1.34 | 2.41 | 0.00/0.00/1.34 | 34 | 340 | 0 | 1,881 | 613.25 | 0 | 3.251 | 1.000 |
| `marseille_fixed` | **`CoOpt_v2_ModeB`** | **1.97** | 0.83 | 0.60/0.85/0.45 | **7** | **106** | 1 | **19** | **22.00** | 24 | 1.319 | 0.226 |
| `marseille_fixed` | `CoOpt_v2_ModeA_mid` | 2.31 | 1.41 | 0.00/1.28/0.93 | 14 | 223 | 4 | 400 | 250.50 | 28 | 2.616 | 0.415 |
| `cleaned_masuta_separated` | `B2_published` | 4.28 | 17.10 | 0.00/0.00/4.28 | 40 | 9,142 | 2,439 | 2,384 | 2,090.25 | 3,797 | 5.476 | 1.000 |
| `cleaned_masuta_separated` | **`CoOpt_v2_ModeB`** | **5.29** | 16.72 | 2.27/0.91/1.85 | **37** | **5,467** | **1,233** | **1,859** | **1,770.50** | **3,435** | 4.181 | 0.107 |
| `cleaned_masuta_separated` | `CoOpt_v2_ModeA_mid` | **2.64** | 13.99 | 0.00/0.89/1.45 | 39 | 5,626 | 1,464 | 2,338 | 1,993.00 | 3,783 | 4.726 | 0.806 |
| `organ_hematolymphoid` | `B2_published` | 0.21 | 0.43 | 0.00/0.00/0.21 | 10 | 82 | 2 | 8 | 7.50 | 15 | 2.443 | 1.000 |
| `organ_hematolymphoid` | **`CoOpt_v2_ModeB`** | **0.72** | 0.32 | 0.12/0.23/0.32 | 10 | 86 | **0** | **1** | **2.50** | **6** | 1.253 | 0.545 |
| `organ_urologic` | `B2_published` | 0.32 | 0.77 | 0.00/0.00/0.32 | 10 | 167 | 13 | 47 | 44.25 | 59 | 2.561 | 1.000 |
| `organ_urologic` | **`CoOpt_v2_ModeB`** | **1.01** | 0.68 | 0.16/0.40/0.42 | **7** | **131** | **6** | **11** | **11.00** | **40** | 1.620 | 0.302 |
| `organ_gynecologic` | `B2_published` | 0.31 | 0.94 | 0.00/0.00/0.31 | 14 | 252 | 17 | 56 | 41.00 | 74 | 3.017 | 1.000 |
| `organ_gynecologic` | **`CoOpt_v2_ModeB`** | **1.68** | 0.93 | 0.26/0.67/0.57 | **10** | **226** | **3** | **9** | **9.25** | **18** | 1.823 | 0.316 |
| `synth_e320` | `B1_sfdp_greedy` | 1.72 | 5.11 | 0.00/1.24/0.48 | 23 | 1,630 | 254 | 745 | 730.50 | 307 | 2.553 | 0.370 |
| `synth_e320` | `B2_published` | 2.75 | 10.30 | 0.00/0.00/2.75 | 26 | 1,585 | 147 | 2,078 | 1,985.25 | 430 | 3.732 | 1.000 |
| `synth_e320` | **`CoOpt_v2_ModeB`** | **1.01** | 3.31 | 0.16/0.47/0.32 | **19** | **1,221** | 162 | 751 | **877.75** | 315 | 2.295 | 0.327 |

- **`dblp_tpami_2020 / CoOpt_v2_ModeB` の速度・品質同時改善**:
  - 純計算時間 **`solve_s = 2.65s`**（詳細 `2.6481s`: `init=0.65s`, `xy=0.76s`, `z=0.93s`；事後 Shapely 評価 `eval_s = 14.59s`, `total_s = 19.77s`）を達成。これは `B2_published`（`10.71s`）の **4.0×**、`B3_L1_mono`（`115.55s`）の **43.6×**、および v1（`7.89s`）の **3.0×** の高速化に相当する。
  - 品質面でも `B2_published` 比で **`K = 14 (-69.6%)`、`B = 1,745 (-77.2%)`、`P(z) = 123 (-95.2%)`、`0-sh = 2,188 (-89.0%)`、`4D-FP_core = 2,553.0 (-84.9%)`、`FI = 1,379 (-89.0%)`** を達成し、v1（`K=19, B=2,311, P=126, 0-sh=2,353, 4D-FP_core=2,778.25, FI=1,442`）から速度・品質の双方を向上させた。
- **その他主要データセット**:
  - `dblp_tvcg` は `solve_s = 1.67s`（`ModeA_mid` `1.11s`）、`marseille_fixed` は `1.97s`（`K: 34 -> 7`, `0-sh: 1,881 -> 19`）、`synth_e320` は **`1.01s`**、`organ_*` 3 種は `0.72〜1.68s`（`organ_urologic` `K=7`, `organ_gynecologic` `K=10`）と、広範な規模で準インタラクティブ応答を実現した。

---

## 4. 未検証・残課題と退避事項の解消

前回報告（`#9437` / `#9438`）で記録していた UI・スタディ・図表・パス再現性・論文同期・退避スタッシュの残課題をすべて解消した。

1. **ビューア `#focus-align-panel` の長文タイトル省略 + ツールチップ（`5667115`）**:
   - `viewer_visnotes.html` / `viewer_visnotes.js` / `tests/test_viewer_mode_ab.py` を更新し、`min-width: 0`・`grid-template-columns: minmax(0, 1fr)`・`overflow: hidden; text-overflow: ellipsis; white-space: nowrap;`、`.align-layers` の `flex: 0 0 auto`、およびフルテキスト `title` 属性ツールチップ（`anonymize=1` 対応）を実装。
   - Headless Chrome（`1440×980`）で `viewer_visnotes.html?mode=compare_ab&preset=dblp_tvcg&vertex=68` を実機検証し、7 件すべて右端クリップ・横スクロールなし・省略＋ツールチップ適用を確認（`CHROME_FOCUS_ALIGN_DOM_OK`）。
2. **`study/check_browser.mjs` の未作成ディレクトリ自動作成（`5667115`）**:
   - `experiments/free_xy_coopt_01/study/check_browser.mjs` に `ensureOutputDirs`（`mkdir(..., { recursive: true })`）を実装し、`tests/test_free_xy_study.py` に回帰テスト `test_check_browser_auto_creates_output_dirs` を追加。
3. **`plot_benchmark_figures.py` の数式修正・`solve_s` 明記・CLI 整備（`5667115`）**:
   - `experiments/free_xy_coopt_01/plot_benchmark_figures.py` で `core_{5--95}` の `\text{--}` がタブ文字化する不具合を raw string `r"..."` で修正し、スケーリング図に純計算時間（`solve_s`）を明記。あわせて `--input`（`--summary` エイリアス）と `--output-dir` CLI オプションを整備した。
   - `benchmark_v2/figures/` に 3 図（PDF/PNG 計 6 ファイル）を再生成し、PNG 3 枚の描画崩れなしを目視確認済み。
4. **`run_experiment.py` のリポジトリ相対 POSIX パス化・時間分離・モンキーパッチ撤廃（`fc67837`）**:
   - `benchmark_v2/` 配下の全 503 ファイル（JSON/CSV/MD）について、worktree パスおよびドライブレター絶対パスの残存を **0 件** とし、リポジトリ相対 POSIX パスへ統一。
   - `solve_s` / `eval_s` の分離出力とモンキーパッチ `_aligned_area_tol_overlaps_ctx` の撤廃を完了（`tests/test_free_xy_benchmark.py` 回帰テスト追加）。
5. **`paper_free_xy/` の `benchmark_v2` 完全同期と 9 ページ PDF 再ビルド（`39aafc6`）**:
   - `benchmark_v2/figures/*.pdf` 3 点を `paper_free_xy/figures/` へ同期（SHA-256 3/3 完全一致）し、`main.tex` および各節（`sec1_intro.tex`, `sec4_coopt_method.tex`, `sec5_eval.tex`, `sec6_conclusion.tex`）を `benchmark_v2` と C++17 高速化構成へ完全同期。
   - TeX Live 2025 により `paper_free_xy/build/main.pdf`（**9 ページ**, **`355,715 bytes`**）を再ビルドし、LaTeX エラー `0`・警告 `0`・Overfull `0`・BibTeX 警告 `0`、さらに Table 1・Table 2 計 **405 セル 0 mismatch**（全 580 項目チェックも 0 mismatch）を確認。
6. **退避事項 `stash@{0}` の専用ブランチ保全**:
   - 2026-12-09 の根付き木実行結果 4 ファイル（`layered_hypergraph.json`, `results/layers/layered_hypergraph_rooted_tree_{checkpoint,initial,report}.json`）を専用ブランチ `archive/user-rooted-tree-20261209`（`c4a31dc`, `main` 基点）にコミットして保全し、スタッシュを解消した（`git stash list` は空、`main` `bb8b4aa` は非改変）。

---

## 5. 最終独立検証結果と未検証項目

実装担当とは独立した検証担当により、`exp/coopt-25d-v2-01`（HEAD `39aafc6`）に対し全 7 項目の最終 QA を実施し、**すべて PASS** を確認した。

| 検証項目 | 実行コマンド / 対象 | 結果 |
| --- | --- | --- |
| Git・退避ブランチ整合 | `exp/coopt-25d-v2-01` (`39aafc6`), `archive/user-rooted-tree-20261209` (`c4a31dc`), `main` (`bb8b4aa`) | **PASS**（`git stash list` 空、原本・表示用 JSON・`paper/`・`benchmark/`・`main` すべて非改変） |
| 全単体テスト | `.venv\Scripts\python.exe -B -m unittest discover -s tests -v` | **PASS**（**218/218 OK**, `776.051s`, 0 fail / 0 error / 0 skip） |
| Phase 3/4 ゲート監査 | `experiments/visnotes_phase3_gate/run_audit.py --require-full-phase4` | **PASS**（**`overall_decision: GO`**, 5 基準すべて PASS） |
| ビューア検証 | `verify_viewer_logic.mjs` / `technical_audit.mjs` | **PASS**（`PASSED` / **22/22 PASS**） |
| スタディ E2E & 解析 | 未作成ディレクトリ指定の `check_browser.mjs` → `analyze_study.py` | **PASS**（**`BROWSER_CHECK_OK`** / **`Analyzed 1 sessions (1 complete)`**, 6 ファイル生成） |
| `benchmark_v2` 独立監査 | 156 ケース集計・78/78 `native`・全 149 OK（26,677 面）独立 `STRtree`・503 ファイル走査 | **PASS**（違反 0 / invalid 0 / degenerate 0 / pinched 0 / membership mismatch 0 / 絶対・worktree パス 0） |
| `paper_free_xy/` 整合性 | 図版 PDF 3 点 SHA-256・`main.pdf`（9 ページ / `355,715 bytes`）・Table 1/2 405 セル照合 | **PASS**（SHA-256 3/3 一致、**405 セル 0 mismatch**） |

### 未検証項目・非ブロッキング所見

1. **人間被験者による 4 条件読者評価の本実験**: 評価アプリ・設問マニフェスト・統計解析パイプライン・自動 E2E は検証済みだが、実被験者の募集・倫理審査・本計測は未実施である。
2. **`dblp_tpami_2020` の `seed != 0`**: Phase 3 `full`（156 ケース）プロトコルは `dblp_tpami_2020` を `seed=0` のみ対象としているため、複数 seed でのばらつきは未計測である。
3. **`fig_main_comparison` パネル (b) の `T/O` 注記位置（非ブロッキング）**: `benchmark_v2/figures/fig_main_comparison.png` のパネル (b) で `T/O` 注記 4 件が対数 Y 軸下限外の余白に描画されており、最終投稿前の図版微調整候補として記録した。
4. **独立最終 QA 時点での再ビルド省略とリモート運用操作**: 3 DLL ビルドおよび `paper_free_xy/` の LaTeX 再コンパイルは各実装フェーズ（`89776ad` / `fc67837` / `39aafc6`）で実施・検証済みであり、最終 QA では配置済み成果物とハッシュ照合により検証した。また、`exp/coopt-25d-v2-01` のリモート push およびレビュー用 PR 作成は本報告時点では未実施である。

---

## 結論と今後の展望

C++17 ネイティブカーネルの 5 関数拡張（重なり抽出・4 方位投影表・CSR・FI 点包含・DSatur）、`-fno-math-errno` / `fast_exp_neg` / SAT 早期棄却、多段階初期化の高速化、および外側ループキャッシュと `compute_area_tolerance` 単独整合により、`dblp_tpami_2020` における `CoOpt_v2_ModeB` の純ソルバー時間 `solve_s` を v1 の `7.89s` から **`2.65s`**（`B2_published` 比 **4.0×**、`B3_L1_mono` 比 **43.6×**、v1 比 **3.0×**）へ短縮しつつ、品質面でも **`K=14 (-69.6%), B=1,745 (-77.2%), P=123 (-95.2%), 0-sh=2,188 (-89.0%), 4D-FP_core=2,553.0 (-84.9%), FI=1,379 (-89.0%)`** へと大幅に向上させた。全 156 ケース再ベンチマーク `benchmark_v2`（`ok=149 / timeout=7 / failed=0`、全 149 OK / 26,677 面で独立 Shapely `STRtree` 違反 0、78/78 `native`）と残課題 6 件（ビューア省略＋ツールチップ、スタディ自動ディレクトリ作成、図版 raw string・`solve_s`・CLI、相対 POSIX パス化・時間分離・モンキーパッチ撤廃、9 ページ論文 PDF 同期、退避スタッシュの `archive/user-rooted-tree-20261209` 保全）の解消をすべて完了し、最終独立 QA でも全 218 単体テスト OK・Phase 3/4 ゲート `GO`・論文 405 セル 0 mismatch を確認した。

今後の展望としては、第一に構築済みの 4 条件読者評価基盤を用いた実人間被験者実験を実施し、行動指標および NASA-TLX 結果を `paper_free_xy/` 第 5 節へ統合して VisNotes 投稿版を完成させる。第二に、事後評価時間 `eval_s` のさらなる短縮、`dblp_tpami_2020` を含む大規模データセットでの多 seed 安定性確認、および `fig_main_comparison` パネル (b) の `T/O` 注記余白の微調整を行う。第三に、`exp/coopt-25d-v2-01` のリモート push およびプルリクエストを通じたコードレビューへ進める。
