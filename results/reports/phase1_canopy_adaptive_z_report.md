# 実装報告 Phase 1：Canopy-Free 2段見栄え定式・2つの新ヒューリスティック・Adaptive Z ビューア

- esa 報告 URL: https://vdslab.esa.io/posts/9564
- 作業ブランチ: `feat/visnotes-canopy-adaptive-z`

## 1. 目的と位置づけ

PacificVis 2027 VisNotes（2026-12-17 抜本改訂版研究計画 `research_plan_revision.md`、esa 報告 #9563）に向け、実験専用ブランチ `feat/visnotes-canopy-adaptive-z` 上で Phase 1 の全 4 コアコンポーネントを一括実装・独立検証した。

- **C1（見栄え重視 2 段定式化）**:
  - 第 1 段：**Canopy-Free Layering**（ヤコビアン $\sin 35^\circ$ 正規化・全ペア非対称傘被覆率 $\Omega_{\mathrm{asym}}$ の 2 軸 180° 反射畳み込みおよび C++17 CSR 差分評価 `SearchInputV4`）
  - 第 2 段：**総高さ固定の強凸 Water-Filling Adaptive Z-Spacing**（総高さ $H_{\mathrm{total}} = K - 1$ 固定、ボックス制約 $[\Delta_{\min}, \Delta_{\max}]$、KKT 条件＋1 次元二分探索による厳密大域最適化）
- **C2（2 つの新ヒューリスティック）**:
  - 構築軸：**Clique-Core & Shell Layering**（最大クリーク核 $Q^*$ の面積降順ピラミッド初期化＋核内順列局所改善［ペアワイズ swap・窓幅 $w \le 8$ の 2-opt］＋$C \cup W$ 同心殻 BFS 展開＋自由辺精密化）
  - 探索軸：**Visual-Defect-Driven Guided SA**（`Canopy-Flip` / `Hub-Squeeze` / `Piercing-Escape` の 3 障害駆動オペレータを確率 $p_{\mathrm{def}}$ で既存 4 近傍とハイブリッド実行）
- **C3（独立評価器 ＆ Adaptive Z 対応 WebGL 1-hop ビューア）**:
  - 複数上層面の厳密幾何和集合（Shapely `unary_union`）に基づく独立可視性指標（$\mathrm{MVAR}$, $\mathrm{MVAR}_{\mathrm{worst}}$, 面積重み付き $\mathrm{MVAR}$, $\mathrm{SOP}_{50}$, $B_{\mathrm{phys}}$, 同層重なり違反数）
  - `viewer_visnotes.html` / `viewer_visnotes.js` の後方互換 `layer_heights` / `z_spacing` 対応および Uniform / Adaptive 切替・2 画面比較 UI

---

## 2. 変更・新規作成ファイルとブランチ状態

- 作業ブランチ: `feat/visnotes-canopy-adaptive-z`（`main` から新規作成）
- 原本データ・既存表示用 JSON・過去実験結果への変更: **0 件**（`git status -s --branch` にて最終監査済み）

| 種別 | パス | 概要 |
| --- | --- | --- |
| 新規 | `experiments/visnotes_visibility.py` | 独立幾何和集合可視性評価器（`evaluate_visibility` 等）および第 2 段強凸 Water-Filling ソルバー（`solve_water_filling`, `solve_adaptive_z_spacing`, `compute_kkt_residual`, `build_z_spacing_payload`, `attach_z_spacing_to_layout`） |
| 新規 | `experiments/clique_core_shell.py` | 構築軸ヒューリスティック「Clique-Core & Shell Layering」（`clique_core_shell_layering`, `extract_clique_core`, `build_concentric_shells`, `JVisEvaluator`, `build_canopy_table`, 外部テーブル注入アダプタ `coerce_canopy_table`） |
| 変更 | `native/compact_search.h`, `native/compact_search.cpp` | `simple_poly_overlap_area` / `compute_oblique_area_table` エクスポート、`SearchInputV4` / `SearchOutputV4` / `compact_search_v4`（$\Omega_{\mathrm{asym}}$ CSR 差分評価＋Visual-Defect-Driven Guided SA 3 オペレータ＋min-heap ホットスポット周期更新）、既存 `V1`/`V2`/`V3` ABI 完全維持 |
| 変更 | `solve_layers_compact.py` | `NativeSearchV4`, `build_canopy_tables`, Python 版 Guided SA、`--canopy-*` / `--guided-*` / `--initial-layers` CLI・API、非対称目的時の無条件 `align_layers_z()` 反転抑止、`Objective.__new__(Objective)` 旧呼び出し元向けクラスデフォルト属性互換 |
| 変更 | `viewer_visnotes.html`, `viewer_visnotes.js` | オプショナル `layer_heights` / `z_spacing` 安全読み込みと等間隔フォールバック、`heightToZ()` の適応高さ補間・クランプ＋Accordion 連続合成、Z 軸目盛り・拡大ギャップ強調・Focus ブラケット追従、Uniform/Adaptive 切替・単一ファイル 2 画面比較・URL クエリ・日英 I18N 対応（外部 CDN ゼロ維持） |
| 新規 | `tests/test_visnotes_visibility.py` | Phase 1A 単体テスト（11 件） |
| 新規 | `tests/test_clique_core_shell.py` | Phase 1C-Construct 単体テスト（8 件） |
| 新規 | `tests/test_canopy_solver.py` | Phase 1B + 1C-Search 単体テスト（10 件） |
| 新規 | `tests/test_viewer_adaptive_z.py` | WebGL ビューア Adaptive Z 静的・Node.js ランタイム検証テスト（9 件） |

---

## 3. ビルドおよび単体テスト検証結果

### 3.1 C++17 ネイティブ DLL ビルド
- 実行コマンド:
  `g++ -O3 -DNDEBUG -std=c++17 -Wall -Wextra -shared -static-libstdc++ -static-libgcc native/compact_search.cpp -o native/build/compact_search.dll`
- 結果: **警告 0・エラー 0** で正常生成（`native/build/` は `.gitignore` 対象）。

### 3.2 新規単体テスト（計 38 / 38 PASS）

| テストモジュール | 結果 | 主な検証内容 |
| --- | --- | --- |
| `tests.test_visnotes_visibility` | **11 / 11 PASS**（7.33s） | ヤコビアン $\sin 35^\circ$ 完全隠蔽 $=1.0$、Union 重複非二重計上、閉形式／Newton KKT 残差（$K=50$ 含む全ケース $< 10^{-12}$）・総高さ $K-1$ 厳密一致・摂動大域最適性、境界 $K \le 2$、$B_{\mathrm{phys}} = \sum_k T_k \Delta h_k$ 線形恒等式、§4.4 JSON スキーマ非破壊、DBLP-TVCG 既存解検証 |
| `tests.test_clique_core_shell` | **8 / 8 PASS**（27.97s） | 2 軸 180° 対称性・4 方位直接計算一致、外部テーブル注入一致、三角形（exact vs witness＆ピラミッド秩序）、核内 swap/2-opt による $J_{\mathrm{vis}}$ 改善、全差分＆テレスコーピング和一致（`inclusive`/`strict` × $\eta \in \{0,1\}$）、非連結＋自由辺、$q^*=25,30$ での DSATUR 比改善・違反 0 |
| `tests.test_canopy_solver` | **10 / 10 PASS** | 独立 4 方位直接計算 vs ネイティブ `compute_oblique_area_table` / `compact_search_v4` 一致（誤差 $<10^{-9}$）、共有ペア非対称性＆$\kappa<0.05$ 枝刈り、3 Guided SA オペレータ個別無効化＆貫通 0 フォールバック、非対称 Z 反転抑止、外部 `initial_layers`＆CLI、`V2`/`V3` ABI 互換、`Objective.__new__(Objective)` 互換、`clique_core_shell` 相互運用 |
| `tests.test_viewer_adaptive_z` | **9 / 9 PASS**（1.78s） | HTML 重複 ID 検査、JS→HTML DOM ID 参照整合、外部 CDN ゼロ維持、既存機能マーカー保持、字句括弧バランス、`node --check` 構文検証、Node.js ランタイムでのレガシー／不正配列フォールバック・補間・クランプ・Accordion 連続合成・2 画面切替 |

### 3.3 既存テスト全体監査（回帰 0 件）
- `python -B -m unittest discover -s tests -v`（286 件）および修正後 5 モジュール再検証（`test_canopy_solver`, `test_coopt_v3_integrator`, `test_free_xy_coopt_v2`, `test_visnotes_ab_comparison`, `test_free_xy_benchmark` 計 36 件、新規 1 件追加で延べ 287 件）を実施。
- 初回実行時に `coopt_v2.py` の `Objective.__new__(Objective)` パスに起因する `AttributeError`（14 件）を独立検証で検出し、`Objective` クラスデフォルト属性追加と互換テスト追加で全 14 件を解消（再検証 **36 / 36 PASS**）。
- 最終結果: **286 / 287 PASS（今回の変更起因の回帰 0 件）**。唯一の未通過 1 件は本変更と無関係な既存非公開データテスト `test_visnotes_revision_data.test_masuta_cleaning_rules_anchors_and_determinism`（`cleaned_masuta.json` 再生成ハッシュ差分、`results/` および `masuta` 関連ファイル非変更を確認済み）。

---

## 4. 4 コンポーネント横断 E2E 統合検証（公開データ `DBLP-TVCG (2015–2017)` パイロット）

### 4.1 実験条件
- 入力データ: 公開ベンチマーク `DBLP-TVCG (2015–2017)`（$|V|=1,008, |E|=429, |C|=973, \omega=10$；比較参照解 `results/experiments/visnotes_final_bench_01/cases/dblp_tvcg/proj35_4dir_w05/seed-0/layout.json`）
- 提案法設定（未較正の既定初期重み）: `alpha=0.25, gamma=0.25, canopy_weight=1.0, canopy_mu=0.5, canopy_eta=0.0, guided_prob=0.50, max_iterations=5000, seed=0`, ネイティブ C++17 バックエンド（`native/build/compact_search.dll`）、第 2 段 Water-Filling 既定（`delta_min=0.45, delta_max=2.25, beta_pil=0.25, beta_reg=0.0, w=(0.5, 0.3, 0.2)`）
- 実行パイプライン: ネイティブ `compute_oblique_area_table` → `clique_core_shell_layering`（`coerce_canopy_table` 注入）→ ネイティブ `compact_search_v4`（Guided SA）→ `solve_adaptive_z_spacing` ＋ 独立 Union `evaluate_visibility` → `attach_z_spacing_to_layout` JSON を Node.js 上の `viewer_visnotes.js` で実ロード・`heightToZ()` 計算。

### 4.2 整合性・速度・構築/探索結果
- **ネイティブ Canopy テーブル構築**: 8,545 ペア / **1.41s**
- **Clique-Core & Shell Layering**: $q^* = K = 10$（下界一致）、核内順列改善 `40.52 → 16.07`（$-60.3\%$）、初期 $J_{\mathrm{vis}}$: DSATUR `966.99` → Clique-Core & Shell `689.74`（**$-28.7\%$**）、所要 **0.80s**、`core-solver` `Objective` との評価差 `jvis_parity_diff = 0.0`
- **Native V4 Guided SA（5,000 反復）**: 所要 **0.71s**、`final_j_vis = 571.68`、C++/Python 評価差 `cpp_python_diff = 0.0`、`z_inverted = False`、全 3 オペレータ稼働確認（`Canopy-Flip`: 808 試行 / 41 受理、`Hub-Squeeze`: 872 / 153、`Piercing-Escape`: 814 / 61）
- **第 2 段 Water-Filling ＆ ビューア連携**: 解法時間 **1.81ms**、`kkt_max_residual = 1.78e-15`、`total_height = 9.000000000000002`、`viewer_visnotes.js` Node 実ロード確認 `viewer_ok = True`（`hasAdaptiveHeights = True`, `isNonUniformHeights = True`, `Δh ∈ [0.459, 1.324]`, `zTopAdaptive = 0.9` で等間隔と総高さ完全一致）

### 4.3 独立 Union 可視性比較（$K = 10$・総高さ $H_{\mathrm{total}} = 9.0$ 同一・違反すべて $0$）

| 手法 | $K$ | $\mathrm{MVAR}$ ($\uparrow$) | $\mathrm{MVAR}_{\mathrm{worst}}$ ($\uparrow$) | $\mathrm{SOP}_{50}$ ($\downarrow$) | $B_{\mathrm{phys}}$ ($\downarrow$) | 貫通 $P(z)$ ($\downarrow$) | 同層違反 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Legacy-4Dir`（既存 Uniform） | 10 | 0.69347 | 0.68846 | 100 | 381.00 | 10 | 0 |
| `Legacy-4Dir` + Adaptive Z（既定） | 10 | 0.69399 | 0.68489 | 97 | 422.93 | 10 | 0 |
| `Proposed-Stage1`（Canopy-Free + CCS + Guided SA, Uniform） | 10 | **0.72913** (+0.03566) | **0.71899** (+0.03053) | 83 (-17) | 401.00 | 19 | 0 |
| `Proposed-Full`（+ Adaptive Z 既定） | 10 | 0.72637 (+0.03290) | 0.71438 (+0.02592) | **82** (-18) | 443.68 | 19 | 0 |

※ 既定未較正重みでは、`Proposed-Stage1` の段階で `Legacy-4Dir` 比 $\mathrm{MVAR}$ $+3.57\%$・$\mathrm{SOP}_{50}$ $-17$ 面の顕著な改善を確認した一方、第 2 段 Adaptive Z（既定 `beta_pil=0.25, beta_reg=0.0`）を適用すると $\mathrm{SOP}_{50}$ はさらに 1 面減るものの $\mathrm{MVAR}$ が微減（$-0.00276$）・$B_{\mathrm{phys}}$ が $+42.68$ 増加した。また `gamma=0.25` では既存 `Legacy-4Dir`（`gamma=0.5` 等）に比べ $P(z)=19$ となったため、Phase 2 に向けた重み較正が必要である。

---

## 5. 確認済み項目と未検証項目

- **確認済み**:
  - 4 コンポーネントすべての仕様整合（`research_plan_revision.md` §2–§4）、C++17 DLL 警告 0 ビルド、新規テスト 38/38 PASS、既存テスト回帰 0 件（286/287 PASS）。
  - 公開データ `DBLP-TVCG` 上での 4 モジュール横断 E2E 実行・数値整合（`jvis_parity_diff=0.0`, `cpp_python_diff=0.0`, `kkt_max_residual=1.78e-15`）・Node.js ビューア実ロード確認。
  - 専用ブランチ `feat/visnotes-canopy-adaptive-z` 上で原本データ・既存表示用 JSON・過去実験結果が一切未変更であること。
- **未検証（次フェーズ予定）**:
  - ローカル HTTP サーバー経由の実ブラウザ上での WebGL 描画・UI 操作・2 画面比較の目視確認。
  - 代表 3 データ（`DBLP-TVCG`, `Marseilles`, `DBLP-TPAMI '13–'20`）および公開 6 ベンチマーク全体での $(\gamma, \mu, \eta, \lambda, p_{\mathrm{def}}, w_{\mathrm{occ}}, w_{\mathrm{pierce}}, w_{\mathrm{dens}}, \beta_{\mathrm{pil}}, \beta_{\mathrm{reg}})$ 感度較正、2×2 アブレーション（構築軸 × 探索軸）、5 seed 本計測。
  - 本ブランチの `git commit` / `git push` / PR 作成。

---

## 結論と今後の展望

Phase 1 では、PacificVis 2027 VisNotes 改訂計画（2026-12-17 版）の中核となる **① 独立 Union 可視性評価器 ＆ 強凸 Water-Filling Adaptive Z-Spacing**、**② C++17 `compute_oblique_area_table` / `SearchInputV4` ＆ Visual-Defect-Driven Guided SA**、**③ 核内順列改善付き Clique-Core & Shell Layering**、**④ 後方互換 Adaptive Z 対応 WebGL 1-hop ビューア** の全 4 コンポーネントを専用ブランチ `feat/visnotes-canopy-adaptive-z` 上で実装完了し、C++17 警告 0 ビルド・新規単体テスト 38/38 PASS・既存回帰 0 件・4 モジュール横断 E2E 整合を実証した。公開データ `DBLP-TVCG` の初期パイロット（未較正既定重み・5,000 反復）でも、同層重なり違反 0・総高さ同一のまま `Legacy-4Dir` 比で $\mathrm{MVAR}$ $+3.57\%$・$\mathrm{SOP}_{50}$ $-17\text{--}18$ 面改善、さらに Clique-Core & Shell により DSATUR 比初期 $J_{\mathrm{vis}}$ $-28.7\%$（核内局所改善 $-60.3\%$）という有望な初期挙動を確認できた。

今後は、まず代表 3 データ（`DBLP-TVCG`, `Marseilles`, `DBLP-TPAMI '13–'20`）で第 1 段重み $(\gamma, \mu, \eta, \lambda)$・Guided SA 確率 $p_{\mathrm{def}}$・第 2 段 Water-Filling 正則化 $(\beta_{\mathrm{pil}}, \beta_{\mathrm{reg}})$ の感度較正を行い、Adaptive Z 適用時の $B_{\mathrm{phys}}$ 増加や $\mathrm{MVAR}$ 副作用を抑えつつ可視性をさらに引き上げる条件を特定する。続いて 2×2 構築×探索アブレーションと公開 6 ベンチマークのパイロット計測、実ブラウザ上での WebGL 視覚確認を経て、12/23 中間検証ゲートの判定および esa 中間実験報告へ進める。
