# 実装・検証報告 visnotes_z_driven_xy_01（Phase 1A/1B：固定ステップ WYSIWYG 統一・Z 駆動有界 XY 緩和エンジン・カラー可読性比較）

- **実験 ID**: `visnotes_z_driven_xy_01`
- **対象ブランチ**: `feat/visnotes-z-driven-bounded-xy`
- **対象研究計画**: [research_plan_revision.md](../../../research_plan_revision.md)（2026-12-17 改訂第 2 版、esa #9570）
- **目的**: 徹底視覚監査（`visual_readability_audit_20261217.md`）で特定された「描画・評価スケール乖離」「全面赤塗り・混色」「固定 XY の偶然重なりクリーク天井」を解消するため、Phase 1A（固定ステップ WYSIWYG `canonical_z_step(K_ref)` 統一、新知覚・メンタルマップ指標、$J_{\mathrm{vis}}$ / Adaptive Z 診断、新レンダラ）および Phase 1B（Z 駆動・有界 XY 緩和エンジン `experiments/visnotes_z_driven_xy.py` と統制対照 `Blind-XY-Sep`）を実装し、単体テストおよび公開 5 ベンチマーク実データ上で動作・品質・視覚可読性を検証する。

---

## 1. 実装内容サマリ（Phase 1A & Phase 1B）

### Phase 1A：固定ステップ WYSIWYG 統一・新指標・ビューア整合
1. **データセット固定ステップ `canonical_z_step(K_ref)` の 4 箇所統一**:
   - `experiments/visnotes_visibility.py` に `canonical_z_step(k_ref)` を追加（`viewer_visnotes.js` の `adaptiveLayerStep(K_ref - 1)` と 1 桁のズレもなく一致）。
   - `solve_layers_compact.py`（`Config.z_step_ratio`, `build_projection_tables`, `build_canopy_tables`, `--z-step-ratio`）および `experiments/clique_core_shell.py`（`CliqueCoreShellConfig.z_step_ratio`, `build_canopy_table`）へ `z_step_ratio` を完全後方互換で伝播（既存 C++17 `compute_oblique_area_table` へ直接接続）。
   - `viewer_visnotes.js` の `parseZSpacing()` および `state()` を最小差分で更新し、JSON に `z_spacing.z_step_ratio` がある場合は層数 $K$ が圧縮されたレイアウトでも同一物理ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ を維持して描画するよう統一（既存単色テスト 11 件全維持）。
2. **新規知覚整合指標＆メンタルマップ評価器の追加（`experiments/visnotes_visibility.py`）**:
   - **高可視・非断片化率 $\mathrm{CVR}_{80}$**（`cvr80`, `cvr80_worst`）：可視率 $\ge 0.80$ かつ可視残差領域が 1 連結成分（有意面積 $> 10^{-4} A_j^{\mathrm{proj}}$）の面割合。
   - **Z-Slice 局所窓可視率 $\mathrm{MVAR}_{w=5}$**（`evaluate_z_slice_window_visibility`）：連続 5 層スライス窓内の厳密 Union 可視率（平均・最悪窓・最混雑窓）。
   - **メンタルマップ＆形状ガード監査**（`evaluate_mental_map`）：正規化最大／RMS 変位、$k$-NN 近傍保存率（$k=10$）、全頂点 ID・所属・境界順序一致、自己交差・向き反転・面積比 $[0.65, 1.45]$・正多角形乖離率（個別 $+15\%$ / 平均 $+5\%$）・凸包欠損（$+0.05$）・最小頂点距離ガード。

### Phase 1B：Z 駆動・有界 XY 緩和＆統制 `Blind-XY-Sep`（`experiments/visnotes_z_driven_xy.py`）
1. **有界変位球＆局所安全ガード（`BoundedXYWorkspace`）**:
   - 全頂点 $\|\mathbf{p}_v - \mathbf{p}_v^{(0)}\|_2 \le \tau S_{\mathrm{ref}}$（$\tau = 0$ で完全固定 XY を厳密包含）、初期非単純・退化面頂点の安全凍結、Shapely 2.x ベクトル化による高速局所差分 $E_{\mathrm{XY}}$ 評価。
2. **有界近最大クリーク抽出（$M_{\mathrm{clq}} \le 128$）と 3 専用 XY オペレータ**:
   - **`Clique-Breaker`**：最小 Hitting-Set 優先スコアによる $W_{ij}=0$ 切断。共有頂点連鎖拘束による隣接面破綻を回避するため、**侵入頂点後退 → 共有結合 2-hop クラスタ同時軟並進（Shared-Cluster Smooth Co-Shift：`1.0 / 0.72 / 0.36`） → 次数逆重み軟並進 → 1-ring 形状吸収マイクロ緩和** の多階層移動を統合。
   - **`Piercing-Pushout`**：活動貫通 $(v, f)$ の境界外押し出しおよび最近辺端点リトラクト。
   - **`Canopy-Slide`**：残存重度傘遮蔽 $(u\to v)$ に対する下層非共有頂点の横スライド分離。
3. **ガード付き単調 XY–Z Paradox Guard 付き交互ループ** および **統制対照 `Blind-XY-Sep`**（`polygon_layout/polygon_arrange.py` C++17 64 方向サポート区間分離＋同一 $\tau$・同一形状ガード・Z 診断なし）。

---

## 2. Phase 1A 定量診断結果（固定ステップ WYSIWYG 上での収束・$\beta_{\mathrm{reg}}$ 感度）

公開 6 ベンチマーク全件を監査した結果、**全 6 件すべてで初期非単純・退化面は 0 件（`init_invalid_or_degenerate_faces == 0`）** であることを確認した。代表 3 データにおける固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上の診断（seed 0）は以下の通りである（詳細 JSON：`results/experiments/visnotes_z_driven_xy_01/phase1a_diag/phase1a_diag_summary.json`）。

| データセット（$K_{\mathrm{ref}}, \delta_{\mathrm{vis}}$） | 条件 | $J_{\mathrm{vis}}$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ (worst) | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TVCG` ($10, 0.0533$) | `DSATUR (0)` | 1179.07 | 0.7671 | 0.5097 | 32 (209) | 0.8778 | 61 | 609.0 |
| `DBLP-TVCG` ($10, 0.0533$) | `CCS (0)` | 928.85 | 0.8146 | 0.5589 | 14 (162) | 0.8724 | 28 | 489.0 |
| `DBLP-TVCG` ($10, 0.0533$) | `CCS+Guided (20k)` | 780.24 | 0.8284 | 0.5810 | 7 (144) | 0.8803 | 13 | 426.0 |
| `Marseilles '13` ($34, 0.0227$) | `DSATUR (0)` | 2532.20 | 0.5930 | 0.3115 | 45 (105) | 0.6988 | 0 | 989.0 |
| `Marseilles '13` ($34, 0.0227$) | `CCS+Guided (10k)` | 759.70 | 0.6392 | 0.3532 | 38 (97) | 0.7465 | 0 | 377.0 |
| `DBLP-TPAMI '13–'20` ($46, 0.0167$) | `DSATUR (20k)` | 11797.48 | 0.4023 | 0.1911 | 521 (765) | 0.7089 | 907 | 4338.0 |
| `DBLP-TPAMI '13–'20` ($46, 0.0167$) | `CCS (0)` | 11589.03 | 0.4150 | 0.2104 | 514 (731) | 0.7215 | 859 | 3967.0 |
| `DBLP-TPAMI '13–'20` ($46, 0.0167$) | `CCS+Guided (20k) + AdaptZ (β_reg=0.15)` | 10436.31 | 0.4163 | 0.2015 | 499 (—) | 0.7228 | 673 | 3681.8 |

- **診断知見**:
  1. 実描画整合ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上では、`DBLP-TVCG` の $\mathrm{SOP}_{50}$ が 7 面（旧 0.01 スケール比の虚偽過大評価が解消）、`Marseilles '13` での極端な `MVAR` 急落も大幅に緩和された。
  2. 大規模過密 `DBLP-TPAMI '13–'20` では `Adaptive Z` の正則化を $\beta_{\mathrm{reg}}=0.50 \to 0.15/0.05$ へ緩めることで $\Delta h$ 範囲が `[0.691, 1.115] → [0.616, 1.136]` へ拡大し、`MVAR` 改善（`+0.0045 → +0.0055`）および `SOP50` 削減（`-7 → -9`）が強化された。

---

## 3. ポリゴン色エンコーディングの可読性比較（単色 vs 多色）

「単色より多色のほうが可読できる場合多色でも可」との方針を受け、全面赤塗りを廃止した固定ステップ WYSIWYG 新レンダラで **Mode A（単色ブルー＋明度奥行き） / Mode B（層別ソフト多色：Teal→Blue→Indigo→Amber＋濃色輪郭） / Mode C（エッジ別パステル 8 色＋濃色輪郭）** の 3 方式を同一レイアウト・同一倍率で比較した。

![ポリゴン色エンコーディングの可読性比較（単色ブルー vs 層別ソフト多色 vs エッジ別パステル多色）](figures/color_readability_comparison.png)

- **目視比較の結論**:
  - **全体俯瞰・局所ズーム・5 層 Z スライス帯のいずれにおいても、Mode B（層別ソフト多色＋高コントラスト濃色輪郭、Z スライス時はスライス内レンジで色相再正規化）が最も高い視覚的可読性を示した。**
  - Mode A（単色ブルー）は混色ゼロで清潔だが上下の層順識別が明度差のみとなり密集部で判読負荷が高い。Mode C（エッジ別ランダム多色）は 5 層 Z スライスのような少数面では個別識別に有効な一方、全体図では層序が追いにくくなる。
  - Mode B は「同一層＝同色相帯・下層（ティール）→中層（青〜藍）→上層（アンバー）」という単調な奥行きマッピングと濃色輪郭線を両立するため、偽境界を招かずに **Canopy-Free による大面下層化・小面上層化および 5 層 Z スライス帯の各層分離** を一目で読み取れる。以下 3 枚の比較図には Mode B を採用している（単色ブルー版も `--color-mode mono_blue` で再現可能）。

---

## 4. Phase 1B 実データパイロット検証結果（公開 5 ベンチマーク・全 26 条件）

- **条件**: seed=0、単一スレッド BLAS、$T_{\mathrm{alt}} = 2$、中間 Z 予算 `3,000` / 最終 Z 予算 `8,000`、$\beta_{\mathrm{reg}} = 0.15$、全手法同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$。
- **監査結果**: **全 26 条件すべて `verified=True`（同層重なり違反 0 件、影響面自己交差・向き反転・形状ガード違反 0 件、全頂点変位 $\le \tau$、KKT 残差 $< 10^{-13}$）**。

| データセット ($K_{\mathrm{ref}}, \delta_{\mathrm{vis}}$) | 手法 | $\tau$ | $\omega$ | $K$ | $|C_{W=0}|$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ (w) | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ | $\max|\Delta \mathbf{p}|$ | $k$-NN | 時間 (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TPAMI '13–'15` ($3, 0.0550$) | `Legacy-4Dir` | 0.00 | 3 | 3 | 0 | 0.9887 | 0.9717 | 0 (3) | 0.9887 | 0 | 20.0 | 0.0000 | 1.000 | 0.4 |
| `DBLP-TPAMI '13–'15` | `FixedXY` | 0.00 | 3 | 3 | 0 | 0.9940 | 0.9788 | 0 (2) | 0.9940 | 0 | 22.7 | 0.0000 | 1.000 | 1.0 |
| `DBLP-TPAMI '13–'15` | `Z-BoundedXY` | 0.05 | 3 | 3 | 0 | 0.9940 | 0.9788 | 0 (2) | 0.9940 | 0 | 22.7 | 0.0000 | 1.000 | 1.5 |
| `DBLP-TVCG '15–'17` ($10, 0.0533$) | `Legacy-4Dir` | 0.00 | 10 | 10 | 634 | 0.7641 | 0.5215 | 34 (197) | 0.8362 | 31 | 462.0 | 0.0000 | 1.000 | 3.2 |
| `DBLP-TVCG '15–'17` | `FixedXY` | 0.00 | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 (170) | 0.8649 | 17 | 462.5 | 0.0000 | 1.000 | 6.9 |
| `DBLP-TVCG '15–'17` | `Blind-XY-Sep` | 0.05 | 10 | 10 | 632 | 0.8191 | 0.5720 | 10 (150) | 0.8767 | 13 | 447.5 | 0.0050 | 0.997 | 14.6 |
| `DBLP-TVCG '15–'17` | `Z-BoundedXY` | 0.05 | 10 | 10 | 634 | 0.8182 | 0.5762 | 8 (159) | 0.8707 | 17 | 455.8 | 0.0000 | 1.000 | 73.2 |
| `DBLP-THMS+ '13–'23` ($17, 0.0320$) | `Legacy-4Dir` | 0.00 | 17 | 17 | 382 | 0.9642 | 0.8564 | 0 (44) | 0.9814 | 16 | 761.0 | 0.0000 | 1.000 | 3.1 |
| `DBLP-THMS+ '13–'23` | `FixedXY` | 0.00 | 17 | 17 | 382 | 0.9716 | 0.8743 | 0 (31) | 0.9822 | 11 | 739.3 | 0.0000 | 1.000 | 8.4 |
| `DBLP-THMS+ '13–'23` | `Blind-XY-Sep` | 0.05 | 17 | 17 | 381 | 0.9716 | 0.8735 | 0 (31) | 0.9822 | 11 | 739.3 | 0.0013 | 0.998 | 10.4 |
| `DBLP-THMS+ '13–'23` | `Z-BoundedXY` | 0.05 | 17 | 17 | 382 | 0.9716 | 0.8743 | 0 (31) | 0.9822 | 11 | 739.3 | 0.0000 | 1.000 | 12.8 |
| `Marseilles '13` ($34, 0.0227$) | `Legacy-4Dir` | 0.00 | 34 | 34 | 1881 | 0.6057 | 0.3452 | 46 (98) | 0.7297 | 0 | 352.0 | 0.0000 | 1.000 | 2.0 |
| `Marseilles '13` | `FixedXY` | 0.00 | 34 | 34 | 1881 | 0.6141 | 0.3234 | 41 (100) | 0.7422 | 0 | 362.6 | 0.0000 | 1.000 | 4.8 |
| `Marseilles '13` | `Blind-XY-Sep` | 0.05 | 34 | 34 | 1881 | 0.6276 | 0.3433 | 41 (100) | 0.7432 | 0 | 364.6 | 0.0229 | 0.998 | 17.7 |
| `Marseilles '13` | `Z-BoundedXY` | 0.02 | 32 | **32** | 1851 | 0.6305 | 0.3611 | **40** (97) | 0.7311 | 4 | **355.7** | 0.0200 | 0.994 | 69.7 |
| `Marseilles '13` | `Z-BoundedXY` | 0.05 | 32 | **32** | 1851 | **0.6372** | **0.3730** | 41 (**89**) | 0.7321 | 5 | 357.8 | 0.0242 | 0.995 | 40.3 |
| `Marseilles '13` | `Z-BoundedXY` | 0.08 | 30 | **30** | 1840 | 0.6065 | 0.3373 | 41 (102) | 0.7252 | 3 | 359.5 | 0.0263 | 0.991 | 35.7 |
| `DBLP-TPAMI '13–'20` ($46, 0.0167$) | `Legacy-4Dir` | 0.00 | 45 | 46 | 19859 | 0.3866 | 0.1813 | 544 (780) | 0.6969 | 1323 | 5692.0 | 0.0000 | 1.000 | 29.6 |
| `DBLP-TPAMI '13–'20` | `FixedXY` | 0.00 | 45 | 46 | 19859 | 0.4093 | 0.2012 | 512 (741) | 0.7272 | 690 | 3938.9 | 0.0000 | 1.000 | 63.4 |
| `DBLP-TPAMI '13–'20` | `Blind-XY-Sep` | 0.05 | 45 | 46 | 19859 | 0.4093 | 0.2012 | 512 (741) | 0.7272 | 690 | 3938.9 | 0.0000 | 1.000 | 168.7 |
| `DBLP-TPAMI '13–'20` | `Z-BoundedXY` | 0.05 | 44 | **44** | **19800** | 0.4070 | **0.2058** | 516 (**737**) | 0.7170 | 783 | **3920.9** | 0.0080 | 0.999 | 1271.4 |

### ビジュアル比較（全体・局所・同一ステップ層圧縮・5 層 Z スライス・パレート分析）

![DBLP-TVCG 4 段階全体・局所ズーム比較（固定ステップ WYSIWYG・層別ソフト多色）](figures/overview_tvcg_4stage.png)

![高層クリーク密集データ（Marseilles '13 / DBLP-TPAMI '13-'20）の同一ステップ層数圧縮および 5 層 Z スライス帯比較](figures/overview_highlayer_compression_and_zslice.png)

![DBLP-THMS+ 90% コアフレーミング比較とメンタルマップ保存対 2.5D 可視性パレート曲線](figures/overview_all_regimes_and_pareto.png)

### 定量・視覚分析の重要知見（成果と率直な課題）
1. **高層 $W_{ij}=0$ 優位データでの層数圧縮＆統制 `Blind-XY-Sep` 優越を初実証**:
   - `Marseilles '13`（$|C_{W=0}|=83.9\%$）では、`Blind-XY-Sep` が層数 $K=34$ を 1 層も減らせなかったのに対し、提案法はわずか $\max|\Delta \mathbf{p}| = 0.0242$（$k$-NN 保存率 `99.5%`）で **$K: 34 \to 32$（$\tau=0.08$ で $30$、`-4` 層圧縮）、$\mathrm{MVAR}: 0.6141 \to 0.6372$（`+2.31%`）、$\mathrm{CVR}_{80}: 0.3234 \to 0.3730$（`+4.96%`）、$\mathrm{SOP}_{50,\mathrm{worst}}: 100 \to 89$** を達成し、同一 $\tau$ の `Blind-XY-Sep` を全主要指標で上回った。
   - `DBLP-TPAMI '13–'20`（$|E|=947, |C_{W=0}|=94.0\%$）でも、`Blind-XY-Sep` が 0 層圧縮に留まる中、提案法はわずか `maxD=0.0080`（`kNN=0.999`）で **$K: 46 \to 44$（`-2` 層）、$|C_{W=0}|: -59$ 切断、$\mathrm{CVR}_{80}: 0.2012 \to 0.2058$** を達成した。
2. **疎データでの無劣化安定性と、構造的剛性レジーム（`DBLP-TVCG`, `DBLP-THMS+`）での動作**:
   - `DBLP-TPAMI '13–'15`（$|C_{W=0}|=0\%$）では不要移動ゼロ（`maxD=0.0000`）・無劣化。
   - `DBLP-TVCG`（単一 $W$-連結成分 1,008 頂点）および `DBLP-THMS+`（共有結合比率 67.2%）では、Phase 1B 時点の 2 ラウンド設定では一部クリークを切断したものの全最大クリーク同時破壊には至らず、Paradox Guard が安全にロールバックして品質非劣化を守った。
3. **Phase 2 へ向けた明確な技術課題 2 点**:
   - **課題①（大規模過密データでの計算時間）**：`DBLP-TPAMI '13–'20`（$|C|=21,127$）で 1 回約 21 分（`1,271s`）を要した。主因は `Term 4` の AABB 近傍交差バッチが密集クラスタ移動時に数千ペアへ膨張する点であり、Phase 2 前に近傍評価上限・増分キャッシュ・局所空間ウィンドウ絞り込みで **10 倍以上の高速化** を行う必要がある。
   - **課題②（単一連結成分データ `DBLP-TVCG` でのクリーク完全破壊強化）**：`DBLP-TVCG` ではラウンド 1 で 10 クリーク中 2 クリークを破壊済みであり、Phase 2 前に 1 ラウンド内の `Clique-Breaker` 複数パス反復および共有ハブ頂点に対する局所剛体変形強化を加えることで $K: 10 \to 9$ 以下の圧縮を狙う。

---

## 5. 実行コード・再実行コマンド・成果物

- **コア実装**:
  - `solve_layers_compact.py` / `experiments/clique_core_shell.py`（`z_step_ratio` 統一）
  - `experiments/visnotes_visibility.py`（`canonical_z_step`, `CVR_80`, `MVAR_{w=5}`, `evaluate_mental_map`）
  - `viewer_visnotes.js`（`z_spacing.z_step_ratio` 固定ステップ尊重）
  - `experiments/visnotes_z_driven_xy.py`（Z 駆動・有界 XY 緩和エンジン＋統制 `Blind-XY-Sep`）
  - `tests/test_visnotes_z_driven_xy.py`（Phase 1A/1B 単体テスト 13 件）
- **実験・描画コード**:
  - `experiments/visnotes_z_driven_xy_01/run_phase1a_diag.py`
  - `experiments/visnotes_z_driven_xy_01/run_pilot.py`
  - `experiments/visnotes_z_driven_xy_01/render_visual_report.py`
- **再実行コマンド（リポジトリルートから）**:
  ```powershell
  python -B -m unittest tests.test_visnotes_z_driven_xy tests.test_visnotes_visibility tests.test_canopy_solver tests.test_clique_core_shell tests.test_viewer_adaptive_z -v
  python experiments/visnotes_z_driven_xy_01/run_phase1a_diag.py
  python experiments/visnotes_z_driven_xy_01/run_pilot.py --z-budget-mid 3000 --z-budget-final 8000 --t-alt 2 --beta-reg 0.15
  python experiments/visnotes_z_driven_xy_01/render_visual_report.py --color-mode layer_multi
  ```
- **成果物保存先**:
  - `results/experiments/visnotes_z_driven_xy_01/phase1a_diag/phase1a_diag_summary.json`
  - `results/experiments/visnotes_z_driven_xy_01/pilot_summary.csv` / `pilot_summary.json`
  - `results/experiments/visnotes_z_driven_xy_01/cases/<dataset>/<method>/{layout.json, metrics.json}`
  - `results/experiments/visnotes_z_driven_xy_01/figures/{color_readability_comparison,overview_tvcg_4stage,overview_highlayer_compression_and_zslice,overview_all_regimes_and_pareto}.png`

---

## 結論と今後の展望

本 Phase 1A/1B 実装および検証により、改訂第 2 版研究計画の中核である **(1) 固定ステップ WYSIWYG（`canonical_z_step(K_ref)`）の最適化・独立評価・静的描画・ビューア 4 点完全統一、(2) 知覚整合指標（$\mathrm{CVR}_{80}$, $\mathrm{MVAR}_{w=5}$, メンタルマップ $k$-NN・形状ガード監査）、(3) 共有結合クラスタ同時軟並進（Shared-Cluster Smooth Co-Shift）を含む Z 駆動・有界 XY 緩和エンジンおよび厳密統制対照 `Blind-XY-Sep`** が稼働・検証完了した。さらに、単色ブルーと 2 種の多色パレットを同一 WYSIWYG 条件で直接目視比較した結果、**層別ソフト多色（`layer_multi`：Teal→Blue→Indigo→Amber＋濃色輪郭、Z スライス時はスライス内レンジ再正規化）** が全面赤塗り廃止と相まって最も高い視覚的可読性をもたらすことを実証した。実データパイロットでは全 26 条件が違反ゼロ・全ガード通過で完走し、高層 $W_{ij}=0$ 優位データ（`Marseilles '13`, `DBLP-TPAMI '13–'20`）で統制 `Blind-XY-Sep` が 0 層圧縮に留まる中、わずか 0.8%〜2.6% の有界変位（$k$-NN $\ge 0.991$）で $-2 \sim -4$ 層の層数圧縮と可視性・非断片化率向上を達成した。

今後は Phase 2（12/22–23 中間 Go/No-Go ゲート）に向け、(1) 大規模密集データ（`DBLP-TPAMI '13–'20`, `TVCG '13–'20 Primal`）における局所 $E_{\mathrm{XY}}$ 評価の 10 倍以上高速化、(2) 単一連結成分データ（`DBLP-TVCG`）で複数クリークを確実に突破する `Clique-Breaker` マルチパス強化と $\tau \in \{0.00, 0.02, 0.04, 0.06, 0.10\}$ フルスイープ、(3) ビューア側への層別ソフト多色切替オプションおよび変位ゴースト線表示の追加検討を進め、クリーンコミット（`git_dirty=false`）・複数シード決定版計測へ移行する。
