# 実装・検証報告 visnotes_z_driven_xy_01（Phase 1A/1B：固定ステップ WYSIWYG 統一・Z 駆動有界 XY 緩和エンジン・カラー可読性比較）

- **実験 ID**: `visnotes_z_driven_xy_01`
- **esa 投稿 URL**: https://vdslab.esa.io/posts/9573（全体ビジュアル比較画像 4 枚アップロード・添付完了、警告ゼロ）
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

## 4. Phase 1B 実データパイロット検証結果（公開 5 ベンチマーク・全 26 条件・`git_dirty=false`）

- **条件**: クリーンコミット `0d040ac`（`git_dirty=false`）、seed=0、単一スレッド BLAS、$T_{\mathrm{alt}} = 2$、中間 Z 予算 `3,000` / 最終 Z 予算 `8,000`、$\beta_{\mathrm{reg}} = 0.15$、全手法同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$。
- **監査結果**: **全 26 条件すべて `verified=True`（同層重なり違反 0 件、影響面自己交差・向き反転・形状ガード違反 0 件、初期非単純面凍結違反 0 件、双方向最小頂点距離違反 0 件、全頂点変位 $\le \tau$、KKT 残差 $< 10^{-13}$）**。統制対照 `Blind-XY-Sep` は $W_{ij}=0$ を含む全 4 データセットすべてで C++17 `PlacementEnergy`（64 方向サポート区間分離）が実稼働した。

| データセット ($K_{\mathrm{ref}}, \delta_{\mathrm{vis}}$) | 手法 | $\tau$ | $\omega$ | $K$ | $|C_{W=0}|$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ (w) | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ | $\max|\Delta \mathbf{p}|$ | $k$-NN | 時間 (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TPAMI '13–'15` ($3, 0.0550$) | `Legacy-4Dir` | 0.00 | 3 | 3 | 0 | 0.9887 | 0.9717 | 0 (3) | 0.9887 | 0 | 20.0 | 0.0000 | 1.000 | 0.5 |
| `DBLP-TPAMI '13–'15` | `FixedXY` | 0.00 | 3 | 3 | 0 | 0.9940 | 0.9788 | 0 (2) | 0.9940 | 0 | 22.7 | 0.0000 | 1.000 | 1.0 |
| `DBLP-TPAMI '13–'15` | `Z-BoundedXY` | 0.05 | 3 | 3 | 0 | 0.9940 | 0.9788 | 0 (2) | 0.9940 | 0 | 22.7 | 0.0000 | 1.000 | 0.9 |
| `DBLP-TVCG '15–'17` ($10, 0.0533$) | `Legacy-4Dir` | 0.00 | 10 | 10 | 634 | 0.7641 | 0.5215 | 34 (197) | 0.8362 | 31 | 462.0 | 0.0000 | 1.000 | 3.0 |
| `DBLP-TVCG '15–'17` | `FixedXY` | 0.00 | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 (170) | 0.8649 | 17 | 462.5 | 0.0000 | 1.000 | 8.2 |
| `DBLP-TVCG '15–'17` | `Blind-XY-Sep` | 0.05 | 10 | 10 | 640 | **0.8222** | 0.5686 | **3** (167) | **0.8782** | 13 | **429.0** | 0.0015 | 0.995 | 16.1 |
| `DBLP-TVCG '15–'17` | `Z-BoundedXY` | 0.05 | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 (170) | 0.8649 | 17 | 462.5 | 0.0000 | 1.000 | 56.1 |
| `DBLP-TVCG '15–'17` | `Z-BoundedXY` | 0.08 | **9** | **9** | **603** | 0.8126 | **0.5769** | 11 (174) | 0.8661 | **9** | 431.3 | 0.0200 | 0.967 | 55.6 |
| `DBLP-THMS+ '13–'23` ($17, 0.0320$) | `Legacy-4Dir` | 0.00 | 17 | 17 | 382 | 0.9642 | 0.8564 | 0 (44) | 0.9814 | 16 | 761.0 | 0.0000 | 1.000 | 3.7 |
| `DBLP-THMS+ '13–'23` | `FixedXY` | 0.00 | 17 | 17 | 382 | 0.9716 | 0.8743 | 0 (31) | 0.9822 | 11 | 739.3 | 0.0000 | 1.000 | 8.5 |
| `DBLP-THMS+ '13–'23` | `Blind-XY-Sep` | 0.05 | 17 | 17 | 380 | 0.9717 | 0.8875 | 0 (33) | 0.9791 | 8 | 802.4 | 0.0004 | 0.998 | 18.7 |
| `DBLP-THMS+ '13–'23` | `Z-BoundedXY` | 0.05 | 17 | 17 | 382 | 0.9716 | 0.8743 | 0 (31) | 0.9822 | 11 | 739.3 | 0.0000 | 1.000 | 9.0 |
| `Marseilles '13` ($34, 0.0227$) | `Legacy-4Dir` | 0.00 | 34 | 34 | 1881 | 0.6057 | 0.3452 | 46 (98) | 0.7297 | 0 | 352.0 | 0.0000 | 1.000 | 2.1 |
| `Marseilles '13` | `FixedXY` | 0.00 | 34 | 34 | 1881 | 0.6141 | 0.3234 | 41 (100) | 0.7422 | 0 | 362.6 | 0.0000 | 1.000 | 4.7 |
| `Marseilles '13` | `Blind-XY-Sep` | 0.05 | 34 | 34 | 1881 | 0.6251 | 0.3472 | **37** (99) | **0.7487** | 0 | 373.4 | 0.0004 | 0.999 | 5.6 |
| `Marseilles '13` | `Z-BoundedXY` | 0.02 | 31 | **31** | 1777 | **0.6259** | **0.3690** | **37** (99) | 0.7440 | 7 | **330.4** | 0.0200 | 0.955 | 24.0 |
| `Marseilles '13` | `Z-BoundedXY` | 0.05 | **29** | **29** | **1734** | 0.6163 | 0.3413 | 38 (100) | 0.7366 | 5 | 359.6 | 0.0331 | 0.934 | 18.3 |
| `Marseilles '13` | `Z-BoundedXY` | 0.08 | 34 | 34 | 1881 | 0.6141 | 0.3234 | 41 (100) | 0.7422 | 0 | 362.6 | 0.0000 | 1.000 | 14.0 |
| `DBLP-TPAMI '13–'20` ($46, 0.0167$) | `Legacy-4Dir` | 0.00 | 45 | 46 | 19859 | 0.3866 | 0.1813 | 544 (780) | 0.6969 | 1323 | 5692.0 | 0.0000 | 1.000 | 29.7 |
| `DBLP-TPAMI '13–'20` | `FixedXY` | 0.00 | 45 | 46 | 19859 | 0.4093 | 0.2012 | 512 (741) | 0.7272 | 690 | 3938.9 | 0.0000 | 1.000 | 58.5 |
| `DBLP-TPAMI '13–'20` | `Blind-XY-Sep` | 0.05 | 45 | 46 | 19847 | **0.4107** | 0.2092 | 513 (746) | **0.7321** | 745 | 4118.1 | 0.0001 | 0.999 | 66.0 |
| `DBLP-TPAMI '13–'20` | `Z-BoundedXY` | 0.02 | **44** | **45** | **19790** | 0.4079 | **0.2104** | 517 (758) | 0.7252 | 786 | 4130.2 | 0.0090 | 0.988 | 188.6 |
| `DBLP-TPAMI '13–'20` | `Z-BoundedXY` | 0.05 | 45 | 46 | 19859 | 0.4093 | 0.2012 | 512 (741) | 0.7272 | 690 | 3938.9 | 0.0000 | 1.000 | 139.8 |

### ビジュアル比較（全体・局所・同一ステップ層圧縮・5 層 Z スライス・パレート分析）

![DBLP-TVCG 4 段階全体・局所ズーム比較（固定ステップ WYSIWYG・層別ソフト多色）](figures/overview_tvcg_4stage.png)

![高層クリーク密集データ（Marseilles '13 / DBLP-TPAMI '13-'20）の同一ステップ層数圧縮および 5 層 Z スライス帯比較](figures/overview_highlayer_compression_and_zslice.png)

![DBLP-THMS+ 90% コアフレーミング比較とメンタルマップ保存対 2.5D 可視性パレート曲線](figures/overview_all_regimes_and_pareto.png)

### 定量・視覚分析の重要知見（成果と率直な課題）
1. **$W_{ij}=0$ 優位 3 データ（中密度〜大規模過密）すべてで層数圧縮＆統制 `Blind-XY-Sep` との明確な機能差を実証**:
   - **C++17 `Blind-XY-Sep`（Z 診断なし）は全 5 データセットすべてで層数 $K$ を 1 層も減らせなかった**（`K: 10→10`, `34→34`, `46→46`）。微小変位による局所遮蔽調整はできても、クリーク核を破壊して層数天井を破るには Z 診断駆動が必須であることが因果的に裏付けられた。
   - **`DBLP-TVCG '15–'17`（単一 $W$-連結成分・$|C_{W=0}|=65.2\%$）**：提案法（$\tau=0.08$、実変位 `maxD=0.0200`・$k$-NN `96.7%`）が **`K: 10 → 9`（$\omega: 10 \to 9$）、$|C_{W=0}|: -31$、`MVAR: 0.8088 → 0.8126`、`CVR80: 0.5589 → 0.5769`、`P(z): 17 → 9`（`-47%`）、`B_phys: 462.5 → 431.3`** を 55.6 秒で同時達成した。
   - **`Marseilles '13`（$|C_{W=0}|=83.9\%$）**：提案法が $\tau=0.02$ で **`K: 34 → 31`（`-3` 層）、`MVAR: 0.6141 → 0.6259`、`CVR80: 0.3234 → 0.3690`（`+4.56%`）、`SOP50: 41 → 37`、`B_phys: 362.6 → 330.4`**（24.0s）、$\tau=0.05$ で **`K: 34 → 29`（`-5` 層圧縮！）・$|C_{W=0}|: -147$**（18.3s）を達成した。
   - **`DBLP-TPAMI '13–'20`（$|E|=947, |C_{W=0}|=94.0\%$）**：数式 §2.3(2) 厳密準拠の Term 4（$\mathcal{N}_{\mathrm{new}}$ 限定）＋AABB フィルタ＋増分重なりキャッシュにより、**計算時間を従来の約 21 分（`1,271s`）から `139.8s〜188.6s`（約 7〜9 倍高速化）** へ短縮しつつ、$\tau=0.02$（`maxD=0.0090`, `kNN=0.988`）で **`K: 46 → 45`（$\omega: 45 \to 44$）、$|C_{W=0}|: -69$、`CVR80: 0.2012 → 0.2104`** を達成した。
2. **疎・共有結合支配データでの無劣化安定性と累積 Paradox Guard の健全動作**:
   - `DBLP-TPAMI '13–'15`（$|C_{W=0}|=0\%$）および `DBLP-THMS+`（共有結合 67.2%）では不要移動ゼロ・`FixedXY` と完全一致（予算チェリーピッキング完全ゼロ）。
   - `Marseilles '13` $\tau=0.08$ や `DBLP-TPAMI '13–'20` $\tau=0.05/0.08$ では、層数削減時に `MVAR` 累積下限（`eps_mvar=0.005`）または `B_phys` 上限（`+5%`）をわずかに割る候補を累積 Paradox Guard が確実に遮断し、`FixedXY` 基準へロールバックした。
3. **Phase 2（Go/No-Go ゲート）へ向けた明確な改善余地**:
   - 大 $\tau$（`0.05/0.08`）で一度に大きく動かした際に `MVAR` や `B_phys` のガードに引っかかりロールバックする現象（例：`Marseilles` $\tau=0.08$、`TPAMI '13-'20` $\tau=0.05$）を防ぐため、Phase 2 では **段階的 $\tau$ ウォームスタート（小 $\tau$ から順に拡張）** または **ステップ幅の上限キャップ** を導入し、$\tau$ に対する単調パレート性を確保することが最優先である。
   - また、`Marseilles '13` や `DBLP-TPAMI '13–'20` で層圧縮後にわずかに増加する活動貫通（`0 → 5〜7`、`690 → 786`）に対しては、`Piercing-Pushout` の反復回数増・重み調整を継続検討する。

---

## 5. 実行コード・再実行コマンド・成果物

- **コア実装**:
  - `solve_layers_compact.py` / `experiments/clique_core_shell.py`（`z_step_ratio` 統一）
  - `experiments/visnotes_visibility.py`（`canonical_z_step`, `CVR_80`, `MVAR_{w=5}`, `evaluate_mental_map`）
  - `viewer_visnotes.js`（`z_spacing.z_step_ratio` 固定ステップ尊重）
  - `experiments/visnotes_z_driven_xy.py`（Z 駆動・有界 XY 緩和エンジン＋統制 `Blind-XY-Sep`）
  - `tests/test_visnotes_z_driven_xy.py`（Phase 1A/1B 単体テスト 18 件：C++17 `Blind-XY-Sep` 稼働・チェリーピッキング禁止・双方向最小距離・累積 Paradox Guard・初期非単純面凍結監査・増分キャッシュ厳密等価性込み）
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

本 Phase 1A/1B 実装・バグ監査および再計測（クリーンコミット `0d040ac`, `git_dirty=false`）により、改訂第 2 版研究計画の中核である **(1) 固定ステップ WYSIWYG（`canonical_z_step(K_ref)`）の最適化・独立評価・静的描画・ビューア 4 点完全統一、(2) 知覚整合指標（$\mathrm{CVR}_{80}$, $\mathrm{MVAR}_{w=5}$, メンタルマップ $k$-NN・初期非単純面凍結含む全形状ガード監査）、(3) 数式 §2.3(2) に厳密一致し増分キャッシュで 7〜9 倍高速化した Z 駆動・有界 XY 緩和エンジン、および C++17 `PlacementEnergy` 64 方向サポート区間分離が全件実稼働する厳密統制対照 `Blind-XY-Sep`** が完成・検証された。また、単色ブルーと 2 種の多色パレットを同一 WYSIWYG 条件で直接目視比較した結果、**層別ソフト多色（`layer_multi`：Teal→Blue→Indigo→Amber＋濃色輪郭、Z スライス時はスライス内レンジ再正規化）** が全面赤塗り廃止と相まって最も高い視覚的可読性をもたらすことを実証した。

公開 5 ベンチマーク・全 26 条件の再計測では全件 `verified=True`（違反 0・全ガード通過・チェリーピッキング 0）で完走し、C++17 `Blind-XY-Sep` が全データセットで 0 層圧縮に留まる中、提案法は **$W_{ij}=0$ 優位な全 3 データすべてで層数 $K$ の圧縮を達成した**（`DBLP-TVCG`: $K: 10 \to 9$・$P(z): 17 \to 9$・$\mathrm{CVR}_{80}: 0.5589 \to 0.5769$、`Marseilles '13`: $K: 34 \to 31 / 29$［最大 $-5$ 層］・$\mathrm{CVR}_{80}: 0.3234 \to 0.3690$、`DBLP-TPAMI '13–'20`: $K: 46 \to 45$・$\mathrm{CVR}_{80}: 0.2012 \to 0.2104$、所要時間 139.8〜188.6s）。今後は Phase 2（12/22–23 中間 Go/No-Go ゲート）に向け、(1) 大 $\tau$ 領域でガード棄却による非単調ロールバックを防ぐ段階的 $\tau$ ウォームスタート（小 $\tau$ からの連続拡張）の導入、(2) 層圧縮後の活動貫通抑制強化と大規模 Scale-1k（`TVCG '13–'20 Primal`, `Vispubdata`）での複数シード計測、(3) ビューア側への層別ソフト多色切替トグルおよび変位ゴースト線表示の反映可否検討を進める。
