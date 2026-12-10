# 実験報告 `coopt_v3_01`：面積公平・トポロジ対応 2.5D ノード配置共最適化（`Co-Opt v3`）と 9 データ統一評価

- **esa 投稿 URL**: https://vdslab.esa.io/posts/9452（`vdslab` / `ゼミ/大学院/dan`）

## 1. 概要・関連 esa 記事

本報告は、研究計画書 [#9450](https://vdslab.esa.io/posts/9450)（研究計画見直し原文 [#9193](https://vdslab.esa.io/posts/9193) に準拠）、統一 A/B 比較実験報告 [#9451](https://vdslab.esa.io/posts/9451)（`visnotes_ab_comparison_01`）、および前回 `Co-Opt v2` 実験報告 [#9447](https://vdslab.esa.io/posts/9447) からの連続研究として実施した **Stage 2 実験 `coopt_v3_01`**（統合ブランチ `exp/coopt-v3-scale-fair-01`、基点コミット `6572167`）の完了報告である。

前回の統一 A/B 比較（[#9451](https://vdslab.esa.io/posts/9451)）では、R3（極密集入力）において素朴な 2D 再配置対照 `B0_sfdp_4dir` が層数・投影誤交差を大きく削減する一方、面積比の事後検算により **`B0_sfdp_4dir` 自身がポリゴン面積を最大 1/8 へ過縮小する「豆粒縮小チート」** を起こしている疑いが浮上した（[#9450](https://vdslab.esa.io/posts/9450)）。そこで本実験では、以下の 2 フェーズを一貫して実施・検証した。

- **Stage 2 Phase 1（`scale_fair_audit`）**: 相似不変な面積公平性指標（`Fill`, `MedRatio`, 最小視認面積違反数 `Viol`）と等面積復元ベースライン **`B0_fair`** を導入し、全 9 データセットで縮小チートの寄与と既存 `B2_coopt_mode_b` の縮小／膨張課題を定量実証した。
- **Stage 2 Phase 2（`Co-Opt v3` 統合・`benchmark_v3`・4 アブレーション・独立 QA）**: C++17 ABI v2 面積公平カーネル（`E_area_log`, `E_area_barrier`, 対称 `scale_fair_mode=1` `E_scale`）、適応的 R1 ゲート＋Core-Aware Packing 多段階初期化（`multilevel_init_v2`）、Layer-Aware 2.5D Stress Majorization を統合した **`CoOpt_v3_ScaleFair`** を構築し、9 データセット統一比較（54 ケース）＋4 アブレーション（16 ケース）＋3D ビューア比較＋最終独立 QA を完走した。

---

## 2. 全体ビジュアル（3D ビューア比較・定量比較図・アブレーション図）

### 2.1 3D 全体比較（`dblp_tpami_2020` & `masuta_from_csv`［匿名化］：`B0_fair` vs `CoOpt_v3_ScaleFair`）

![3D 全体比較（dblp_tpami_2020 および匿名化 masuta_from_csv：B0_fair vs CoOpt_v3_ScaleFair）](https://img.esa.io/uploads/production/attachments/8704/2026/12/11/164589/c3b1b731-1912-4368-9997-51338a32f38c.png)

- 同一カメラ視点・2× DPR・`masuta_from_csv` 匿名化（`?anonymize=1`）で撮影した `B0_fair`（面積公平化後の `sfdp`＋C1 4-Dir Z-SA）と `CoOpt_v3_ScaleFair` の 2×2 全体俯瞰比較。両データとも `Viol == 0` を厳守した状態で、`dblp_tpami_2020` では層数・高層積み上がりが劇的に扁平化し、`masuta_from_csv` でも外れ枝膨張（`Out.Exp: 2.89 -> 2.50`）と層数（`K: 38 -> 35`）が改善している。

### 2.2 `dblp_tpami_2020` 拡大 3D 比較（`B0_fair` vs `CoOpt_v3_ScaleFair`）

![dblp_tpami_2020 拡大 3D 比較（B0_fair vs CoOpt_v3_ScaleFair：K 22->12, P 481->69, Viol 0->0）](https://img.esa.io/uploads/production/attachments/8704/2026/12/11/164589/2e0a7a2a-e41b-4bbc-ae5d-9fb45e5ef90f.png)

- 面積公平水準（`Viol = 0`）を揃えた直接対比において、`CoOpt_v3_ScaleFair` は `B0_fair` 比で **`K: 22 -> 12 (-45.5%)`**、**`B: 2,409 -> 1,423 (-40.9%)`**、**`P(z): 481 -> 69 (-85.7%)`**、**`0-Sh: 7,697 -> 1,960 (-74.5%)`**、**`FP4_core: 7,249.5 -> 2,310.2 (-68.1%)`**、**`FI: 7,978 -> 1,035 (-87.0%)`** を `solve_s = 7.88s`（`B0_fair` `31.26s` の約 4 倍高速）で達成した。

### 2.3 9 データセット統一比較＆面積公平性 4 パネル

![9 データセット統一比較および面積公平性 4 パネル比較図](https://img.esa.io/uploads/production/attachments/8704/2026/12/11/164589/78f0b547-2c04-4741-b7f0-fc9558225f47.png)

- 9 データセット・6 手法にわたる層数 `K`・共有 0 重なり `0-Sh`・4 方位投影誤交差 `FP4_core`・充填率 `Fill` および視認面積下限違反数 `Viol` の統一比較。`B0_sfdp_4dir` と `B2_coopt_mode_b` の違反多発（`TPAMI20` で `V=226 / 218`）および `B2` の過膨張（`cleaned_masuta_separated` `Fill=5.38`）を `CoOpt_v3_ScaleFair` が全 9/9 データで **`Viol = 0`** かつバランス良い `Fill` レンジへ収束させている。

### 2.4 4 アブレーション比較図

![Co-Opt v3 4 アブレーション比較図（v3_no_r1_gate, v3_no_area_energy, v3_no_multilevel_v2, v3_no_stress）](https://img.esa.io/uploads/production/attachments/8704/2026/12/11/164589/49520760-bdd5-4ab1-a1ce-15cf26680e1c.png)

- 代表 4 データ（R1 `dblp_tpami`、R3 `marseille_fixed`・`dblp_tpami_2020`、R4 `masuta_from_csv`）に対する各構成要素除去の影響。R1 ゲート除去による `dblp_tpami` の 3.4× 膨張・3D 劣化、面積エネルギー除去による `dblp_tpami_2020` の `Viol: 0 -> 241` 再発、`multilevel_init_v2` 除去による R3 全面劣化が確認できる。

---

## 3. Stage 2 Phase 1 監査結果（`B0_sfdp_4dir` の縮小チート実証）

### 3.1 面積公平性評価規約と `B0_fair` ベースライン

座標の一様拡大縮小・並進に対して不変な面積公平性評価規約を `experiments/coopt_v3_01/scale_fair_metrics.py` に定義し、全 9 データセット × 5 条件（`seed=0`、計 45 ケース）を監査した。

- **充填密度（`Fill`）**: $\mathrm{Fill} = \sum_e A_e / A_{\mathrm{bbox}}$
- **正規化中央値面積比（`MedR`）**: 参照入力（`A1_fixed_l0`）の $\mathrm{med}(A_e / D^2)$ に対する比率（$D$ はバウンディングボックス対角長）
- **最小視認面積違反数（`Viol`）**: 閾値 $\tau_{\mathrm{vis}} = \max(10^{-5},\ 0.25 \cdot \mathrm{p10}_{\mathrm{ref}}(A_e / D^2))$ を下回るポリゴン面数
- **外れ枝膨張比（`Out.Exp`）**: $\mathrm{xy\_span} / \mathrm{core\_span}_{q5\text{–}q95}$
- **`B0_fair` ベースライン**: `B0_sfdp_4dir` の 2D 配置に対し、非自己交差・所属 100% 保存を維持したまま各面の視認面積を `Viol == 0` 水準へ復元し、同一の統一 C1 4-Dir C++ Z-SA（`20,000 iters`）で層割り当てを再最適化した面積公平対照群。

### 3.2 9 データセット監査結果（`A1` vs `B0_sfdp_4dir` vs `B0_fair` vs `B2_coopt_mode_b`）

全 45/45 ケースで独立 Shapely `STRtree` 同層重なり違反 **0 件**・不正面 **0 件**・所属 100% 保存、および全 9 件の `B0_fair` で `z_iterations == 20,000`・`Viol == 0` を確認した（`cleaned_masuta_separated` の `A1`/`B1`/`B2` は `benchmark_v2` の `B2_published`/`B3_L1_mono`/`CoOpt_v2_ModeB`、`B0` は `B1_sfdp_greedy` XY＋統一 C1 4-Dir Z-SA）。

| Tier | Dataset | `A1_fixed_l0` (Fill / K / B / FP4) | `B0_sfdp_4dir` (MedR / Viol / K / B / FP4 / 0-Sh) | **`B0_fair`** (MedR / Viol / K / B / FP4 / 0-Sh) | `B2_coopt_mode_b` (MedR / Viol / K / B / FP4 / 0-Sh) |
| --- | --- | --- | --- | --- | --- |
| R1 | `dblp_tpami` | 0.129 / 3 / 20 / 0.2 | 0.62x / 2 / 3 / 26 / 0.8 / 1 | **1.00x / 0** / 3 / 26 / 1.0 / 1 | 1.64x / 0 / 4 / 55 / 7.2 / 1 |
| R1 | `dblp_tor_2020` | 0.124 / 3 / 57 / 2.0 | 0.52x / 5 / 3 / 76 / 3.2 / 2 | **0.97x / 0** / 3 / 80 / 4.8 / 4 | 1.89x / 1 / 5 / 114 / 12.2 / 4 |
| R2 | `dblp_tvcg` | 0.532 / 10 / 404 / 633.8 | 0.66x / 8 / 8 / 389 / 572.5 / 629 | **1.51x / 0** / 10 / 416 / 718.0 / 782 | 0.80x / 10 / 8 / 381 / 577.5 / 507 |
| R2 | `organ_urologic_from_csv` | 1.137 / 10 / 157 / 50.8 | 0.58x / 0 / 6 / 115 / 17.0 / 19 | **0.81x / 0** / 6 / 116 / 20.8 / 22 | 1.01x / 0 / 7 / 123 / 14.5 / 14 |
| R2 | `organ_gynecologic_from_csv` | 1.221 / 13 / 276 / 47.0 | 0.89x / 1 / 10 / 233 / 20.5 / 26 | **1.11x / 0** / 10 / 219 / 24.8 / 27 | 1.82x / 0 / 10 / 218 / 11.5 / 11 |
| **R3** | **`marseille_fixed`** | 0.756 / 34 / 338 / 659.0 | **0.12x / 10** / 6 / 92 / 18.5 / 19 | **0.74x / 0** / **8 / 114 / 285.2 / 328** | **0.32x / 0** / 7 / 106 / 22.2 / 19 |
| **R3** | **`dblp_tpami_2020`** | 2.162 / 46 / 4728 / 14888.0 | **0.13x / 226** / 15 / 1209 / 2088.2 / 2107 | **1.37x / 0** / **22 / 2409 / 7249.5 / 7697** | **0.17x / 218** / 13 / 1413 / 2043.5 / 1635 |
| R4 | `masuta_from_csv` | 0.207 / 38 / 4729 / 1615.5 | 1.00x / 8 / 38 / 4728 / 1616.0 / 1894 | **4.35x / 0** / 38 / 4721 / 1631.8 / 1894 | 0.86x / 7 / 38 / 4708 / 1617.5 / 1846 |
| R4-clean | `cleaned_masuta_separated` | 0.840 / 40 / 9142 / 2090.2 | **0.25x / 17** / 38 / 4703 / 1613.8 / 1887 | **1.44x / 0** / 38 / 4656 / 1615.2 / 1900 | **5.19x / 0** / 37 / 5467 / 1770.5 / 1859 |

### 3.3 Phase 1 の主要発見

1. **`B0_sfdp_4dir` の豆粒縮小チートを定量実証**:
   - **`marseille_fixed`**: `B0_sfdp_4dir` は参照比 **`0.12x` / `Viol=10`** まで過縮小していた。面積を公平復元した `B0_fair`（`0.74x` / `Viol=0`）では **`0-Sh: 19 -> 328 (+1626%)`**、**`FP4_core: 18.5 -> 285.2 (+1442%)`**、`K: 6 -> 8`、`B: 92 -> 114`、`P: 0 -> 1`、`FI: 14 -> 135` へ急激に悪化した。
   - **`dblp_tpami_2020`**: `B0_sfdp_4dir` は **`0.13x` / `Viol=226`**（全 815 面中 27.7% が視認下限未満）だった。`B0_fair`（`1.37x` / `Viol=0`）へ復元すると **`K: 15 -> 22 (+47%)`**、**`B: 1,209 -> 2,409 (+99%)`**、**`P: 81 -> 481 (+494%)`**、**`0-Sh: 2,107 -> 7,697 (+265%)`**、**`FP4_core: 2,088.2 -> 7,249.5 (+247%)`**、`FI: 1,506 -> 7,978` と全面的に悪化した。
   - **`dblp_tvcg`**: 面積公平化後の `B0_fair`（`K=10, B=416, FP4=718.0`）は、入力保持緩和 `B1_l05_l1`（`K=9, B=359, FP4=594.5`）に全面敗北した。
2. **既存 `B2_coopt_mode_b` の縮小／膨張バイアスも確認**:
   - `dblp_tpami_2020` で **`0.17x / Viol=218`** の過縮小（`marseille_fixed` も `0.32x`）、逆に `cleaned_masuta_separated` で **`5.19x / Fill=5.38`** の過膨張、R1 2 データで `1.64x / 1.89x` の不要膨張を抱えており、面積公平エネルギーと適応初期化の導入が不可欠であることを立証した。

---

## 4. `Co-Opt v3` アーキテクチャ

Stage 2 Phase 1 の診断を踏まえ、以下の 3 柱を単一の交互最適化パイプライン（`experiments/coopt_v3_01/coopt_v3.py`）へ統合した。

### 4.1 柱 1：C++17 ABI v2 面積公平カーネル（`native/coopt_25d_kernel.{h,cpp}`, `native/coopt_25d.py`）

- **ABI v2 互換設計**: ABI バージョンを `2` へ更新（旧 v1 DLL の誤ロード防止・`auto_build=True` 自動再ビルド対応）。新規パラメータはすべてデフォルト無効（`0.0 / 0`）で、既存 `coopt_v2` と完全な後方互換性を維持した。
- **対称対数面積保存 `E_area_log`＋最小視認面積片側バリア `E_area_barrier`**:
  - 滑らかな絶対面積 $A_e = \sqrt{S_e^2 + 10^{-22}}$ と $\partial S_e / \partial (x_u, y_u)$ を用いた厳密解析勾配により、CCW/CW 両向き整合と共線ゼロ面積近傍の有限性を保証。
  - サブリニア目標面積ヘルパー `compute_sublinear_area_targets(..., beta=0.30)` と `scale_fair_metrics` の視認下限 $\tau_{\mathrm{vis}}$ を連動させ、小面の豆粒化抑止と巨大面（最大 75 頂点）の面積爆発抑止を両立。
  - `optimize_xy` の対角前処理へ `w_area_log` / `w_area_barrier` の Gauss-Newton 曲率推定を条件付き追加。
- **対称 `scale_fair_mode = 1` `E_scale`**:
  - 従来 `E_scale` の非対称ペナルティ（拡大 `2.4`：縮小 `1.2`）および固定 `kRLimit = 0.78` 内向き引力を無効化し、対称 RMS 維持（`1.5 : 1.5`, $\pm\log 1.18$ デッドバンド）＋相似不変な滑らか充填率レンジ保存（$\phi = \sum A_e / (12\sqrt{v_x v_y})$）へ置換。
- **有限差分勾配検証（中央差分 `eps=1e-6`、要件 `< 1e-5`）**:
  - `E_area_log`（明示目標 / 自動目標）: 最大相対誤差 **`2.97e-9`** / **`2.92e-9`**（CCW/CW 反転で 12 桁一致）
  - `E_area_barrier`（`area_barrier_frac=0.25`）: 最大相対誤差 **`5.47e-10`**
  - `E_scale`（`scale_fair_mode=1`、RMS 拡大 1.6× / 縮小 1/1.6×）: 最大相対誤差 **`1.89e-8`** / **`1.02e-8`**（拡大・縮小エネルギー完全一致 `0.347676`）
  - `E_scale`（`fill_target_lo` / `fill_target_hi` 違反、座標 3 倍一様スケール不変）: 最大相対誤差 **`7.34e-9`** / **`8.38e-9`**
  - **全 v3 項＋既存項統合**: 最大相対誤差 **`5.29e-8`**（**`< 5.3e-8`**）
- **縮小圧力下回帰テスト（`w_sep=20, w_coh=3.5, w_scale=10, mu=0`）**:
  - 従来 v2：`min(area/init) = 0.052`, `rms/rms_ref = 0.718`（豆粒崩壊）→ **v3 scale-fair：`min(area/init) = 0.982`, `rms/rms_ref = 0.963`, `invalid=0`**。

### 4.2 柱 2：適応的 R1 ゲート＋Core-Aware 多段階初期化（`multilevel_init_v2.py`）

- **適応的 R1 初期化ゲート（`diagnose_regime_and_gate`）**: 入力の `ov0`・`ov0_ratio`・`DSatur K / omega_topo` 比から R1（疎・準平面）を自動判定し、`skip_keep_input` で入力 XY を完全保持（from-scratch 膨張劣化を根絶）。
- **Core-Aware Packing & 面積予算 RMS**: 従来の `target_span=core_span` 絶対圧縮を廃止し、全面目標面積合計と期待充填密度（`fill ∈ [0.8, 1.8]` 目標）に基づく空間予算を確保した上で、高ハブ密コアのデコンジェストと外れ枝のコンパクト周辺パッキング（`Out.Exp <= 3.0x`）を実施。
- **サブリニア目標半径 $r_e^* = r_0 (k_e / 3)^{0.30}$**: 大次数面（$k_e \ge 20$、最大 75 頂点）の XY–Z パラドックス膨張を防ぎつつ小面の最小視認半径を保護。
- **共有構造 4 区分ペア扱い**:
  1. `0-shared`: 実効半径・BBox 反発＋巨大面内部からの小面押し出し
  2. 低次数ハブ（$\deg_f \le 6$）の `1–2 shared`: ベクトル化角度下限ヒンジ展開・2 共有折り返し展開
  3. 高次数ハブ（$\deg_f > 6$）の `1–2 shared`: 無理な針状展開を避け Z 層分離へ委譲
  4. `≥3 shared`: 位相的強制重なりとして Z 層分離へ委譲

### 4.3 柱 3：Layer-Aware 2.5D Stress Majorization & 統合交互ループ（`stress_majorization_25d.py`, `coopt_v3.py`）

- **Layer-Aware 2.5D Stress Majorization**: Gansner et al. (GD 2004) の重み付き Laplacian Stress Majorization を拡張 2 部グラフ（頂点＋面重心）へ持ち上げ、`scipy.sparse.linalg.spsolve` で完全ベクトル化実装。暫定層割り当て `layers` に基づき、同層・近傍層（$|z_a - z_b| \le 1$）の BBox 交差・包摂 `0-shared` ペアへ片側（hinge）大域分離＋包摂ブースト（`enclosure_boost=3.4`）を適用。反復後に `safe_starrize` 修復・面積下限・`fill` 膨張ガード・`eta` バックトラック（非改善時ロールバック）を実施。
- **交互最適化＋統一 Z-SA＋独立検証**:
  1. `diagnose_regime_and_gate`＋`multilevel_init_v2`（R1 は `skip_keep_input`＋極小面のみ局所救済）
  2. 外側交互サイクル：Layer-Aware 2.5D Stress Majorization（大域脱出）→ C++17 Scale-Fair L-BFGS（局所精密化）→ C1 4-Dir C++ Z-SA
  3. 最終 Z 層割り当て：全手法共通の **C1 4-Dir C++ `compact_search` Z-SA（`20,000 iters`, `search_time_budget=60.0s`, `budget_mode="search"`）**
  4. 必須の独立 Shapely `STRtree` 全件検証（`same_layer_overlap_violations == 0`, `invalid/degenerate/pinched == 0`, 所属多重集合 100% 一致）

---

## 5. 9 データ統一比較（`benchmark_v3`）と 4 アブレーション

### 5.1 実験条件（入力・比較手法・seed・予算・環境）

- **対象データセット（9 種・4 レジーム＋R4-clean）**:

| Tier | Dataset | 頂点数 $V$ | 辺数 $E$ | 面数 $F$ ($\ge 3$) | 入力 SHA-256（先頭 12 桁） | 入力パス（リポジトリ相対） |
| --- | --- | ---: | ---: | ---: | --- | --- |
| R1 | `dblp_tpami` | 314 | 126 | 106 | `54b13b28b6dd` | `experiments/visnotes_revision_01/data/dblp_tpami.json` |
| R1 | `dblp_tor_2020` | 527 | 232 | 174 | `e6ca831a5294` | `experiments/visnotes_revision_01/data/dblp_tor_2020.json` |
| R2 | `dblp_tvcg` | 1,008 | 429 | 361 | `01ae9296276f` | `experiments/visnotes_revision_01/data/dblp_tvcg.json` |
| R2 | `organ_urologic_from_csv` | 57 | 31 | 31 | `72fc96d9b675` | `results/experiments/visnotes_ab_comparison_01/data/organ_urologic_from_csv.json` |
| R2 | `organ_gynecologic_from_csv` | 57 | 41 | 41 | `7a550ccfba0e` | `results/experiments/visnotes_ab_comparison_01/data/organ_gynecologic_from_csv.json` |
| R3 | `marseille_fixed` | 137 | 126 | 126 | `cd241230e59a` | `experiments/visnotes_revision_01/data/marseille_fixed.json` |
| R3 | `dblp_tpami_2020` | 2,054 | 947 | 815 | `9b4a28bcd600` | `experiments/visnotes_revision_01/data/dblp_tpami_2020.json` |
| R4 | `masuta_from_csv` | 454 | 375 | 159 | `5346679a95f3` | `results/experiments/visnotes_ab_comparison_01/data/masuta_from_csv.json` |
| R4-clean | `cleaned_masuta_separated` | 454 | 375 | 159 | `619cb195bf7c` | `experiments/visnotes_revision_01/data/cleaned_masuta_separated.json` |

- **比較手法（主比較 6 手法＝54 ケース）**: `A1_fixed_l0`, `B1_l05_l1`, `B0_sfdp_4dir`, `B0_fair`, `B2_coopt_mode_b`, **`CoOpt_v3_ScaleFair`**。
- **アブレーション（4 データ × 4 変種＝16 ケース）**: `v3_no_stress`, `v3_no_area_energy`, `v3_no_multilevel_v2`, `v3_no_r1_gate`（対象：`dblp_tpami`, `marseille_fixed`, `dblp_tpami_2020`, `masuta_from_csv`）。
- **Seed・予算・計測環境**: `seed = 0` 統一、最終 Z-SA `20,000 iters`（`search_time_budget = 60.0s`）、`solve_s`（純最適化時間）と `eval_s`（独立検証・評価時間）を分離計測。Python `3.11.5`, NumPy `2.4.6`, Shapely `2.1.2`、単スレッド BLAS 固定（`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`）、ABI v2 ネイティブ DLL 3 種（`compact_search.dll`, `xy_repair_kernel.dll`, `coopt_25d_kernel.dll`）。総実行時間 `291.42s`。

### 5.2 `B0_fair` vs `CoOpt_v3_ScaleFair` 直接対比（面積公平 `Viol == 0` 統一条件）

全 9/9 データセットで `CoOpt_v3_ScaleFair` は **`Viol == 0`**・`same_layer_violations == 0`・`invalid/degenerate/pinched == 0`・`z_iters == 20,000`・所属 100% 一致を達成し、**`0-Sh`・`FP4_core`・`FI` の 3 指標すべてで `B0_fair` に対し 9/9 全勝**した。

| Tier | Dataset | `B0_fair` (Viol / Fill / K / B / P / 0-Sh / FP4 / FI / `solve_s`) | **`CoOpt_v3_ScaleFair`** (Viol / Fill / OutE / K / B / P / 0-Sh / FP4 / FI / `solve_s` / `eval_s`) | Δ0-Sh | ΔFP4 |
| --- | --- | --- | --- | ---: | ---: |
| R1 | `dblp_tpami` | 0 / 0.09 / 3 / 26 / 0 / 1 / 1.0 / 5 / 1.70s | **0 / 0.08 / 1.15 / 3 / 20 / 0 / 0 / 0.0 / 4 / 0.26s / 0.56s** | **-100.0%** | **-100.0%** |
| R1 | `dblp_tor_2020` | 0 / 0.11 / 3 / 80 / 0 / 4 / 4.8 / 31 / 3.04s | **0 / 0.08 / 1.16 / 3 / 57 / 0 / 0 / 1.0 / 9 / 0.35s / 1.62s** | **-100.0%** | **-78.9%** |
| R2 | `dblp_tvcg` | 0 / 0.94 / 10 / 416 / 26 / 782 / 718.0 / 772 / 8.29s | **0 / 0.56 / 1.38 / 10 / 469 / 2 / 378 / 490.0 / 112 / 6.50s / 3.89s** | **-51.7%** | **-31.8%** |
| R2 | `organ_urologic_from_csv` | 0 / 1.01 / 6 / 116 / 8 / 22 / 20.8 / 29 / 2.24s | **0 / 1.05 / 1.32 / 8 / 115 / 3 / 9 / 8.5 / 24 / 0.83s / 0.43s** | **-59.1%** | **-59.0%** |
| R2 | `organ_gynecologic_from_csv` | 0 / 0.81 / 10 / 219 / 15 / 27 / 24.8 / 42 / 0.78s | **0 / 1.43 / 1.28 / 10 / 212 / 1 / 6 / 7.5 / 7 / 1.12s / 0.59s** | **-77.8%** | **-69.7%** |
| **R3** | **`marseille_fixed`** | 0 / 0.84 / 8 / 114 / 1 / 328 / 285.2 / 135 / 2.60s | **0 / 0.31 / 1.19 / 7 / 102 / 0 / 15 / 17.5 / 3 / 1.55s / 0.86s** | **-95.4%** | **-93.9%** |
| **R3** | **`dblp_tpami_2020`** | 0 / 3.06 / 22 / 2409 / 481 / 7697 / 7249.5 / 7978 / 31.26s | **0 / 0.69 / 1.38 / 12 / 1423 / 69 / 1960 / 2310.2 / 1035 / 7.88s / 12.25s** | **-74.5%** | **-68.1%** |
| R4 | `masuta_from_csv` | 0 / 0.98 / 38 / 4721 / 1001 / 1894 / 1631.8 / 2834 / 13.54s | **0 / 1.50 / 2.50 / 35 / 4944 / 1069 / 1704 / 1601.5 / 2588 / 17.19s / 10.08s** | **-10.0%** | **-1.9%** |
| R4-clean | `cleaned_masuta_separated` | 0 / 1.30 / 38 / 4656 / 1012 / 1900 / 1615.2 / 2863 / 13.37s | **0 / 1.78 / 2.04 / 36 / 4662 / 1109 / 1729 / 1531.8 / 2803 / 17.04s / 10.08s** | **-9.0%** | **-5.2%** |

### 5.3 全 9 データセット × 6 手法 統一比較表（`benchmark_v3`）

| Tier | Dataset | Method | Fill | MedR | Viol | Out.Exp | K | B | P(z) | 0-Sh | FP4_core | Reg | FI | kNN10 | solve_s | eval_s |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| R1 | `dblp_tpami` | `A1_fixed_l0` | 0.129 | 1.00x | 1 | 1.16 | 3 | 20 | 0 | 0 | 0.2 | 1.28 | 4 | 0.885 | - | - |
| R1 | `dblp_tpami` | `B1_l05_l1` | 0.104 | 0.89x | 1 | 1.14 | 3 | 17 | 0 | 0 | 0.2 | 1.19 | 0 | 0.868 | - | - |
| R1 | `dblp_tpami` | `B0_sfdp_4dir` | 0.060 | 0.62x | 2 | 1.21 | 3 | 26 | 0 | 1 | 0.8 | 1.88 | 3 | 0.774 | - | - |
| R1 | `dblp_tpami` | `B0_fair` | 0.090 | 1.00x | 0 | 1.21 | 3 | 26 | 0 | 1 | 1.0 | 1.36 | 5 | 0.737 | 1.70 | - |
| R1 | `dblp_tpami` | `B2_coopt_mode_b` | 0.175 | 1.64x | 0 | 1.24 | 4 | 55 | 0 | 1 | 7.2 | 1.09 | 1 | 0.612 | - | - |
| R1 | `dblp_tpami` | **`CoOpt_v3_ScaleFair`** | 0.077 | 0.64x | 0 | 1.15 | 3 | 20 | 0 | 0 | 0.0 | 1.59 | 4 | 0.995 | 0.26 | 0.56 |
| R1 | `dblp_tor_2020` | `A1_fixed_l0` | 0.124 | 1.00x | 3 | 1.17 | 3 | 57 | 0 | 0 | 2.0 | 1.49 | 8 | 0.882 | - | - |
| R1 | `dblp_tor_2020` | `B1_l05_l1` | 0.098 | 0.77x | 3 | 1.16 | 3 | 52 | 0 | 0 | 2.0 | 1.16 | 0 | 0.847 | - | - |
| R1 | `dblp_tor_2020` | `B0_sfdp_4dir` | 0.064 | 0.52x | 5 | 1.20 | 3 | 76 | 0 | 2 | 3.2 | 2.53 | 13 | 0.725 | - | - |
| R1 | `dblp_tor_2020` | `B0_fair` | 0.112 | 0.97x | 0 | 1.15 | 3 | 80 | 0 | 4 | 4.8 | 1.39 | 31 | 0.632 | 3.04 | - |
| R1 | `dblp_tor_2020` | `B2_coopt_mode_b` | 0.209 | 1.89x | 1 | 1.19 | 5 | 114 | 0 | 4 | 12.2 | 1.10 | 6 | 0.549 | - | - |
| R1 | `dblp_tor_2020` | **`CoOpt_v3_ScaleFair`** | 0.076 | 0.64x | 0 | 1.16 | 3 | 57 | 0 | 0 | 1.0 | 1.64 | 9 | 0.995 | 0.35 | 1.62 |
| R2 | `dblp_tvcg` | `A1_fixed_l0` | 0.532 | 1.00x | 6 | 1.49 | 10 | 404 | 18 | 634 | 633.8 | 2.57 | 647 | 0.950 | - | - |
| R2 | `dblp_tvcg` | `B1_l05_l1` | 0.610 | 1.30x | 10 | 1.44 | 9 | 359 | 5 | 483 | 594.5 | 1.93 | 162 | 0.715 | - | - |
| R2 | `dblp_tvcg` | `B0_sfdp_4dir` | 0.394 | 0.66x | 8 | 1.47 | 8 | 389 | 18 | 629 | 572.5 | 3.90 | 539 | 0.410 | - | - |
| R2 | `dblp_tvcg` | `B0_fair` | 0.939 | 1.51x | 0 | 1.20 | 10 | 416 | 26 | 782 | 718.0 | 1.74 | 772 | 0.352 | 8.29 | - |
| R2 | `dblp_tvcg` | `B2_coopt_mode_b` | 0.478 | 0.80x | 10 | 1.48 | 8 | 381 | 1 | 507 | 577.5 | 2.56 | 119 | 0.563 | - | - |
| R2 | `dblp_tvcg` | **`CoOpt_v3_ScaleFair`** | 0.559 | 1.10x | 0 | 1.38 | 10 | 469 | 2 | 378 | 490.0 | 2.64 | 112 | 0.341 | 6.50 | 3.89 |
| R2 | `organ_urologic_from_csv` | `A1_fixed_l0` | 1.137 | 1.00x | 1 | 1.35 | 10 | 157 | 8 | 48 | 50.8 | 18.74 | 36 | 0.891 | - | - |
| R2 | `organ_urologic_from_csv` | `B1_l05_l1` | 1.267 | 0.92x | 1 | 1.36 | 7 | 126 | 7 | 29 | 35.2 | 5.10 | 13 | 0.809 | - | - |
| R2 | `organ_urologic_from_csv` | `B0_sfdp_4dir` | 0.784 | 0.58x | 0 | 1.22 | 6 | 115 | 5 | 19 | 17.0 | 2.35 | 26 | 0.560 | - | - |
| R2 | `organ_urologic_from_csv` | `B0_fair` | 1.010 | 0.81x | 0 | 1.19 | 6 | 116 | 8 | 22 | 20.8 | 1.96 | 29 | 0.542 | 2.24 | - |
| R2 | `organ_urologic_from_csv` | `B2_coopt_mode_b` | 1.432 | 1.01x | 0 | 1.14 | 7 | 123 | 4 | 14 | 14.5 | 1.77 | 12 | 0.458 | - | - |
| R2 | `organ_urologic_from_csv` | **`CoOpt_v3_ScaleFair`** | 1.048 | 0.89x | 0 | 1.32 | 8 | 115 | 3 | 9 | 8.5 | 1.75 | 24 | 0.484 | 0.83 | 0.43 |
| R2 | `organ_gynecologic_from_csv` | `A1_fixed_l0` | 1.221 | 1.00x | 0 | 1.16 | 13 | 276 | 24 | 48 | 47.0 | 3.11 | 57 | 0.965 | - | - |
| R2 | `organ_gynecologic_from_csv` | `B1_l05_l1` | 0.709 | 0.62x | 0 | 1.52 | 10 | 217 | 7 | 33 | 34.8 | 3.08 | 17 | 0.832 | - | - |
| R2 | `organ_gynecologic_from_csv` | `B0_sfdp_4dir` | 0.767 | 0.89x | 1 | 1.65 | 10 | 233 | 6 | 26 | 20.5 | 2.88 | 40 | 0.533 | - | - |
| R2 | `organ_gynecologic_from_csv` | `B0_fair` | 0.808 | 1.11x | 0 | 1.64 | 10 | 219 | 15 | 27 | 24.8 | 2.59 | 42 | 0.535 | 0.78 | - |
| R2 | `organ_gynecologic_from_csv` | `B2_coopt_mode_b` | 1.552 | 1.82x | 0 | 1.26 | 10 | 218 | 0 | 11 | 11.5 | 1.76 | 14 | 0.502 | - | - |
| R2 | `organ_gynecologic_from_csv` | **`CoOpt_v3_ScaleFair`** | 1.428 | 1.41x | 0 | 1.28 | 10 | 212 | 1 | 6 | 7.5 | 1.95 | 7 | 0.509 | 1.12 | 0.59 |
| R3 | `marseille_fixed` | `A1_fixed_l0` | 0.756 | 1.00x | 6 | 1.11 | 34 | 338 | 0 | 1881 | 659.0 | 2.68 | 0 | 0.971 | - | - |
| R3 | `marseille_fixed` | `B1_l05_l1` | 0.879 | 1.21x | 6 | 1.28 | 34 | 309 | 0 | 1797 | 904.8 | 2.23 | 0 | 0.684 | - | - |
| R3 | `marseille_fixed` | `B0_sfdp_4dir` | 0.201 | 0.12x | 10 | 1.15 | 6 | 92 | 0 | 19 | 18.5 | 3.07 | 14 | 0.246 | - | - |
| R3 | `marseille_fixed` | `B0_fair` | 0.837 | 0.74x | 0 | 1.42 | 8 | 114 | 1 | 328 | 285.2 | 2.61 | 135 | 0.124 | 2.60 | - |
| R3 | `marseille_fixed` | `B2_coopt_mode_b` | 0.225 | 0.32x | 0 | 1.13 | 7 | 106 | 1 | 19 | 22.2 | 1.32 | 24 | 0.282 | - | - |
| R3 | `marseille_fixed` | **`CoOpt_v3_ScaleFair`** | 0.312 | 0.52x | 0 | 1.19 | 7 | 102 | 0 | 15 | 17.5 | 1.30 | 3 | 0.277 | 1.55 | 0.86 |
| R3 | `dblp_tpami_2020` | `A1_fixed_l0` | 2.162 | 1.00x | 9 | 1.66 | 46 | 4728 | 999 | 19859 | 14888.0 | 2.79 | 12502 | 0.997 | - | - |
| R3 | `dblp_tpami_2020` | `B1_l05_l1` | 2.107 | 0.99x | 9 | 1.64 | 44 | 4314 | 803 | 17994 | 14407.5 | 2.60 | 8576 | 0.709 | - | - |
| R3 | `dblp_tpami_2020` | `B0_sfdp_4dir` | 0.388 | 0.13x | 226 | 1.60 | 15 | 1209 | 81 | 2107 | 2088.2 | 3.51 | 1506 | 0.152 | - | - |
| R3 | `dblp_tpami_2020` | `B0_fair` | 3.058 | 1.37x | 0 | 1.26 | 22 | 2409 | 481 | 7697 | 7249.5 | 1.43 | 7978 | 0.050 | 31.26 | - |
| R3 | `dblp_tpami_2020` | `B2_coopt_mode_b` | 0.552 | 0.17x | 218 | 1.49 | 13 | 1413 | 38 | 1635 | 2043.5 | 3.14 | 554 | 0.119 | - | - |
| R3 | `dblp_tpami_2020` | **`CoOpt_v3_ScaleFair`** | 0.690 | 0.28x | 0 | 1.38 | 12 | 1423 | 69 | 1960 | 2310.2 | 2.88 | 1035 | 0.112 | 7.88 | 12.25 |
| R4 | `masuta_from_csv` | `A1_fixed_l0` | 0.207 | 1.00x | 8 | 5.35 | 38 | 4729 | 1057 | 1894 | 1615.5 | 5.29 | 2831 | 0.991 | - | - |
| R4 | `masuta_from_csv` | `B1_l05_l1` | 0.966 | 4.21x | 0 | 3.08 | 36 | 4515 | 839 | 1758 | 1605.0 | 4.28 | 2234 | 0.820 | - | - |
| R4 | `masuta_from_csv` | `B0_sfdp_4dir` | 0.206 | 1.00x | 8 | 5.35 | 38 | 4728 | 1054 | 1894 | 1616.0 | 5.34 | 2834 | 1.000 | - | - |
| R4 | `masuta_from_csv` | `B0_fair` | 0.976 | 4.35x | 0 | 2.89 | 38 | 4721 | 1001 | 1894 | 1631.8 | 5.34 | 2834 | 0.971 | 13.54 | - |
| R4 | `masuta_from_csv` | `B2_coopt_mode_b` | 0.196 | 0.86x | 7 | 5.46 | 38 | 4708 | 1113 | 1846 | 1617.5 | 4.87 | 2755 | 0.864 | - | - |
| R4 | `masuta_from_csv` | **`CoOpt_v3_ScaleFair`** | 1.503 | 5.80x | 0 | 2.50 | 35 | 4944 | 1069 | 1704 | 1601.5 | 3.37 | 2588 | 0.285 | 17.19 | 10.08 |
| R4-clean | `cleaned_masuta_separated` | `A1_fixed_l0` | 0.840 | 1.00x | 7 | 2.98 | 40 | 9142 | 2439 | 2384 | 2090.2 | 5.48 | 3778 | 1.000 | - | - |
| R4-clean | `cleaned_masuta_separated` | `B1_l05_l1` | 2.514 | 2.90x | 1 | 1.90 | 40 | 5137 | 1106 | 2275 | 2012.5 | 4.60 | 3116 | 0.816 | - | - |
| R4-clean | `cleaned_masuta_separated` | `B0_sfdp_4dir` | 0.206 | 0.25x | 17 | 5.35 | 38 | 4703 | 1039 | 1887 | 1613.8 | 5.42 | 2855 | 0.253 | 4.40 | - |
| R4-clean | `cleaned_masuta_separated` | `B0_fair` | 1.303 | 1.44x | 0 | 2.49 | 38 | 4656 | 1012 | 1900 | 1615.2 | 5.25 | 2863 | 0.244 | 13.37 | - |
| R4-clean | `cleaned_masuta_separated` | `B2_coopt_mode_b` | 5.375 | 5.19x | 0 | 1.43 | 37 | 5467 | 1233 | 1859 | 1770.5 | 4.18 | 3435 | 0.145 | - | - |
| R4-clean | `cleaned_masuta_separated` | **`CoOpt_v3_ScaleFair`** | 1.780 | 1.77x | 0 | 2.04 | 36 | 4662 | 1109 | 1729 | 1531.8 | 3.84 | 2803 | 0.203 | 17.04 | 10.08 |

### 5.4 レジーム別評価・トレードオフと R4 未達目標の誠実な分析

1. **R1（`dblp_tpami`, `dblp_tor_2020`）— 劣化 0 を達成**:
   - `skip_keep_input` ゲートと極小面のみの局所救済により、`K=3`, `0-Sh=0`, `P=0`, `Viol=0`, `FP4_core=0.0 / 1.0`, `kNN10=0.995`, `solve_s=0.26s / 0.35s` を達成。従来 `B2_coopt_mode_b` で起きていた膨張劣化（`K=4–5`, `B` 2–3× 増, `FP4` 7.2 / 12.2）を完全に解消した。
2. **R2（`dblp_tvcg`, `organ_urologic_from_csv`, `organ_gynecologic_from_csv`）— `0-Sh`/`FP4`/`P`/`FI` で大幅改善（一部トレードオフあり）**:
   - `B0_fair` 比で `0-Sh` `-51.7% / -59.1% / -77.8%`、`FP4_core` `-31.8% / -59.0% / -69.7%`、`P(z)` `26->2 / 8->3 / 15->1`、`FI` `772->112 / 29->24 / 42->7` を `Viol=0` で達成。
   - **誠実なトレードオフ明記**: `organ_urologic_from_csv` で `K: 6 -> 8`、`dblp_tvcg` で `B: 416 -> 469`（ただし `P: 26 -> 2`, `0-Sh: 782 -> 378`, `FP4: 718.0 -> 490.0` と大きく改善）が生じた。
3. **R3（`marseille_fixed`, `dblp_tpami_2020`）— 目標完全達成**:
   - **`marseille_fixed`**: `Viol=0` 維持のまま `K: 8 -> 7`, `B: 114 -> 102`, `P: 1 -> 0`, **`0-Sh: 328 -> 15 (-95.4%)`**, **`FP4_core: 285.2 -> 17.5 (-93.9%)`**, `FI: 135 -> 3`, `Reg: 2.61 -> 1.30`, `solve_s = 1.55s`。
   - **`dblp_tpami_2020`**: `Viol=0` 維持のまま **`K: 22 -> 12 (-45.5%)`**, **`B: 2,409 -> 1,423 (-40.9%)`**, **`P: 481 -> 69 (-85.7%)`**, **`0-Sh: 7,697 -> 1,960 (-74.5%)`**, **`FP4_core: 7,249.5 -> 2,310.2 (-68.1%)`**, `Fill: 3.06 -> 0.69`, `FI: 7,978 -> 1,035`, `kNN10: 0.050 -> 0.112`, **`solve_s = 7.88s <= 10.0s`**（`B0_fair` `31.26s` 比約 4 倍高速）。
4. **R4（`masuta_from_csv`, `cleaned_masuta_separated`）— 過密集解消・`B0_fair` 超えを達成するも第 1 目標 `K <= 28` は未達**:
   - **達成点**: `Fill = 1.50 / 1.78`（目標 `[0.8, 2.2]` 内）、`Out.Exp = 2.50 / 2.04`（`<= 3.0x`）、`Viol == 0` を同時に満たし、旧 `B2` の過密集（`cleaned_masuta_separated` `Fill = 5.38`）と `B0` の縮小違反（`Viol = 8 / 17`）を完全解消。`B0_fair`（`K=38`）に対しても `K: 38 -> 35 / 36`、`0-Sh: -10.0% / -9.0%`、`FP4_core: -1.9% / -5.2%`、`FI: 2,834 -> 2,588 / 2,863 -> 2,803`、`Reg: 5.34 -> 3.37 / 5.25 -> 3.84` と改善した。
   - **未達点・トレードオフ（誠実明記）**:
     - 研究計画 [#9450](https://vdslab.esa.io/posts/9450) で掲げた **第 1 目標 `K <= 28` は未達**（実測 `K = 35 / 36`）。
     - `B` / `P(z)` に一部トレードオフが生じた（`masuta_from_csv`: `B 4,721 -> 4,944`, `P 1,001 -> 1,069`；`cleaned_masuta_separated`: `B 4,656 -> 4,662`, `P 1,012 -> 1,109`）。なお、メンタルマップ保持を最優先する運用では `B1_l05_l1`（`masuta_from_csv`: `K=36, B=4,515, P=839, FI=2,234, kNN10=0.820`）が引き続き有力な選択肢となる。
   - **幾何学的限界の診断**: `masuta` トポロジは $\omega_{\mathrm{topo}}(G_{\ge 3}) = 10$・`ge1` 共有のみ `K = 18`・`0-sh` のみ `K = 10` である一方、**46–75 頂点の巨大面 10–15 個が最大面次数 24 の高次数ハブを介して 150 以上の小面と 1–2 頂点結合**している。単純多角形（非自己交差・正面積）制約下で巨大面の面積と境界を保ったまま 150 個以上の結合小面を外部へ押し出すことには強い幾何ボトルネックがあり、単純多角形ノード配置のみでは `K ≈ 34–36` が実質的な下限帯を形成していることを確認した。

### 5.5 4 アブレーション結果（16/16 ケース PASS）

| Dataset | Variant | Gate | Fill | MedR | Viol | Out.Exp | K | B | P(z) | 0-Sh | FP4_core | FI | solve_s |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tpami` | **`CoOpt_v3_ScaleFair`** | `skip_keep_input` | 0.077 | 0.64x | 0 | 1.15 | 3 | 20 | 0 | 0 | 0.0 | 4 | 0.26 |
| `dblp_tpami` | `v3_no_stress` | `skip_keep_input` | 0.077 | 0.64x | 0 | 1.15 | 3 | 20 | 0 | 0 | 0.0 | 4 | 0.26 |
| `dblp_tpami` | `v3_no_area_energy` | `skip_keep_input` | 0.076 | 0.63x | **1** | 1.15 | 3 | 20 | 0 | 0 | 0.0 | 4 | 0.21 |
| `dblp_tpami` | `v3_no_multilevel_v2` | `skip_keep_input` | 0.077 | 0.64x | 0 | 1.15 | 3 | 20 | 0 | 0 | 0.0 | 4 | 0.24 |
| `dblp_tpami` | `v3_no_r1_gate` | `run_multilevel` | **0.264** | **2.88x** | 0 | 1.32 | **4** | **47** | 0 | **1** | **3.0** | 2 | **1.95** |
| `marseille_fixed` | **`CoOpt_v3_ScaleFair`** | `run_multilevel` | 0.312 | 0.52x | 0 | 1.19 | 7 | 102 | 0 | 15 | 17.5 | 3 | 1.55 |
| `marseille_fixed` | `v3_no_stress` | `run_multilevel` | 0.326 | 0.44x | 0 | 1.16 | 6 | 100 | 0 | **20** | **19.5** | **9** | 1.09 |
| `marseille_fixed` | `v3_no_area_energy` | `run_multilevel` | 0.206 | 0.30x | **2** | 1.12 | 7 | 99 | 0 | 13 | 24.5 | 1 | 1.66 |
| `marseille_fixed` | `v3_no_multilevel_v2` | `legacy_multilevel_v1` | 0.225 | 0.32x | 0 | 1.13 | 7 | 104 | **1** | **19** | **21.8** | **24** | 1.26 |
| `marseille_fixed` | `v3_no_r1_gate` | `run_multilevel` | 0.312 | 0.52x | 0 | 1.19 | 7 | 102 | 0 | 15 | 17.5 | 3 | 1.62 |
| `dblp_tpami_2020` | **`CoOpt_v3_ScaleFair`** | `run_multilevel` | 0.690 | 0.28x | 0 | 1.38 | 12 | 1423 | 69 | 1960 | 2310.2 | 1035 | 7.88 |
| `dblp_tpami_2020` | `v3_no_stress` | `run_multilevel` | 0.670 | 0.28x | 0 | 1.38 | 12 | 1405 | 65 | 1802 | 2230.8 | 798 | 7.85 |
| `dblp_tpami_2020` | `v3_no_area_energy` | `run_multilevel` | 0.556 | **0.17x** | **241** | 1.33 | **13** | 1362 | 52 | 1661 | 1888.8 | 604 | 7.31 |
| `dblp_tpami_2020` | `v3_no_multilevel_v2` | `legacy_multilevel_v1` | 0.730 | 0.27x | 0 | **1.52** | **14** | **1458** | 60 | **2119** | **2480.2** | **1042** | 7.98 |
| `dblp_tpami_2020` | `v3_no_r1_gate` | `run_multilevel` | 0.671 | 0.27x | 0 | 1.40 | 13 | 1392 | 48 | 1788 | 2266.2 | 705 | 7.57 |
| `masuta_from_csv` | **`CoOpt_v3_ScaleFair`** | `run_multilevel` | 1.503 | 5.80x | 0 | 2.50 | 35 | 4944 | 1069 | 1704 | 1601.5 | 2588 | 17.19 |
| `masuta_from_csv` | `v3_no_stress` | `run_multilevel` | 1.503 | 5.80x | 0 | 2.50 | 35 | 4944 | 1069 | 1704 | 1601.5 | 2588 | 12.93 |
| `masuta_from_csv` | `v3_no_area_energy` | `run_multilevel` | 1.885 | 7.30x | **1** | 2.15 | 34 | 4657 | 996 | 1682 | 1581.2 | 2480 | 16.01 |
| `masuta_from_csv` | `v3_no_multilevel_v2` | `legacy_multilevel_v1` | 1.625 | 5.91x | 0 | 2.27 | 35 | 4687 | 974 | 1613 | 1523.8 | 2781 | 14.80 |
| `masuta_from_csv` | `v3_no_r1_gate` | `run_multilevel` | 1.606 | 5.46x | 0 | 2.18 | 35 | 4846 | 988 | 1676 | 1508.0 | 2598 | 17.40 |

- **`v3_no_r1_gate`**: `dblp_tpami` で `K: 3 -> 4`, `B: 20 -> 47`, `0-Sh: 0 -> 1`, `FP4: 0.0 -> 3.0`, `Fill: 0.077 -> 0.264 (+3.4x)`, `solve_s: 0.26 -> 1.95s` へ明確に劣化 → **R1 ゲートの必須性を実証**。
- **`v3_no_area_energy`**: `dblp_tpami_2020` で **`Viol: 0 -> 241`**（`MedR: 0.28x -> 0.17x`, `K: 12 -> 13`）、`marseille` で `Viol: 0 -> 2`、`dblp_tpami` / `masuta` で `Viol: 0 -> 1` と全 4 データで面積違反が再発 → **Scale-Fair 面積エネルギー（`E_area_log + E_area_barrier + scale_fair_mode=1`）の必須性を実証**。
- **`v3_no_multilevel_v2`**: `dblp_tpami_2020` で `K: 12 -> 14`, `0-Sh: 1960 -> 2119`, `FP4: 2310.2 -> 2480.2`, `Out.Exp: 1.38 -> 1.52`、`marseille` で `0-Sh: 15 -> 19`, `FP4: 17.5 -> 21.8`, `FI: 3 -> 24`, `P: 0 -> 1` と R3 で全面劣化。一方 `masuta_from_csv` では旧 MLv1＋外側 Stress＋Scale-Fair L-BFGS の組合せが `0-Sh=1613, FP4=1523.8` と低い値を記録した点も併記する。
- **`v3_no_stress`**: `marseille_fixed` で `0-Sh: 15 -> 20`, `FP4: 17.5 -> 19.5`, `FI: 3 -> 9` へ悪化。一方 `dblp_tpami_2020` では予算上 cycle 2 のみ軽 Stress 実行のため差が軽微（`-Stress: 0-Sh=1802, K=12`）、`masuta_from_csv` では初期 `multilevel_init_v2` 内部 Stress 後で同一解（`K=35, 0-Sh=1704`, `solve_s: 17.19 -> 12.93s`）となった点も誠実に記録する。

---

## 6. 独立 QA 検証結果・未検証項目・実行コードと成果物

### 6.1 終了理由

予定した全ケース（Phase 1 監査 45/45 ケース、Phase 2 主比較 54/54 ケース、4 アブレーション 16/16 ケース、比較図 2 種、3D ビューア比較 PNG 3 枚、独立 QA 5 項目）が例外・タイムアウトなく正常完了したため終了した。

### 6.2 独立 QA 検証結果（`exp/coopt-v3-scale-fair-01` / `6572167`：全 5 項目 PASS）

1. **Git / 非改変チェック（PASS）**:
   - `main` (`bb8b4aa`) からの差分および `5583f4a` からの差分において、`original.json`, `original.txt`, `masuta.csv`, `layered_hypergraph.json`, `layers_hypergraph.json`, `paper/`, `experiments/visnotes_revision_01/study/`, 過去 `benchmark/`, `benchmark_v2/`, `visnotes_ab_comparison_01/cases/` への改変 **0 件**。
2. **全単体テスト（PASS）**:
   - `.venv\Scripts\python.exe -B -m unittest discover -s tests -v`: **249 tests OK**（`432.582s`, 0 failures / 0 errors / 0 skips）。
3. **独立 Shapely `STRtree`・面積公平・相対パス監査（PASS）**:
   - **35 件の `layout.json`・計 8,927 面**（`scale_fair_audit` `B0_fair` 9/9＋`B0_sfdp_4dir` 1/1、`benchmark_v3` 主 9/9＋アブレーション 16/16）を直接再検証し、全件 **`same_layer_violations == 0`**, **`invalid_faces == 0`**, **`degenerate_faces == 0`**, **`pinched_faces == 0`**, 所属 100% 一致を確認。
   - `benchmark_v3_summary.json` 全 70 ケースの `layout_sha256` / `input_sha256` が実ファイルと **70/70 一致**。
   - `CoOpt_v3_ScaleFair` 9/9 および `B0_fair` 9/9 で `min_visible_area_violations == 0` を独立再計算一致で確認。
   - `results/experiments/coopt_v3_01/` 配下の全 JSON/CSV/MD **76 ファイル**でドライブレター絶対パス・一時作業ツリー固有パスの混入 **0 件**。
4. **図表・3D ビューア画像目視確認（PASS）**:
   - 全 5 枚（`fig_v3_{scale_fair_comparison,ablation}.png`、`viewer_previews_v3/*.png` 3 枚）を目視確認済み。レイアウト崩れ・テキスト切れ・`masuta` 非匿名化なし（軽微非ブロッカー：`fig_v3_scale_fair_comparison.png` (d) `TPAMI20` の `V=226` 右端が `B0_fair` 棒にわずかに接触、`fig_v3_ablation.png` `marseille_fixed` の `6`/`13` が基準破線 `1.00` と重なり、いずれも判読可）。
5. **ビューア回帰検証（PASS）**:
   - `node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs`: **PASSED**（`anonymize_zero_vocab_leak`, `lang_en_zero_japanese`, `offline_zero_external_network`, `ab_edge_id_color_consistency_100pct`, `adaptive_z_socket_non_overlap`, `pierce_ring_highlight_verified`, `zghost_slice_mode_verified` 全 pass）。

### 6.3 未検証項目

- **マルチシード統計検証**: 本計測は統一条件 `seed=0` のみで実施しており、`seed=1, 2` を含む分散・頑健性検証は未実施。
- **QA 時のフル再実行**: 独立 QA は読み取り専任のため、保存済み `layout.json` からの独立 `STRtree` 再計算・面積指標再計算・SHA-256 70/70 照合で検証しており、`run_benchmark_v3.py` / `run_scale_fair_audit.py` 自体のフル再実行は未実施。
- **実ブラウザでの 3D ビューア再撮影・インタラクション操作確認**: Node ロジック回帰および生成済み PNG 5 枚の目視確認を実施済みだが、実ブラウザでの手動操作再確認は未実施。
- **人間評価・論文反映・リモート push / PR 作成**: 人間ブラインド評価（12 シート採点含む）、`paper/`・`paper_free_xy/` 原稿への本結果反映、およびリモート `git push` / PR 作成はスコープ外のため未実施。

### 6.4 実行コード・成果物参照先・再実行コマンド

- **主要コード**:
  - `native/coopt_25d_kernel.h`, `native/coopt_25d_kernel.cpp`, `native/coopt_25d.py`（C++17 ABI v2 面積公平カーネル）
  - `experiments/coopt_v3_01/scale_fair_metrics.py`, `experiments/coopt_v3_01/run_scale_fair_audit.py`（Phase 1 面積公平監査・`B0_fair`）
  - `experiments/coopt_v3_01/multilevel_init_v2.py`, `experiments/coopt_v3_01/stress_majorization_25d.py`（柱 2・柱 3a）
  - `experiments/coopt_v3_01/coopt_v3.py`, `experiments/coopt_v3_01/run_benchmark_v3.py`, `experiments/coopt_v3_01/plot_v3_figures.py`（統合パイプライン・ベンチマーク・図版生成）
  - `tests/test_native_coopt_v3_scale_fair.py`, `tests/test_coopt_v3_scale_fair.py`, `tests/test_coopt_v3_multilevel_stress.py`, `tests/test_coopt_v3_integrator.py`
- **主要成果物（`results/experiments/coopt_v3_01/` 配下）**:
  - `scale_fair_audit/scale_fair_summary.{json,csv,md}` および `scale_fair_audit/cases/<dataset>/B0_fair/seed-0/`
  - `benchmark_v3/benchmark_v3_summary.{json,csv,md}`
  - `benchmark_v3/cases/<dataset>/CoOpt_v3_ScaleFair/seed-0/`（全 9 データ）および `benchmark_v3/ablations/`（16 ケース）
  - `benchmark_v3/figures/fig_v3_{scale_fair_comparison,ablation}.{pdf,png}`
  - `benchmark_v3/viewer_previews_v3/viewer_v3_{overall_2x2,tpami20_b0fair_vs_v3,masuta_b0fair_vs_v3_anon}.png`
  - `report_coopt_v3_scale_fair.md`（本レポート）

```powershell
# 1. C++17 ABI v2 ネイティブ DLL ビルド
.venv\Scripts\python.exe native/build.py --target all

# 2. Stage 2 Phase 1: 面積公平性監査 & B0_fair 生成
$env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:BLIS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'
.venv\Scripts\python.exe -B experiments/coopt_v3_01/run_scale_fair_audit.py --seeds 0 --z-max-iterations 20000 --search-time-budget 60.0

# 3. Stage 2 Phase 2: Co-Opt v3 9 データ統一比較 & 4 アブレーション & 図版生成
.venv\Scripts\python.exe -B experiments/coopt_v3_01/run_benchmark_v3.py --seed 0
.venv\Scripts\python.exe -B experiments/coopt_v3_01/plot_v3_figures.py

# 4. 全単体テスト実行（249 tests）
.venv\Scripts\python.exe -B -m unittest discover -s tests -v
```

---

## 結論と今後の展望

本実験（`coopt_v3_01`：Stage 2 Phase 1 `scale_fair_audit` 45 ケース＋Phase 2 `benchmark_v3` 主比較 54 ケース＋4 アブレーション 16 ケース＋独立 QA 全 5 項目 PASS）により、以下の結論を得た。

1. **面積公平性規約により `B0_sfdp_4dir` の縮小チートを実証・排除した**: `B0_sfdp_4dir` は R3 データで参照比 `0.12x–0.13x`・最大 226 面の視認下限違反を起こしており、面積公平水準（`Viol=0`）へ復元した `B0_fair` では `marseille_fixed` で `0-Sh: 19 -> 328`・`FP4: 18.5 -> 285.2`、`dblp_tpami_2020` で `K: 15 -> 22`・`B: 1,209 -> 2,409`・`P: 81 -> 481`・`FP4: 2,088.2 -> 7,249.5` へ大幅に悪化した。これにより、面積公平条件下で初めて 2.5D 共最適化の本質的優位性を公正に検証できる基盤が確立された。
2. **`CoOpt_v3_ScaleFair` は全 9 データで `Viol == 0` かつ `0-Sh`/`FP4`/`FI` 9/9 全勝を達成し、R1・R3 目標を完全達成した**:
   - **R1**: 適応ゲートにより劣化 0（`K=3`, `0-Sh=0`, `FP4=0.0/1.0`, `solve_s <= 0.35s`）。
   - **R3**: `dblp_tpami_2020` で `B0_fair` 比 `K: 22 -> 12 (-45.5%)`, `B: 2,409 -> 1,423 (-40.9%)`, `P: 481 -> 69 (-85.7%)`, `0-Sh: 7,697 -> 1,960 (-74.5%)`, `FP4: 7,249.5 -> 2,310.2 (-68.1%)`, `Viol=0`, `solve_s = 7.88s <= 10.0s`、`marseille_fixed` で `K: 8 -> 7`, `P: 1 -> 0`, `0-Sh: 328 -> 15 (-95.4%)`, `FP4: 285.2 -> 17.5 (-93.9%)`, `solve_s = 1.55s` を達成。
   - **アブレーション**: R1 ゲート除去による 3.4× 膨張劣化、面積エネルギー除去による `TPAMI20 Viol: 0 -> 241`、`multilevel_init_v2` 除去による R3 全面劣化を確認し、設計各柱の必然性を実証した。
3. **R4（`masuta_from_csv`, `cleaned_masuta_separated`）における誠実な限界特定**: 過密集・縮小違反を完全に解消し `B0_fair`（`K=38`）を上回った（`K=35 / 36`, `Fill=1.50 / 1.78`, `Out.Exp=2.50 / 2.04`, `Viol=0`）ものの、**第 1 目標 `K <= 28` は未達**であり、46–75 頂点の巨大面と最大次数 24 の高次数ハブが作る単純多角形幾何限界（`K ≈ 34–36`）の存在を定量的に明らかにした。

### 今後の展望

- **マルチシード統計検証と図版微調整**: `seed=0, 1, 2` の 3 シード展開により分散・再現性を評価し、`fig_v3_scale_fair_comparison.png` / `fig_v3_ablation.png` の軽微なラベル接触を微修正して論文品質の図版を確定する。
- **R4 巨大面構造への次段階アプローチ**: 単純多角形ノード配置のみで超えられない `K ≈ 34–36` の壁に対し、① 大次数面（$k_e \ge 30$）に対する非凸輪郭／ステイナー補助頂点・リボン表現の検討と、② Stage 1 で整備した 1-hop Focus+Context・貫通警告リング・Z スライス帯ゴースト表示との役割分担を設計・評価する。
- **先行研究ライブラリ拡充と論文・人間評価への接続**: Stress Majorization（Gansner et al., GD 2004）および Overlap Removal（Dwyer et al., 2006 / Gansner & Hu, 2008）を先行研究ライブラリへ新規収録（`#40`〜）した上で、Stage 1 VisNotes 投稿仕上げおよび Stage 2 フル論文（`Co-Opt v3`＋人間被験者評価）へ接続する。
