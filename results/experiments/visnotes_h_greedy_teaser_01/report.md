# 実験報告 `visnotes_h_greedy_teaser_01`（DBLP-TPAMI '13–'20 `H = H_greedy = 0.950` 同一高さ再実験）

- **実験 ID**: `visnotes_h_greedy_teaser_01`
- **esa 報告 URL**: https://vdslab.esa.io/posts/9736
- **実施日**: 2026-12-29
- **Git ブランチ / 基点コミット**: `feat/visnotes-h-greedy-teaser-01` @ `70d41887d6b411a45288b2a1d5080e3330a6af9f`（追跡ファイル非変更；既存の未追跡実験 `visnotes_core_readability_01/`・`visnotes_fixed_height_final_01/` も非変更）
- **使用 DLL**: `native/build/compact_search.dll`（`cpp_v5`: `5/5`, SHA-256 `69f9d4f2582909bb5536c50dbd7bfe2d93503b58a32ef1f249260f6404fde7a3`）
- **実行コード**: `experiments/visnotes_h_greedy_teaser_01/run_experiment.py`
- **再実行コマンド**: `python experiments/visnotes_h_greedy_teaser_01/run_experiment.py`

## 1. 目的と比較条件

図 1（ティーザー）で `Qu et al. (2017)`（`K = 58, H_g = 0.950`）と提案手法（`K = 30, H_ref = 0.750`）の間に **`0.200` の高さ差** が残っていたため、`Qu et al. (2017)` の固有高さ **`H = H_greedy = 0.950`** に提案手法（`proposed_free`）を正確に揃えて再実験した。

- **入力**: `dblp_tpami_2020`（2,054 頂点、947 ハイパーエッジ）の検証済み Stage 1 レイアウト（`visnotes_fixed_height_final_01/stage1_layouts/dblp_tpami_2020/proposed_free_seed{0..4}.json`、読み取り専用）および `greedy_firstfit_seed0__H_greedy__uniform.json`
- **seed**: `0, 1, 2, 3, 4`（5 seed）
- **最適化設定**: `visnotes_fixed_height_final_01` と同一（2 仰角 `35°/18°` 等重み平均、C++17 `compact_search_v5`, `budget = 8,000`, `temp_mode = heuristic`, `target_acc = 0.20`, `move_weights = [47, 48, 2, 3]`, `p_def = 0.56`, 無次元注水法 `beta_pil = 0.25, beta_reg = 2.0, alpha_min = 0.45, alpha_max = 2.25`）
- **除外指標**: 主評価から物理柱長（`B_phys`, `B_int`）および派生インク比を除外

## 2. 検証結果

### 2.1 ベースライン（`Qu et al. (2017)`）
- `K = 58`, `H = 0.950`, `MVAR@35° = 0.3412`, `CVR80 = 0.1509`, `MVAR@18° = 0.4802`

### 2.2 提案手法（`proposed_free`, `H = 0.950`）5 seed 結果

| seed | `K` | `s` | `MVAR@35°` (`H=0.750 → H=0.950`) | `Δ` vs `H=0.750` | `Δ` vs `Qu` | `CVR80@35°` | `MVAR@18°` | `X_2.5D` | `P(z)` | `SA (s)` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 30 | 1.9655 | `0.4897 →` **0.5407** | `+0.0510` | **`+0.1995`** | **0.3067** | 0.7289 | 9,766.5 | 492 | 22.76 |
| 1 | 40 | 1.4615 | `0.4363 →` **0.4848** | `+0.0486` | **`+0.1436`** | **0.2503** | 0.6713 | 11,854.0 | 503 | 25.84 |
| 2 | 33 | 1.7812 | `0.4653 →` **0.5191** | `+0.0539` | **`+0.1779`** | **0.2890** | 0.7079 | 10,402.5 | 565 | 24.66 |
| 3 | 38 | 1.5405 | `0.4430 →` **0.4881** | `+0.0452` | **`+0.1469`** | **0.2626** | 0.6739 | 11,515.5 | 548 | 25.32 |
| 4 | 39 | 1.5000 | `0.4482 →` **0.4875** | `+0.0394` | **`+0.1463`** | **0.2564** | 0.6691 | 11,704.5 | 464 | 24.39 |
| **中央値** | **38** | — | **`0.4482 → 0.4881`** | **`+0.0486`** | **`+0.1469`** | **`0.2626`** | **0.6739** | **11,515.5** | **503** | **24.66** |

- **不変条件・パリティ**: 全 `5/5` seed で `overlap_violations = 0`, `empty_layers = 0`, `height_order_violations = 0`, `invariant_passed = True`, `kkt_u_max <= 4.29e-14`, `kkt_dh_max <= 2.86e-14`, `v5` 相対誤差 `<= 1.15e-15`, 公式 `evaluate_visibility` との `MVAR@35°` / `CVR80` 誤差 `<= 5.55e-17` を確認。
- **実行時間**: 総経過時間 `425.2 s`（正常終了）。
- **注意点**: `P(z)` は `H = 0.750` と比較して seed 0 で `491 → 492 (+1)`、seed 4 で `448 → 464 (+16)` とわずかに増えた一方、seed 1–3 では減少した。

## 3. ビジュアル比較

![Qu et al. (2017)・従来Ours (H=0.750)・今回Ours (H=0.950) の比較](figures/comparison_h_greedy_0950.png)

## 4. 成果物

- `results/experiments/visnotes_h_greedy_teaser_01/manifest.json`
- `results/experiments/visnotes_h_greedy_teaser_01/summary.csv`
- `results/experiments/visnotes_h_greedy_teaser_01/layouts/dblp_tpami_2020/proposed_free_seed{0..4}__H_greedy__two_elev_wf_best.json`
- `results/experiments/visnotes_h_greedy_teaser_01/layouts/dblp_tpami_2020/proposed_free_seed0__H_greedy__uniform.json`
- `results/experiments/visnotes_h_greedy_teaser_01/figures/comparison_h_greedy_0950.png`

## 結論と今後の展望

`DBLP-TPAMI '13–'20` において、提案手法（`proposed_free`）の総高さを `Qu et al. (2017)` と厳密に同一の `H = 0.950` に揃えて再実行した結果、全 5 seed で `MVAR@35°` が `H = 0.750` 比 `+3.94〜+5.39 pp` 向上し、`Qu et al. (2017)`（`0.3412`）に対して **中央値 `+14.69 pp`（`0.4881`）、seed 0 で `+19.95 pp`（`0.5407`、CVR80 は `0.151 → 0.307` と倍増超）** を記録した。これにより、論文の図 1（ティーザー）を `(a) Qu et al. (2017)` と `(b) Fixed-height joint (Ours)` の 2 枚・同一高さ `H = 0.950` 比較としてすっきり提示できる。今後は必要に応じて、表 1（全 8 データ `H_ref` 統一ベンチマーク）との高さ条件の違い（図 1 の `H = H_g = 0.950` 対 表 1 の `H_ref = 0.750`）をキャプションおよび本文で明瞭に区別したまま提出版を凍結する。
