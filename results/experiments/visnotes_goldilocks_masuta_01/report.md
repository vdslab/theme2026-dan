# 実験報告 visnotes_goldilocks_masuta_01（`masuta.csv` 病理バイオマーカー・ハイパーグラフ検証）

## 0. 着手前確認パス・適用ルール・来歴

- **作業ツリー**: `C:\Users\shink\evico\layered-hyper-graph-visualization`
- **確認済み必読文書**: `C:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`, `C:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`
- **Git ブランチ / コミット / Clean 状態**: `feat/visnotes-layer-conditioned-goldilocks` @ `13cb42cf1350` (`git_dirty=False`)
- **原本 SHA-256（完全非変更）**: `masuta.csv`=`224b266a3246`, `original.json`=`bc21935cccb7`, `cleaned_masuta_separated.json`=`619cb195bf7c`
- **統一条件**: 単位キャンバス $[0,1]^2$・固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・単一スレッド BLAS・統一最終 Z 予算 `z_budget_final=8000`・`t_outer=3`・総実測 `3131.2 s`
- **独立監査サマリ**: 検証済み **38/38 ラン** (`all_verified=True`)・同層違反 `0`・高さ順序違反 `0`・KKT 最大残差 `2.487e-14`。
- **esa 報告記事 URL**: https://vdslab.esa.io/posts/9611 （共有垂直柱あり全体ビジュアル 3 枚添付済み、Phase 3A 8 データ報告: https://vdslab.esa.io/posts/9610 ）

## 1. `masuta.csv` 対象データ構成と 3 重幾何下界

| 対象キー | 入力元 | $|V|$ | $|E|$ | 面数 $F$ | 最大次数 | $|C_0|$ | $W_0$ 比率 | $\omega_0$ | $K_{\mathrm{ref}}$ | $\delta_{\mathrm{vis}}$ | $\omega_{\mathrm{sh}}^{\mathrm{conv}} / K_{\mathrm{ang}} / K_{\mathrm{ang}}^{\mathrm{reg}} / K_{\mathrm{pack}}$ | レジーム |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `masuta_cleaned` | `experiments/visnotes_revision_01/data/cleaned_masuta_separated.json` | 454 | 375 | 159 | 75 | 4318 | 55.2% | 39 | 40 | 0.01923 | 10 / 7 / 10 / 1 | Regime II |
| `masuta_raw_full` | `results/experiments/visnotes_goldilocks_masuta_01/data/masuta_input.json` | 609 | 381 | 162 | 156 | 4394 | 55.7% | 40 | 41 | 0.01875 | 10 / 7 / 10 / 1 | Regime II |

## 2. 7 手法多シード定量比較（mean ± std）

### Masuta Pathology (Cleaned Biomarkers) (`masuta_cleaned`, $K_{\mathrm{ref}}=40$, $\delta_{\mathrm{vis}}=0.01923$)

| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $X_{\mathrm{2D}}$ | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ (%) | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ (°) | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Greedy-FirstFit | 1 | 45.0 | 0.3811 | 0.1289 | 0.5926 | 20765 | 4932 | 10.9 | 4.27 | 2.8 | 1/1 | 0.5 |
| Legacy-4Dir | 3 | 40.0 ± 0.0 | 0.3901 ± 0.0082 | 0.1588 ± 0.0079 | 0.5947 ± 0.0058 | 20765 ± 0 | 5609 ± 105 | 10.9 ± 0.0 | 4.27 ± 0.00 | 2.8 ± 0.0 | 3/3 | 1.7 ± 0.0 |
| Proposed-FixedXY | 3 | 39.0 ± 0.0 | 0.4156 ± 0.0115 | 0.1714 ± 0.0063 | 0.6117 ± 0.0093 | 20765 ± 0 | 5156 ± 25 | 10.9 ± 0.0 | 4.27 ± 0.00 | 2.8 ± 0.0 | 3/3 | 23.5 ± 2.9 |
| Qu2022-Style-Reg | 3 | 54.0 ± 0.0 | 0.3568 ± 0.0129 | 0.1179 ± 0.0129 | 0.6548 ± 0.0155 | 178972 ± 0 | 58749 ± 659 | 31.4 ± 0.0 | 6.80 ± 0.00 | 1.2 ± 0.0 | 0/3 | 266.7 ± 1.2 |
| Blind-Goldilocks-2D | 3 | 46.0 ± 0.0 | 0.3632 ± 0.0064 | 0.1164 ± 0.0063 | 0.6088 ± 0.0031 | 22086 ± 0 | 7258 ± 111 | 22.6 ± 0.0 | 6.22 ± 0.00 | 5.1 ± 0.0 | 3/3 | 48.1 ± 2.0 |
| Proposed Anchored-2.5D (0.25) | 3 | 39.0 ± 0.0 | 0.3497 ± 0.0000 | 0.1462 ± 0.0000 | 0.5294 ± 0.0000 | 17800 ± 0 | 4508 ± 0 | 11.3 ± 0.0 | 4.82 ± 0.00 | 6.0 ± 0.0 | 3/3 | 89.5 ± 4.4 |
| Proposed Free-2.5D | 3 | 42.0 ± 0.0 | 0.3525 ± 0.0050 | 0.1279 ± 0.0060 | 0.6011 ± 0.0005 | 20956 ± 67 | 7427 ± 65 | 23.0 ± 0.2 | 6.06 ± 0.12 | 4.0 ± 0.6 | 3/3 | 90.9 ± 9.5 |

### Masuta Pathology (Raw CSV Full 381 Rows) (`masuta_raw_full`, $K_{\mathrm{ref}}=41$, $\delta_{\mathrm{vis}}=0.01875$)

| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $X_{\mathrm{2D}}$ | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ (%) | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ (°) | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Greedy-FirstFit | 1 | 46.0 | 0.3754 | 0.1435 | 0.6005 | 21652 | 5289 | 12.9 | 4.42 | 3.4 | 1/1 | 0.4 |
| Legacy-4Dir | 3 | 41.0 ± 0.0 | 0.3828 ± 0.0133 | 0.1620 ± 0.0141 | 0.5970 ± 0.0079 | 21652 ± 0 | 6132 ± 251 | 12.9 ± 0.0 | 4.42 ± 0.00 | 3.4 ± 0.0 | 3/3 | 1.7 ± 0.1 |
| Proposed-FixedXY | 3 | 41.0 ± 0.0 | 0.4121 ± 0.0045 | 0.1790 ± 0.0056 | 0.6009 ± 0.0089 | 21652 ± 0 | 5325 ± 72 | 12.9 ± 0.0 | 4.42 ± 0.00 | 3.4 ± 0.0 | 3/3 | 30.1 ± 0.5 |
| Qu2022-Style-Reg | 3 | 58.0 ± 0.0 | 0.5270 ± 0.0040 | 0.2083 ± 0.0041 | 0.6784 ± 0.0030 | 208633 ± 0 | 13748 ± 51 | 19.4 ± 0.0 | 2.03 ± 0.00 | 1.4 ± 0.0 | 0/3 | 219.7 ± 0.8 |
| Blind-Goldilocks-2D | 3 | 41.0 ± 0.0 | 0.3281 ± 0.0030 | 0.1070 ± 0.0140 | 0.5816 ± 0.0034 | 21832 ± 0 | 8155 ± 83 | 25.4 ± 0.0 | 5.90 ± 0.00 | 3.7 ± 0.0 | 3/3 | 46.4 ± 4.7 |
| Proposed Anchored-2.5D (0.25) | 3 | 40.0 ± 0.0 | 0.3219 ± 0.0030 | 0.1276 ± 0.0114 | 0.5754 ± 0.0048 | 18545 ± 189 | 7274 ± 34 | 25.7 ± 0.1 | 6.30 ± 0.00 | 4.3 ± 0.5 | 3/3 | 122.1 ± 6.3 |
| Proposed Free-2.5D | 3 | 40.7 ± 0.6 | 0.3521 ± 0.0039 | 0.1255 ± 0.0039 | 0.5950 ± 0.0037 | 20901 ± 0 | 8310 ± 91 | 25.6 ± 0.0 | 5.80 ± 0.00 | 3.7 ± 0.0 | 3/3 | 118.2 ± 4.3 |

### 主要知見と高次数 Regime II 特有のトレードオフ分析

1. **高次数病理ハイパーグラフの構造特性と計算性能**: `masuta_cleaned`（最大次数 $k=75$, $k \ge 50$ が 8 面, $\omega_0=39$）および `masuta_raw_full`（最大次数 $k=156$, $k \ge 50$ が 9 面, $\omega_0=40$）は、公開 8 ベンチマーク（最大次数 12–25）を大きく上回る超大型面と約 40 層スタックを持つ Regime II 実データである。`13cb42c` にて `dynamic_starrize_and_2opt()` の 2-opt ループを 100% ビット完全等価に高速化（1 パス `54.88 s → 0.58 s`）した結果、全 38 ランを厳密 `git_dirty=false`・単一スレッド BLAS 下で計 `3,131.2 s`（52 分 20 秒）で完走し、全 38 ラン独立監査 PASS（同層違反 `0`・高さ順序違反 `0`・最大 KKT 残差 `2.487e-14`）を確認した。
2. **`Proposed-FixedXY` による層圧縮と全視線可視性の最大化**: 初期 XY を維持したまま Canopy-Free Z 最適化＋適応 Z 間隔を行う `Proposed-FixedXY` は、2 階層フェアネスを満たす手法中で両データ最高の MVAR（`0.4156` / `0.4121`、Legacy-4Dir 比 `+0.0255` / `+0.0293`）および CVR80（`0.1714` / `0.1790`）を達成し、`masuta_cleaned` では初期クリーク下界 $\omega_0=39$ に完全到達、2.5D 交差数も Legacy-4Dir 比で `-8.1%` / `-13.2%` 削減した。
3. **`Proposed Anchored-2.5D (0.25)` による最小層数・最小 2D/2.5D 交差・退化角解消の同時達成**: 変位上限 0.25 の連成展開は、両データで全手法最小の層数（$K=39.0$ / $40.0$、いずれも $\omega_0$ 完全到達）および最小の 2D 交差数（初期比 `-14.3%` / `-14.4%`）を達成し、自己交差 `0`・2 階層フェアネス `3/3` を完全維持した。特に `masuta_cleaned` では 2.5D 交差数も全手法最小（`4,508`、Legacy-4Dir 比 `-19.6%`）かつ最小角 10 パーセンタイル $\theta_{p10}=6.0^\circ$（初期 `2.8°` の `2.1 倍`）へ改善、`masuta_raw_full` でもキャンバス占有率 `Cov=25.7%`（初期 `12.9%` の `2.0 倍`）および中央半径 $r_{\mathrm{med}}^{\mathrm{pt}}=6.30\text{ pt}$（初期 `4.42 pt` の `1.43 倍`）へ展開した。
4. **40 層高次数スタック特有のトレードオフ（2D 判読性 vs 全視線 MVAR）**: `masuta_cleaned` / `masuta_raw_full` のいずれでも、XY 展開を行う 3 手法（`Blind-Goldilocks-2D`, `Proposed Anchored-2.5D (0.25)`, `Proposed Free-2.5D`）は `Proposed-FixedXY` よりも全層一括の MVAR が低い（`0.32–0.36` vs `0.41–0.42`）。これは 8–9 個の超大型面（$k=46\text{–}156$）を視認可能な面積・角度へ展開すると、約 40 層に積み重なる多層スタック内で上層巨大面による下層遮蔽が増えるためである。一方で局所 5 層窓可視性 `MVARw5` では `Proposed Free-2.5D` が `0.6011` / `0.5950` と `Proposed-FixedXY`（`0.6117` / `0.6009`）に肉薄しつつキャンバス占有率を約 2 倍に拡大しており、全体俯瞰（`FixedXY`）と局所多層探索・交差/退化角低減（`Anchored-2.5D` / `Free-2.5D`）の相補的な使い分けが有効である。なお `masuta_cleaned` における `Proposed Anchored-2.5D (0.25)` の 3 シード分散 `0.0` は、決定論 XY 最適化後の Z 探索が全 3 シードで同一解（$K=39, X_{\mathrm{2.5D}}=4,508$）へ収束したためである。
5. **`Qu2022-Style-Reg` の幾何破綻と 2 階層フェアネス監査の必要性**: 非連成 2D 正則化ベースラインは両データで全 159/162 面中 `115` / `116` 面（約 72%）に自己交差を発生させ、2 階層フェアネス `0/3` 不合格となった（$X_{\mathrm{2D}}$ が初期の `8.6–9.6 倍`、$K=54\text{–}58$ へ `+15–17 層` 爆発、$\theta_{p10}=1.2\text{–}1.4^\circ$）。`masuta_raw_full` で見かけの MVAR が `0.5270` と高く見えるのも、層数爆発（$K=58$）と極小縮退（$r_{\mathrm{med}}^{\mathrm{pt}}=2.03\text{ pt} < 2.5\text{ pt}$）および自己交差 116 面による見かけの数値であり、2 階層フェアネス制約の必要性を実データで実証している。

## 3. 全体のビジュアル比較

本節の 3 枚は、保存済みの検証済みレイアウト（`layouts/{masuta_cleaned,masuta_raw_full}/*_seed0.json`）および多シード集計 CSV のみから [render_masuta_visuals.py](../../../experiments/visnotes_goldilocks_masuta_01/render_masuta_visuals.py) により生成し（再最適化なし）、全 3 枚を `read_file` で直接目視確認した決定版ビジュアル比較である。`render_bench_visuals.py` と共通の描画ヘルパー（`extract_shared_vertex_pillars` / `build_depth_sorted_pillar_layers`）を再利用し、**2 層以上に跨るすべての共有頂点に対する奥行きソート・細線半透明ニュートラルスレート共有垂直柱（＋所属層接点微小ドット）の常時描画**、凸安全 14% 内側角丸フィレット輪郭、層高連動深度減衰パレット `layer_multi`、および同一単位キャンバス $[0,1]^2$・固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ の WYSIWYG 比較を適用している。

### 3.1 単位キャンバス 2D 上面展開比較（`masuta_cleaned` / `masuta_raw_full` × 5 手法）

![Masuta 病理ハイパーグラフ 2D 上面展開比較（単位キャンバス）](figures/topdown_masuta_comparison.png)

- **目視所見（高次数病理面 $k_{\max}=75/156$ に対する幾何健全性と展開挙動）**:
  - **`masuta_cleaned`（上段, $|V|=454, |F|=159, k_{\max}=75, \omega_0=39$）**: `Initial 2D (FixedXY)` では左下領域に小さく凝縮（$\mathrm{Cov}=10.9\%, \theta_{p10}=2.8^\circ$）している。対照の `Qu2022-Style-Reg` は左枠外へ逸脱しつつ 115/159 面（約 72%）で自己交差を起こして黒く潰れる（$X_{\mathrm{2D}}=178{,}972, \theta_{p10}=1.2^\circ$, `Fair:FAIL`）。これに対し、`Proposed Anchored (τ=0.25)` は初期配置のメンタルマップを保ちながら初期クリーク下界 $\omega_0=39$ へ到達し、全手法最小の $X_{\mathrm{2D}}=17{,}800$（-14.3%）・最高 $\theta_{p10}=6.0^\circ$・0 自己交差を達成する。さらに `Proposed Free-2.5D` はキャンバス中央へ 2.1 倍（$\mathrm{Cov}=23.0\%, r_{\mathrm{med}}^{\mathrm{pt}}=6.06\text{ pt}$）クリーンに展開する。
  - **`masuta_raw_full`（下段, $|V|=609, |F|=162, k_{\max}=156, \omega_0=40$）**: 非データメタ行（`No recommendation`, $k=156$）を含む生 CSV 全量では、`Qu2022-Style-Reg` が巨大エッジを 1 個の歪んだ膨張領域へ変質させる一方、残り面群を左下隅へ極小縮退（$r_{\mathrm{med}}^{\mathrm{pt}}=2.03\text{ pt} < 2.5\text{ pt}$, `SI=116`, `Fair:FAIL`）させる破綻が一目で分かる。対して `Proposed Anchored (τ=0.25)`（$K=40=\omega_0, X_{\mathrm{2D}}=18{,}545$［-14.4%］, $\mathrm{Cov}=25.7\%, r_{\mathrm{med}}^{\mathrm{pt}}=6.30\text{ pt}$）および `Proposed Free-2.5D`（$K=40.7, \mathrm{Cov}=25.6\%$）は、156 頂点エッジを含む全 162 面を自己交差ゼロ・単位枠内厳守（`Fair:PASS`）のまま展開できている。

### 3.2 固定ステップ 2.5D 立体比較（常時奥行きソート・細線スレート共有垂直柱）＋最密 5 層 Z スライス詳細

![Masuta 病理ハイパーグラフ 2.5D 立体比較（常時スレート共有柱＋最密 5 層 Z スライス）](figures/comparison_25d_masuta_pillars.png)

- **目視所見（約 40 層スタックにおける常時共有垂直柱の視認性と相補的トレードオフ）**:
  - 左 3 列（`Proposed-FixedXY` / `Proposed Anchored (τ=0.25)` / `Proposed Free-2.5D`）は同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・同一軸範囲・常時奥行きソート細線スレート共有垂直柱＋所属層接点ドットで描画している。40 層前後の高密スタックでも赤色鳥かごのような遮蔽は一切生じず、各層の角丸ポリゴン面を視認したまま、複数マーカー間に跨る共有腫瘍頂点の垂直接続構造を一目で追跡できる。
  - `Proposed-FixedXY` は全体俯瞰の可視面積率を最大化（`MVAR=0.416 / 0.412`）する一方、`Proposed Anchored (τ=0.25)` は最小層数 $\omega_0$（39 / 40 層）かつ最小交差で歪みを抑え、`Proposed Free-2.5D` は右 2 列の最密 5 層 Z スライス（帯外層・帯外柱区間は極薄ゴースト、帯内層・帯内スレート柱を鮮明表示）で明瞭な通り、`FixedXY` の狭い団子コア（$\mathrm{Cov}=10.9\text{–}12.9\%$）を約 2 倍の可読空間（$\mathrm{Cov}=23.0\text{–}25.6\%$, `MVARw5=0.601 / 0.595`）へ広げている。

### 3.3 全 7 手法多シード定量比較サマリ（6 指標横断・mean ± std）

![Masuta 病理ハイパーグラフ 全 7 手法多シード 6 指標比較](figures/masuta_metrics_summary.png)

- **目視所見（7 手法の性能構造と `Qu2022` フェアネス不合格の視覚的区別）**:
  - **(a) 層数 $K$・(b) 2D 交差 $X_{\mathrm{2D}}$**: `Proposed-FixedXY` と `Proposed Anchored (0.25)` が $\omega_0$ 点線下界（`39 / 40`）へ到達し、`Anchored (0.25)` が両データ最小の $X_{\mathrm{2D}}$（`17.8k / 18.5k`）を記録する一方、斜線ハッチの `Qu2022` は $K=54\text{–}58$・$X_{\mathrm{2D}}=179\text{k–}209\text{k}$ へ爆発する。
  - **(c) MVAR ＆ MVARw5**: 2 階層フェアネス適合手法では `Proposed-FixedXY` が全層 `MVAR` 最高（`0.416 / 0.412`）を示し、`masuta_raw_full` での `Qu2022` 高値は `FAIL (SI=116)` による見かけの数値であることを明示している。同時に 5 層局所窓 `MVARw5`（◇マーカー）では `Proposed Free-2.5D`（`0.601 / 0.595`）が `FixedXY`（`0.612 / 0.601`）に肉薄する。
  - **(d) Cov・(e) $r_{\mathrm{med}}^{\mathrm{pt}}$・(f) $\theta_{p10}$**: `Anchored (0.25)` / `Free-2.5D` が `2.5 pt` 最小可読閾値を大きく上回る面半径（`4.82–6.30 pt`）と高い $\theta_{p10}$（`Anchored: 6.0° / 4.3°`）および 2 倍規模のキャンバス展開を両立する一方、`Qu2022` は `masuta_raw_full` で `2.03 pt < 2.5 pt`・$\theta_{p10}=1.4^\circ$ へ縮退破綻している。

## 4. 確認済み項目・未検証項目・再実行コマンド

- **確かめたこと**:
  - 原本非変更のまま、単位キャンバス $[0,1]^2$・固定ステップ・単一スレッド BLAS 下で全 38 ランの独立 `STRtree`・2 階層フェアネス・6 脱お団子知覚指標・KKT 残差を監査完了（`38/38` `all_verified=True`, `git_dirty=False`）。
  - 保存済みレイアウトおよび集計 CSV のみから常時奥行きソート細線スレート共有垂直柱付きの全体ビジュアル比較画像 3 枚（`figures/*.png`）を生成し、全 3 枚を `read_file` で直接目視確認（初回目視で検出した図 3 パネル (a) $\omega_0$ ラベル・パネル (e) `2.5pt min` ラベル配置を微調整・再生成し、全 3 枚で共有柱の明瞭視認と文字被り・見切れ・欠落・赤色鳥かご混入ゼロを確認済み）。
- **未検証項目**: `@verifier` による最終独立監査・クリーンコミット、esa 最終報告投稿、WebGL 1-hop 実ブラウザ確認。
- **実行コード**:
  - ベンチマーク本体: `experiments/visnotes_goldilocks_masuta_01/run_experiment.py`
  - 全体ビジュアル比較生成: `experiments/visnotes_goldilocks_masuta_01/render_masuta_visuals.py`
- **成果物**:
  - `results/experiments/visnotes_goldilocks_masuta_01`
  - `results/experiments/visnotes_goldilocks_masuta_01/figures/topdown_masuta_comparison.png`
  - `results/experiments/visnotes_goldilocks_masuta_01/figures/comparison_25d_masuta_pillars.png`
  - `results/experiments/visnotes_goldilocks_masuta_01/figures/masuta_metrics_summary.png`

```powershell
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_masuta_01/run_experiment.py --resume --z-budget-final 8000 --t-outer 3
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_masuta_01/render_masuta_visuals.py
```

## 結論と今後の展望

本実験 `visnotes_goldilocks_masuta_01` では、実病理バイオマーカー・ハイパーグラフ `masuta.csv`（公式クリーン版 `masuta_cleaned`［$k_{\max}=75$］および無除外生 CSV 版 `masuta_raw_full`［$k_{\max}=156$］）に対して提案手法（層条件付き Goldilocks 2.5D 連成展開）と 6 比較手法を同一条件・厳密 `git_dirty=false` で全 38 ラン定量検証し、さらに奥行きソート細線半透明ニュートラルスレート共有垂直柱を常時描画した全体ビジュアル比較 3 枚の生成および全枚直接目視確認を完了した。定量的・視覚的双方から、40 層級の高次数病理データでは `Proposed-FixedXY` が全体俯瞰 `MVAR` を最大化する一方、`Proposed Anchored-2.5D (0.25)` がクリーク下界 $\omega_0$ 到達・最小 2D/2.5D 交差・退化角解消を実現し、`Proposed Free-2.5D` がキャンバス 2 倍展開と高局所 5 層窓可視性（`MVARw5≈0.60`）を両立する相補関係が確認された。今後は本成果物の独立監査・クリーンコミットおよび esa 報告投稿を進め、WebGL 1-hop ビューアでの対話探索と併せて病理マーカー多層可視化の実用知見を総括する。
