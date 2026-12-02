# visnotes_revision_bench_01: 改訂 2.5D ポリゴン層割り当てソルバーと公開・クリーン・臓器別 8 入力ベンチマーク

## 1. 実験の目的と改修点

実験 ID: `visnotes_revision_bench_01`。VisNotes 原稿の改訂に向け、2.5D ポリゴン層割り当てソルバー `solve_layers_compact.py`（および `native/compact_search.cpp`）の探索品質と幾何品質の改修、ならびに公開・病理クリーン・臓器別サブグラフの計 8 入力による定量ベンチマークを実施した。

主な改修点は以下の通りである:
1. **適応的初期温度 $T_0$**: 過大な初期温度式を改め、初期近傍サンプルの $\Delta > 0$ 分布から目標初期受理率 `0.20` となる $T_0$ を自動校正。
2. **warm-start と自由辺更新の改善**: 探索中の毎手空層詰めによる余剰層潰しを廃止し、定期的な自由辺座標降下・ブロック移動および合法 `move` 抽出を導入。
3. **視点不変な 3D 柱貫通ペナルティ $P(z)$ と Z 反転整列**: 各共有頂点の $(x_v, y_v)$ を厳密内部に含む非所属有効面集合 $N(v)$ を Shapely `STRtree` で前計算し、柱区間 $[z_{\min}, z_{\max}]$ を貫通する非所属面数 $P(z)$ を複合目的 $\min\; B + \alpha F_{\mathrm{scaled}} + \gamma P(z)$ に組み込んだ。さらに $K, B, F_{\mathrm{scaled}}, P(z)$ を厳密不変に保つ Z 反転（$z \to K-1-z$）により大面積・高次数面を下層へ整列した。
4. **データセット整備と座標修復**: 公開 DBLP 2 種（`dblp_tvcg`, `dblp_tpami`）に加え、12 連結成分が横一直線に伸びていた Marseille（縦横比 `200.5:1`）を成分内形状完全保存（最大距離誤差 `4.09e-14`）・重なりグラフ $C$ 不変のまま 4×3 格子配置へ修復した `marseille_fixed`（`1.37:1`）、`masuta.csv` からメタ 4 行分離・文字化け/日付化修復・表記ゆれ統合を施した `cleaned_masuta`、および臓器別サブグラフ 3 種（`organ_hematolymphoid`, `organ_urologic`, `organ_gynecologic`）を構築した。

## 2. 実験条件と検証状況

- **入力（8 種類）**: `dblp_tvcg` ($1008$ 頂点, $429$ 辺), `dblp_tpami` ($314, 126$), `marseille_fixed` ($137, 126$), `cleaned_masuta` ($454, 375$), `organ_hematolymphoid` ($22, 24$), `organ_urologic` ($57, 31$), `organ_gynecologic` ($57, 41$), `original` ($627, 383$, 旧データ参考)。全入力で `reg = 1e-5`・同一 XY 座標・境界頂点順を共有。
- **比較条件・予算**:
  - 決定的手法（各 1 回）: `greedy-input`, `greedy-size`, `greedy-degree`, `dsatur`
  - 提案法（`anneal`, `alpha=0.25`, `z-align` 有効, seeds `0..4`）: `proposed_gamma0` ($\gamma=0$), `proposed_gamma025` ($\gamma=0.25$), `proposed_gamma10` ($\gamma=1.0$)
  - 追加対照（`dblp_tvcg` のみ）: `proposed_alpha1_gamma025` ($\alpha=1.0, \gamma=0.25$, seeds `0..4`)、`tree_sa` (`solve_layers_tree.py`, 30s 上限, seeds `0..2`)
  - 単一スレッド（`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`）・逐次実行・native バックエンド（157 件）＋木 SA（3 件）、共通予算 `max_iterations = 20,000`・壁時計上限 `45.0s`/ケース（全体予算 `1200.0s`、実測 `695.73s`）。
- **独立検証と終了理由**: **160 / 160 件すべて検証合格**（`complete = True`, `sources_unchanged = True`, 同層重なり制約違反全件 `0`）。終了理由は `initialization_only = 32`、`iteration_budget = 125`（SA 全件 45s 内で完走）、`time_budget_exhausted = 3`（`tree_sa` 3 件）。`z_inverted = True` となった 24 件を含め全件で独立 `STRtree` 再計算による指標一致を確認済み。

## 3. 定量ベンチマーク結果（中央値）

| 入力 | 条件 | $K$ | 柱総長 $B$ | $F_{\mathrm{scaled}}$ | 貫通数 $P(z)$ | Top-5 ハブ平均スパン | 最悪スパン | 実行時間 (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tvcg` | `greedy-input` / `greedy-size` / `dsatur` | 10 / 10 / 10 | 704 / 682 / 675 | 860.56 / 897.52 / 703.28 | 81 / 77 / 79 | 6.2 / 6.2 / 6.2 | 9 / 9 / 9 | 3.02 / 2.73 / 3.72 |
| `dblp_tvcg` | `proposed_gamma0` / `gamma025` / `gamma10` | 10 / 10 / 10 | 386 / 386 / 400 | 353.27 / 375.66 / 365.72 | 20 / 19 / 13 | 5.4 / 6.0 / 5.0 | 7 / 7 / 7 | 3.77 / 2.78 / 2.52 |
| `dblp_tvcg` | `proposed_alpha1_gamma025` / `tree_sa` (30s) | 10 / 13 | 399 / 686 | 283.56 / 460.62 | 18 / 44 | 5.0 / 5.0 | 7 / 8 | 2.84 / 32.28 |
| `dblp_tpami` | `greedy-input` / `dsatur` / `proposed_gamma025` | 3 / 3 / 3 | 23 / 26 / 20 | 18.00 / 22.50 / 11.75 | 0 / 0 / 0 | 1.6 / 1.6 / 1.6 | 2 / 2 / 2 | 2.38 / 2.14 / 1.98 |
| `marseille_fixed` | `greedy-degree` / `dsatur` / `proposed_gamma025` | 35 / 34 / 34 | 1088 / 989 / 331 | 5296.48 / 4864.08 / 636.52 | 0 / 0 / 0 | 13.4 / 13.4 / 7.6 | 32 / 33 / 18 | 2.08 / 2.30 / 2.20 |
| `cleaned_masuta` | `greedy-degree` / `dsatur` / `proposed_gamma025` | 42 / 40 / 40 | 8934 / 9142 / 5404 | 8229.57 / 8640.53 / 3603.62 | 2477 / 2439 / 1371 | 34.4 / 34.4 / 30.6 | 41 / 39 / 37 | 2.73 / 3.00 / 3.50 |
| `cleaned_masuta` | `proposed_gamma0` / `proposed_gamma10` | 40 / 40 | 5473 / 5493 | 3615.75 / 3791.94 | 1434 / 1326 | 29.4 / 30.8 | 38 / 39 | 3.41 / 3.30 |
| `organ_hematolymphoid` | `greedy-size` / `dsatur` / `proposed_gamma025` | 10 / 10 / 10 | 108 / 117 / 80 | 105.00 / 119.70 / 72.98 | 4 / 10 / 2 | 6.6 / 7.2 / 6.6 | 9 / 9 / 9 | 1.80 / 1.73 / 2.97 |
| `organ_urologic` | `greedy-size` / `dsatur` / `proposed_gamma025` / `gamma10` | 10 / 10 / 10 / 10 | 218 / 221 / 169 / 170 | 138.03 / 152.07 / 84.24 / 85.10 | 28 / 39 / 13 / 9 | 7.6 / 7.8 / 6.2 / 6.4 | 9 / 9 / 7 / 7 | 2.17 / 1.89 / 1.94 / 2.13 |
| `organ_gynecologic` | `greedy-degree` / `dsatur` / `proposed_gamma025` | 14 / 14 / 14 | 360 / 361 / 251 | 296.70 / 306.40 / 178.54 | 38 / 39 / 13 | 9.4 / 9.0 / 8.4 | 13 / 13 / 11 | 2.00 / 1.81 / 2.86 |
| `original` (参考) | `greedy-degree` / `dsatur` / `proposed_gamma025` | 41 / 39 / 39 | 9117 / 9013 / 5519 | 7706.17 / 7375.94 / 3338.68 | 2547 / 2544 / 1395 | 35.4 / 32.2 / 30.2 | 40 / 38 / 37 | 5.30 / 4.08 / 4.14 |

## 4. 図版と視覚的確認

![fig1_teaser_1hop.png](https://img.esa.io/uploads/production/attachments/8704/2026/12/02/164589/322d2f69-a983-43ca-a215-7398bdad88da.png)
**Fig. 1**　DBLP TVCG の注目ハブ `Min Chen (V103)`（12 接続辺＋60 文脈辺）における 1-hop Focus+Context 比較（Planar 2D vs First-fit vs 提案法 $\gamma=0.25$, seed 4）。全体の柱総長 $B$ が `704 → 391 (-44.5%)`、3D 柱貫通数 $P(z)$ が `81 → 19 (-76.5%)`、ハブ `V103` の層スパンが `9 (L0–L9) → 2 (L1–L3, -77.8%)` へ削減された。

![viewer_dblp_v103_comparison.png](https://img.esa.io/uploads/production/attachments/8704/2026/12/02/164589/384bec8c-8ed7-44cb-aa48-1875223be525.png)
**Viewer 比較（Three.js 実レンダリング）**　Fig. 1 と同一データ（`dblp_tvcg`, 注目頂点 `V103 Min_Chen`, light テーマ・1-hop Focus+Context）における Three.js ビューアの比較キャプチャ（`greedy-input` `Span 9` vs `proposed_gamma025/seed-4` `Span 2`）。

![fig2_benchmark_comparison.png](https://img.esa.io/uploads/production/attachments/8704/2026/12/02/164589/bf67366e-47d7-4129-b158-857e17e54d19.png)
**Fig. 2**　公開・クリーン病理・臓器別・旧データ全体における `first-fit` 3 順、`DSatur`、提案法（$\gamma \in \{0, 0.25, 1.0\}$）の層数差 $\Delta K$、総柱長 $B$（最良 first-fit 比）、3D 柱貫通数 $P(z)$、および実行時間の比較。全データで `DSatur` 以下の層数を保ちつつ $B$（最良 first-fit 比 `30.4–87.0%`；`marseille_fixed` 除く 7 入力で `56.6–87.0%`）と $P(z)$ を大幅に削減し、1 ケースあたり実行時間の中央値は全 8 入力で `1.8–7.8s`（7 新入力では `1.8–3.8s`、$\gamma=0.25/1.0$ では `1.9–4.1s`）で完了した。

![fig3_penetration_pareto.png](https://img.esa.io/uploads/production/attachments/8704/2026/12/02/164589/052d03d1-f06e-4eaf-be72-aa0d81c3c37c.png)
**Fig. 3**　$\gamma \in \{0, 0.25, 1.0\}$ に伴う柱長 $B$ と 3D 貫通数 $P(z)$ のパレート推移、および正射影カメラ仰角 `35° / 75° / 90°` の比較。`90°`（真上）は Z 非依存（交差対数・多重被覆が不変、投影柱長 `0.0 px`）であり、`35°`・`75°` では $\gamma=0.25$ が $B$ 悪化をほぼ招かず（`dblp_tvcg`: `386→386`、`cleaned_masuta`: `5473→5404`）$P(z)$ と投影柱長を大きく抑えている。

![fig4_organ_and_marseille_gallery.png](https://img.esa.io/uploads/production/attachments/8704/2026/12/02/164589/f98c952e-4f06-4727-8830-b16620121096.png)
**Fig. 4**　Marseille 座標崩壊修復（`200.5:1 → 1.37:1`）と臓器別サブグラフ 3 種（Hematolymphoid, Urologic, Gynecologic）の全体・1-hop 2.5D 比較ギャラリー。修復後の Marseille では `B: 1088 → 331`（代表例 `seed 0: 317`）へ大幅に圧縮され、臓器別 3 種でも代表配置（`seed 0`）にて `B`（`108→80`, `218→166`, `360→253`；5-seed 中央値は `80`, `169`, `251`）と `P(z)`（`seed 0`: `4→2`, `28→13`, `38→14`；5-seed 中央値は `2`, `13`, `13`）の低減を確認した。

## 5. 実行コード・成果物参照

- 実験実行コード: `experiments/visnotes_revision_bench_01/run_experiment.py`
- 図版生成・撮影コード: `experiments/visnotes_revision_01/render/generate_fig1_teaser.py`, `experiments/visnotes_revision_bench_01/plot_results.py`, `experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs`
- 結果・集計・図版一式: `results/experiments/visnotes_revision_bench_01/{manifest.json, summary.json, summary.csv, cases/, figures/, report.md}`
- Viewer 実レンダリング比較画像: `results/experiments/visnotes_revision_bench_01/figures/viewer_dblp_v103_comparison.png`（`dblp_tvcg` の `greedy-input` vs `proposed_gamma025/seed-4` で実ブラウザ撮影済み）
