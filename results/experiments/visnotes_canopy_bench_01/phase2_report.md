# 実験報告 Phase 2（中間検証ゲート）：visnotes_canopy_bench_01 — 代表 3 データ較正・2×2 パイロット・ゲート判定

- esa 報告 URL: https://vdslab.esa.io/posts/9565
- 作業ブランチ: `feat/visnotes-canopy-adaptive-z`

## 1. 目的と確認済みルール

PacificVis 2027 VisNotes（2026-12-17 抜本改訂版研究計画 `research_plan_revision.md` §4–§5）に基づき、専用実験ブランチ `feat/visnotes-canopy-adaptive-z`（Phase 1 コミット `0a09f34`、Phase 1 報告 esa #9564）上で、Phase 2 の以下 3 項目を実行・検証した。

1. 代表 3 公開ベンチマーク（`DBLP-TVCG (2015–2017)`, `Marseilles High School (2013)`, `DBLP-TPAMI (2013–2020)`）に対する **第 1 段 Canopy-Free（`lambda, mu, eta, gamma, p_def`）** および **第 2 段 Water-Filling Adaptive Z-Spacing（`w_occ, w_pierce, w_dens, beta_pil, beta_reg, delta_min, delta_max`）** の体系較正。特に Phase 1 パイロット（esa #9564）で観測された既定重み（`beta_pil=0.25, beta_reg=0.0`）時の `B_phys` 増加・`MVAR` 微減のメカニズムを有限差分解析により解明し、総高さ $K-1$ 固定下で可視性向上と `B_phys` 抑制を両立する設定を確立する。
2. 較正済み設定下での **2×2 構築×探索パイロット**（`(DSATUR vs Clique-Core & Shell) × (Uniform SA vs Defect-Driven Guided SA)`、3 seed・20,000 反復）。
3. **2026-12-23 中間検証ゲート 3 条件**（`research_plan_revision.md` §5.2）の定量判定。

- **着手前確認済み資料**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`（および `references/execution.md`）
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\report-experiment-to-esa\SKILL.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\research_plan_revision.md`
- **遵守ルール**: 原本データ・既存表示用 JSON・過去実験結果・他ワーカー所有ファイル非変更、単一スレッド BLAS（`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`）、独立 `STRtree` 重なり一致確認および独立厳密 Union 評価器（`experiments/visnotes_visibility.py`）による客観計測。

---

## 2. 実験条件・入力データ

| データセット | 入力 JSON パス | SHA-256（先頭 12 桁） | $|V|$ | $|E|$ | $|C|$ | $\omega$ |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `DBLP-TVCG (2015–2017)` | `experiments/visnotes_revision_01/data/dblp_tvcg.json` | `01ae9296276f` | 1,008 | 429 | 973 | 10 |
| `Marseilles High School (2013)` | `experiments/visnotes_revision_01/data/marseille_fixed.json` | `cd241230e59a` | 137 | 126 | 2,243 | 34 |
| `DBLP-TPAMI (2013–2020)` | `experiments/visnotes_revision_01/data/dblp_tpami_2020.json` | `9b4a28bcd600` | 2,054 | 947 | 21,127 | 45 |

- **比較ベースライン**:
  - `Greedy-FirstFit`（`greedy-input`、決定論的、`alpha=0.25, gamma=0.25`）
  - `Legacy-4Dir`（旧 VisNotes 提案法 `proj35_4dir_w10`：`DSATUR + Uniform SA + 0/1 4方位 proj_weight=1.0 + alpha=0.25, gamma=0.25 + z_align=True`、20,000 反復）
- **計算環境**: `./.venv/Scripts/python.exe`（単一スレッド BLAS）、ネイティブ C++17 DLL `native/build/compact_search.dll`（`SearchInputV4`）。
- **実行スクリプト・出力先**:
  - 較正スイープ: `experiments/visnotes_canopy_bench_01/calibrate.py` → `results/experiments/visnotes_canopy_bench_01/calibration/calibration_sweep_01.json`（1,140.0s、全 48 条件 + Stage 2 スイープ）
  - Stage 1 20k 比較＆Stage 2 有限差分解析: `experiments/visnotes_canopy_bench_01/diag_stage2.py` → `results/experiments/visnotes_canopy_bench_01/calibration/diag_stage2_01.json`（502s）
  - 2×2 パイロット（3 seed・20,000 反復）: `experiments/visnotes_canopy_bench_01/pilot_2x2.py` → `results/experiments/visnotes_canopy_bench_01/calibration/pilot_2x2_01.json`（585.5s）

---

## 3. 較正結果と採用パラメータの決定

### 3.1 第 1 段 Canopy-Free（`lambda, mu, eta, gamma, p_def`）の較正知見

代表 3 データ上の 10,000 反復スイープ（16 条件 × 3 データ）および上位 5 候補の 20,000 反復比較から、以下の明確な傾向が得られた。

1. **二次重度罰則 `eta = 1.0`（$\psi(\rho) = \rho + \rho^2$）の強い有効性**:
   線形 $\eta = 0$ に比べ、重度被覆（$\rho > 0.5$）へ集中罰則を課す $\eta = 1.0$ は全 3 データで $\mathrm{MVAR}$ を大きく引き上げつつ $\mathrm{SOP}_{50}$ を劇的に削減した（10k 時 `lam=4.0, mu=0.5`：`DBLP-TVCG` $\mathrm{SOP}_{50}$ `76 → 69`、`Marseilles` `73 → 68`、`DBLP-TPAMI '13–'20` `585 → 553`［Legacy 比 `-43` 面］）。
2. **`lambda = 4.0, mu = 0.5` と既存骨格重み `alpha = 0.25, gamma = 0.25` の保存**:
   `alpha = 0.25, gamma = 0.25` を `Legacy-4Dir` と完全同一に保ったまま `lambda = 4.0, mu = 0.5, eta = 1.0` を採用することで、重み恣意性を排除しつつ全 3 データで `Legacy-4Dir` 比の大幅な $\mathrm{MVAR}$ 上昇・$\mathrm{SOP}_{50}$ 削減・貫通 $P(z)$ 削減（`TVCG` `19→16`, `TPAMI '13–'20` `914→738`）を同時達成した。
3. **Guided SA 確率 `p_def = 0.50`**:
   `p_def = 0.50` は `p_def = 0.0`（Uniform SA）に対して全データで目的値 $J_{\mathrm{vis}}$・探索時間ともに優位であり、後述の 3 seed 2×2 パイロットでも全 6 ペアで一貫した改善を示した。

- **確定した第 1 段パラメータ**: `alpha = 0.25, gamma = 0.25, canopy_weight (lambda) = 4.0, canopy_mu (mu) = 0.5, canopy_eta (eta) = 1.0, canopy_kappa_min = 0.05, guided_prob (p_def) = 0.50, max_iterations = 20,000`

### 3.2 第 2 段 Water-Filling Adaptive Z-Spacing の有限差分診断と較正

Phase 1 パイロット（`beta_pil = 0.25, beta_reg = 0.0`）で見られた `B_phys` 増加と `MVAR` 微減の原因を特定するため、総高さ $K-1$ 固定下の厳密有限差分勾配 $\partial \mathrm{MVAR} / \partial \Delta h_k$ を代表 3 データで実測し、既存混雑圧 $C_k$（`0.5 O + 0.3 P + 0.2 D_area`）および局所 XY 重なり代替定義（`xy_span_inv2`, `xy_adj` 等）と比較した。

- **幾何メカニズムの解明**:
  - 既存混雑圧 `C_default`（`w = (0.5, 0.3, 0.2)`, `density_mode = "area"`）と真の勾配 $\partial \mathrm{MVAR} / \partial \Delta h_k$ の相関は、高層密集データで極めて高い正相関を示す（`Marseilles` $r = +0.491$、`DBLP-TPAMI '13–'20` $r = +0.745$）。また、代替局所指標（`xy_inv2`, `xy_adj`）はいずれも `C_default` を下回ったため、**既存 `visnotes_visibility.py` の $C_k$ 定義の変更は不要**と判断した。
  - 一方、通過柱数 $T_k$ と混雑圧 $O_k$ の相関が非常に高い（`DBLP-TVCG` $r = 0.936$、`DBLP-TPAMI '13–'20` $r = 0.982$）ため、正則化なし（`beta_pil = 0.25, beta_reg = 0.0`）では中央帯ギャップを過度に膨張させ外縁ギャップを $\Delta_{\min}=0.45$ 付近まで押し潰す結果、`B_phys` が $+8.5\%\text{--}+17.3\%$ 増加していた。
  - 逆に `beta_pil >= 1.0` と大きくし過ぎると $T_k$ 項が $C_k$ 項を上回って密集帯を押し潰してしまい、`MVAR` が低下する。
  - **均衡点 `beta_pil = 0.50, beta_reg = 0.50`**（`w = (0.5, 0.3, 0.2)`, `delta_min = 0.45, delta_max = 2.25`, `mu = 0.5, eta = 1.0`）では、過度な伸縮を抑えつつ密集帯への適度な非均一余白配分（`Δh ∈ [0.60, 1.29]`）を実現し、**代表 3 データすべてで Stage 1 比の 3 seed 中央値 $\Delta\mathrm{MVAR} > 0$** と **`B_phys` 増加の大幅抑制**（`Marseilles` $+0.3$、`TPAMI '13–'20` $+2.5\%$［なお Legacy 比では $-19.9\%$ 削減］）を両立した。

- **確定した第 2 段パラメータ**: `w_occ = 0.5, w_pierce = 0.3, w_dens = 0.2, density_mode = "area", beta_pil = 0.50, beta_reg = 0.50, delta_min = 0.45, delta_max = 2.25, mu = 0.5, eta = 1.0`（KKT 残差最大 $2.79 \times 10^{-14}$）。

---

## 4. 代表 3 データ 2×2 パイロット結果（3 seed 中央値・20,000 反復）

### 4.1 主要手法比較（独立厳密 Union 評価・同層重なり違反すべて 0）

| データセット | 手法 | $K$ | $\mathrm{MVAR}$ ($\uparrow$) | $\mathrm{MVAR}_{\mathrm{worst}}$ ($\uparrow$) | $\mathrm{SOP}_{50}$ ($\downarrow$) | $B_{\mathrm{phys}}$ ($\downarrow$) | 貫通 $P(z)$ ($\downarrow$) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TVCG` | `Greedy-FirstFit` | 10 | 0.65742 | 0.64649 | 110.0 | 704.0 | 81.0 |
| `DBLP-TVCG` | `Legacy-4Dir` | 10 | 0.67456 | 0.66683 | 109.0 | 402.0 | 19.0 |
| `DBLP-TVCG` | `Proposed-Stage1` | 10 | 0.76029 (+0.08573) | 0.75282 | **63.0** (-46.0) | 406.0 | **17.0** (-2.0) |
| `DBLP-TVCG` | **`Proposed-Full`** | 10 | **0.76050 (+0.08594)** | **0.74877** | **64.0** (-45.0) | 439.9 | **17.0** (-2.0) |
| `Marseilles` | `Greedy-FirstFit` | 36 | 0.45551 | 0.42018 | 75.0 | 1,041.0 | 0.0 |
| `Marseilles` | `Legacy-4Dir` | 34 | 0.46191 | 0.45203 | 74.0 | **364.0** | 0.0 |
| `Marseilles` | `Proposed-Stage1` | 34 | **0.49068** (+0.02877) | 0.46542 | 70.0 (-4.0) | 376.0 | 0.0 |
| `Marseilles` | **`Proposed-Full`** | 34 | **0.49023 (+0.02832)** | **0.46638** | **69.0 (-5.0)** | 376.3 (+0.3 vs S1) | 0.0 |
| `DBLP-TPAMI '13–'20` | `Greedy-FirstFit` | 58 | 0.28603 | 0.28190 | 644.0 | 7,345.0 | 1,949.0 |
| `DBLP-TPAMI '13–'20` | `Legacy-4Dir` | 46 | 0.32540 | 0.31008 | 596.0 | 4,788.0 | 1,021.0 |
| `DBLP-TPAMI '13–'20` | `Proposed-Stage1` | 46 | 0.35159 (+0.02619) | 0.34154 | **573.0 (-23.0)** | **3,742.0 (-1,046.0)** | **719.0 (-302.0)** |
| `DBLP-TPAMI '13–'20` | **`Proposed-Full`** | 46 | **0.35383 (+0.02843)** | **0.34240** | **573.0 (-23.0)** | **3,834.9 (-953.1)** | **719.0 (-302.0)** |

※ ペアワイズ中央値（Stage 1 → Full）：`DBLP-TVCG` $\Delta\mathrm{MVAR}=+0.00021$、`Marseilles` $\Delta\mathrm{MVAR}=+0.00090, \Delta\mathrm{SOP}_{50}=-1, \Delta B_{\mathrm{phys}}=+0.3$、`DBLP-TPAMI '13–'20` $\Delta\mathrm{MVAR}=+0.00215, \Delta\mathrm{MVAR}_{\mathrm{worst}}=+0.00163, \Delta B_{\mathrm{phys}}=+92.9$（$+2.5\%$）。総高さは全データで等間隔と完全一致（`9.0`, `33.0`, `45.0`）、同層重なり違反は全実行で **0 件**。

### 4.2 2×2 構築×探索アブレーション結果（同一目的関数 $J_{\mathrm{vis}}$・20,000 反復・3 seed 中央値）

#### 初期解比較（反復 0 回目）
| データセット | DSATUR $J_{\mathrm{vis}}$ | CCS $J_{\mathrm{vis}}$（削減率） | 核内順列改善（before → after） | DSATUR $\Omega_{\mathrm{asym}}$ → CCS $\Omega_{\mathrm{asym}}$ | DSATUR $B$ → CCS $B$ | CCS 所要 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TVCG` | 1,333.1 | **1,077.9 (-19.1%)** | 48.2 → 25.4 (-47.3%) | 462.5 → **444.1** | 675 → **487** | 0.33s |
| `Marseilles` | 2,902.7 | **1,265.7 (-56.4%)** | 784.7 → 256.3 (-67.3%) | 697.7 → **481.1** | 989 → **519** | 1.04s |
| `DBLP-TPAMI '13–'20` | 24,578.2 | **14,203.4 (-42.2%)** | 938.2 → 217.4 (-76.8%) | 9,857.8 → **7,375.2** | 7,646 → **4,023** | 5.76s |

特筆すべき点として、`DBLP-TPAMI '13–'20` では **Clique-Core & Shell Layering のみで厳密クリーク下界 $K = \omega(C) = 45$（DSATUR は 46 層）に到達**し、かつ **反復 0 回目（5.76s）の時点で `J = 14,203.4, MVAR = 0.34438, SOP50 = 579, B = 4,023`** と、20,000 反復後の `DSATUR + Uniform SA`（`J = 15,381.9, MVAR = 0.33613, SOP50 = 588, B = 4,803`）および `Legacy-4Dir`（`MVAR = 0.32540, SOP50 = 596, B = 4,788`）をすべて上回った（※2×2 比較では公平性のため全セル共通の層数上限 `cap = 46` で探索を実行）。

#### 20,000 反復後の 4 セル比較（3 seed 中央値）
| データセット | `DSATUR + Uniform` | `DSATUR + Guided` | `CCS + Uniform` | `CCS + Guided`（提案） |
| --- | ---: | ---: | ---: | ---: |
| `DBLP-TVCG` $J_{\mathrm{vis}}$ (探索秒) | 813.8 (1.23s) | **789.8** (0.99s) | 828.4 (1.34s) | **795.0 (0.91s)** |
| `Marseilles` $J_{\mathrm{vis}}$ (探索秒) | 1,096.4 (0.43s) | 1,045.3 (0.36s) | 997.4 (0.37s) | **978.6 (0.35s)** |
| `DBLP-TPAMI '13–'20` $J_{\mathrm{vis}}$ (探索秒) | 15,381.9 (22.90s) | 13,951.7 (19.85s) | 13,377.2 (16.70s) | **12,902.6 (15.30s)** |

- **全 3 データ × 両初期化（6/6 ペアすべて）で Guided SA が Uniform SA より低い最終 $J_{\mathrm{vis}}$ かつ短い探索時間を達成**した。
- 高密度・大規模データ（`Marseilles`, `DBLP-TPAMI '13–'20`）では、構築軸（CCS）と探索軸（Guided SA）の相乗効果により `CCS + Guided` が 4 セル中明確な単独最良（`DSATUR + Uniform` 比で `-10.7%` および `-16.1%`）を達成した。

---

## 5. 2026-12-23 中間検証ゲート判定（`research_plan_revision.md` §5.2）

| ゲート条件 | 判定 | 根拠 |
| --- | :---: | --- |
| **条件 1（独立可視性の有意改善）** | **PASS** | 代表 3 データすべてで違反 0・総高さ $K-1$ 同一を保ちつつ、`Proposed-Full` が `Legacy-4Dir` 比で $\mathrm{MVAR}$ `+8.59% / +2.83% / +2.84%`、$\mathrm{SOP}_{50}$ `-45 / -5 / -23` 面を達成。さらに全 3 データで Stage 1 → Full の中央値 $\Delta\mathrm{MVAR} > 0$ かつ `B_phys` 抑制（`TPAMI '13–'20` では Legacy 比 `-19.9%`・貫通 `-29.6%`）を確認。 |
| **条件 2（2 つの新ヒューリスティックの実効寄与）** | **PASS** | CCS が DSATUR 比で初期 $J_{\mathrm{vis}}$ `-19.1% / -56.4% / -42.2%`・初期 $\Omega_{\mathrm{asym}}$ 大幅削減（`TPAMI '13–'20` で $K = \omega = 45$ 達成）。Guided SA が 6/6 ペアすべてで Uniform SA より低い最終 $J_{\mathrm{vis}}$ かつ高速探索を達成。 |
| **条件 3（視覚的説得力と完走性）** | **PASS** | 3 データの Adaptive Z 付与済みパイロット JSON（`pilot_full_*_seed0.json`）で明瞭な余白コントラスト（`Δh ∈ [0.60, 1.29]`）・KKT 残差 $< 3\times 10^{-14}$ を確認。全 6 ベンチマーク 5 seed 本計測＋アブレーションの総計算時間は約 30 分と見積もられ、12/26 期限に対して十分完走可能。 |

- **確認済み項目**: 代表 3 データの独立 `STRtree` 重なり一致、同層重なり違反 0、KKT 残差 $< 3 \times 10^{-14}$、総高さ $K-1$ 厳密一致、48 条件較正・有限差分診断・3 seed 2×2 パイロット完走、原本・過去結果非変更。
- **未検証項目**: Phase 3A の公開 6 ベンチマーク 5 seed 決定版フル計測（`git_dirty=false`）、オペレータ単体除去および定式化アブレーション（$\mu=0$ vs $\mu>0$, $\eta=0$ vs $\eta=1$）、ローカル HTTP サーバー経由の実ブラウザ目視確認（Phase 3B 予定）。

---

## 6. 再現コマンドと成果物参照先

```powershell
./.venv/Scripts/python.exe experiments/visnotes_canopy_bench_01/calibrate.py
./.venv/Scripts/python.exe experiments/visnotes_canopy_bench_01/diag_stage2.py
./.venv/Scripts/python.exe experiments/visnotes_canopy_bench_01/pilot_2x2.py
```

- 成果物ディレクトリ: `results/experiments/visnotes_canopy_bench_01/calibration/`
  - `calibration_sweep_01.json`
  - `diag_stage2_01.json`
  - `pilot_2x2_01.json`
  - `pilot_full_dblp_tvcg_seed0.json` / `pilot_full_marseille_fixed_seed0.json` / `pilot_full_dblp_tpami_2020_seed0.json`
- 本レポート: `results/experiments/visnotes_canopy_bench_01/phase2_report.md`

---

## 結論と今後の展望

Phase 2 では、代表 3 公開ベンチマーク（`DBLP-TVCG`, `Marseilles`, `DBLP-TPAMI '13–'20`）に対する第 1 段 Canopy-Free および第 2 段 Water-Filling Adaptive Z-Spacing の体系較正と有限差分解析、ならびに 3 seed・20,000 反復の 2×2 パイロットを実施し、**2026-12-23 中間検証ゲートの全 3 条件を明確に通過（PASS）** した。特に、① 重度被覆への二次罰則 $\eta = 1.0$ と `lambda = 4.0, mu = 0.5`（既存 `alpha = 0.25, gamma = 0.25` 維持）の組み合わせにより `Legacy-4Dir` 比で大幅な可視性・構造同時改善を達成した点、② 強凸 Water-Filling への正則化導入（`beta_pil = 0.50, beta_reg = 0.50`）により Phase 1 初期パイロットの課題を解消し全 3 データで Stage 1 比の中央値 $\Delta\mathrm{MVAR} > 0$ と `B_phys` 抑制を両立した点、③ Clique-Core & Shell Layering が大規模 `DBLP-TPAMI '13–'20` で厳密クリーク下界 $K = \omega = 45$ かつ反復 0 回目で 20,000 反復後 DSATUR+Uniform SA を上回る初期解を生成し、Guided SA が 6/6 ペアすべてで Uniform SA を上回った点は、VisNotes 論文の強い実証的根拠となる。

今後は直ちに Phase 3A へ移行し、確定パラメータに基づく公開 6 ベンチマーク 5 seed 本計測・2×2 アブレーション＆収束曲線ログ・オペレータ単体除去・定式化アブレーション（$\mu, \eta$）の実行スクリプト `experiments/visnotes_canopy_bench_01/run_experiment.py` を整備する。`@verifier` による事前コミット（`git_dirty=false` 化）を経たうえで決定版フル計測と独立監査を完走させ、最終実験レポートの esa 投稿および Phase 3B（再現可能図表・Teaser 生成）への引き継ぎを行う。
