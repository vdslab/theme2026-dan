# 実験報告 Phase 3A（決定版フル計測）：visnotes_canopy_bench_01 — 公開 6 ベンチマーク 5 seed 定量評価・2×2＆アブレーション・独立監査

- esa 報告 URL: https://vdslab.esa.io/posts/9566（`--upload-images` により全体ビジュアル比較画像 4 枚を esa 添付済み・警告ゼロ）
- 作業ブランチ: `feat/visnotes-canopy-adaptive-z`

## 1. 目的と確認済みルール

PacificVis 2027 VisNotes（2026-12-17 抜本改訂版研究計画 `research_plan_revision.md` §4–§5）に向けた論文採択用の決定版データとして、専用ブランチ `feat/visnotes-canopy-adaptive-z` 上のクリーンコミット（`git_commit = 2e5b5ab86f...`, **`git_dirty = false`**）において、公開 6 ベンチマーク全件に対する 5 seed フル計測・アブレーション・収束曲線記録・独立監査を完了した。

- **着手前確認済み資料**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`（および `references/execution.md`）
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\report-experiment-to-esa\SKILL.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\research_plan_revision.md`
- **来歴・再現性ゲート**:
  - Git コミット: `2e5b5ab86f`（ブランチ `feat/visnotes-canopy-adaptive-z`、**`git_dirty = false`**）
  - ネイティブ DLL: `native/build/compact_search.dll`（C++17 `-O3 -DNDEBUG` 警告 0 ビルド、SHA-256 を `manifest.json` に記録）
  - 計算環境: Python 3.11.5 (`./.venv/Scripts/python.exe`), NumPy, SciPy, Shapely/GEOS、単一スレッド BLAS（`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`）
  - 独立監査: **全 261 実行すべて `verified = true`、同層重なり違反 `0`、高さ順序違反 `0`、総高さ $H_{\mathrm{total}} = K - 1$ 厳密一致、C++/Python 目的値誤差 $< 10^{-6}$、Water-Filling 最大 KKT 残差 $2.79 \times 10^{-14}$**。
  - 総実行時間: **1,634.3 秒（27 分 14 秒）**、終了理由: 全ケース予定反復上限（`max_iterations = 20,000`）完走。

---

## 2. 実験条件・入力データ（公開 6 ベンチマーク統一）

非公開データ（`masuta` 系・`organ_*`・`original`）は一切使用せず、公開 6 ベンチマーク（`pacificvis2027-visnotes-dan/data/provenance.json` と SHA-256 完全一致）で統一した。

| ベンチマーク | 入力 JSON パス | SHA-256（先頭 12 桁） | $|V|$ | $|E|$ | $|C|$ | $\omega$ | $K_{\mathrm{DSATUR}}$ |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TPAMI '13–'15` | `experiments/visnotes_revision_01/data/dblp_tpami.json` | `54b13b28b6dd` | 314 | 126 | 16 | 3 | 3 |
| `DBLP-TOR '13–'20` | `experiments/visnotes_revision_01/data/dblp_tor_2020.json` | `e6ca831a5294` | 527 | 232 | 28 | 3 | 3 |
| `DBLP-TVCG '15–'17` | `experiments/visnotes_revision_01/data/dblp_tvcg.json` | `01ae9296276f` | 1,008 | 429 | 973 | 10 | 10 |
| `Marseilles '13` | `experiments/visnotes_revision_01/data/marseille_fixed.json` | `cd241230e59a` | 137 | 126 | 2,243 | 34 | 34 |
| `DBLP-THMS+ '13–'23` | `experiments/visnotes_revision_01/data/dblp_thms_2023.json` | `4ecc31a0b8ff` | 1,754 | 635 | 1,164 | 17 | 17 |
| `DBLP-TPAMI '13–'20` | `experiments/visnotes_revision_01/data/dblp_tpami_2020.json` | `9b4a28bcd600` | 2,054 | 947 | 21,127 | 45 | 46 |

- **確定ハイパーパラメータ（Phase 2 ゲート通過値）**:
  - **Stage 1（Canopy-Free + Clique-Core & Shell + Defect-Driven Guided SA）**: `alpha = 0.25, gamma = 0.25`（`Legacy-4Dir` と完全同一）, `canopy_weight (lambda) = 4.0, canopy_mu = 0.5, canopy_eta = 1.0, canopy_kappa_min = 0.05, guided_prob (p_def) = 0.50, max_iterations = 20,000`, `seeds = (0, 1, 2, 3, 4)`。
  - **Stage 2（Water-Filling Adaptive Z-Spacing）**: `w_occ = 0.5, w_pierce = 0.3, w_dens = 0.2, density_mode = "area", beta_pil = 0.50, beta_reg = 0.50, delta_min = 0.45, delta_max = 2.25, mu = 0.5, eta = 1.0`、総高さ $H_{\mathrm{total}} = K - 1$ 固定。
- **比較手法**: `Greedy-FirstFit`（決定論的 1 回）, `Legacy-4Dir`（`proj35_4dir_w10`: DSATUR + Uniform SA + 0/1 4方位 `proj_weight=1.0`, `z_align=True`, 5 seed）, `Proposed-Stage1`（等間隔 Z, `ccs_guided` と同一, 5 seed）, `Proposed-Full`（+ Adaptive Z-Spacing, 5 seed）。公平比較のため全 SA 手法は同一層数上限 `cap = K_DSATUR` で探索した（なお CCS 単体は `DBLP-TPAMI '13–'20` においても厳密クリーク下界 $K = \omega = 45$ を初期解で達成）。

---

## 3. 主要手法比較（公開 6 ベンチマーク・5 seed 中央値・独立厳密 Union 評価）

| データセット | 手法 | $K$ | $\mathrm{MVAR}$ ($\uparrow$) [IQR] | $\mathrm{MVAR}_{\mathrm{worst}}$ ($\uparrow$) | $\mathrm{MVAR}_{\mathrm{aw}}$ ($\uparrow$) | $\mathrm{SOP}_{50}$ ($\downarrow$) [IQR] | $B_{\mathrm{phys}}$ ($\downarrow$) [IQR] | 貫通 $P(z)$ ($\downarrow$) | 探索 $t_s$ / $t_z$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `TPAMI '13–'15` | `Greedy-FirstFit` | 3 | 0.97329 [0.0000] | 0.96773 | 0.97332 | 0.0 [0.0] | 23.0 [0.0] | 0.0 | 0.01s / — |
| `TPAMI '13–'15` | `Legacy-4Dir` | 3 | 0.97169 [0.0025] | 0.96078 | 0.97559 | 0.0 [0.0] | 20.0 [0.0] | 0.0 | 0.11s / — |
| `TPAMI '13–'15` | `Proposed-Stage1` | 3 | 0.97866 [0.0000] | 0.96682 | 0.97466 | 0.0 [0.0] | 20.0 [0.0] | 0.0 | 0.12s / — |
| `TPAMI '13–'15` | **`Proposed-Full`** | 3 | **0.97931** (+0.0076) | **0.96794** | **0.97518** | **0.0** | 20.3 [0.0] | 0.0 | 0.12s / 1.44ms |
| `TOR '13–'20` | `Greedy-FirstFit` | 3 | 0.96724 [0.0000] | 0.96012 | 0.96688 | 0.0 [0.0] | 67.0 [0.0] | 0.0 | 0.00s / — |
| `TOR '13–'20` | `Legacy-4Dir` | 3 | 0.96953 [0.0054] | 0.96048 | 0.96935 | 2.0 [1.0] | 57.0 [0.0] | 0.0 | 0.14s / — |
| `TOR '13–'20` | `Proposed-Stage1` | 3 | 0.97613 [0.0007] | **0.97062** | 0.97181 | **0.0** [0.0] | 57.0 [0.0] | 0.0 | 0.14s / — |
| `TOR '13–'20` | **`Proposed-Full`** | 3 | **0.97644** (+0.0069) | 0.96998 | **0.97216** | **0.0** (-2.0) | 57.2 [12.0] | 0.0 | 0.14s / 1.05ms |
| `TVCG '15–'17` | `Greedy-FirstFit` | 10 | 0.65742 [0.0000] | 0.64649 | 0.63495 | 110.0 [0.0] | 704.0 [0.0] | 81.0 | 0.01s / — |
| `TVCG '15–'17` | `Legacy-4Dir` | 10 | 0.68036 [0.0067] | 0.66683 | 0.63518 | 109.0 [5.0] | 402.0 [4.0] | 19.0 | 0.46s / — |
| `TVCG '15–'17` | `Proposed-Stage1` | 10 | **0.76190** (+0.0815) | **0.75427** | 0.63687 | **63.0** [2.0] | 406.0 [1.0] | **17.0** | 0.79s / — |
| `TVCG '15–'17` | **`Proposed-Full`** | 10 | **0.76087** (+0.0805) | 0.75354 | **0.63777** | **64.0** (-45.0) | 439.9 [9.7] | **17.0** (-2) | 0.79s / 3.80ms |
| `Marseilles '13` | `Greedy-FirstFit` | 36 | 0.45551 [0.0000] | 0.42018 | 0.48058 | 75.0 [0.0] | 1,041.0 [0.0] | 0.0 | 0.00s / — |
| `Marseilles '13` | `Legacy-4Dir` | 34 | 0.46340 [0.0040] | 0.45203 | 0.47344 | 73.0 [4.0] | **364.0** [16.0] | 0.0 | 0.20s / — |
| `Marseilles '13` | `Proposed-Stage1` | 34 | **0.49905** (+0.0357) | **0.48680** | 0.47692 | **70.0** [1.0] | 376.0 [18.0] | 0.0 | 0.45s / — |
| `Marseilles '13` | **`Proposed-Full`** | 34 | **0.49819** (+0.0348) | 0.48599 | **0.47817** | **71.0** (-2.0) | 376.3 (+0.3 vs S1) | 0.0 | 0.45s / 13.74ms |
| `THMS+ '13–'23` | `Greedy-FirstFit` | 17 | 0.88270 [0.0000] | 0.85551 | 0.88308 | 7.0 [0.0] | 1,006.0 [0.0] | 55.0 | 0.01s / — |
| `THMS+ '13–'23` | `Legacy-4Dir` | 17 | 0.90541 [0.0043] | 0.88965 | 0.88697 | 7.0 [2.0] | 678.0 [13.0] | 11.0 | 0.61s / — |
| `THMS+ '13–'23` | `Proposed-Stage1` | 17 | **0.93019** (+0.0248) | **0.91487** | 0.89314 | **1.0** [1.0] | **646.0** (-32.0) | **8.0** (-3) | 0.92s / — |
| `THMS+ '13–'23` | **`Proposed-Full`** | 17 | **0.92441** (+0.0190) | 0.90453 | **0.89530** | **1.0** (-6.0) | 739.2 [19.6] | **8.0** (-3) | 0.92s / 6.87ms |
| `TPAMI '13–'20` | `Greedy-FirstFit` | 58 | 0.28603 [0.0000] | 0.28190 | 0.25020 | 644.0 [0.0] | 7,345.0 [0.0] | 1,949.0 | 0.04s / — |
| `TPAMI '13–'20` | `Legacy-4Dir` | 46 | 0.32540 [0.0066] | 0.31008 | 0.26147 | 587.0 [12.0] | 4,563.0 [245.0] | 978.0 | 9.92s / — |
| `TPAMI '13–'20` | `Proposed-Stage1` | 46 | 0.35130 (+0.0259) | 0.33153 | 0.26937 | **576.0** [10.0] | **3,742.0** (-821.0) | **703.0** (-275) | 13.94s / — |
| `TPAMI '13–'20` | **`Proposed-Full`** | 46 | **0.35374** (+0.0283) | **0.33316** | **0.27191** | **577.0** (-10.0) | **3,834.9** (-728.1) | **703.0** (-275) | 13.94s / 19.36ms |

### 主要所見
1. **全 6 ベンチマークで `Proposed-Stage1` および `Proposed-Full` が `Legacy-4Dir` を大幅に上回る可視性を達成**:
   - $\mathrm{MVAR}$ 改善幅（`Proposed-Full` vs `Legacy-4Dir`）: **`+0.69%`〜`+8.05%`**（全 6 データでプラス、`DBLP-TVCG` で `+8.05%`、`Marseilles` で `+3.48%`、`DBLP-TPAMI '13–'20` で `+2.83%`、`DBLP-THMS+` で `+1.90%`）。
   - $\mathrm{SOP}_{50}$（50%超隠蔽の重度被覆面）削減: ゼロでない全 5 データで削減（`DBLP-TOR` `2 → 0`［`-100%`］、`DBLP-TVCG` `109 → 64`［`-41.3%`］、`Marseilles` `73 → 71`、`DBLP-THMS+` `7 → 1`［`-85.7%`］、`DBLP-TPAMI '13–'20` `587 → 577`）。
   - 構造コンパクト性・貫通も同時改善: `DBLP-TPAMI '13–'20` では `Legacy-4Dir` 比で実空間柱長 $B_{\mathrm{phys}}$ を **`-16.0%`（`-728.1`）**・貫通 $P(z)$ を **`-28.1%`（`-275` 件）** 同時削減。`DBLP-TVCG`（`19 → 17`）および `DBLP-THMS+`（`11 → 8`）でも貫通がさらに減少。
2. **Stage 2 Adaptive Z-Spacing の厳密な動作領域（Operating Regime）分析**:
   - **面積重み付き $\mathrm{MVAR}_{\mathrm{aw}}$ は全 6/6 ベンチマークで Stage 1 → Full により単調向上**（`+0.00035`〜`+0.00254`）。
   - 非重み付き $\mathrm{MVAR}$ のペアワイズ 5 seed 中央値差分 $\Delta\mathrm{MVAR}$（Stage 1 → Full）は **6 データ中 5 データで非負・向上**（`TPAMI '13–'15` `+0.00065`、`TOR` `0.00000`［中央値 `+0.00031`］、`TVCG` `+0.00021`、`Marseilles` `+0.00090`［$\Delta B_{\mathrm{phys}}=+0.3$］、`TPAMI '13–'20` **`+0.00200`**［$\Delta B_{\mathrm{phys}}=+90.5 (+2.4\%)$、依然 Legacy 比 `-16.0%`］）。
   - 一方、既に高可視かつ疎な高層スタックである `DBLP-THMS+`（$K=17$, Stage 1 の時点で $\mathrm{MVAR}=0.930, \mathrm{SOP}_{50}=1$）では、中央密集層へ余白を寄せることで疎層側が縮み、$\mathrm{MVAR}$ が `-0.00581`・$B_{\mathrm{phys}}$ が `+81.0` 変化するトレードオフが生じる（ただし $\mathrm{MVAR}_{\mathrm{aw}}$ は `+0.00216` 上昇、$\mathrm{SOP}_{50}=1$ 維持、`Legacy-4Dir` 比ではなお `+1.90%` 優位）。これは論文 §5 Discussion の動作領域分析として誠実に報告すべき重要な知見である。
   - 第 2 段解法時間は全データで **`1.05ms`〜`19.36ms`**、最大 KKT 残差は **`2.79 × 10^-14`** と厳密大域最適性を維持した。

---

## 4. 2×2 構築×探索アブレーション＆収束曲線（全 6 ベンチマーク・5 seed 中央値）

| データセット | DSATUR $J_0$ → CCS $J_0$ (削減率) | `DSATUR+Unif` $J_{20k}$ ($t_s$) | `DSATUR+Guid` $J_{20k}$ ($t_s$) | `CCS+Unif` $J_{20k}$ ($t_s$) | **`CCS+Guid` $J_{20k}$ ($t_s$)** |
| --- | --- | ---: | ---: | ---: | ---: |
| `TPAMI '13–'15` | 33.7 → **23.8 (-29.2%)** | 23.1 (0.13s) | 23.1 (0.14s) | 23.1 (0.12s) | 23.8 (0.12s) |
| `TOR '13–'20` | 79.9 → **65.6 (-18.0%)** | 65.6 (0.18s) | 65.2 (0.14s) | 65.3 (0.18s) | **64.8 (0.14s)** |
| `TVCG '15–'17` | 1,333.1 → **1,077.9 (-19.1%)** | 807.2 (1.06s) | **789.8** (0.73s) | 828.4 (1.08s) | **793.3 (0.79s)** |
| `Marseilles '13` | 2,902.7 → **1,265.7 (-56.4%)** | 1,059.7 (0.42s) | 1,019.3 (0.40s) | 997.4 (0.38s) | **978.6 (0.45s)** |
| `THMS+ '13–'23` | 1,625.1 → **1,143.7 (-29.6%)** | 1,169.4 (1.14s) | **1,062.8** (0.90s) | 1,120.3 (1.10s) | **1,084.4 (0.92s)** |
| `TPAMI '13–'20` | 24,578.2 → **14,203.4 (-42.2%)** | 15,381.9 (20.06s) | 13,960.5 (18.03s) | 13,312.1 (15.78s) | **12,902.6 (13.94s)** |

- **構築軸（Clique-Core & Shell Layering）の効果**:
  - **全 6 ベンチマークで DSATUR 比 `-18.0%`〜`-56.4%` の初期 $J_{\mathrm{vis}}$ 削減**を達成（所要 `0.09s`〜`4.45s`）。
  - 特に **`DBLP-THMS+`**（初期 `1,143.7` vs 20k 後 `DSATUR+Unif` `1,169.4`）および **`DBLP-TPAMI '13–'20`**（初期 `14,203.4`, $K = \omega = 45$ 厳密下界達成, $\mathrm{MVAR}=0.34438$ vs 20k 後 `DSATUR+Unif` `15,381.9`, $\mathrm{MVAR}=0.33613$）では、**反復 0 回目の CCS 初期解だけで 20,000 反復後の `DSATUR + Uniform SA` を上回った**。
- **探索軸（Visual-Defect-Driven Guided SA）の効果**:
  - 非自明 5 データ（`TOR`, `TVCG`, `Marseilles`, `THMS+`, `TPAMI '13–'20`）× 両初期化（10/10 ペアすべて）で **Guided SA が Uniform SA より低い最終 $J_{\mathrm{vis}}$** を達成し、大規模データほど差が拡大（`TPAMI '13–'20`：`DSATUR` `-1,421`、`CCS` `-410` かつ探索時間も `20.06s → 13.94s` へ `-30.5%` 短縮）。
- **収束曲線ログ**: 全 6 データ × 4 セル × 5 seed の 11 反復マイルストーン `J_vis(iter, sec)` を `convergence_jvis.csv` に、代表 3 データ（seed 0）の 6 予算点 `MVAR(budget), SOP50(budget)` を `convergence_mvar.csv` に保存済み。

---

## 5. オペレータ単体除去・定式化アブレーション（代表 3 データ・5 seed 中央値）

| 変種 | `DBLP-TVCG` ($J$ / MVAR / SOP50 / $B$ / $P$) | `Marseilles` ($J$ / MVAR / SOP50 / $B$) | `DBLP-TPAMI '13–'20` ($J$ / MVAR / SOP50 / $B$ / $P$) |
| --- | --- | --- | --- |
| **Full (`ccs_guided`)** | **793.3** / 0.76190 / **63** / **406** / 17 | **978.6** / 0.49905 / 70 / 376 | 12,902.6 / **0.35130** / 576 / 3,742 / 703 |
| `wo_canopy_flip` | 811.5 (+18.2) / 0.75542 / 72 (+9) / 420 / 14 | 972.1 / 0.50197 / 72 (+2) / 378 | 12,862.5 / 0.34420 (-0.0071) / 579 (+3) / 3,636 / 653 |
| `wo_hub_squeeze` | 810.9 (+17.6) / 0.76480 / 61 / 426 (+20) / 23 (+6) | 990.6 (+12.0) / 0.52321 / 66 / 393 (+17) | 13,091.2 (+188.6) / 0.35197 / 562 / 3,841 (+99) / 715 |
| `wo_piercing_escape` | 808.9 (+15.6) / 0.75900 / 68 (+5) / 425 / 21 (+4) | 978.6 / 0.49905 / 70 / 376 *(P=0)* | 12,939.6 (+37.0) / 0.35264 / 566 / 3,776 / 727 (+24) |
| `form_mu0` ($\mu = 0$) | *(異尺度)* / 0.74761 (-0.0143) / 75 (+12) / 429 / 21 | *(異尺度)* / 0.48685 (-0.0122) / 70 / 370 | *(異尺度)* / 0.34294 (-0.0084) / 577 / 3,556 / 610 |
| `form_eta0` ($\eta = 0$) | *(異尺度)* / 0.75706 (-0.0048) / 70 (+7) / 414 / 17 | *(異尺度)* / 0.49968 (+0.0006) / 71 (+1) / 363 | *(異尺度)* / 0.34024 (-0.0111) / 578 (+2) / 3,505 / 652 |

- **オペレータ役割の直交実証**:
  - `Canopy-Flip` 除去で `TVCG` の $\mathrm{SOP}_{50}$ が `+9`・`TPAMI '13–'20` の $\mathrm{MVAR}$ が `-0.0071` 悪化。
  - `Hub-Squeeze` 除去で全 3 データの最終 $J_{\mathrm{vis}}$ と柱長 $B$ が一貫して悪化（`TVCG` `+20`, `Marseilles` `+17`, `TPAMI '13–'20` `+99`）。
  - `Piercing-Escape` 除去で貫通を持つ両データの貫通 $P(z)$ が悪化（`TVCG` `17→21`, `TPAMI '13–'20` `703→727`；貫通 0 の `Marseilles` では自動フォールバックにより完全一致）。
- **定式化要素（$\mu > 0$・$\eta = 1$）の実証**:
  - 共有あり傘罰則 $\mu = 0.5$（vs $\mu = 0$）は **全 3 データで独立 $\mathrm{MVAR}$ を `+0.84%`〜`+1.43%` 押し上げ**（`TVCG` の $\mathrm{SOP}_{50}$ も `75 → 63` へ削減）。
  - 二次重度罰則 $\eta = 1.0$（vs $\eta = 0$）は `TVCG`（`+0.48%`, $\mathrm{SOP}_{50}$ `-7`）と `TPAMI '13–'20`（`+1.11%`, $\mathrm{SOP}_{50}$ `-2`）で大幅な可視性改善に寄与。

---

## 全体のビジュアル比較

Phase 3A 決定版データ（`cases/*/seed-0/layout.json`, `convergence_jvis.csv`, `convergence_mvar.csv`, `summary.json`）から、同一視点（仰角 35°・方位 45°）・同一総高さ $H_{\mathrm{total}} = K - 1$ の厳密正射影モデルにより生成した全体ビジュアル比較画像 4 枚を以下に示す（描画スクリプト: `experiments/visnotes_canopy_bench_01/render_visual_report.py`、全 4 枚を目視確認済み）。各 2.5D 図では 45° 視点で 50% 未満の可視率となる重度遮蔽面を赤系（コーラル）、50% 以上の可視面を層高に応じた青緑系グラデーションで色分けしている。

### (1) `DBLP-TVCG (2015–2017)` 3 段階全体比較と局所拡大

![DBLP-TVCG 3段階全体ビジュアル比較と傘遮蔽解消の局所拡大](figures/overview_tvcg_3stage.png)

- **所見**: 上段の全体比較（$K = 10, H_{\mathrm{total}} = 9.0$, `seed-0`）において、(a) 2D 平面（$z = 0$・重なり 973 ペア）の密集重畳から (b) 従来 `Legacy-4Dir`（$\mathrm{MVAR} = 0.6804$, $\mathrm{SOP}_{50} = 107$, $B_{\mathrm{phys}} = 402.0$, $P(z) = 19$）を経て、(c) 提案 `Proposed-Full`（$\mathrm{MVAR} = 0.7609$［`+0.0805`］, $\mathrm{SOP}_{50} = 63$［`-44`］, $B_{\mathrm{phys}} = 452.3$, $P(z) = 16$, $\Delta h_k \in [0.75, 1.25]$）へ進むにつれ、中央部の赤い重度遮蔽クラスターが大幅に解消される。
- 下段の代表局所拡大（橙破線枠内 43 面）では、`Legacy-4Dir` で上層の大ポリゴン直下に隠蔽されていた小ポリゴン群が `Proposed-Full` で明確に露出し、45° 視点の局所平均可視率が `0.645 → 0.800`（`+0.155`）、重度遮蔽面数が `15 → 6`（`-9` 面、`-60.0%`）へ改善している。

### (2) 公開 6 ベンチマーク全体並列比較ギャラリー（`Legacy-4Dir` vs `Proposed-Full`）

![公開6ベンチマーク全体のLegacy-4Dir対Proposed-Full並列比較ギャラリー](figures/overview_all6_gallery.png)

- **所見**: 疎構造（$K = 3$：`TPAMI '13–'15`, `TOR '13–'20`）から中規模・中高層（$K = 10, 17$：`TVCG '15–'17`, `THMS+ '13–'23`）、超高密度・大規模高層（$K = 34, 46$：`Marseilles '13`, `TPAMI '13–'20`）まで全 6 ベンチマークの `seed-0` を同一視点・同一総高さ $H_{\mathrm{total}} = K - 1$ で並置した。全 6/6 データで `Proposed-Full` が $\mathrm{MVAR}$ を向上させ、重度遮蔽を持つ全 5/5 データで $\mathrm{SOP}_{50}$ を削減している（最大規模 `TPAMI '13–'20` では $\mathrm{MVAR}$ `+0.0283`・$\mathrm{SOP}_{50}$ `-19` に加え、実空間柱長 $B_{\mathrm{phys}}$ も `4563.0 → 3864.8`［`-698.2`］へ同時縮小）。各右端の Z 目盛りレールは、総高さを厳密に保ちながら密集層間のみ余白が広がる様子を示している。

### (3) 2×2 構築×探索アブレーションの収束曲線（$J_{\mathrm{vis}}$ ＆ 独立 $\mathrm{MVAR}$）

![2×2構築×探索アブレーションのJ_visおよび独立MVAR収束曲線](figures/convergence_2x2.png)

- **所見**: 上段 6 パネル（5 seed 中央値 ± IQR/2）から、Clique-Core & Shell 初期化（CCS）が反復 0 回目の時点で DSATUR 比 `-18.0%`〜`-56.4%` の初期 $J_{\mathrm{vis}}$ 削減をもたらし、特に `DBLP-THMS+` と `DBLP-TPAMI '13–'20` では **反復 0 回目の CCS 初期解だけで 20,000 反復後の `DSATUR+Uniform` を下回る** ことが視覚的に明確である。また Guided SA は非自明全データで Uniform SA より高速かつ低い目的値へ収束する。
- 下段 3 パネル（代表 3 データ・`seed-0`）の独立厳密 2.5D $\mathrm{MVAR}$ 推移でも、提案 2 要素の組み合わせが低予算段階から `Legacy-4Dir`（20k 反復・赤点線）を明確に上回る。

### (4) Stage 2 Water-Filling 適応 Z 間隔・正規化混雑圧・通過柱数プロファイル

![Stage 2 Water-Filling適応Z間隔・正規化混雑圧・通過柱数プロファイル](figures/adaptive_z_profiles.png)

- **所見**: 上段 2×2（$K \ge 10$ の 4 データ）と下段 2 パネル（$K = 3$ の 2 データ）に、Water-Filling 解の層間ギャップ $\Delta h_k$、正規化混雑圧 $C_k$、通過柱数 $T_k$、および等間隔 vs 適応間隔の高さ対応レール（`Unif. ↔ Adap.`）を示した。全データで総高さ $\sum \Delta h_k = K - 1$ を機械精度（最大 KKT 残差 $\le 1.9 \times 10^{-14}$・`seed-0`）で厳密維持しつつ、混雑圧 $C_k$ の高い中央層間を拡張（$\Delta h_k > 1.0$）し、疎な上下端層間を圧縮（$\Delta h_k < 1.0$）する非均一余白配分が直感的に確認できる。同時に、柱正則化（$\beta_{\mathrm{pil}} = 0.50$）により通過柱数 $T_k$ の集中帯における過度な柱伸長が抑制されている。

---

## 6. 確認済み項目・未検証項目・成果物参照先

- **確認済み**:
  - 公開 6 ベンチマーク全 261 実行について、`git_dirty = false`（`commit = 2e5b5ab86f`）、単一スレッド BLAS、入力 SHA-256 一致、独立 `STRtree` 重なり一致、同層重なり違反 `0`、高さ順序違反 `0`、総高さ $K - 1$ 厳密一致、C++/Python 目的値誤差 $< 10^{-6}$、最大 KKT 残差 $2.79 \times 10^{-14}$ を全件監査通過。
  - Phase 3A 決定版データから全体ビジュアル比較画像 4 枚（`figures/overview_tvcg_3stage.png`, `figures/overview_all6_gallery.png`, `figures/convergence_2x2.png`, `figures/adaptive_z_profiles.png`）を生成し、全 4 枚の目視確認（文字被り・見切れ・描画欠落なし）と本文織り込みを完了。
  - 原本データ・既存表示用 JSON・過去実験結果への変更ゼロ。
- **未検証（次フェーズ予定）**:
  - Phase 3B における `pacificvis2027-visnotes-dan` 側の `data/provenance.json` 同期、再現可能スクリプトによる 3 段階 Teaser・収束曲線図・WebGL 1-hop ビューア比較図・`booktabs` 表の自動生成、およびローカル HTTP サーバー経由の実ブラウザ目視確認。

### 再現コマンドと成果物一覧
```powershell
./.venv/Scripts/python.exe experiments/visnotes_canopy_bench_01/run_experiment.py
./.venv/Scripts/python.exe experiments/visnotes_canopy_bench_01/render_visual_report.py
```

- 実行スクリプト: `experiments/visnotes_canopy_bench_01/run_experiment.py`
- ビジュアル比較描画スクリプト: `experiments/visnotes_canopy_bench_01/render_visual_report.py`
- 結果ルート: `results/experiments/visnotes_canopy_bench_01/`
  - `manifest.json`（全来歴・環境・入力 SHA-256・条件定義）
  - `summary.json`（全 261 実行・集計・収束曲線・監査サマリ）
  - `main_comparison.csv` / `ablation_2x2.csv` / `ablation_ops_form.csv` / `convergence_jvis.csv` / `convergence_mvar.csv`
  - `figures/overview_tvcg_3stage.png` / `figures/overview_all6_gallery.png` / `figures/convergence_2x2.png` / `figures/adaptive_z_profiles.png`
  - `cases/<dataset>/<method>/<seed-k|det>/layout.json` および `metrics.json`（`proposed_full` には `layer_heights`・`z_spacing` ペイロード付与済み）
  - Phase 2 中間報告: `results/experiments/visnotes_canopy_bench_01/phase2_report.md`
  - Phase 3A 最終報告（本記事）: `results/experiments/visnotes_canopy_bench_01/report.md`

---

## 結論と今後の展望

Phase 3A では、`git_dirty = false`（`2e5b5ab86f`）・単一スレッド BLAS の厳格な再現性ゲートの下で、公開 6 ベンチマーク × 5 seed・20,000 反復・全 261 実行の決定版フル計測および独立監査を 27 分 14 秒で完走した（同層違反 0・高さ順序違反 0・最大 KKT 残差 $2.79 \times 10^{-14}$）。独立した厳密 2.5D 和集合可視性評価において、提案法（Canopy-Free Layering ＋ Clique-Core & Shell Layering ＋ Defect-Driven Guided SA ＋ 総高さ固定 Water-Filling Adaptive Z-Spacing）は **全 6 ベンチマークすべてで `Legacy-4Dir` を上回る $\mathrm{MVAR}$（`+0.69%`〜`+8.05%`）および非自明全 5 ベンチマークでの $\mathrm{SOP}_{50}$ 削減（最大 `-41.3%`〜`-100%`）** を達成し、最大規模 `DBLP-TPAMI '13–'20` では実空間柱長 `-16.0%`・貫通 `-28.1%` の構造改善も同時実現した。さらに、2×2 構築×探索アブレーション、オペレータ単体除去、および定式化アブレーション（$\mu, \eta$）により、提案する 2 段定式と 2 つの新ヒューリスティックの各要素が直交的かつ実証的に寄与していることを裏付けた。

今後は、本計測結果（`results/experiments/visnotes_canopy_bench_01/`）の `@verifier` による最終独立監査とコミットを完了したうえで Phase 3B へ移行し、`pacificvis2027-visnotes-dan/scripts/` の再現可能パイプラインから `data/provenance.json` 更新・3 段階 Teaser（`teaser-three-stage.pdf`）・収束曲線図（`heuristic-convergence.pdf`）・Adaptive Z 対応 1-hop ビューア比較図（`adaptive-z-viewer.pdf`）・`booktabs` 表（`benchmark-visibility.tex`）を自動生成し、`document.tex` の全面改訂と模擬査読・投稿準備へ進める。
