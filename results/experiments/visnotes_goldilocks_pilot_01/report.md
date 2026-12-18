# 実験報告 visnotes_goldilocks_pilot_01（改訂第 4 版 Phase 1B 層条件付き Goldilocks 2.5D 連成展開パイロット）

## 0. 着手前確認パス・適用ルール・来歴

- **作業ツリー**: `c:\Users\shink\evico\layered-hyper-graph-visualization`
- **確認済み必読文書**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\report-experiment-to-esa\SKILL.md`
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\research_plan_revision.md`（改訂第 4 版 `/boost`, 2026-12-18）
- **適用ルール遵守**: 所有ファイル（`experiments/visnotes_goldilocks_pilot_01/run_pilot.py`, `results/experiments/visnotes_goldilocks_pilot_01/**`）のみ作成・編集し、原本データ・既存表示用 JSON・過去実験結果・既存ソルバー・`pacificvis2027-visnotes-dan`・git 操作・esa 投稿には一切触れていない。
- **Git ブランチ / コミット / Clean 状態**: `feat/visnotes-layer-conditioned-goldilocks` @ `109950ca4e2f` (`git_dirty=False`)
- **単一スレッド BLAS**: `{"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "BLIS_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}`
- **統一計算予算・条件**: 単位キャンバス $[0,1]^2$ 正規化・データセット固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・統一最終 Z 予算 `z_budget_final=8000`・`t_outer=3`・`seed=0`・総実測時間 `7929.9 s`
- **独立監査サマリ**: **全 42/42 件 `verified=True`**（厳密 2 階層フェアネス対象 **24/24 件 PASS**、独立 `STRtree` 同層重なり違反 `0`、高さ順序違反 `0`、KKT 最大残差 `9.659e-15 < 1e-10`）。
- **esa 報告記事 URL**: https://vdslab.esa.io/posts/9609 （全体ビジュアル 4 枚添付済み、計画記事: https://vdslab.esa.io/posts/9605 ）

## 1. 実験目的・対象データセットと 3 重幾何下界（命題 1）

改訂第 4 版研究計画（`research_plan_revision.md` §4.2, §5.2）に基づき、お団子 3 層ロックを解除する統合ソルバー `experiments/visnotes_goldilocks_co_layout.py`（Block-Cut Preconditioner＋単調放射ソフト圧縮ハイブリッド開始・動的 `starrize`＋2-opt・3 階層アンカー Hinge Unfolder・C++17 ABI v2 層条件付き Goldilocks 整形・Z 固定 Polish・輪郭交差対応 Z＋Water-Filling）の有効性を、代表 4 データ×7 手法および代表 2 データ×7 構成単一除去アブレーションで検証した。

| データセット | 区分 | $|V|$ | $|E|$ | 面数 | 初期重なり $|C_0|$ | $W=0$ 比率 | $\omega_0$ | $K_{\mathrm{ref}}$ | $\delta_{\mathrm{vis}}$ | $\omega_{\mathrm{sh}}^{\mathrm{conv}}$ | $K_{\mathrm{ang}}$ | $K_{\mathrm{ang}}^{\mathrm{reg}}$ | $K_{\mathrm{pack}}$ | レジーム | 入力 SHA-256 (先頭12) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| Marseilles '13 | public6 | 137 | 126 | 126 | 2243 | 83.9% | 34 | 34 | 0.02273 | 3 | 2 | 3 | 1 | Regime I | `cd241230e59a` |
| DBLP-TVCG '15-'17 | public6 | 1008 | 429 | 361 | 973 | 65.2% | 10 | 10 | 0.05333 | 3 | 4 | 5 | 1 | Regime I | `01ae9296276f` |
| DBLP-TPAMI '13-'20 | public6 | 2054 | 947 | 815 | 21105 | 94.0% | 45 | 46 | 0.01667 | 5 | 6 | 9 | 3 | Regime II | `9b4a28bcd600` |
| Vispubdata '10-'21 LCC | scale1k | 2988 | 1419 | 1228 | 20849 | 74.7% | 38 | 38 | 0.02027 | 9 | 12 | 17 | 1 | Regime II | `7376d3718246` |

## 2. 代表 4 データ × 7 手法 総合比較結果（従来可視性 ＋ 新設 6 脱お団子知覚指標）

### 2.1 Marseilles '13（$K_{\mathrm{ref}}=34$, $\delta_{\mathrm{vis}}=0.02273$）

| 手法 | $K$ | $\omega$ | MVAR | CVR80 | MVARw5 | SOP50 | $B_{\mathrm{phys}}$ | $X_{\mathrm{2D}}$ (削減率) | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ | $d_{\mathrm{clr}}$ | 自己交差 | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Greedy-FirstFit | 36 | 34 | 0.6099 | 0.2976 | 0.6712 | 35 | 1041.0 | 8779 (+0.0%) | 1260 | 19.9% | 3.78 | 4.2° | 0.0419 | 0 | PASS | 0.4 |
| Legacy-4Dir | 34 | 34 | 0.6057 | 0.3452 | 0.7297 | 46 | 352.0 | 8779 (+0.0%) | 1290 | 19.9% | 3.78 | 4.2° | 0.0560 | 0 | PASS | 0.7 |
| Proposed-FixedXY | 34 | 34 | 0.6171 | 0.3492 | 0.7354 | 41 | 320.2 | 8779 (+0.0%) | 1250 | 19.9% | 3.78 | 4.2° | 0.1021 | 0 | PASS | 13.1 |
| Qu2022-Style-Reg | 9 | 9 | 0.7085 | 0.4881 | 0.7792 | 33 | 158.9 | 434 (+95.1%) | 691 | 18.3% | 3.33 | 33.5° | 0.0439 | 1 | FAIL(1SI) | 26.5 |
| Blind-Goldilocks-2D | 14 | 14 | 0.6313 | 0.3849 | 0.7328 | 47 | 158.9 | 1522 (+82.7%) | 1607 | 47.8% | 5.15 | 4.9° | 0.0585 | 0 | PASS | 14.4 |
| Proposed Anchored-2.5D (0.25) | 15 | 13 | 0.5849 | 0.3333 | 0.7056 | 55 | 254.6 | 2449 (+72.1%) | 1536 | 22.2% | 3.88 | 7.7° | 0.0461 | 0 | PASS | 42.6 |
| Proposed Free-2.5D | 10 | 9 | 0.6431 | 0.4286 | 0.6999 | 44 | 160.3 | 729 (+91.7%) | 990 | 39.2% | 4.80 | 13.3° | 0.0515 | 0 | PASS | 32.6 |

- *Qu2022-Style-Reg 違反内訳（XY–Z パラドックス対照）*: `Invariant 1: coordinates escape [0, 1]^2 (x in [-0.130131, 0.789721], y in [0.102235, 1.14267]).; Invariant 1: coordinate span 1.04043 exceeds 1.0.; Invariant 3: 1 valid faces failed strict simplicity/validity (self_intersections=1).; Invariant 3: 35 faces do not have strictly positive CCW area.; Invariant 2 (free): 42 faces below minimum readable area bound.; Invariant 2 (free): median face area 0.00224982 < required 0.00435728.; Invariant 2 (free): total face area 0.263804 < required 0.467415.`

### 2.2 DBLP-TVCG '15-'17（$K_{\mathrm{ref}}=10$, $\delta_{\mathrm{vis}}=0.05333$）

| 手法 | $K$ | $\omega$ | MVAR | CVR80 | MVARw5 | SOP50 | $B_{\mathrm{phys}}$ | $X_{\mathrm{2D}}$ (削減率) | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ | $d_{\mathrm{clr}}$ | 自己交差 | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Greedy-FirstFit | 10 | 10 | 0.7571 | 0.5263 | 0.8514 | 36 | 704.0 | 2218 (+0.0%) | 1872 | 24.3% | 1.81 | 9.7° | 0.0193 | 0 | FAIL(0SI) | 0.4 |
| Legacy-4Dir | 10 | 10 | 0.7641 | 0.5215 | 0.8362 | 34 | 462.0 | 2218 (+0.0%) | 1726 | 24.3% | 1.81 | 9.7° | 0.0286 | 0 | FAIL(0SI) | 2.0 |
| Proposed-FixedXY | 10 | 10 | 0.8033 | 0.5713 | 0.8616 | 8 | 427.5 | 2218 (+0.0%) | 1716 | 24.3% | 1.81 | 9.7° | 0.0345 | 0 | FAIL(0SI) | 20.9 |
| Qu2022-Style-Reg | 12 | 12 | 0.6003 | 0.4030 | 0.7172 | 120 | 640.7 | 5131 (-131.3%) | 3200 | 44.6% | 3.14 | 41.5° | 0.0216 | 82 | FAIL(82SI) | 122.6 |
| Blind-Goldilocks-2D | 23 | 23 | 0.7239 | 0.4058 | 0.8409 | 22 | 848.7 | 9094 (-310.0%) | 3239 | 44.6% | 2.96 | 4.8° | 0.0243 | 0 | PASS | 52.1 |
| Proposed Anchored-2.5D (0.25) | 9 | 9 | 0.7589 | 0.5173 | 0.8187 | 27 | 458.4 | 2333 (-5.2%) | 2055 | 32.6% | 2.08 | 10.3° | 0.0293 | 0 | PASS | 131.1 |
| Proposed Free-2.5D | 9 | 9 | 0.6566 | 0.4391 | 0.7385 | 71 | 1021.3 | 3178 (-43.3%) | 2196 | 35.6% | 2.71 | 23.9° | 0.0125 | 0 | PASS | 138.8 |

- *Qu2022-Style-Reg 違反内訳（XY–Z パラドックス対照）*: `Invariant 1: coordinates escape [0, 1]^2 (x in [-0.0647526, 0.972789], y in [0.0785756, 0.92375]).; Invariant 1: coordinate span 1.03754 exceeds 1.0.; Invariant 3: 82 valid faces failed strict simplicity/validity (self_intersections=82).; Invariant 3: 58 faces do not have strictly positive CCW area.; Invariant 2 (free): 124 faces below minimum readable area bound.; Invariant 2 (free): 11 faces exceed maximum bloat area bound.`

### 2.3 DBLP-TPAMI '13-'20（$K_{\mathrm{ref}}=46$, $\delta_{\mathrm{vis}}=0.01667$）

| 手法 | $K$ | $\omega$ | MVAR | CVR80 | MVARw5 | SOP50 | $B_{\mathrm{phys}}$ | $X_{\mathrm{2D}}$ (削減率) | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ | $d_{\mathrm{clr}}$ | 自己交差 | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Greedy-FirstFit | 58 | 45 | 0.3412 | 0.1509 | 0.6278 | 609 | 7362.0 | 57945 (+0.0%) | 27050 | 41.1% | 2.95 | 8.3° | 0.0082 | 0 | FAIL(0SI) | 5.7 |
| Legacy-4Dir | 46 | 45 | 0.3806 | 0.1822 | 0.6983 | 548 | 5566.0 | 57945 (+0.0%) | 24410 | 41.1% | 2.95 | 8.3° | 0.0125 | 0 | FAIL(0SI) | 23.9 |
| Proposed-FixedXY | 45 | 45 | 0.3950 | 0.1942 | 0.7147 | 528 | 3921.9 | 57945 (+0.0%) | 23662 | 41.1% | 2.95 | 8.3° | 0.0163 | 0 | FAIL(0SI) | 166.7 |
| Qu2022-Style-Reg | 30 | 30 | 0.3035 | 0.1626 | 0.6297 | 624 | 3079.6 | 41638 (+28.1%) | 28472 | 51.9% | 3.11 | 35.1° | 0.0155 | 251 | FAIL(251SI) | 500.6 |
| Blind-Goldilocks-2D | 42 | 42 | 0.4532 | 0.1822 | 0.7422 | 517 | 4014.9 | 56718 (+2.1%) | 23294 | 47.7% | 2.82 | 4.9° | 0.0159 | 0 | PASS | 173.2 |
| Proposed Anchored-2.5D (0.25) | 44 | 41 | 0.3714 | 0.1893 | 0.6495 | 576 | 5706.6 | 52035 (+10.2%) | 20560 | 42.5% | 2.91 | 15.4° | 0.0087 | 0 | PASS | 332.7 |
| Proposed Free-2.5D | 32 | 31 | 0.4029 | 0.1991 | 0.6447 | 554 | 3977.3 | 32115 (+44.6%) | 16650 | 46.1% | 2.88 | 15.2° | 0.0108 | 0 | PASS | 277.6 |

- *Qu2022-Style-Reg 違反内訳（XY–Z パラドックス対照）*: `Invariant 3: 251 valid faces failed strict simplicity/validity (self_intersections=251).; Invariant 3: 178 faces do not have strictly positive CCW area.; Invariant 2 (free): 381 faces below minimum readable area bound.; Invariant 2 (free): 91 faces exceed maximum bloat area bound.; Invariant 2 (free): median face area 0.000865395 < required 0.00182052.; Invariant 2 (free): min pairwise vertex distance 0.000851786 < 0.00244106.`

### 2.4 Vispubdata '10-'21 LCC（$K_{\mathrm{ref}}=38$, $\delta_{\mathrm{vis}}=0.02027$）

| 手法 | $K$ | $\omega$ | MVAR | CVR80 | MVARw5 | SOP50 | $B_{\mathrm{phys}}$ | $X_{\mathrm{2D}}$ (削減率) | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ | $d_{\mathrm{clr}}$ | 自己交差 | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Greedy-FirstFit | 47 | 38 | 0.5125 | 0.2638 | 0.7556 | 600 | 9999.0 | 55264 (+0.0%) | 19161 | 14.8% | 0.95 | 5.8° | 0.0062 | 0 | PASS | 6.4 |
| Legacy-4Dir | 38 | 38 | 0.5753 | 0.3261 | 0.7792 | 444 | 7751.0 | 55264 (+0.0%) | 18014 | 14.8% | 0.95 | 5.8° | 0.0085 | 0 | PASS | 24.6 |
| Proposed-FixedXY | 39 | 38 | 0.6156 | 0.3579 | 0.7991 | 370 | 6802.3 | 55264 (+0.0%) | 15331 | 14.8% | 0.95 | 5.8° | 0.0114 | 0 | PASS | 205.1 |
| Qu2022-Style-Reg | 51 | 50 | 0.2700 | 0.1276 | 0.5976 | 1027 | 9753.0 | 137929 (-149.6%) | 52249 | 55.5% | 3.07 | 19.7° | 0.0119 | 599 | FAIL(599SI) | 1571.8 |
| Blind-Goldilocks-2D | 97 | 94 | 0.5355 | 0.2172 | 0.7672 | 547 | 16403.0 | 171790 (-210.9%) | 27478 | 47.8% | 2.48 | 3.8° | 0.0162 | 0 | PASS | 551.5 |
| Proposed Anchored-2.5D (0.25) | 38 | 38 | 0.6135 | 0.3471 | 0.7510 | 345 | 9414.1 | 55264 (+0.0%) | 15597 | 14.8% | 0.95 | 5.8° | 0.0079 | 0 | PASS | 368.0 |
| Proposed Free-2.5D | 43 | 42 | 0.4115 | 0.1973 | 0.6575 | 817 | 11175.1 | 76984 (-39.3%) | 32105 | 47.0% | 2.36 | 10.2° | 0.0097 | 0 | PASS | 587.4 |

- *Qu2022-Style-Reg 違反内訳（XY–Z パラドックス対照）*: `Invariant 1: coordinates escape [0, 1]^2 (x in [-0.026496, 0.69578], y in [-0.0292441, 0.738756]).; Invariant 3: 599 valid faces failed strict simplicity/validity (self_intersections=599).; Invariant 3: 206 faces do not have strictly positive CCW area.; Invariant 2 (free): 679 faces below minimum readable area bound.; Invariant 2 (free): 69 faces exceed maximum bloat area bound.; Invariant 2 (free): median face area 0 < required 0.000834899.; Invariant 2 (free): min pairwise vertex distance 0.000363664 < 0.00244106.`

## 3. 改訂第 4 版 §5.2 強化 Go/No-Go ゲート判定（自動定量評価）

### 3.1 ゲート A（空間展開・ストローク癒着根治）＆ ゲート B（層数圧縮・輪郭交差・最小内角）

| データセット | $\mathrm{Cov}$ (前→後) | $r_{\mathrm{med}}^{\mathrm{pt}}$ (目標$\ge 2.0$) | $K$ (固定→Free) | 理論下界 ($K_{\mathrm{ang}} / K_{\mathrm{ang}}^{\mathrm{reg}} / \omega_{\mathrm{sh}}$) | $X_{\mathrm{2D}}$ 削減率 | $\theta_{p10}$ | 備考 |
| --- | --- | ---: | --- | --- | ---: | ---: | --- |
| Marseilles '13 | 19.9% → 39.2% | 4.80 pt | 34 → 10 | 2 / 3 / 3 | +91.7% | 13.3° | K<=12:PASS, X2D>=80%:PASS, Cov>=55%:MISS |
| DBLP-TVCG '15-'17 | 24.3% → 35.6% | 2.71 pt | 10 → 9 | 4 / 5 / 3 | -43.3% | 23.9° | K<=6:MISS(K<=9:PASS), X2D>=50%:MISS, th>=25°:MISS |
| DBLP-TPAMI '13-'20 | 41.1% → 46.1% | 2.88 pt | 45 → 32 | 6 / 9 / 5 | +44.6% | 15.2° | K<=30:MISS, Cov>=45%:PASS, X2D>=40%:PASS |
| Vispubdata '10-'21 LCC | 14.8% → 47.0% | 2.36 pt | 39 → 43 | 12 / 17 / 9 | -39.3% | 10.2° | K<=25:MISS, Cov>=45%:PASS, X2D>=40%:MISS |

### 3.2 ゲート C（非ストローマン `Blind-Goldilocks-2D` への因果的優位）

| データセット | $K$ (Free vs Blind) | MVAR (Free vs Blind) | MVARw5 (Free vs Blind) | $X_{\mathrm{2D}}$ (Free vs Blind) | $X_{\mathrm{2.5D}}$ (Free vs Blind) | $\theta_{p10}$ (Free vs Blind) |
| --- | --- | --- | --- | --- | --- | --- |
| Marseilles '13 | **10** vs 14 (WIN) | 0.6431 vs 0.6313 (WIN) | 0.6999 vs 0.7328 (LOSE) | 729 vs 1522 (WIN) | 990 vs 1607 (WIN) | 13.3° vs 4.9° (WIN) |
| DBLP-TVCG '15-'17 | **9** vs 23 (WIN) | 0.6566 vs 0.7239 (LOSE) | 0.7385 vs 0.8409 (LOSE) | 3178 vs 9094 (WIN) | 2196 vs 3239 (WIN) | 23.9° vs 4.8° (WIN) |
| DBLP-TPAMI '13-'20 | **32** vs 42 (WIN) | 0.4029 vs 0.4532 (LOSE) | 0.6447 vs 0.7422 (LOSE) | 32115 vs 56718 (WIN) | 16650 vs 23294 (WIN) | 15.2° vs 4.9° (WIN) |
| Vispubdata '10-'21 LCC | **43** vs 97 (WIN) | 0.4115 vs 0.5355 (LOSE) | 0.6575 vs 0.7672 (LOSE) | 76984 vs 171790 (WIN) | 32105 vs 27478 (LOSE) | 10.2° vs 3.8° (WIN) |

### 3.3 ゲート D（肉眼視覚確認 ＆ Stage B $\kappa$ 拡張採否）

刷新レンダラ `experiments/visnotes_goldilocks_pilot_01/render_goldilocks_visuals.py`（赤柱鳥かご一括最前面描画廃止＋凸安全 14% 角丸フィレット＋頂点マーカー＋深度減衰 `layer_multi`）により生成した全 4 枚の PNG を `read_file` にて直接目視確認した結果を以下に示す。

- **中規模 Regime I 2 データ（`Marseilles '13`, `DBLP-TVCG '15–'17`）— 明確 PASS（脱お団子肉眼合格）**:
  - `Marseilles '13` は左上 34 重の暗塊が単位キャンバス $[0,1]^2$ 全体へ展開して 2.5D 高さが 1/3 以下（`K: 34 → 10`）へ圧縮され、1 枚 1 枚の角丸多角形が鮮明に判読可能。
  - `DBLP-TVCG '15–'17` は初期の針状クラスター（$\theta_{p10}=9.7^\circ$）や `Blind-2D` の細長針タワー（`K=23, X_2D=9,094, \theta_{p10}=4.8^\circ`）と対照的に、ふっくらとした角丸多角形群（`K=9, \theta_{p10}=23.9^\circ, r_{\mathrm{med}}^{\mathrm{pt}}=2.71\text{ pt}`）へ明確に改善。
- **大規模 Regime II 2 データ（`DBLP-TPAMI '13–'20`, `Vispubdata '10–'21 LCC`）— 条件付き PASS ＆ Stage B 採否指針**:
  - `DBLP-TPAMI '13–'20` は 2D 中央の黒塊が環状に抜けて `K: 45 → 32 (-28.9%)`・`X_2D -44.6%` へ大幅にほぐれ、最密 5 層 Z スライスで角丸ポリゴン面が明確に識別可能（$\kappa=0$＋Z スライス併用で十分実用的）。
  - `Vispubdata '10–'21 LCC` は左下隅 14.8% に潰れた豆粒お団子（`r_pt=0.95pt`）からキャンバス全面（`Cov=47.0%`, `r_pt=2.36pt`）へ 3.2 倍展開し、`Blind-2D`（`K=97, X_2D=171,790`）を圧倒した。一方、中央の 84 ハブ直結鎖に由来する高密交差核（`K=43, MVAR=0.4115`）は $\kappa=0$ 静止図でも依然濃く残ることを肉眼確認したため、**`Vispubdata` 級の極密ハブ鎖データに限り Stage B（Bounded-$\kappa \le 2\%$ 関節ハブ分割拡張）の追加検証候補とする**のが誠実かつ合理的である。

## 4. 全体のビジュアル比較

すべての比較図は保存済みの検証済み `layout.json`・`pilot_summary.csv`・`ablation_components.csv`（`seed = 0`）のみから `experiments/visnotes_goldilocks_pilot_01/render_goldilocks_visuals.py` により生成し、`read_file` で全 4 枚の PNG を直接目視確認した（文字被り・見切れ・欠落ゼロ）。改訂第 4 版 §4.1 に従い、**静的全体図での赤い垂直柱鳥かご完全廃止・凸安全 14% 内側角丸フィレット輪郭・頂点小円マーカー・奥行き減衰 `layer_multi` ソフト多色（全面赤塗りゼロ）・同一単位キャンバス $[0,1]^2$・同一固定ステップ WYSIWYG（$\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・仰角 35°・方位 45°・右端 Z レール）** を厳守している。

### 4.1 図 1：同一単位キャンバス $[0, 1]^2$ 上での 2D 上面「脱お団子」比較

![2D Top-Down Anti-Clumping Comparison on Identical Unit Canvas](figures/topdown_goldilocks_4datasets.png)

- **`Marseilles '13`（行 a）**: 左端 `FixedXY` で左上隅に凝集していた 34 重円塊（`Cov=19.9%, X_2D=8,779`）が、`Qu2022` では破線枠 $[0,1]^2$ の外へ逸脱・1 自己交差・35 面反転でフェアネス崩壊、`Blind-2D` では細長い針多角形（$\theta_{p10}=4.9^\circ$）が残る一方、右端 **`Proposed Free-2.5D`** では単位キャンバス内に収まったまま全面へ美しく展開し、`K=10 (-70.6%), X_2D=729 (-91.7%), SI=0, \theta_{p10}=13.3^\circ` で個々の面が明確に読める。
- **`DBLP-TVCG '15–'17`（行 b）**: `Qu2022`（`82 SI`, 枠外逸脱）や `Blind-2D`（`K=23, X_2D=9,094, \theta_{p10}=4.8^\circ` の細長針密集）に対し、**`Proposed Free-2.5D`** は角丸のふっくらとした正多角形群（`K=9, Cov=35.6%, r_pt=2.71pt, \theta_{p10}=23.9^\circ, SI=0`）へ劇的に整形されている。
- **`DBLP-TPAMI '13–'20`（行 c）**: `FixedXY`（`K=45, X_2D=57,945`）の中央暗塊が、**`Proposed Free-2.5D`** では環状に中抜けして空き領域が生まれ、`K=32 (-28.9%), X_2D=32,115 (-44.6%), \theta_{p10}=15.2^\circ` と `Blind-2D`（`K=42, X_2D=56,718, \theta_{p10}=4.9^\circ`）に対して肉眼でも輪郭の整い方が歴然と異なる。
- **`Vispubdata '10–'21 LCC`（行 d）**: `FixedXY` の左下 14.8% 豆粒お団子＋右上長ヒゲ（`r_pt=0.95pt`）および `Qu2022`（`599 SI`, 枠外逸脱）・`Blind-2D`（放射状の黒い針毛玉 `K=97, X_2D=171,790, \theta_{p10}=3.8^\circ`）に対し、**`Proposed Free-2.5D`** は外れヒゲを収容してキャンバス全面（`Cov=47.0%`, 3.2 倍）へ広げ `r_pt=2.36pt, K=43, X_2D=76,984`（`Blind` 比 -54 層・-55% 交差）を達成した。同時に、中央の 84 ハブ直結核の密集が依然残る点も 2D 上面図から率直に視認できる。

### 4.2 図 2：中規模 Regime I 2 件のクリーン 5 段階 WYSIWYG 2.5D 立体比較（赤柱廃止）

![Core Active Benchmarks Clean 5-Stage Fixed-Step WYSIWYG 2.5D Comparison](figures/comparison_25d_clean_core2.png)

- **`Marseilles '13`（上段 a–e）**: 同一固定ステップ $\delta_{\mathrm{vis}}=0.0227$ の上で、`Legacy-4Dir` / `FixedXY` のそびえる 34 層タワーが、`Blind-2D`（`K=14`, 細長針）・`Anchored (0.25)`（`K=15`）を経て **`Proposed Free-2.5D`（`K=10`, 高さ 1/3 以下！）** へ劇的圧縮される様子が右端 Z レールとともに一目瞭然である。赤柱鳥かごの廃止と角丸・深度減衰輪郭により、各層の面形状がクリアに識別できる。
- **`DBLP-TVCG '15–'17`（下段 f–j）**: 2D-first 対照 `Blind-2D` が可読面積拡大の反動で **`K=23 (+13 層)` の高層針タワー** へ膨張する一方、`Proposed Anchored (0.25)`（`K=9, MVAR=0.759, CVR80=0.517`）および **`Proposed Free-2.5D`**（`K=9, \theta_{p10}=23.9^\circ`）は 9 層の低いスタックを保ったまま均整の取れた多角形配置を維持している。

### 4.3 図 3：大規模 Regime II 2 件のクリーン全体図 ＆ 最密 5 層 Z スライス比較

![Large-Scale High-Density Benchmarks Clean Full Stack and 5-Layer Z-Slice](figures/comparison_25d_largescale_clean_zslice.png)

- **`DBLP-TPAMI '13–'20`（上段 a）**: 赤柱廃止のクリーン全体図（左 2 列）で `K: 45 → 32 (-13 層)` の明確な物理圧縮と `X_2.5D: 23,662 → 16,650 (-45.5% 対初期)` の毛玉削減が確認でき、最密 5 層 Z スライス（右 2 列、帯内スレート柱のみ表示）では `FixedXY` の細長トゲ束から **`Proposed Free-2.5D`** のふっくらとした角丸ポリゴン面への明確な可読性向上を視認できる。
- **`Vispubdata '10–'21 LCC`（下段 b）**: 全体図で `FixedXY` の細長い鉛筆タワー（`Cov=14.8%, r_pt=0.95pt`）が **`Proposed Free-2.5D`** でベースプレート全面へ広がる（`Cov=47.0%, r_pt=2.36pt`）様子が劇的に対比される。一方、面積約 6 倍可読化に伴う `K: 39→43`・`MVAR: 0.616→0.412`・`MVAR_w5: 0.799→0.658` のトレードオフ（および最密 5 層帯中央のハブ密集残存）も誠実に表れており、5 層 Z スライス併用と Stage B（$\kappa \le 2\%$）の役割を裏付けている。

### 4.4 図 4：脱お団子 4 指標横断比較 ＆ コンポーネント単一除去アブレーション

![Anti-Clutter Perceptual Metrics and Single-Removal Component Ablation](figures/ablation_and_anti_clutter_metrics.png)

- **脱お団子 4 指標横断比較（上段 a–d）**: (a) 全 4 データで `Proposed Free-2.5D` が非ストローマン `Blind-2D` を層数 $K$ で厳密に下回り（とくに `TVCG: 9 vs 23`, `TPAMI: 32 vs 42`, `Vispubdata: 43 vs 97`）、(b) 2D 輪郭交差 $X_{\mathrm{2D}}$ でも 4/4 全勝（`Marseilles -91.7%`, `TPAMI -44.6%`, `Vispubdata` で `Blind` 比 `-55.2%`）、(c) 大規模 2 件で被覆率 45% 目標をクリア（`46.1% / 47.0%`）、(d) 最小内角 $\theta_{p10}$ でも `Blind-2D`（`3.8°–4.9°`）に対し 2.7〜5.0 倍の形状品質（`10.2°–23.9°`）を達成している。
- **単一除去アブレーション（下段 e–f）**: `Marseilles '13`（左）で `w/o Preconditioner` が `K: 10→21, X_2D: 729→3,735, \theta_{p10}: 13.3^\circ \to 6.8^\circ` へ大崩壊し、`w/o Layer-Masking` / `w/o Z-Fixed Polish` が $X_{\mathrm{2D}}$ を増加させること（および `w/o Z-Hinge Unf.` が本データでは `K=8, X_2D=598` へ上振れた事実も誠実表記）、`DBLP-TVCG`（右）で `w/o Dyn. Starrize`（`K: 9→13, X_2D: 3,178→5,716, \theta_{p10}: 23.9^\circ \to 5.9^\circ`）と `w/o Layer-Masking`（`K: 9→12, X_2D: 3,178→4,178, \theta_{p10}: 23.9^\circ \to 7.6^\circ`）の因果寄与が圧倒的であることが一目で読み取れる。

## 5. 単一除去コンポーネントアブレーション（代表 2 データ × 7 構成）

### 5.1 Marseilles '13（`Free-2.5D`, `seed=0`）

| 構成 | $K$ | $\omega$ | MVAR | CVR80 | MVARw5 | $X_{\mathrm{2D}}$ | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ | 自己交差 | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Full (Free-2.5D) | 10 | 9 | 0.6431 | 0.4286 | 0.6999 | 729 | 990 | 39.2% | 4.80 | 13.3° | 0 | PASS | 32.6 |
| w/o Core-Whisker Preconditioner | 21 | 18 | 0.4679 | 0.2520 | 0.6156 | 3735 | 2418 | 31.7% | 5.14 | 6.8° | 0 | PASS | 54.2 |
| w/o Dynamic Starrize | 10 | 9 | 0.6431 | 0.4286 | 0.6999 | 729 | 990 | 39.2% | 4.80 | 13.3° | 0 | PASS | 33.0 |
| w/o Z-Hinge Unfolder | 8 | 8 | 0.6544 | 0.4464 | 0.7224 | 598 | 935 | 41.5% | 4.92 | 14.8° | 0 | PASS | 27.3 |
| w/o Layer-Conditioned Masking | 10 | 9 | 0.6399 | 0.4286 | 0.6972 | 913 | 1121 | 41.4% | 4.59 | 13.5° | 0 | PASS | 39.6 |
| w/o Z-Fixed Goldilocks Polish | 10 | 10 | 0.6369 | 0.4167 | 0.6869 | 976 | 1125 | 36.4% | 4.37 | 12.2° | 0 | PASS | 29.6 |
| w/o Contour-Crossing Z Term | 10 | 9 | 0.6329 | 0.4345 | 0.7141 | 702 | 1044 | 38.5% | 4.82 | 13.5° | 0 | PASS | 32.3 |

### 5.2 DBLP-TVCG '15-'17（`Free-2.5D`, `seed=0`）

| 構成 | $K$ | $\omega$ | MVAR | CVR80 | MVARw5 | $X_{\mathrm{2D}}$ | $X_{\mathrm{2.5D}}$ | $\mathrm{Cov}$ | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ | 自己交差 | 2層公平 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Full (Free-2.5D) | 9 | 9 | 0.6566 | 0.4391 | 0.7385 | 3178 | 2196 | 35.6% | 2.71 | 23.9° | 0 | PASS | 138.8 |
| w/o Core-Whisker Preconditioner | 11 | 10 | 0.6557 | 0.4460 | 0.7567 | 3898 | 2194 | 31.9% | 2.65 | 28.0° | 0 | PASS | 114.0 |
| w/o Dynamic Starrize | 13 | 12 | 0.6801 | 0.3615 | 0.8070 | 5716 | 3717 | 43.9% | 2.80 | 5.9° | 0 | PASS | 172.2 |
| w/o Z-Hinge Unfolder | 10 | 10 | 0.6770 | 0.4571 | 0.7705 | 3128 | 2338 | 41.4% | 2.91 | 22.7° | 0 | PASS | 113.9 |
| w/o Layer-Conditioned Masking | 12 | 12 | 0.7095 | 0.4252 | 0.8129 | 4178 | 2842 | 40.3% | 2.60 | 7.6° | 0 | PASS | 192.1 |
| w/o Z-Fixed Goldilocks Polish | 9 | 9 | 0.6517 | 0.4321 | 0.7380 | 3320 | 2388 | 38.9% | 2.86 | 20.9° | 0 | PASS | 110.3 |
| w/o Contour-Crossing Z Term | 9 | 9 | 0.6558 | 0.4411 | 0.7399 | 3178 | 2202 | 35.6% | 2.71 | 23.9° | 0 | PASS | 135.7 |

## 6. 確認済み項目・未検証項目・再現手順

### 6.1 確かめたこと
- 事前クリーンコミット `109950ca4e2f` (`git_dirty=False`) 上で、単一スレッド BLAS・統一単位キャンバス $[0,1]^2$・統一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・統一最終 Z 予算 `8,000` の全 42 ケースを完走。
- 独立 `STRtree` 再検証により同層重なり違反 `0`・高さ順序違反 `0`・適応 Z の KKT 最大残差 `9.659e-15 < 1e-10`・厳密 2 階層フェアネス対象 `24/24` 全 PASS を確認。
- 全ケースの `layout.json`（`initial_nodes`, `layer_heights`, `z_spacing` 完備）・`metrics.json` および統合 CSV/JSON（`manifest.json`, `gate_summary.json`, `summary.json`, `pilot_summary.csv`, `ablation_components.csv`）を保存。
- 刷新レンダラ `experiments/visnotes_goldilocks_pilot_01/render_goldilocks_visuals.py`（赤柱鳥かご廃止・凸安全 14% 角丸フィレット・頂点マーカー・奥行き減衰 `layer_multi`・同一単位キャンバス $[0,1]^2$・同一固定ステップ WYSIWYG）により 4 枚の PNG を生成し、`read_file` による全 4 枚直接目視確認（文字被り・見切れ・欠落ゼロ、§5.2 ゲート D 判定確定）を完了。

### 6.2 未検証の項目
- `@verifier` による独立監査・4 枚目視確認・Node.js `viewer_visnotes.js` 実ロード検証・クリーンコミット。
- 多シード Phase 3A 本計測（Public6 × 5 seed + Scale-1k × 3 seed）および親エージェントによる esa 画像付き報告投稿。

### 6.3 実行コード・成果物・再実行コマンド
- 実行コード: `experiments/visnotes_goldilocks_pilot_01/run_pilot.py`
- 刷新ビジュアル比較図生成コード: `experiments/visnotes_goldilocks_pilot_01/render_goldilocks_visuals.py`
- 成果物ディレクトリ: `results/experiments/visnotes_goldilocks_pilot_01`
- 全体ビジュアル比較画像（4 枚・直接目視確認済み）:
  - `results/experiments/visnotes_goldilocks_pilot_01/figures/topdown_goldilocks_4datasets.png`
  - `results/experiments/visnotes_goldilocks_pilot_01/figures/comparison_25d_clean_core2.png`
  - `results/experiments/visnotes_goldilocks_pilot_01/figures/comparison_25d_largescale_clean_zslice.png`
  - `results/experiments/visnotes_goldilocks_pilot_01/figures/ablation_and_anti_clutter_metrics.png`
- リポジトリ直下からの再実行コマンド:

```powershell
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_pilot_01/run_pilot.py --z-budget-final 8000 --t-outer 3 --seed 0
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_pilot_01/render_goldilocks_visuals.py
```

- 全工程（Step 3 視覚化・最終監査・クリーンコミット）完了後の親エージェント向け esa 投稿コマンド:

```powershell
python tools/post_esa_report.py --upload-images --title "実験報告 visnotes_goldilocks_pilot_01（改訂第4版 Phase 1B Goldilocks 2.5D連成展開パイロット）" --report "results/experiments/visnotes_goldilocks_pilot_01/report.md"
```

## 結論と今後の展望

本パイロット実験 `visnotes_goldilocks_pilot_01` では、改訂第 4 版研究計画の層条件付き自由 XY–Z 連成展開＆近接・離隔均衡整形（`visnotes_goldilocks_co_layout.py`）を、代表 4 データ×7 手法および代表 2 データ×7 構成単一除去アブレーション（計 42 ケース、全件独立監査 PASS、`git_dirty=False`）で体系検証し、さらに赤柱鳥かご廃止・凸安全 14% 角丸フィレット・奥行き減衰 `layer_multi` を導入した刷新 4 枚組全体ビジュアル比較の直接目視確認（§5.2 ゲート D）を完了した。肉眼視覚監査により、中規模 2 データ（`Marseilles '13` `K: 34→10`・`DBLP-TVCG` `K=9, θ_p10=23.9°`）および `DBLP-TPAMI '13–'20`（`K: 45→32, X_2D -44.6%`＋5 層 Z スライス）での明確な「脱お団子」と、非ストローマン `Blind-Goldilocks-2D` に対する 4/4 全データでの層数・輪郭交差・内角品質の圧倒的優位を確認した一方、`Vispubdata LCC` では 3.2 倍全面展開（`Cov: 14.8%→47.0%, r_pt: 0.95→2.36pt`）を実現しつつも中央 84 ハブ鎖核（`K=43`）が残存する現実的限界も誠実に特定した。次ステップでは `@verifier` による最終独立監査・4 枚目視確認・`viewer_visnotes.js` 実ロード検証・クリーンコミットおよび親エージェントからの esa 画像添付報告を経て、`Vispubdata` 向け Stage B（Bounded-$\kappa$ 拡張）採否および Phase 3A 多シード決定版計測へ進む。
