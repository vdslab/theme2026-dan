# 実験報告 `visnotes_fixed_height_final_01`（単一クリーンコミット・高速化完了・全 8 データ × 36 seed 固定高さ `H_ref` 最終統合ベンチマーク）

- **実験 ID**: `visnotes_fixed_height_final_01`
- **esa 報告 URL**: https://vdslab.esa.io/posts/9706
- **関連報告**: 承認済み統合計画 (https://vdslab.esa.io/posts/9705) ／ 先行実験: `gap_03` (https://vdslab.esa.io/posts/9701), `gap_04` (https://vdslab.esa.io/posts/9702), `gap_05` (https://vdslab.esa.io/posts/9703)
- **実施日**: 2026-12-26（UTC `2026-12-25T16:27:04Z` 〜 `23:06:19Z`）
- **Git ブランチ / 単一コミット**: `feat/visnotes-clean-fast-fixed-height` @ `70d41887d6b411a45288b2a1d5080e3330a6af9f`（**`git_dirty = false`**, `git_dirty_files = []`, 未追跡は本実験出力 `results/experiments/visnotes_fixed_height_final_01/` のみ）
- **単一 DLL ペア SHA-256**:
  - `native/build/compact_search.dll` (`v5`, `cpp_v5`: **144/144**, Python fallback: `0`): `69f9d4f2582909bb5536c50dbd7bfe2d93503b58a32ef1f249260f6404fde7a3`
  - `native/build/co_unfold_kernel.dll`: `5d7ba7acb54a271bc8070663813f86fdfc3060bae3d867399e4343fe7072c557`
- **確認済み指示・スキル**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - `.agents/skills/run-experiment/SKILL.md`
  - `.agents/skills/report-experiment-to-esa/SKILL.md`
- **評価指標除外ポリシー**: 全主評価 CSV **7 本**・表・図において、`B_phys`・`B_int`・`ink_ratio_35`・`b_unit_h`・`pillar_ink_length_35`・`projected_mean_pillar`・`masuta` を **完全除外（0 件）** した。内部最適化診断量のみ `sa_opt_diagnostics_only.csv` へ分離保存している。
- **独立監査ステータス**: `@verifier [phase2-pass]`（全不変条件・パリティ・再現性・禁止語句・代表 JSON・独立 `fast_eval` 再スコア `max_diff=0.00e+00` 確認済み）。

---

## 1. 目的・実験条件・事前ゲート

### 1.1 目的

Phase 1 で実装した高速・厳密再現基盤（C++17 `compact_search_v5`・`fast_eval.py`・Stage 1 `skip_final_eval`＋高速交差表注入・`layer_heights` 保存）を用い、**単一クリーンコミット（`git_dirty=false`）・単一 DLL ペア** 下で以下を統一再実行し、PacificVis 2027 VisNotes 原稿の最終エビデンスを確定させる。

1. **全 8 公開データ × 全 36 seed**（6 データ `n=5`、大規模 2 データ `vispubdata_2010_2021_lcc` / `dblp_tvcg_2013_2020` `n=3`、`greedy_firstfit` `n=1`）の `Blind-2D` を含む 5 手法比較（計 **152 行**）。
2. 共通固定高さ $H_{\mathrm{ref}}$ 下での **`two-elevation` 固定 $K$ SA**（`0.5 Ω_{35°} + 0.5 Ω_{18°}`, 8,000 反復）および無次元 WF 層間隔配分（`beta_pil = 0.25, beta_reg = 2.0, alpha_min = 0.45, alpha_max = 2.25`）の検証。
3. **しきい値ゼロ `(K, X_2D)` パレート選択ルール** による `Mode-Selected (Ours)` のオラクル一致確認（36/36）。
4. 既存 **`goldilocks_bench_01` の 21 アブレーション・18 $\tau$-sweep** の $H_{\mathrm{ref}}$ 再スコア、および **Tab. 2 固定座標 10 データ** の来歴・`compact_search_v5` パリティ同期。

### 1.2 実行環境・ハイパーパラメータ

- **環境**: `.venv\Scripts\python.exe`（`Python 3.11.5`, `numpy 2.4.6`, `scipy 1.17.1`, `shapely 2.1.2`, `geos 3.13.1`, Windows 10, `cpu_count=8`, `total_gib=7.825 GiB`, 終了時 `avail_gib=1.973 GiB`, `load=74%`, BLAS 全 1 スレッド制限, `max_workers=1`）
- **最適化パラメータ**: `budget=8000`, `t_outer=3`, `wf_best_cfg=(beta_pil=0.25, beta_reg=2.0, alpha_min=0.45)`, `alpha_max=2.25`, `two_elev_lambda_c=4.0`, `two_elev_eta=1.0`, `gamma_scale_s=True`, `lambda_x=0.05`, `move_weights=[47, 48, 2, 3]`, `p_def=0.56`, `selected_t0_mode=heuristic`, `target_acc=0.20`, `w_vis=5`, `full_width_band=True`, `include_5dv_band=False`
- **実行コード**: `experiments/visnotes_fixed_height_final_01/run_final_bench.py`（`--mode pre_gate` / `--mode final --t0-mode heuristic --resume`）
- **入力 SHA-256（全 8 件実ディスク一致）**: `dblp_tpami` (`54b13b28...`), `dblp_tor_2020` (`e6ca831a...`), `dblp_tvcg` (`01ae9296...`), `marseille_fixed` (`cd241230...`), `dblp_thms_2023` (`4ecc31a0...`), `dblp_tpami_2020` (`9b4a28bc...`), `vispubdata_2010_2021_lcc` (`7376d371...`), `dblp_tvcg_2013_2020` (`d5e89a14...`)

### 1.3 事前ゲート（`pre_gate`, `620.3 s`）

`T0 >= 10` の 4 データで `two-elevation × {heuristic, warm_5pct}` を比較した結果、**4/4 全件で `heuristic` が `MVAR@35°`・$\Delta P(z)$ とも優位** であったため、本番設定に **`heuristic`** を誠実に採択した（`all_inv4_passed=True`）。

| データセット（`proposed_free`） | `heuristic` `T0` / `MVAR@35°` / `ΔP(z)` | `warm_5pct` `T0` / `MVAR@35°` / `ΔP(z)` | 差（`warm - heur`） |
| --- | :---: | :---: | ---: |
| `marseille_fixed` | `10.60` / **`0.8660`** / `-2` | `1.73` / `0.8501` / `-1` | `-0.0159` |
| `dblp_tpami_2020` | `15.55` / **`0.4897`** / `-125` | `3.64` / `0.4874` / `-112` | `-0.0023` |
| `vispubdata_2010_2021_lcc` | `40.86` / **`0.3889`** / `-180` | `3.35` / `0.3829` / `-146` | `-0.0060` |
| `dblp_tvcg_2013_2020` | `27.34` / **`0.3707`** / `-330` | `5.51` / `0.3602` / `-321` | `-0.0105` |

- `dblp_tvcg / proposed_fixedxy` `P(z)` ガード確認: `heuristic` は `8 → 10 (+2)`（ただし `MVAR@35°: 0.8030 → 0.8152`）、`warm_5pct` は `8 → 8 (+0)`（`0.8030 → 0.8108`）。

---

## 2. 高速化の実測効果

総壁時計時間 `23,959.0 s` のうち、**`15,222.8 s` はホストスリープを跨いだ 1 行（`dblp_tor_2020 / proposed_anchored_025 / seed 2`）** であり、計算時間異常ではない。正常 151 行の実測集計は以下の通り。

| 工程 | 従来（`gap_04` / `gap_05`） | `final_01` 実測 | 実測倍率 |
| --- | ---: | ---: | ---: |
| Stage 2 SA（対 `gap_04` `dual_elev` 18 本） | `1,823.9 s / 18 = 101.3 s/run` | **`310.35 s / 144 = 2.16 s/run`** | **`47.0×`** |
| Stage 2 SA（対 `gap_04` 全 42 本） | `3,073.7 s / 42 = 73.2 s/run` | **`310.35 s / 144 = 2.16 s/run`** | **`34.0×`** |
| Stage 2 Eval（正常 151 行*, 対 `gap_05` 60 行） | `4,232.4 s / 60 = 70.5 s/row` | **`1,644.28 s / 151 = 10.89 s/row`** | **`6.5×`** |
| Stage 1 `vispubdata / fixedxy`（`s0–2`） | `104.5, 108.7 s`（平均 `106.6 s`） | **`30.31 s`**（平均） | **`3.5×`** |
| Stage 1 `vispubdata / free`（`s0–2`） | `312.6, 305.6 s`（平均 `309.1 s`） | **`169.49 s`**（平均） | **`1.8×`** |
| 全体図レンダリング（2 図, `layer_heights` 保存） | `4m20s`（`gap_05` 2 図） | **`~10 s`**（Shapely 再計算 0） | **`~26×`** |

*\*ホストスリープ跨ぎ 1 行（`eval_seconds = 15,222.84 s`）を除外。Stage 1 合計（144 生成 + 8 greedy）は `5,386.10 s`。*

---

## 3. 主要評価結果（全 8 データ × 全 36 seed）

### 3.1 `Blind-2D @ H_ref` 逆転結果（`blind2d_reversal_summary.csv`）

共通固定高さ $H_{\mathrm{ref}}$＋`two-elevation` SA＋WF（`beta_pil=0.25, beta_reg=2.0, alpha_min=0.45`）における **36 seed 比較**。**`reopt`・`post` とも `33/36` で `Mode-Selected (Ours)` が `Blind-2D` に勝利** した。

| データセット | `n` | `K` (`Blind` / `Sel` / `Greedy`) | `Blind-2D` (`post` / `reopt`) | `Ours` (`post` / `reopt`) | `Greedy` | paired med Δ (`Sel-Blind`) | 勝敗 vs `Blind` | 勝敗 vs `Greedy` | `picked_free` |
| --- | :---: | :---: | :---: | :---: | ---: | ---: | :---: | :---: | :---: |
| `dblp_tpami` | 5 | `4.0 / 3.0 / 3` | `0.8071 / 0.8325` | `0.9949 / 0.9958` | `0.9977` | **`+0.1633`** | **5/5** | 0/5* | 0/5 |
| `dblp_tor_2020` | 5 | `10.0 / 3.0 / 3` | `0.5883 / 0.6265` | `0.9919 / 0.9918` | `0.9943` | **`+0.3674`** | **5/5** | 0/5* | 0/5 |
| `dblp_tvcg` | 5 | `23.0 / 10.0 / 10` | `0.5377 / 0.5744` | `0.8003 / 0.8097` | `0.7706` | **`+0.2387`** | **5/5** | **5/5** | 0/5 |
| `marseille_fixed` | 5 | `14.0 / 9.0 / 36` | `0.7518 / 0.7518` | `0.7909 / 0.8230` | `0.6122` | **`+0.0572`** | **5/5** | **5/5** | **5/5** |
| `dblp_thms_2023` | 5 | `34.0 / 17.0 / 17` | `0.5283 / 0.5545` | `0.9658 / 0.9664` | `0.9631` | **`+0.4145`** | **5/5** | **5/5** | 0/5 |
| **`dblp_tpami_2020`** | 5 | `50.0 / 38.0 / 58` | **`0.4634 / 0.4631`** | `0.4377 / 0.4482` | `0.3245` | **`-0.0090`** | **2/5** | **5/5** | **5/5** |
| `vispubdata_2010_2021_lcc` | 3 | `97.0 / 39.0 / 47` | `0.3131 / 0.3252` | `0.5929 / 0.5936` | `0.5075` | **`+0.2728`** | **3/3** | **3/3** | 0/3 |
| `dblp_tvcg_2013_2020` | 3 | `135.0 / 41.0 / 50` | `0.3600 / 0.3654` | `0.4667 / 0.4748` | `0.4028` | **`+0.1082`** | **3/3** | **3/3** | 0/3 |
| **合計** | **36** | — | — | — | — | — | **33/36** | **26/36** | **10/36** |

*\*飽和 `K=3` の 2 データ（`dblp_tpami`, `dblp_tor_2020`）では `Greedy` との差が `-0.0020` / `-0.0025` であり、非飽和 `K > 3` 全 6 データでは **`26/26 (100%)`** 勝利。*

- **重要（率直記録）: `dblp_tpami_2020` の `Blind-2D` 敗戦 3/5**: `seed 0–4` の `Sel - Blind`（`reopt MVAR@35°`）は **`[+0.0266, -0.0364, +0.0266, -0.0090, -0.0251]`** であり、`seed 1, 3, 4` の 3 件で `Blind-2D`（中央値 `K=50, X_2D=59,099`）が `Ours free`（中央値 `K=38, X_2D=33,235`）をわずかに上回った。一方、層数 `K` は `-12`、2D 交差 `X_2D` は **`-43.8%`**、2.5D 交差 `X_2.5D` は **`23,760 → 13,636 (-42.6%)`** と構造的コンパクトさでは `Ours` が優位で、`Greedy` 比では **5/5 全勝（`+0.1236`）** である。

### 3.2 しきい値ゼロ `(K, X_2D)` パレート選択ルール（`mode_selected_36seeds.csv`）

$$\text{select } \texttt{free} \iff (K_{\mathrm{free}} < K_{\mathrm{fixedxy}}) \land (X_{\mathrm{2D}}(P_{\mathrm{free}}) < X_{\mathrm{2D}}(P^{(0)}))$$

- **オラクル一致率**: `oracle_reopt = 36/36`、`oracle_post = 36/36`（完全一致）
- **`free` 選択**: `picked_free = 10/36`（`marseille_fixed` 5/5、`dblp_tpami_2020` 5/5；`dblp_tvcg` は $\Delta K = -1$ でも $X_{\mathrm{2D}}$ が `1.46×` に増えるため安全に `fixedxy` を選択）
- **対 `Greedy`**: `MVAR@35°` **`26/36`**（非飽和 `K>3` は `26/26`）、`X_2.5D` **`21/36`**

### 3.3 副次指標抜粋（`joint_final_agg.csv`, `reopt` 中央値）

| データセット | `Ours` 手法 | `MVAR@18°` | `CVR80` | `SOP_50` | `0.20H_min` | `X_2.5D` | `P(z)` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tpami` | `fixedxy` | 0.9961 | 0.9835 | 0 | 1.0000 | 12.5 | 0 |
| `dblp_tor_2020` | `fixedxy` | 0.9953 | 0.9784 | 0 | 1.0000 | 26.0 | 0 |
| `dblp_tvcg` | `fixedxy` | 0.8970 | 0.5679 | 7 | 0.9312 | 1,746.5 | 9 |
| `marseille_fixed` | `free` | 0.9280 | 0.6369 | 3 | 0.9308 | 464.5 | 2 |
| `dblp_thms_2023` | `fixedxy` | 0.9924 | 0.8621 | 0 | 0.9751 | 543.0 | 7 |
| `dblp_tpami_2020` | `free` | 0.6196 | 0.2218 | 518 | 0.5710 | 13,635.5 | 509 |
| `vispubdata_2010_2021_lcc` | `fixedxy` | 0.7771 | 0.3386 | 427 | 0.6997 | 17,051.5 | 891 |
| `dblp_tvcg_2013_2020` | `fixedxy` | 0.6414 | 0.2421 | 728 | 0.6218 | 31,320.5 | 1,161 |

---

## 4. 補助ベンチマーク（21 アブレーション・18 $\tau$-sweep・Tab. 2 10 データ）

### 4.1 21 アブレーション @ $H_{\mathrm{ref}}$（`ablation_21_href.csv`, 21/21 欠落 0, `wf_best`）

| 変種（vs `full` `ΔMVAR@35°`） | `marseille_fixed` (`full=0.8288`) | `dblp_tvcg` (`full=0.6623`) | `dblp_tpami_2020` (`full=0.4876`) |
| --- | ---: | ---: | ---: |
| `wo_preconditioner` | **`-0.1895`** (`K: 8→19`) | **`-0.0312`** (`K: 9→11`) | **`-0.0987`** (`K: 30→36`) |
| `wo_layer_masking` | `-0.0439` | `-0.0254` | `-0.0334` |
| `wo_starrize` | `+0.0013` | `+0.0112` | **`-0.1351`** (`K: 30→49`) |
| `wo_hinge_unfolder` | `0.0000` | `-0.0036` | `-0.0368` |
| `wo_crossing_z` | `-0.0160` | `0.0000` | `-0.0115` |
| `wo_z_fixed_polish` | `-0.0034` | `0.0000` | `-0.0250` |

### 4.2 18 $\tau$-sweep @ $H_{\mathrm{ref}}$（`pareto_tau_18_href.csv`, 18/18 欠落 0, `wf_best` `MVAR@35°`）

- **`marseille_fixed`**: `τ=0: 0.6162 (K=34)` → `0.10: 0.6262 (21)` → `0.15: 0.7636 (17)` → **`0.25: 0.8518 (11)`** → `0.35: 0.8204 (13)` → `∞: 0.8288 (8)`
- **`dblp_tvcg`**: **`τ=0: 0.8030 (K=10)`** → `0.10: 0.7645 (9)` → `0.15: 0.7644 (9)` → `0.25: 0.7646 (9)` → `0.35: 0.7646 (9)` → `∞: 0.6623 (9)`
- **`dblp_tpami_2020`**: `τ=0: 0.3936 (K=45)` → `0.10: 0.3865 (40)` → `0.15: 0.3707 (39)` → `0.25: 0.3708 (43)` → `0.35: 0.3768 (42)` → **`∞: 0.4876 (30)`**

### 4.3 Tab. 2 固定座標 10 データ同期（`fixed_coord_10ds_summary.csv`, `10/10` パリティ OK）

全 10 データで `v5_seed0_eval_parity_ok=True`（`max_rel_err=2.631e-15`）、`overlap_violations=0`、`B_phys` 除外・`SOP_50` (Qu→Ours) 置換を確認。来歴: `canopy_bench_01` 6 件（commit `2e5b5ab8...`）・`scale_1k_bench_01` 4 件（commit `3fc39956...`）、元 DLL SHA-256 `7ec8c9fb...`。

| データセット | `|V|` / `|E|` | `K` (`Qu→Ours`) | `SOP_50` (`Qu→Ours`) | `P(z)` (`Qu→Ours`) | `MVAR` (`Qu→Ours`) | `v5` 相対誤差 |
| --- | :---: | :---: | :---: | :---: | :---: | ---: |
| `dblp_tpami` | `314 / 126` | `3 → 3` | `0 → 0` | `0 → 0` | `0.9733 → 0.9793` | `1.41e-16` |
| `dblp_tor_2020` | `527 / 232` | `3 → 3` | `0 → 0` | `0 → 0` | `0.9672 → 0.9764` | `0.00e+00` |
| `dblp_tvcg` | `1,008 / 429` | `10 → 10` | `110 → 64` | `81 → 17` | `0.6574 → 0.7609` | `9.18e-16` |
| `marseille_fixed` | `137 / 126` | `36 → 34` | `75 → 71` | `0 → 0` | `0.4555 → 0.4982` | `8.41e-16` |
| `dblp_thms_2023` | `1,754 / 635` | `17 → 17` | `7 → 1` | `55 → 8` | `0.8827 → 0.9244` | `0.00e+00` |
| `dblp_tpami_2020` | `2,054 / 947` | `58 → 46` | `644 → 577` | `1,949 → 703` | `0.2860 → 0.3537` | `1.09e-15` |
| `vispubdata_2010_2021_lcc` | `2,988 / 1,419` | `46 → 38` | `822 → 654` | `2,018 → 823` | `0.3902 → 0.4927` | `9.54e-16` |
| `cornell_contact_high_school_top1050` | `300 / 1,050` | `39 → 36` | `869 → 694` | `628 → 283` | `0.3005 → 0.4178` | `4.82e-16` |
| `dblp_tvcg_2013_2020` | `3,460 / 1,570` | `50 → 42` | `974 → 859` | `2,478 → 1,130` | `0.3397 → 0.4033` | `2.63e-15` |
| `cornell_email_enron_full` | `143 / 1,512` | `88 → 85` | `624 → 596` | `1,015 → 671` | `0.1694 → 0.2179` | `0.00e+00` |

---

## 5. ビジュアル比較と不変条件検証

### 5.1 統合ベンチマーク要約（`Blind-2D` 逆転・パレート選択・21 アブレーション・高速化）

![visnotes_fixed_height_final_01 統合ベンチマーク要約](figures/final_01_benchmark_overview.png)

### 5.2 全体 2.5D スタジオ比較（`el=35°, az=45°, H_ref`, 単調 sapphire→ice-cyan, 3 層影, Focus+Context 上位 12 ハブ柱, `p2–p98` + `2.2×` 拡大インセット）

![主要4データセットの全体2.5Dスタジオ比較（el=35°）](figures/final_01_overall_25d_comparison.png)

- 従来の `el=18°`・異相 4 色・全柱均等描画の濁りと比較して、**`el=35°`（評価角と一致）＋単調クールランプ＋3 層ドロップシャドウ＋大気フェード＋Focus+Context ハブ強調** により、`Vispubdata` (`K=97→39`, `0.325→0.594`)・`DBLP-TVCG '13-'20` (`K=135→41`, `0.365→0.475`)・`DBLP-TVCG '15-'17` (`K=23→10`, `0.574→0.810`)・`Marseilles '13` (`K=14→8`, `0.752→0.866`) における遮蔽低減と層分離が一目で把握できるようになった。

### 5.3 不変条件・監査結果

- **`152/152` 行**: `empty_layer_count=0`, `overlap_violations=0`, `height_order_violations=0`, `invariant_4p_passed=True`
- **KKT / パリティ精度**: `max_kkt_u=4.75e-14`, `max_kkt_dh=1.40e-13`, `max_v5_init_rel_err=2.53e-15`, `max_v5_reopt_rel_err=4.29e-15`（全件 `<= 1e-12`）
- **SA 貫通数回帰**: `pz_regressed_sa_count = 22/144`（`two-elevation` 遮蔽項優先トレードオフとして率直記録）
- **代表 64 JSON**: 全件 `overlap_violations=0`, `empty=0`, `self_intersections=0`, 有効な `layer_heights` 同梱
- **独立 `fast_eval` 再スコア**: 代表 4 件 × 全 11 指標で **`max_diff=0.00e+00`**

---

## 6. 確認済み事項・未検証境界・成果物参照先

- **成果物ディレクトリ**: `results/experiments/visnotes_fixed_height_final_01/`
  - `manifest.json`, `joint_final_per_run.csv`, `joint_final_agg.csv`, `mode_selected_36seeds.csv`, `blind2d_reversal_summary.csv`, `ablation_21_href.csv`, `pareto_tau_18_href.csv`, `fixed_coord_10ds_summary.csv`, `sa_opt_diagnostics_only.csv`, `pre_gate/pre_gate_summary.json`, `stage1_layouts/`, `layouts/`（64 代表 JSON）, `figures/final_01_benchmark_overview.png`, `figures/final_01_overall_25d_comparison.png`
- **実行コード**: `experiments/visnotes_fixed_height_final_01/{run_final_bench.py, fast_eval.py, compact_search_v5_bridge.py}`, `native/compact_search.{h,cpp}`, `native/co_unfold_kernel.py`
- **終了理由**: 計画した全 152 主計測＋21 アブレーション＋18 $\tau$-sweep＋Tab. 2 10 データ同期＋独立監査を完遂したため正常終了。
- **未検証・留意事項**:
  1. `dblp_tor_2020 / proposed_anchored_025 / s2` の `eval_seconds=15,222.8s` はホストスリープ跨ぎ（正常 151 行合計 `1,644.3 s`）。
  2. Tab. 2 の元 10 データレイアウト生成自体は過去コミット（`2e5b5ab8` / `3fc39956`, DLL `7ec8c9fb`）由来であり、本実験では `compact_search_v5` 評価パリティ（`<= 2.63e-15`）と禁止列除外を確認した。
  3. 本記事作成時点では `pacificvis2027-visnotes-dan` の最終 5 図 2 表生成・`document.tex` 更新・Docker `make check`・全 6 頁目視確認（Phase 3–5）は並行進行中。

---

## 結論と今後の展望

単一クリーンコミット（`70d41887`, `git_dirty=false`）・単一 DLL ペア下で完遂した **`visnotes_fixed_height_final_01`** により、① **大幅な計算高速化**（Stage 2 SA **`34–47×`**, Stage 2 Eval **`6.5×`**, Stage 1 `Vispubdata fixedxy` **`3.5×`**, 描画 **`~26×`**）、② **`Blind-2D @ H_ref` に対する `33/36` 勝利**（`dblp_tpami_2020` のみ `2/5`・`seed 1/3/4` で微小敗北を率直記録）、③ **しきい値ゼロ `(K, X_2D)` パレート選択ルールの `36/36` 完全オラクル一致**（`picked_free=10/36`、対 `Greedy` 非飽和 `K>3` で **`26/26`**）、④ **21 アブレーション・18 $\tau$-sweep・Tab. 2 10 データ同期・禁止柱長指標 0 件・全不変条件 PASS** が確立された。また、`el=35°`・単調 sapphire→ice-cyan ランプ・3 層影・Focus+Context ハブ強調による刷新ビジュアルにより、固定高さ下の視認性向上を直感的に提示できることも実証された。今後は本確定データを `pacificvis2027-visnotes-dan` の 5 図 2 表と原稿（`document.tex`、`two-elevation` 表記統一、6 ページ厳守、`make check`）へ統合し、最終目視監査を経て PacificVis 2027 VisNotes 締切（`2027-01-04 23:59 AoE`）までに提出版を凍結する。
