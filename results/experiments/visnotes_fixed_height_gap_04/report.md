# 実験報告 `visnotes_fixed_height_gap_04`（全8データ `dual_elev` / SA / 多seed追加検証・`vispubdata` XY抑止 5/5 NO-GO）

- **実験ID**: `visnotes_fixed_height_gap_04`（前実験: `visnotes_fixed_height_gap_03`, https://vdslab.esa.io/posts/9701）
- **esa 報告 URL**: https://vdslab.esa.io/posts/9702
- **実施日**: 2026-12-25
- **Git ブランチ / コミット**: `feat/visnotes-fixed-height-gap-04` @ `25d7e548f276971fd12b46dfa80382c1383cd4af`（`git_dirty = true`: `experiments/visnotes_visibility.py` 1 行修正＋新規実験・テストディレクトリのみ；原本データ・既存表示 JSON・`gap_01`・`gap_03`・`goldilocks_bench_01`・`pacificvis2027-visnotes-dan` は非変更）
- **確認済み指示・スキル**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`（専用ブランチ作成、原本/既存表示 JSON/過去結果の非上書き、esa 報告と末尾 `## 結論と今後の展望`、全体ビジュアル比較画像の添付、検証済み／未検証・保留の明記）
  - `.agents/skills/run-experiment/SKILL.md`（同一条件比較、計算予算・seed・SHA-256・実行コマンド・環境差・失敗/保留の記録）
  - `.agents/skills/report-experiment-to-esa/SKILL.md`（`vdslab` チーム `ゼミ/大学院/dan` への `--upload-images` 投稿、認証情報の非露出）
- **評価指標ポリシー（重要）**: ユーザー方針に基づき、**総物理柱長 `B_phys` および同一 XY 下で `B_phys` に厳密正比例する `ink_ratio_35`（さらに `b_unit_h`・`pillar_ink_length_35`）を主評価指標・主表・メトリックカードから除外**した。`RQ-OPT` の 5 項 $\Delta J_s$ 分解表でのみ、最適化目的関数の寄与監査ログとして $s \cdot \Delta B_{\mathrm{int}}$（`opt_delta_sBint`）を明示注記付きで掲載する。
- **帯窓評価の定義注記**: `opt_full` の `H_floor` 評価における `0.20H` 帯窓指標（`b020_min` 等）は、`H_floor` に追随させず **固定物理帯幅 `0.20 × H_ref`** を用いて算出している（全評価 `is_full_width = True`）。
- **ネイティブ DLL ハッシュ差異注記**: 本作業ツリーの `native/build/co_unfold_kernel.dll` SHA-256 は `3e597f2db33ce3c2e3a004e3ace517293d13467a45cc6af7a88587096b74ff5a` であり、`visnotes_goldilocks_bench_01`（commit `db66102b`）の `91f7222ee6583cdb905515ebbf0a16a19c52543179ec1d913d46a5e5505fbfb4` と異なる。この差異による `extra3` 再生成時の非一致（13/36 件）を Section 5 に全件記録する。
- **独立監査ステータス**: 全 3 実行コンポーネント（`sa_rob_missing` #638, `xy_vispubdata` #642, `opt_full` #648）すべて独立検証 **PASS**。

---

## 1. 目的と `gap_03` からの継続課題

前実験 `visnotes_fixed_height_gap_03`（https://vdslab.esa.io/posts/9701）で確立した Water-Filling（WF）既定値 `wf_best = (β_pil=0.25, β_reg=2.0, α_min=0.45)`・目的関数再較正 `dual_elev`・適応初期温度 SA `e_adapt_t0_warm_rebal`・XY 膨張抑止パイロットの検証は、一部データセット（`marseille_fixed`, `dblp_tpami_2020`, `dblp_tvcg_2013_2020` 等）に留まっていた。本実験 `visnotes_fixed_height_gap_04` では、以下の未カバー領域を埋めて全 8 公開データでの一般化可否を確定する。

1. **`opt_full`（42 run）**: 未検証 6 データの `proposed_free @ H_ref`（`current` / `gamma_s_vis_boost` / `dual_elev`）、全 8 データの `proposed_fixedxy @ H_ref`（`current` / `dual_elev`）、逆圧縮 4 データの `proposed_free @ H_floor`（`current` / `dual_elev`）を網羅し、`gap_03` の 2 データ（`marseille_fixed`, `dblp_tpami_2020` の `free @ H_ref`）と統合して全 8 データの勝敗およびラベル不要フォールバック規則を検証する。
2. **`sa_rob_missing`**: `RQ-SA` アブレーションの未実施 5 データ（`dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `dblp_thms_2023`, `vispubdata_2010_2021_lcc`）を `gap_03` と同一条件（`wf_ctrl`・`budget=8,000`）で実行して全 8 データを統合する。あわせて `seed 0–4` が未保存だった追加 3 データ（`dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`）のレイアウトを再生成し、`H_ref` 多 seed ロバスト性と 6 データ 30 seed フォールバック集計を完了する。
3. **`xy_vispubdata`**: `gap_03` で 4/4 NO-GO だった `free_aref_cap`（`κ=1.5`）を最大規模 `vispubdata_2010_2021_lcc` で検証し、大規模データでも同様の膨張・可視性悪化が生じるかを確認する（`free_aref_rebal` は `gap_03` で同等以下 NO-GO 済みのため省略）。

---

## 2. 実行コード・再実行コマンド・来歴（Provenance）

| コンポーネント | 実行コード | 成果物ルート | 実行時間 | 環境（Python / NumPy / SciPy / Shapely） |
| --- | --- | --- | --- | --- |
| `opt_full` (42 run + 監査) | `experiments/visnotes_fixed_height_gap_04/run_opt_full.py` | `results/experiments/visnotes_fixed_height_gap_04/opt_full/` | `5,061.3 s`（SA 合計 `3,073.7 s`、42 件 `elapsed` 合計 `4,121.2 s`） | `3.11.5` / `1.26.1` / `1.11.3` / `2.1.2`（BLAS=1, `max_workers=1`） |
| `sa_rob_missing` (SA 5 + extra3 多seed) | `experiments/visnotes_fixed_height_gap_04/run_sa_and_rob_missing.py --resume` | `results/experiments/visnotes_fixed_height_gap_04/sa_rob_missing/` | `2,331.4 s`（SA 5 データ `802.0 s`, `rob_extra3` `1,521.3 s`） | `3.11.5` / `1.26.1` / `1.11.3` / `2.1.2`（BLAS=1, `max_workers=1`） |
| `xy_vispubdata` (`free_aref_cap`) | `experiments/visnotes_fixed_height_gap_04/run_xy_vispubdata.py` | `results/experiments/visnotes_fixed_height_gap_04/xy_vispubdata/` | `1,241.3 s`（solve `733.6 s`、8 行 score 含む） | `3.11.5` / `1.26.1` / `1.11.3` / `2.1.2`（BLAS=1, `max_workers=1`） |
| 可視化生成（3 図 PNG+PDF） | `experiments/visnotes_fixed_height_gap_04/render_visuals_04.py` | `results/experiments/visnotes_fixed_height_gap_04/figures/` | — | `3.11.5`（Matplotlib FontType-42, 300 dpi） |

- **共通ベースライン来歴**: `results/experiments/visnotes_goldilocks_bench_01/manifest.json`（SHA-256: `750bfef503ce4793de066971beb93ff11522922dcf313ff198fe8ef6739e8ce1`, commit `db66102ba9ec5226f4d5d1fa022d3a3286bffee8`, `dirty=false`）。
- **`gap_03` 再利用データ**:
  - `opt_all8_merged_summary.csv` の `marseille_fixed` / `dblp_tpami_2020`（`proposed_free @ H_ref` の `current`, `gamma_s_vis_boost`, `dual_elev`）は `visnotes_fixed_height_gap_03/opt_sa/layouts/opt/` の結果を統合。
  - `sa_ablation_all8_merged.csv` の `marseille_fixed` / `dblp_tpami_2020` / `dblp_tvcg_2013_2020` は `visnotes_fixed_height_gap_03/opt_sa/sa_ablation.csv`（SHA-256: `03bde964...`）を統合。
  - `fallback_all6_merged_summary.json` は `visnotes_fixed_height_gap_03/wf_rob/fallback_guard_eval.csv`（SHA-256: `9439c4f2...`）と統合。
- **主要出力 SHA-256**:
  - `opt_full_results.csv` (42 行): `dd6dcc8d...` / `opt_all8_merged_summary.csv` (80 行): `8b9e4029...` / `opt_all8_winloss.json`: `d39e7650...`
  - `sa_ablation_all8_merged.csv` (24 行): `fc4f7867...` / `multiseed_h_ref_extra3.csv` (144 行): `6a9b88ea...` / `fallback_extra3.csv` (180 行): `1e65dd73...` / `fallback_all6_merged_summary.json`: `3c40e89c...`
  - `xy_vispubdata_summary.csv` (8 行): `manifest.json` およびレイアウト SHA-256 `e9225eba06241394d34c970e44678eb760688dd67c357086dfb964b4cfbdd80b` を記録。

```powershell
# 全プロセス単一スレッド BLAS で実行
$env:OMP_NUM_THREADS="1"; $env:OPENBLAS_NUM_THREADS="1"; $env:MKL_NUM_THREADS="1"
$env:BLIS_NUM_THREADS="1"; $env:NUMEXPR_NUM_THREADS="1"

python -B experiments/visnotes_fixed_height_gap_04/run_opt_full.py
python -B experiments/visnotes_fixed_height_gap_04/run_sa_and_rob_missing.py --resume
python -B experiments/visnotes_fixed_height_gap_04/run_xy_vispubdata.py
python -B -m experiments.visnotes_fixed_height_gap_04.render_visuals_04
```

---

## 3. 全 8 データ `RQ-OPT` 本検証（`opt_full`, 42/42 PASS）

`opt_full` の全 42 run は独立監査（`opt_full/audit.json`）で **42/42 PASS** した（`empty=0`, `overlap_violations=0`, `height_order_violations=0`, `invariant_4_prime=True`, `max_decomp_error_5term = 6.821e-12`, `max_kkt_u = 4.174e-14`, `max_kkt_dh = 8.082e-14`）。パラメータは `budget=8,000`, `seed=0`, `α=0.25`, `γ_base=0.25`, `λ_x=0.05`, `μ=0.5`, `p_def=0.5` で、`current`（`γ_scale_s=False, λ_c=1.0, η=0.0, dual_elev=False`）、`gamma_s_vis_boost`（`True, 4.0, 1.0, False`）、`dual_elev`（`True, 4.0, 1.0, True`）を比較した。

### 3.1 勝敗総括（`opt_all8_winloss.json` & `opt_all8_merged_summary.csv`）

**`dual_elev` 対 `current`（同一初期解・同一 `budget=8,000`）**:

| 評価レジーム | `wf_ctrl` 勝敗 (`MVAR@35°`) | `wf_ctrl` 平均 `ΔM35` | `wf_best` 勝敗 (`MVAR@35°`) | `wf_best` 平均 `ΔM35` | `wf_best` `MVAR@18°` |
| --- | :---: | :---: | :---: | :---: | :---: |
| `free @ H_ref` (n=8) | **7/8** (7W–0T–1L) | `+0.0099` | **8/8** (8W–0T–0L) | **`+0.0128`** | **8/8** (`+0.0167`) |
| `fixedxy @ H_ref` (n=8) | **7/8** (7W–0T–1L) | `+0.0055` | **7/8** (7W–0T–1L) | `+0.0056` | **7/8** (`+0.0087`) |
| `free @ H_floor` (n=4) | **3/4** (3W–0T–1L) | `+0.0049` | **3/4** (3W–0T–1L) | `+0.0065` | **4/4** (`+0.0155`) |

- **`dual_elev` 対 `posthoc_baseline`（WF のみ適用）**: `wf_best` 下で `free @ H_ref` は平均 `ΔM35=+0.0166` / `ΔM18=+0.0148` / `Δb020_min=+0.0193` / `ΔP(z)=-95.6`（`wf_ctrl`: `+0.0123 / +0.0095 / +0.0240 / -95.6`）。`fixedxy @ H_ref` は `ΔM35=+0.0034` / `ΔM18=+0.0074` / `Δb020_min=+0.0090` / `ΔP(z)=-19.5`（`wf_ctrl`: `+0.0029 / +0.0044 / +0.0026 / -19.5`）。
- **35° 特化 `gamma_s_vis_boost` 対両仰角 `dual_elev`（`opt_full` 新規 6 データの `free @ H_ref`）**:
  - `wf_best`: `gamma_s_vis_boost` が `MVAR@35°` で **6/6** 勝利（平均 `+0.0265` vs `+0.0166`）する一方、`dual_elev` が `MVAR@18°` で **6/6** 勝利し平均改善幅が **2 倍以上**（`+0.0162` vs `+0.0080`）。`Δb020_min` はほぼ同等（`gamma_s_vis_boost +0.0225` vs `dual_elev +0.0221`）、`ΔP(z)` 平均はこの新規 6 データでは **`gamma_s_vis_boost` の方が深い（`-121.0` vs `dual_elev -105.8`）**（一方、`gap_03` 再利用の 2 データでは `dual_elev` が深い: `dblp_tpami_2020 -126 vs -95`, `marseille_fixed -4 vs -3`）。
  - `wf_ctrl`: `gamma_s_vis_boost` が `MVAR@35°` で **6/6**（`+0.0211` vs `+0.0123`）、`dual_elev` が `MVAR@18°` で **4/6**（`+0.0109` vs `+0.0048`）。
  - したがって単一仰角（35° のみ）を最大化したい場合は `gamma_s_vis_boost`、`P(z)` 回帰 `0/8` を維持しつつ 35°+18° 両仰角をバランス改善したい場合は `dual_elev` が適切という明確なパレート関係が確認された。
- **`P(z)` 回帰監査**:
  - `free @ H_ref`: 全 3 設定で **0/8** 回帰（すべて改善または維持）。
  - `free @ H_floor`: 全設定で **0/4** 回帰。
  - `fixedxy @ H_ref`: **1/8** のみ回帰 — `dblp_tvcg` において `current` が `8 → 10 (+2)`、`dual_elev` が `8 → 9 (+1)` へ微増（`MVAR@35°` は `dual_elev` で `0.8030 → 0.8116` へ改善）。

### 3.2 `free @ H_ref` 全 8 データ詳細表（`wf_best` 評価、来歴別）

| データセット | 来歴 | `K` | `s` | `medAr` | `posthoc M35 / M18` | `current M35 / M18` | `gs+vis M35 / M18` | `dual_elev M35 / M18` | `dual b0.2H` | `P(z)` (init→dual) |
| --- | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `dblp_tor_2020` | `gap_04` | 8 | `0.286` | `18.18×` | `0.5517 / 0.6236` | `0.5515 / 0.5957` | `0.5851 / 0.6257` | `0.5752 / 0.6328` | `0.8486` | `60 → 5 (-55)` |
| `dblp_tpami` | `gap_04` | 4 | `0.667` | `19.71×` | `0.6798 / 0.7628` | `0.6965 / 0.7616` | `0.7160 / 0.7589` | `0.7061 / 0.7877` | `1.0000` | `4 → 3 (-1)` |
| `dblp_thms_2023` | `gap_04` | 20 | `0.842` | `59.51×` | `0.5478 / 0.7276` | `0.5511 / 0.7276` | `0.5697 / 0.7348` | `0.5610 / 0.7380` | `0.7152` | `267 → 265 (-2)` |
| `vispubdata_2010_2021_lcc` | `gap_04` | 43 | `0.881` | `6.27×` | `0.3753 / 0.5364` | `0.3764 / 0.5390` | `0.3911 / 0.5455` | `0.3900 / 0.5478` | `0.5051` | `2132 → 1946 (-186)` |
| `dblp_tvcg_2013_2020` | `gap_04` | 41 | `1.025` | `1.83×` | `0.3526 / 0.5055` | `0.3586 / 0.5198` | `0.3753 / 0.5283` | `0.3727 / 0.5322` | `0.5037` | `2552 → 2278 (-274)` |
| `dblp_tvcg` | `gap_04` | 9 | `1.125` | `2.68×` | `0.6623 / 0.8008` | `0.6599 / 0.7948` | `0.6913 / 0.8116` | `0.6642 / 0.8157` | `0.8729` | `170 → 53 (-117)` |
| `dblp_tpami_2020` | `gap_03` 再利用 | 30 | `1.552` | `0.95×` | `0.4876 / 0.6651` | `0.4934 / 0.6681` | `0.5000 / 0.6746` | `0.4973 / 0.6738` | `0.6433` | `616 → 490 (-126)` |
| `marseille_fixed` | `gap_03` 再利用 | 8 | `4.714` | `1.71×` | `0.8288 / 0.9298` | `0.8288 / 0.9298` | `0.8475 / 0.9315` | `0.8520 / 0.9422` | `0.9301` | `4 → 0 (-4)` |

### 3.3 `fixedxy @ H_ref` 全 8 データ（`wf_best`）および `H_floor` 逆圧縮 4 データ

**`fixedxy @ H_ref`（`wf_best`）**: `dual_elev` は `current` に対し **7/8** 勝利（`MVAR@35°` 平均 `+0.0056`）。唯一 `current` に敗れたのは飽和 `K=3` の `dblp_tor_2020`（`0.9902` vs `0.9911`、`-0.0009`）。対 `greedy_firstfit` では `MVAR@35° 6/8`・`M18 5/8`・`CVR80 6/8`・`b0.2H_min 6W/2T/0L`。

**`H_floor` 逆圧縮 4 データ（`proposed_free`, 固定物理帯幅 `0.20 × H_ref`, `wf_best`）**:

| データセット | `H_floor` | `greedy K / s / M35` | `free K / s / medAr` | `posthoc M35` | `current M35` | `dual_elev M35 / M18` | `dual P(z)` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `dblp_tpami` | `0.1650` | `3 / 1.500 / 0.9922` | `4 / 1.000 / 19.71×` | `0.7370` | `0.7334` | `0.7439 / 0.8258` | `4 → 2 (-2)` |
| `dblp_tor_2020` | `0.3850` | `3 / 3.500 / 0.9982` | `8 / 1.000 / 18.18×` | `0.7007` | `0.6920` | `0.6914 / 0.8150` | `60 → 9 (-51)` |
| `dblp_thms_2023` | `0.6080` | `17 / 1.188 / 0.9697` | `20 / 1.000 / 59.51×` | `0.5884` | `0.5913` | `0.5992 / 0.7830` | `267 → 231 (-36)` |
| `vispubdata_2010_2021_lcc` | `0.9324` | `47 / 1.000 / 0.5530` | `43 / 1.095 / 6.27×` | `0.4166` | `0.4169` | `0.4251 / 0.6040` | `2132 → 1916 (-216)` |

- `dual_elev` は `posthoc` に **3/4**（`wf_ctrl +0.0034` / `wf_best +0.0042`、`dM18_best +0.0144`、`dP -76.2`）、`current` にも **3/4**（`wf_ctrl +0.0049` / `wf_best +0.0065`、`M18 4/4`）勝利した。しかし、**高さ圧縮（`s<1`）を完全に解消しても `free` モードのポリゴン面積膨張（`6.27×〜59.51×`）が支配的であり、`greedy @ H_floor` に対しては依然 `0/4`** であった。

### 3.4 ラベル不要フォールバック規則（`dual_elev` 適用後、`H_ref`）

`K_free < K_fixedxy ∧ medA_free / medA_greedy ≤ 1.75` というラベル不要（評価指標を見ない）規則は、`marseille_fixed`（`K=8<34, medAr=1.71×`）と `dblp_tpami_2020`（`K=30<45, medAr=0.95×`）の 2 データで `free`、残り 6 データで `fixedxy` を選択し、**オラクル `max(fixedxy, free)` と 8/8 完全一致**した。

- **`wf_ctrl`**: `MVAR@35°` **7/8**（敗北は `dblp_thms_2023`: `0.9732 vs 0.9783`）、`M18 5/3`、`CVR80 6/2`、`b0.2H_min 6W/2T/0L`、`X_2.5D 4/4`。
- **`wf_best`**: `MVAR@35°` **6/8（非飽和 `K>3` の全 6/6 で勝利！）**、`M18 5/3`、`CVR80 6/2`、`b0.2H_min 6W/2T/0L`、`X_2.5D 4/4`。2 敗はいずれも `K=3` 飽和データ（`dblp_tpami`: `0.9965 vs 0.9977`, `-0.0012`；`dblp_tor_2020`: `0.9902 vs 0.9943`, `-0.0041`）。

### 3.5 5 項 $\Delta J_s$ 分解サンプル（最適化目的関数ログ限定）

> **注記**: 以下は高さ固定下の最適化目的関数 $J_s$ における各項の寄与を監査するログであり、$s \cdot \Delta B_{\mathrm{int}}$ は**主評価指標ではない**。全 42 run で分解誤差最大 `6.82e-12`。

| ケース / 設定 | `ΔJ_s` | `s·ΔB_int` (opt only) | `α·ΔF` | `γ·ΔP` | `λ_c·ΔΩ` | `λ_x·ΔΞ` | 誤差 |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `vispubdata` / `current` | `-687.86` | `-225.5` | `-377.7` | `-47.8` | `-3.6` | `-33.3` | `4.09e-12` |
| `vispubdata` / `dual_elev` | `-1132.44` | `-221.1` | `-480.4` | `-41.0` | `-350.8` | `-39.2` | `5.00e-12` |
| `vispubdata` / `gs+vis` | `-1495.42` | `-244.9` | `-534.7` | `-37.2` | `-635.2` | `-43.3` | `1.36e-12` |
| `tvcg_2013` / `current` | `-818.40` | `-226.5` | `-450.4` | `-56.5` | `-5.6` | `-79.4` | `2.73e-12` |
| `tvcg_2013` / `dual_elev` | `-1412.94` | `-188.6` | `-419.7` | `-70.2` | `-628.9` | `-105.5` | `6.82e-12` |
| `tvcg_2013` / `gs+vis` | `-1428.64` | `-131.2` | `-110.5` | `-91.0` | `-955.8` | `-140.2` | `4.55e-13` |
| `dblp_tvcg` / `dual_elev` | `-510.47` | `-345.4` | `-75.7` | `-32.9` | `-52.4` | `-4.1` | `5.68e-14` |
| `dblp_thms_2023` / `dual_elev` | `-184.94` | `+3.4` | `-64.6` | `-0.4` | `-112.9` | `-10.5` | `2.56e-13` |

`dual_elev` および `gamma_s_vis_boost` では `λ_c·ΔΩ` の寄与が `current` 比で数十〜百倍に拡大しており、特に `dblp_thms_2023` ではわずかな `s·ΔB_int` 増加（`+3.4`）と引き換えに大幅な `λ_c·ΔΩ` 低下（`-112.9`）を達成している。

![RQ-OPT 全8データ・H_floor・フォールバック検証](figures/opt_all8_and_hfloor_gap04.png)

---

## 4. 全 8 データ `RQ-SA` アブレーション（`wf_ctrl` 統一評価）

`gap_03` の `sa_ablation.csv`（3 データ）と同一条件（`budget=8,000`, `wf_ctrl (0.25, 0.0, 0.45)`, `e_adapt_t0_warm_rebal` の `target_acc=0.05`）で未実施 5 データを実行し、全 8 データ（24 行、全件 `invariant_4_passed=True`）を統合した。

| データセット | 来歴 | `K` | `a_baseline` `T0 / ΔJ_s / imp0–4k / ΔM35` | `b_rebal` `T0 / ΔJ_s / imp0–4k / ΔM35` | `e_warm_5%` `T0 / ΔJ_s / imp0–4k / ΔM35` | `best ΔJ_s` |
| --- | --- | :---: | :---: | :---: | :---: | :---: |
| `dblp_tor_2020` | `gap_04` | 8 | `1.2 / -202.9 / 161 / -0.0012` | `0.8 / -196.0 / 170 / -0.0012` | `0.3 / -198.6 / 182 / +0.0150` | `a` |
| `dblp_tpami` | `gap_04` | 4 | `1.3 / -7.8 / 33 / +0.0180` | `1.3 / -5.7 / 23 / +0.0092` | `0.5 / -7.1 / 29 / +0.0105` | `a` |
| `dblp_tvcg` | `gap_04` | 9 | `2.4 / -507.6 / 200 / -0.0072` | `2.1 / -472.7 / 187 / -0.0097` | `1.3 / -503.3 / 190 / -0.0203` | `a` |
| `dblp_thms_2023` | `gap_04` | 20 | `6.5 / -159.1 / 36 / +0.0014` | `7.6 / -77.8 / 0 / +0.0025` | `1.5 / -122.9 / 64 / +0.0023` | `a` |
| `marseille_fixed` | `gap_03` | 8 | `10.1 / 0.0 / 0 / +0.0000` | `10.7 / -25.8 / 7 / +0.0156` | `1.5 / -27.6 / 35 / +0.0103` | **`e`** |
| `dblp_tpami_2020` | `gap_03` | 30 | `17.2 / -851.3 / 75 / +0.0033` | `12.4 / -1116.8 / 157 / -0.0036` | `2.4 / -935.3 / 158 / -0.0044` | `b` |
| `dblp_tvcg_2013_2020` | `gap_03` | 41 | `27.9 / -1089.5 / 42 / +0.0108` | `34.6 / -826.4 / 0 / +0.0086` | `4.4 / -1290.3 / 117 / +0.0053` | **`e`** |
| `vispubdata_2010_2021_lcc` | `gap_04` | 43 | `31.8 / -687.9 / 0 / +0.0015` | `30.2 / -1282.6 / 8 / +0.0012` | `3.9 / -1425.5 / 164 / -0.0045` | **`e`** |

（`dblp_tvcg_2013_2020` のみ `ref_kind = H_greedy, s=1.225`；他 7 データは `H_ref`。）

- **集計カウント（`sa_all8_win_summary.json`）**:
  - `best_imp_0_4k`: **`e_warm_5%` 6/8**、`a_baseline` 2/8、`b_rebal` 0/8。
  - `best_dJs`: `a_baseline` 4/8、`e_warm_5%` 3/8、`b_rebal` 1/8。
  - ペア勝敗: `e > b`（`ΔJ_s` **7/8**）、`e > a`（`ΔJ_s` **4/8**, `imp_0_4k` **6/8**, `MVAR@35°` **3/8**）、`b > a`（`ΔJ_s` 3/8）。
- **明確なレジーム分離**: 初期温度 `T0 < 10` の小〜中規模 4 データでは過熱停滞が生じないため `a_baseline` が最深（`ΔJ_s` 4/4）を維持する一方、`T0 ≥ 10` の大規模・高初期温度 4 データ（`marseille_fixed`, `dblp_tpami_2020`, `dblp_tvcg_2013_2020`, `vispubdata_2010_2021_lcc`）では `a_baseline` が序盤停滞（`imp_0_4k = 0〜75`）に陥り、`e_warm_5%` が 0→164（`vispubdata`）・42→117（`tvcg_2013`）・0→35（`marseille`）と劇的に早期改善を回復して 3/4 で最深 `ΔJ_s` を記録した。

---

## 5. 追加 3 データ多 seed ロバスト性（`extra3`）および 6 データ 30 seed フォールバック

### 5.1 レイアウト再生成パリティ（`regen_bench_layouts/regen_manifest.json`）

`seed 1–4` × 3 手法 × 3 データ（計 36 件）を現 HEAD の DLL（`3e597f2d`）で再生成し、`bench_01`（DLL `91f7222e`）記録値と照合した結果、**23/36 件が bit 一致**（`fixedxy: 12/12`, `anchored_025: 11/12`, `free: 0/12`）し、残り **13 件で DLL 差異由来のドリフト**が確認された（全件を図 2 で白抜きマーカーとして明示）。

- ドリフト 13 件一覧: `dblp_tpami/anchored_025/s4` (`K=4/4, |ΔM35|=1.60e-6`), `dblp_tpami/free/s1–s4` (`K=5/5, 5/5, 6/5, 5/5; |ΔM35|=0.0086, 0.0165, 0.0101, 2.70e-6`), `dblp_tor_2020/free/s1–s4` (`K=9/8, 8/7, 7/8, 7/7; |ΔM35|=0.0200, 0.0263, 0.0005, 0.0112`), `dblp_tvcg/free/s1–s4` (`K=9/9 ×4; |ΔM35|=0.0013, 0.0127, 0.0025, 0.0055`)。

### 5.2 追加 3 データ多 seed `H_ref` 分布（144 行, `max_kkt_u = 3.98e-14`, `inv4_failed = 0`）

| データセット (`H_ref`) | spacing | `greedy M35` | `fixedxy` 中央値 (IQR) / 対 greedy | `anc025` 中央値 (IQR) / 対 greedy | `free` 中央値 (IQR) / `K` 分布 / 対 `fixedxy` |
| --- | :---: | :---: | :---: | :---: | :---: |
| `dblp_tpami` (`0.11`) | `uniform` | `0.9937` | `0.9935 (0.0001)` / `0/5` | `0.9421 (0.0861)` / `0/5` | `0.6460 (0.0168)` / `4,5,5,6,5` / `0/5` |
| `dblp_tpami` (`0.11`) | `wf_ctrl` | `0.9957` | `0.9941 (0.0001)` / `0/5` | `0.9462 (0.0833)` / `0/5` | `0.6493 (0.0137)` / `4,5,5,6,5` / `0/5` |
| `dblp_tpami` (`0.11`) | `wf_best` | `0.9977` | `0.9949 (0.0016)` / `0/5` | `0.9429 (0.0855)` / `0/5` | `0.6475 (0.0154)` / `4,5,5,6,5` / `0/5` |
| `dblp_tor_2020` (`0.11`) | `uniform` | `0.9949` | `0.9923 (0.0002)` / `0/5` | `0.9110 (0.0028)` / `0/5` | `0.5242 (0.0262)` / `8,9,8,7,7` / `0/5` |
| `dblp_tor_2020` (`0.11`) | `wf_ctrl` | `0.9893` | `0.9912 (0.0008)` / **`5/5`** | `0.9068 (0.0048)` / `0/5` | `0.5274 (0.0272)` / `8,9,8,7,7` / `0/5` |
| `dblp_tor_2020` (`0.11`) | `wf_best` | `0.9943` | `0.9919 (0.0011)` / `0/5` | `0.9085 (0.0010)` / `0/5` | `0.5259 (0.0269)` / `8,9,8,7,7` / `0/5` |
| `dblp_tvcg` (`0.48`) | `uniform` | `0.7571` | `0.7982 (0.0028)` / **`5/5`** | `0.7625 (0.0282)` / `3/5` | `0.6525 (0.0162)` / `9,9,9,9,9` / `0/5` |
| `dblp_tvcg` (`0.48`) | `wf_ctrl` | `0.7847` | `0.8033 (0.0022)` / **`5/5`** | `0.7677 (0.0087)` / `0/5` | `0.6743 (0.0027)` / `9,9,9,9,9` / `0/5` |
| `dblp_tvcg` (`0.48`) | `wf_best` | `0.7706` | `0.8003 (0.0023)` / **`5/5`** | `0.7641 (0.0139)` / `0/5` | `0.6623 (0.0104)` / `9,9,9,9,9` / `0/5` |

### 5.3 フォールバックガード統合評価（`extra3_15seeds` & `all6_30seeds`、規則 a–d 完全一致）

| 評価セット | spacing | `n` | `free` 選択 | `MVAR@35°` 対 `greedy` | `X_2.5D` 対 `greedy` | 平均 `ΔM35` 対 `fixedxy` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `extra3_15seeds` | `uniform` / `wf_ctrl` / `wf_best` | 15 | `0 / 0 / 0` | `5 / 10 / 5` | `4 / 0 / 0` | `0.0000 / 0.0000 / 0.0000` |
| `all6_30seeds` | `uniform` | 30 | `10/30` | **`20/30`** | `19/30` | `+0.0385` |
| `all6_30seeds` | `wf_ctrl` | 30 | `10/30` | **`20/30`** | `10/30` | `+0.0430` |
| `all6_30seeds` | `wf_best` | 30 | `10/30` | **`20/30`** | `12/30` | `+0.0409` |

`extra3` の全 15 seed で `proposed_free` が `fixedxy` を上回るケースは `0/15` であったため、フォールバックは規則 a–d すべてで全件 `fixedxy` を選択した。`gap_03` の 3 データ（`dblp_tpami_2020`, `marseille_fixed`, `dblp_thms_2023`）と統合した `all6_30seeds` では `free` 選択 `10/30`、`MVAR@35°` 対 `greedy` 勝利 **`20/30`**（全 spacing 一致、平均 `ΔM35 vs fixedxy = +0.0385〜+0.0430`）を達成した（大規模 2 データ `vispubdata_2010_2021_lcc`, `dblp_tvcg_2013_2020` の Stage 1 `seed 1–2` は計算コスト上、保留）。

![RQ-SA 全8データと追加3データ多seed・6データフォールバック](figures/sa_all8_and_extra3_rob_gap04.png)

---

## 6. `vispubdata_2010_2021_lcc` XY 膨張抑止パイロット（5/5 完全 NO-GO）

`gap_03` で 4/4 NO-GO だった `free_aref_cap`（`κ=1.5`, `a_max = min(3.80·A*, max(a_ref·κ, 1.15·a_min))`, `t_outer=3`, `z_budget_final=8,000`, `seed=0`）を最大規模 `vispubdata_2010_2021_lcc`（`H_ref=0.75, k_ref=38`）へ適用した結果（`xy_vispubdata_summary.csv`, 全件 `fairness_passed=True`, `inv4_passed=True`, `ov=0`, `SI=0`, `height_order=0`, `kkt_u ≤ 4.17e-14`）：

| 手法 | WF | `K` | `s` | `medA_in` | `cov` | `θ_p10` | `x2d` | `X_2.5D` | `MVAR@35°` | `MVAR@18°` | `CVR80` | `0.2H_min` | `cap_ex` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `greedy_firstfit` | `wf_ctrl` | 47 | `0.804` | `1.00×` | `0.148` | `5.8°` | `55,264` | `16,420.5` | `0.5520` | `0.7478` | `0.2962` | `0.5132` | `2` |
| `greedy_firstfit` | `wf_best` | 47 | `0.804` | `1.00×` | `0.148` | `5.8°` | `55,264` | `19,536.5` | `0.5075` | `0.6944` | `0.2622` | `0.5458` | `2` |
| `proposed_fixedxy` | `wf_ctrl` | 39 | `0.974` | `1.00×` | `0.148` | `5.8°` | `55,264` | `15,750.5` | `0.6093` | `0.7893` | `0.3518` | `0.7123` | `2` |
| `proposed_fixedxy` | `wf_best` | 39 | `0.974` | `1.00×` | `0.148` | `5.8°` | `55,264` | `17,313.5` | `0.5940` | `0.7688` | `0.3373` | `0.7021` | `2` |
| `proposed_free` | `wf_ctrl` | 43 | `0.881` | `6.22×` | `0.470` | `10.2°` | `76,984` | `35,901.5` | `0.3866` | `0.5514` | `0.1781` | `0.4317` | `1,186` |
| `proposed_free` | `wf_best` | 43 | `0.881` | `6.22×` | `0.470` | `10.2°` | `76,984` | `37,955.0` | `0.3753` | `0.5364` | `0.1735` | `0.4800` | `1,186` |
| `free_aref_cap` | `wf_ctrl` | **73** | `0.514` | `5.26×` | **`0.263`** | **`4.0°`** | **`190,074`** | **`62,999.0`** | **`0.3131`** | **`0.4746`** | **`0.1022`** | **`0.3546`** | `1,063` |
| `free_aref_cap` | `wf_best` | **73** | `0.514` | `5.26×` | **`0.263`** | **`4.0°`** | **`190,074`** | **`66,465.5`** | **`0.3064`** | **`0.4619`** | **`0.1022`** | **`0.3895`** | `1,063` |

- **NO-GO の機構診断（`xy_vispubdata/manifest.json`）**: 有効面 `1,228` のうち `cap_tighter_count = 1,222`、`clamped_tiny_count = 630` と過半が微小上限へ押し潰され、`cap_med / free_med_lb = 0.461`（`agg_feasible = False`）の実行不能上限となった。結果として `cap_exceeded_count = 1,063 / 1,228 (86.6%)` に達し、重なり解消の代償として層数 `K` が `43 → 73 (+30)` へ爆増、`x2d` が `76,984 → 190,074 (+147%)`、`X_2.5D` が `wf_best` で `37,955.0 → 66,465.5 (+75%)`、`cov_canvas` が `0.470 → 0.263`、`θ_p10` が `10.2° → 4.0°`、`MVAR@35°` が `0.3753 → 0.3064 (-0.0689)`、`MVAR@18°` が `0.5364 → 0.4619`、`0.2H_min` が `0.4800 → 0.3895` へと全面悪化した。
- これにより `free_aref_cap` は `gap_03` の 4 データと合わせて **5/5 完全 NO-GO** と確定し、これ以上の `a_ref` 上限系 XY 抑止チューニングは打ち切る判断材料が揃った。

---

## 7. 全体 2.5D ビジュアル比較（`overall_25d_comparison_gap04.png`）

同一カメラ（`az = 45°, el = 18°`）・行内共通の XY フットプリント・共通物理高さ `H_ref`・共通 `wf_best` 間隔・青フリー 4 停止カラーランプ・中立スレート柱（点線高さ枠なし、左 Z ラベルなし、接点ドット `s=0.08, α=0.16`、メトリックカードから `B_phys` / `ink_ratio_35` 除外）で、`gap_04` で新たに検証した 4 データセットを横並び比較した。

![visnotes_fixed_height_gap_04 全体2.5Dビジュアル比較](figures/overall_25d_comparison_gap04.png)

- **Vispubdata '10–'21 LCC（1 行目, `H_ref=0.750`）**: ラベル不要フォールバックが選択した `fixedxy (dual_elev)`（緑枠 `★sel`）は `K=39, M35=0.597, 0.2H_min=0.693` と層間隙間が極めて明瞭である。一方、`free (current/dual_elev)` は全面的な面膨張により視認性が低下し、右端の `xy_pilot cap (NO-GO)`（赤枠）は層数が `K=73` へ潰れて密な水平縞・極細折れポリゴン（`θ_p10=4.0°`）へと劣化していることが視覚的にも確認できる。
- **DBLP-TVCG '13–'20（2 行目, `H_ref=0.750`）**: `fixedxy (dual_elev)`（`K=41, M35=0.477, 0.2H_min=0.628`）が最も読みやすく、`free` 内では `gamma_s_vis_boost`（`M35=0.375`）と `dual_elev`（`M35=0.373, M18=0.532, P(z)=2278`）が `current`（`M35=0.359, P(z)=2326`）から貫通と重なりを着実に減らしている。
- **DBLP-TVCG '15–'17（3 行目, `H_ref=0.480`）**: `fixedxy (dual_elev)`（`M35=0.812, M18=0.899, 0.2H_min=0.939`）が最も見通しよく、35° のみ見れば `free (gamma_s_vis_boost)`（`0.691`）が `dual_elev`（`0.664`）を上回る一方、`free` 自体は面積膨張（`2.68×`）により `fixedxy` には及ばない。
- **DBLP-THMS+ '13–'23（4 行目, `H_ref=0.512`）**: `fixedxy (dual_elev)`（`K=17, M35=0.966, 0.2H_min=0.970`）はほぼ完全に遮蔽が解けているのに対し、`free` は `59.51×` の極端な面膨張により盤面全体を覆い、`dual_elev` で `0.548 → 0.561` へ改善しても構造的ギャップが残る。

---

## 8. 検証済み項目と未検証・保留項目

### 検証済み（独立監査 PASS）
- `opt_full` 全 42 run（`42/42 PASS`, `empty=0`, `ov=0`, `order=0`, `max_decomp_err=6.821e-12`, `max_kkt_u=4.174e-14`, `max_kkt_dh=8.082e-14`）と `gap_03` 2 データ統合による全 8 データ比較・フォールバック評価（`opt_all8_winloss.json`）。
- `sa_rob_missing` の SA 未実施 5 データ（15 run, `wf_ctrl` 統一）と `gap_03` 統合による全 8 データ 24 行比較。
- `extra3` 36 レイアウト再生成と DLL 差異ドリフト（13/36 件）の特定、144 行の `H_ref` 多 seed 評価（`max_kkt_u=3.98e-14`, `inv4_failed=0`）、`all6_30seeds` フォールバック集計。
- `xy_vispubdata`（`free_aref_cap`, `seed=0`, `fairness_passed=True`, `inv4_passed=True`, `ov=0`, `SI=0`, `kkt_u ≤ 4.17e-14`）による 5/5 NO-GO 確定。
- 3 図（`.png` 300 dpi / `.pdf` FontType-42）の生成と目視確認、`B_phys`/`ink_ratio_35` 主評価除外の徹底。

### 未検証・保留項目
- 大規模 2 データ（`vispubdata_2010_2021_lcc`, `dblp_tvcg_2013_2020`）の Stage 1 `seed 1–2` 再生成および多 seed `H_ref` 評価（計算予算のため保留、`fallback_all6_merged_summary.json` の `deferred_unrun_multiseed` に明記）。
- `xy_vispubdata` での `free_aref_rebal`（`gap_03` で同等以下 NO-GO のため指示により省略）。
- `RQ-OPT` の `seed ≥ 1` 検証、および `budget=16,000 × dual_elev` の組み合わせ検証（本実験では `seed=0, budget=8,000` のみ）。
- `dblp_tvcg / fixedxy @ H_ref` で発生した `P(z)` 微増（`current +2`, `dual_elev +1`）の `γ` 下限調整や貫通非増加制約の追加検証。
- `native/build/co_unfold_kernel.dll` が `bench_01` の `91f7222e` と異なる（`3e597f2d`）原因の切り分け・旧版 DLL での再生成確認。
- 提案手法全体に対する論文原稿（`pacificvis2027-visnotes-dan`）への数値反映および図表生成スクリプト化（本実験はリポジトリ本体側での検証フェーズであり原稿は未編集）。

---

## 結論と今後の展望

本実験 `visnotes_fixed_height_gap_04` により、前実験 `gap_03` で部分的検証に留まっていた `dual_elev`・適応初期温度 SA・多 seed フォールバック・XY 膨張抑止の 4 論点を全 8 公開データ（多 seed は 6 データ 30 seed、XY 抑止は最大規模 `vispubdata` 追加の 5/5）で一貫検証した。

主な結論は以下の 4 点である。
1. **`dual_elev` は全 8 データで `current` を一貫して上回る**: `wf_best` 下で `free @ H_ref` **8/8**（`ΔM35` 平均 `+0.0128`, `ΔM18` **8/8** `+0.0167`, `P(z)` 回帰 **0/8**）、`fixedxy @ H_ref` **7/8**（`+0.0056`, ただし `dblp_tvcg` のみ `P(z) +1`）、逆圧縮 4 データの `free @ H_floor` でも `posthoc` / `current` 双方に **3/4** 勝利した。単一仰角 35° 最大化なら `gamma_s_vis_boost`（6/6、新規 6 データ平均 `ΔP(z) = -121.0`）、`P(z)` 回帰 `0/8` を維持しつつ 35°+18° 両仰角をバランス改善するなら `dual_elev`（`M18` 6/6・2 倍超、同 6 データ平均 `ΔP(z) = -105.8`）と役割が明確に分かれた。
2. **ラベル不要フォールバック規則（`K_free < K_fixedxy ∧ medA_free / medA_greedy ≤ 1.75`）は堅牢**: `dual_elev` 適用後の全 8 データでオラクル `max(fixedxy, free)` と **8/8 完全一致**し、`wf_ctrl` で `MVAR@35°` **7/8**、`wf_best` で **6/8（非飽和 `K>3` は全 6/6）**・`CVR80 6/2`・`b0.2H_min 6W/2T/0L` を達成した。多 seed `all6_30seeds` でも `extra3` で `free` 誤選択 `0/15`、全体 `20/30` 勝利（平均 `ΔM35 vs fx = +0.0385〜+0.0430`）を維持した。
3. **SA の早期停滞解消はレジーム依存で有効**: `e_adapt_t0_warm_rebal`（`target_acc=0.05`）は `imp_0_4k` で **6/8** 勝利し、`T0 ≥ 10` の大規模・高初期温度 4 データで序盤停滞を解消（`vispubdata: 0→164`, `tvcg_2013: 42→117`, `marseille: 0→35`）した。一方、`T0 < 10` の小〜中規模 4 データでは `a_baseline` が最深 `ΔJ_s` を維持するため、実運用では初期温度 `T0` に応じたハイブリッド運用が合理的である。
4. **`free_aref_cap` による XY 膨張抑止は 5/5 完全 NO-GO**: `vispubdata_2010_2021_lcc` でも `agg_feasible=False`・`cap_ex=86.6%` となり、`K: 43→73`、`x2d: +147%`、`MVAR@35°: 0.3753→0.3064 (-0.0689)` へ全面悪化した。また `H_floor`（高さ非圧縮）でも `free` の面積膨張（`6.27×〜59.51×`）が支配的で `greedy @ H_floor` に `0/4` であった。

今後の展望として、VisNotes 論文および次フェーズの実装では **(1) `fixedxy` を安全既定とし、`K_free < K_fixedxy ∧ medA_free / medA_greedy ≤ 1.75` を満たす場合にのみ `free` を採用する 2 モード併用＋`wf_best`＋`dual_elev`（および `T0 ≥ 10` 時の warm-start SA）を正式パイプラインとして採用する**こと、**(2) `free_aref_cap` を明確な負の知見（Negative Result）として整理し、XY 再配置の強制上限ではなく「事前面積比ガード＋非膨張モード（`fixedxy`）選択」を設計指針に据える**こと、**(3) 必要に応じて `vispubdata` / `dblp_tvcg_2013_2020` の `seed 1–2` 多 seed 補完、`dblp_tvcg / fixedxy` の `P(z)` 非増加制約、`native/build/co_unfold_kernel.dll` ハッシュ差の切り分けを実施した上で、`pacificvis2027-visnotes-dan` の再現スクリプトと原稿へ数値を反映する**ことが次の優先事項である。
