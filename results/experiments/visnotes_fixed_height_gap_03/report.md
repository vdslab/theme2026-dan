# 実験報告 `visnotes_fixed_height_gap_03`（Phase A/B 定式化・WF・SA・XY抑止パイロット・3層高速化検証）

- **実験ID**: `visnotes_fixed_height_gap_03`（計画: esa #9699）
- **実施日**: 2026-12-25
- **Git ブランチ / コミット**: `feat/visnotes-fixed-height-gap-03` @ `25d7e548f276971fd12b46dfa80382c1383cd4af`（`git_dirty = true`: `experiments/visnotes_visibility.py` L1551 の 1 行修正＋新規実験・テストディレクトリのみ；原本データ・既存表示 JSON・`gap_01`・`goldilocks_bench_01`・`pacificvis2027-visnotes-dan` は非変更）
- **確認済み指示・スキル**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`（専用ブランチ作成、原本/既存 JSON/過去結果の非上書き、esa 報告と末尾 `## 結論と今後の展望`、全体ビジュアル比較画像の添付、検証済み／未検証の明記）
  - `.agents/skills/run-experiment/SKILL.md`（同一条件比較、計算予算・seed・SHA-256・実行コマンド・環境差・失敗/スキップの記録）
  - `.agents/skills/report-experiment-to-esa/SKILL.md`（`vdslab` チーム `ゼミ/大学院/dan` への `--upload-images` 投稿、認証情報の非露出）
- **評価指標ポリシー（重要）**: ユーザー方針に基づき、**総物理柱長 `B_phys` および同一 XY 下で `B_phys` に厳密正比例する `ink_ratio_35`（さらに `b_int`・`b_unit_h`）を主評価指標から除外**した。`wf_rob` の主評価 CSV 7 本はこれらを一切含まず、最適化診断値は `wf_rob/diag_opt_only.csv`（1,108 行）に隔離した。なお Phase B の `RQ-OPT` では高さ固定下の最適化目的関数 $J_s$ の挙動を監査するため、**最適化目的関数の 5 項分解ログとしてのみ** $s \cdot \Delta B_{\mathrm{int}}$ を明示注記付きで記録する。
- **独立監査ステータス**: Phase A/B 全 4 コンポーネント（`core-fast` #589, `xy-pilot` #609, `opt-sa-runner` #615, `wf-rob-runner` #621）すべて独立検証 **PASS**。
- **esa 記事 URL**: https://vdslab.esa.io/posts/9701（`vdslab` / `ゼミ/大学院/dan`、`--upload-images` 警告 0 件で投稿成功）

---

## 1. 目的と `gap_01` 正誤表（`errata_gap01.md`）

本実験 `visnotes_fixed_height_gap_03` は、`visnotes_fixed_height_gap_01`（esa #9696）および統合監査（esa #9697/#9698/#9699）で明らかになった数理・実装・評価上の課題を、以下の Phase A/B で一括検証・解消することを目的とする。

- **Phase A（基盤修正・ビット一致高速化・環境確認）**: Water-Filling 停止条件の `4.0 * math.ulp` 化、`core_fast.py` による 3 層ビット一致高速化、上端切り捨て窓を除いたフル幅 `0.20H` 帯窓指標の実装、および Docker/WSL/RAM 環境確認。
- **Phase B（本検証）**:
  - **RQ-WF / RQ-REG**: 8 公開データ × 4 手法での WF 正則化グリッド（`β_pil × β_reg × u_min`）と `H_ref` / `H_floor` レジーム別集計。
  - **RQ-ROB**: `seed 0–4` 多 seed 下での `H_ref` ロバスト性（特に `dblp_tpami_2020/free` 中央値 `K=38`）、複合フォールバックガード評価、大規模 3 データの連続 `s ∈ [0.85, 3.0]` 拡張スイープ。
  - **RQ-OPT**: `control_1x` ペア比較による 3 段階寄与分解、および 5 項 $\Delta J_s$ 完全分解による目的関数再較正アブレーション（`current` / `gamma_s` / `vis_boost` / `gamma_s_vis_boost` / `dual_elev`）。
  - **RQ-SA**: 死に演算子（`swap`/`shift`）削減と適応 `T0`（素朴 `45%` / warm-start `5%` / `16k`）による収束・盆地脱出アブレーション。
  - **RQ-XY パイロット**: `a_ref` 基準の `a_max` 上限（`κ=1.5`）による `free` モード膨張抑止の Go/No-Go 判定。

### `gap_01` 正誤表要約（詳細は `results/experiments/visnotes_fixed_height_gap_03/errata_gap01.md`）

1. **条件混在の修正（`gap_01/report.md` L283–286）**: `WF_deff @ H_ref` の提案手法を `fixed_step_uniform @ native` の `greedy_firstfit` と混在比較していた箇所を厳密同一条件へ修正。`WF_deff @ H_ref` 対同一条件 `greedy_firstfit` の `MVAR@35°` 勝敗は `fixedxy: 5/8`（旧 6/8）、`anchored_025: 3/8`（旧 5/8）、`free: 2/8`（`X_2.5D` は `2/8`、旧 3/8）。
2. **`ink_ratio_35` の正比例除外**: 同一 XY 座標下では `B_phys / ink_ratio_35` が `1.42e-14〜5.68e-14` 幅の定数となるため、`B_phys` 除外方針に合わせて主評価から除外。
3. **`marseille_fixed` 正則化差分**: `(β_pil, β_reg) = (0.25, 0.0) → (0.25, 1.0)` で `proposed_free` は `-0.00033`、`proposed_anchored_025` は `+0.00163` と逆符号。
4. **`exp_a_sweep.csv` 非単調件数**: 全 4 手法 × 2 spacing 監査で計 46 件の局所低下（`mvar_35: 20`, `mvar_18: 12`, `cvr80_35: 14`）を確認。
5. **実 seed 数と保存レイアウト制約**: `visnotes_goldilocks_bench_01/bench_summary_per_run.csv` は 6 データ `n=5`、大規模 2 データ `n=3`、`greedy_firstfit` は `n=1` だが、`manifest.json` が `"save_all_layouts": false` のため `layouts/` に保存済みなのは `seed0` のみ（`rev6_final_01/stage1_cache` は別コミット `09002e25` かつ `K` 不一致のため混用禁止）。
6. **KKT 停止条件**: `dblp_thms_2023 / proposed_anchored_025 / {H_ref, H_greedy}`（`β_pil=2.0, β_reg=0.0`）の 2 行が旧停止条件で `1.078e-12 > 1e-12` となっていた問題を今回修正。

---

## 2. 実行コード・再実行コマンド・来歴（Provenance）

| コンポーネント | 実行コード | 成果物ルート | Python / NumPy / SciPy / Shapely |
| --- | --- | --- | --- |
| Phase A コア | `experiments/visnotes_fixed_height_gap_03/core_fast.py` / `experiments/visnotes_visibility.py` (L1551) | `tests/test_fixed_height_gap_03.py` | `.venv` (`3.11.5` / `2.4.6` / `1.17.1` / `2.1.2`) |
| `RQ-WF / ROB / Sweep` | `experiments/visnotes_fixed_height_gap_03/run_wf_rob.py` | `results/experiments/visnotes_fixed_height_gap_03/wf_rob/` | `3.11.5` / `2.4.6` / `1.17.1` / `2.1.2` |
| `RQ-OPT / SA / control_1x` | `experiments/visnotes_fixed_height_gap_03/run_opt_sa.py` | `results/experiments/visnotes_fixed_height_gap_03/opt_sa/` | System `3.11.5` / `1.26.1` / `1.11.3` / `2.1.2` |
| `RQ-XY` パイロット | `experiments/visnotes_fixed_height_gap_03/run_xy_anchor_pilot.py` | `results/experiments/visnotes_fixed_height_gap_03/xy_pilot/` | System `3.11.5` / `1.26.1` / `1.11.3` / `2.1.2` |
| 可視化生成 | `experiments/visnotes_fixed_height_gap_03/render_visuals_03.py` | `results/experiments/visnotes_fixed_height_gap_03/figures/` | `3.11.5` (Matplotlib FontType-42, 300 dpi) |

```powershell
# 単体テスト（24/24 PASS）
python -B -m unittest tests.test_fixed_height_gap_03 tests.test_fixed_height_gap tests.test_visnotes_visibility -v

# WF / ROB / Extended Sweep（各 run で BLAS 1 スレッド設定）
python -B experiments/visnotes_fixed_height_gap_03/run_wf_rob.py --stage wf --max-workers 2
python -B experiments/visnotes_fixed_height_gap_03/run_wf_rob.py --regen-missing-seeds --max-workers 1
python -B experiments/visnotes_fixed_height_gap_03/run_wf_rob.py --stage rob --max-workers 2
python -B experiments/visnotes_fixed_height_gap_03/run_wf_rob.py --stage sweep --max-workers 2

# OPT / SA / control_1x（System Python 統一）
python -B experiments/visnotes_fixed_height_gap_03/run_opt_sa.py --suites sa --max-workers 1
python -B experiments/visnotes_fixed_height_gap_03/run_opt_sa.py --suites control_1x opt --skip-seed1 --max-workers 1 --tag s0
python -B experiments/visnotes_fixed_height_gap_03/run_opt_sa.py --suites opt --opt-configs dual_elev --skip-seed1 --max-workers 1 --tag dual_s0
python -B experiments/visnotes_fixed_height_gap_03/run_opt_sa.py --suites control_1x opt --only-median --max-workers 1 --tag s3

# XY パイロット（NO-GO）
python -B experiments/visnotes_fixed_height_gap_03/run_xy_anchor_pilot.py --stage solve --max-workers 1 --deadline-sec 1080

# 図生成
python -B -m experiments.visnotes_fixed_height_gap_03.render_visuals_03
```

- **来歴・環境差の注記**:
  - 入力 SHA-256・実行コマンド・経過時間は各ディレクトリの `manifest.json`（`wf_rob/manifest.json`, `wf_rob/regen_bench_layouts/regen_manifest.json`, `opt_sa/manifest.json`, `xy_pilot/manifest.json`）に全記録済み。
  - **ネイティブ DLL SHA-256 ドリフト**: 基準 `visnotes_goldilocks_bench_01` (`db66102b`) の `native/build/co_unfold_kernel.dll` は `91f7222e...` だが、現 `HEAD`（ABI v3 `be1dcaa5`）は `3e597f2d...`。既存 DLL は変更せず、再生成レイアウトおよび `xy_pilot` 全行に `dll_sha256` と `parity_ok` を明記した。
  - **Python 環境差**: `opt_sa` は全ランを System Python（`numpy 1.26.1 / scipy 1.11.3`）で統一（`gap_01` の `.venv numpy 2.4.6 / scipy 1.17.1` と比べ `marseille_free_s0` の `T0` に `10.12 vs 10.33` の微小タイブレイク差あり）。また `opt_sa` の初回 `task-136` で `dual_elev` の `RecalibratedObjective.coordinate_deltas` 未オーバーライドを検出・修正し、`task-173`/`task-220` で再実行・統合した。

---

## 3. Phase A 検証結果（KKT 修正・3 層ビット一致高速化・環境確認）

### 3.1 `4.0 * math.ulp` 停止条件修正と単体テスト

- `experiments/visnotes_visibility.py` L1551 の 1 行のみを `(nu_hi - nu_lo) <= 4.0 * math.ulp(max(abs(nu_lo), abs(nu_hi)))` へ変更。
- `dblp_thms_2023 / proposed_anchored_025 / {H_ref, H_greedy}`（`β_pil=2.0, β_reg=0.0`）の再検証で `kkt_u_max` は **`1.078e-12 → 1.279e-13`**（`kkt_dh_max = 1.297e-13`）へ改善。
- 単体テスト `tests.test_fixed_height_gap_03` (6) + `tests.test_fixed_height_gap` (7) + `tests.test_visnotes_visibility` (11) = **24/24 ALL PASS**。

### 3.2 3 層ビット一致高速化とフル幅 `0.20H` 窓の発見（`wf_rob/speed_parity.json`）

対象: `dblp_tpami_2020 / proposed_free / H_ref`（`seed0, K=30, s=1.552×`）

| 処理 | 旧 (`fixed_height_core`) | 新 (`core_fast`) | 速度比 | 最大絶対誤差 |
| --- | ---: | ---: | ---: | ---: |
| `compute_window_crossing_table` (`cumsum`) | `9.846 s` | `2.663 s` | **3.70×** | `0`（完全一致） |
| `build_layout_context`（層別 `shapely.transform`） | `3.900 s` | `2.912 s` | **1.34×** | `0.0` |
| `evaluate_gap_layout_metrics`（`vis_pair_cache` 共有） | `17.470 s` | `12.073 s` | **1.45×** | **`0.0`** |
| パイプライン合計（`cong` 含む） | `34.173 s` | `20.331 s` | **1.68×** | **`0.0`** |

**フル幅 `0.20H` 帯窓の重要な発見**: 上端切り捨て窓を除外したフル幅窓（`is_full_width=True`）へ修正すると、`wf_ctrl`（`0.25, 0.0, 0.45`）の `dblp_tpami_2020/free/H_ref` 評価が劇的に改善した。

| 窓定義 | Uniform `mean / weighted / densest / min` (windows) | `wf_ctrl` `mean / weighted / densest / min` (windows, skipped) | `min` 差分 (`wf − unif`) | `mean` 差分 (`wf − unif`) |
| --- | :---: | :---: | ---: | ---: |
| 旧 truncated | `0.6909 / 0.6608 / 0.6563 / 0.6324` (`30`) | `0.6783 / 0.6777 / 0.7241 / 0.5469` (`30, 0`) | `-0.0854`（#9697 完全再現） | `-0.0126` |
| **新 full-width** | `0.6658 / 0.6584 / 0.6563 / 0.6324` (`24, 6`) | **`0.6806 / 0.6889 / 0.7241 / 0.5875`** (`20, 10`) | **`-0.0449`（半減）** | **`+0.0148`（反転改善）** |

### 3.3 実行環境（読み取り専用チェック）

- `os.cpu_count() = 8`、`GlobalMemoryStatusEx`: `total = 7.83 GB`（実験中空き RAM は **`0.12〜0.52 GiB`, load 94–98%** と逼迫したため、`wf_rob` は `max_workers <= 2`、`opt_sa`・`xy_pilot`・再生成は `max_workers = 1` 逐次で OOM 回避）。
- Docker daemon `20.10.17` 稼働中（サンドボックス外で応答確認）、WSL2: `Ubuntu`（Stopped）, `docker-desktop` / `docker-desktop-data`（Running）。パッケージ追加・インストールは一切なし。

---

## 4. RQ-WF / RQ-REG: 正則化グリッド・上層隙間回復・レジーム別比較

全 8 公開データ × 4 手法（`seed0`）× `H_ref` の **642 行**で `inv4_fail = 0`, `max_kkt_u = 1.279e-13 <= 1e-12`, `max_kkt_dh = 1.297e-13`。

### 4.1 主要 WF 設定のトレードオフ（`scope = all_32`, `wf_grid_summary.csv`）

| `cfg_id` (`β_pil, β_reg, u_min`) | `lo` (件/隙間) | `gap_ratio` mean / max | `MVAR@35°` (Δvs ctrl) | `MVAR@18°` (Δvs ctrl) | `0.2H_min` mean / worst (Δvs ctrl) | `tpami_2020` top3 `u` | `vispubdata` top3 `u` | 勝敗 `fx/anc/free` | 4条件 |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `bp0_br0_umin0.45` | `25 / 112` | `3.230 / 5.000` | `0.6870 (+0.0024)` | `0.7989 (+0.0035)` | `0.7420 / 0.3381 (-0.0071)` | `0.460,0.450,0.450` | `0.450,0.450,0.450` | `5/2/2` | False |
| `bp0.25_br0_umin0.45` (ctrl) | `22 / 82` | `2.989 / 5.000` | `0.6846 (+0.0000)` | `0.7954 (+0.0000)` | `0.7490 / 0.3237 (+0.0000)` | `0.532,0.479,0.450` | `0.450,0.450,0.450` | `5/3/2` | False |
| `bp0_br0.5_umin0.45` | `16 / 61` | `2.897 / 4.861` | `0.6843 (-0.0002)` | `0.7949 (-0.0005)` | `0.7499 / 0.3196 (+0.0008)` | `0.549,0.497,0.450` | `0.450,0.450,0.450` | `5/3/2` | False |
| `bp0.25_br0.5_umin0.45` | `9 / 20` | `2.471 / 3.628` | `0.6816 (-0.0030)` | `0.7909 (-0.0045)` | `0.7577 / 0.3298 (+0.0087)` | `0.632,0.587,0.481` | `0.464,0.450,0.450` | `4/3/2` | False |
| `bp0_br1_umin0.45` | `7 / 14` | `2.450 / 3.523` | `0.6819 (-0.0026)` | `0.7914 (-0.0040)` | `0.7564 / 0.3297 (+0.0074)` | `0.631,0.587,0.494` | `0.481,0.450,0.450` | `4/3/2` | False |
| `bp0.25_br1_umin0.45` | `0 / 0` | `1.981 / 2.606` | `0.6789 (-0.0057)` | `0.7874 (-0.0080)` | `0.7598 / 0.3647 (+0.0108)` | `0.707,0.675,0.600` | `0.596,0.539,0.492` | `5/3/2` | False |
| `bp0_br2_umin0.45` | `0 / 0` | `1.766 / 2.362` | `0.6780 (-0.0065)` | `0.7860 (-0.0094)` | `0.7592 / 0.3736 (+0.0101)` | `0.740,0.713,0.662` | `0.659,0.627,0.604` | `5/3/2` | False |
| **`bp0.25_br2_umin0.45` (`wf_best`)** | **`0 / 0`** | **`1.533 / 1.924`** | `0.6759 (-0.0087)` | `0.7828 (-0.0127)` | **`0.7611 / 0.3809 (+0.0121)`** | **`0.799,0.782,0.746`** | **`0.744,0.721,0.706`** | **`6/3/2`** | Pareto選定 |

- **選定理由（正直な記載）**: `all_32` 全体で 4 条件（`at_lo=0`, `gap_ratio_max<=2.2`, `0.2H_min 改善`, `ΔMVAR@35° >= -0.008`）を同時達成する設定は **0 件**だったため、Pareto 基準で **`wf_best = bp0.25_br2_umin0.45`** を選定（`ΔMVAR@35° = -0.0087` は閾値 `-0.008` に `0.0007` 届かないが、`lo=0/0`, `gr_max=1.924`, `0.2H_min` 最良改善 `+0.0121`, worst `0.3237→0.3809`, `fixedxy vs greedy 6/8` 勝を達成）。なお `proposed_free_8` 単独では **`bp0.25_br2_umin0.45`**（`lo=0`, `gr_max=1.712`, `ΔM35=-0.0073`, `Δ0.2H_min=+0.0198`）および **`bp0_br2_umin0.45`**（`lo=0`, `gr_max=2.079`, `ΔM35=-0.0053`, `Δ0.2H_min=+0.0126`）の両方が 4 条件すべてを同時達成（`meets=True`）。また `β_reg=2.0, β_pil=0.25` では既に最小 `u_k >= 0.65` 付近まで持ち上がるため、`u_min=0.45/0.55/0.65` の差は実質ゼロとなった。

### 4.2 `RQ-REG`（`H_ref` vs `H_floor` 比較・同一条件勝敗 vs `greedy`）

- `proposed_fixedxy` 対 `greedy_firstfit` の `MVAR@35°` 勝敗（8 データ合計）:
  - `H_ref`: `uniform 6/8`（`s<1: 1/1`, `1<=s<1.3: 5/7`）、`wf_ctrl 5/8`（`1/1`, `4/7`）、**`wf_best 6/8`**（`1/1`, `5/7`, `lo=0`, `gr_max=1.79`）
  - `H_floor`: `uniform 7/8`（`1<=s<1.3: 6/6`, `s>=1.3: 1/2`）、`wf_ctrl 4/8`（`4/6`, `0/2`）、**`wf_best 6/8`**（`5/6`, `1/2`, `lo=0`, `gr_max=1.79`）
- `proposed_free` は `s < 1.0` の逆圧縮 4 データで `0/4`、`1 <= s < 1.3` で `0/2`、`s >= 1.3`（`marseille_fixed`, `dblp_tpami_2020`）では全 spacing で **`2/2` 全勝**（`X_2.5D` も `2/2`）。

![RQ-WF Pareto トレードオフと上層ギャップ分布](figures/wf_pareto_and_top_gaps.png)

---

## 5. RQ-ROB: 多 seed `H_ref` 再現性・フォールバックガード・拡張連続 `s` スイープ

### 5.1 決定論再生成（36 本）と DLL ドリフト

`results/experiments/visnotes_goldilocks_bench_01/` は非上書きのまま、`wf_rob/regen_bench_layouts/` へ 36 本（3 データ × 3 提案手法 × `seed 1–4`）を再生成。**`32/36` が `gb/runs` (`db66102b`) とビット一致（`mvar_diff = 0.00e+00`, `parity_ok = True`）**。ドリフトは `co_unfold_kernel.dll` SHA-256 差（`3e597f2d` vs `91f7222e`）による以下 4 件（すべて `proposed_free`、重なり違反 `0`）：

- `dblp_tpami_2020 / proposed_free / seed1`: `K=40` (expected `38`), `mvar_abs_diff = 1.853e-3`（一方 **`seed3` は厳密中央値 `K=38` かつ `parity_ok = True`**！）
- `dblp_thms_2023 / proposed_free / seed1`: `K=23` (expected `25`), `mvar_abs_diff = 2.168e-2`
- `dblp_thms_2023 / proposed_free / seed2`: `K=23` (expected `23`), `mvar_abs_diff = 3.786e-2`
- `dblp_thms_2023 / proposed_free / seed3`: `K=24` (expected `25`), `mvar_abs_diff = 1.781e-3`

### 5.2 多 seed `H_ref` 中央値（`multiseed_h_ref_summary.csv`, `n=5` / `greedy n=1`, 144 行 `inv4_fail=0`）

| データ | Spacing | `greedy` (`M35 / 0.2H_min`) | `fixedxy` (`M35` [IQR] / `vs G`) | `anc025` (`M35` / `vs G`) | `free` (`K` med / `M35` [IQR] / `0.2H_min` / `vs G` / `vs fx`) |
| --- | --- | :---: | :---: | :---: | :---: |
| `dblp_tpami_2020` | `uniform` | `0.3123 / 0.3486` | `0.3883 [0.0037] / 5/5` | `0.3635 / 5/5` | `38 / 0.4241 [0.0314] / 0.5482 / 5/5 / 5/5` |
| `dblp_tpami_2020` | `wf_ctrl` | `0.3441 / 0.3237` | `0.3986 [0.0039] / 5/5` | `0.3807 / 5/5` | `38 / 0.4555 [0.0236] / 0.4922 / 5/5 / 5/5` |
| **`dblp_tpami_2020`** | **`wf_best`** | `0.3245 / 0.3809` | `0.3936 [0.0038] / 5/5` | `0.3708 / 5/5` | **`38 / 0.4377 [0.0252] / 0.5428 / 5/5 / 5/5`** |
| `marseille_fixed` | `uniform` | `0.5926 / 0.5142` | `0.6177 [0.0084] / 5/5` | `0.8462 / 5/5` | `9 / 0.7841 [0.0346] / 0.9117 / 5/5 / 5/5` |
| `marseille_fixed` | `wf_ctrl` | `0.6198 / 0.4986` | `0.6215 [0.0131] / 3/5` | `0.8492 / 5/5` | `9 / 0.8009 [0.0285] / 0.9173 / 5/5 / 5/5` |
| **`marseille_fixed`** | **`wf_best`** | `0.6122 / 0.5135` | **`0.6195 [0.0071] / 4/5`** | `0.8478 / 5/5` | `9 / 0.7909 [0.0336] / 0.9174 / 5/5 / 5/5` |
| `dblp_thms_2023` | `uniform` | `0.9469 / 0.9463` | `0.9641 [0.0032] / 5/5` | `0.9601 / 5/5` | `23 / 0.5375 [0.0157] / 0.6556 / 0/5 / 0/5` |
| `dblp_thms_2023` | `wf_ctrl` | `0.9783 / 0.9727` | `0.9732 [0.0031] / 0/5` | `0.9741 / 1/5` | `23 / 0.5561 [0.0182] / 0.6739 / 0/5 / 0/5` |
| **`dblp_thms_2023`** | **`wf_best`** | `0.9631 / 0.9671` | **`0.9658 [0.0006] / 5/5`** | `0.9607 / 0/5` | `23 / 0.5478 [0.0154] / 0.6932 / 0/5 / 0/5` |

- **重要結論**: `dblp_tpami_2020/free` は `seed0`（`K=30` 外れ値）だけでなく**中央値 `K=38 (seed3, s=1.216×, parity_ok=True)` でも全 3 spacing で `fixedxy`・`greedy` の双方に勝利**（`wf_best`: `0.4377 vs 0.3901 vs 0.3245`、全 5/5 seed 勝）。さらに **`wf_best` は `dblp_thms_2023` の `fixedxy vs greedy` を `0/5 → 5/5`、`marseille_fixed` を `3/5 → 4/5` へ逆転**し、`tpami_2020/free` の `0.2H_min` 中央値も `0.4922 → 0.5428 (+0.0506)` 回復した。

### 5.3 複合フォールバックガード（`fallback_guard_eval.csv`, 276 行）

4 ルール（`a: M35_free > M35_fx`, `b: + X25D<=`, `c: + K<=`, `d: M35_free>=M35_fx-0.005 & K<`）は **全評価セット・全 spacing で同一選択**となった。

- `all8_seed0 (n=8)`: `free` 選択 `2/8`、対 `greedy MVAR@35°` **`6/8`**（`X_2.5D`: `unif 6/8`, `wf_ctrl 4/8`, `wf_best 4/8`）、平均対 `fixedxy` 利得 `+0.0377〜+0.0390`。
- `multiseed_3ds_seed0to4 (n=15)`: `free` 選択 `10/15`、対 `greedy MVAR@35°` **`unif 15/15`, `wf_ctrl 10/15`, `wf_best 15/15`**（`X_2.5D`: `unif 15/15`, `wf_ctrl 10/15`, `wf_best 12/15`）、平均対 `fixedxy` 利得 `+0.0769〜+0.0861`。

### 5.4 大規模 3 データ拡張連続 `s` スイープ（`s ∈ [0.85, 3.0]`, 324 行）

- 対象: `dblp_tpami_2020`, `dblp_tvcg_2013_2020`, `vispubdata_2010_2021_lcc` × 4 手法 × 3 spacing（`uniform`, `wf_ctrl`, `wf_best`）× 9 点（`max_kkt_u = 4.685e-14`）。
- **非単調低下件数**: **`mvar_35: 0, mvar_18: 0, cvr80_35: 0`**（全 36 曲線で厳密単調増加）。
- **Chord-elbow 膝 `s*`**: `fixedxy` / `free` 全 18 曲線で **`s* = 1.75–2.0×`**（50% 傾き低下到達: `vispubdata/fixedxy` `2.0–2.25×`, `tvcg_2013_2020/fixedxy` `2.5×`）。なお `sweep` では予算ガードとして `include_band_020h=False` とした（`H_ref`/`H_floor`/多 seed は全件 full-width `0.20H` 計測済み）。

![多 seed H_ref 分布・フォールバックガード・拡張 s スイープ](figures/multiseed_fallback_and_sweep.png)

---

## 6. Phase B `RQ-OPT`: `control_1x` 3 段階分解・5 項 $\Delta J_s$ 再較正

全 43 再最適化ランで `skipped=0, failed=0, empty=0, ov=0, height_order=0, max_kkt_u=max_kkt_dh=2.132e-14, max_decomp_err=1.819e-12`。

### 6.1 Paired `deff_sb` vs `control_1x`（`budget=8000`、`deff_sb − control_1x`）

| ケース (`K, s`) | `(b)→(c)` Z伸張 `ΔM35` | `(c)→(d)` WF `ΔM35` | `(d)→B1` `deff_sb` `ΔM35 / ΔP` | `(d)→B1` `ctrl_1x` `ΔM35 / ΔP` | `deff_sb − ctrl_1x` (`ΔM35 / ΔM18 / ΔCVR / ΔSOP / Δ0.2H_min / ΔX / ΔP`) |
| --- | ---: | ---: | :---: | :---: | :---: |
| `marseille_free_s0 (8, 4.71)` | `+0.1826` | `+0.0027` | `0.0000 / 0` | `+0.0003 / -3` | `-0.0003 / -0.0178 / -0.0099 / -4 / +0.0213 / +6.0 / +3` |
| `marseille_anc025_s0 (11, 3.30)` | `+0.2375` | `+0.0027` | `+0.0005 / 0` | `-0.0016 / -4` | `+0.0020 / -0.0134 / +0.0179 / -1 / -0.0010 / +10.0 / +4` |
| `tpami2020_free_s0 (30, 1.55)` | `+0.0780` | `+0.0195` | `+0.0033 / -76` | `-0.0025 / -117` | `+0.0058 / +0.0049 / +0.0006 / -3 / -0.0352 / -113.5 / +41` |
| **`tpami2020_free_s3 (38, 1.22)`** | `+0.0309` | `+0.0289` | **`+0.0076 / -138`** | `-0.0032 / -102` | **`+0.0108 / +0.0083 / +0.0037 / -5 / +0.0087 / +3.0 / -36`** |

- **`deff_sb` は `MVAR@35°` 3/4・`SOP50` 4/4 で `control_1x` に勝利**（特に中央値 `tpami2020_free_s3` で `MVAR@35° +0.0108`, `MVAR@18° +0.0083`, `P(z) -36`）。`marseille_free_s0` の `deff_sb` は `T0=10.12` で停滞（`ΔJ_s=0.0`）したのに対し、`control_1x` は `T0=2.59` で動き `P(z) -3` を得ている。主利得の大部分は `(b)→(c)` の Z 伸張および `(c)→(d)` の WF から生じる。

### 6.2 5 項 $\Delta J_s$ 再較正アブレーション（20/20 `status=ok`, `err <= 1.819e-12`）

※ `s·ΔB_int` は**最適化目的関数 $J_s$ の分解監査ログ専用**（論文主評価指標からは除外）。

| ケース | 設定 | `ΔJ_s` | 5 項 `[s·ΔB_int, α·ΔF, γ·ΔP, λ_c·ΔΩ, λ_x·ΔΞ]` | `P(z)` (`ΔP`) | `ΔM35` | `ΔM18` | `ΔCVR` | `Δ0.2H_min` | `sa` |
| --- | --- | ---: | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `marseille_free_s0` | `current` | `0.00` | `[0.00, 0.00, 0.00, 0.00, 0.00]` | `4→4 (0)` | `+0.0000` | `+0.0000` | `+0.0000` | `+0.0000` | `5.8s` |
| `marseille_free_s0` | `gamma_s` | `-7.88` | `[0.00, -1.76, -1.18, -3.27, -1.68]` | `4→3 (-1)` | `+0.0111` | `+0.0036` | `+0.0397` | `+0.0185` | `5.7s` |
| `marseille_free_s0` | `vis_boost` | `-3.89` | `[+14.14, -1.41, -0.50, -14.73, -1.40]` | `4→2 (-2)` | `+0.0050` | `+0.0041` | `+0.0278` | `-0.0036` | `6.5s` |
| `marseille_free_s0` | `gamma_s_vis_boost` | `-29.43` | `[-9.43, -3.98, -3.54, -11.66, -0.82]` | `4→1 (-3)` | `+0.0117` | `+0.0034` | `+0.0357` | `-0.0044` | `6.1s` |
| **`marseille_free_s0`** | **`dual_elev`** | `-15.19` | `[+4.71, +1.11, -4.71, -14.12, -2.17]` | **`4→0 (-4)`** | **`+0.0170`** | **`+0.0085`** | **`+0.0556`** | `+0.0158` | `10.1s` |
| `marseille_anc025_s0` | `gamma_s_vis_boost` | `-46.77` | `[-36.30, +2.32, +0.82, -12.41, -1.20]` | `11→12 (+1)` | `+0.0085` | `-0.0042` | `+0.0218` | `-0.0013` | `10.1s` |
| **`marseille_anc025_s0`** | **`dual_elev`** | `-7.04` | `[-6.60, +10.21, -1.65, -7.73, -1.28]` | **`11→9 (-2)`** | **`+0.0081`** | **`+0.0096`** | **`+0.0337`** | `-0.0018` | `15.2s` |
| `tpami2020_free_s0` | `current` | `-851.28` | `[-541.55, -252.44, -19.00, -27.14, -11.15]` | `616→540 (-76)` | `+0.0033` | `-0.0009` | `+0.0058` | `-0.0142` | `40.7s` |
| `tpami2020_free_s0` | `gamma_s_vis_boost` | `-1118.80` | `[-437.59, -361.53, -36.85, -263.26, -19.57]` | `616→521 (-95)` | `+0.0093` | `+0.0042` | `+0.0098` | `-0.0067` | `45.1s` |
| **`tpami2020_free_s0`** | **`dual_elev`** | `-998.02` | `[-465.52, -323.52, -48.88, -144.59, -15.51]` | **`616→490 (-126)`** | **`+0.0074`** | **`+0.0025`** | **`+0.0129`** | `+0.0047` | `97.6s` |
| `tpami2020_free_s3` | `current` | `-914.89` | `[-544.86, -310.01, -34.50, -27.84, +2.32]` | `721→583 (-138)` | `+0.0076` | `+0.0046` | `-0.0043` | `+0.0013` | `33.8s` |
| `tpami2020_free_s3` | `vis_boost` | `-1186.20` | `[-451.22, -405.43, -27.50, -285.01, -17.05]` | `721→611 (-110)` | `+0.0124` | `+0.0083` | `+0.0037` | `+0.0414` | `38.9s` |
| **`tpami2020_free_s3`** | **`dual_elev`** | **`-1303.94`** | `[-660.41, -381.39, -53.51, -198.90, -9.73]` | **`721→545 (-176)`** | **`+0.0040`** | **`+0.0061`** | **`+0.0025`** | `-0.0119` | `61.1s` |

（全 20 行は `opt_sa/opt_recalibration.csv` に保存済み。）

- **最良バランス設定**: **`dual_elev` (`γ = 0.25 s, λ_c = 4.0, η = 1.0, elev = {18°, 35°} 0.5/0.5`)** — **`P(z)` 回帰 `0/4`**、`MVAR@35°` **`4/4` 勝**、`MVAR@18°` **`4/4` 勝**、`CVR80` **`4/4` 勝**。大規模 `tpami_2020` で `MVAR@35°` ピークは `gamma_s_vis_boost`（`s0: +0.0093`、ただし `marseille_anc025` で `P(z) +1` 回帰 1/4）および `vis_boost`（`s3: +0.0124, 0.2H_min +0.0414`、ただし `marseille_anc025` で停滞 `0.0000`）。

---

## 7. Phase B `RQ-SA`: 演算子再配分・適応 `T0`・収束曲線（15/15 PASS）

| ケース (`K, B`) | 設定 | `T0` | `ΔJ_s` | `imp` (`0–4k / 6–8k / last`) | 受理率 `[mv / km / sw / sh / cf / hs / pe]` | `ΔM35 / ΔM18` | `0.2H_min` | `ΔP` | `sa` (`xt`) |
| --- | --- | ---: | ---: | :---: | :---: | :---: | ---: | ---: | :---: |
| `marseille_free_s0 (8)` | `a_baseline` | `10.12` | `0.00` | `0 (0/0/0)` | `5.7/9.4/0.3/0.0/8.9/18.5/1.2%` | `+0.0000 / +0.0000` | `0.9173` | `0` | `7.9s (0.13s)` |
| `marseille_free_s0 (8)` | `b_rebal` | `10.69` | `-25.81` | `29 (7/7/7630)` | `6.2/12.9/0.0/0.0/9.2/18.3/2.3%` | `+0.0156 / +0.0048` | `0.9159` | `-1` | `8.7s` |
| `marseille_free_s0 (8)` | `c_adapt_45% (8k)` | `22.95` | `-5.15` | `21 (0/15/7788)` | `11.7/16.7/1.6/0.0/13.5/26.6/4.0%` | `+0.0157 / +0.0115` | `0.9306` | `0` | `7.1s` |
| `marseille_free_s0 (8)` | `d_adapt_45% (16k)` | `22.95` | `-11.47` | `38 (0/3/15185)` | `11.5/15.9/2.7/0.5/12.3/23.8/5.2%` | `+0.0039 / +0.0054` | `0.9326` | `-2` | `14.5s` |
| `marseille_free_s0 (8)` | **`e_warm_5% (8k)`** | `1.53` | **`-27.60`** | **`38 (35/0/4652)`** | `1.1/2.8/0.0/0.0/2.7/6.4/0.3%` | `+0.0103 / +0.0163` | `0.9196` | `-1` | `8.4s` |
| `tpami2020_free_s0 (30)` | `a_baseline` | `17.15` | `-851.28` | `185 (75/44/7973)` | `8.7/7.3/1.0/0.5/9.7/11.4/6.8%` | `+0.0033 / -0.0009` | `0.5733` | `-76` | `47.8s (2.74s)` |
| `tpami2020_free_s0 (30)` | **`b_rebal`** | `12.44` | **`-1116.79`** | **`285 (157/56/8000)`** | `8.2/5.9/0.0/1.1/9.1/11.2/5.3%` | `-0.0036 / -0.0029` | `0.5728` | `-110` | **`38.8s`** |
| `tpami2020_free_s0 (30)` | `c_adapt_45% (8k)` | `92.68` | `-63.09` | `12 (0/12/8000)` | `24.0/19.6/2.8/0.0/27.9/28.5/17.6%` | `+0.0027 / +0.0009` | `0.6283` | `-79` | `35.2s` |
| `tpami2020_free_s0 (30)` | `d_adapt_45% (16k)` | `92.68` | `-942.36` | `264 (0/0/15991)` | `26.0/19.6/3.5/1.5/25.6/27.4/16.1%` | `+0.0024 / +0.0020` | **`0.6513`** | **`-174`** | `68.6s` |
| `tpami2020_free_s0 (30)` | `e_warm_5% (8k)` | `2.44` | `-935.28` | `234 (158/36/7766)` | `3.7/3.8/0.0/0.8/2.8/5.0/2.8%` | `-0.0044 / -0.0065` | `0.5687` | `-112` | `39.7s` |
| `tvcg2013_free_s0 (41)` | `a_baseline` | `27.92` | `-1089.48` | `179 (42/64/8000)` | `9.0/9.1/0.5/1.2/14.3/6.3/6.8%` | `+0.0108 / +0.0122` | `0.4581` | `-307` | `167.3s (7.02s)` |
| `tvcg2013_free_s0 (41)` | `b_rebal` | `34.56` | `-826.45` | `140 (0/81/8000)` | `9.7/10.5/0.0/2.2/15.3/8.1/7.9%` | `+0.0086 / +0.0122` | `0.4709` | `-249` | `149.7s` |
| `tvcg2013_free_s0 (41)` | `c_adapt_45% (8k)` | `112.80` | `-644.67` | `79 (0/79/8000)` | `28.3/22.5/4.9/4.2/27.9/22.0/14.2%` | `+0.0178 / +0.0251` | `0.5437` | `-496` | `166.3s` |
| **`tvcg2013_free_s0 (41)`** | **`d_adapt_45% (16k)`** | `112.80` | **`-2330.56`** | `336 (0/0/16000)` | `27.1/22.6/3.2/6.9/29.4/18.8/14.8%` | **`+0.0185 / +0.0224`** | **`0.5358`** | **`-748`** | `353.0s` |
| `tvcg2013_free_s0 (41)` | `e_warm_5% (8k)` | `4.36` | **`-1290.31`** | **`224 (117/52/8000)`** | `4.0/4.9/0.0/1.0/5.5/2.5/2.5%` | `+0.0053 / +0.0071` | `0.4665` | `-187` | `178.6s` |

- **重要なレジーム発見**:
  - **8k 予算**では素朴 `45%` 適応 `T0` は暴騰（`22.95/92.68/112.80`）し `imp_0_4k = 0/3` で悪化する一方、**warm-start `5%` (`T0 = 1.53/2.44/4.36`)** が **`imp_0_4k = 35/158/117`** と即改善し **`8k` で `a_baseline` に 3/3 全勝**。
  - **16k 予算 (`d_adapt_45%_16k`)** では高温期（`0〜9k`）に大きく盆地脱出した後に冷却し、`tvcg2013_free_s0` で **`ΔJ_s = -2330.56`（8k 比 `2.14×`）、`ΔM35 = +0.0185, ΔM18 = +0.0224, ΔP = -748, 0.2H_min = 0.5358 (+0.0777)`**、`tpami2020_free_s0` でも `0.2H_min = 0.6513 (+0.0780), ΔP = -174` を達成。

![5項ΔJ_s分解・3段階帰属・SA収束曲線](figures/opt_decomp_and_sa_convergence.png)

---

## 8. Phase B `RQ-XY` パイロット（`a_ref` 上限 `κ=1.5`）— **明確な NO-GO**

全 8 パイロットランで `fair=True, inv4=True, ov=0, SI=0, order=0, kkt_u_max <= 1.42e-14`。**全数値は一次ソース `xy_pilot/xy_pilot_summary.csv` より直接取得**（#610 の `b_den` 転記修正反映済み）。`vispubdata_2010_2021_lcc` 2 件は `deadline_sec=1080` により安全スキップ（未実行）。

| データ (`H_ref`) | 手法 | `K` | `s` | `r_pt` (`r/r*`) | `medA` | `cov` | `x2d` | `X_2.5D` | `MVAR@35°` | `MVAR@18°` | `0.2H` (`min/w/den`) | `θ_p10` | `cap_ex` | `t_solve` |
| --- | --- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: |
| `marseille_fixed` (`0.75`) | `greedy_firstfit` | 36 | 0.943 | 3.783 (0.725) | 1.00× | 0.199 | 8779 | 1317.5 | 0.6198 | 0.8197 | 0.499 / 0.659 / 0.831 | 4.2° | 0 | — |
| `marseille_fixed` | `proposed_fixedxy` | 34 | 1.000 | 3.783 (0.725) | 1.00× | 0.199 | 8779 | 1250.0 | 0.6171 | 0.7994 | 0.607 / 0.714 / 0.685 | 4.2° | 0 | — |
| `marseille_fixed` | `proposed_free` | **8** | 4.714 | 4.924 (0.943) | 1.69× | 0.415 | **598** | **397.0** | **0.8301** | **0.9267** | **0.917 / 0.936 / 0.917** | **14.8°** | 70 | — |
| `marseille_fixed` | `free_aref_cap` | 22 | 1.571 | 4.667 (0.894) | 1.52× | 0.371 | 4312 | 2518.0 | 0.6876 | 0.8265 | 0.782 / 0.863 / 0.875 | 1.4° | 56 | 70.2s |
| `marseille_fixed` | `free_aref_rebal` | 25 | 1.375 | 4.790 (0.918) | 1.60× | 0.403 | 6234 | 2809.0 | 0.6138 | 0.7844 | 0.721 / 0.787 / 0.721 | 1.6° | 68 | 75.5s |
| `dblp_tvcg` (`0.48`) | `greedy_firstfit` | 10 | 1.000 | 1.813 (0.616) | 1.00× | 0.243 | 2218 | 1623.0 | 0.7847 | **0.8953** | 0.877 / 0.914 / 0.909 | 9.7° | 4 | — |
| `dblp_tvcg` | `proposed_fixedxy` | 10 | 1.000 | 1.813 (0.616) | 1.00× | 0.243 | 2218 | 1716.5 | **0.8033** | 0.8879 | **0.933 / 0.947 / 0.933** | 9.7° | 4 | — |
| `dblp_tvcg` | `proposed_free` | **9** | 1.125 | 2.878 (0.978) | 2.52× | 0.382 | 3241 | 2127.5 | 0.6756 | 0.8190 | 0.845 / 0.870 / 0.857 | **24.7°** | 281 | — |
| `dblp_tvcg` | `free_aref_cap` | 26 | 0.360 | 2.542 (0.863) | 1.97× | 0.378 | 11795 | 8277.0 | 0.5437 | 0.7008 | 0.686 / 0.777 / 0.793 | 2.4° | 247 | 243.2s |
| `dblp_tvcg` | `free_aref_rebal` | 26 | 0.360 | 2.542 (0.863) | 1.97× | 0.378 | 11795 | 8277.0 | 0.5437 | 0.7008 | 0.686 / 0.777 / 0.793 | 2.4° | 247 | 281.8s |
| `masuta_cleaned` (`0.75`) | `greedy_firstfit` | 45 | 0.886 | 4.270 (1.127) | 1.00× | 0.109 | 20765 | 4853.2 | 0.3925 | 0.6176 | 0.389 / 0.497 / 0.574 | 2.8° | 3 | — |
| `masuta_cleaned` | `proposed_fixedxy` | **39** | 1.026 | 4.270 (1.127) | 1.00× | 0.109 | 20765 | 4995.8 | **0.4134** | **0.6332** | **0.468 / 0.550 / 0.523** | 2.8° | 3 | — |
| `masuta_cleaned` | `proposed_free` | 42 | 0.951 | 5.996 (1.583) | 1.97× | 0.231 | 20995 | 7704.0 | 0.3378 | 0.5202 | 0.440 / 0.501 / 0.464 | **3.6°** | 124 | — |
| `masuta_cleaned` | `free_aref_cap` | 85 | 0.464 | 5.332 (1.407) | 1.56× | 0.190 | 42467 | 11354.5 | 0.2805 | 0.4700 | 0.290 / 0.401 / 0.397 | 1.6° | 74 | 722.8s |
| `masuta_cleaned` | `free_aref_rebal` | 94 | 0.419 | 5.132 (1.355) | 1.44× | 0.184 | 46234 | 11944.5 | 0.2691 | 0.4387 | 0.304 / 0.377 / 0.392 | 2.7° | 79 | 715.0s |
| `dblp_tpami_2020` (`0.75`) | `greedy_firstfit` | 58 | 0.789 | 2.950 (1.329) | 1.00× | 0.411 | 57945 | 25640.0 | 0.3441 | 0.4989 | 0.324 / 0.460 / 0.551 | 8.3° | 106 | — |
| `dblp_tpami_2020` | `proposed_fixedxy` | 45 | 1.023 | 2.950 (1.329) | 1.00× | 0.411 | 57945 | 23175.5 | 0.3986 | 0.5604 | 0.554 / 0.594 / 0.592 | 8.3° | 106 | — |
| `dblp_tpami_2020` | `proposed_free` | **30** | 1.552 | 2.838 (1.278) | 0.93× | 0.461 | **30672** | **11493.0** | **0.4976** | **0.6832** | **0.587 / 0.689 / 0.724** | **15.8°** | 227 | — |
| `dblp_tpami_2020` | `free_aref_cap` | 33 | 1.406 | 2.827 (1.273) | 0.92× | 0.451 | 33369 | 12683.0 | 0.4821 | 0.6775 | 0.580 / 0.674 / 0.693 | 12.8° | 225 | 197.8s |
| `dblp_tpami_2020` | `free_aref_rebal` | 32 | 1.452 | 2.823 (1.271) | 0.92× | 0.438 | 33802 | 12866.0 | 0.4820 | 0.6702 | 0.485 / 0.673 / 0.698 | 12.4° | 216 | 166.5s |

- **判定理由**: 両バリアントとも **4/4 データ・8/8 ランすべてで `proposed_free` 比で `K`, `x2d`, `X_2.5D`, `MVAR@35°`, `MVAR@18°`, `0.2H_min`, `θ_p10` が厳密劣化**。`marseille` では `K: 8→22/25`（`θ_p10: 14.8°→1.4°/1.6°`）、`dblp_tvcg` では `med_cap < med_lb`（`0.875×`）により `radial_declump_hybrid` が `C1` をスキップし `K: 9→26`、`masuta_cleaned` では **`K: 42→85/94`**（倍増超・処理 7× 遅延、`r_med_pt` はなお `5.33/5.13 pt > r*`）、`tpami_2020` でも `K: 30→33/32` へ悪化した。`free` モードへの `a_ref` 上限導入は行わず、**膨張感受性の高い入力には `fixedxy` / `anchored` と複合フォールバックガードを適用すべき**である。

---

## 9. 全体 2.5D ビジュアル比較（共通視点 `az=45°, el=18°`）

`dblp_tpami_2020`、`marseille_fixed`、`dblp_tvcg`（全 `seed0`）について、点線高さ外枠および左 Z ラベルを廃止し、縮小接触点（`s=0.08, alpha=0.16`）・blue-free 絶対物理高さランプ・中立スレート垂直柱で同一 `H_ref` スケール比較した（主評価指標のみ表示、`B_phys`/`ink_ratio_35` 除外）。`marseille` の `free (dual_elev reopt)`（`K=8, M35=0.847, P(z)=0`）や `tpami_2020` の `free (dual_elev reopt)`（`K=30, M35=0.505, P(z)=490`）での柱・面整理効果と、`xy_pilot cap (NO-GO)` における層数爆発・細長面崩壊が一目で確認できる。

![全体 2.5D ビジュアル比較](figures/overall_25d_comparison_gap03.png)

---

## 10. 検証済み事項と未検証・制約事項

- **独立検証済み（`@verifier` PASS: #589, #609, #615, #621）**:
  - `git diff -- experiments/visnotes_visibility.py` の最小 1 行修正、`gap_01` / `goldilocks_bench_01` / `pacificvis2027-visnotes-dan` / 原本データの非変更。
  - 単体テスト 24/24 PASS、`core_fast` vs `fixed_height_core` ビット一致（`max_diff = 0.0`）。
  - 全 CSV/JSON/レイアウトの SHA-256 一致、全 7 主評価 CSV の禁止カラム非混入、`wf_grid_full` 642 行 KKT `<= 1.279e-13`・`inv4_fail=0`、`multiseed_h_ref` 144 行、`fallback_guard_eval` 276 行、`sweep_extended` 324 行非単調 `0/0/0`。
  - `opt_sa` 全 43 レイアウトの空層 0・重なり 0・高さ単調、`control_1x_3decomp.csv` 40 行誤差 `0.00e+00`、`opt_recalibration.csv` 20 行 5 項分解誤差 `<= 1.82e-12`、`sa_trajectories.json` 15 軌道整合。
  - `xy_pilot` 全 8 パイロットランの幾何監査（`ov=0, SI=0, fair=True`）および代表 7 件の `core_fast` 再スコア（`max_diff=0.0`）。
  - 図 4 枚（`.png` 300 dpi / `.pdf` FontType-42）を目視確認済み。
- **未検証・制約事項**:
  - `xy_pilot` の `vispubdata_2010_2021_lcc` 2 件は `deadline_sec=1080` で安全スキップ（未実行）。`seed > 0`・上限なし `rebal` 単独・`κ > 1.5` も未実行。
  - `sweep_extended.csv` では予算ガードにより `include_band_020h=False`（`H_ref`/`H_floor`/多 seed は full-width `0.20H` 計測済み）。
  - `RQ-OPT`・`RQ-SA` の多 seed（`seed 0–4`）、逆圧縮 `s < 1.0` ケース、`e_adapt_t0_warm_rebal_16k`（低温 × 16k）は未実行。
  - `marseille`/`thms_2023`/`tpami_2020` 以外の 5 データの多 seed 再生成は範囲外・未実施。
  - `regen_bench_layouts` の `free` 4 件と `xy_pilot` は DLL SHA-256 ドリフト（`3e597f2d` vs `91f7222e`）下で実行。
  - RAM 逼迫回避のため、`wf_rob`（642/144/324 行）・`opt_sa`（43 行）・`xy_pilot`（20 行）の全数 `core_fast` 独立再スコアは代表ケース抽出実施（SHA-256・幾何・集計・KKT は全数独立検証済み）。
  - 論文リポジトリ `pacificvis2027-visnotes-dan` の `OUTLINE.md` / `document.tex` 同期と `make check` は本実験の範囲外（未実施）。

---

## 結論と今後の展望

本実験 `visnotes_fixed_height_gap_03` により、Phase A/B の主要仮説に対して明確で再現可能な結論を得た。(1) `4.0 * math.ulp` 停止条件修正と 3 層ビット一致高速化（`xtbl 3.70×`, `pipeline 1.68×`, `max_diff=0.0`）により数値安定性と処理効率を同時に確保し、フル幅 `0.20H` 窓で上端切り捨てバイアスを除くと `dblp_tpami_2020/free/H_ref` の `wf_ctrl` は `min` 低下が半減（`-0.0854 → -0.0449`）し `mean` は `+0.0148` の改善へ反転することが判明した。(2) 正則化を強化した **`wf_best = (β_pil=0.25, β_reg=2.0, u_min=0.45)`** は全 32 ケースで `at_lo=0`・`gap_ratio_max=1.924` を達成しつつ、多 seed `H_ref` 下で `dblp_thms_2023` の `fixedxy vs greedy` を `0/5 → 5/5`、`marseille_fixed` を `3/5 → 4/5` へ逆転し、`dblp_tpami_2020/free` も中央値 `K=38 (seed3, parity_ok=True)` を含め 5/5 全勝を確認した。(3) 拡張連続 `s ∈ [0.85, 3.0]` スイープでは大規模 3 データの全 36 曲線で非単調低下 0 件・膝 `s* = 1.75–2.0×` を確認した。(4) `RQ-OPT` では **`dual_elev` (`γ=0.25s, λ_c=4.0, η=1.0, {18°,35°}`)** が `P(z)` 回帰 `0/4` かつ `MVAR@35°`/`@18°`/`CVR80` すべて `4/4` 勝の最良バランスを示し、`RQ-SA` では **8k なら warm-start `5%`（`imp_0_4k = 35/158/117`, 3/3 勝）、16k 以上なら `45%` 適応 `T0` による盆地脱出（`tvcg_2013` `ΔJ_s=-2330.6, 0.2H_min +0.0777`）** という明確な予算別レジームを確立した。(5) 一方、`free` モードへの `a_ref` 基準 `a_max` 上限導入（`RQ-XY` パイロット）は **4/4 データ・8/8 ランすべてで層数爆発と視認性悪化を引き起こしたため明確に NO-GO** と判定した。

今後は、(a) 論文リポジトリ（`pacificvis2027-visnotes-dan`）への成果反映時に `within-stack` vs `cross-layout` 用語分離・`B_phys`/`ink_ratio_35` 除外・`OUTLINE.md` の 13→10 件同期・`wf_best` / `dual_elev` パラメータ同期および `make check` を行い、(b) `free` モードは非上限のまま複合フォールバックガード（`fixedxy` 基準）と組み合わせて運用し、(c) `e_adapt_t0_warm_rebal_16k` および `dual_elev` の多 seed / 逆圧縮検証、さらに物理帯幅不変な `w_vis` 窓化と $F_{\mathrm{scaled}}$ 正規化を整備した上で $K$ 可変固定高さ探索へ展開する予定である。
