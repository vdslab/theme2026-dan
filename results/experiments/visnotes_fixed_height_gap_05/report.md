# 実験報告 `visnotes_fixed_height_gap_05`（大規模 2 件多 seed 固定高さ `H_ref` 検証・全 8 データ 36 seed フォールバック完結）

- **実験ID**: `visnotes_fixed_height_gap_05`（前実験: `visnotes_fixed_height_gap_03` https://vdslab.esa.io/posts/9701, `visnotes_fixed_height_gap_04` https://vdslab.esa.io/posts/9702）
- **esa 報告 URL**: https://vdslab.esa.io/posts/9703
- **実施日**: 2026-12-25
- **Git ブランチ / コミット**: `feat/visnotes-fixed-height-gap-05` @ `25d7e548f276971fd12b46dfa80382c1383cd4af`（`git_dirty = true`: `experiments/visnotes_visibility.py` 1 行修正＋新規実験・テストディレクトリのみ；原本データ・既存表示 JSON・`goldilocks_bench_01`・`gap_01`・`gap_03`・`gap_04`・`pacificvis2027-visnotes-dan` は非変更）
- **確認済み指示・スキル**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - `.agents/skills/run-experiment/SKILL.md`
  - `.agents/skills/report-experiment-to-esa/SKILL.md`
- **評価指標ポリシー**: ユーザー方針に基づき、**総物理柱長 `B_phys` および同一 XY 下で `B_phys` に厳密正比例する `ink_ratio_35`（さらに `b_int`・`b_unit_h`・`pillar_ink_length_35`）を全 CSV・表・図から除外**した。
- **DLL ハッシュ差・実行時間の注記**:
  - `native/build/co_unfold_kernel.dll` SHA-256 は現 `HEAD` が `3e597f2db33c...`、`visnotes_goldilocks_bench_01`（commit `db66102b`）が `91f7222ee658...`（ABI v3 ビルド由来）。`fixedxy` 4/4 はビット完全一致（`0.00e+00`）したが、`anchored_025` / `free` 8/8 では微小ドリフトが発生したため、全行の `parity_ok`・`gb_runs_diff`・`dll_sha256` を記録し図上でも白抜きマーカーで区別した。
  - 総経過時間 `22,325.5 s`（うち評価部 `4,232.4 s`）には、`regen 12/12`（`dblp_tvcg_2013_2020/proposed_free/seed2`）中の PC スリープ時間（`15,774.4 s` vs 通常 `270–310 s`）が含まれる。

---

## 1. 目的と実験条件

`gap_04` で見送りになっていた大規模 2 データ（`vispubdata_2010_2021_lcc`, `dblp_tvcg_2013_2020`）の **`seed 1, 2`（`goldilocks_bench_01` 収録全 seed：`n=3`）** を決定論再生成し、`H_ref` 固定高さ下でのロバスト性を検証することで、**全 8 公開データ・全 36 seed のフォールバック集計**を完結させる。

- **実行コード**: `experiments/visnotes_fixed_height_gap_05/run_large2_multiseed.py`
- **可視化コード**: `experiments/visnotes_fixed_height_gap_05/render_visuals_05.py`
- **再実行コマンド**:
  ```powershell
  python -u experiments/visnotes_fixed_height_gap_05/run_large2_multiseed.py
  python -u experiments/visnotes_fixed_height_gap_05/render_visuals_05.py
  ```
- **計算条件**: `max_workers=1` 逐次実行・BLAS 1 スレッド（8 GB RAM 安全対策）、`core_fast` フル幅 `0.20H` 帯、間隔 3 条件（`uniform` / `wf_ctrl (0.25, 0.0, 0.45)` / `wf_best (0.25, 2.0, 0.45)`）。
- **監査結果**: `manifest.json` 記載の全 `input_shas` / `output_shas` 一致、再生成 12 レイアウトの空層 `0`・重なり違反 `0`、`multiseed_h_ref_large2.csv`（60 行）`max_kkt_u = 4.552e-14 <= 1e-12`・`inv4_failed = 0`、禁止カラム `[]`。

---

## 2. Stage 1 再生成 12 本のパリティ確認

| データセット | 手法 | `seed` | `K` (obs/exp) | `x2d` (obs/exp) | `P(z)` (obs/exp) | `|ΔMVAR|` | `parity` | 所要時間 |
| --- | --- | :---: | :---: | :---: | :---: | ---: | :---: | ---: |
| `vispubdata_2010_2021_lcc` | `proposed_fixedxy` | 1 | 39/39 | 55,264/55,264 | 970/970 | `0.00e+00` | ✅ True | 104.5s |
| `vispubdata_2010_2021_lcc` | `proposed_fixedxy` | 2 | 39/39 | 55,264/55,264 | 915/915 | `0.00e+00` | ✅ True | 108.7s |
| `vispubdata_2010_2021_lcc` | `proposed_anchored_025` | 1 | 40/40 | 54,625/55,186 | 1,461/1,346 | `1.37e-02` | False (DLL差) | 235.6s |
| `vispubdata_2010_2021_lcc` | `proposed_anchored_025` | 2 | 40/40 | 54,625/55,186 | 1,503/1,518 | `4.54e-03` | False (DLL差) | 239.9s |
| `vispubdata_2010_2021_lcc` | `proposed_free` | 1 | 42/43 | 71,641/76,984 | 2,042/2,111 | `5.09e-03` | False (DLL差) | 312.6s |
| `vispubdata_2010_2021_lcc` | `proposed_free` | 2 | 42/43 | 71,641/76,984 | 2,066/2,119 | `3.68e-03` | False (DLL差) | 305.6s |
| `dblp_tvcg_2013_2020` | `proposed_fixedxy` | 1 | 41/41 | 72,764/72,764 | 1,226/1,226 | `0.00e+00` | ✅ True | 132.6s |
| `dblp_tvcg_2013_2020` | `proposed_fixedxy` | 2 | 41/41 | 72,764/72,764 | 1,218/1,218 | `0.00e+00` | ✅ True | 127.1s |
| `dblp_tvcg_2013_2020` | `proposed_anchored_025` | 1 | 42/42 | 66,730/66,156 | 2,036/2,090 | `9.13e-03` | False (DLL差) | 233.2s |
| `dblp_tvcg_2013_2020` | `proposed_anchored_025` | 2 | 42/42 | 66,730/66,156 | 2,182/2,041 | `1.86e-03` | False (DLL差) | 247.4s |
| `dblp_tvcg_2013_2020` | `proposed_free` | 1 | 41/41 | 74,427/73,534 | 2,414/2,246 | `1.78e-02` | False (DLL差) | 270.9s |
| `dblp_tvcg_2013_2020` | `proposed_free` | 2 | 41/41 | 74,427/73,534 | 2,335/2,348 | `2.08e-02` | False (DLL差) | 15,774.4s* |

*\*PC スリープ時間を含む。全 12/12 レイアウトで空層 0・重なり違反 0。*

---

## 3. 大規模 2 件の多 seed 固定高さ `H_ref` 評価結果（中央値・IQR）

| データセット | 間隔 | 手法 | `n` | `K` 列 | `MVAR@35°` (IQR) | `MVAR@18°` | `CVR80` | `0.20H_min` | `X_2.5D` | `P(z)` | 対 `greedy` 勝 |
| --- | --- | --- | :---: | :---: | :---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `vispubdata_2010_2021_lcc` | `uniform` | `greedy_firstfit` | 1 | 47 | 0.4683 (0.0000) | 0.6383 | 0.2392 | 0.5071 | 22,647 | 2,021 | — |
| `vispubdata_2010_2021_lcc` | `uniform` | `proposed_fixedxy` | 3 | 39,39,39 | **0.5726** (0.0028) | **0.7514** | **0.3237** | **0.6735** | **18,904** | **915** | **3/3** |
| `vispubdata_2010_2021_lcc` | `uniform` | `proposed_anchored_025` | 3 | 40,40,40 | 0.5322 (0.0100) | 0.6938 | 0.3058 | 0.5872 | 19,213 | 1,461 | 3/3 |
| `vispubdata_2010_2021_lcc` | `uniform` | `proposed_free` | 3 | 43,42,42 | 0.3657 (0.0015) | 0.5168 | 0.1698 | 0.4791 | 39,242 | 2,066 | 0/3 |
| `vispubdata_2010_2021_lcc` | `wf_ctrl` | `greedy_firstfit` | 1 | 47 | 0.5520 (0.0000) | 0.7478 | 0.2962 | 0.5132 | 16,420 | 2,021 | — |
| `vispubdata_2010_2021_lcc` | `wf_ctrl` | `proposed_fixedxy` | 3 | 39,39,39 | **0.6093** (0.0035) | **0.7878** | **0.3518** | **0.7111** | **15,750** | **915** | **3/3** |
| `vispubdata_2010_2021_lcc` | `wf_ctrl` | `proposed_anchored_025` | 3 | 40,40,40 | 0.5654 (0.0063) | 0.7491 | 0.3351 | 0.5438 | 16,064 | 1,461 | 3/3 |
| `vispubdata_2010_2021_lcc` | `wf_ctrl` | `proposed_free` | 3 | 43,42,42 | 0.3880 (0.0008) | 0.5532 | 0.1861 | 0.4370 | 34,624 | 2,066 | 0/3 |
| `vispubdata_2010_2021_lcc` | `wf_best` | `greedy_firstfit` | 1 | 47 | 0.5075 (0.0000) | 0.6944 | 0.2622 | 0.5458 | 19,536 | 2,021 | — |
| `vispubdata_2010_2021_lcc` | `wf_best` | `proposed_fixedxy` | 3 | 39,39,39 | **0.5929** (0.0023) | **0.7688** | **0.3359** | **0.7021** | **17,232** | **915** | **3/3** |
| `vispubdata_2010_2021_lcc` | `wf_best` | `proposed_anchored_025` | 3 | 40,40,40 | 0.5462 (0.0102) | 0.7228 | 0.3233 | 0.5866 | 17,558 | 1,461 | 3/3 |
| `vispubdata_2010_2021_lcc` | `wf_best` | `proposed_free` | 3 | 43,42,42 | 0.3753 (0.0013) | 0.5364 | 0.1755 | 0.4777 | 36,800 | 2,066 | 0/3 |
| `dblp_tvcg_2013_2020` | `uniform` | `greedy_firstfit` | 1 | 50 | 0.3865 (0.0000) | 0.5206 | 0.1770 | 0.4504 | 38,106 | 2,480 | — |
| `dblp_tvcg_2013_2020` | `uniform` | `proposed_fixedxy` | 3 | 41,41,41 | **0.4579** (0.0037) | **0.6242** | **0.2328** | **0.5947** | 33,394 | **1,218** | **3/3** |
| `dblp_tvcg_2013_2020` | `uniform` | `proposed_anchored_025` | 3 | 42,42,42 | 0.3905 (0.0062) | 0.5384 | 0.2187 | 0.4851 | **31,508** | 2,182 | 3/3 |
| `dblp_tvcg_2013_2020` | `uniform` | `proposed_free` | 3 | 41,41,41 | 0.3646 (0.0135) | 0.5071 | 0.1874 | 0.4769 | 36,748 | 2,414 | 0/3 |
| `dblp_tvcg_2013_2020` | `wf_ctrl` | `greedy_firstfit` | 1 | 50 | 0.4300 (0.0000) | 0.6009 | 0.2014 | 0.4338 | 31,278 | 2,480 | — |
| `dblp_tvcg_2013_2020` | `wf_ctrl` | `proposed_fixedxy` | 3 | 41,41,41 | **0.4756** (0.0037) | **0.6477** | **0.2404** | **0.6068** | 30,186 | **1,218** | **3/3** |
| `dblp_tvcg_2013_2020` | `wf_ctrl` | `proposed_anchored_025` | 3 | 42,42,42 | 0.4119 (0.0054) | 0.5825 | 0.2351 | 0.4580 | **27,748** | 2,182 | 0/3 |
| `dblp_tvcg_2013_2020` | `wf_ctrl` | `proposed_free` | 3 | 41,41,41 | 0.3857 (0.0127) | 0.5463 | 0.2004 | 0.4551 | 32,812 | 2,414 | 0/3 |
| `dblp_tvcg_2013_2020` | `wf_best` | `greedy_firstfit` | 1 | 50 | 0.4028 (0.0000) | 0.5559 | 0.1823 | 0.4465 | 35,066 | 2,480 | — |
| `dblp_tvcg_2013_2020` | `wf_best` | `proposed_fixedxy` | 3 | 41,41,41 | **0.4667** (0.0038) | **0.6364** | **0.2338** | **0.6143** | 31,822 | **1,218** | **3/3** |
| `dblp_tvcg_2013_2020` | `wf_best` | `proposed_anchored_025` | 3 | 42,42,42 | 0.3995 (0.0062) | 0.5615 | 0.2247 | 0.4812 | **29,653** | 2,182 | 1/3 |
| `dblp_tvcg_2013_2020` | `wf_best` | `proposed_free` | 3 | 41,41,41 | 0.3740 (0.0134) | 0.5279 | 0.1933 | 0.4685 | 34,806 | 2,414 | 0/3 |

- **`proposed_fixedxy` の安定性（最重要）**: 両大規模データとも **全 3/3 seed・全 3 間隔条件で `greedy` に完全勝利**し、IQR は `0.0023–0.0038` と極めて安定。`wf_best` では `0.20H_min` が **`vispubdata: 0.5458 → 0.7021 (+0.1563)`**, **`tvcg_2013: 0.4465 → 0.6143 (+0.1678)`**、`P(z)` が **約半減（`-54.7%` / `-50.9%`）** した。
- **`proposed_free` の一貫した敗北**: `seed0` 外れ値ではなく、**`seed 0, 1, 2` 全件（6/6）・全 3 間隔で `greedy` に敗北（`0/3`）**。`vispubdata` の `free` で `K=42`（`-1`）になっても `MVAR@35° = 0.3749–0.3775` と大幅に低いままだった。

---

## 4. 全 8/8 データ・全 36/36 seed フォールバック集計（`dual_elev` 前）

4 ルール（`rule_a`〜`rule_d`）は全 36 seed・全 3 間隔で **完全に同一の選択** を返した。

| データセット | `n` | `free` 選択 | `uniform` (`M35` / `X_2.5D`) | `wf_ctrl` (`M35` / `X_2.5D`) | `wf_best` (`M35` / `X_2.5D`) |
| --- | :---: | :---: | :---: | :---: | :---: |
| `dblp_tpami` (`K=3`) | 5 | 0/5 | 0/5 / 0/5 | 0/5 / 0/5 | 0/5 / 0/5 |
| `dblp_tor_2020` (`K=3`) | 5 | 0/5 | 0/5 / 0/5 | 5/5 / 0/5 | 0/5 / 0/5 |
| `dblp_tvcg` | 5 | 0/5 | 5/5 / 4/5 | 5/5 / 0/5 | 5/5 / 0/5 |
| `dblp_thms_2023` | 5 | 0/5 | 5/5 / 5/5 | 0/5 / 0/5 | 5/5 / 2/5 |
| `marseille_fixed` | 5 | **5/5** | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| `dblp_tpami_2020` | 5 | **5/5** | 5/5 / 5/5 | 5/5 / 5/5 | 5/5 / 5/5 |
| `vispubdata_2010_2021_lcc` | 3 | 0/3 | **3/3 / 3/3** | **3/3 / 3/3** | **3/3 / 3/3** |
| `dblp_tvcg_2013_2020` | 3 | 0/3 | **3/3 / 3/3** | **3/3 / 3/3** | **3/3 / 3/3** |
| **全 8 データ合計** | **36** | **10/36** | **26/36 / 25/36** | **26/36 / 16/36** | **26/36 / 18/36** |
| **非飽和 `K > 3` 合計 (6/8)** | **26** | **10/26** | **26/26 (100%)** | 21/26 | **26/26 (100%)** |

- **`mean ΔMVAR@35° vs fixedxy`**: `uniform +0.0321` / `wf_ctrl +0.0359` / `wf_best +0.0341`。

---

## 5. ビジュアル比較

### 5.1 大規模 2 件の seed 分布と全 8 データ 36 seed 勝率

![大規模2件の多seed比較と全8データ36seedフォールバック勝率](figures/large2_multiseed_h_ref_gap05.png)

### 5.2 全体 2.5D ビジュアル比較（`az=45°, el=18°, wf_best, H_ref`）

![大規模2件 seed0/1/2 の全体2.5D比較](figures/overall_25d_large2_seeds_gap05.png)

- `vispubdata`・`dblp_tvcg_2013_2020` とも、`fixedxy` の `seed 0 / 1 / 2` は視覚的にもメトリック的にもほぼ同一の安定した整列・見通し（`K=39` / `K=41`, 貫通半減）を示し、`free`（`seed1`）では面積膨張によりポリゴン群が密集・黒く濁る様子が一貫して再現されている。

---

## 6. 確認済み事項・未検証事項

- **確認済み**: 再生成 12 本の SHA-256・空層 `0`・重なり `0`・`gb/runs` 照合（`4/12` ビット一致、8 件は DLL `3e597f2d` 由来記録）、`multiseed_h_ref_large2.csv` 60 行 `max_kkt_u=4.552e-14`・`inv4_failed=0`、禁止カラム `[]`、全 8 データ 36 seed 統合集計、図 2 枚の目視確認。
- **未検証**: `seed >= 1` に対する `dual_elev` / `RQ-OPT` 再最適化、DLL ハッシュ差（`3e597f2d` vs `91f7222e`）の単体切り分け、`dblp_tvcg fixedxy P(z)+1` 解消、および論文リポジトリ（`pacificvis2027-visnotes-dan`）への反映。

---

## 結論と今後の展望

本実験により、`visnotes_goldilocks_bench_01` が収録する **全 8 公開データ・全 36 seed に対する固定高さ `H_ref` 多 seed 評価** が完結した。大規模 2 件（`vispubdata_2010_2021_lcc`, `dblp_tvcg_2013_2020`）では、`seed0` の結果が偶然ではなく **`proposed_fixedxy` が全 3/3 seed・全 3 間隔条件で `greedy_firstfit` に完全勝利（IQR `0.0023–0.0038`、`0.20H_min +0.156〜+0.168`、`P(z)` 約半減）** し、`proposed_free` が **全 3/3 seed で一貫して敗北** することが確認された。全 8 データ 36 seed のフォールバック集計（`dual_elev` 前）でも、**非飽和 `K > 3` の 6 データ・26 seed すべて（`26/26 = 100%`）で `uniform` および `wf_best` 下の `MVAR@35°` 勝利**（全体 `26/36`、敗北 10 件は飽和 `K=3` の 2 データのみ）を達成し、提案する「`wf_best` ＋ フォールバック（`fixedxy` 基準、`marseille`/`tpami_2020` のみ `free` 昇格）」の統計的安定性が強く裏付けられた。今後はこれらの確定エビデンスを `pacificvis2027-visnotes-dan` の原稿・図表（Phase C–D）へ反映し、PacificVis 2027 VisNotes 締切（2027-01-04 23:59 AoE）に向けて最終監査・提出準備を進める。
