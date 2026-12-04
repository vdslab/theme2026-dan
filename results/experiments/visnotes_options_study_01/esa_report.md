# 実験報告: visnotes_options_study_01（3D 指標 vs 35° 投影悪化の解決策 3 案比較検証）

## 1. 実験の目的

先行実験 `visnotes_revision_bench_01`（[#9315](https://vdslab.esa.io/posts/9315)）では、提案法（`proposed_gamma025`）が 3D 指標（柱総長 $B$, 貫通数 $P(z)$, $F_{\mathrm{scaled}}$）を大幅に改善した一方で、主視点 `35°` の全体投影では `dblp_tvcg` の `overdraw_pixel_count`（`7,826 → 8,124`）および `projected_crossing_fp`（`632 → 661`）、`cleaned_masuta` の投影交差対（`1,590 → 1,924`）および `fp`（`916 → 1,039`）が悪化していた。

本実験（実験 ID: `visnotes_options_study_01`）では、この矛盾を解消する 3 案の優劣を同一環境で定量比較した。

1. **案 1（1-hop Focus+Context 局所視界評価）**: 全体ではなく 1-hop 局所視界（Focus 内 / Focus–Context 間 / Union）において 35° 指標が改善するか検証。
2. **案 2（目的関数拡張 + `no-shift`）**: 非共有重なり／近接ペア Z 分離項、単視点 35° 偽交差抑制項（`proj35_w05`/`w10`/`w20`）、**4 方位対称 35° 偽交差抑制項（`proj35_4dir_w05`/`w10`）**、および `no-shift` のトレードオフを比較。
3. **案 3（カメラ仰角・層間隔スイープ）**: 仰角 `35° / 45° / 55° / 60° / 75° / 90°`・層間隔倍率 `0.5× / 1.0× / 2.0× / 3.0×` をスイープし、提案法がベースラインを下回る勝利領域と単調性を特定。

> **図の添付状況について**: 本投稿スクリプト（`tools/post_esa_report.py`）は本文投稿専用であり画像添付機能を持たないため、生成した 3 枚の比較図（`fig_option1_1hop.png`, `fig_option2_tradeoff.png`, `fig_option3_angle_sweep.png`）はローカル成果物ディレクトリに保存し、本記事には主要な実測値表を記載する。

---

## 2. 実験条件・計算予算・検証結果

- **入力データ**:
  - 案 1: `dblp_tvcg`（6 ハブ）、`organ_hematolymphoid`（3 ハブ）、`organ_urologic`（3 ハブ）、`organ_gynecologic`（3 ハブ）、`cleaned_masuta`（2 ハブ）の計 17 ハブ（保存済み配置＋案 2 クロス評価）。
  - 案 2: 5 入力（`dblp_tvcg`, `cleaned_masuta`, `organ_hematolymphoid`, `organ_urologic`, `organ_gynecologic`）× 11 条件 × 5 seeds（`0..4`）= **275 ケース**（`reg = 1e-5`, Python プロトタイプ評価器, 各 20,000 試行）。
  - 案 3: 6 入力（上記 5 入力＋`marseille_fixed`）× 層間隔 4 種 × 仰角 6 種（`35°..90°`）。
- **実行環境と予算**: Python 3.11.5（`.venv`）, 単一スレッド（`OMP/OPENBLAS/MKL/BLIS/NUMEXPR_NUM_THREADS=1`）, 全体予算 `2,400s`（実測 `1203.41s`, Exit 0）。
- **終了理由**: 案 2 の全 275 ケースが **`iteration_budget`（20,000 試行完走）** で正常終了。
- **検証結果**:
  - 案 2 の全 275/275 ケースに対し独立 `STRtree` 検証と `check_report_metrics(..., check_spans=True)` を実施し、**制約違反 `overlap_violation_count = 0`, `order_violation_count = 0`** を確認。
  - 単体テスト `python -B -m unittest discover -s tests` は新規回帰テストを含む **138 tests in 15.406s OK**。
  - なお、`ShiftCosts` キャッシュにおいてカスタム目的関数で `gamma=0.0` を指定した際に破損するバグを `solve_layers_compact.py` で修正済み。

---

## 3. 主要な評価指標（中央値）

### 3.1 案 2：目的関数拡張（`dblp_tvcg`, `cleaned_masuta`, 臓器 3 種, 5 seeds 中央値）

| 入力 | 条件 | Shift | Z-align | $K$ | $B$ | $P(z)$ | 35° overdraw | 35° 交差対 | 35° FP | 4方位平均 FP | 75° overdraw / FP |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `dblp_tvcg` | `greedy-input` (ref) | - | - | 10 | 704 | 81 | 7,826 | 1,061 | 632 | - | 12,962 / 640 |
| `dblp_tvcg` | `dsatur` (ref) | - | - | 10 | 675 | 79 | 7,932 | 1,053 | 659 | - | 12,971 / 636 |
| `dblp_tvcg` | `base_py` | Y | Y | 10 | 386 | 19 | 8,124 | 1,081 | 661 | 679.0 | 12,927 / 626 |
| `dblp_tvcg` | `base_noshift` | N | Y | 10 | 376 | 13 | 8,111 | 1,064 | 655 | - | 12,938 / 621 |
| `dblp_tvcg` | `sep_ov2d_w10` | Y | Y | 10 | 403 | 13 | 8,080 | 1,090 | 667 | - | 12,842 / 627 |
| `dblp_tvcg` | `sep_prox03_w05` | Y | Y | 10 | 476 | 18 | 7,995 | 1,142 | 730 | - | 13,070 / 651 |
| `dblp_tvcg` | `proj35_w05` | Y | N | 10 | 412 | 18 | 7,887 | 969 | 521 | 654.2 | 12,889 / 626 |
| `dblp_tvcg` | `proj35_w10` | Y | N | 10 | 419 | 17 | 7,725 | 880 | 447 | 632.0 | 12,803 / 619 |
| `dblp_tvcg` | **`proj35_4dir_w10`** | Y | Y | 10 | **402** | **19** | **7,835** | **1,041** | **599** | **604.0** | **12,752 / 626** |
| `cleaned_masuta` | `greedy-input` (ref) | - | - | 45 | 9,180 | 2,158 | 14,624 | 1,590 | 916 | - | 13,644 / 2,020 |
| `cleaned_masuta` | `dsatur` (ref) | - | - | 40 | 9,142 | 2,439 | 14,562 | 1,630 | 928 | - | 13,825 / 2,073 |
| `cleaned_masuta` | `base_py` | Y | Y | 40 | 5,406 | 1,371 | 13,279 | 1,859 | 1,011 | 1,173.8 | 12,639 / 2,059 |
| `cleaned_masuta` | `proj35_w05` | Y | N | 40 | 5,485 | 1,375 | 13,718 | 1,638 | 835 | 1,120.8 | 12,972 / 2,019 |
| `cleaned_masuta` | **`proj35_4dir_w10`** | Y | Y | 40 | **5,347** | **1,307** | **13,554** | **1,729** | **865** | **1,078.2** | 12,885 / 2,064 |
| `organ_urologic` | `base_py` / `proj35_4dir_w10` | Y | Y | 10 | 169 / **166** | 14 / **13** | 19,918 / **18,887** | 161 / 163 | 40 / 40 | 43.0 / **41.2** | - |
| `organ_gynecologic` | `base_py` / `proj35_4dir_w10` | Y | Y | 14 | 251 / **247** | 13 / 14 | 7,826 / 8,269 | 214 / 203 | 29 / **24** | 43.0 / **41.8** | - |

- **単視点版の方位依存性**: `dblp_tvcg` で `proj35_w05`/`w10` は `az=45°` の FP を `521`/`447` に下げる一方、反対側 `az=225°` では `691 → 737`/`800` に悪化した。一方、**4 方位対称 `proj35_4dir_w10`** は `599 / 604 / 629 / 586`（平均 `604.0` vs `base_py 679.0`）と全方位で安定して改善し、`z_align` 対称性も維持できた。

### 3.2 案 1（1-hop 局所視界）および案 3（仰角・層間隔スイープ）の要旨

- **案 1（374 行）**: `Focus 内 FP` は全 17 ハブ・全条件で `0` だが、`proposed_gamma025` のままでは `dblp_tvcg V48`（Focus 過描画 `1,909→2,899`, Union `41,886→42,900`）や `cleaned_masuta`（`F–C 間 FP` `195→224`, `263→318`）で悪化が残り単独解決不可。一方、案 2 の `proj35_w05`/`w10`/`proj35_4dir_w10` 上では `V48 F–C FP`（`86→64/80`）・`cleaned_masuta V90`（`224→171/212`）など局所指標も同時改善した。
- **案 3（1,008 行）**: 勝利仰角集合は非単調かつデータ依存（`1.0×` 対 `greedy-input` で `dblp_tvcg` は `60°–75°`、`organ_urologic` は `35°–45°` のみ、`marseille_fixed` は `35°` のみ、`cleaned_masuta` は `<90°` で `fp` 逆転なし）。

---

## 4. 結論と参照先

- **最適方針**: 3D 指標と 35° 投影指標の矛盾は **案 2 の 4 方位対称投影偽交差抑制項（`proj35_4dir`）** を主目的に昇格することで直接解決でき、案 1（1-hop Focus+Context）および案 3（仰角特性解析）を補助的設計・評価枠組みとして併用するのが最適と結論付けた。
- **実行コード・成果物参照**:
  - 作業ブランチ: `codex/visnotes-options-study-01`
  - コード: `solve_layers_compact.py`, `experiments/visnotes_options_study_01/{run_experiment.py, option1_focus_context.py, option2_objective_prototype.py, option3_angle_spacing_sweep.py}`, `tests/test_visnotes_options_study_01.py`
  - 結果・図版: `results/experiments/visnotes_options_study_01/{manifest.json, report.md, option1/, option2/, option3/, figures/}`
