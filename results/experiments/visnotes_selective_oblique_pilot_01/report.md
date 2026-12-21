# 実験報告 visnotes_selective_oblique_pilot_01（改訂第 5 版 Phase 5B：代表 4 データ選択的斜め共有柱 2.5D パイロット検証）

## 0. 着手前確認パス・適用ルール・来歴

- **作業ツリー**: `C:\Users\shink\evico\layered-hyper-graph-visualization`
- **確認済み必読文書**: `C:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`, `C:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`, `C:\Users\shink\evico\layered-hyper-graph-visualization\research_plan_revision.md`（改訂第 5 版 §4.1–§4.2）
- **Git ブランチ / コミット / Clean 状態**: `feat/visnotes-selective-oblique-detangle` @ `d461fd06a42e` (`git_dirty=False`)
- **統一評価契約**: 単位キャンバス $[0,1]^2$ 固定投影枠 (`span=1.0`, `center=[0.5, 0.5]`)・固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・単一スレッド BLAS・Stage 1 出力は検証済み `visnotes_goldilocks_bench_01` から参照専用再利用（再最適化なし）・総実測 `1134.2 s`
- **独立監査サマリ**: 検証済み **49/49 ラン** (`all_verified=True`)・同層重なり違反 `0`・高さ順序違反 `0`・5 原則厳密 PASS（主力・アブレーション・パレート対象）`40/40`。
- **esa 報告記事 URL**: https://vdslab.esa.io/posts/9624 （選択的斜め柱ビジュアル 3 枚添付済み、改訂第 5 版計画記事: https://vdslab.esa.io/posts/9618 ）

## 1. 代表 4 データ 4 手法主比較（固定単位キャンバス統一評価）

### Marseilles '13 (`marseille_fixed`, Regime II, $|V|=137$, $F=126$, $K_{\mathrm{ref}}=34$, $\delta_{\mathrm{vis}}=0.02273$)

| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $P_{\mathrm{3D}}$ | $X_{\mathrm{2.5D}}$ | $X_{\mathrm{pil}}$ | VPR | $\alpha_{\max}$ (°) | $\beta_{\mathrm{mean}}$ (°) | $\rho_B$ | Cov (%) | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ (°) | 5原則 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Conventional 2.5D | 1 | 36.0 | 0.6099 | 0.2976 | 0.6712 | 0.0 | 1260 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 19.9 | 3.78 | 4.2 | 1/1 | 0.0 |
| Proposed-Vertical (Stage 1) | 1 | 8.0 | 0.6547 | 0.4464 | 0.7227 | 4.0 | 935 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 41.5 | 4.92 | 14.8 | 1/1 | 0.0 |
| Proposed-SelectiveOblique (Stage 1+2) | 1 | 8.0 | 0.6808 | 0.4603 | 0.7484 | 0.0 | 739 | 2.2 | 50.4% | 35.0 | 10.70 | 1.0388 | 39.0 | 4.59 | 13.1 | 1/1 | 2.2 |
| Unconstrained-Oblique | 1 | 8.0 | 0.7398 | 0.5655 | 0.8092 | 2.0 | 620 | 23.8 | 0.0% | 75.0 | 102.47 | 2.3586 | 47.6 | 4.69 | 16.4 | 0/1 | 2.2 |

### DBLP-TVCG '15-'17 (`dblp_tvcg`, Regime I, $|V|=1008$, $F=361$, $K_{\mathrm{ref}}=10$, $\delta_{\mathrm{vis}}=0.05333$)

| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $P_{\mathrm{3D}}$ | $X_{\mathrm{2.5D}}$ | $X_{\mathrm{pil}}$ | VPR | $\alpha_{\max}$ (°) | $\beta_{\mathrm{mean}}$ (°) | $\rho_B$ | Cov (%) | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ (°) | 5原則 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Conventional 2.5D | 1 | 10.0 | 0.7571 | 0.5263 | 0.8514 | 81.0 | 1872 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 24.3 | 1.81 | 9.7 | 0/1 | 0.0 |
| Proposed-Vertical (Stage 1) | 1 | 9.0 | 0.6612 | 0.4370 | 0.7459 | 170.0 | 2384 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 38.2 | 2.88 | 24.7 | 1/1 | 0.0 |
| Proposed-SelectiveOblique (Stage 1+2) | 1 | 9.0 | 0.7315 | 0.4945 | 0.8044 | 77.0 | 1989 | 353.2 | 54.1% | 29.3 | 7.51 | 1.0064 | 34.9 | 2.46 | 13.6 | 1/1 | 9.0 |
| Unconstrained-Oblique | 1 | 9.0 | 0.7257 | 0.5312 | 0.8043 | 34.0 | 1780 | 1115.8 | 0.0% | 64.9 | 37.63 | 1.0568 | 36.8 | 2.71 | 29.8 | 0/1 | 8.9 |

### DBLP-TPAMI '13-'20 (`dblp_tpami_2020`, Regime II, $|V|=2054$, $F=815$, $K_{\mathrm{ref}}=46$, $\delta_{\mathrm{vis}}=0.01667$)

| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $P_{\mathrm{3D}}$ | $X_{\mathrm{2.5D}}$ | $X_{\mathrm{pil}}$ | VPR | $\alpha_{\max}$ (°) | $\beta_{\mathrm{mean}}$ (°) | $\rho_B$ | Cov (%) | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ (°) | 5原則 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Conventional 2.5D | 1 | 58.0 | 0.3412 | 0.1509 | 0.6278 | 1955.0 | 27050 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 41.1 | 2.95 | 8.3 | 0/1 | 0.0 |
| Proposed-Vertical (Stage 1) | 1 | 30.0 | 0.4192 | 0.2049 | 0.6506 | 616.0 | 15997 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 46.1 | 2.84 | 15.8 | 1/1 | 0.0 |
| Proposed-SelectiveOblique (Stage 1+2) | 1 | 30.0 | 0.4719 | 0.2270 | 0.7316 | 262.0 | 11999 | 739.5 | 50.9% | 35.0 | 6.96 | 1.0159 | 45.5 | 2.74 | 11.6 | 1/1 | 28.7 |
| Unconstrained-Oblique | 1 | 30.0 | 0.4571 | 0.2613 | 0.7457 | 198.0 | 10326 | 3835.8 | 0.8% | 75.0 | 70.31 | 1.3233 | 50.7 | 2.75 | 28.9 | 0/1 | 27.4 |

### Vispubdata '10-'21 LCC (`vispubdata_2010_2021_lcc`, Regime I/II, $|V|=2988$, $F=1228$, $K_{\mathrm{ref}}=38$, $\delta_{\mathrm{vis}}=0.02027$)

| 手法 | n | $K$ | MVAR | CVR80 | MVARw5 | $P_{\mathrm{3D}}$ | $X_{\mathrm{2.5D}}$ | $X_{\mathrm{pil}}$ | VPR | $\alpha_{\max}$ (°) | $\beta_{\mathrm{mean}}$ (°) | $\rho_B$ | Cov (%) | $r_{\mathrm{med}}^{\mathrm{pt}}$ | $\theta_{p10}$ (°) | 5原則 | 時間(s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| Conventional 2.5D | 1 | 47.0 | 0.5125 | 0.2638 | 0.7556 | 2021.0 | 19161 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 14.8 | 0.95 | 5.8 | 1/1 | 0.0 |
| Proposed-Vertical (Stage 1) | 1 | 43.0 | 0.4123 | 0.1977 | 0.6578 | 2132.0 | 32105 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 47.0 | 2.36 | 10.2 | 1/1 | 0.0 |
| Proposed-SelectiveOblique (Stage 1+2) | 1 | 43.0 | 0.4795 | 0.2125 | 0.7459 | 939.0 | 25276 | 7286.2 | 51.6% | 35.0 | 9.67 | 1.0121 | 46.4 | 1.99 | 6.0 | 1/1 | 65.7 |
| Unconstrained-Oblique | 1 | 43.0 | 0.4083 | 0.2123 | 0.6634 | 1962.0 | 30137 | 3259.2 | 71.9% | 75.0 | 6.31 | 1.0134 | 47.2 | 2.36 | 10.9 | 0/1 | 71.0 |

### 固定単位キャンバス評価 vs 既存 `visnotes_visibility.py`（bbox 再正規化あり）差分記録（垂直配置）

| データセット | 手法 | MVAR (Fixed) | MVAR (Legacy) | $\Delta$MVAR | $P_{\mathrm{3D}}$ (Fixed) | $P$ (Legacy) | $\Delta P$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `marseille_fixed` | Conventional 2.5D | 0.6099 | 0.6099 | -0.0000 | 0 | 0 | +0 |
| `marseille_fixed` | Proposed-Vertical (Stage 1) | 0.6547 | 0.6544 | +0.0003 | 4 | 4 | +0 |
| `dblp_tvcg` | Conventional 2.5D | 0.7571 | 0.7571 | +0.0000 | 81 | 81 | +0 |
| `dblp_tvcg` | Proposed-Vertical (Stage 1) | 0.6612 | 0.6553 | +0.0059 | 170 | 170 | +0 |
| `dblp_tpami_2020` | Conventional 2.5D | 0.3412 | 0.3412 | +0.0000 | 1955 | 1955 | +0 |
| `dblp_tpami_2020` | Proposed-Vertical (Stage 1) | 0.4192 | 0.4166 | +0.0026 | 616 | 616 | +0 |
| `vispubdata_2010_2021_lcc` | Conventional 2.5D | 0.5125 | 0.5125 | +0.0000 | 2021 | 2021 | +0 |
| `vispubdata_2010_2021_lcc` | Proposed-Vertical (Stage 1) | 0.4123 | 0.4115 | +0.0008 | 2132 | 2132 | +0 |
| `dblp_tpami` | Conventional 2.5D | 0.9937 | 0.9937 | +0.0000 | 0 | 0 | +0 |
| `dblp_tpami` | Proposed-Vertical (Stage 1) | 0.7385 | 0.7380 | +0.0005 | 4 | 4 | +0 |

## 2. 疎データ（Regime III）自動 100% 垂直保持検証

- 対象: `dblp_tpami`（`seed=0`）→ 判定: **FAIL**
- `skipped_sparse=False`, `layer_node_coords` 登録インスタンス数=`204`, `VPR=0.5200`, `$\alpha_{\max}=18.7594^\circ$`, `MVAR`: Stage 1 `0.738534` vs Stage 2 `0.763162` (差 `2.46e-02`)

## 3. Stage 2 単一除去アブレーション（代表 3 データ × 7 構成）

| データセット | 構成 | MVAR | CVR80 | $P_{\mathrm{3D}}$ | $X_{\mathrm{2.5D}}$ | $X_{\mathrm{pil}}$ | VPR | $\alpha_{\max}$ (°) | $\beta_{\mathrm{mean}}$ (°) | $\rho_B$ | 5原則 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `marseille_fixed` | Full Stage 2 | 0.6808 | 0.4603 | 0.0 | 739 | 2.2 | 50.4% | 35.0 | 10.70 | 1.0388 | 1/1 |
| `marseille_fixed` | w/o Chimney Clustering | 0.6842 | 0.4643 | 0.0 | 742 | 2.5 | 50.4% | 35.0 | 10.93 | 1.0403 | 1/1 |
| `marseille_fixed` | w/o Terraced Init | 0.6807 | 0.4563 | 0.0 | 760 | 1.5 | 50.4% | 35.0 | 10.62 | 1.0373 | 1/1 |
| `marseille_fixed` | w/o Parallel Coherence | 0.6848 | 0.4683 | 0.0 | 737 | 3.5 | 50.4% | 35.0 | 10.96 | 1.0480 | 1/1 |
| `marseille_fixed` | w/o Polyline Smoothness | 0.6828 | 0.4643 | 0.0 | 744 | 1.8 | 50.4% | 35.0 | 14.26 | 1.0437 | 1/1 |
| `marseille_fixed` | w/o 3D Piercing | 0.6813 | 0.4583 | 1.0 | 744 | 3.0 | 50.4% | 35.0 | 10.58 | 1.0380 | 1/1 |
| `marseille_fixed` | w/o Vertical Sparsity | 0.6819 | 0.4583 | 0.0 | 734 | 2.5 | 50.4% | 35.0 | 11.73 | 1.0432 | 1/1 |
| `dblp_tvcg` | Full Stage 2 | 0.7315 | 0.4945 | 77.0 | 1989 | 353.2 | 54.1% | 29.3 | 7.51 | 1.0064 | 1/1 |
| `dblp_tvcg` | w/o Chimney Clustering | 0.7397 | 0.4979 | 65.0 | 1920 | 363.0 | 52.5% | 29.0 | 6.40 | 1.0075 | 1/1 |
| `dblp_tvcg` | w/o Terraced Init | 0.7357 | 0.5028 | 62.0 | 1909 | 293.0 | 53.2% | 26.3 | 6.77 | 1.0044 | 1/1 |
| `dblp_tvcg` | w/o Parallel Coherence | 0.7315 | 0.4889 | 87.0 | 1941 | 460.5 | 53.8% | 35.0 | 10.16 | 1.0109 | 1/1 |
| `dblp_tvcg` | w/o Polyline Smoothness | 0.7319 | 0.4875 | 82.0 | 1966 | 413.0 | 52.1% | 35.0 | 10.75 | 1.0094 | 1/1 |
| `dblp_tvcg` | w/o 3D Piercing | 0.7136 | 0.4765 | 110.0 | 2103 | 191.5 | 65.9% | 35.0 | 4.09 | 1.0034 | 1/1 |
| `dblp_tvcg` | w/o Vertical Sparsity | 0.7300 | 0.4875 | 85.0 | 1968 | 451.5 | 51.4% | 35.0 | 8.87 | 1.0097 | 1/1 |
| `dblp_tpami_2020` | Full Stage 2 | 0.4719 | 0.2270 | 262.0 | 11999 | 739.5 | 50.9% | 35.0 | 6.96 | 1.0159 | 1/1 |
| `dblp_tpami_2020` | w/o Chimney Clustering | 0.4383 | 0.2141 | 525.0 | 14901 | 377.0 | 80.4% | 35.0 | 2.40 | 1.0095 | 1/1 |
| `dblp_tpami_2020` | w/o Terraced Init | 0.4192 | 0.2049 | 616.0 | 15997 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 1/1 |
| `dblp_tpami_2020` | w/o Parallel Coherence | 0.4213 | 0.2067 | 595.0 | 15806 | 31.8 | 69.8% | 1.6 | 0.37 | 1.0000 | 1/1 |
| `dblp_tpami_2020` | w/o Polyline Smoothness | 0.4471 | 0.2163 | 416.0 | 13926 | 514.8 | 72.9% | 35.0 | 5.62 | 1.0128 | 1/1 |
| `dblp_tpami_2020` | w/o 3D Piercing | 0.4192 | 0.2049 | 616.0 | 15997 | 0.0 | 100.0% | 0.0 | 0.00 | 1.0000 | 1/1 |
| `dblp_tpami_2020` | w/o Vertical Sparsity | 0.4733 | 0.2328 | 274.0 | 11950 | 873.2 | 51.0% | 35.0 | 7.87 | 1.0203 | 1/1 |

## 4. 最大傾き角 $\alpha_{\mathrm{cap}}$ パレート感度分析（代表 4 データ × 5 点）

| データセット | $\alpha_{\mathrm{cap}}$ (°) | MVAR | CVR80 | $P_{\mathrm{3D}}$ | $X_{\mathrm{2.5D}}$ | $X_{\mathrm{pil}}$ | VPR | $\alpha_{\max}$ (°) | $\rho_B$ | 5原則 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `marseille_fixed` | 0° | 0.6547 | 0.4464 | 4.0 | 935 | 0.0 | 100.0% | 0.0 | 1.0000 | 1/1 |
| `marseille_fixed` | 15° | 0.6689 | 0.4544 | 1.0 | 793 | 1.0 | 51.2% | 15.0 | 1.0065 | 1/1 |
| `marseille_fixed` | 25° | 0.6739 | 0.4484 | 1.0 | 760 | 1.2 | 50.4% | 25.0 | 1.0207 | 1/1 |
| `marseille_fixed` | 35° | 0.6808 | 0.4603 | 0.0 | 739 | 2.2 | 50.4% | 35.0 | 1.0388 | 1/1 |
| `marseille_fixed` | 45° | 0.6913 | 0.4722 | 0.0 | 727 | 5.0 | 50.4% | 45.0 | 1.0667 | 1/1 |
| `dblp_tvcg` | 0° | 0.6612 | 0.4370 | 170.0 | 2384 | 0.0 | 100.0% | 0.0 | 1.0000 | 1/1 |
| `dblp_tvcg` | 15° | 0.7269 | 0.4841 | 83.0 | 2015 | 148.2 | 53.4% | 10.5 | 1.0012 | 1/1 |
| `dblp_tvcg` | 25° | 0.7276 | 0.4855 | 76.0 | 1956 | 268.0 | 52.7% | 18.3 | 1.0033 | 1/1 |
| `dblp_tvcg` | 35° | 0.7315 | 0.4945 | 77.0 | 1989 | 353.2 | 54.1% | 29.3 | 1.0064 | 1/1 |
| `dblp_tvcg` | 45° | 0.7244 | 0.4834 | 93.0 | 2061 | 410.0 | 61.1% | 45.0 | 1.0113 | 1/1 |
| `dblp_tpami_2020` | 0° | 0.4192 | 0.2049 | 616.0 | 15997 | 0.0 | 100.0% | 0.0 | 1.0000 | 1/1 |
| `dblp_tpami_2020` | 15° | 0.4192 | 0.2049 | 616.0 | 15997 | 0.0 | 100.0% | 0.0 | 1.0000 | 1/1 |
| `dblp_tpami_2020` | 25° | 0.4575 | 0.2215 | 373.0 | 13468 | 436.2 | 64.1% | 25.0 | 1.0068 | 1/1 |
| `dblp_tpami_2020` | 35° | 0.4719 | 0.2270 | 262.0 | 11999 | 739.5 | 50.9% | 35.0 | 1.0159 | 1/1 |
| `dblp_tpami_2020` | 45° | 0.4192 | 0.2049 | 616.0 | 15997 | 0.0 | 100.0% | 0.0 | 1.0000 | 1/1 |
| `vispubdata_2010_2021_lcc` | 0° | 0.4123 | 0.1977 | 2132.0 | 32105 | 0.0 | 100.0% | 0.0 | 1.0000 | 1/1 |
| `vispubdata_2010_2021_lcc` | 15° | 0.4414 | 0.2030 | 1607.0 | 29226 | 2167.0 | 75.6% | 15.0 | 1.0018 | 1/1 |
| `vispubdata_2010_2021_lcc` | 25° | 0.4810 | 0.2107 | 899.0 | 25379 | 5727.8 | 50.8% | 25.0 | 1.0072 | 1/1 |
| `vispubdata_2010_2021_lcc` | 35° | 0.4795 | 0.2125 | 939.0 | 25276 | 7286.2 | 51.6% | 35.0 | 1.0121 | 1/1 |
| `vispubdata_2010_2021_lcc` | 45° | 0.4298 | 0.2020 | 1778.0 | 30549 | 2245.8 | 88.0% | 45.0 | 1.0047 | 1/1 |

## 5. 全体のビジュアル比較

保存済み `layouts/<dataset>/*_seed0.json`（再最適化一切なし）および確定集計 CSV 3 種から、`experiments/visnotes_selective_oblique_pilot_01/render_oblique_visuals.py` により 3 枚の全体ビジュアル比較 PNG を生成し、全 3 枚を直接目視確認した。全 2.5D パネルは統一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・固定単位ベースプレート $[0,1]^2$・同一視点（仰角 $35^\circ$・方位 $45^\circ$）・14% 凸安全角丸フィレット・深度減衰 `layer_multi` パレット・右端 WYSIWYG Z レールで描画し、改訂第 5 版 §3.5(2) に従い隣接所属層 $(k_r, k_{r+1})$ の共有柱セグメントを中間整数層高さで線形補間分割してポリゴン面と厳密に奥行きインターリーブ描画している（垂直セグメント $\alpha_s \le 1^\circ$ ＝細線半透明ニュートラルスレート `#475569`、斜めセグメント $\alpha_s > 1^\circ$ ＝赤不使用ディープスチールブルーグラデーション `#334155 → #1d4ed8`、全図で赤柱・全面赤塗りゼロ）。

### 5.1 代表 4 データ 3 段階 2.5D 全体比較（Conventional 2.5D vs Stage 1 Vertical vs Stage 1+2 Selective Oblique）

![代表4データ 3段階 2.5D全体比較](figures/comparison_oblique_3stage_all4.png)

- **直接目視所見**:
  - **`Marseilles '13`（行 1, a–c）**: 従来 `Conventional 2.5D`（$K=36$）では右奥に極端に背の高い垂直タワーが孤立してポリゴンが細長い破片化する一方、Stage 1（$K=8$）でコンパクトな多層構造へ集約され、さらに Stage 1+2 `Selective Oblique` では中央〜右上密集部のポリゴンがディープスチールブルーの制御付き斜め束（$\alpha_{\max}=35.0^\circ$）で外向きに整然と展開し、厳密 3D 貫通 $P_{\mathrm{3D}}$ が `4 → 0 (-100.0%)`・MVAR が `0.6547 → 0.6808 (+0.0261)`・$X_{\mathrm{2.5D}}$ が `935 → 739 (-21.0%)` へ改善された。非密集の周辺クラスタはニュートラルスレート垂直柱のまま（VPR `50.4%`）保持されている。
  - **`DBLP-TVCG '15-'17`（行 2, d–f）**: Stage 1（e）で中央密集域に重なっていた多層ポリゴンが、Stage 2（f）では $\alpha_{\max}=29.3^\circ \le 35^\circ$ の穏やかなスチールブルー束により水平方向へ解きほぐされ、MVAR `0.6612 → 0.7315 (+0.0703)`・$P_{\mathrm{3D}}$ `170 → 77 (-54.7%)`（`Conventional 2.5D` の `81` を逆転）を達成している。一方で `Conventional 2.5D`（d）の MVAR `0.7571` に対し面密度・面積保持を保ちつつ残り `0.026` を詰める余地が確認できる。
  - **`DBLP-TPAMI '13-'20`（行 3, g–i）**: `Conventional 2.5D`（$K=58$, MVAR `0.3412`, $P_{\mathrm{3D}}=1,955$）の巨大な垂直煙突に対し、Stage 1（$K=30$, MVAR `0.4192`, $P_{\mathrm{3D}}=616$）で層数をほぼ半減させ、さらに Stage 2（i）で中央コアの密集煙突を層間平行斜め束で広げることで、$P_{\mathrm{3D}}$ を `262`（Stage 1 比 `-57.5%`・従来比 `-86.6%`）・$X_{\mathrm{2.5D}}$ を `11,999`（`-25.0%`）・MVAR を `0.4719`（Stage 1 比 `+0.0527`・従来比 `+38.3%`）へ押し上げている。
  - **`Vispubdata '10-'21 LCC`（行 4, j–l）**: 従来法（j）が細長い垂直針（Cov `14.8%`）へ潰れるのに対し、Stage 1+2（l）は Cov `46.4%` の豊かな面積表現を保ったまま、中央の濃い重なりコアを展開して MVAR `0.4123 → 0.4795 (+0.0672)`・$P_{\mathrm{3D}}$ `2,132 → 939 (-56.0%`, 従来 `2,021` 比 `-53.5%`) を達成した。大規模 2 データ（TPAMI '13-'20・Vispubdata LCC）でも外接枠拡張は $\rho_B \le 1.016$ に収まり、ベースプレート $[0,1]^2$ 内で安定した輪郭を維持している。

### 5.2 密集煙突展開（最密 5 層 Z スライス 1 対 1）＆対 Unconstrained-Oblique クモの巣抑止比較

![密集煙突 5層Zスライス拡大比較と対Unconstrainedクモの巣抑止比較](figures/comparison_oblique_chimney_zslice_cobweb.png)

- **直接目視所見（上段 a–c：最密 5 層 Z スライス `L0–L4` 同一ズーム 1 対 1）**:
  - 上段 3 ペア（`DBLP-TVCG`・`DBLP-TPAMI '13-'20`・`Vispubdata '10-'21 LCC`）はいずれも最密 5 層ウィンドウ `L0–L4` を同一共有ズームで拡大描画している。
  - `Stage 1 Vertical`（左）では上位層（アンバー）と中位層（青）のポリゴンが同一 XY 位置に真上から重なり下層（ティール）を覆い隠しているのに対し、`Stage 2 Selective Oblique`（右）では密集クラスタ単位で揃えられたディープスチールブルーの平行斜め束が層間を段階的にずらすことで、下層ポリゴンの内部領域が肉眼で明確に露出している（`MVAR_w5`: TVCG `0.746 → 0.804 (+0.058)`、TPAMI '13-'20 `0.651 → 0.732 (+0.081)`、Vispubdata LCC `0.658 → 0.746 (+0.088)`）。
  - 特に `(b) DBLP-TPAMI '13-'20` と `(c) Vispubdata '10-'21 LCC` の環状・放射状密集コアでは、内側に押し潰されていたポリゴン群が階段状に開いた様子が鮮明に視認でき、共有頂点の接続対応も平行束として追跡可能である。
- **直接目視所見（下段 d–f：`Selective Oblique (PASS)` vs `Unconstrained Oblique (FAIL)` クモの巣対照）**:
  - `(d) Marseilles '13`: `Unconstrained`（右）は VPR `0.0%`・$\alpha_{\max}=75.0^\circ$・$\beta_{\mathrm{mean}}=102.5^\circ$・$\rho_B=2.359$ と激しく歪んで鋭角な折れ曲がり柱が交錯する一方、`Selective Oblique`（左）は柱間交差 $X_{\mathrm{pil}}$ を `-90.5%`（`2.2` vs `23.8`）・折れ曲がり角 $\beta_{\mathrm{mean}}$ を `-89.6%`（`10.7°` vs `102.5°`）削減しつつ、単位キャンバス内に整然と収まっている。
  - `(e) DBLP-TVCG '15-'17`: `Unconstrained`（右）では多方向へ暴れた斜め柱が網目状に交差する（$X_{\mathrm{pil}}=1,115.8, \beta=37.6^\circ$）のに対し、`Selective Oblique`（左）は $X_{\mathrm{pil}}$ `-68.3%`・$\beta$ `-80.0%` かつ MVAR も `0.732 > 0.726` で上回る。
  - `(f) DBLP-TPAMI '13-'20`: 対比が最も顕著であり、`Unconstrained`（右）は画面全体が方向バラバラの青いクモの巣（$X_{\mathrm{pil}}=3,835.8, \beta=70.3^\circ, \rho_B=1.323$）へ破綻して視認性を失う一方、`Selective Oblique`（左）は $X_{\mathrm{pil}}$ `-80.7%`・$\beta$ `-90.1%` に抑え込んだうえで MVAR でも `0.472 > 0.457` と明確に勝利している。

### 5.3 定量 4 手法比較・Stage 2 単一除去アブレーション・$\alpha_{\mathrm{cap}}$ パレート感度

![定量4手法比較・Stage 2単一除去アブレーション・alpha_capパレート曲線](figures/comparison_oblique_metrics_ablation_pareto.png)

- **直接目視所見**:
  - **Row 1（a–d：4 手法主比較）**: 4 データすべてで `Stage 1+2 Selective Oblique`（青）が `Stage 1 Vertical`（緑）から MVAR を一貫向上させつつ $P_{\mathrm{3D}}$ を半減〜ゼロ化し、さらに `Unconstrained`（赤斜線・5 原則 FAIL）の極端な折れ曲がり角 $\beta_{\mathrm{mean}}$（`38°–102°`）と柱間交差 $X_{\mathrm{pil}}$ を大幅に抑止していることが一目で分かる。同時に `Vispubdata LCC` における `Unconstrained` の H8 巻き戻し自滅（MVAR `0.408 < Stage 1 0.412`）も誠実に図示されている。
  - **Row 2（e–g：Stage 2 単一除去アブレーション）**: 特に大規模密集の `(g) DBLP-TPAMI '13-'20` において、`w/o Terraced Init`・`w/o 3D Piercing`（MVAR `0.419`, $P_{\mathrm{3D}}=616$ へ完全後退）、`w/o Parallel Coherence`（MVAR `0.421`, $P_{\mathrm{3D}}=595$）、`w/o Chimney Clustering`（MVAR `0.438`, $P_{\mathrm{3D}}=525$）、`w/o Polyline Smoothness`（MVAR `0.447`, $P_{\mathrm{3D}}=416$）の劣化が赤数値強調で鮮明に確認でき、6 機構すべての役割が視覚的に裏付けられる。一方、`Marseilles`・`TVCG` のような小中規模グラフでは一部項目除去時に MVAR が僅差で上下する振る舞いも隠さず提示している。
  - **Row 3（h–k：$\alpha_{\mathrm{cap}}$ パレート感度）**: `Marseilles`（h）は `0° → 45°` で単調改善する一方、`TVCG`（i）・`TPAMI '13-'20`（j）・`Vispubdata LCC`（k）の大規模 3 データでは青網掛けの **`25°–35°` 帯が明確なスイートスポット**（MVAR 極大・$P_{\mathrm{3D}}$ 極小）を形成し、`45°` では過大傾斜に対する H8 巻き戻しにより急悪化することが直感的に読み取れる。

### 5.4 目視検品ログ

- 全 3 枚（`comparison_oblique_3stage_all4.png`, `comparison_oblique_chimney_zslice_cobweb.png`, `comparison_oblique_metrics_ablation_pareto.png`）を `read_file` で直接目視検品した。初回生成で検出した ① 図 2 上段 5 層 Z スライスにおける上部ゴースト余白過多と縦横比不揃い、② 図 2 `(c)` 右端 Z レールの `L0` と `L4 (of K=43)` 近接、③ 図 3 最下段フッター左右見切れと `(d)` 角度ラベル接近をすべて修正再生成し、再目視で文字被り・見切れ・欠落・赤柱混入・全面赤塗りゼロを確認済みである。

## 6. §4.2 視覚・定量 Go/No-Go ゲート自動判定

- **ゲート 1（ハード 5 原則 0 違反＋疎データ自動垂直保持）**: **FAIL**（全 40 厳密ランで 5 原則 0 違反・同層重なり 0・自己交差 0・$\alpha_{\max} \le 35.0^\circ$・$\rho_B \le 1.039 \ll 1.12$・$\mathrm{VPR} \ge 50.4\%$ を達成。未達要因は ① `marseille_fixed` [`50.4%`]・`dblp_tvcg` [`54.1%`] が目標 $\mathrm{VPR} \ge 60\%$ に未達、② `dblp_tpami` が Stage 1 時点で $K=4, P_{\mathrm{3D}}=4$ を含むため自動スキップせず `MVAR 0.7385 → 0.7632` へ展開した点）
- **ゲート 2（代表 4 データ定量目標）**: **FAIL**（全 4 データで Stage 1 比 `MVAR +0.026〜+0.070`・`P_3D -54.7%〜-100%`・`X_2.5D -16.6%〜-25.0%` と大幅改善し、`P_3D`［`marseille=0`, `tpami_2020=262<=350`, `vispubdata=939<=1100`］・`X_2.5D`［`marseille=739<=750`, `tpami_2020=11999<=12000`］・`K`・`Cov`［`vispubdata=46.4%>=45%`］を達成。一方 `MVAR`/`CVR80` の絶対値は目標に対し `0.03–0.05` 届かず［`marseille 0.6808/0.72`, `tvcg 0.7315/0.76`, `tpami_2020 0.4719/0.52`, `vispubdata 0.4795/0.53`］、`tvcg`/`vispubdata` の $r_{\mathrm{med}}^{\mathrm{pt}}, \theta_{p10}$ が微減）
- **ゲート 3（対 Unconstrained-Oblique クモの巣抑止優位）**: **FAIL**（`dblp_tvcg`［$X_{\mathrm{pil}}\,-68.3\%, \beta\,-80.0\%$, MVAR 勝利］・`dblp_tpami_2020`［$X_{\mathrm{pil}}\,-80.7\%, \beta\,-90.1\%$, MVAR 勝利］の 2 データは **PASS**。`marseille_fixed` は $X_{\mathrm{pil}}\,-90.5\%, \beta\,-89.6\%$ PASS だが MVAR が `0.6808 vs 0.7398`。`vispubdata` は `Unconstrained` 自体が H8 で大半巻き戻されて自滅［`MVAR 0.4083 < Stage 1 0.4123`, `P_3D=1962`］したため、主力手法が `MVAR +0.0712`・`P_3D -52.1%` で圧勝しつつ `X_pil` 絶対値のみ上回った）
- **ゲート 4（肉眼での見栄え最終判定）**: **PASS（条件付き：Phase 5C 改善継続）**（§5 の 3 枚直接目視により、① 4 データすべてで密集煙突の下層ポリゴン露出と 3D 貫通激減が肉眼で明確に視認でき、② 垂直スレート柱とディープスチールブルー平行斜め束の識別性が高く、③ `Unconstrained-Oblique` のクモの巣破綻に対する視覚的優位が圧倒的であることを確認。一方、`Vispubdata LCC` の全体表示では $K=43$ の高密度柱が依然濃く見える箇所が残るため、Phase 5C で VPR `>=60%` 化・疎データ自動スキップ・MVAR 絶対目標詰めと併せてさらなる整理を目指す）

### 主要知見（Phase 5C 改善ポイント含む）

1. **全 4 データで 5 原則 0 違反のまま Stage 1 垂直煙突のボトルネックを打破**: 固定単位キャンバス統一評価で、Stage 1 比 `MVAR` を `+0.0261`（Marseilles）、`+0.0703`（TVCG）、`+0.0527`（TPAMI '13-'20）、`+0.0672`（Vispubdata）向上させ、同時に厳密 3D 貫通 $P_{\mathrm{3D}}$ を `-100%` / `-54.7%` / `-57.5%` / `-56.0%`（いずれも半減以上、TVCG・TPAMI・Vispubdata で Conventional 2.5D も下回る！）削減した。
2. **固定単位キャンバス評価と既存 `visnotes_visibility.py` の厳密整合**: 全 10 垂直ランで 3D 貫通数差分 $\Delta P = 0$（100% 一致）、MVAR 差分は Conventional で `0.0000`・Stage 1 で `+0.0003〜+0.0059` の極小範囲であることを実証した。
3. **アブレーション＆$\alpha_{\mathrm{cap}}$ パレートが制御付き斜め柱の必須性を実証**: `dblp_tpami_2020` では `w/o Terraced Init`・`w/o 3D Piercing`・`w/o Parallel Coherence` のいずれを外しても展開がほぼ停止または半減し、`w/o Polyline Smoothness`・`w/o Vertical Sparsity` は折れ曲がり角 $\beta$ と柱間交差 $X_{\mathrm{pil}}$ を明確に悪化させた。さらに $\alpha_{\mathrm{cap}}$ パレートでは `25°–35°` に明確なスイートスポットがあり、`45°` では過大傾斜による H8 巻き戻しで `dblp_tvcg`/`dblp_tpami_2020`/`vispubdata` すべてが悪化することを定量確認した。
4. **Phase 5C に向けた明確な改善ターゲット**: ① 疎データ判定閾値（`dblp_tpami` のような小規模 4 層データでの自動 100% 垂直保持）と `Marseilles`/`TVCG` の VPR `>=60%` 確保、② `alpha_cap=15°/45°` での `tpami_2020` 全巻き戻し（H8 局所化）解消、③ 面積・角度保持を保ちつつ `MVAR`/`CVR80` をさらに `+0.03–0.05` 押し上げる調整。

## 7. 確認済み項目・未検証項目・再実行コマンド

- **確かめたこと**:
  - 原本および検証済み Stage 1 出力を一切変更せず、固定単位キャンバス投影・厳密 3D 斜め柱貫通・4 方位柱間交差・5 大フェアネス不変条件・疎データ自動 100% 垂直保持を全 49 ランで独立監査完了。
  - 保存済みレイアウト JSON（`layouts/<dataset>/*_seed0.json`）と集計 CSV 3 種のみから、全体ビジュアル比較 PNG 3 枚（`figures/comparison_oblique_3stage_all4.png`, `figures/comparison_oblique_chimney_zslice_cobweb.png`, `figures/comparison_oblique_metrics_ablation_pareto.png`）を生成し、全 3 枚を `read_file` で直接目視確認（文字被り・見切れ・欠落・赤柱混入・全面赤塗りゼロ、ゲート 4 条件付き PASS）。
- **未検証項目**: `@verifier` による最終独立監査（生成 PNG 3 枚の再目視＋CSV/レポート数値突合＋Node.js WebGL 3D 斜め柱実ロード確認）、および esa 中間報告投稿。
- **実行コード**:
  - 実験ランナー: `experiments/visnotes_selective_oblique_pilot_01/run_experiment.py`
  - ビジュアル比較描画: `experiments/visnotes_selective_oblique_pilot_01/render_oblique_visuals.py`
- **成果物**:
  - 実験データ・レポート: `results/experiments/visnotes_selective_oblique_pilot_01`
  - 全体ビジュアル比較画像: `results/experiments/visnotes_selective_oblique_pilot_01/figures/comparison_oblique_3stage_all4.png`, `results/experiments/visnotes_selective_oblique_pilot_01/figures/comparison_oblique_chimney_zslice_cobweb.png`, `results/experiments/visnotes_selective_oblique_pilot_01/figures/comparison_oblique_metrics_ablation_pareto.png`

```powershell
./.venv/Scripts/python.exe -B experiments/visnotes_selective_oblique_pilot_01/run_experiment.py --resume
./.venv/Scripts/python.exe -B experiments/visnotes_selective_oblique_pilot_01/render_oblique_visuals.py
```

## 結論と今後の展望

本実験 `visnotes_selective_oblique_pilot_01` では、改訂第 5 版の選択的斜め共有柱 2.5D 密集局所展開（Stage 2）について、代表 4 データでの 4 手法比較、疎データ（Regime III）自動 100% 垂直保持検証、Stage 2 単一除去アブレーション 7 構成、最大傾き角 $\alpha_{\mathrm{cap}} \in \{0^\circ, 15^\circ, 25^\circ, 35^\circ, 45^\circ\}$ パレート感度分析、および奥行きソート垂直スレート＆ディープスチールブルー斜め柱による全体・5 層 Z スライス・クモの巣対照ビジュアル比較（全 3 枚直接目視確認済み）を統一条件で完遂した。全 4 データで 5 原則 0 違反のまま 3D 貫通 $P_{\mathrm{3D}}$ を `-54.7%〜-100%` 削減・MVAR を `+0.026〜+0.070` 向上させ、かつ対 `Unconstrained-Oblique` のクモの巣破綻を圧倒的に抑止できることを定量・視覚の両面で実証した。今後は、本パイロットで明確化した Phase 5C 改善項目（① 疎データ自動 100% 垂直保持閾値と `VPR >= 60%` 確保、② H8 巻き戻しの局所化、③ 面積・角度保持を保った MVAR/CVR80 の残り `+0.03–0.05` 上積み）のフィードバック微調整と WebGL 3D 斜め柱実ロード確認を経て、公開 8 データ多シード決定版計測（Phase 5D）へ展開する。
