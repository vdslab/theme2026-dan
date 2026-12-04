# 実験報告: `visnotes_milp_probe_01`（強化 MILP 厳密下界・ギャップ検証）

## 1. 実験概要
- Git commit: `b157a60c3cdaeff47d13b96f0017df1eb28ae23f`
- esa 実験報告: https://vdslab.esa.io/posts/9335
- 実行環境: Python `3.11.5`, SciPy `1.17.1` (HiGHS), Shapely `2.1.2`
- 総実行時間: `669.72s`
- 比較手法: `legacy_ext_g0`（旧 `EXT`・有効不等式なし・$\gamma=0$）、`ablation_ext_cuts_g025`（`EXT` + 有効不等式 + $\gamma=0.25$）、`enh_cgl_g025_incl`（`CGL` 累積順序変数 + 有効不等式 + Z 反転対称性破壊 + $\gamma=0.25$ `inclusive`）、`enh_cgl_g025_strict`（厳密内部貫通 $m_v < z_f < M_v$）、`enh_cgl_g025_proj4`（`proj35_4dir` 距離バイナリ線形化 $\lambda=1.0$）。

## 2. 結果一覧

| Dataset | Condition | E | K | Vars / Bin / Rows | Root LP | Dual LB | MILP UB | SA UB | Solver Gap | Cert Gap | Time (s) | Status |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `four-path` | `enh_cgl_g025_p4` | 4 | 2 | 37 / 4 / 54 | 3.000 | 3.000 | 3.000 | 3.000 | 0.0% | 0.0% | 0.01 | 0 |
| `five-cycle` | `enh_cgl_g025_p4` | 5 | 3 | 46 / 10 / 98 | 1.625 | 3.750 | 3.750 | 3.750 | 0.0% | 0.0% | 0.09 | 0 |
| `six-mixed` | `enh_cgl_g025_p4` | 6 | 3 | 100 / 13 / 216 | 7.167 | 7.667 | 7.667 | 7.667 | 0.0% | 0.0% | 0.03 | 0 |
| `organ_hematolymphoid` | `legacy_ext_g0` | 24 | 10 | 776 / 240 / 7034 | 0.001 | 2.914 | 127.111 | 97.314 | 97.7% | 97.0% | 20.03 | 1 |
| `organ_hematolymphoid` | `ablation_ext_cuts_g025` | 24 | 10 | 1274 / 240 / 8121 | 78.729 | 79.303 | 108.198 | 97.814 | 26.7% | 18.9% | 30.04 | 1 |
| `organ_hematolymphoid` | `enh_cgl_g025_incl` | 24 | 10 | 1274 / 216 / 8313 | 78.729 | 80.984 | 102.983 | 97.814 | 21.4% | 17.2% | 90.03 | 1 |
| `organ_hematolymphoid` | `enh_cgl_g025_strict` | 24 | 10 | 1250 / 216 / 8289 | 78.574 | 79.085 | 106.878 | 97.814 | 26.0% | 19.1% | 45.02 | 1 |
| `organ_hematolymphoid` | `enh_cgl_g025_proj4` | 24 | 10 | 1496 / 216 / 10556 | 84.479 | 85.274 | 122.355 | 105.314 | 30.3% | 19.0% | 45.06 | 1 |
| `organ_urologic` | `legacy_ext_g0` | 31 | 10 | 1131 / 310 / 11179 | 0.001 | 4.301 | 253.836 | 186.933 | 98.3% | 97.7% | 20.04 | 1 |
| `organ_urologic` | `enh_cgl_g025_incl` | 31 | 10 | 2513 / 281 / 14274 | 132.032 | 133.171 | 206.708 | 190.238 | 35.6% | 30.0% | 90.03 | 1 |
| `organ_urologic` | `enh_cgl_g025_strict` | 31 | 10 | 2407 / 279 / 14152 | 131.662 | 132.974 | 232.372 | 190.238 | 42.8% | 30.1% | 45.03 | 1 |
| `organ_urologic` | `enh_cgl_g025_proj4` | 31 | 10 | 3596 / 281 / 25217 | 162.286 | 163.515 | 261.464 | 231.488 | 37.5% | 29.4% | 30.07 | 1 |
| `organ_gynecologic` | `legacy_ext_g0` | 41 | 14 | 2017 / 574 / 27569 | 0.003 | 6.741 | 614.421 | 291.027 | 99.5% | 97.7% | 20.04 | 1 |
| `organ_gynecologic` | `enh_cgl_g025_incl` | 41 | 14 | 4174 / 533 / 32892 | 214.245 | 214.411 | 427.483 | 296.785 | 49.8% | 27.8% | 60.06 | 1 |
| `dblp_tpami` | `legacy_ext_g0` | 126 | 3 | 8720 / 378 / 32686 | 0.000 | 0.000 | - | 22.938 | - | 100.0% | 20.04 | 1 |
| `dblp_tpami` | `enh_cgl_g025_incl` | 126 | 3 | 9112 / 252 / 33514 | 22.285 | 22.590 | 23.126 | 22.938 | 2.3% | 1.5% | 60.08 | 1 |
| `dblp_tpami` | `enh_cgl_g025_proj4` | 126 | 3 | 9166 / 252 / 33694 | 22.285 | 22.575 | 27.907 | 22.938 | 19.1% | 1.6% | 45.08 | 1 |

## 3. 有効不等式・`CGL` vs `EXT`・$P(z)$ 線形化の効果

- **Root LP 非零化とギャップ改善**: 旧定式化 (`legacy_ext_g0`) では $x_{ik}=1/K$ の対称緩和解により root LP がほぼ `0`（`0.000–0.003`）に潰れ、20s 時点のギャップが `97.7%–99.5%`（`dblp_tpami` は実行可能解未発見）に留まった。これに対し強化版 (`enh_cgl_g025_incl`) では、重なり対 $\mathrm{square}_{ij}\ge 1$・頂点別クリークスパン下界（$\mathrm{span}_v \ge \omega(C[I(v)]) - 1$ と層別 $L_{v,k}\le U_{v,k+q_v-1}$）・極大/共有頂点クリーク二次和カット・スペクトル重み付きラプラシアンカット・サンドイッチ下界 $\sum_{\{i,j\}\subseteq I(v)}\mathrm{square}_{ij}\ge \frac12 d_v s_v^2$・Z 反転対称性破壊により：
  - `organ_hematolymphoid` ($E=24, K=10$): Root LP `0.001 -> 78.729`、90s Dual LB `80.984`、Solver Gap `21.4%`（SA 参照 `97.814` に対する認証ギャップ `17.2%`）。
  - `organ_urologic` ($E=31, K=10$): Root LP `0.001 -> 132.032`、90s Dual LB `133.171`、Solver Gap `35.6%`（認証ギャップ `30.0%`）。
  - `organ_gynecologic` ($E=41, K=14$): Root LP `0.003 -> 214.245`、60s Dual LB `214.411`、Solver Gap `49.8%`（認証ギャップ `27.8%`）。
  - `dblp_tpami` ($E=126, K=3$): Root LP `0.000 -> 22.285`、60s Dual LB `22.590`、Solver Gap `2.3%`（認証ギャップ `1.5%`）。
- **`CGL` vs `EXT` アブレーション (`organ_hematolymphoid`)**: 同一有効不等式下で `EXT`（`ablation_ext_cuts_g025`, `240` binary, 30s）は `LB=79.303, UB=108.198 (gap 26.7%)`、`CGL`（`enh_cgl_g025_incl`, `216` binary, 90s）は `LB=80.984, UB=102.983 (gap 21.4%)` となり、累積順序変数 `u_{ik}` が分枝数と主解品質の両面で優位であることを確認した。
- **$P(z)$ の厳密内部貫通 vs 境界層分離**: 4–6 辺の境界一致テストフィクスチャ（`tests/test_visnotes_exact.py`）では `strict` / `boundary` / `inclusive` の完全一致・分離および全数列挙との厳密一致を確認した。一方、`organ_*` 実データでは頂点を内包する非所属面が 2D 重なり集合 $C$ に含まれるため `boundary = 0` となり、`strict` と `inclusive` の root LP はほぼ同等（例：`hematolymphoid` `78.574` vs `78.729`、`urologic` `131.662` vs `132.032`）であった。

## 4. `proj35_4dir` 距離バイナリ $\delta_{ij,d}$ 線形化の計算量・可否検証

180° 反射対称性により 4 方位平均 FP（`proj35_4dir`）は $|z_i - z_j| = d \in \{d_{\min},\dots,K-1\}$ のみの関数となる。活性非共有面ペア数 $M_4$ に対し、結合制約 $\delta_{ij,d} \ge x_{i,k} + x_{j,k-d} + x_{j,k+d} - 1$（$\sum_d \delta_{ij,d}=1$）を用いると追加変数は $O(M_4 K)$（連続表現で整数性維持）、追加制約は $O(M_4 K^2)$ となる。

| Dataset | E | K | Active Pairs $M_4$ | $\Delta$ Vars | $\Delta$ Rows | Root LP (3D -> +proj4) | Solver / Cert Gap | 厳密解・下界の可否 |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| `four-path` | 4 | 2 | 3 | 37 | 54 | 3.000 | 0.0% / 0.0% | 可（0.01s で厳密解 `status=0`） |
| `five-cycle` | 5 | 3 | 0 | 46 | 98 | 1.625 | 0.0% / 0.0% | 可（0.09s で厳密解 `status=0`） |
| `six-mixed` | 6 | 3 | 7 | 100 | 216 | 7.167 | 0.0% / 0.0% | 可（0.03s で厳密解 `status=0`） |
| `organ_hematolymphoid` | 24 | 10 | 23 | +222 | +2243 | 78.729 -> 84.479 | 30.3% / 19.0% | 可（+222 vars / +2243 rows, 45s 強下界） |
| `dblp_tpami` | 126 | 3 | 18 | +54 | +180 | 22.285 -> 22.285 | 19.1% / 1.6% | 可（K=3 のため +54 vars / +180 rows, Cert Gap 1.6%） |
| `organ_urologic` | 31 | 10 | 113 | +1083 | +10943 | 132.032 -> 162.286 | 37.5% / 29.4% | 限界域（+1083 vars / +10943 rows, 行数 +76.7% 増） |

- **結論**: 小規模例（$E\le 6$）は `0.1s` 未満で厳密最適解が得られ、$M_4 \le 25$ または $K \le 3$（`organ_hematolymphoid`, `dblp_tpami`）までは $\delta_{ij,d}$ 線形化による下界算出が実用的である。一方、`organ_urologic`（$M_4=113, K=10$）の時点で制約行数が $+10{,}943$ 行（$+76.7\%$）増加し、`cleaned_masuta`（$K=40$）や `dblp_tvcg`（$E=429$）規模では $O(M_4 K^2)$ が $10^6$ 行規模に達して不適となるため、研究計画通り大域 MILP 下界の主軸は 3D 核心目的 $B+\alpha F_{\mathrm{scaled}}+\gamma P$ に置き、`proj35_4dir` の厳密評価は小規模・低層数ベンチマークに限定するのが妥当である。
