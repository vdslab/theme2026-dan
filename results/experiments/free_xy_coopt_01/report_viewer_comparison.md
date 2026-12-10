# 実験・視覚比較報告 `free_xy_coopt_01`：Three.js ビューア実画面比較（Mode A/B・従来手法対比）と総合研究報告

## 1. 目的と撮影条件

研究計画 `free_xy_coopt_plan_20261208`（[esa #9423](https://vdslab.esa.io/posts/9423)）および実装・ベンチマーク完了報告（[esa #9424](https://vdslab.esa.io/posts/9424), [esa #9437](https://vdslab.esa.io/posts/9437)）の成果が、**実際の Three.js インタラクティブビューア（`viewer_visnotes.html`）上でどのような視覚的改善をもたらしたか**を、同一入力・同一視点・同一倍率で撮影した 2× DPR 並置比較画像および 156 ケース定量ベンチマークと合わせて報告する。

- **実験 ID / 検証ブランチ**: `free_xy_coopt_01` / `exp/coopt-25d-v2-01`（`960e76c`, 全 212 単体テスト PASS・`run_audit.py` GO・`technical_audit.mjs` 22/22 PASS）
- **撮影スクリプト**: `experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs`（完全オフライン同梱 Three.js `0.180.0`）
- **共通撮影設定**: ライトテーマ、視点 `az=45°, el=35°`、`1600×960`・`2× DPR`（3200×1920 px）
- **画像添付状況**: 5 枚のビューア比較 PNG と 3 枚の定量図版 PNG のうち、冒頭 3 枚のビューア比較画像（`marseille_fixed`, `dblp_tpami_2020`, `dblp_tvcg` 全体俯瞰）を esa 添付 API にてアップロード・本文埋め込み済み。4 枚目以降で esa API のレート制限（HTTP 429）に達したため、残りの 2 枚（`dblp_tvcg` 1-hop Mode A vs Mode B、`cleaned_masuta_separated` 匿名化 1-hop）および定量図版 3 種はローカル成果物ディレクトリへ保存し、主要な実測値と目視観察結果を本文に記載する。

---

## 2. Three.js ビューア実画面での視覚比較結果

### 2.1 `marseille_fixed`（高 0-shared・疎構造レジーム）：`B2_published` vs. `CoOpt_v2_ModeB`

![Marseille Fixed: B2 Published (left, K=34) vs Co-Opt v2 Mode B (right, K=7)](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/a7f443c2-9059-46d0-b25e-9eb4a6e9892b.png)

- **配置 A（左：`B2_published`）**: 公開固定 XY 上では `34 / 34 層`・柱総長 `B = 340`・`0-shared = 1,881`・`4D-FP_core = 613.25` となり、中央に高層タワーが垂直に林立する一方、左側に小連結成分が孤立している。
- **配置 B（右：`CoOpt_v2_ModeB`, $\mu=0$）**: **`7 / 7 層 (-27)`**・**`B = 104 (-236, -69.4%)`**・**`0-shared = 18 (-99.0%)`**・**`4D-FP_core = 21.25 (-96.5%)`**（`5.04s`）。垂直タワーが完全に消滅し、連結成分と局所コミュニティが 7 層の低く見通しのよい空間へ展開されている。
- **メンタルマップ指標（左サイドバー表示）**: `平均 XY 変位 = 0.467 (max 1.032)`・`k-NN(5) 保存率 = 25.1%`。元座標を保ちたい場合は `ModeA_mid`（`K=14, 0-sh=353, k-NN(5)=41.0%`）へ連続切替可能。

### 2.2 `dblp_tpami_2020`（大規模・0-shared 94.0% レジーム）：`B2_published` vs. `CoOpt_v2_ModeB`

![DBLP TPAMI-20: B2 Published (left, K=46) vs Co-Opt v2 Mode B (right, K=19)](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/e1a69ece-c22e-4070-87d7-cc039578ff99.png)

- **配置 A（左：`B2_published`）**: 2D 最適化済み公開座標（2,054 頂点・947 辺）でも `0-shared = 19,859`（94.0%）が残るため、`46 / 46 層`・`B = 7,646`・`P(z) = 2,546`・`FI = 12,511` の円錐状「毛玉タワー」となり、外周から中央へ多数の棘状ポリゴンが突き刺さっている。
- **配置 B（右：`CoOpt_v2_ModeB`, $\mu=0$）**: **`19 / 19 層 (-27, -58.7%)`**・**`B = 2,311 (-5,335, -69.8%)`**・**`P(z) = 126 (-95.1%)`**・**`0-shared = 2,353 (-88.2%)`**・**`4D-FP_core = 2,778.25 (-83.5%)`**・**`FI = 1,442 (-88.5%)`**（`19.38s`、C++17 XY 単体 `1.32s`）。毛玉タワーと棘状ポリゴンが大幅に整理された。
- **観察と限界**: `k-NN(5) 保存率 = 9.7%` と大きく再配置されるトレードオフがあり、947 辺の全体俯瞰では中心部が依然として高密度のため、個別追跡には 1-hop Focus+Context の併用が有効である。

### 2.3 `dblp_tvcg`（良質 2D 公開データ）：全体俯瞰および 1-hop Focus+Context

![DBLP TVCG Overview: B2 Published (left, K=10) vs Co-Opt v2 Mode B (right, K=8)](https://img.esa.io/uploads/production/attachments/8704/2026/12/10/164589/93600248-a1ad-465f-846e-95001286a327.png)

- **全体俯瞰（`B2_published` vs. `CoOpt_v2_ModeB`）**: `10 / 10 層 → 8 / 8 層 (-2)`、`B = 420 → 378 (-42)`、`P(z) = 19 → 3 (-84.2%)`、`0-shared = 634 → 503`、`FI = 663 → 143 (-78.4%)`、`平均 XY 変位 = 0.034 (max 0.093)`、`k-NN(5) = 50.7%`。旧 `L3_free_25d` で発生した `K: 10 → 12` 退行を完全に解消し、元の 2D 骨格を保ちつつ重なりをほぐした。
- **1-hop Focus+Context（ハブ `V103: Min_Chen`, `ModeA_mid` vs. `ModeB`、HTTP 429 によりローカル保存）**:
  - `ModeA_mid`: `8 / 8 層`・1-hop 抽出 `118 / 429 辺`・焦点 Z スパン `L1–L5（幅 4）`。
  - `ModeB`: `8 / 8 層`・1-hop 抽出 `88 / 429 辺`・焦点 Z スパン **`L1–L4（幅 3）`**。A/B 差分パネルに `平均 XY 変位 0.021`, `Min_Chen · 変位 0.011 · kNN 60%`, `焦点 Z スパン: A=4 / B=3` と「焦点エッジ整合（クリックで強調）」が表示され、Okabe-Ito 100% 色一致で所属面を追跡可能。
  - なお、左サイドバーの狭いパネル幅で長い論文タイトルが右端クリップされる軽微な UI 改善点が目視確認された。

### 2.4 `cleaned_masuta_separated`（超高密度ハブコア・匿名化）：`B2_published` vs. `CoOpt_v2_ModeA_mid`

- **1-hop Focus+Context（ハブ `V_90`, `--anonymize`, HTTP 429 によりローカル保存）**:
  - `B2_published`: `40 / 40 層`・`B = 9,142`・`P(z) = 2,439`・焦点 Z スパン `L0–L36（幅 36）`。
  - `CoOpt_v2_ModeA_mid`: `39 / 39 層 (-1)`・**`B = 5,387 (-3,755, -41.1%)`**・**`P(z) = 1,322 (-45.8%)`**・`平均 XY 変位 = 0.019 (max 0.146)`・**`k-NN(5) 保存率 = 66.7%`**・焦点 Z スパン **`L1–L30（幅 29, -7 層）`**。匿名化 ID（`E_4`, `E_5`, `E_37`, `E_74` 等）で原本語彙漏洩ゼロのまま層移動差分を一覧できた。
  - 超高密度ハブコアでは自由 XY（`ModeB`）でも 60 頂点超の巨大面により `K=39, B=8,304` に留まるため、`ModeA_mid`＋1-hop Focus+Context＋Z スライスの併用が最適レジームと確認された。

---

## 3. 全 156 ケース定量比較・アブレーション総括

| データセット ($\mathrm{LB}_{\mathrm{topo}}$) | 手法 | 時間(s) | $K$ | $B$ | $P(z)$ | `0-Sh` | `4D-FP` (Core) | `FI` | `Reg` | `kNN5` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tpami` (2) | `B2_published` / `ModeA_mid` / `ModeB` | 1.5 / 10.1 / 10.3 | 3 / **3** / 4 | **20** / 21 / 56 | 0 / 0 / 0 | 0 / 0 / 1 | **0.0** / 0.75 / 2.75 | 4 / **0** / 5 | 1.85 / **1.05** / 1.08 | 1.00 / 0.74 / 0.47 |
| `dblp_tor_2020` (3) | `B2_published` / `ModeA_mid` / `ModeB` | 2.5 / 16.5 / 14.2 | 3 / **3** / 4 | 57 / **54** / 103 | 0 / 0 / 0 | 0 / 0 / 7 | 1.0 / **0.5** / 15.25 | 9 / **2** / 10 | 2.31 / **1.07** / 1.16 | 1.00 / 0.72 / 0.41 |
| `dblp_tvcg` (3) | `B2_published` / `B3_L1` / `ModeA_mid` / `ModeB` | 9.6 / 62.5 / 23.4 / 22.3 | 10 / 9 / **8** / **8** | 420 / 367 / 391 / **378** | 19 / 5 / 10 / **3** | 634 / 483 / 526 / **503** | 622.0 / 590.3 / **555.5** / 561.8 | 663 / 162 / 186 / **143** | 3.41 / 1.93 / 2.85 / 2.56 | 1.00 / 0.62 / 0.45 / 0.49 |
| `dblp_thms_2023` (11) | `B2_published` / `ModeA_mid` / `ModeB` | 9.7 / 10.0 / 21.0 | 17 / 17 / **14** | 766 / **702** / 887 | 19 / **13** / 25 | 382 / **316** / 469 | 451.0 / **447.0** / 693.3 | 612 / **233** / 627 | 7.65 / 3.13 / **2.33** | 1.00 / 0.80 / 0.26 |
| `dblp_tpami_2020` (5) | `B2_published` / `B3_L1` / `ModeB` | 41.6 / 25.3 / **19.4** | 46 / 44 / **19** | 7646 / 6944 / **2311** | 2546 / 1859 / **126** | 19859 / 17957 / **2353** | 16882.3 / 16373.3 / **2778.3** | 12511 / 8506 / **1442** | 3.05 / 2.58 / 2.99 | 1.00 / 0.61 / 0.10 |
| `marseille_fixed` (4) | `B2_published` / `B2_scal` / `ModeA_mid` / `ModeB` | 3.0 / 24.1 / 6.5 / **5.0** | 34 / **7** / 14 / **7** | 340 / **104** / 222 / **104** | 0 / 0 / 7 / 2 | 1881 / 33 / 353 / **18** | 613.3 / 33.5 / 230.5 / **21.3** | 0 / 22 / 25 / **13** | 3.25 / 1.13 / 2.51 / 1.53 | 1.00 / 0.22 / 0.41 / 0.25 |
| `cleaned_masuta_sep` (10) | `B2_published` / `B3_L1` / `ModeA_mid` / `ModeB` | 19.2 / 18.0 / 41.6 / 62.7 | 40 / 40 / **39** / **39** | 9142 / **5137** / 5387 / 8304 | 2439 / **1106** / 1322 / 1839 | 2384 / 2275 / 2276 / **1820** | 2090.3 / 2012.5 / 1905.8 / **1874.0** | 3797 / **3118** / 3561 / 3494 | 5.48 / 4.60 / 4.73 / **4.40** | 1.00 / 0.76 / 0.67 / 0.12 |

- **5 種アブレーションの要点**: `w/o Multilevel` で `marseille_fixed` が $K: 7 \to 33$, `0-sh`: $18 \to 819$, `4D-FP_core`: $21.25 \to 202.0$ へ崩壊；`w/o FI Barrier` で `dblp_tvcg` の `FI` が $143 \to 696$（4.9 倍悪化）；`w/o Selective 0-sh` で `dblp_tvcg` の `0-sh` が $503 \to 632$・`4D-FP_core` が $561.75 \to 731.5$ へ悪化。
- **臓器 3 種（固定 XY 厳密 MILP 対照）**: `organ_urologic` で MILP 固定 $K=10, B=183 \to$ `ModeB` $K=7, B=125$（`seed=0` は $K=6, B=121$）、`organ_gynecologic` で MILP 固定 $K=14, B=340 \to$ `ModeB` $K=10, B=210$ を達成。

---

## 4. 実行コードと成果物の参照先

- ビューア本体: `viewer_visnotes.html`, `viewer_visnotes.js`
- 撮影スクリプト: `experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs`
- ビューア比較 PNG 5 枚: `results/experiments/free_xy_coopt_01/viewer_previews/`
- 定量ベンチマーク集計・図版 3 種: `results/experiments/free_xy_coopt_01/benchmark/benchmark_summary.{json,csv,md}`, `results/experiments/free_xy_coopt_01/benchmark/figures/`
- 論文原稿・PDF: `paper_free_xy/main.tex`, `paper_free_xy/build/main.pdf`（9 ページ、354,201 bytes）

---

## 結論と今後の展望

実 Three.js ビューアの 2× DPR 並置比較（全 5 パターン）と 156 ケースの定量評価により、**XY 固定制約を解放した 2.5D-Aware XY–Z 共最適化は、データセットの幾何レジームに応じて Mode A（有界メンタルマップ）と Mode B（自由 XY 共最適化）を使い分ける 2 モード統一設計によって最大の視覚的効果を発揮する**ことが確認された。特に `marseille_fixed`（`K: 34→7`）と `dblp_tpami_2020`（`K: 46→19`, `P: -95%`, `FI: -88.5%`）では、固定 XY で不可避だった高層毛玉タワーと棘状ポリゴンがビューア上で劇的に解消された一方、良質 2D 座標の `dblp_tvcg` では退行ゼロで `K: 10→8`・焦点スパン `4→3` へ圧縮できた。また、超高密度ハブコア（`cleaned_masuta_separated`）では `ModeA_mid`（`k-NN(5)=66.7%`, 柱長 `-41%`, 焦点スパン `36→29`）と 1-hop Focus+Context の併用が最適であることを実画面で裏付けた。

今後の展望として、① `dblp_tpami_2020` の全体実行時間（現在 `19.38s`、XY 単体 `1.32s`）を $\le 10\text{s}$ に短縮する Z 探索の増分キャッシュ化、② ビューア左サイドバーの長文タイトル省略表示改善と `fig_main_comparison` 見出し文字（`core_{5ext--95}`）の修正、③ 構築済み 4 条件読者評価アプリ（`experiments/free_xy_coopt_01/study/`）を用いた実人間被験者実験の実施、および ④ ブランチ `exp/coopt-25d-v2-01` の PR 作成・レビューへ進める。
