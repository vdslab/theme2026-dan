# PacificVis 2027 VisNotes に向けた研究計画の根本見直し（2026年12月3日改訂版）

2026年11月24日案（[#9193](https://vdslab.esa.io/posts/9193)）、12月1日敵対的再検証（[#9303](https://vdslab.esa.io/posts/9303)）、12月2日ベンチマーク（[#9315](https://vdslab.esa.io/posts/9315)）、および 12月3日実施の 3 案比較実験（`visnotes_options_study_01`・[#9330](https://vdslab.esa.io/posts/9330)）を踏まえ、**2027年1月4日 23:59 AoE** 締切（最大 6 ページ・参考文献込み）の IEEE PacificVis 2027 VisNotes アクセプトに向けた根本的な改訂計画を確定する（[esa 版 #9331](https://vdslab.esa.io/posts/9331)）。 [現行の研究概要](research_overview.md)・[VisNotes 募集要項](https://pacificvis2027.github.io/contribute/short-papers/)

> **方針決定（2026-12-03 合意）**:
> - **タイムラインと判定**: 1月4日 VisNotes を目指しつつ、**2026年12月14日に厳格な Go / No-Go 判定**を行う。判定基準を満たさない場合は強行投稿せず、EuroVis 2027 Short Papers または IEEE VIS 2027 Short Papers へ切り替える。
> - **スコープの集中**: 残期間で統計的妥当性を確保できない**人間被験者実験（`study/`）および非凸連続 XY–Z 協調最適化は今回の 6 ページ枠から除外**し、**① 数理最適化、② 2つの視覚トレードオフ解明と両立策、③ インタラクティブ 2.5D ビューア（事例・補足動画検証）**の 3 本柱に特化する。

---

## 1. 根本見直しで解消した課題と再定義した研究の位置付け

### 仮タイトル案
*Compact, Low-Occlusion 2.5D Layer Assignment for Exact Polygon-Based Hypergraph Visualization*

### 従来案の根本ギャップと今回の転換

| 従来の弱点・批判 | 2026-12-03 監査・実験での判明事項 | 改訂後の解決策・位置付け |
|---|---|---|
| **「なぜ XY 固定の 2.5D ポリゴンか」の後ろ向きな動機** | `dblp_tvcg` で凹面 172/361・平均正多角形比 3.413、`cleaned_masuta` で 110/159・比 5.476・座標衝突（`minimum_node_distance=0.0`）があり、「整形すると層数が増えるから XY 固定」という消極説明になっていた。 | **入力 XY の意味的座標と全メンバーシップを 100% 保存する設定**として差別化（空間座標を捨てる PAOHvis / UpSet と明確に分離）。その上で C2 を **「XY–Z パラドックス解明＋退化点分離・層数不変の局所形状修復による両立」** へ格上げする。 |
| **3D 指標改善と 35° 主視点悪化の衝突** | `proposed_gamma025` は $B, P(z)$ を減らす一方、35° で `dblp_tvcg` の多重被覆（`7,826→8,124`）と偽交差（`632→661`）、`cleaned_masuta` の交差対（`1,590→1,924`）・偽交差（`916→1,039`）を悪化させていた。1-hop 抽出のみ（案 1）や仰角スイープのみ（案 3）では単独解決不可。 | `visnotes_options_study_01` で **4 方位対称の 35° 投影偽交差抑制項（`proj35_4dir`）** が反対視点 `az=225°` の悪化を防ぎつつ 3D 指標と 35° 指標を同時改善できることを実証。これを正式な提案目的関数へ昇格し C++ 化する。 |
| **1-hop Focus+Context で全体 Z を使う必然性の未証明** | `dblp_tvcg V103` の 1-hop 72 辺には依然 $\chi=10$ が必要だが、焦点 12 辺だけなら 3〜4 層に減るため「なぜ全体 Z を流用するか」の定量が欠落していた。 | 焦点頂点を切り替えても文脈ポリゴンの高さが飛ばない **層一貫性（1-hop メンタルマップ保持指標）** と、文脈込み 72 辺での不変層数（$\chi=10$）を定量・図版で示す。 |
| **MILP 厳密下界・ベースラインの穴** | [visnotes_exact.py](experiments/visnotes_exact.py) が $z_i$ 上の線形制約のため root LP 下界が 0 に潰れ、`organ_hematolymphoid` ($E=24$) でも gap `94.7%` だった。`dsatur+free` や `per-stage warm-start`、最新での `shift` 検証も未整備。 | 割当バイナリ $x_{ik}$ 上の区間変数・クリーク制約・Z 反転対称性破壊で MILP を再定式化し、`dsatur+free` と `per-stage warm-start`・`shift` アブレーションを決定版ベンチマークに追加する。 |
| **ベンチマークの偏りと `masuta` 公開性** | 公開 3 データのうち `dblp_tpami`（$K=3$, 自由辺 84.1%）と `marseille_fixed`（$P(z)=0$ 固定）が単純で、実質 `dblp_tvcg` 1 件に偏っていた。`masuta` の公開範囲・衝突点が未整理。 | **`masuta.csv` 中心（退化点最小分離済み）＋公開中〜大規模データ 2〜3 件追加**へ拡張。公開可否に応じて「実名公開」または「匿名 ID＋座標のみ」へ統一する。 |

---

## 2. 改訂後の 3 つの貢献（6 ページ VisNotes 構成核）

### C1：投影偽交差・貫通・柱長を統合した高速 2.5D 層最適化と厳密下界評価
入力の XY 座標およびハイパーエッジ所属関係を固定し、重なりグラフ $C$ の適正彩色制約 $z_i \ne z_j$（$(i,j)\in E(C)$）の下で以下を最小化する：

$$
\min_{z \in \{0,\dots,K-1\}^{|E|}} \; B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z) + \lambda \, \bar{C}_{\mathrm{fp, 4dir}}(z)
$$

- **項の役割と理論根拠**：
  - $B(z) = \sum_v s_v$（総柱長）の平坦プラトーとハブ犠牲を、**$F_{\mathrm{shared}}$ の代数的サンドイッチ定理** $\frac{1}{2}\sum_v d_v s_v^2 \le F_{\mathrm{shared}}(z) \le \frac{1}{4}\sum_v d_v^2 s_v^2$ により $F_{\mathrm{scaled}}(z)$ が解消する（[上下界の導出](docs/visnotes-span-bound.md)）。
  - $P(z)$ は非所属有効面による垂直柱の貫通を抑える視点不変 3D 指標（次期計測では厳密内部貫通 `v_low < fz < v_high` と境界一致を明確に区別）。
  - **$\bar{C}_{\mathrm{fp, 4dir}}(z)$（新規昇格）** は仰角 $35^\circ$・4 方位（$45^\circ, 135^\circ, 225^\circ, 315^\circ$）の投影偽交差数の平均であり、180° 反転対称性により Z 反転（$z \mapsto K-1-z$）不変性を保ったまま特定方位への過適合を防ぎ、3D コンパクト性と斜め投影視認性を両立させる。単視点版（`proj35_w05` 等）は視点特化アブレーションとして位置付ける。
- **探索とベースライン**：
  - DSatur 初期彩色＋実行可能性保存近傍（`move`・`kempe`・`swap`・`shift`、適応初期温度 $T_0$・探索内自由辺定期更新）を **C++（`native/compact_search.cpp`）へ `proj35_4dir` ごと移植して高速化**する。
  - **必須追加検証**：(1) `dsatur+free`（SA 0 回の自由辺座標降下ベースライン）、(2) `shift` 有無（`no-shift`）と `per-stage` 予算による `warm-start`（$K+1, K+2$）、(3) 割当バイナリ $x_{ik}$ 区間変数＋クリーク制約＋対称性破壊による **MILP 再定式化（[visnotes_exact.py](experiments/visnotes_exact.py)）** で `organ_*` ($E=24\text{–}41$)・`dblp_tpami` 等の厳密最適解・タイト下界を計測。

### C2：XY 保持設定の定式化、XY–Z パラドックス解明、および層数不変の局所形状修復
- **XY–Z パラドックス**：Qu et al. (2022) 等の全面 2D 正多角形化が共有 0 偶然重なり（`2,422 → 5,420` 等）を増やし $\omega(C)$ / $K$ を `39 → 71`（`≥69` 下界）へ倍増させる機序を共有頂点数別（0 / 1 / 2 / $\ge 3$）の重なり分解で実証する。
- **前向きな両立策**：
  1. **退化点分離**：`cleaned_masuta` の座標衝突（`minimum_node_distance = 0.0`）を決定論的最小摂動で解消し、有効な多角形幾何・重なり判定を保証する。
  2. **層数不変の局所形状修復**：元の彩色（層数 $K$）で同層衝突を起こす移動および自己交差・非所属頂点包含増加を棄却する制約下で、鋭い突起や細長さを抑える局所形状修復（[visnotes_agenda_b_01](https://vdslab.esa.io/posts/9289) 系）を統合・評価し、「2D 視認性の改善」と「2.5D 層数不変」の両立条件を示す。

### C3：3D–投影トレードオフ制御を備えたインタラクティブ 2.5D ビューアと 1-hop メンタルマップ保持
- **トレードオフの発見と制御**：純 3D 最適化（$B, P(z)$ のみ）と低仰角（35°）投影混雑のトレードオフ、および仰角・層間隔スイープにおける勝利領域の非単調性（`visnotes_options_study_01` Option 3）を特性化する。
- **ビューア設計と 1-hop 正当化**：[viewer_visnotes.html](viewer_visnotes.html) / [viewer_visnotes.js](viewer_visnotes.js) の正射影・層間分割柱遮蔽・接点ソケット・層ガイドプレート・Z スライス・1-hop Focus+Context を用いて事例と 1 分補足動画を示す。あわせて、焦点頂点切替時における文脈面の Z 層一致率（**1-hop メンタルマップ保持指標**）を定量化し、局所再配置ではなく全体 Z 最適化を使う理由を裏付ける。

---

## 3. 確認済みの基準実験値（`visnotes_options_study_01` 実測抜粋）

`visnotes_options_study_01`（5 seeds 中央値、独立 `STRtree` 検証にて全 275 件制約違反 0・単体テスト 138 件合格、[実験報告](results/experiments/visnotes_options_study_01/report.md)）で以下を確認済み。

| 入力 | 手法 | $K$ | $B$ | $P(z)$ | 35° overdraw | 35° FP | 4方位平均 FP |
|---|---|---:|---:|---:|---:|---:|---:|
| `dblp_tvcg` | `greedy-input` (ref) | 10 | 704 | 81 | 7,826 | 632 | - |
| `dblp_tvcg` | `dsatur` (ref) | 10 | 675 | 79 | 7,932 | 659 | - |
| `dblp_tvcg` | `base_py` ($\gamma=0.25$) | 10 | 386 | 19 | 8,124 | 661 | 679.0 |
| `dblp_tvcg` | `proj35_w05` (単視点) | 10 | 412 | 18 | 7,887 | 521 | 654.2 |
| `dblp_tvcg` | **`proj35_4dir_w10` (4方位)** | 10 | **402** | **19** | **7,835** | **599** | **604.0** |
| `cleaned_masuta` | `greedy-input` (ref) | 45 | 9,180 | 2,158 | 14,624 | 916 | - |
| `cleaned_masuta` | `base_py` ($\gamma=0.25$) | 40 | 5,406 | 1,371 | 13,279 | 1,011 | 1,173.8 |
| `cleaned_masuta` | **`proj35_4dir_w10` (4方位)** | 40 | **5,347** | **1,307** | **13,554** | **865** | **1,078.2** |
| `organ_urologic` | `base_py` / `proj35_4dir_w10` | 10 / 10 | 169 / **166** | 14 / **13** | 19,918 / **18,887** | 40 / 40 | 43.0 / **41.2** |
| `organ_gynecologic` | `base_py` / `proj35_4dir_w10` | 14 / 14 | 251 / **247** | 13 / 14 | 7,826 / 8,269 | 29 / **24** | 43.0 / **41.8** |

---

## 4. ベンチマーク構成とデータ公開ポリシー

1. **コア独自データ（`masuta.csv` 中心）**:
   - `cleaned_masuta`（375 辺・454 頂点）および臓器別サブグラフ 3 種（`organ_hematolymphoid`, `organ_urologic`, `organ_gynecologic`）。
   - **必須修復**: `Basal cell carcinoma` と `Basaloid-squamous carcinoma` の座標衝突（`minimum_node_distance = 0.0`）を決定論的最小分離で修復し、臓器別抽出ルールをコード・来歴ログとして明文化する。
   - **公開範囲ポリシー**: 公開可否が承認されれば実名表記、不可の場合は論文図表を匿名 ID 表記（例：`V90`, `E12`）とし、公開再現パッケージでは匿名化座標・構造または公開データ群のみを提供する形へ統一する。
2. **公開ベンチマークの拡張（既設 3 件＋新規 2〜3 件）**:
   - 既設：`dblp_tvcg`, `dblp_tpami`, `marseille_fixed`。
   - **新規追加（2〜3 件）**: `HGPolyVis` 公開 `.er` サンプル（例：`TOR` や別領域サンプル）や公開中規模ハイパーグラフ（例：`email-Enron` / 共著ネットワーク等）を 2〜3 件取り込み、非自明な中〜大規模公開ベンチマーク層を厚くする。
3. **XY–Z トレードオフ専用**: `original` ＋ 整形済み条件（`paper`, `scalable`, `arrange`）＋ 層数不変局所修復版。

---

## 5. 2026-12-03 → 2027-01-04 実行計画と 12/14 Go/No-Go ゲート

### Phase 1：実装・理論補強・データ拡充（12/03 〜 12/06）
1. **未コミット整理**: ブランチ `codex/visnotes-options-study-01` 上の `visnotes_options_study_01` 変更をコミット・PR 整理する。
2. **C++ 移植 (`proj35_4dir`)**: `solve_layers_compact.py` および `native/compact_search.cpp` に `proj35_4dir`（180° 反射対称増分評価含む）と厳密内部 $P(z)$ 判定を組み込み、`native` バックエンドを再ビルド・単体テスト化する。
3. **MILP 再定式化 ([visnotes_exact.py](experiments/visnotes_exact.py))**: 割当バイナリ $x_{ik}$ 上の区間変数（頂点 $v$ ごとの $\sum_k (u_{vk} - l_{vk})$）、最大クリーク制約、Z 反転対称性破壊を導入し、`organ_*` ($E=24\text{–}41$) や `dblp_tpami` 等での最適性ギャップを改善・検証する。
4. **データ拡張と C2 局所修復**: `cleaned_masuta` の `min_distance=0.0` 最小分離修復、公開データ 2〜3 件の取り込み、および層数不変の局所形状修復パイプラインを統合する。

### Phase 2：決定版統合ベンチマーク（12/07 〜 12/10）
- 拡張全データセット（`masuta` 4 種＋公開 5〜6 種＋`original` 系）に対し、単一スレッド・統一予算で以下を一括実行し独立 `STRtree` 検証を通す：
  - **手法比較**: `greedy` 3 順、`dsatur`、**`dsatur+free`**、`tree_sa`、提案基本法（`B+αF+γP`）、提案 4 方位法（`+proj35_4dir`）、単視点対照（`proj35_w05`）。
  - **探索アブレーション**: 近傍別（`no-shift` 含む）、`per-stage warm-start`（$K+1, K+2$）、$\lambda_{\mathrm{proj}}$ 感度。
  - **C2・C3 検証**: 層数不変局所修復の前後比較、**1-hop メンタルマップ保持指標（焦点切替時の Z 層一致率）**、35°/75°/4 方位投影指標、MILP 最適性ギャップ。

### Phase 3：ビューア事例・6 ページ実寸 PDF 試作と 12/14 判定（12/11 〜 12/13 → **12/14**）
- [viewer_visnotes.html](viewer_visnotes.html) / [viewer_visnotes.js](viewer_visnotes.js) 上で `proj35_4dir` 配置（DBLP + 臓器パネル + `cleaned_masuta`）を描画し、**Fig. 1（1-hop Focus+Context 比較）**・XY–Z 比較図・ベンチマーク図・事例図を **IEEE VGTC 6 ページ書式の実寸 PDF** に組み込む。

### ★ 12月14日 Go / No-Go 最終判定基準（全 5 条件）
1. **C++ 統合ソルバーの優位と独立検証**: 拡張ベンチマーク（`masuta`＋公開 5〜6 件）全件で制約違反 0・独立 `STRtree` 検証を通過し、`proj35_4dir` が 3D 指標（$B, P(z)$）と 35°・4 方位投影指標の双方で `greedy` / `dsatur` / `dsatur+free` に明確に勝っていること。
2. **厳密下界の成立**: 強化版 MILP により臓器サブグラフ等の実データで実効的な最適性ギャップ（現行 `94.7%` からの大幅改善）を示せていること。
3. **C2 両立の実証**: 層数不変の局所形状修復により、$K$ を増やさず（かつ退化点 0 件で）形状品質を改善できることを定量・図版で示せていること。
4. **視覚的説得力の実寸確認**: 実寸 6 ページ PDF 上の Fig. 1・事例図および 1-hop メンタルマップ保持指標により、2D・従来 First-fit に対する提案 2.5D＋ビューアの優位が一目で伝わること。
5. **データ公開範囲の確定**: `masuta` 由来データの公開可否（実名 vs 匿名 ID・再現範囲）が確定済みであること。

> 12/14 時点で 1 項目でも未達の場合は VisNotes への強行投稿を見送り、EuroVis 2027 Short Papers または IEEE VIS 2027 Short Papers へ切り替える。

### Phase 4：執筆・動画収録・提出（Go 判定時：12/15 〜 01/04）
- **12/15〜12/21**: Three.js ビューアによる 1 分補足動画収録、IEEE VGTC 6 ページ英語初稿完成。
- **12/22〜12/28**: 模擬査読（Qu 2017/2022・Oliver 2024/2025 との差分、PAOHvis/UpSet 対比、3D 遮蔽議論の点検）、本文全数値と保存 JSON の突合監査。
- **12/29〜01/03**: 匿名化・書式・参照チェック完了、**1月3日中に PCS 投稿**（締切 1月4日 23:59 AoE）。
