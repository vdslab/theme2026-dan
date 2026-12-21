# PacificVis 2027 VisNotes に向けた研究計画（2026-12-17 改訂第 2 版：Z 駆動・有界 XY 緩和＋Canopy-Free＋Adaptive Z 統合計画）

本計画書は、**IEEE PacificVis 2027 VisNotes（締切：2027年1月4日 23:59 AoE、最大 6.0 ページ・参考文献込み、Algorithm & Technique トラック）** での採択を目指し、既に実装・計測完了済みの 2.5D 層最適化基盤（ブランチ `feat/visnotes-canopy-adaptive-z`、公開 6 ベンチマーク決定版 [esa #9566](https://vdslab.esa.io/posts/9566)、$|E|\ge 1{,}000$ 大規模公開 7 件 [esa #9567](https://vdslab.esa.io/posts/9567)、青一色統一＋Adaptive Z 切替対応 WebGL 1-hop ビューア）を土台に、直近の徹底視覚監査（[visual_readability_audit_20261217.md](results/reports/visual_readability_audit_20261217.md)）で露呈した **「固定 XY の幾何学的天井」と「描画・評価スケールの乖離」** を正面から突破するため、**「Z 駆動・有界 XY 緩和（Z-Driven Bounded XY Relaxation）」** を中核へ統合した実行計画である（[esa 報告 #9570](https://vdslab.esa.io/posts/9570)）。

> **着手前確認・ルール遵守事項（2026-12-17）**:
> - **確認済み `AGENTS.md`**:
>   - 実装・実験リポジトリ：`c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
>   - 論文執筆リポジトリ：`c:\Users\shink\evico\pacificvis2027-visnotes-dan\AGENTS.md`
> - **esa 原文の確認状況**: [esa 原文 #9193](https://vdslab.esa.io/posts/9193) は親エージェントが API 経由で取得・全文確認済みであり、本計画書は同原文の方針・未決事項（Qu et al. 2017 §6 のベースライン位置づけ、実行可能性保存近傍＋$B+\alpha F$＋サンドイッチ定理の採用、**XY–Z パラドックスの知見**、公開ベンチマークへの統一、3D 遮蔽批判への定量・視覚・ビューア応答）および徹底視覚監査レポート（[visual_readability_audit_20261217.md](results/reports/visual_readability_audit_20261217.md)）の指摘事項すべてと照合して策定している。
> - **研究の 2 大アピール軸の堅持**:
>   1. **可視化ビジュアルの見栄えを直接高める最適化定式の提案**（Z 駆動・有界 XY 緩和 ＋ Canopy-Free Layering ＋ 総高さ固定 Water-Filling Adaptive Z-Spacing ＋ 公平な固定ステップ WYSIWYG 幾何整合スケール）
>   2. **ハイパーグラフの幾何・視覚構造から発想した独自ヒューリスティックの提案**（Z 診断ボトルネック駆動 XY 緩和：Hitting-Set 優先 `Clique-Breaker` / `Canopy-Slide` / `Piercing-Pushout` ＋ 既実証の `Clique-Core & Shell Layering` ＋ `Visual-Defect-Driven Guided SA`）
> - **運用・保護・報告ルール**:
>   - 原本データ・既存表示用 JSON・過去の実験結果（`visnotes_canopy_bench_01`, `visnotes_scale_1k_bench_01` 等）は一切上書きしない。
>   - 新規実装・実験は専用 Git ブランチ **`feat/visnotes-z-driven-bounded-xy`** を切って作業し、論文採用値はすべて `git_dirty=false`・単一スレッド BLAS・独立監査済み（違反 0）とする。
>   - 各フェーズ終了後、**青一色統一・WYSIWYG スケール整合の全体および局所ビジュアル比較画像** を必ず生成して本文へ織り込み、`python tools/post_esa_report.py --upload-images ...` で esa へ報告する（末尾は必ず `## 結論と今後の展望`）。

---

## 1. 改訂の動機：徹底視覚監査が暴いた 4 層の壁と「Z 駆動・有界 XY」への必然性

### 1.1 既存基盤の達成点・視覚監査の結論・実測 $W_{ij}=0$ 構造プロファイル
前版（`feat/visnotes-canopy-adaptive-z`）において、Canopy-Free Layering＋Water-Filling Adaptive Z-Spacing＋2 つの新ヒューリスティック（CCS + Guided SA）は、公開 6 ベンチマーク（261 runs `verified=true`）および $|E|\ge 1{,}000$ 大規模公開 7 件（205 runs `verified=true`）の **全 13 件すべてで独立厳密 Union 指標 $\mathrm{MVAR}$・$\mathrm{SOP}_{50}$・$B_{\mathrm{phys}}$・$P(z)$ を `Legacy-4Dir` より改善** した。

しかし、全 11 枚の比較図とビューアを人間の目で徹底監査した結果（[visual_readability_audit_20261217.md](results/reports/visual_readability_audit_20261217.md)）、**「数値が上がったにもかかわらず、現状のままでは視覚的に読みやすくなったと言えない」** という厳然たる事実が 4 層の原因として特定された。さらに、公開 6 ベンチマークの保存済み来歴データ（`pacificvis2027-visnotes-dan/data/provenance.json`）を精査すると、**高密度データにおける重なり対の大半（65%〜94%）が共有頂点ゼロ（$W_{ij}=0$）の偶然重なりである** という決定的な構造事実が浮かび上がる：

| 公開ベンチマーク | $|V|$ | $|E|$ | 有効面 $|F|$ | 総重なり $|C|$ | 共有頂点 0 重なり $|C_{W=0}|$（比率） | クリーク下界 $\omega$ | 想定レジームと Z 駆動 XY の役割 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `DBLP-TPAMI '13–'15` | 314 | 126 | 106 | 16 | **0（0.0%）** | 3 | 疎・共有結合のみ（$\tau>0$ でも不要移動ゼロの安定性確認） |
| `DBLP-TOR '13–'20` | 527 | 232 | 174 | 28 | **0（0.0%）** | 3 | 疎・共有結合のみ（安定性・無劣化確認） |
| `DBLP-THMS+ '13–'23` | 1,754 | 635 | 571 | 1,164 | **382（32.8%）** | 17 | 中大規模・共有結合比率高＋貫通多発（`Piercing-Pushout`＋`core` 表示） |
| `DBLP-TVCG '15–'17` | 1,008 | 429 | 361 | 973 | **634（65.2%）** | 10 | **中密度主役**（4 段階 Teaser・$\tau$ パレート・1-hop 事例） |
| `Marseilles '13` | 137 | 126 | 126 | 2,243 | **1,881（83.9%）** | 34 | **高層クリーク試金石**（$W_{ij}=0$ 支配・層数圧縮の直接実証） |
| `DBLP-TPAMI '13–'20` | 2,054 | 947 | 815 | 21,127 | **19,859（94.0%）** | 45 | **大規模極密集**（94% が偶然重なり・層圧縮＋Z スライス実証） |

4 層の原因と本計画での抜本対策は以下の通りである：

| 原因層 | 視覚監査で露呈した具体的欠陥 | 本改訂（Z 駆動・有界 XY 計画）での抜本対策 |
| --- | --- | --- |
| **(A) 描画・色・スケール不一致** | 多色混色による偽境界（ビューアは青一色統一済みだがレポート図・論文既存図に残存）、レポート図の高彩度コーラル赤の全面塗りによる「赤い毛玉化」、および **評価 `z_step=0.01` vs 描画 `z_vis_step` の 1.85–14.65 倍不一致による虚偽の赤塗り**。 | 全図・ビューアを **青一色＋高コントラスト濃紺輪郭＋単色明度奥行き** へ統一し全面赤塗りを廃止。最適化・評価・静的図・ビューアの 4 箇所で、データセット初期基準の **単一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$（Fixed-Step WYSIWYG）** を厳密一致させる。 |
| **(B) 固定 XY の幾何学的天井** | 入力 XY を完全凍結すると、**共有頂点 0 の偶然重なり（上表の通り高密度データで 65.2%〜94.0%）** が巨大クリーク（$\omega=34\sim 85$）を形成し、いかなる Z 最適化でも 53%〜92% の重度遮蔽と垂直壁を解消できない。 | **Z 駆動・有界 XY 緩和（Z-Driven Bounded XY）** を導入。有界変位半径 $\tau$ の下で Z 側が診断したボトルネック（近最大クリーク群の $W_{ij}=0$ 横断集合・重度傘遮蔽・活動貫通）だけをピンポイント分離し、**クリーク下界 $\omega(C)$ と層数 $K$ そのものを圧縮**する。 |
| **(C) 目的関数・Z スケール・指標の乖離** | 極薄 `Z_STEP_RATIO = 0.01`（画面幅 0.82%）と実ビューア `adaptiveLayerStep`（1.67%〜5.33%）の 2〜6 倍乖離、ペアワイズ代理 $J_{\mathrm{vis}}$ の後半低下と厳密 Union `MVAR` の逆転（`Marseilles` で `0.517→0.489` 急落、Scale-1k 3 件で `DSATUR+Guided > CCS+Guided`）、Adaptive Z の微小変化幅（$\Delta h_k \in [0.65, 1.25]$）、4 方位平均による最悪視点希釈と断片化の未捕捉。 | 実描画整合 $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上で $J_{\mathrm{vis}}$ の飽和クリップ化・CCS 後摂動および Adaptive Z の $\beta_{\mathrm{reg}}$ 感度を Phase 1A で診断・再較正し、人間知覚に直結する **高可視・非断片化率 $\mathrm{CVR}_{80}$**・**Z-Slice 局所窓可視率 $\mathrm{MVAR}_{w=5}$**・**最悪方位 $\mathrm{SOP}_{50,\mathrm{worst}}$** を追加導入する。 |
| **(D) 提示・比較設計の無理** | $K=34\sim 85$ 層・数百〜千枚超を 1 枚の静止全体図で比較しようとする無理、頂点・垂直柱の非描画、XY ズームのみで Z スライス帯を切り出していない点。 | 中密度（$K\le 10$）の 4 段階全体比較と、高層データの **「$\tau=0$ 高層壁 vs $\tau>0$ 層圧縮（同一 $\delta_{\mathrm{vis}}$ による物理高さ縮小）＋Z スライス帯 / 1-hop Focus+Context（青一色＋柱・貫通強調）」** へ役割分担し、Operating Regime を誠実に明示する。 |

### 1.2 従来の二項対立（XY–Z パラドックス vs 固定 XY 天井）の打破と先行研究差別化
先行研究ライブラリ（[文献一覧](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/文献一覧.md>)）および本リポジトリの過去実験（[過去の実験と結果](docs/experiment-history.md)、[整形後の配置調整](polygon_arrangement.md)、`visnotes_c2_repair_01`）から、2.5D ポリゴンハイパーグラフ配置には次の **二項対立（False Dichotomy）** が存在していた：

1. **極端 A（完全固定 XY / 硬直な $\Delta C = 0$ 修復）**：メンタルマップは 100% 保存されるが、偶然の $W_{ij}=0$ 重なりクリーク $\omega(C)$ を 1 層たりとも減らせず、高密度データで $K=31\sim 85$ 層の垂直壁・遮蔽天井に突き当たる。また、$\Delta C=0$ を厳守して 2D ポリゴン形状だけを整形する既存 `Safe Local XY Repair`（`visnotes_c2_repair_01`, `DBLP-TVCG`）でも、面が丸く膨らんだ結果として下流の 4 方位斜投影 false positive が `604.0 → 673.25`（**`+11.5%` 悪化**）するミクロな XY–Z パラドックスが実測されている。
2. **極端 B（無制約 2D 整形・構造簡略化：Qu et al. `#1/#7`, Oliver et al. `#5/#6`）**：要素の統合削除や大幅な頂点移動により元の空間配置（メンタルマップ）が失われるうえ、2D ポリゴン正多角形化（`paper` / `scalable`）は面を膨張させて重なり対を激増させ（過去実測：`4,431 → 8,307`）、逆に 2.5D の層数 $K$ を悪化させる **マクロな XY–Z パラドックス** を引き起こす。既存の 2D 分離後処理（`polygon_layout/polygon_arrange.py`、共有 0 重み `1.0`・共有 1–2 重み `0.25` の C++17 64 方向サポート区間分離）も Z 層のクリーク核や斜投影遮蔽を知らないまま全ペアを一様に押すため、共有 0 交差面積を 3.41% 減らすに留まった。

**本研究のブレークスルー（Z 駆動・有界 XY 緩和）** は、**「2D 品質から盲目的に XY を動かす」のではなく「2.5D の Z 最適化が診断した構造・視覚ボトルネック（近最大クリーク群の $W_{ij}=0$ 横断集合・重度傘遮蔽・活動貫通）だけを、有界変位半径 $\tau$ とガード付き単調 Z 受理ゲートの下でピンポイントに解きほぐす」** ことで、メンタルマップ保存と 2.5D 層数・遮蔽圧縮の連続的なパレート制御（$\tau=0$ を特殊ケースとして厳密包含）を実現する点にある。

| 差別化軸 | 主な先行研究 | 先行研究の限界 | 本研究の独自貢献 |
| --- | --- | --- | --- |
| **① Z 駆動・有界 XY 結合 2.5D 定式化（C1）** | Qu et al. (`#7`, `#1`), Oliver et al. (`#5`, `#6`), Evans et al. (`#24`), Feyer et al. (`#23`), Wang et al. (2026) | 2D 簡略化は要素集約・座標破棄を伴い、無制約 2D 整形は XY–Z パラドックスで層数・斜投影遮蔽を悪化させる。一方、固定 XY の 2.5D 平行平面は偶然の $W_{ij}=0$ 重なりクリークによる高層天井と傘遮蔽・密集層潰れを解消できない。 | 全頂点・全所属・境界順序を 100% 保持し、**有界変位制約 $\|\Delta \mathbf{p}_v\|\le \tau S_{\mathrm{ref}}$** の下で **(i) Z 駆動・有界 XY 緩和、(ii) 非対称 Canopy-Free Layering、(iii) 総高さ固定の強凸 Water-Filling Adaptive Z-Spacing** を公平な固定ステップ WYSIWYG スケール上で結合定式化する（$\tau=0$ が既存固定 XY を厳密包含）。 |
| **② Z–XY 協調・視覚障害駆動ヒューリスティック（C2）** | Brélaz (1979 DSATUR), Jin et al. (`#34` MSCP), Jabrayilov et al. (`#30` CGLP), Gansner et al. (`#36`) | 汎用彩色・無作為 SA は面積階層や視覚障害を活用せず、既存 2D 分離法も Z 層のクリーク核や斜投影遮蔽を知らないまま一様に押すため非効率である。 | 既実証の **Clique-Core & Shell Layering**（構築軸）と **Visual-Defect-Driven Guided SA**（Z 探索軸）に、Z 診断ホットスポットへ作用する **Z-Driven Bottleneck XY Relaxation**（Hitting-Set 優先 `Clique-Breaker` / `Canopy-Slide` / `Piercing-Pushout` ＋ガード付き単調 XY–Z Paradox Guard）を交互結合する。 |
| **③ 青一色 WYSIWYG 表現・1-hop ビューア＆知覚整合評価（C3）** | McGee et al. (`#2`), Collins et al. (`#16`), Riche & Dwyer (`#20`), Alsallakh et al. (`#27`) | 多色半透明の重ね描きによる偽色・偽境界、代理指標と実描画スケールの不一致、高層スタックでの俯瞰限界が視覚可読性を阻害する。 | **青一色＋濃紺輪郭＋単色奥行き** と **最適化＝評価＝描画＝ビューアの固定ステップ WYSIWYG 一致** を確立し、厳密 Union 指標（$\mathrm{MVAR}$, $\mathrm{SOP}_{50}$, $\mathrm{SOP}_{50,\mathrm{worst}}$, 非断片化 $\mathrm{CVR}_{80}$, Z-Slice 窓 $\mathrm{MVAR}_{w=5}$）＋メンタルマップ指標（変位・$k$-NN 保存）＋青一色 1-hop ビューアで多角実証する。 |

---

## 2. 貢献①（C1）：Z 駆動・有界 XY 結合 2.5D 見栄え最適化定式化

入力は 2D 座標 $\mathbf{P}^{(0)} = \{\mathbf{p}_v^{(0)}\}_{v \in V} \subset \mathbb{R}^2$ を持つハイパーグラフ $H=(V, E)$ とする。各ハイパーエッジ $e_i \in E$ のうち $|V_i| \ge 3$ の面は入力境界順の多角形 $P_i(\mathbf{P})$、$|V_i| \le 2$ は線分・単項要素を成す。全頂点・全所属・ポリゴン境界順序を 100% 無損失保存したまま、**(1) 有界変位 XY 座標 $\mathbf{P}$、(2) 整数層配置 $z \in \{0,\dots,K-1\}^{|E|}$、(3) 総高さ固定の連続層間隔 $\Delta h \in \mathbb{R}^{K-1}$** の 3 変数を結合最適化する。

### 2.1 有界メンタルマップ制約と局所トポロジー・形状安全ガード
入力点群の正規化基準スパンを $S_{\mathrm{ref}} = \max(\operatorname{ptp}_x(\mathbf{P}^{(0)}), \operatorname{ptp}_y(\mathbf{P}^{(0)}))$ とし、許容変位予算 $\tau \ge 0$（代表設定：$\tau \in \{0.00, 0.02, 0.04, 0.06, 0.10\}$）に対して実行可能 XY 集合 $\mathcal{F}_{\mathrm{XY}}(\tau)$ を次で定義する：

1. **有界変位球（Bounded Displacement Ball — 全頂点 $v \in V$）**：
   $$\|\mathbf{p}_v - \mathbf{p}_v^{(0)}\|_2 \le \tau \, S_{\mathrm{ref}} \qquad (\forall v \in V).$$
   $\tau = 0$ のとき $\mathcal{F}_{\mathrm{XY}}(0) = \{\mathbf{P}^{(0)}\}$ となり、既存の完全固定 XY 設定を厳密に特殊ケースとして包含する。2 頂点エッジ（$|V_i|=2$）の端点や孤立頂点も同一の有界球制約に従う。
2. **局所単純性・位相保存ガード（初期非単純・退化面エッジケース対応）**：
   - 頂点集合 $S \subseteq V$ を移動した際、影響を受ける全ポリゴン $e \in I(S)$ について検査する（移動しない遠方ポリゴンの初期状態によって全移動が凍結される誤棄却を防ぐ）。
   - 初期状態 $\mathbf{P}^{(0)}$ で単純かつ面積正（`is_valid` かつ $A_i^{(0)} > 10^{-12} S_{\mathrm{ref}}^2$）である影響面 $e$ は、移動後も厳密に単純多角形（自己交差ゼロ、`is_valid`）かつ符号付き面積の符号不変（向き反転禁止）を維持する。
   - 初期時点で既に非単純・退化している例外的な入力面を含む場合は、その構成頂点を凍結（または `buffer(0)` 面積・妥当性の悪化を禁止）して安全に扱う。
   - 移動頂点と他の全頂点間の最小距離が $d_{\min}(v; \mathbf{P}) \ge \max(10^{-4} S_{\mathrm{ref}},\; 0.35\, d_{\min}(v; \mathbf{P}^{(0)}))$ を満たす（頂点潰れ・2 頂点エッジ縮退防止）。
3. **局所形状品質ガード（歪み・過度な膨縮の防止）**：
   - 初期有効な影響面 $e \in I(S)$ に対し、面積比 $A_i(\mathbf{P}) / A_i(\mathbf{P}^{(0)}) \in [0.65, 1.45]$（小面の消滅や大面の過度膨張を禁止）。
   - 正多角形乖離率 $R(P_i) = \mathrm{perim}(P_i)^2 / (4 n_i \tan(\pi/n_i) A_i)$ および凸包面積欠損率 $D_{\mathrm{hull}}(P_i) = 1 - A_i / \operatorname{area}(\operatorname{conv}(P_i))$ の悪化を許容上限内（個別乖離率増加 $\le 15\%$、全体平均乖離率増加 $\le 5\%$、凸包欠損増加 $\le 0.05$）に抑制する。
   - **重要**：旧 `Safe Local XY Repair` の硬直な「$\Delta C = 0, \Delta K = 0$」制約は撤廃し、**重なりグラフ $C(\mathbf{P})$ の改善（$\omega(C)$ や $K$ の削減）を積極的に許容・駆動しつつ、悪化（XY–Z パラドックス）だけを禁止する**。

### 2.2 公平な固定ステップ WYSIWYG 幾何整合 Z スケール（Fixed-Step Visual-Matched Elevation）
視覚監査で露呈した「評価 `Z_STEP_RATIO = 0.01`（画面幅 0.82%）vs 描画 `z_vis_step`・ビューア `adaptiveLayerStep`（1.67%〜5.33%）の 1.85–14.65 倍乖離」を根絶しつつ、**層数 $K$ が異なる手法間（例：$\tau=0$ で $K=34$ vs $\tau>0$ で $K=22$）での不公平な Z スケール交絡（$K$ が減るだけで 1 層ステップが広がって `MVAR` が水増しされる罠）を完全に排除する**ため、各データセットの初期入力 $\mathbf{P}^{(0)}$ から決まる基準層数 $K_{\mathrm{ref}} = K_{\mathrm{DSATUR}}(\mathbf{P}^{(0)})$ によって **1 データセットあたり 1 つの定数ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$** を確定し、最適化（`solve_layers_compact.py`）・独立 Union 評価器（`experiments/visnotes_visibility.py`）・静的比較図（`render_visual_report.py`）・WebGL ビューア（`viewer_visnotes.js`）の 4 箇所すべてで厳密共有する：

$$
\delta_{\mathrm{vis}}(K_{\mathrm{ref}}) =
\begin{cases}
0.030, & K_{\mathrm{ref}} \le 1, \\
\operatorname{clip}\!\left(\dfrac{0.48}{K_{\mathrm{ref}} - 1},\; 0.024,\; 0.055\right), & 2 \le K_{\mathrm{ref}} \le 16, \\
\operatorname{clip}\!\left(\dfrac{0.75}{K_{\mathrm{ref}} - 1},\; 0.016,\; 0.032\right), & K_{\mathrm{ref}} \ge 17,
\end{cases}
\qquad
z_{\mathrm{proj}}(k) = h_k \cdot \delta_{\mathrm{vis}}(K_{\mathrm{ref}}) \cdot \cos\phi \quad (\phi = 35^\circ).
$$

- **実コード `viewer_visnotes.js`（L327–331 `adaptiveLayerStep(maxHeight)`）との完全一致**：上記閉形式は既存ビューアの実計算値と 1 桁のズレもなく一致する（$K_{\mathrm{ref}}=3 \Rightarrow 0.0550$、$K_{\mathrm{ref}}=10 \Rightarrow 0.0533$［総高さ $0.480$］、$K_{\mathrm{ref}}=17 \Rightarrow 0.0320$［総高さ $0.512$］、$K_{\mathrm{ref}}=34 \Rightarrow 0.0227$［総高さ $0.750$］、$K_{\mathrm{ref}}=46 \Rightarrow 0.0167$［総高さ $0.750$］、$K_{\mathrm{ref}}=85 \Rightarrow 0.0160$）。
- **公平比較の厳密保証（交絡ゼロ）**：同一データセット上では、`Greedy`・`Legacy-4Dir`・`Proposed-FixedXY`（$\tau=0$）・`Blind-XY-Sep`・`Proposed-ZBoundedXY`（全 $\tau$）のすべてが **同一の 1 層物理ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$** で最適化・評価・描画される。そのため、$\tau>0$ で $K$ が圧縮された場合、(i) 物理総高さ $(K-1)\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ の縮小が誇張なくそのまま視覚化され、(ii) `MVAR`・$\mathrm{CVR}_{80}$ の向上は純粋に構造改善と遮蔽解消のみに起因する。
- **補助ログの明確分離**：(a) 既存 Phase 3A / Scale-1k との連続性確認用に従来 `0.01` スケール値、(b) 層数圧縮後に同じ表示箱高さ $H_{\mathrm{ref}} = (K_{\mathrm{ref}}-1)\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ へ引き伸ばした場合の「Fixed-Box 視覚余白ボーナス」は、主評価（Fixed-Step WYSIWYG）と厳格に分離した補助欄にのみ記録する。

### 2.3 3 階層結合最適化定式化

#### (1) Z 層配置（Canopy-Free Layering — 既存 C++17 `SearchInputV4` 継承＋乖離対策）
座標 $\mathbf{P}$ における重なりグラフ $C(\mathbf{P}) = \{(i,j) \mid \operatorname{area}(P_i(\mathbf{P}) \cap P_j(\mathbf{P})) > 10^{-9}\}$ の下で、同層重なりゼロ制約 $|z_i - z_j| \ge 1$ を満たす整数層 $z \in \{0,\dots,K-1\}^{|E|}$ を次式で最適化する：

$$
\min_{z} \; J_{\mathrm{vis}}(z;\, \mathbf{P}) = B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z;\, \mathbf{P}) + \lambda \Omega_{\mathrm{asym}}(z;\, \mathbf{P})
\quad \text{s.t.}\quad |z_i - z_j| \ge 1 \;\; (\forall (i,j)\in E(C(\mathbf{P}))).
$$

- 投影面積のヤコビアン正規化 $A_v^{\mathrm{proj}} = A_v \sin\phi$、共有なし／共有ありの非対称傘係数 $c(u\to v)$、2 軸 180° 反射畳み込みによる長さ $K$ テーブルと C++17 CSR 差分評価（`SearchInputV4`）を、新スケール $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 対応に拡張して継承する。
- **視覚監査フィードバック（$J_{\mathrm{vis}}$ vs `MVAR` 逆転・CCS 局所谷の解消）**：Phase 3A（`Marseilles` 10k→20k での `MVAR` `0.517→0.489` 急落）および Scale-1k（代表 3 件すべてで `DSATUR+Guided > CCS+Guided`）で判明した「ペアワイズ多重計上による代理目的と厳密 Union `MVAR` の乖離」および「CCS 初期解の局所谷固定化」を Phase 1A で定量診断する。具体的には、$\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上での $\lambda$ 感度・被覆上限クリップ（過密下層への重複ペナルティ飽和）・CCS 初期解への軽量初期温度／摂動導入を検証し、代理目的改善と厳密 `MVAR` 改善の整合性を回復する。

#### (2) Z 駆動・有界 XY 緩和エネルギー（新規中核定式 — §3.2 オペレータと 1 対 1 結合）
現在の Z 配置 $z$ から抽出された 3 種類の **Z 診断ボトルネック集合** — (a) 近最大クリーク群の横断対象となる共有頂点ゼロ重なり対 $\mathcal{E}_{\mathrm{clq}}(z, \mathbf{P})$、(b) 残存する重度傘遮蔽ペア $\mathcal{E}_{\mathrm{can}}(z, \mathbf{P})$、(c) 活動中の非所属貫通イベント $\mathcal{P}_{\mathrm{active}}(z, \mathbf{P})$ — に対し、$\mathbf{P} \in \mathcal{F}_{\mathrm{XY}}(\tau)$ 上で次の結合緩和エネルギーを最小化する：

$$
E_{\mathrm{XY}}(\mathbf{P};\, z, \mathbf{P}^{(0)}) =
w_{\mathrm{clq}} \sum_{(i,j)\in \mathcal{E}_{\mathrm{clq}}} \frac{\operatorname{ov}(P_i, P_j)}{\min(A_i^{(0)}, A_j^{(0)})}
+ w_{\mathrm{can}} \sum_{(u,v)\in \mathcal{E}_{\mathrm{can}}} c(u\to v)\,\bar{\rho}(u\to v;\, \mathbf{P}, z)
+ w_{\mathrm{prc}} \sum_{(v,f)\in \mathcal{P}_{\mathrm{active}}} \frac{d_{\mathrm{in}}(\mathbf{p}_v, \partial P_f)^2}{S_{\mathrm{ref}}^2}
+ w_{\mathrm{bar}} \sum_{(i,j)\in \mathcal{N}_{\mathrm{new}}(\mathbf{P})} \frac{\operatorname{ov}(P_i, P_j)}{\min(A_i^{(0)}, A_j^{(0)})}
+ w_{\mathrm{anc}} \sum_{v \in V} \frac{\|\mathbf{p}_v - \mathbf{p}_v^{(0)}\|_2^2}{S_{\mathrm{ref}}^2}
+ w_{\mathrm{shp}} E_{\mathrm{shape}}(\mathbf{P}; \mathbf{P}^{(0)}).
$$

ここで $\mathcal{N}_{\mathrm{new}}(\mathbf{P}) = C(\mathbf{P}) \setminus C(\mathbf{P}^{(0)})$ は移動により新たに発生した重なり対（新規重なり障壁 $w_{\mathrm{bar}} \gg w_{\mathrm{clq}}$）、$E_{\mathrm{shape}}$ は影響面の面積比・正多角形乖離率の正則化残差である。
- **数式とアルゴリズムの厳密一致（装飾数式ゼロ）**：§3.2 の 3 専用 XY オペレータは、それぞれ第 1 項（`Clique-Breaker`）・第 3 項（`Piercing-Pushout`）・第 2 項（`Canopy-Slide`）を直接降下させる **局所ブロック座標降下の探索方向提案器** として機能し、ラインサーチによるステップ幅 $\eta$ の決定とバッチ更新の採否を **この $E_{\mathrm{XY}}$ の厳密減少（局所差分評価）＋ §2.1 ハード制約** によって統一判定する。
- **なぜ XY–Z パラドックスを起こさないか**：(1) 分離力は Z 診断ボトルネック集合のみに作用し無関係面を膨張させない、(2) 新規重なり障壁（$w_{\mathrm{bar}}$）・アンカー項（$w_{\mathrm{anc}}$）・形状保存項（$w_{\mathrm{shp}}$）が連鎖衝突を抑え込む、(3) ラウンド末の **ガード付き単調 Z 受理ゲート（§3.3）** が $K$・`MVAR`・$B_{\mathrm{phys}}$ の劣化を構造的に拒絶する。

#### (3) 総高さ固定・強凸 Water-Filling Adaptive Z-Spacing（既存 KKT 厳密解法継承＋感度点検）
最終の整数層配置 $z^*$（層数 $K^*$）と座標 $\mathbf{P}^*$ に対し、総高さ $H_{\mathrm{total}} = K^* - 1$ を等間隔と同一に固定した強凸 Water-Filling 問題（既存実装・KKT 残差 $< 3\times 10^{-14}$）を解く。視覚監査で指摘された「`beta_reg = 0.50` 下での $\Delta h_k \in [0.65, 1.25]$ 微小化」を踏まえ、新スケール $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上で $\beta_{\mathrm{reg}} \in \{0.05, 0.15, 0.30, 0.50\}$ の感度を Phase 1A で検証し、肉眼で識別可能な余白配分と厳密 Union 改善（$\mathrm{MVAR}, \mathrm{CVR}_{80}, B_{\mathrm{phys}}$）を両立する設定を確定する。

---

## 3. 貢献②（C2）：Z–XY 協調・視覚障害駆動の独自ヒューリスティック群

本手法のアルゴリズム的独自性は、**① 構築軸（CCS）・② Z 探索軸（Guided SA）・③ XY 緩和軸（Z-Driven Bottleneck XY Relaxation）** の 3 軸を、Z の構造・視覚診断を介して交互結合する点にある。①②は既に実装・全 13 データで優位性実証済みであり、③を新設して全体ループを完成させる。

### 3.1 既実証の 2 軸（構築軸 × Z 探索軸）
1. **構築軸：Clique-Core & Shell Layering（CCS）** — 重なりグラフの最大クリーク核 $Q^*$ を面積降順のピラミッド骨格へ据え、核内順列局所改善（swap / 短窓 2-opt）で傘遮蔽と共有頂点近接性を両立したのち、同心殻順に局所視覚コスト最小の実行可能層へ展開する（既存実測：DSATUR 比初期 $J_{\mathrm{vis}}$ `-18.0%`〜`-60.4%`）。
2. **Z 探索軸：Visual-Defect-Driven Guided SA** — 実行可能性保存 4 近傍に、`Canopy-Flip`・`Hub-Squeeze`・`Piercing-Escape` の 3 専用オペレータをハイブリッド統合し、周期的ホットスポット更新で C++17 高速探索を維持する（既存実測：Scale-1k 全 14/14 ペアで Uniform SA を上回り探索時間も短縮）。

### 3.2 ★新設・XY 緩和軸：Z-Driven Bottleneck XY Relaxation（3 専用 XY オペレータ）
Z 層最適化の結果 $(z, C(\mathbf{P}), Q^*, \Omega_{\mathrm{asym}}, \mathcal{P}_{\mathrm{active}})$ を入力とし、$E_{\mathrm{XY}}$ の局所降下方向を提案する **3 種類の幾何特化 XY オペレータ** を順次適用する。

1. **`Clique-Breaker`（有界クリーク Hitting-Set 優先・$W_{ij}=0$ 切断オペレータ — 層数 $K$ 直接圧縮の主役）**
   - **多項式時間の近最大クリーク抽出（指数爆発回避）**：大規模密集グラフ（$|C|>20{,}000, \omega=45\text{--}85$）では Bron–Kerbosch 全列挙が指数爆発するため、既存の最大クリーク核 $Q^*$ に加え、彩色飽和度・重なり次数上位ノードおよび高混雑層帯から貪欲極大クリークを **有界本数（上限 $M_{\mathrm{clq}} \le 128$ 本、各サイズ $\ge \omega - 2$）** のみ高速抽出して集合 $\mathcal{Q}_{\mathrm{top}}$ を構成する（計算量 $O(M_{\mathrm{clq}} |E| \bar{d})$、数十 ms）。
   - **最小 Hitting-Set 貪欲スコアによる標的選定**：単一の最大クリークから 1 辺を切っただけでは他の重複最大クリークが残って $\omega(C)$ が減らないため、$\mathcal{Q}_{\mathrm{top}}$ 内の **未破壊クリーク群を最も多く横断する $W_{ij}=0$ ペア** を貪欲 Hitting-Set 順かつ切断容易性で優先順位付けする：
     $$\operatorname{score}_{\mathrm{brk}}(i, j) = \frac{\big|\{Q \in \mathcal{Q}_{\mathrm{top}}^{\mathrm{alive}} \mid \{i, j\} \subseteq Q\}\big|}{\max\big(\varepsilon,\; d_{\mathrm{sep}}(P_i, P_j) / S_{\mathrm{ref}}\big)},$$
     ここで $d_{\mathrm{sep}}(P_i, P_j)$ は 2 ポリゴンを引き離す最小分離推定距離（軸投影の最小食い込み深度または $\sqrt{\operatorname{ov}(P_i, P_j)}$）である。ペア $(i,j)$ の分離に成功したら、$\{i,j\}$ を含むクリークを破壊済みとして $\mathcal{Q}_{\mathrm{top}}^{\mathrm{alive}}$ から除去し、次の未破壊クリーク横断ペアへ進む。
   - **共有頂点の連鎖拘束を突破する 3 階層軟移動戦略**：ハイパーグラフでは $W_{ij}=0$ でも $P_i$ の各頂点 $v \in V_i$ が他の多数のハイパーエッジに共有されているため、単純な剛体並進は隣接面の形状ガードで即凍結しやすい（`polygon_arrangement.md` の既知教訓）。これを克服するため、分離単位ベクトル $\mathbf{u}_{ij}$ に沿って次の 3 階層フォールバック移動を順に試行し、有界球 $\mathcal{B}_\tau(\mathbf{P}^{(0)})$ への射影と $E_{\mathrm{XY}}$ 厳密降下＋局所ハード制約でステップ幅 $\eta$ をラインサーチ（$\eta \leftarrow \eta / 2$）する：
     1. **侵入頂点局所後退（Intruding-Vertex Retraction）**：$P_i \cap P_j$ の交差領域に実際に食い込んでいる $P_i, P_j$ の頂点（および交差辺の端点）のみを優先的に境界外へ引き抜く（非共有・低次数頂点を優先し、無関係な共有面への波及を最小化）。
     2. **次数逆重み軟並進（Inverse-Degree Soft Shift）**：$P_i$ の各頂点 $v$ の移動量を共有辺数 $\deg_E(v)$ に応じた重み $\alpha_v = 1 / \sqrt{\deg_E(v)}$ で減衰させ、低次数頂点を大きく・高次数ハブ頂点を小さく動かす。
     3. **1-ring 形状吸収マイクロ緩和（1-Ring Shape Absorption）**：移動頂点の 1-ring 隣接面が形状ガード境界に近づく場合、影響 1-ring 頂点に対して 1–2 ステップの局所剛体形状整合（必要に応じ既存 C++17 `polygon_layout/polygon_kernel.cpp` の剛体形状残差勾配を補助活用）を行い、歪みを周囲へ安全に逃がす。
2. **`Piercing-Pushout`（非所属貫通の境界押し出しオペレータ）**
   - **診断**：活動貫通集合 $\mathcal{P}_{\mathrm{active}} = \{(v, f) \mid f \in N(v),\; m_v(z) \le z_f \le M_v(z)\}$ から、頂点 $v$ から非所属面境界 $\partial P_f$ までの内接距離 $d_{\mathrm{in}}(\mathbf{p}_v, \partial P_f)$ が頂点 $v$ の残余変位予算内に収まるペアを優先抽出する。
   - **幾何移動**：頂点 $v$ を $\partial P_f$ 上の最近点方向へ外向きに微小マージン $\epsilon_{\mathrm{out}}$ を超えて押し出し（または $P_f$ の最近辺端点を外側へ微調整し）、$E_{\mathrm{XY}}$ 降下・形状ガード・新規重なり非増を検証する。貫通を XY 幾何レベルで消滅させることで、Z 側の自由度と視覚的明瞭さを同時に高める。
3. **`Canopy-Slide`（残存傘遮蔽の横スライド分離オペレータ）**
   - **診断**：Z 最適化後も 4 方位斜投影で重度遮蔽（$\bar{v}(v) < 0.50$ または $\Omega_{\mathrm{asym}}(u\to v)$ 上位）を引き起こしている上層大面 $u$・下層小面 $v$（$z_u > z_v$、特に $W_{uv} = 0$ または $|V_u \cap V_v| \le 1$）を抽出する。
   - **幾何移動**：下層小面 $v$ の非共有頂点群を、上層大面 $u$ の 4 方位斜投影フットプリントから最短距離で脱出する水平方向へ次数逆重み有界スライドし、$E_{\mathrm{XY}}$（第 2 項＋障壁＋アンカー＋形状）の厳密降下とハード制約で受理判定する。

### 3.3 ガード付き単調 XY–Z Paradox Guard と交互協調ループ
XY 緩和が「マクロな重なり爆発」も「ミクロな斜投影遮蔽悪化（`Safe Local XY Repair` の `+11.5%` 悪化のような罠）」も絶対に起こさないよう、以下の **交互最適化プロトコル（Alternating Z–XY Co-Optimization）** を採用する：

```text
Input:  初期座標 P^(0), 変位予算 tau >= 0, 交互ラウンド数 T_alt (既定 2〜3)
        基準ステップ delta_vis = canonical_z_step(K_ref),  K_ref = K_DSATUR(P^(0))
Step 0: Z_0 = OptimizeZ(P^(0), delta_vis)   [CCS + Defect-Driven Guided SA]
        if tau == 0: goto Step 3            (完全固定 XY モードを厳密包含)
Loop r = 1 .. T_alt:
  Step 1 (Z 診断):
        Z_{r-1} と C(P^(r-1)) から有界近最大クリーク群 Q_top (<= 128本)、
        Hitting-Set 標的 E_clq、活動貫通 P_active、残存重度傘遮蔽 E_can を抽出。
  Step 2 (有界 XY 緩和 + 局所 E_XY & STRtree 検証):
        2a. Clique-Breaker -> Piercing-Pushout -> Canopy-Slide の順に局所候補移動を提案。
        2b. 各バッチ移動ごとに
            (i)  ||p_v - p_v^(0)|| <= tau * S_ref 射影、
            (ii) 影響面 I(S) の局所単純性・向き・最小距離・面積比・形状ガード検証、
            (iii) 局所 STRtree による重なり変化チェック＆局所 E_XY 厳密降下検証
                 （新規重なり増が削減を上回る移動や E_XY 非減少の移動は即バックトラック／棄却）。
        2c. ラウンド末に Z_cand = OptimizeZ(P_cand, delta_vis) を再求解し、
            ガード付き辞書順単調受理ゲートを適用:
              - [優先受理] K(Z_cand) < K(Z_{r-1})
                           かつ 独立 MVAR(P_cand, Z_cand) >= MVAR(P^(r-1), Z_{r-1}) - eps_mvar (0.005)
                           かつ B_phys 悪化 <= +5%
              - [同層改善] K(Z_cand) == K(Z_{r-1})
                           かつ 独立 MVAR が厳密向上（かつ SOP_50・B_phys が許容悪化なし）
            条件を満たす場合のみ (P^(r), Z_r) <- (P_cand, Z_cand) を受理（未改善なら早期終了）。
Step 3 (Adaptive Z-Spacing):
        確定した (P^*, Z^*) に対し、総高さ固定の強凸 Water-Filling で連続高さ h^* を算出。
Step 4 (独立厳密監査):
        全ペア STRtree 重なり違反 0・影響面形状ガード 0 違反・有界変位 <= tau・
        delta_vis(K_ref) 固定ステップ上の厳密 Union 可視性を検証。
```

- **ガード付き単調改善保証**：Step 2c のガード付き辞書順ゲートにより、「$K$ を 1 層減らす代わりに `MVAR` や柱長を暴落させる」悪性トレードオフを排除しつつ、任意の $\tau > 0$ の最終解が必ず $\tau = 0$ 以上の品質を満たすことを構造的に保証する。
- **計算時間の見積り**：
  - 局所座標更新は `STRtree` で移動頂点の 1-ring 影響面と近傍バウンディングボックスのみ再評価すれば、1 バッチあたり数 ms で判定可能。
  - 外ループは $T_{\mathrm{alt}} = 2\text{--}3$ ラウンド（中間ラウンドの Z 最適化は軽量予算 5k–10k、最終ラウンドで 20k フル探索）とし、中規模データ（$|E|\le 635$）で数秒〜十数秒、大規模データ（$|E|\sim 1{,}000\text{--}1{,}570$）でも数十秒〜1–2 分級に収める。

---

## 4. 貢献③（C3）：青一色 WYSIWYG 表現・知覚整合評価・6 ページ論文構成

### 4.1 視覚エンコーディングの抜本刷新（ビューア＆全図表統一）
視覚監査の Priority 1–2 指摘を 100% 反映し、すべてのレポート比較図・論文図・WebGL ビューアを以下の統一ビジュアル言語へ刷新する：

1. **ポリゴン面の青一色統一＋高コントラスト濃紺輪郭**：
   - 多色パレット（Okabe-Ito 12 色・次数 5 色補間）および全面コーラル赤塗りを完全廃止する（ビューアは改修済み、レポート図と論文図生成スクリプトを全面刷新）。
   - すべてのポリゴン面を単一色相ブルー（低不透明度の淡い青）＋高コントラスト濃紺輪郭線（明瞭な線幅・高不透明度）で描き、重なり部を「混色・偽色」ではなく「青の濃度と明瞭な輪郭交差」として知覚させる。
2. **単色奥行き手がかり（Depth Cues）とハイパーグラフ構造の可視化**：
   - 単一ブルー色相のまま層高に応じた穏やかな明度グラデーション（下層＝やや暗め、上層＝明るめ）＋間引き基準層フレーム＋底面 $z=0$ の薄いフットプリント影を付与する。
   - 主要図および局所比較図では **共有頂点と垂直柱・貫通警告リング** を必ず描画し、「柱長短縮・貫通解消」を画像自体から直接読み取れるようにする。
3. **固定ステップ WYSIWYG 一致とタスク指向の比較図設計**：
   - 同一データセット内の全比較図で `canonical_z_step(K_ref)` を完全一致させる。
   - **高層データ（$K \ge 30$）の静止全体図 1 枚での強弁をやめる**。代わりに次の役割分担で人間の目に明確な差を示す：
     - **中密度全体比較（`DBLP-TVCG '15–'17`）**：`2D 平面` → `固定 XY 従来法` → `固定 XY 提案法 (τ=0)` → `Z 駆動・有界 XY (τ>0)` の全体＋同一局所拡大（変位ゴーストベクトル付き）。
     - **高層クリーク密集データ（`Marseilles '13`, `DBLP-TPAMI '13–'20`, `TVCG '13–'20 Primal`）**：① 変位 $\tau=0 \to \tau>0$ による **層数 $K$ と物理総高さの圧縮対比**（同一 1 層ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ の下で物理的なスタック高さと過密の軽減を誠実に視覚化）、② 最も混雑する **連続 4〜5 層の Z スライス帯比較**（他層は極薄ゴースト）＋ **高次数ハブの 1-hop Focus+Context（青一色＋柱・貫通リング）**。
     - **疎外周データ（`DBLP-THMS+`）**：90% コア領域へ自動フレーミング（`core` モード）して豆粒化を防ぐ。
4. **WebGL 1-hop ビューアの小拡張**：
   - 既に実装済みの「青一色統一」「Uniform / Adaptive Z 切替」「2 画面同期比較」に加え、有界 XY 緩和前後の座標比較（初期位置 $\mathbf{p}_v^{(0)}$ からの微細な変位ゴースト線トグル、または 2 画面比較での `τ=0` vs `τ>0` 同一 $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 同期閲覧）を最小差分で対応する。

### 4.2 ベンチマーク構成（主評価 6 件＋大規模スケーラビリティ補完）
非公開データは一切使用せず、すべて SHA-256 検証済みの公開データセットで構成する。

1. **主評価：公開 6 ベンチマーク（5 seed 中央値＋IQR・単一スレッド BLAS）**
   - `DBLP-TPAMI '13–'15`（$|E|=126, |C|=16, |C_{W=0}|=0\,[0.0\%], \omega=3$）：疎・共有結合のみ（$\tau>0$ での無劣化安定性＋強化 MILP 補足参照）
   - `DBLP-TOR '13–'20`（$|E|=232, |C|=28, |C_{W=0}|=0\,[0.0\%], \omega=3$）：疎・共有結合のみ
   - `DBLP-THMS+ '13–'23`（$|E|=635, |C|=1{,}164, |C_{W=0}|=382\,[32.8\%], \omega=17$）：中大規模・共有比率高＋貫通多発（`Piercing-Pushout`＋`core` フレーミング検証）
   - `DBLP-TVCG '15–'17`（$|E|=429, |C|=973, |C_{W=0}|=634\,[65.2\%], \omega=10$）：**中密度主役（4 段階 Teaser・$\tau$ パレート・1-hop ビューア事例）**
   - `Marseilles High School '13`（$|E|=126, |C|=2{,}243, |C_{W=0}|=1{,}881\,[83.9\%], \omega=34$）：**高層クリーク試金石（共有 0 偶然クリークの層数圧縮を明瞭に実証）**
   - `DBLP-TPAMI '13–'20`（$|E|=947, |C|=21{,}127, |C_{W=0}|=19{,}859\,[94.0\%], \omega=45$）：**大規模極密集（94% が偶然重なり・層圧縮＋Z スライス＋収束速度検証）**
2. **大規模スケーラビリティ補完（$|E| \ge 1{,}000$ 公開代表群・Scale-1k 資産活用）**
   - `DBLP-TVCG '13–'20 Primal`（$|E|=1{,}570, |C|=26{,}584, \omega=39, K=42$）および `Vispubdata '10–'21`（$|E|=1{,}419, |C|=20{,}881, \omega=38$）（＋時間に余裕があれば `Contact-HS Top1050`）を対象に、大規模高層データにおける Z 駆動・有界 XY の層数圧縮・Z スライス可視性向上・計算時間スケーリングを追加検証する（既計測済みの $\tau=0$ 全 7 件データも参照資産として維持）。

### 4.3 評価指標体系（循環論法ゼロ・人間知覚＆メンタルマップ両立）

| カテゴリ | 指標 | 定義と導入意図 |
| --- | --- | --- |
| **構造・層数圧縮** | 違反数 / $\omega(C)$ / $K$ / $|C_{W=0}|$ / $B_{\mathrm{phys}}$ / $P(z)$ | 同層重なり違反（厳密 0）、クリーク下界・必要層数の圧縮、共有 0 偶然重なりの削減、実空間柱長、貫通件数。 |
| **独立厳密 Union 可視性**<br>*(Fixed-Step WYSIWYG)* | $\mathrm{MVAR}$, $\mathrm{MVAR}_{\mathrm{aw}}$, $\mathrm{MVAR}_{\mathrm{worst}}$, $\mathrm{SOP}_{50}$, $\mathrm{SOP}_{50,\mathrm{worst}}$ | 同一ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上での複数上層面の厳密幾何和集合による真の可視面積率（4 方位平均・面積重み付き・最悪方位）および 50% 超隠蔽面数（4 方位平均と最悪方位の双方を誠実開示）。 |
| **★新規・知覚整合指標** | **高可視・非断片化率 $\mathrm{CVR}_{80}$**<br>**Z-Slice 局所窓可視率 $\mathrm{MVAR}_{w=5}$** | ① $\mathrm{CVR}_{80}$：可視面積率 $\ge 0.80$ かつ可視領域が 1 連結成分（断片化なし）の面割合（「破片ではなく 1 枚の多角形として読める割合」）。② $\mathrm{MVAR}_{w=5}$：連続 5 層スライス窓内の平均可視率（高層データでの対話探索品質を直接計測）。 |
| **★新規・メンタルマップ＆形状保存** | $\max_v \|\Delta \mathbf{p}_v\|/S_{\mathrm{ref}}$, $\mathrm{RMS}_{\mathrm{disp}}$, **$k$-NN 保存率 ($k=10$)**, 形状比・面積比 | 変位が厳密に $\tau$ 以下であること、大多数の頂点がほぼ動かないこと（局所性）、2D 空間近傍構造（メンタルマップ）の保持率、影響面の自己交差 0・形状ガード遵守の厳密保証。 |

### 4.4 比較手法・統制ベースライン・アブレーション実験設計
1. **主要手法比較（公開 6 ベンチマーク＋大規模代表・5 seed 中央値＋IQR・全手法同一 $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$）**：
   - `Greedy-FirstFit`（$\tau=0$、Qu 2017 §6 相当）
   - `Legacy-4Dir`（$\tau=0$、旧 VisNotes：DSATUR + Uniform SA + 0/1 4 方位 + 等間隔 Z）
   - `Proposed-FixedXY`（$\tau=0$、Canopy-Free + CCS + Guided SA + Adaptive Z）
   - **`Blind-XY-Sep`（厳密統制された 2D 分離対照ベースライン）**：既存の C++17 ポリゴン分離モジュール（`polygon_layout/polygon_arrange.py` の 64 方向サポート区間分離＋剛体形状保存）に **提案法と全く同じ有界変位制約 $\tau$ および同一形状ガードを付与** し、**Z 診断情報（近最大クリーク核・斜投影傘遮蔽・活動貫通）を使わず全 $W_{ij}=0$ ペアを一様分離した後に Z 最適化（CCS + Guided SA + Adaptive Z）を適用** する。これにより「Z 駆動かどうか」だけの純粋な因果差（ストローマン批判ゼロ）を厳密検証する。
   - **`Proposed-ZBoundedXY`**（較正既定値 $\tau = 0.05$ 等、Z 駆動・有界 XY 緩和＋Canopy-Free＋CCS＋Guided SA＋Adaptive Z）
2. **メンタルマップ vs 2.5D 可視性パレート分析**：
   - 代表データ（`DBLP-TVCG`, `Marseilles '13`, `DBLP-TPAMI '13–'20`, `TVCG '13–'20 Primal`）で $\tau \in \{0.00, 0.02, 0.04, 0.06, 0.10\}$ をスイープし、横軸「メンタルマップ保存（$\mathrm{RMS}_{\mathrm{disp}}$ / $k$-NN 保存率）」、縦軸「層数 $K$・$\mathrm{MVAR}$・$\mathrm{CVR}_{80}$・$\mathrm{MVAR}_{w=5}$」のパレート曲線を描く。
3. **コンポーネント別アブレーション**：
   - **XY 緩和軸アブレーション**：Full vs `w/o Clique-Breaker` vs `w/o Canopy-Slide` vs `w/o Piercing-Pushout` vs `Blind-XY-Sep`（同 $\tau$・Z 診断なし）。
   - **Z 構築×探索 2×2 アブレーション**：`(DSATUR / CCS) × (Uniform SA / Guided SA)`（新 WYSIWYG スケール＋飽和クリップ点検後での確認）。
   - **強化 MILP の 1 段落補足**：既存の検証済み双対ギャップ（合成 3 ケース `0.00%`、`DBLP-TPAMI '13–'15` CGL+Cuts `1.52%` / 4 方位 `1.58%`）を基本構造骨格の近最適性裏付けとして簡潔に引用。

### 4.5 VisNotes 6.0 ページ構成（意味的・番号なし命名厳守）

| セクション | 目安分量 | 内容と対応図表（Semantic Float Names） |
| --- | ---: | --- |
| **Abstract & §1 Introduction** | 1.15 p | 2D 重なりの限界と「固定 XY の高層天井 vs 無制約 2D の XY–Z パラドックス」の二項対立、**青一色 Teaser（`teaser-z-driven-bounded-xy`）**、3 本柱の貢献。 |
| **§2 Related Work** | 0.60 p | 2D 集合・ポリゴン簡略化、2.5D 多平面・知覚研究（Evans 2019, Feyer 2024, Wang 2026）、無向彩色型層割り当てと XY–Z 結合配置の欠落。 |
| **§3 Method** | 1.90 p | **§3.1 Z 駆動・有界 XY 結合定式化**（有界変位・局所形状ガード・固定ステップ WYSIWYG スケール・Canopy-Free・緩和エネルギー $E_{\mathrm{XY}}$・強凸 Water-Filling Adaptive Z、`method-z-xy-loop`）、**§3.2 Z–XY 協調ヒューリスティック**（CCS＋Guided SA＋Hitting-Set `Clique-Breaker` / `Canopy-Slide` / `Piercing-Pushout`＋ガード付き単調 Paradox Guard）、**§3.3 青一色 1-hop ビューアと実装**。 |
| **§4 Evaluation** | 1.50 p | **§4.1 実験設定・固定ステップ WYSIWYG 知覚指標＆メンタルマップ指標**、**§4.2 公開ベンチマーク定量比較（`benchmark-coopt-summary` 表）＋強化 MILP 補足**、**§4.3 $\tau$ パレート分析＆コンポーネント別アブレーション（`pareto-and-ablation` 図）**、**§4.4 青一色ビジュアル比較＆Z スライス／1-hop ビューア事例（`z-slice-and-viewer-case` 図）**。 |
| **§5 Discussion, Limitations & §6 Conclusion** | 0.35 p | 動作領域（$\tau=0$ vs $\tau>0$・$W_{ij}=0$ 優位 vs 共有結合支配レジーム・高層データの Z スライス必要性）、計算時間トレードオフ、被験者実験の限界と将来課題。 |
| **References** | 0.50 p | 精選 20〜24 本（6.0 ページ厳守）。 |

---

## 5. 18 日間実行スケジュール（2026-12-17 → 2027-01-04 厳守）とリスク対策

既存の C++17 `SearchInputV4`（Canopy-Free + CCS + Guided SA）、Water-Filling Adaptive Z、独立評価器、C++17 ポリゴン配置カーネル（`polygon_kernel.cpp`）、公開ベンチマーク群、青一色 WebGL ビューアがすべて稼働済みであるため、新規開発を **① 固定ステップ WYSIWYG スケール＆青一色描画刷新、② Z 駆動・有界 XY 緩和エンジン** の 2 点に集中し、締切前日までの余裕ある完走を担保する。

### 5.1 フェーズ別・日別マイルストーン

| 期間 | フェーズ | 具体的タスクと成果物 | 検証・完了ゲート |
| --- | --- | --- | --- |
| **12/17（Day 0）** | **Phase 0：計画・アウトライン確定** | 本計画書（`research_plan_revision.md` 改訂第 2 版）と [OUTLINE.md](../pacificvis2027-visnotes-dan/OUTLINE.md) を確定。新実験専用ブランチ `feat/visnotes-z-driven-bounded-xy` を `feat/visnotes-canopy-adaptive-z` から分岐作成。 | 両リポジトリの計画・アウトライン整合確認。 |
| **12/18（Day 1）** | **Phase 1A：固定ステップ WYSIWYG 統一・乖離診断＆青一色描画刷新** | ①データセット固定ステップ `canonical_z_step(K_ref)` を `solve_layers_compact.py`・`experiments/visnotes_visibility.py`・`viewer_visnotes.js`・描画スクリプトへ統一。②評価器へ $\mathrm{CVR}_{80}$（高可視・非断片化率）、$\mathrm{MVAR}_{w=5}$（Z-Slice 窓）、$\mathrm{SOP}_{50,\mathrm{worst}}$、メンタルマップ指標（変位・$k$-NN 保存率）を追加。③全面赤塗り廃止・青一色＋濃紺輪郭＋柱・頂点＋Z スライス帯対応の新レンダラを作成。④既存 $\tau=0$ 解上で **$J_{\mathrm{vis}}$ 飽和クリップ／CCS 逆転原因診断** と **Adaptive Z $\beta_{\mathrm{reg}}$ 感度** を検証確定。 | 単体テスト全 pass。新レンダラで視覚監査指摘の (A)(D) 欠陥解消を目視確認。$J_{\mathrm{vis}}$ 乖離・$\beta_{\mathrm{reg}}$ 方針確定。 |
| **12/19–12/21（Day 2–4）** | **Phase 1B：Z 駆動・有界 XY 緩和＆統制 `Blind-XY-Sep` 実装** | ①`experiments/visnotes_z_driven_xy.py` を実装：有界極大クリーク抽出（$\le 128$ 本）＋Hitting-Set 優先 `Clique-Breaker`（侵入頂点後退・次数逆重み軟移動・1-ring 形状吸収）＋`Piercing-Pushout`＋`Canopy-Slide`＋局所 $E_{\mathrm{XY}}$ ラインサーチ＋局所形状・位相ガード＋`STRtree` 増分監視＋ガード付き単調 Paradox Guard。②交互 Z–XY ループ（$T_{\mathrm{alt}}=2\text{--}3$）統合。③既存 `polygon_arrange.py` ベースの統制対照 `Blind-XY-Sep`（同一 $\tau$・同一ガード）を整備。④合成テスト（人工 $W_{ij}=0$ クリーク・傘遮蔽・貫通・初期非単純面エッジケース）と実データスモークで単体テスト完備。 | 全単体テスト pass。$\tau=0$ で既存解と完全一致、$\tau>0$ で違反 0・変位 $\le \tau$・初期非単純面安全処理・単調非劣化を確認。 |
| **12/22–12/23（Day 5–6）** | **★ Phase 2：パイロット検証・Go/No-Go ゲート＆esa 中間報告** | 代表 4 データ（`DBLP-TVCG`, `Marseilles '13`, `DBLP-TPAMI '13–'20`, `TVCG '13–'20 Primal`）で $\tau \in \{0.00, 0.02, 0.04, 0.06, 0.10\}$ スイープと統制 `Blind-XY-Sep` 対照比較を実行。ビューアへ変位前後比較（またはゴースト線）を追加して目視確認。**中間 Go/No-Go ゲート判定**のうえ、青一色全体＆Z スライス比較画像を添付して esa 中間報告投稿。 | **下記 5.2 のゲート通過**（未達時は同日中にオペレータ重み・移動戦略・フォールバック構成を確定）。 |
| **12/24–12/26（Day 7–9）** | **Phase 3A：決定版フルベンチマーク計測＆esa 最終報告** | ブランチ `feat/visnotes-z-driven-bounded-xy` のクリーンコミット（`git_dirty=false`）・単一スレッド BLAS で、公開 6 ベンチマーク（5 seed）＋大規模代表群（`TVCG '13–'20 Primal`, `Vispubdata` 等）のフル計測・$\tau$ パレート・コンポーネント別アブレーションを実行。全実行の独立 `STRtree`・形状・変位・固定ステップ厳密 Union 監査。青一色比較画像添付で esa 決定版報告投稿。 | 全実行 `verified=true`・同層違反 0・自己交差 0・最大変位 $\le \tau$・SHA-256 記録完了。 |
| **12/27–12/28（Day 10–11）** | **Phase 3B：論文用ベクタ図表自動生成** | `pacificvis2027-visnotes-dan/scripts/` に再現可能スクリプトを整備し、`teaser-z-driven-bounded-xy.pdf`・`method-z-xy-loop.pdf`・`pareto-and-ablation.pdf`・`z-slice-and-viewer-case.pdf`・`benchmark-coopt-summary.tex` を自動生成（手編集ゼロ、青一色・固定ステップ WYSIWYG 統一）。 | 全図ベクタ/高解像度・意味的命名・`data/provenance.json` 完全同期・目視可読性合格。 |
| **12/29–01/01（Day 12–15）** | **Phase 4A：`document.tex` 全面改訂（6.0 ページ厳守）** | 承認済み `OUTLINE.md` に沿い `document.tex` を 1 行 1 文ルールで全面刷新。毎回 `make check`（`make lint`＋Docker `texlive/texlive:latest` 厳格ビルド）を通過させ、6.0 ページ以内を維持。 | `make check` エラー 0・警告 0・6.0 ページ厳守。 |
| **01/02–01/03（Day 16–17）** | **Phase 4B：模擬査読・全数値突合・最終投稿** | `paper-critical-review` スキルによる厳格模擬査読、本文・表・図と `provenance.json` の全数値突合、匿名化監査、PDF フォント・`alt={...}` アクセシビリティ確認、最終 `make check` ＆ PCS 投稿完了。 | 全査読ブロッカー解消・01/03 夜に余裕投稿完了。 |
| **01/04（Day 18）** | **予備日（締切 23:59 AoE）** | 最終確認・緊急修正用バッファ。 | 締切厳守完了。 |

### 5.2 2026-12-23 中間 Go/No-Go ゲート（品質基準とフォールバック方針）
1. **Z 駆動・有界 XY の実効性（層数圧縮＆可視性向上）**：
   - 少なくとも $W_{ij}=0$ 優位な代表データ（`Marseilles '13`［83.9%］、`DBLP-TVCG`［65.2%］、`DBLP-TPAMI '13–'20`［94.0%］）において、有界変位 $\tau \le 0.06\text{--}0.10$・形状違反 0・同層違反 0・同一 $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 固定ステップの下で、**$\tau = 0$（固定 XY）比でクリーク下界 $\omega(C)$・使用層数 $K$ の有意な削減、および WYSIWYG 厳密指標（$\mathrm{MVAR}$, $\mathrm{SOP}_{50}$, $\mathrm{CVR}_{80}$, $\mathrm{MVAR}_{w=5}$）の改善** を達成し、かつ **同一 $\tau$ の統制対照 `Blind-XY-Sep` を上回る** こと。
2. **肉眼での視覚的可読性改善（最重要チェック）**：
   - 青一色＋濃紺輪郭＋固定ステップ WYSIWYG スケールで描画した比較図を人間の目で直視し、**(i) 中密度全体図で傘遮蔽解消と個別ポリゴン判読が明瞭、(ii) 高層データの同一ステップ層数圧縮＋Z スライス帯／1-hop Focus 図で個々のポリゴン形状と柱・貫通削減が明確に読める** ことを確認する。
3. **構造的剛性データに対するフォールバック／誠実フレーミング方針**：
   - 万一、共有頂点結合が密なデータ（例：$|C_{W=0}|=32.8\%$ の `DBLP-THMS+` や、$W_{ij}=0$ 対であっても高次数ハブの連鎖拘束が極めて強い一部データ）で $\tau \le 0.10$ による $\omega(C)$ 削減幅が小さい場合、無理に $\tau$ を大きくしてメンタルマップを壊すことはしない。その事実を **「構造的剛性レジーム（共有頂点連鎖拘束下での有界変位限界）」** として定量的に切り分け、$W_{ij}=0$ 解放可能領域での層数劇的圧縮・構造的剛性領域での Canopy-Free＋Adaptive Z＋Z スライス／1-hop 探索の役割分担（Operating Regime）として論文 §5 で誠実に分析する。

### 5.3 想定査読リスクと事前対策
- **リスク 1（「XY を動かしたらメンタルマップが壊れるのではないか？」）**
  - **対策**：全頂点への硬い有界変位制約 $\|\Delta \mathbf{p}_v\| \le \tau S_{\mathrm{ref}}$、$k$-NN 近傍保存率・$\mathrm{RMS}_{\mathrm{disp}}$ の定量報告、変位ゴーストベクトルによる視覚的開示、さらに $\tau=0$（完全固定）を端点とする連続パレート曲線により「応用要件に応じて $\tau$ を選択可能」であることを明確化する。
- **リスク 2（「単なる 2D ポリゴン配置のやり直し／弱い自作ベースライン叩きでは？」）**
  - **対策**：既存 C++17 ポリゴン分離（`polygon_arrange.py`）に全く同じ $\tau$ と形状ガードを課した厳密統制ベースライン `Blind-XY-Sep` と直接対照し、Z 層の近最大クリーク Hitting-Set・斜投影傘遮蔽・活動貫通という **2.5D 特有の診断情報から XY を駆動して初めて層数圧縮と可視性向上が同時に成立する** ことをアブレーションで実証する。
- **リスク 3（「層数 $K$ が減ったときだけ Z 間隔が広がってズルしているのでは？」／「評価と描画のズレ」）**
  - **対策**：同一データセット内の全手法・全 $\tau$ に対し初期基準 $K_{\mathrm{ref}}$ で固定した **単一ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$（Fixed-Step WYSIWYG）** を最適化・評価・静的図・ビューアの 4 点で完全一致させ、交絡を構造的にゼロにする。
- **リスク 4（「高層静止図で読めないのに“読みやすい”と誇張している」批判）**
  - **対策**：青一色＋明瞭輪郭統一と全面赤塗り廃止を徹底したうえで、高層データの静止全体図 1 枚での強弁をやめ、中密度全体図・高層データの同一ステップ層圧縮＋Z スライス帯／1-hop Focus 図・Operating Regime の誠実な明示により、主張と図の完全一致（claim-to-evidence alignment）を担保する。
- **リスク 5（計算時間・被験者実験不在への指摘）**
  - **対策**：有界クリーク抽出（$\le 128$ 本）・局所 `STRtree` 増分検証・C++17 `SearchInputV4` により多項式時間かつ実用時間を維持し、VisNotes 6 ページ枠の Algorithm & Technique 論文として客観幾何・知覚整合指標と 1-hop ビューア事例監査に注力、統制被験者実験は Limitations / Future Work に誠実に位置づける。

---

## 結論と今後の展望

本改訂第 2 版（2026-12-17）では、既実証の 2.5D 層最適化基盤（Canopy-Free Layering ＋ 総高さ固定 Water-Filling Adaptive Z-Spacing ＋ Clique-Core & Shell Layering ＋ Visual-Defect-Driven Guided SA、公開 13 件完走）を土台に、徹底視覚監査で明らかになった **「固定 XY における共有頂点 0 偶然重なりクリークの天井（高密度公開データで 65.2%〜94.0%）」** と **「描画色・赤塊・評価 vs 描画スケールの乖離」** を根本解決するため、**Z 駆動・有界 XY 緩和（Z-Driven Bounded XY Relaxation）** を中核へ統合した研究計画を策定した。とくに、データセット初期基準の固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ による交絡ゼロの WYSIWYG 比較、有界クリーク Hitting-Set 優先＋3 階層軟移動による共有頂点連鎖拘束の克服、$E_{\mathrm{XY}}$ と専用オペレータの厳密 1 対 1 結合、既存 C++17 分離器に基づく厳密統制対照 `Blind-XY-Sep`、およびガード付き単調 Paradox Guard により、理論的一貫性と査読耐性を高めた。

今後は、専用ブランチ `feat/visnotes-z-driven-bounded-xy` を作成したうえで、まず **Day 1（12/18）に Phase 1A（固定ステップ WYSIWYG 統一・新知覚指標追加・青一色＆Z スライス新レンダラ構築・$J_{\mathrm{vis}}$ 乖離＆$\beta_{\mathrm{reg}}$ 感度診断）** を即時完了し、続けて **Day 2–4（12/19–21）に Phase 1B（`Clique-Breaker` / `Piercing-Pushout` / `Canopy-Slide` ＋統制 `Blind-XY-Sep`＋ガード付き単調ループの実装・単体テスト）** を推進する。**12/23 の中間 Go/No-Go ゲート** で定量的層数圧縮と肉眼可読性の双方を確認し（青一色比較画像付き esa 報告）、12/24–28 の `git_dirty=false` 決定版フル計測・論文図表自動生成、12/29–01/03 の `document.tex` 全面改訂・模擬査読・Docker 厳格ビルドを経て、2027-01-04 締切前の余裕ある投稿を実現する。
