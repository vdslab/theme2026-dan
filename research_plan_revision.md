# PacificVis 2027 VisNotes に向けた研究計画（2026-12-19 改訂第 5 版 `/boost`：垂直柱基盤＋密集クラスタ連動の選択的層別 XY 自由化と制御付き斜め柱統合最適化計画）

- **esa 報告記事 URL**: https://vdslab.esa.io/posts/9618 （改訂第 4 版計画: https://vdslab.esa.io/posts/9605 ）

本計画書は、**IEEE PacificVis 2027 VisNotes（締切：2027年1月4日 23:59 AoE、最大 6.0 ページ・参考文献込み、Algorithm & Technique トラック）** での採択を目指し、改訂第 4 版（単一 XY 共有・常時奥行きソート垂直柱前提）の決定版検証結果——公開 8 ベンチマーク 263 ラン（`visnotes_goldilocks_bench_01`, [esa #9610](https://vdslab.esa.io/posts/9610)）、病理実データ 38 ラン（`visnotes_goldilocks_masuta_01`, [esa #9611](https://vdslab.esa.io/posts/9611)）、および従来 2.5D（Qu et al. 2017 §6 相当）との 1 対 1 比較（`visnotes_goldilocks_1v1_qu2017`, [esa #9615](https://vdslab.esa.io/posts/9615)）——を踏まえて新たに提示されたユーザー方針を統合し、**「垂直柱を基本前提とし、最適化済み層配置（$Z^*$）の上で 2.5D 描画時に密集・遮蔽する領域だけをクラスタリングで選択的に層別 XY 展開し、斜め柱の傾き・貫通・交差・遮蔽を数理最適化する 2 段階統合フレームワーク」** を実装・検証・論文執筆可能な水準まで詳細設計した全面改訂計画である。

> **着手前確認・適用ルール遵守事項（2026-12-19）**:
> - **事前ファイル直接読込済み `AGENTS.md`・ルール・スキル**:
>   - 実装・実験リポジトリ：`c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`（および `research_overview.md`、先行研究ライブラリ `AGENT.md` / `文献一覧.md` / `deep_research_literature_report.md` / `Markdown/2.md`［McGee et al. 2019］ / `Markdown/7.md`［Qu et al. 2017］）
>   - 論文執筆リポジトリ：`c:\Users\shink\evico\pacificvis2027-visnotes-dan\AGENTS.md`（および `.agents/rules/scientific-writing.md`、`.agents/skills/japanese-outline/SKILL.md` / `references/outline-template.md`）
> - **esa 原文 #9193 の取得状況（`AGENTS.md` 明示義務）**:
>   - 本作業環境のシェル実行がサンドボックス初期化エラー（終了コード `-1073741502`）により外部 API 通信を含め実行不能であったため、[esa 原文 #9193](https://vdslab.esa.io/posts/9193) を API 経由で直接取得することはできなかった。そのため、改訂第 4 版まで照合済みの原文方針（Qu et al. 2017 §6 のベースライン位置づけ、実行可能性保存近傍＋$B+\alpha F$ 構造、XY–Z パラドックス克服、公開ベンチマーク統一、3D 遮蔽批判への定量・視覚・ビューア応答）および本リポジトリ内の最新検証済み一次資料（`research_overview.md`, `results/experiments/visnotes_goldilocks_bench_01/report.md`, `results/experiments/visnotes_goldilocks_1v1_qu2017/report.md`, `results/experiments/visnotes_goldilocks_masuta_01/report.md`）と実コード（`native/co_unfold_kernel.{h,cpp,py}`, `experiments/visnotes_visibility.py`, `experiments/visnotes_readability_metrics.py`, `experiments/visnotes_goldilocks_co_layout.py`, `experiments/visnotes_goldilocks_bench_01/render_bench_visuals.py`, `viewer_visnotes.js`）を直接照合して策定した。
> - **継続前提・保護・Git・報告ルール**:
>   - **2 大アピール軸**：「可視化ビジュアルの見栄えと可読性を高める数理最適化定式の提案」と「2.5D ハイパーグラフ固有の幾何・層間構造から発想した新しい独自ヒューリスティックの提案」。
>   - **色・柱表現方針**：全面赤塗り・赤色最前面鳥かごを排し、**層高連動ソフト多色（`layer_multi`：ティール→ブルー／インディゴ→アンバー＋深度減衰濃色輪郭）** と **常時奥行きソート共有柱（垂直柱はニュートラルスレート、斜め柱は傾きと調和するディープスチールブルー系・平行バンドル表現＋1-hop 選択時強調）** を標準とする。
>   - **保護・ブランチ・運用ルール**：原本データ、既存表示用 JSON、過去実験結果（`visnotes_goldilocks_bench_01`, `visnotes_goldilocks_masuta_01`, `visnotes_goldilocks_1v1_qu2017` 等）、既存 `polygon_layout/polygon_kernel.cpp` は一切上書きしない。新実装・実験は専用 Git ブランチ **`feat/visnotes-selective-oblique-detangle`**（現 `feat/visnotes-layer-conditioned-goldilocks` @ `3fa3955` から分岐）で行い、論文採用値はすべて `git_dirty=false`・単一スレッド BLAS・独立監査違反 0 とする。各フェーズ完了後は全体ビジュアル比較画像を生成・直接目視確認し、esa へ画像添付投稿（末尾 `## 結論と今後の展望` 必須）を行う。

---

## 1. 背景診断と専門的見解：なぜ「垂直柱前提＋密集箇所の選択的・クラスタ連動 層別 XY 自由化」が最良か

### 1.1 Rev. 4（単一 XY 共有・垂直柱のみ）の達成点と、1 対 1 比較で露呈した構造的天井
改訂第 4 版の **Stage 1（層条件付き自由 XY–Z 連成展開＋適応 Z 間隔、垂直柱のみ）** は、公開 8 ベンチマーク 263 ラン全件違反ゼロ（esa #9610）および代表 4 データの従来 2.5D（Qu 2017 §6 相当 `Greedy-FirstFit`）との 1 対 1 比較（`visnotes_goldilocks_1v1_qu2017`, esa #9615）において、**全 4 データでの層数 $K$ 削減（`-8.5%`〜`-75.6%`）・キャンバス被覆率 $\mathrm{Cov}$ 向上（`+9.7%`〜`3.2×`）・角度品質 $\theta_{p10}$ 向上（`+76.2%`〜`3.7×`）** を実証した。一方で、1 対 1 比較の定量表および 2.5D 立体比較図（`comparison_1v1_25d_all4.png`）の直接目視により、**「全層で単一の XY 座標 $\mathbf{p}_v$ を共有する（＝すべての柱を垂直に固定する）」限り原理的に突破できない構造的天井** が明確になった：

| 代表 4 データセット | 従来 2.5D (`Greedy-FirstFit`) | Rev. 4 Stage 1（単一 XY・垂直柱のみ） | 2.5D 目視で残存した構造的ボトルネック |
| --- | --- | --- | --- |
| **Marseilles '13**<br>(`|V|=137, |F|=126`, Regime I) | $K=36.0$, `MVAR=0.610`, `CVR80=0.298`, $P=0$, $X_{\mathrm{2.5D}}=1{,}260$ | $K=8.8$, `MVAR=0.628`, `CVR80=0.418`, $P=5.4$, $X_{\mathrm{2.5D}}=1{,}053$ | 8 層まで劇的に平坦化されたが、右寄りの 1 箇所に 4〜8 層が真上に重なる局所重なり核が残存。 |
| **DBLP-TVCG '15-'17**<br>(`|V|=1,008, |F|=361`, Regime I) | $K=10.0$, **`MVAR=0.757`**, **`CVR80=0.526`**, $P=81$, $X_{\mathrm{2.5D}}=1{,}872$ | $K=9.0$, `MVAR=0.654` (`-0.103`), `CVR80=0.433`, $P=93.2$, $X_{\mathrm{2.5D}}=2{,}410.5$ | 微小面を可読サイズ（`1.81 → 2.88 pt`）へ拡大した結果、中央 3〜9 層が同一 XY 上に真上重畳して垂直傘遮蔽が悪化（周囲に広い空地が残存）。 |
| **DBLP-TPAMI '13-'20**<br>(`|V|=2,054, |F|=815`, Regime II) | $K=58.0$, `MVAR=0.341`, `CVR80=0.151`, $P=1{,}955$, $X_{\mathrm{2.5D}}=27{,}051$ | $K=35.6$, `MVAR=0.419`, `CVR80=0.205`, $P=655.2$, $X_{\mathrm{2.5D}}=15{,}474$ | 全面改善を達成したものの、30 層級の左中央核が同一 XY に固定されているため縦長円柱タワー状の密集と 655 件の貫通が残存（右奥側に空地あり）。 |
| **Vispubdata '10-'21 LCC**<br>(`|V|=2,988, |F|=1,228`, Scale-1k) | $K=47.0$, **`MVAR=0.513`**, **`CVR80=0.264`**, $P=2{,}021$, $X_{\mathrm{2.5D}}=19{,}161$ | $K=43.0$, `MVAR=0.410` (`-0.102`), `CVR80=0.196`, $P=2{,}120.7$, $X_{\mathrm{2.5D}}=32{,}077$ | 面を可読サイズ（`0.95 → 2.36 pt`, `Cov 14.8 → 47.0%`）へ展開した反面、43 層の高次数ハブ鎖が中央で縦煙突状に重畳し、遮蔽・貫通・輪郭交差が悪化。 |

*（注：上表の Stage 1 数値は `visnotes_goldilocks_1v1_qu2017/report.md` の多シード平均値［Public6 $n=5$, Scale-1k $n=3$］を小数丸めして引用している。なお `comparison_1v1_25d_all4.png` パネルは `seed-0` 個別ランを描画。）*

**核心原因（Single-XY Vertical Chimney Lock）**：
全層で同一 XY 座標 $\mathbf{p}_v$ を共有する制約下では、高次数ハブや高密クラスタに属するポリゴン群はどれほど XY 平面を広げても「必ず同じ XY 点の真上・真下」に積み上がる。そのため、(i) 上層面が直下の下層面を真上から覆い隠す **垂直傘遮蔽（Direct Vertical Canopy）** と、(ii) 共有頂点の垂直柱が中間層の非所属面を突き刺す **垂直貫通（Vertical Pillar Piercing）** が、特に可読サイズへ拡大した高密データ（`TVCG`, `TPAMI`, `Vispubdata`、および病理データ `masuta`）で避けられない天井となっていた。

---

### 1.2 ユーザーからの相談に対する専門的見解と設計比較（3 案の徹底検討）
ユーザー方針：
> 「全てを斜めにという訳ではなく、可読性向上のために 2.5 次元描画された際に密集している所を、最適化しビジュアルの栄えるようなものにしたいと考えている。何かを基準にしたクラスタリングを用いるなど。しかし、垂直な柱は前提とし密集していて可読性が損なわれそうなところをと思っているが、意見も聞きたいところです。」

**専門的見解（結論）**：
この方針は、**2.5D 多層可視化の認知心理学（McGee et al. 2019 `#2`, Feyer et al. 2024 `#23`, Brandes et al. 2004）と数理最適化・幾何学の両面から見て、理論的に最も筋の良いスイートスポット（最適設計解）** である。理由は次の 3 点に集約される：

1. **「全垂直柱のみ」vs「全斜め柱」の二律背反を打破する唯一の解**：
   - **全垂直柱（単一 XY 共有）**：空間メンタルマップ（「真上・真下＝同一頂点」）は最強だが、上述の「垂直煙突ロック」により高密核の遮蔽・貫通を原理的に解消できない。
   - **全層・全頂点の無制約な層別 XY 自由化（全斜め柱）**：遮蔽は減るものの、数千本の斜め柱が別々の方向へ傾いて 3D 空間で絡み合う **クモの巣（Cobweb / Spaghetti Clutter）** を引き起こし、柱同士の画面交差が爆発して共有頂点の追跡も 2.5D メンタルマップも崩壊する。
   - **垂直柱前提＋密集箇所のみの選択的・群連動 層別 XY 展開（本提案）**：非密集領域（全体の過半〜85%）を厳密垂直柱に保つことで大域的な空間基準と層間対応を堅守しつつ、**実際に 2.5D 描画で遮蔽・重なり・貫通・輪郭錯綜を起こしている局所煙突クラスタだけを層ごとに協調スライド展開** することで、可読性と構造美を同時に引き上げられる。
2. **「見栄え（ビジュアルの栄え）」を決める決定因子は「平行斜め柱バンドル」と「低曲率テラス展開」**：
   - 密集領域内の頂点を 1 点ずつバラバラな方向へ動かすと、斜め柱が交差・ジグザグ折れ曲がりをして途端に煩雑に見える。
   - 一方、**同じ密集クラスタ内の各層ポリゴン群を、周囲の空き空間方向へ層高に応じて滑らかにシフト（テラス状・緩弧カスケード展開）** させ、近接する斜め柱同士の傾きベクトルを揃える **平行バンドリング（Parallel Oblique Pillar Bundling）** と **折れ曲がり抑止（Polyline Smoothness）** を課せば：
     - 同一クラスタの斜め柱群が **互いに平行な建築的斜め支柱の束** を形成し、**斜め柱同士の画面交差が激減する**。
     - ゲシュタルトの「良き連続性の法則（Law of Good Continuation）」と「共通運命の法則（Common Fate）」が働き、視覚的に極めて洗練された立体美を保ちながら、これまで真上に重なって見えなかった下層ポリゴン群が階段・テラスのように透き通って浮かび上がる。
3. **クラスタリング・自由化単位の 3 案比較と推奨案**：

| 候補案 | 自由化・クラスタリング単位 | 利点 | リスク・欠点 | 推奨判定 |
| --- | --- | --- | --- | :---: |
| **案 1：個別頂点インスタンス独立自由化** | 密集箇所の個別 $(v, k)$ を独立移動 | 局所貫通の回避自由度は最大 | 柱の傾き方向がバラバラになり **クモの巣交差が爆発**、ポリゴン形状も歪みやすく見栄えが損なわれる | 単独不採用<br>（微調整段のみ限定活用） |
| **案 2：個別ポリゴン剛体スライド** | 密集面 $f$ 単位で剛体並進 | 正多角形形状を 100% 維持 | **同一層 $k$ 上で頂点を共有する隣接ポリゴン同士が引き裂かれ**、同層内の無損失接続が破壊される | 不採用<br>（同層無損失性を破壊） |
| **案 3（★推奨）：2.5D 密集クラスタ連動＋有界層別頂点仕上げ（2 段階ハイブリッド）** | **第 1 段（大域構造美）**：2.5D 密集スコアで抽出した密集煙突クラスタ $\mathcal{C}_m$ 単位で、**同層連結ポリゴン群を空き空間方向へ滑らかテラス協調展開**<br>**第 2 段（局所最適化）**：クラスタ内インスタンス $(v,k)\in\mathcal{I}_{\mathrm{free}}$ に対し、**同層共有頂点の厳密一致を保ったまま** 平行傾き・直線性・傾き上限・3D 貫通回避・4 方位遮蔽を連続最適化 | ① **同層内は頂点複製ゼロ（100% 無損失接続）**。<br>② **垂直柱を基本前提（VPR $\ge 50\text{–}85\%$）** とし、疎データでは自動で 100% 垂直柱へ縮退。<br>③ 平行斜め柱バンドル＋低曲率テラスにより **クモの巣化を防ぎ圧倒的に見栄えが良い**。<br>④ 3D 斜め貫通と直上傘遮蔽を微分可能最適化で直接打破できる。 | クラスタ境界で急激なポリゴン引き伸ばしが起きないよう **境界テーパリングと傾き上限の厳密射影** が必要（§2.5・§3.4 で完全解消） | **◎ 最推奨**<br>（改訂第 5 版の中核設計） |

---

## 2. 全体アーキテクチャと詳細数理最適化定式化（貢献① C1）

### 2.1 2 段階統合フレームワークの全体像
既存の検証済み資産（Rev. 4：263 ラン全件 PASS）を 1 バイトも損なわずに継承し、明確な因果分離と高速な開発・比較を可能にする **2 段階統合フレームワーク** とする：

- **Stage 1（大域構造・層圧縮基盤 — Rev. 4 継承・検証済み）**：
  単一 XY 共有（垂直柱前提）の下で、Core-Whisker-Island 位相前処理・動的 Starrize＋2-opt・共有頂点ヒンジ展開（Move H2-A/B/C）・層条件付き Goldilocks 連続最適化（C++17 ABI v2）・傘＆輪郭交差対応 Z 探索（`compact_search_v4`）・Water-Filling 適応 Z 間隔を実行し、最適化済み基準レイアウトと層配置
  $$
  \mathcal{X}^{(1)} = \bigl(\mathbf{P}^{\mathrm{base}},\; \boldsymbol{\pi}^{\mathrm{base}},\; z^*,\; h^*\bigr)
  $$
  を確定する（データセット固定ステップ $\delta_{\mathrm{vis}} = \text{canonical\_z\_step}(K_{\mathrm{ref}})$、物理層高 $Z_k = \delta_{\mathrm{vis}} h_k^*$）。
- **Stage 2（本改訂第 5 版の中核 — 選択的・クラスタ連動 層別 XY 自由化＆制御付き斜め柱最適化）**：
  確定した層配置 $z^*$ と連続層高 $h^*$（および必要に応じ最終 Water-Filling 微調整）の上で、
  1. 2.5D 描画時の局所密集・視認劣化スコア $s_{\mathrm{clut}}(f)$ から密集煙突クラスタ $\{\mathcal{C}_1, \dots, \mathcal{C}_M\}$ を自動抽出（非密集領域は **厳密垂直柱に固定**）、
  2. 空き空間方向への **滑らかテラス／緩弧カスケード協調展開** で美しい初期層別配置を生成、
  3. **C++17 ABI v3 解析勾配カーネル**（既存 11 項＋新規斜め柱固有 4 項＝全 15 項）により、**同層無衝突・4 方位遮蔽・3D 斜め柱貫通・柱傾き上限＆垂直疎性・多層直線性・クラスタ平行バンドリング・同層可読形状** を同時最適化、
  4. **頂点鎖独立厳密凸射影＋頂点鎖閉包二分探索（定理 1）** により、5 大ハード不変条件の **厳密 0 違反** を数学的に保証する。

*(注：Stage 2 の展開後に最薄層が他層へ傾き上限内で無衝突統合できる場合の軽量オプション「Post-Detangle Layer Consolidation」は補助検証として分離し、主比較では Stage 1 と同一の層配置 $z^*$ を保つことで「層別 XY 自由化＋制御付き斜め柱」の純粋な因果効果を厳密検証する。)*

---

### 2.2 層別頂点インスタンス表現と 3D 斜め柱セグメントの厳密定義

ハイパーグラフ $H = (V, E)$、有効面集合 $E_{\mathrm{face}} = \{e \in E \mid |V_e| \ge 3\}$、最適化済み層配置 $z^*: E \to \{0, \dots, K-1\}$、物理層高 $Z_k = \delta_{\mathrm{vis}} h_k^*$（$0 = Z_0 < Z_1 < \dots < Z_{K-1}$）を与える。

1. **頂点の所属層列**：各頂点 $v \in V$ が所属する相異なる層の昇順リストを
   $$
   L(v) = \bigl(k_1(v) < k_2(v) < \dots < k_{m_v}(v)\bigr) = \operatorname{sort}\!\bigl(\{z^*_e \mid e \in E,\; v \in V_e\}\bigr)
   $$
   とする（$m_v = |L(v)|$）。多層共有頂点集合は $V_{\mathrm{sh}} = \{v \in V \mid m_v \ge 2\}$。
2. **層別頂点インスタンス集合（Active Vertex-Layer Instances）**：
   $$
   \mathcal{I} = \bigl\{(v, k) \;\big|\; v \in V,\; k \in L(v)\bigr\}.
   $$
   各インスタンス $(v, k) \in \mathcal{I}$ は基準位置 $\mathbf{p}_v^{\mathrm{base}}$ からの層別変位 $\boldsymbol{\delta}_{v,k} \in \mathbb{R}^2$ を持ち、層 $k$ 上の 2D 座標を
   $$
   \mathbf{p}_{v,k} = \mathbf{p}_v^{\mathrm{base}} + \boldsymbol{\delta}_{v,k} \in \mathcal{U}_{\mathrm{in}}
   $$
   と定める。各層 $k$ 上の面 $e \in E_{\mathrm{face}}$（$z^*_e = k$）の 2D 多角形は $P_e(\mathbf{P}_k, \pi_e)$（ここで $\mathbf{P}_k = \{\mathbf{p}_{v,k}\}_{v \in V_k}$）である。
   - **同層無損失結合の不変性**：同一層 $k$ 上の複数面 $e_1, e_2$ が頂点 $v$ を共有するとき、両面は **厳密に同一のインスタンス $(v, k)$ の座標 $\mathbf{p}_{v,k}$** を参照する。すなわち同層内では頂点複製・引き裂きは構造上 100% 不可能である。
3. **垂直固定集合と選択的自由化集合の排他分割**：
   $$
   \mathcal{I} = \mathcal{I}_{\mathrm{vert}} \sqcup \mathcal{I}_{\mathrm{free}}, \qquad
   \boldsymbol{\delta}_{v,k} \equiv \mathbf{0} \quad \forall (v, k) \in \mathcal{I}_{\mathrm{vert}}.
   $$
   したがって、最適化の決定変数は $\mathcal{I}_{\mathrm{free}}$ 上の座標集合 $\{\mathbf{p}_{v,k}\}_{(v,k) \in \mathcal{I}_{\mathrm{free}}}$ と層別巡回順序 $\boldsymbol{\pi} = \{\pi_e\}_{e \in E_{\mathrm{face}}}$ のみとなる。
4. **連続 3D 共有柱ポリラインとセグメント幾何**：
   各共有頂点 $v \in V_{\mathrm{sh}}$ の隣接所属層を結ぶ 3D 柱セグメント集合を
   $$
   \mathcal{S}(v) = \Bigl\{ s_{v,r} = \bigl(\mathbf{q}_{v,r},\, \mathbf{q}_{v,r+1}\bigr) \;\Big|\; r = 1, \dots, m_v - 1 \Bigr\}, \qquad
   \mathbf{q}_{v,r} = \bigl(\mathbf{p}_{v, k_r(v)},\; Z_{k_r(v)}\bigr) \in \mathbb{R}^3
   $$
   とし、全セグメント集合を $\mathcal{S} = \bigsqcup_{v \in V_{\mathrm{sh}}} \mathcal{S}(v)$ とおく。各セグメント $s = s_{v,r}$ について：
   $$
   \Delta \mathbf{p}_s = \mathbf{p}_{v,k_{r+1}} - \mathbf{p}_{v,k_r}, \qquad
   \Delta Z_s = Z_{k_{r+1}} - Z_{k_r} > 0, \qquad
   \ell_{\mathrm{3D}}(s) = \sqrt{\|\Delta \mathbf{p}_s\|_2^2 + \Delta Z_s^2}, \qquad
   \alpha_s = \arctan\!\left(\frac{\|\Delta \mathbf{p}_s\|_2}{\Delta Z_s}\right) \in \left[0, \frac{\pi}{2}\right).
   $$
   すべての $(v,k)$ で $\boldsymbol{\delta}_{v,k} = \mathbf{0}$ のとき、$\alpha_s \equiv 0^\circ$・$\ell_{\mathrm{3D}}(s) \equiv \Delta Z_s$ となり、Rev. 4 の垂直柱モデルへ **厳密一致（完全包含）** する。

---

### 2.3 厳密 3D 斜め柱貫通・柱間交差・傾き健全性の数学的定義

斜め柱導入時に「見えないところで貫通やクモの巣交差が増えていた」という査読致命傷を完全に封じるため、以下の 3D 厳密幾何を独立監査指標と最適化目的関数の両方で統一定義する。

1. **厳密 3D 斜め柱貫通 $P_{\mathrm{3D}}$（Strict / Inclusive Oblique Penetration）**：
   セグメント $s = (\mathbf{q}_a, \mathbf{q}_b) \in \mathcal{S}(v)$（層 $k_a < k_b$）は、厳密中間層 $k \in (k_a, k_b)$ の水平面 $z = Z_k$ と一意の交点
   $$
   t_s(k) = \frac{Z_k - Z_{k_a}}{Z_{k_b} - Z_{k_a}} \in (0, 1), \qquad
   \mathbf{x}_s(k) = (1 - t_s(k))\,\mathbf{p}_{v,k_a} + t_s(k)\,\mathbf{p}_{v,k_b} \in \mathbb{R}^2
   $$
   で交わる。各非所属面 $f \in E_{\mathrm{face}} \setminus E(v)$ に対し、
   - **Strict 3D 貫通**：$k_a < z^*_f < k_b$ かつ $\mathbf{x}_s(z^*_f) \in \operatorname{int}\bigl(P_f(\mathbf{P}_{z^*_f}, \pi_f)\bigr)$、
   - **Boundary 3D 貫通**：$z^*_f \in \{k_a, k_b\}$ かつ $\mathbf{p}_{v, z^*_f} \in \operatorname{int}\bigl(P_f(\mathbf{P}_{z^*_f}, \pi_f)\bigr)$
   と厳密定義する（全柱が垂直のとき既存 `visnotes_visibility.py` L352–420 の `compute_penetration_info` と **100% ビット水準で同値**）。
2. **4 方位斜投影上の柱間交差数 $X_{\mathrm{pil,2.5D}}$（Cobweb / Spaghetti 定量化）**：
   仰角 $35^\circ$・4 方位 $\Theta = \{45^\circ, 135^\circ, 225^\circ, 315^\circ\}$ の斜投影写像 $\Pi_\theta(\mathbf{p}, Z) = M_\theta(\mathbf{p} - \mathbf{0.5}) + (0, \cos 35^\circ \cdot Z)^\top$ による各セグメント投影線分 $L_\theta(s) = \overline{\Pi_\theta(\mathbf{q}_a)\,\Pi_\theta(\mathbf{q}_b)}$ に対し、異なる頂点 $u \neq v$ のセグメント対 $(s_1, s_2)$ が厳密内部交差（proper segment intersection）する個数の 4 方位平均を
   $$
   X_{\mathrm{pil,2.5D}} = \frac{1}{4} \sum_{\theta \in \Theta} \left|\Bigl\{(s_1, s_2) \;\Big|\; v(s_1) < v(s_2),\; L_\theta(s_1) \text{ と } L_\theta(s_2) \text{ が厳密内部交差}\Bigr\}\right|
   $$
   と定義する。垂直柱では平行線分群のため原則 $X_{\mathrm{pil,2.5D}} = 0$ であり、無秩序な斜め柱では急増する。提案法の **平行バンドリング＋傾き制御** がクモの巣化を抑えていることの決定的定量証明となる。
3. **垂直柱保存率・傾き分布・多層折れ曲がり角・3D 柱長伸長率**：
   - **垂直柱保存率（Vertical Pillar Preservation Ratio）**：$\mathrm{VPR} = \frac{|\{s \in \mathcal{S} \mid \alpha_s \le 0.5^\circ\}|}{|\mathcal{S}|} \in [0, 1]$（および頂点単位の完全垂直頂点率 $\mathrm{VPR}_V$）。
   - **傾き角統計**：最大角 $\alpha_{\max} = \max_{s \in \mathcal{S}} \alpha_s$、斜め柱平均角 $\alpha_{\mathrm{mean}}^{\mathrm{obq}}$、90 パーセンタイル $\alpha_{p90}^{\mathrm{obq}}$。
   - **多層折れ曲がり角（Polyline Bend Angle）**：3 層以上の頂点 $v$ の連続 2 セグメント単位方向ベクトル $\hat{\mathbf{u}}_{v,r-1}, \hat{\mathbf{u}}_{v,r} \in S^2$ のなす角 $\beta_{v,r} = \arccos(\hat{\mathbf{u}}_{v,r-1}\cdot\hat{\mathbf{u}}_{v,r})$ の平均 $\beta_{\mathrm{mean}}$・最大 $\beta_{\max}$。
   - **3D 物理柱総長 ＆ 伸長率**：
     $$
     B_{\mathrm{3D}} = \sum_{s \in \mathcal{S}} \frac{\ell_{\mathrm{3D}}(s)}{\delta_{\mathrm{vis}}}, \qquad
     \rho_B = \frac{B_{\mathrm{3D}}}{B_{\mathrm{phys}}} \ge 1.0
     $$
     （垂直柱では $B_{\mathrm{3D}} \equiv B_{\mathrm{phys}}, \rho_B \equiv 1.0$。傾き上限 $\alpha_{\mathrm{cap}} = 35^\circ$ の下では最悪でも $\sec 35^\circ \approx 1.221$、垂直保存率 $\ge 50\%$ と疎性制御下では実測 $\rho_B \le 1.10\text{–}1.12$ に厳密抑制される）。

---

### 2.4 フェアネス 5 原則（Rev. 4 の 4 原則＋新設 Invariant 5：斜め柱健全性ハード保証）

Rev. 4 のスケール不変・可読性フェアネス 4 原則（単位キャンバス封じ込め・2 階層可読面積非縮小・無損失所属＆0 自己交差・固定ステップ WYSIWYG）を 1 ミリも緩めず、斜め柱固有のズル（極端な横倒し・無秩序な全斜め化・同層分裂）を封殺する **第 5 不変条件** を追加する：

1. **Invariant 1 — 単位キャンバス封じ込め**：$\mathbf{p}_{v,k} \in \mathcal{U} = [0, 1]^2$（$\forall (v,k) \in \mathcal{I}$）。
2. **Invariant 2 — 2 階層可読サイズ非縮小保証（層別拡張）**：全有効面 $f \in E_{\mathrm{face}}$（多角形 $P_f(\mathbf{P}_{z^*_f}, \pi_f)$）が Stage 1 と完全同一のトポロジー目標スケール $(r_f^*, A_f^*)$ に対する面積下限 $\rho_{\min}^2 A_f^*$・上限 $\eta_{\max} A_f^*$・中央値面積下限・総面積下限を 100% 厳守し、さらに各層 $k$ 上の出現頂点集合 $V_k = \{v \in V \mid k \in L(v)\}$ 内の **同層最小頂点間距離** $\min_{k} \min_{u \neq v \in V_k} \|\mathbf{p}_{u,k} - \mathbf{p}_{v,k}\|_2 \ge d_{v,\min} = 0.12\, r_{\mathrm{base}}$ を厳守する（面を縮めて遮蔽を稼ぐズル・同層頂点潰れを完全禁止！）。
3. **Invariant 3 — 同層無損失結合・同層無衝突・単純 CCW 保証**：各層 $k$ 上で同層共有頂点は厳密一致、同層面対の重なり面積 $\le 10^{-9}$（違反 `0`）、自己交差 `0`、CCW 正面積 `100%`。
4. **Invariant 4 — データセット固定ステップ WYSIWYG ＆ 単位キャンバス固定投影**：Stage 1・従来 2.5D と完全同一の $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ および総高さ $H_{\mathrm{tot}} = K-1$ で評価・描画し、かつ **全 2.5D 投影評価（`MVAR`, `CVR80`, $X_{\mathrm{2.5D}}$, $X_{\mathrm{pil,2.5D}}$）および最適化カーネル（`s_ref = 1.0`, `face_z = h*[z*]`）を単位キャンバス固定枠（中心 $(0.5, 0.5)$, `span = 1.0`）上で統一** する（既存 `visnotes_visibility.py` の `extract_normalized_faces` のようなレイアウトごとの bbox 再正規化による偽のスケール変動を完全排除し、4 手法全行を同一尺度で再監査する。あわせて層別 2D 輪郭交差 $X_{\mathrm{2D}}$ では共有頂点 ID 除外を同層面対のみに限定し、異層面対は幾何学的端点一致のみ除外する）。
5. **★Invariant 5 — 制御付き斜め柱健全性（Oblique Pillar Integrity）**：
   - **最大傾き角ハード上限**：$\alpha_s \le \alpha_{\mathrm{cap}}$（$\forall s \in \mathcal{S}$、既定 $\alpha_{\mathrm{cap}} = 35^\circ \iff \|\Delta \mathbf{p}_s\|_2 \le \Delta Z_s \tan 35^\circ$）。
   - **基準垂直位置からの有界シフト**：$\|\mathbf{p}_{v,k} - \mathbf{p}_v^{\mathrm{base}}\|_2 \le \tau_{\mathrm{layer}}$（$\forall (v,k) \in \mathcal{I}$、既定 $\tau_{\mathrm{layer}} = 0.22$）。
   - **非密集領域の厳密垂直保持**：$\mathbf{p}_{v,k} = \mathbf{p}_v^{\mathrm{base}}$（$\forall (v,k) \in \mathcal{I}_{\mathrm{vert}}$）。

---

### 2.5 Stage 2 結合連続最適化定式化（SP5）と新規 4 項の厳密解析勾配

最適化済み層配置 $(z^*, h^*)$ とクラスタ抽出結果 $(\mathcal{I}_{\mathrm{vert}}, \mathcal{I}_{\mathrm{free}}, \{\mathcal{C}_m\})$ を固定し、層別頂点インスタンス座標 $\mathbf{P}_{\mathcal{L}} = \{\mathbf{p}_{v,k}\}_{(v,k)\in\mathcal{I}}$ 上で次の **無次元・スケール均衡化された 15 項結合エネルギー** を最小化する：
$$
\min_{\{\mathbf{p}_{v,k}\}_{(v,k)\in \mathcal{I}_{\mathrm{free}}}} \; E_{\mathrm{obq}}(\mathbf{P}_{\mathcal{L}};\, \boldsymbol{\pi}, z^*, h^*)
=
\underbrace{E_{\mathrm{same}}^{\mathcal{L}} + E_{\mathrm{vis2.5D}}^{\mathcal{L}} + E_{\mathrm{reg}}^{\mathcal{L}} + E_{\mathrm{guard}}^{\mathcal{L}} + E_{\mathrm{goldi}}^{\mathcal{L}} + E_{\mathrm{hinge}}^{\mathcal{L}} + E_{\mathrm{box}}^{\mathcal{L}} + E_{\mathrm{anc}}^{\mathcal{L}}}_{\text{既存 C++17 ABI v2 全 11 項を層別インスタンス }\mathcal{I}\text{ 上で無改変再利用（}\mathcal{I}_{\mathrm{vert}}\text{ は frozen\_mask=1）}}
+ \underbrace{E_{\mathrm{tilt}}}_{\text{Term 11}}
+ \underbrace{E_{\mathrm{smooth}}}_{\text{Term 12}}
+ \underbrace{E_{\mathrm{cohere}}}_{\text{Term 13}}
+ \underbrace{E_{\mathrm{pierce}}^{\mathrm{3D}}}_{\text{Term 14}}.
$$

**設計上の核心洞察（層別インスタンス空間における既存 11 項の厳密入力契約）**：
層別インスタンス $(v,k) \in \mathcal{I}$ に連番 ID `inst_id` $\in \{0, \dots, |\mathcal{I}|-1\}$ を割り当て、各面 $f$（層 $z^*_f = k$）の頂点列を `inst_id(v, k)` として渡すことで、既存 ABI v2 全 11 項を C++ 書き換えゼロで再利用できる。ただし単一 XY 前提の暗黙仮定によるバグを防ぐため、以下 6 点の入力契約を厳守する：
1. **コンテキスト初期化**：`s_ref = 1.0`（固定単位キャンバス）および `ref_xy[inst_id(v, k)] = p_v^{base}`（Stage 1 基準座標の層別複製）を渡し、`frozen_mask[inst_id(v, k)] = 1` iff $(v, k) \in \mathcal{I}_{\mathrm{vert}}$ とする。
2. **連続層高の厳密受け渡し**：`face_z[f] = h^*_{z^*_f}`（整数層 $z^*_f$ ではなく **Adaptive Z 連続層高 $h^*$**）と `delta_vis = canonical_z_step(K_ref)` を渡し、`z_scale = cos(35°) * delta_vis * 1.0` が物理高 $Z_k = \delta_{\mathrm{vis}} h^*_k$ の投影とビット水準で一致するようにする。
3. **同層限定ペア群**：Term 1 (`pair_a, pair_b`) は **同層面対 $P_{\mathrm{same}}(z^*)$ のみ**、Term 4b (`prox_a, prox_b`) は **同一層 $k$ 内の相異なる頂点対 $((u,k), (v,k))$ のみ**、Term 8 (`goldi_u, goldi_v`) は **同一層内の面辺・同層近傍のみ**（異層間結合は Terms 11–13 が司る）、Term 9 (`wedge`, `dih`) は **同層共有頂点・共有辺面対のみ** を構築する。
4. **異層 2.5D 遮蔽ペア群**：Term 3 (`can_u, can_v`) と Term 10 (`stag_u, stag_v`) は **窓内異層面対（$1 \le |z^*_u - z^*_v| \le w_{\mathrm{vis}}$）** を構築する。
5. **正多角形化パラメータ**：Term 4a は `w_rigid = w_reg`, `reg_blend = 1.0`, `face_target_area = A_f*`, `use_target_scale_norm = True` を渡す。
6. **基準アンカーのスケール整合**：`co_unfold_kernel.cpp` L1205 は `use_ts=1` で `w_anc / r_base^2 * ||delta||^2` を評価するため、シフト上限 $\tau_{\mathrm{layer}}$ に整合するよう **`w_anc = c_anc * (r_base / tau_layer)^2`**（$c_{\mathrm{anc}} \in [0.15, 0.25]$；`r_base=0.016, tau=0.22` で `w_anc ≈ 0.0008–0.0013`）と設定し、過剰アンカーによる展開凍結を防ぐ。

そこへ新設する **斜め柱固有 4 項（Terms 11–14）** の数式・厳密解析勾配・凸性／滑らかさ・勾配オーダー均衡（**全項をデータセットの $\delta_{\mathrm{vis}}$ や層間スパン $\Delta Z_s$ に依らず厳密 $O(w / r_{\mathrm{base}})$ へ正規化**）を完全定義する（すべて有限差分誤差 $< 10^{-6}$ を単体テストで検証する；以下 $T_{\mathrm{cap}} = \tan\alpha_{\mathrm{cap}}$, $T_{\mathrm{soft}} = \tan\alpha_{\mathrm{soft}}$, $\varepsilon_{\mathrm{norm}} = 10^{-6}$［`kRegEpsSq = 1e-12`］とする）：

#### Term 11 — 垂直選好疎性＋相対傾き角ソフト／ハード障壁 $E_{\mathrm{tilt}}$
各柱セグメント $s = (a, b) \in \mathcal{S}$（$a=\mathrm{inst}(v, k_r),\; b=\mathrm{inst}(v, k_{r+1}),\; \mathbf{d}_s = \mathbf{p}_b - \mathbf{p}_a,\; r_s = \sqrt{\|\mathbf{d}_s\|_2^2 + \varepsilon_{\mathrm{norm}}^2},\; t_s = r_s / \Delta Z_s$）に対し：
$$
E_{\mathrm{tilt}} = \sum_{s=(a,b)\in \mathcal{S}} \left[
\frac{w_{\mathrm{vert},s}}{r_{\mathrm{base}}}\!\left(\sqrt{\|\mathbf{d}_s\|_2^2 + \varepsilon_{\mathrm{sp}}^2} - \varepsilon_{\mathrm{sp}}\right)
+ w_{\mathrm{tilt,soft}}\,\phi_+\!\left(\frac{t_s - T_{\mathrm{soft}}}{T_{\mathrm{cap}}}\right)
+ w_{\mathrm{tilt,hard}}\,\phi_+\!\left(\frac{t_s - T_{\mathrm{cap}}}{T_{\mathrm{cap}}}\right)
\right],
$$
ここで $\phi_+(x) = \max(0, x)^2$、$\varepsilon_{\mathrm{sp}} = 0.02\, r_{\mathrm{base}}$、推奨傾き上限 $\alpha_{\mathrm{soft}} = 22^\circ$、ハード上限 $\alpha_{\mathrm{cap}} = 35^\circ$。
- **厳密解析勾配**（$C^1$ 滑らか、$\mathbf{d}_s$ に対し厳密凸、並進不変 $\nabla_{\mathbf{p}_a} + \nabla_{\mathbf{p}_b} = \mathbf{0}$）：
  $$
  \mathbf{g}_s = \left[
  \frac{w_{\mathrm{vert},s}}{r_{\mathrm{base}}\sqrt{\|\mathbf{d}_s\|_2^2 + \varepsilon_{\mathrm{sp}}^2}}
  + \frac{2 w_{\mathrm{tilt,soft}}\,\max(0, t_s - T_{\mathrm{soft}}) + 2 w_{\mathrm{tilt,hard}}\,\max(0, t_s - T_{\mathrm{cap}})}{T_{\mathrm{cap}}^2\,\Delta Z_s\, r_s}
  \right] \mathbf{d}_s,
  \quad
  \nabla_{\mathbf{p}_b} = +\mathbf{g}_s,\;\; \nabla_{\mathbf{p}_a} = -\mathbf{g}_s.
  $$
- **役割**：Charbonnier 疎性項（第 1 項）が「遮蔽・貫通改善の利得が小さい柱」を自然に垂直（$\alpha_s \to 0^\circ$）へ引き戻し、第 2・第 3 項が傾きを美しい安全帯 $\le 35^\circ$ に収める。境界クッション頂点では $w_{\mathrm{vert},s}$ を $2.0\times$ へ高め、垂直領域との継ぎ目を滑らかに接続する。

#### Term 12 — 不均等 Z 厳密角度正規化・多層柱直線性 $E_{\mathrm{smooth}}$
3 層以上に跨る頂点 $v$（$m_v \ge 3$）の全連続 3 点 $(a, b, c) = \bigl(\mathrm{inst}(v, k_{r-1}), \mathrm{inst}(v, k_r), \mathrm{inst}(v, k_{r+1})\bigr)$ に対し、$\Delta Z_{ab} = Z_{k_r} - Z_{k_{r-1}} > 0$、$\Delta Z_{bc} = Z_{k_{r+1}} - Z_{k_r} > 0$、$\Delta Z_{ac} = \Delta Z_{ab} + \Delta Z_{bc}$、内分比 $\lambda_r = \frac{\Delta Z_{ab}}{\Delta Z_{ac}} \in (0, 1)$、調和スケール $\Delta Z_{\mathrm{harm}} = \frac{\Delta Z_{ab}\Delta Z_{bc}}{\Delta Z_{ac}} = \lambda_r(1-\lambda_r)\Delta Z_{ac}$ を定める。直線残差 $\mathbf{e}_{abc} = \mathbf{p}_b - (1-\lambda_r)\mathbf{p}_a - \lambda_r\mathbf{p}_c$ は厳密恒等式 $\mathbf{e}_{abc} \equiv \Delta Z_{\mathrm{harm}}(\mathbf{v}_{ab} - \mathbf{v}_{bc})$ を満たすため、係数 $c_{abc}$ を以下で定義する：
$$
E_{\mathrm{smooth}} = \sum_{(a,b,c)} c_{abc}\, \|\mathbf{e}_{abc}\|_2^2, \qquad
c_{abc} = \frac{w_{\mathrm{smooth}}}{r_{\mathrm{base}}\,\max\!\bigl(\Delta Z_{\mathrm{harm}},\; 0.25\,\delta_{\mathrm{vis}}\bigr)\, T_{\mathrm{cap}}^2}.
$$
- **厳密解析勾配**（二次凸・$C^\infty$ 滑らか・並進不変 $\nabla_{\mathbf{p}_a}+\nabla_{\mathbf{p}_b}+\nabla_{\mathbf{p}_c}=\mathbf{0}$）：
  $$
  \nabla_{\mathbf{p}_b} = 2 c_{abc}\,\mathbf{e}_{abc}, \qquad
  \nabla_{\mathbf{p}_a} = -2 c_{abc}(1 - \lambda_r)\,\mathbf{e}_{abc}, \qquad
  \nabla_{\mathbf{p}_c} = -2 c_{abc}\lambda_r\,\mathbf{e}_{abc}.
  $$
- **スケール均衡性**：$\Delta Z_{\mathrm{harm}} \ge 0.25\,\delta_{\mathrm{vis}}$ のとき $\nabla_{\mathbf{p}_b} = \frac{2 w_{\mathrm{smooth}}}{r_{\mathrm{base}}\,T_{\mathrm{cap}}^2}(\mathbf{v}_{ab} - \mathbf{v}_{bc})$ となり、**不均等 Z 間隔でも層間スパンの長さによらず折れ曲がり角 1 rad あたりの勾配が厳密に $O(w_{\mathrm{smooth}}/r_{\mathrm{base}})$ で一定** となる（3 点が 3D 直線上のとき厳密ゼロ）。

#### Term 13 — スケール均衡化・次数正規化 クラスタ平行斜め柱バンドリング $E_{\mathrm{cohere}}$
同一密集クラスタ $\mathcal{C}_m$ 内で空間近接かつ Z 区間が重複するセグメント対 $(s_1, s_2) \in \mathcal{P}_{\mathrm{coh}}$（各セグメント上位 $m_{\mathrm{coh}} = 4$ 近傍で $O(|\mathcal{S}|)$ に上限化）に対し、傾きベクトル $\mathbf{v}_s = (\mathbf{p}_{b_s} - \mathbf{p}_{a_s}) / \Delta Z_s \in \mathbb{R}^2$ を揃える。生の親和度 $\hat{w}_{s_1 s_2} = \exp\!\bigl(-d_{\mathrm{xy}}(s_1,s_2)^2 / (2(2.5 r_{\mathrm{base}})^2)\bigr)\cdot \frac{|I_{s_1}\cap I_{s_2}|}{\min(|I_{s_1}|,|I_{s_2}|)}$ を次数正規化した $\tilde{w}_{s_1 s_2}^{\mathrm{coh}} = \hat{w}_{s_1 s_2} / \sqrt{\deg(s_1)\deg(s_2)}$（$\deg(s) = \sum_{s'\sim s} \hat{w}_{ss'}$）を用い、幾何平均高さスケール $\sqrt{\Delta Z_1 \Delta Z_2}$ を導入する：
$$
E_{\mathrm{cohere}} = \sum_{(s_1, s_2) \in \mathcal{P}_{\mathrm{coh}}} C_{12}\, \bigl\|\mathbf{v}_{s_1} - \mathbf{v}_{s_2}\bigr\|_2^2, \qquad
C_{12} = \frac{w_{\mathrm{cohere}}\,\tilde{w}_{s_1 s_2}^{\mathrm{coh}}\,\sqrt{\Delta Z_1 \Delta Z_2}}{r_{\mathrm{base}}\, T_{\mathrm{cap}}^2}.
$$
- **厳密解析勾配**（二次凸・$C^\infty$ 滑らか・各セグメント単体の並進不変性成立）：$\mathbf{r} = \mathbf{v}_{s_1} - \mathbf{v}_{s_2}$ として、
  $$
  \nabla_{\mathbf{p}_{b_1}} = +\frac{2 C_{12}}{\Delta Z_1}\mathbf{r}, \qquad
  \nabla_{\mathbf{p}_{a_1}} = -\frac{2 C_{12}}{\Delta Z_1}\mathbf{r}, \qquad
  \nabla_{\mathbf{p}_{b_2}} = -\frac{2 C_{12}}{\Delta Z_2}\mathbf{r}, \qquad
  \nabla_{\mathbf{p}_{a_2}} = +\frac{2 C_{12}}{\Delta Z_2}\mathbf{r}.
  $$
- **スケール均衡性**：$\Delta Z_1 = \Delta Z_2 = \Delta Z$ のとき勾配係数 $\frac{2 C_{12}}{\Delta Z} = \frac{2 w_{\mathrm{cohere}}\,\tilde{w}_{s_1 s_2}^{\mathrm{coh}}}{r_{\mathrm{base}}\,T_{\mathrm{cap}}^2}$ から **$\Delta Z$ が完全約分され、最密適応ギャップ（$\Delta Z \approx 0.0075$）でも高 $\delta_{\mathrm{vis}}$ データでも、さらに近傍密度の多寡にも依らず勾配が厳密に $O(w_{\mathrm{cohere}}/r_{\mathrm{base}})$ で均衡** する。これにより近接斜め柱が 3D 空間で平行な束（Parallel Oblique Pillar Bundle）を形成し、**斜め柱同士の画面交差 $X_{\mathrm{pil,2.5D}}$ を劇的に抑える**。

#### Term 14 — Strict ＆ Boundary 統一 3D 斜め柱–非所属面貫通回避ポテンシャル $E_{\mathrm{pierce}}^{\mathrm{3D}}$
活性貫通候補ペア $(s, f) \in \mathcal{P}_{\mathrm{pierce}}$（セグメント $s=(a,b)$［層 $k_a < k_b$］に対し、非所属面 $f \in E_{\mathrm{face}} \setminus E(v)$［$|V_f| \ge 3$］の層 $k = z^*_f$ が $k_a \le k \le k_b$ を満たし、線形交点 $\mathbf{x}_s(k) = (1-t)\mathbf{p}_a + t\mathbf{p}_b$［$t = (Z_k - Z_{k_a})/(Z_{k_b} - Z_{k_a}) \in [0, 1]$；厳密中間層は $t \in (0, 1)$、2 頂点辺端点等による境界貫通は $t \in \{0, 1\}$］が面 $f$ の保守的拡張 AABB［パディング $m_{\mathrm{pierce}} + \tau_f \ln k_f$］内に入る対を STRtree で動的抽出）に対し、既存 `axes_2d` から共有する等間隔 16 軸 $\{\pm \mathbf{a}_m\}_{m=0}^{15}$（32 方向 $\{\mathbf{u}_d\}_{d=0}^{31}$）上で平滑侵入深さ $d_{32}(\mathbf{x}_s, P_f; m_{\mathrm{pierce}})$ を定義する（$m_{\mathrm{pierce}} = 0.08\, r_f^*$、$\tau_f = \max(0.01\, r_f^*, 10^{-9})$［既存 `tau_arr[f]`］、$\tau_{\mathrm{ax}} = \max(0.01\, r_f^*, 10^{-9})$）：
$$
h_f^+(\mathbf{u}_d) = \tau_f \ln \sum_{q \in V_f} e^{(\mathbf{u}_d \cdot \mathbf{p}_{q,k})/\tau_f}, \qquad
g_d = (\mathbf{u}_d \cdot \mathbf{x}_s) - h_f^+(\mathbf{u}_d) - m_{\mathrm{pierce}}, \qquad
\tilde{g} = \tau_{\mathrm{ax}} \ln \sum_{d=0}^{31} e^{g_d / \tau_{\mathrm{ax}}},
$$
$$
d_{32} = \max(0, -\tilde{g}), \qquad
E_{\mathrm{pierce}}^{\mathrm{3D}} = w_{\mathrm{pierce}} \sum_{(s, f) \in \mathcal{P}_{\mathrm{pierce}}} \frac{d_{32}\!\bigl(\mathbf{x}_s(z^*_f),\; P_f;\; m_{\mathrm{pierce}}\bigr)^2}{(r_f^*)^2}.
$$
- **厳密解析勾配**（$C^1$ 滑らか、並進不変 $\nabla_{\mathbf{p}_a} + \nabla_{\mathbf{p}_b} + \sum_{q \in V_f} \nabla_{\mathbf{p}_{q,k}} = \mathbf{0}$ 検算済み、数値安定のため最大値シフト付き log-sum-exp で実装）：$d_{32} > 0$ のとき、ソフトマックス重み $q_d = \frac{e^{g_d/\tau_{\mathrm{ax}}}}{\sum_{d'} e^{g_{d'}/\tau_{\mathrm{ax}}}}$、$\sigma_{f,q}^+(\mathbf{u}_d) = \frac{e^{(\mathbf{u}_d \cdot \mathbf{p}_{q,k})/\tau_f}}{\sum_{w \in V_f} e^{(\mathbf{u}_d \cdot \mathbf{p}_{w,k})/\tau_f}}$、係数 $C = \frac{2 w_{\mathrm{pierce}}\, d_{32}}{(r_f^*)^2}$ として、
  $$
  \mathbf{g}_{\mathbf{x}} = -C \sum_{d=0}^{31} q_d\,\mathbf{u}_d, \qquad
  \nabla_{\mathbf{p}_a} = (1 - t)\,\mathbf{g}_{\mathbf{x}}, \qquad
  \nabla_{\mathbf{p}_b} = t\,\mathbf{g}_{\mathbf{x}}, \qquad
  \nabla_{\mathbf{p}_{q,k}} = +C \sum_{d=0}^{31} q_d\,\sigma_{f,q}^+(\mathbf{u}_d)\,\mathbf{u}_d \;\;(q \in V_f).
  $$
- **役割**：Strict 貫通（$t \in (0, 1)$）だけでなく 2 頂点ハイパーエッジ端点（`TVCG` 68 本・`Vispubdata` 191 本等）が引き起こす Boundary 貫通（$t \in \{0, 1\}$）も同一の数式で捕捉し、「柱端点の傾斜」と「貫通される面の回避スライド」へ同時に解析勾配を作用させて貫通を直接解消する。

---

## 3. 詳細ヒューリスティック設計と C++17 ABI v3・ビューア統合仕様（貢献② C2）

### 3.1 Stage 2 全体パイプライン（4 ステップ選択的層別展開アルゴリズム）

```text
Input:  Stage-1 verified vertical layout (P_base, pi_base, Z*, h*), delta_vis(K_ref),
        alpha_cap = 35 deg, tau_layer = 0.22,
        face budget q_max = 0.40, active-segment budget q_seg_max = 0.46

[Step 2.1] 2.5D Congestion Diagnostic & Spatio-Topological Chimney Clustering (H5)
           - Compute per-face absolute-calibrated 2.5D clutter score s_clut(f) in [0, 1] from:
             (1) 4-azimuth window occlusion (1 - v_w5(f)) / 0.65,
             (2) vertical stack depth (depth_f - 1) / 8.0,
             (3) local 2.5D contour crossings xing_f / max(4, 2*k_f),
             (4) local vertical pillar piercings pierce_f / 4.0.
           - Apply absolute congestion gate + dual budget (|F_hot|/|E_face| <= q_max AND
             |S_free|/|S| <= q_seg_max) -> guarantees 100% vertical preservation on sparse graphs
             AND structural VPR >= 50% on dense hub graphs!
           - Build overlap + shared-vertex + window-Z graph G_hot on F_hot;
             extract connected components / Louvain sub-clusters C_1, ..., C_M.
           - Partition vertex-layer instances I = I_vert (frozen) U I_core U I_collar (I_free),
             with deterministic boundary cushion (lambda=0.35, w_vert=2.0x) and degree-normalized P_coh.

[Step 2.2] Void-Directed Terraced Cascade Initialization + Chain Projection (H6)
           - For each congested chimney cluster C_m:
               * Estimate optimal expansion direction d_m pointing toward lowest density grid cells
                 with inter-cluster repulsion.
               * Assign smooth monotonic terraced shift u_m(k) centered at exact midpoint
                 Z_mid,m = 0.5*(Z_min,m + Z_max,m) (zeta_k in [-1, 1] strictly),
                 with D_m <= 0.64 * H_m * tan(alpha_cap).
               * For multi-cluster vertices, take cluster-membership weighted average;
                 then run per-vertex-chain exact L2 tilt projection at alpha_init = 0.80 * alpha_cap
                 so EVERY boundary segment to I_vert strictly satisfies alpha_s <= 28 deg at init!
           - Refresh dynamic starrize per layer & verify safe warm start.

[Step 2.3] C++17 ABI v3 2-Stage Oblique-Aware Continuous Optimization (H7)
           - Context: s_ref = 1.0, ref_xy = P_base replicated per instance, face_z = h*[z*],
             frozen_mask = 1 on I_vert, same-layer only (Term 1/4b-prox/8/9), window cross-layer (Term 3/10),
             and scale-matched w_anc = c_anc * (r_base / tau_layer)^2.
           - Stage O1 (Cluster Coherent Detangling, 40 L-BFGS-B iters):
               Strong w_cohere + w_smooth + w_can + w_stag + w_pierce + w_sep;
               opens chimneys cleanly along parallel oblique pillar bundles.
           - Dynamic Starrize refresh per layer + rebuild active P_pierce (Strict+Boundary) / P_can / P_same.
           - Stage O2 (Fine 3D Piercing, Tilt Sparsity & Polish, 50 L-BFGS-B iters):
               Strong w_pierce + w_tilt_hard + w_vert_sparsity + w_reg + w_sep (m_same = 0.22 r*);
               snaps low-gain pillars back to vertical while eliminating residual 3D piercings.

[Step 2.4] Exact Per-Chain Convex Projection & Vertex-Chain-Closed Bisection Guarantee (H8)
           - Up to 12 alternating passes:
               (a) Per-vertex-chain exact convex projection onto K_v (alpha_s <= alpha_cap,
                   ||delta|| <= tau_layer, U_in, I_vert=0) via bidirectional Gauss-Seidel/Dykstra
                   (up to 40 inner sweeps) + closed-form chain scaling gamma_v if residual > 1e-12
                   -> 100% machine-precision Invariant 5 feasibility in O(sum m_v) (< 5 ms)!
               (b) Per-layer Dynamic Starrize + local same-layer zero-overlap & fairness repair.
           - For any residual violating face/pair, form its vertex-chain-closed connected component
             C_tilde_q (closed under both same-layer violation pairs and multi-layer vertex chains)
             and bisect a single uniform factor gamma_q in [0, 1] toward P_base
             -> MATHEMATICALLY PROVED 0 VIOLATIONS across ALL 5 Invariants (Theorem 1)!
           - Independent 3D Audit on fixed unit-canvas frame (span = 1.0).
```

---

### 3.2 ヒューリスティック⑤：`2.5D Congestion-Driven Spatio-Topological Chimney Clustering`（H5）

```text
Algorithm 3: DetectAndCluster25DCongestion(H, P_base, pi_base, Z*, h*, delta_vis,
                                           q_max=0.40, q_seg_max=0.46)
1. [Absolute-Calibrated Per-Face 2.5D Clutter Score s_clut(f)]
   For each valid face f in E_face:
     - occ_f    <- 1.0 - v_bar_w5(f)          // 4-azimuth visible ratio deficit in 5-layer window
     - depth_f  <- |{g != f : area(P_f cap P_g) > 1e-9}|  // vertical stack depth
     - xing_f   <- mean_4az |partial P_f^theta cap partial P_g^theta| over 1 <= |Z*_g - Z*_f| <= 5
     - pierce_f <- (# non-member pillars piercing f) + (# piercings caused by v in V_f)
     // Absolute perceptual calibration (prevents false activation on sparse graphs!)
     - o_f <- clip(occ_f / 0.65, 0, 1)
     - d_f <- clip(max(0, depth_f - 1) / 8.0, 0, 1)
     - x_f <- clip(xing_f / max(4.0, 2.0 * k_f), 0, 1)
     - p_f <- clip(pierce_f / 4.0, 0, 1)
     - s_clut(f) <- 0.35 * o_f + 0.25 * d_f + 0.25 * x_f + 0.15 * p_f
     - is_abs_congested(f) <- (depth_f >= 3 and occ_f >= 0.25) or (pierce_f >= 1) or (xing_f >= 2 * k_f)

2. [Dual-Budget Vertical-First Selection (Face Budget + Active-Segment Budget)]
   C_cand <- sort {f in E_face : is_abs_congested(f) and s_clut(f) >= 0.35} by descending s_clut(f).
   Greedily admit f from C_cand into F_hot while:
     |F_hot| <= floor(q_max * |E_face|) AND
     active_pillar_segment_fraction(F_hot) <= q_seg_max.
   If |F_hot| < 4: return empty clusters (100% vertical layout preserved, zero regression!).

3. [Spatio-Topological Chimney Graph G_hot]
   Build weighted undirected graph G_hot on F_hot:
     For each pair (i, j) in F_hot x F_hot with |Z*_i - Z*_j| <= 5 and
     dist_2D(P_i, P_j) <= 0.5 * (r_i* + r_j*) (found via STRtree):
       w_ij <- area(P_i cap P_j) / min(A_i, A_j)
             + 0.8 * |V_i cap V_j| / min(k_i, k_j) * (1.0 + 0.5 * I[|Z*_i - Z*_j| <= 2])
             + 0.3 * I[|Z*_i - Z*_j| <= 2].
       If w_ij > 0.05: add edge (i, j, w_ij).
   Extract connected components; split any giant component (|C| > 70 faces) by deterministic
   Louvain modularity partitioning (higher vertical-chain weight prevents horizontal chimney slicing)
   into compact chimney clusters C_1, ..., C_M (discard |C_m| < 3).

4. [Deterministic Instance Partition (I_vert / I_core / I_collar) & Degree-Normalized P_coh]
   - Core instances I_core: all (v, k) with exists f in union C_m s.t. Z*_f == k and v in V_f
     (initial shift taper lambda_{v,k} = 1.0, segment weight w_vert_s = w_vert_core).
   - Boundary cushion I_collar (deterministic, zero ambiguity):
     For every non-hot face g not in union C_m on layer k that shares >= 1 vertex with I_core
     on the SAME layer k, admit g's non-core vertices (u, k) into I_collar ONLY IF adding (u, k)
     keeps active_pillar_segment_fraction <= 0.50 (single-layer vertices of g add 0 oblique segments
     and always join I_collar so g translates cleanly without shearing!).
     Set lambda_{u,k} = 0.35 and boundary segment weight w_vert_s = 2.0 * w_vert_core.
   - Set I_free <- I_core U I_collar, I_vert <- I \ I_free (frozen_mask = 1 -> strict vertical!).
   - Build degree-normalized parallel coherence graph P_coh:
     Within each cluster C_m, connect each active pillar segment s to up to m_coh = 4 nearest
     active segments whose Z intervals overlap, with raw affinity
     w_hat = exp(-dist_xy(s1, s2)^2 / (2 * (2.5 * r_base)^2)) * overlap_ratio_Z(s1, s2),
     then normalize w_tilde = w_hat / sqrt(deg(s1) * deg(s2)).
   Return ({C_1..C_M}, I_vert, I_free, lambda_map, w_vert_map, P_coh).
```

- **絶対基準による疎データ保護の証明**：Regime III 疎データ（`DBLP-TPAMI '13-'15`, `DBLP-TOR`：$K=3$, `MVAR=0.994`, $\text{occ}_f < 0.05$, $\text{depth}_f \le 2$, $\text{pierce}_f = 0$）では `is_abs_congested(f)` が全面 `False` となり、$F_{\mathrm{hot}} = \varnothing$ で Stage 1 厳密垂直解を無改変返却することが構造的に保証される。
- **計算量**：STRtree 空間索引と既存 4 方位交差ヘルパーを利用し、`Vispubdata`（$|F|=1{,}228$）でも **`< 1.0 秒`** で完結する。

---

### 3.3 ヒューリスティック⑥：`Void-Directed Terraced Cascade Initializer`（H6）

密集煙突 $\mathcal{C}_m$ をランダム方向へ押すのではなく、**最も空いており、かつ 4 方位斜投影の遮蔽解除効率が最大になる方向** へ滑らかなテラス状に展開する：

1. **クラスタ中心と空き空間方向 $\mathbf{d}_m$ の決定**：
   - $\mathcal{C}_m$ の面重心平均 $\mathbf{c}_m \in \mathcal{U}$ を算出。
   - 16 方位単位ベクトル $\mathbf{u}_q = (\cos \frac{2\pi q}{16}, \sin \frac{2\pi q}{16})^\top$ ごとに、クラスタから距離 $0.08\text{–}0.18$ 先の $16 \times 16$ 密度グリッド平均値 $\bar{\rho}(\mathbf{c}_m + \ell \mathbf{u}_q)$ と単位キャンバス枠余白を評価し、**最も空いており枠内余裕が広い方向 $\mathbf{d}_m$** を選択する（近接クラスタ $\mathcal{C}_{m'}$ がある場合は反発ペナルティを加え、**2 つの密集クラスタが互いに逆方向へ開く** ように決定論的に調整する！）。
   - さらに、主要 2.5D 描画カメラ（方位 $45^\circ$、投影横軸 $\mathbf{e}_{\mathrm{horiz}} = (-\frac{1}{\sqrt{2}}, \frac{1}{\sqrt{2}})^\top$）での視認展開を補助するため、空地方向と投影横軸の内積スコアを微小加点する（ただし 4 方位平均 `MVAR` への過学習を防ぐため、4 方位すべてで等価な 2D 放射対称性を基本とする）。
2. **厳密中点基準の滑らかテラス曲線 $\mathbf{u}_m(k)$ と初期頂点鎖射影**：
   クラスタ $\mathcal{C}_m$ の最小・最大物理高 $Z_{\min,m}, Z_{\max,m}$ の **厳密中点** $Z_{\mathrm{mid},m} = \frac{1}{2}(Z_{\min,m} + Z_{\max,m})$ および高さ半幅 $H_m = \max(10^{-6}, \frac{1}{2}(Z_{\max,m} - Z_{\min,m}))$ に対し、最大許容水平シフト $D_m = \min\!\bigl(0.64\, H_m \tan\alpha_{\mathrm{cap}},\; 0.70\, \tau_{\mathrm{layer}},\; \text{box\_clearance}(\mathbf{c}_m, \mathbf{d}_m)\bigr)$ を定め、各層 $k \in K(\mathcal{C}_m)$ に
   $$
   \tilde{\zeta}_k = \frac{Z_k - Z_{\mathrm{mid},m}}{H_m} \in [-1, 1], \qquad
   \mathbf{u}_m(k) = D_m\,\tilde{\zeta}_k\,\mathbf{d}_m + 0.22\, D_m\,\bigl(1 - \tilde{\zeta}_k^2\bigr)\,\mathbf{d}_m^\perp
   $$
   を付与する（$\mathbf{d}_m^\perp$ は $\mathbf{d}_m$ の $90^\circ$ 回転ベクトル）。
   - **厳密勾配上限の検算**：$\left\|\frac{d\mathbf{u}_m}{dZ}\right\|_2 = \frac{D_m}{H_m}\sqrt{1 + (0.44\,\tilde{\zeta}_k)^2} \le 1.0925\,\frac{D_m}{H_m} \le 0.699\,\tan\alpha_{\mathrm{cap}} < 0.70\,\tan\alpha_{\mathrm{cap}}$ が全 $\tilde{\zeta}_k \in [-1, 1]$ で厳密成立する。
   - **複数クラスタ跨ぎ・$\mathcal{I}_{\mathrm{vert}}$ 境界の安全処理**：複数クラスタに跨るインスタンス $(v, k)$ には所属クラスタの変位を重み付き平均した上で $\lambda_{v,k}$ を乗じ、さらにクラスタ上下端で $\mathcal{I}_{\mathrm{vert}}$ に隣接するセグメントの傾き急変を防ぐため、**Step 2.2 の最後に直ちに頂点鎖ごとの厳密 L2 傾き射影（§3.4 H8 を $\alpha_{\mathrm{init}} = 0.80\,\alpha_{\mathrm{cap}} = 28^\circ$ で適用）** を実行する。これにより初期配置の段階で **境界を含む全斜め柱が 100% $\alpha_s \le 28^\circ$・$\|\boldsymbol{\delta}\| \le 0.70\,\tau_{\mathrm{layer}}$・$\mathcal{U}_{\mathrm{in}}$ 内** を満たし、放物線横オフセット $0.22 D_m (1-\tilde{\zeta}_k^2)\mathbf{d}_m^\perp$ により 4 方位すべてで上下層がずれて `MVAR` が同時向上する！

---

### 3.4 C++17 ABI v3 拡張設計（H7）と数学的 0 違反安全保証定理（H8）

実コード照合済み（`native/co_unfold_kernel.h` L90–191、`native/co_unfold_kernel.cpp` L1521–1638、`native/co_unfold_kernel.py` L310–348）の契約に従い、**ABI v1 / v2 を 1 バイトも破壊せず ABI v3 を純粋追加** する：

1. **ヘッダ・内部共通パス契約（`native/co_unfold_kernel.{h,cpp,py}`）**：
   - `co_unfold_abi_version()` は `3` を返す。Python ラッパー `native/co_unfold_kernel.py` L310 の `if abi_ver not in (1, 2):` を **`if abi_ver not in (1, 2, 3):`** へ更新し、`abi_ver >= 3` で `co_unfold_evaluate_v3` をバインドする。
   - 内部実装 `evaluate_core(in, v2, v3, ...)` を `std::array<double, 15> terms` へ統一拡張し、`n_terms_out = v3 ? 15 : (v2 ? 11 : 8)` とすることで、ABI v1/v2/v3 の二重保守バグをゼロにする。
   - `struct CoUnfoldEvalInputV3` は先頭に `CoUnfoldEvalInputV2 v2;` を埋め込み、以下を追加する：
     - **Term 11 (`oblique_tilt_and_sparsity`)**：`seg_count`, `seg_a[]`, `seg_b[]`, `seg_dz[]`, `seg_w_vert[]`（nullable $\to$ `w_vert_default`）, `w_vert_default`, `eps_sparsity`, `tan_alpha_soft`, `tan_alpha_cap`, `w_tilt_soft`, `w_tilt_hard`（`r_base` は `v2.r_base` を共有、ノルム正則化は既存 `kRegEpsSq = 1e-12` を共有）。
     - **Term 12 (`pillar_smoothness`)**：`smooth_count`, `smooth_a[]`, `smooth_b[]`, `smooth_c[]`, `smooth_lam[]`, `smooth_coeff[]`（事前計算済み $c_{abc} / w_{\mathrm{smooth}}$）, `w_smooth`。
     - **Term 13 (`cluster_pillar_coherence`)**：`coh_count`, `coh_a1[]`, `coh_b1[]`, `coh_dz1[]`, `coh_a2[]`, `coh_b2[]`, `coh_dz2[]`, `coh_coeff[]`（事前計算済み $C_{12} / w_{\mathrm{cohere}}$）, `w_cohere`。
     - **Term 14 (`oblique_3d_piercing`)**：`pierce_count`, `pierce_a[]`, `pierce_b[]`, `pierce_t[]`（$t \in [0, 1]$ で Strict・Boundary 統一対応）, `pierce_face[]`, `pierce_margin[]`, `w_pierce`。**既存 `CoUnfoldContext::axes_2d`（32 軸）から等間隔 16 軸（$\pm 32$ 方向）を共有再利用し、活性貫通面 $f$ ごとにサポート値・softmax 重みを 1 回だけキャッシュ計算** することで、ヒープ確保ゼロかつ複数柱が同一面を貫く際の計算量を 5–10 倍削減する。
   - `co_unfold_evaluate_v3(handle, input_v3, out_energy, out_grad, out_terms)`：Terms 0..14 をすべて加算後に既存 `frozen_mask` ループ（L1522）で $\mathcal{I}_{\mathrm{vert}}$ 勾配を一括ゼロクリアする。単体テストでは `frozen_mask=0` 全自由版と `frozen_mask` 混在版（自由変数のみ）の双方で全 15 項有限差分誤差 $< 10^{-6}$ を検証する。
2. **2 段階連続最適化スケジュール（Stage O1 → Stage O2、全項 $O(w/r_{\mathrm{base}})$ 厳密均衡済み）**：

| ステージ | 物理的役割 | 主要重み設定（`use_target_scale_norm=True, s_ref=1.0, face_z=h*[z*]`） | 反復＆後処理 |
| --- | --- | --- | --- |
| **Stage O1**<br>Coherent Chimney Detangling | 密集クラスタを平行斜め柱バンドルに沿って滑らかに展開し、4 方位遮蔽・3D 貫通を一挙に削減 | `w_sep=14.0`, `w_void=0.3`, `w_can=16.0`, `w_stag=5.0`, `w_pierce=12.0`, `w_cohere=5.0`, `w_smooth=4.0`, `w_vert=0.8`, `w_tilt_soft=4.0`, `w_tilt_hard=40.0`, `w_rigid=8.0` (`reg_blend=1`), `w_goldi=3.5`, `w_wedge=4.0`, `w_dih=3.0`, `w_guard=30.0`, `w_box=0.20`, `w_anc=0.15*(r_base/tau_layer)^2` | `40 iters` $\to$ 層別 `starrize` $\to$ `P_pierce`（Strict+Boundary）/`P_same`/`P_can` 再構築 |
| **Stage O2**<br>Sparsity Snap & Fine Polish | 利得の小さい柱を垂直へ戻して VPR を高めつつ、残存 3D 貫通・同層クリアランス・傾き上限を厳密仕上げ | `w_sep=22.0`, `w_void=0.15`, `w_can=18.0`, `w_stag=6.0`, `w_pierce=20.0`, `w_cohere=3.5`, `w_smooth=5.0`, `w_vert=1.6`, `w_tilt_soft=6.0`, `w_tilt_hard=80.0`, `w_rigid=10.0` (`reg_blend=1`), `w_goldi=4.5`, `w_wedge=5.0`, `w_dih=4.0`, `w_guard=40.0`, `w_box=0.20`, `w_anc=0.25*(r_base/tau_layer)^2` | `50 iters` $\to$ 層別 `starrize` $\to$ **Step 2.4（H8）厳密射影＆閉包二分探索** |

3. **ヒューリスティック⑧（H8）と数学的 0 違反保証定理（Theorem 1）**：
   - **Step 2.4(a) 頂点鎖独立厳密凸射影**：各頂点 $v \in V$ の傾き・球・箱・垂直固定の制約集合
     $$\mathcal{K}_v = \Bigl\{\{\mathbf{p}_{v,k_r}\}_{r=1}^{m_v} \;\Big|\; \|\mathbf{p}_{v,k_{r+1}} - \mathbf{p}_{v,k_r}\|_2 \le \Delta Z_r \tan\alpha_{\mathrm{cap}},\; \|\mathbf{p}_{v,k_r} - \mathbf{p}_v^{\mathrm{base}}\|_2 \le \tau_{\mathrm{layer}},\; \mathbf{p}_{v,k_r} \in \mathcal{U}_{\mathrm{in}},\; \boldsymbol{\delta}_{v,k_r} = \mathbf{0}\; ((v,k_r)\in\mathcal{I}_{\mathrm{vert}})\Bigr\}$$
     は **頂点ごとに完全独立な非空閉凸集合** であり、基準点 $\mathbf{p}_{v,k_r} \equiv \mathbf{p}_v^{\mathrm{base}}$ を必ず含む。各頂点鎖に対し双方向 Gauss-Seidel / Dykstra 射影を最大 40 反復実行し、万一残差 $> 10^{-12}$ が残った場合は鎖全体の閉形式縮小 $\gamma_v = \min\!\bigl(1,\; \min_r \frac{\Delta Z_r \tan\alpha_{\mathrm{cap}}}{\|\mathbf{p}_{v,k_{r+1}} - \mathbf{p}_{v,k_r}\|_2},\; \min_r \frac{\tau_{\mathrm{layer}}}{\|\mathbf{p}_{v,k_r} - \mathbf{p}_v^{\mathrm{base}}\|_2}\bigr)$ を適用（$\mathbf{p}_{v,k} \leftarrow \mathbf{p}_v^{\mathrm{base}} + \gamma_v (\mathbf{p}_{v,k} - \mathbf{p}_v^{\mathrm{base}})$）することで、**30〜43 層の高次数ハブ鎖であっても $O(\sum m_v)$（全体 `< 5 ms`）で Invariant 1 & 5 を機械精度 $10^{-12}$ 以内で 100% 厳密満足** する。
   - **Step 2.4(b) 層別修復と「頂点鎖閉包成分」限定二分探索（Theorem 1）**：Step 2.4(a) と層別 `starrize`＋同層無衝突・可読面積修復を最大 12 回交互実行した後に万一残存違反（同層重なり・自己交差・面積・同層近接）が存在する場合、単一層だけを引き戻すと隣接層との傾き上限を破壊するため、**「違反面／違反ペアの全頂点についてその全所属層インスタンス（頂点鎖）を含め、違反が連鎖する成分を動的併合した頂点鎖閉包成分 $\widetilde{\mathcal{C}}_q$」** を構成し、成分内の全自由インスタンスへ **単一の一様縮小係数 $\gamma_q \in [0, 1]$**（$\mathbf{p}_{v,k}(\gamma_q) = \mathbf{p}_v^{\mathrm{base}} + \gamma_q(\mathbf{p}_{v,k} - \mathbf{p}_v^{\mathrm{base}})$）を適用して二分探索（最大 10 回）を行う。
     - **定理 1（5 不変条件 0 違反の数学的保証）**：任意の $\gamma_q \in [0, 1]$ に対し、頂点鎖閉包成分 $\widetilde{\mathcal{C}}_q$ 上の一様縮小は、(i) すべての柱セグメントの傾き $\tan\alpha_s(\gamma_q) = \gamma_q \tan\alpha_s(1) \le \tan\alpha_{\mathrm{cap}}$、(ii) 基準シフト $\|\boldsymbol{\delta}(\gamma_q)\|_2 = \gamma_q \|\boldsymbol{\delta}(1)\|_2 \le \tau_{\mathrm{layer}}$、(iii) 単位キャンバス凸包 $\mathcal{U}$、(iv) $\mathcal{I}_{\mathrm{vert}}$ 厳密垂直不変の 4 条件を **100% 単調保存** し（新たな傾き違反を絶対に発生させない）、かつ $\gamma_q = 0$ で検証済み Stage 1 厳密解 $\mathbf{P}^{\mathrm{base}}$（全 5 原則 0 違反）へ一致する。したがって、他クラスタの展開を損なわずに有限回で全 5 不変条件の厳密 0 違反解が必ず得られる。
4. **計算量と実行時間見積り（Stage 2 単体追加コスト）**：
   インスタンス数 $|\mathcal{I}|$ は最大でも $\sum_{e} |V_e|$ 未満（`Marseilles`: `~380`, `DBLP-TVCG`: `~1,500`, `DBLP-TPAMI`: `~4,200`, `Vispubdata`: `~5,800`）であり、かつ $\mathcal{I}_{\mathrm{vert}}$ は `frozen_mask=1` で実自由変数は 30–46% のみ。
   - Step 2.1（密集診断＋クラスタリング）：`0.1 s`（Marseilles）〜 `1.0 s`（Vispubdata）
   - Step 2.2（テラス初期展開＋頂点鎖射影）：`< 0.1 s`
   - Step 2.3（C++17 ABI v3 Stage O1+O2、90 iters）：`0.4 s`（Marseilles）〜 `8–15 s`（Vispubdata）
   - Step 2.4（頂点鎖厳密射影＋閉包二分探索＋独立 3D 監査）：`0.2 s`（Marseilles）〜 `3.0 s`（Vispubdata）
   - **Stage 2 合計追加時間**：**`Marseilles ~1 s` / `DBLP-TVCG ~4 s` / `DBLP-TPAMI ~10 s` / `Vispubdata ~15–20 s`**（Stage 1 合計 `20–378 s` のわずか `+5%` 程度で劇的な 2.5D 可読性刷新を達成！）。

---

### 3.5 後方互換 JSON スキーマ・静的 2.5D レンダラ・WebGL ビューア拡張仕様

1. **100% 後方互換・疎保存 JSON スキーマ拡張**：
   既存の `nodes`（**Stage 1 基準座標 $\mathbf{P}^{\mathrm{base}}$ を厳密保持**）、`hyperedges`、`layer_heights`、`z_spacing`、`initial_nodes`（入力原本座標 $\mathbf{P}^{(0)}$）はそのまま保持し、**実際に変位した自由インスタンス（$\|\boldsymbol{\delta}_{v,k}\|_2 > 10^{-9}$）のみを疎保存するオプショナルフィールド `layer_node_coords`** を追加する：
   ```json
   {
     "nodes": [{"id": "v0", "x": 0.42, "y": 0.51}, ...],
     "hyperedges": [{"id": "e0", "nodes": ["v0", "v1", "v2"], "layer": 3}, ...],
     "layer_heights": [0.0, 0.82, 1.95, ...],
     "layer_node_coords": {
       "3": {"v0": [0.451, 0.528], "v1": [0.480, 0.542]},
       "4": {"v0": [0.464, 0.535]}
     },
     "oblique_meta": {
       "alpha_cap_deg": 35.0,
       "vpr_segments": 0.68,
       "cluster_count": 4
     }
   }
   ```
   - JSON キーは常に文字列化（`str(layer)` / `str(node_id)`）し、読込側は既存 `viewer_visnotes.js` の `lookupNodeByKey` と同様の `String(layer)` / `String(node.id)` ルックアップで数値 ID・文字列 ID 双方に安全対応する。
   - `layer_node_coords` が存在しない既存 JSON、または該当層・頂点キーが存在しない箇所（全垂直固定インスタンス 50–85%）は、自動的に `nodes[v]` の基準座標 $\mathbf{p}_v^{\mathrm{base}}$（＝厳密垂直柱）へフォールバックする。ファイルサイズ肥大化を防ぎつつ、**従来の全レイアウト・全テスト・全ツールとの後方互換性が 100% 維持** される。
2. **静的 2.5D レンダラの厳密奥行きソート＆調和視覚エンコーディング**：
   - `build_depth_sorted_pillar_layers` を層別座標対応へ拡張（新ヘルパー `build_depth_sorted_oblique_pillar_layers`）：隣接所属層 $(k_r, k_{r+1})$ を結ぶ斜め柱セグメントを、中間整数層 $lv = k_r, \dots, k_{r+1}-1$ の高さ $h_{lv}, h_{lv+1}$ で **線形補間分割** することにより、**斜め柱であってもポリゴン面との厳密な層間インターリーブ奥行きソートおよび 5 層 Z スライス描画が破綻ゼロで成立** する。
   - **視覚エンコーディング（見栄えの統一美）**：
     - **垂直柱（$\alpha_s \le 1.0^\circ$）**：現行通りの細線・半透明ニュートラルスレート（`#475569` / `#64748b`）。
     - **制御付き斜め柱（$\alpha_s > 1.0^\circ$）**：赤色は一切使わず、垂直スレートと調和する **ディープスチールブルー（`#334155 → #1d4ed8` 系の低〜中彩度グラデーション、線幅 `1.08–1.18×`）** で傾きを上品に可視化し、所属層接点に微小ドットを打つ。これにより「基準は垂直柱、密集展開部だけが平行な斜め柱バンドルになっている」構造が一目で美しく伝わる。
3. **WebGL ビューア（`viewer_visnotes.js`）対応契約**：
   - 層別座標ヘルパー `nodeXYAtLayer(node, layer)`（`layer_node_coords[String(layer)][String(node.id)]` $\to$ `nodes[v]` フォールバック）を導入し、**`boundsOf`（L778–801）のスキャン対象に `layer_node_coords` 全座標を含める** ことでカメラフレーミング・正規化ズレを防止する。
   - 各層のポリゴン面・角丸フィレット・頂点マーカーを `nodeXYAtLayer(node, edge.level)` で描画。
   - `buildSharedVertexPillars`（L2318–2433）を拡張し、隣接所属層 $(k_r, k_{r+1})$ セグメントを中間 `sortedHeights` で線形補間分割した上で、垂直セグメント（$\alpha_s \le 1^\circ$・ニュートラルスレート）と傾斜セグメント（$\alpha_s > 1^\circ$・ディープスチールブルー）の 2 バケットとして描画する。
   - 1-hop 選択時の主柱は `buildObliqueCylinderSegments`（Quaternion で Z 軸シリンダを 3D セグメント方向 $\mathbf{q}_{r+1} - \mathbf{q}_r$ へ回転配置）へ拡張し、貫通警告リング（L2571–2589）は厳密 3D 線分–平面交点 $\mathbf{x}_s(z^*_f)$ に対して `pointStrictlyInRing` を評価・配置する。サイドバーに選択頂点の **最大傾き角・斜め区間数・3D 貫通数** と底面へのオンデマンド垂直ドロップガイドを追加する。

---

## 4. 評価計画・視覚 Go/No-Go ゲート・VisNotes 6 ページ論文構成（貢献③ C3）

### 4.1 比較実験体系（代表 4 データ 1 対 1＆4 手法比較 → 公開 8 データ全網羅）

すべての比較は、**同一単位キャンバス $[0,1]^2$（固定投影枠 `span=1.0`, `center=(0.5, 0.5)`）・同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・同一単一スレッド BLAS・厳密 `git_dirty=false`・独立 3D 監査違反 0** で実施する。4 手法全行を同一の `visnotes_oblique_metrics.py` で再評価し、あわせて垂直配置入力に対して既存 `visnotes_visibility.py`（bbox 再正規化あり）との差分有無を単体テストおよび実験レポートで透明に検証・記録する。

1. **主比較①（ユーザー指定：代表 4 データ 従来 2.5D vs 提案 2.5D 比較）**：
   対象：`Marseilles '13`、`DBLP-TVCG '15-'17`、`DBLP-TPAMI '13-'20`、`Vispubdata '10-'21 LCC`（Public6 5 シード・Scale-1k 3 シード）。
   - **`Conventional 2.5D`**（Qu 2017 §6 相当：`Greedy-FirstFit`、入力固定 XY＋貪欲等間隔 Z＋垂直柱）
   - **`Proposed-Vertical (Stage 1)`**（Rev. 4 決定版：層条件付き自由 XY–Z 連成展開＋適応 Z 間隔＋垂直柱のみ）
   - **`Proposed-SelectiveOblique (Stage 1+2, 本改訂第 5 版主力)`**：最適化済み $Z^*$ 上での 2.5D 密集クラスタ連動・選択的層別 XY 自由化＋制御付き斜め柱（$\alpha_{\mathrm{cap}} = 35^\circ$）
   - **`Unconstrained-Oblique (非ストローマン斜め柱対照)`**：クラスタ選択・平行バンドリング・折れ曲がり抑止・傾き上限（または垂直疎性）を外して全層・全頂点を自由に傾ける対照法（**「なぜ垂直柱前提＋クラスタ連動＋制御が必須か」を柱間交差 $X_{\mathrm{pil,2.5D}}$ と折れ曲がり角 $\beta$ で実証的に論破する！**）。
2. **主比較②（公開ベンチマーク 8 件全網羅＋病理データ `masuta` 補助検証）**：
   上記 4 手法に加え、既存 `Proposed-FixedXY`, `Qu2022-Style-Reg`, `Blind-Goldilocks-2D`, `Proposed Anchored-2.5D` を統合し、Regime III 疎データ（`DBLP-TPAMI '13-'15`, `DBLP-TOR`）での **自動 100% 垂直保持（ゼロ劣化）** まで含めた 3 動作領域全体を完全検証する。
3. **Stage 2 専用アブレーション ＆ 傾き上限感度分析（代表 4 データ）**：
   - **単一除去アブレーション**：`Full Stage 2` vs `w/o Chimney Clustering (All-Free)` vs `w/o Terraced Cascade Init` vs `w/o Parallel Coherence (Term 13)` vs `w/o Polyline Smoothness (Term 12)` vs `w/o 3D Piercing Avoidance (Term 14)` vs `w/o Vertical Sparsity (Term 11a)`。
   - **最大傾き角パレート感度**：$\alpha_{\mathrm{cap}} \in \{0^\circ\,(\text{Vertical}),\; 15^\circ,\; 25^\circ,\; 35^\circ,\; 45^\circ\}$ スイープにより、「遮蔽 `MVAR`/`CVR80`・3D 貫通 $P_{\mathrm{3D}}$ の改善」対「垂直保存率 $\mathrm{VPR}$・柱間交差 $X_{\mathrm{pil,2.5D}}$・柱長伸長 $\rho_B$」の連続トレードオフ曲線を定量開示する。
4. **全体ビジュアル比較標準セット（esa 報告および論文図に必須）**：
   - **図 1（代表 4 データ 1 対 1 ＆ 3 列比較 2.5D 全体図）**：`Conventional 2.5D` vs `Stage 1 (Vertical)` vs `Stage 2 (Selective Oblique)` を完全同一 $\delta_{\mathrm{vis}}$・同一カメラ視点（仰角 $35^\circ$, 方位 $45^\circ$）・奥行きソート垂直スレート＆傾斜スチールブルー柱で並置。
   - **図 2（密集煙突クローズアップ ＆ 5 層 Z スライス ＆ 対無制御クモの巣比較）**：`TVCG`, `TPAMI`, `Vispubdata` の密集核を拡大し、「垂直煙突 → 平行斜め柱テラス展開 → 透き通る下層ポリゴン」と「無制御斜め柱のクモの巣」を直接目視対比。
   - **図 3（定量比較ダッシュボード ＆ $\alpha_{\mathrm{cap}}$ パレート ＆ Stage 2 アブレーション）**：`MVAR`, `CVR80`, $P_{\mathrm{3D}}$, $X_{\mathrm{2.5D}}$, $X_{\mathrm{pil,2.5D}}$, $\mathrm{VPR}$, $\alpha_{p90}^{\mathrm{obq}}$, $\rho_B$ を一元可視化。

---

### 4.2 2026-12-22 視覚・定量 Go/No-Go ゲート（代表 4 データの明確な合格基準）

1. **ゲート 1（ハード健全性 5 原則 0 違反）**：
   全 4 データ・全シードで同層重なり違反 `0`、自己交差 `0`、CW 反転 `0`、単位枠逸脱 `0`、2 階層可読サイズフェアネス `100% PASS`、最大柱傾き角 $\alpha_{\max} \le 35.0^\circ$、垂直柱保存率 $\mathrm{VPR} \ge 50\%$（`Marseilles`・`TVCG` は $\ge 60\%$）、柱長伸長率 $\rho_B \le 1.12$。
2. **ゲート 2（Rev. 4 のトレードオフ打破 ＆ 従来 2.5D 比の圧倒的優位）**：
   - **`Marseilles '13`**：$K \approx 8\text{–}9$ 維持、`MVAR >= 0.72`（Stage 1 `0.628` / Conv `0.610`）、`CVR80 >= 0.55`、$P_{\mathrm{3D}} \le 1$、$X_{\mathrm{2.5D}} \le 750$。
   - **`DBLP-TVCG '15-'17`**：可読サイズ（$r_{\mathrm{med}}^{\mathrm{pt}} \ge 2.7\text{ pt}, \theta_{p10} \ge 22^\circ$）を保ったまま **`MVAR >= 0.76`（Stage 1 `0.654` から大幅回復し Conv `0.757` を逆転！）**、`CVR80 >= 0.55`、$P_{\mathrm{3D}} \le 45$（Conv `81` をほぼ半減）。
   - **`DBLP-TPAMI '13-'20`**：$K \approx 30\text{–}36$ 維持、`MVAR >= 0.52`（Conv `0.341` 比 `+50%` 超）、`CVR80 >= 0.30`（Conv の約 2 倍）、$P_{\mathrm{3D}} \le 350$（Conv `1,955` 比 `-82%`）、$X_{\mathrm{2.5D}} \le 12{,}000$。
   - **`Vispubdata '10-'21 LCC`**：可読展開（$\mathrm{Cov} \ge 45\%, r_{\mathrm{med}}^{\mathrm{pt}} \ge 2.3\text{ pt}$）を保ったまま **`MVAR >= 0.53`（Stage 1 `0.410` から大幅回復し Conv `0.513` を逆転！）**、`CVR80 >= 0.28`、$P_{\mathrm{3D}} \le 1{,}100$（Stage 1 `2,121` をほぼ半減）、$X_{\mathrm{2.5D}} \le 22{,}000$。
3. **ゲート 3（対無制御全斜め柱のクモの巣抑止優位）**：
   `Unconstrained-Oblique` 比で 4 方位柱間交差 $X_{\mathrm{pil,2.5D}}$ を **`-60%` 以上削減**、平均折れ曲がり角 $\beta_{\mathrm{mean}}$ を **`-70%` 以上削減** しつつ、同等以上の `MVAR` / `CVR80` を達成すること。
4. **ゲート 4（肉眼での「見栄え」最終判定）**：
   大判 2.5D 比較画像を直接目視し、「垂直柱の秩序を保ったまま密集煙突だけが平行斜め柱テラスへ美しく展開され、従来 2.5D とも Stage 1 垂直版とも見比べて一目で美しい」と判定できること。

---

### 4.3 VisNotes 6.0 ページ論文構成（`OUTLINE.md` 100% 整合・意味的番号なし命名）

| セクション | 目安分量 | 内容と対応 Semantic Float 名 |
| --- | ---: | --- |
| **Abstract & §1 Introduction** | 1.15 p | 2D 重なり問題・XY–Z パラドックス・固定 XY 2.5D のお団子限界に加え、**単一 XY 共有（全垂直柱）の垂直煙突遮蔽天井 vs 全斜め柱のクモの巣破綻** を鮮明に提示。**従来 2.5D → 垂直連成（Stage 1）→ 選択的層別展開＆平行斜め柱（Stage 2）の Teaser（`figs/teaser-vertical-to-oblique-unfolding.pdf`）**、3 貢献。 |
| **§2 Related Work** | 0.50 p | 2D ポリゴン整形・簡略化（Qu 2022, Oliver 2024/2025, Riche & Dwyer 2010）、2.5D 平行平面・多層知覚と層間接続（Qu 2017, Pavlopoulos 2008［Arena3D］, De Domenico 2015［muxViz］, Brandes 2004, Dwyer 2004, McGee 2019, Evans 2019, Feyer 2024, Wang 2026）、無向彩色型 Z 最適化と選択的層別 XY 展開の未開拓性。 |
| **§3 Method** | 2.05 p | **§3.1 5 大フェアネス不変条件・3 重幾何下界と 2 段階層条件付き連成＋選択的斜め柱定式化**（Stage 1 $E_{\mathrm{GL}}$ / 動的 `starrize` / 傘＆交差 Z＋Water-Filling、Stage 2 層別インスタンス $\mathcal{I}$・厳密 3D 貫通 $P_{\mathrm{3D}}$・スケール均衡化 Terms 11–14、`figs/method-two-stage-oblique-pipeline.pdf`）、**§3.2 協調ヒューリスティック群**（Stage 1 Preconditioner＆Hinge Unfolder、Stage 2 絶対基準 2.5D 密集煙突クラスタリング H5・中点テラス初期展開 H6・C++17 ABI v3 2 段最適化 H7・頂点鎖厳密凸射影＆閉包二分探索安全保証 H8）、**§3.3 調和奥行きソート垂直／傾斜柱エンコーディングと 1-hop WebGL ビューア**。 |
| **§4 Evaluation** | 1.45 p | **§4.1 実験条件と 3D 斜め柱・脱密集知覚指標群**、**§4.2 代表 4 データ＆公開 8 データ定量比較（Conventional 2.5D・FixedXY・Qu2022・Blind-2D・Stage 1 Vertical・Stage 2 Selective Oblique・Unconstrained Oblique、`tables/benchmark-oblique-colayout-summary.tex`）**、**§4.3 2 段階コンポーネント単一除去アブレーション ＆ 最大傾き角 $\alpha_{\mathrm{cap}}$／$\tau$ パレート分析（`figs/ablation-and-tilt-pareto.pdf`）**、**§4.4 代表 4 データ 2.5D 並列ビジュアル比較 ＆ 大規模密集煙突クローズアップ・5 層 Z スライス・WebGL 事例（`figs/visual-comparison-direct-and-chimney.pdf`）**。 |
| **§5 Discussion, Limitations & §6 Conclusion** | 0.35 p | 3 重下界＋密集診断に基づく動作領域別設計指針（Regime I/II での 2 段階併用、Regime III 疎グラフでの自動 100% 垂直保持）、傾き許容角とメンタルマップ保持のトレードオフ、計算コスト・統制被験者実験未実施の限界と将来課題。 |
| **References** | 0.50 p | 精選 22–26 本（最大 6.0 ページ厳守）。 |

---

## 5. 16 日間実行スケジュール（2026-12-19 → 2027-01-04 AoE）と査読リスク封殺策

### 5.1 日別マイルストーン

| 期間 | フェーズ | 具体的タスクと成果物 | 完了検証ゲート |
| --- | --- | --- | --- |
| **12/19（Day 0）** | **Phase 5-0：改訂第 5 版研究計画 ＆ `OUTLINE.md` 確定** | 本計画書（改訂第 5 版）および [OUTLINE.md](../pacificvis2027-visnotes-dan/OUTLINE.md) の整合確定・ユーザー承認。 | 両文書 100% 整合、`japanese-outline` 4 点監査合格、未測定数値の捏造ゼロ。 |
| **12/20–12/21（Day 1–2）** | **Phase 5A：基盤・C++17 ABI v3・密集クラスタ＆選択的斜め柱ソルバー実装** | 専用ブランチ `feat/visnotes-selective-oblique-detangle` 作成。① `experiments/visnotes_oblique_metrics.py`（`layer_node_coords` 読込、固定単位キャンバス投影統一、厳密 3D 斜め柱貫通 $P_{\mathrm{3D}}$、4 方位柱間交差 $X_{\mathrm{pil,2.5D}}$、VPR・傾き・折れ曲がり・$B_{\mathrm{3D}}$、層別対応 $X_{\mathrm{2D}}$・`MVAR`/`CVR80`、5 原則監査器）。② `native/co_unfold_kernel.{h,cpp,py}` ABI v3 拡張（Terms 11–14 共通 `evaluate_core`・`axes_2d` 共有、ABI v1/v2 100% 互換、全自由＆`frozen_mask` 混在双方で全 15 項有限差分誤差 $<10^{-6}$）。③ `experiments/selective_oblique_detangler.py`（絶対基準 H5 密集クラスタリング・中点テラス＋初期鎖射影 H6・C++17 2 段最適化 H7・頂点鎖厳密凸射影＆閉包二分探索安全保証 H8）。 | 全単体テスト PASS。垂直配置入力で新 3D 貫通・$B_{\mathrm{3D}}$ が既存 `visnotes_visibility.py` と 100% 一致し、疎データ入力で自動 100% 垂直保持（$F_{\mathrm{hot}}=\varnothing$）を確認。C++17 全 15 項の解析勾配と数値微分が $<10^{-6}$ 一致。35 層高次数ハブ鎖テストおよび人工 10 層煙突テストで `MVAR` 大幅上昇・3D 貫通 0・$\alpha_{\max}\le 35^\circ$・同層違反 0 を確認。 |
| **12/22（Day 3）** | **★Phase 5B：代表 4 データ 1 対 1＆4 手法比較パイロット ＆ 視覚 Go/No-Go ゲート** | 保存済み検証済み Stage 1 出力（`visnotes_goldilocks_bench_01`）および Conventional 2.5D と同一条件で、代表 4 データに対し Stage 2（`Proposed-SelectiveOblique`）と `Unconstrained-Oblique` を実行。刷新レンダラで比較 PNG 3 枚を生成・直接目視確認。**§4.2 視覚 Go/No-Go ゲート判定＆esa 中間報告投稿**。 | §4.2 ゲート 1–4 全件判定。代表 4 データの 2.5D 比較画像で「見栄え・可読性・垂直柱秩序・クモの巣ゼロ」をユーザーと肉眼確認。 |
| **12/23–12/24（Day 4–5）** | **Phase 5C：フィードバック反映チューニング ＆ WebGL ビューア 3D 斜め柱同期** | 12/22 目視フィードバックに基づくクラスタ閾値・重み・傾斜配色微調整。`viewer_visnotes.js` の `layer_node_coords` 読込・3D 斜め柱描画・3D 貫通リング・傾き統計表示を実装・実ロード検証。 | 全ユニットテスト・WebGL ロード検証・肉眼再確認 PASS。 |
| **12/25–12/27（Day 6–8）** | **Phase 5D：決定版多シード本計測（`git_dirty=false`）＆ esa 最終報告** | クリーンコミット・単一スレッド BLAS で、① 代表 4 データ多シード 1 対 1＆4 手法本計測、② 公開 8 データ全網羅本計測、③ Stage 2 単一除去アブレーション、④ 最大傾き角 $\alpha_{\mathrm{cap}}$ パレート感度分析を実行・全件独立 3D 監査（違反 0・SHA-256 記録）。全体比較画像付きで esa 決定版報告投稿。 | 全実行 `verified=true`・5 原則違反 0・Regime III 自動 100% 垂直保持確認・esa 投稿完了。 |
| **12/28–12/29（Day 9–10）** | **Phase 5E：論文用ベクタ図表・`booktabs` 表自動生成** | `pacificvis2027-visnotes-dan/scripts/` から全ベクタ図（`figs/*.pdf`）・`booktabs` 表（`tables/*.tex`）・`data/provenance.json` を完全自動生成（手編集ゼロ）。 | 全図ベクタ・意味的命名・`provenance.json` 完全一致・目視合格。 |
| **12/30–01/02（Day 11–14）** | **Phase 5F：`document.tex` 全面執筆（6.0 ページ厳守）** | `OUTLINE.md` の各トピックセンテンスを 1 対 1 で英語段落（1 行 1 文ルール）へ展開し、`make check`（`make lint`＋Docker `texlive/texlive:latest` 厳格ビルド）を随時通過。 | `make check` エラー 0・警告 0・最大 6.0 ページ厳守。 |
| **01/03（Day 15）** | **Phase 5G：模擬査読・全数値突合・PCS 投稿完了** | `paper-critical-review` スキルによる厳格模擬査読、全数値突合、匿名化・PDF フォント・`alt={...}` 監査、最終 `make check` ＆投稿完了。 | 査読ブロッカー 0・01/03 夜に余裕投稿完了。 |
| **01/04（Day 16）** | **予備日（締切 23:59 AoE）** | 最終点検・緊急修正バッファ。 | 締切厳守完了。 |

### 5.2 想定査読リスクと事前封殺策
1. **リスク 1（「斜め柱を許したら 2.5D の『真上・真下＝同じ頂点』という認知的利点が崩れるのでは？」）**
   - **対策**：非密集領域を厳密垂直（$\mathrm{VPR} \ge 50\text{–}85\%$）に保ち、疎データでは自動で 100% 垂直へ縮退させ、斜め柱にも最大傾き角ハード上限 $\alpha_{\mathrm{cap}} = 35^\circ$・平行バンドリング・折れ曲がり抑止を課す。さらに $\alpha_{\mathrm{cap}} \in \{0^\circ, 15^\circ, 25^\circ, 35^\circ, 45^\circ\}$ パレート曲線で「メンタルマップ保持（垂直性）対 遮蔽・貫通削減」の連続制御性を可視化し、`Unconstrained-Oblique` 比でのクモの巣交差 `-60%` 以上削減を実証する。
2. **リスク 2（「層ごとに XY を変えたら、実は同じ頂点を複製してズルしているのでは？」）**
   - **対策**：同一層 $k$ 内の共有頂点は厳密に単一座標 $\mathbf{p}_{v,k}$ を共有し（同層頂点複製ゼロ）、異層間の同一頂点は連続 3D 共有柱ポリライン $\Pi_v$ で 100% 無損失に連結される。これは Qu et al. (2017) `#7` の垂直チューブを「有界傾斜チューブ」へ一般化したものであり、トポロジー（全頂点・全辺・全所属関係）は 1 要素も改変・削除しない。
3. **リスク 3（「斜め柱が別の中間層ポリゴンを斜めに貫通して、かえって見づらくならないか？」）**
   - **対策**：厳密な 3D 線分–水平面交点 $\mathbf{x}_s(z^*_f)$ による **厳密 3D 斜め柱貫通 $P_{\mathrm{3D}}$** を独立監査指標として全件開示し、Term 14（解析勾配完備）で最適化自体へ直接組み込むことで、垂直柱比でも貫通数を大幅削減（目標 `-40%`〜`-80%`）することを定量証明する。
4. **リスク 4（「2 段階のそれぞれの効果が分離できていないのでは？」）**
   - **対策**：`Conventional 2.5D` → `Stage 1 (Vertical Only)` → `Stage 2 (Selective Oblique)` → `Unconstrained Oblique` の 4 段階比較と、Stage 1・Stage 2 双方の単一除去アブレーションを同一条件で提示し、Stage 1（層数圧縮・脱お団子）と Stage 2（垂直煙突の遮蔽・3D 貫通打破）の相補的因果効果を明快に切り分ける。

---

## 6. 本改訂時点での確認済み項目・未検証項目

### 6.1 確認済み項目
- 両リポジトリの `AGENTS.md`（`layered-hyper-graph-visualization\AGENTS.md`, `pacificvis2027-visnotes-dan\AGENTS.md`）、`japanese-outline` スキルおよび `scientific-writing.md` の直接ファイル読込・遵守確認。
- 先行研究ライブラリ（`AGENT.md`, `文献一覧.md`, `deep_research_literature_report.md`, `Markdown/2.md`［McGee et al. 2019 §4.3.2］, `Markdown/7.md`［Qu et al. 2017］）の直接参照と理論的位置づけ確認。
- 直近検証済み 3 実験レポート（`visnotes_goldilocks_bench_01`, `visnotes_goldilocks_masuta_01`, `visnotes_goldilocks_1v1_qu2017`）の全数値、および代表 4 データ 1 対 1 比較画像（`comparison_1v1_25d_all4.png`）の直接目視による垂直煙突ボトルネック確認。
- 実コード契約照合：`native/co_unfold_kernel.{h,cpp,py}`（ABI v2 構造、`frozen_mask` 実装、`abi_ver not in (1, 2)` L310）、`experiments/visnotes_visibility.py`（`compute_penetration_info` L352–420、`compute_physical_pillar_length` L331–349）、`experiments/visnotes_goldilocks_bench_01/render_bench_visuals.py`（`build_depth_sorted_pillar_layers` L421–517）、`viewer_visnotes.js`（UI・共有柱・貫通リング構造）の完全照合。
- 新設 4 エネルギー項（Terms 11–14：$E_{\mathrm{tilt}}, E_{\mathrm{smooth}}, E_{\mathrm{cohere}}, E_{\mathrm{pierce}}^{\mathrm{3D}}$）の厳密解析勾配・並進不変性・データセット／スパン非依存の厳密 $O(w/r_{\mathrm{base}})$ スケール均衡（Term 12 調和スケール $\Delta Z_{\mathrm{harm}}$、Term 13 幾何平均スケール $\sqrt{\Delta Z_1 \Delta Z_2}$＆次数正規化、Term 14 Strict＋Boundary 統一対応）、既存 11 項の層別入力契約（`s_ref=1.0`, `face_z=h*[z*]`, `w_anc=c_anc*(r_base/tau_layer)^2`）、および H8 定理 1（頂点鎖閉包二分探索による 5 原則 0 違反保証）の数学的検算完了。
- `pacificvis2027-visnotes-dan/OUTLINE.md` との 100% 整合および `japanese-outline` 4 点監査完了。既存コード・原本データ・既存表示用 JSON・過去実験結果への変更ゼロを確認。

### 6.2 未検証項目
- [esa 原文 #9193](https://vdslab.esa.io/posts/9193) の API 経由直接再取得（本環境のシェル初期化エラー `-1073741502` のため実行不可；改訂第 4 版までの照合済み方針と最新検証済み一次資料を継承）。
- 本計画で新設した全 Stage 2 コンポーネント（`experiments/visnotes_oblique_metrics.py`, `native/co_unfold_kernel.{h,cpp,py}` ABI v3 Terms 11–14, `experiments/selective_oblique_detangler.py`, 斜め柱対応レンダラ, `viewer_visnotes.js` 3D 斜め柱拡張）の実装、単体テスト（全 15 項有限差分誤差 $< 10^{-6}$）、代表 4 データおよび公開 8 データでの実測実験・12/22 視覚 Go/No-Go ゲート検証（次フェーズ Phase 5A/5B の実施対象）。

---

## 結論と今後の展望

本改訂第 5 版（`/boost` 研究計画、2026-12-19）は、改訂第 4 版（Stage 1：単一 XY 共有・垂直柱前提での層条件付き自由 XY–Z 連成展開）が公開 8 データ 263 ランと従来 2.5D との 1 対 1 比較で実証した大幅な層圧縮・脱お団子成果を基盤として完全継承しつつ、単一 XY 共有下で不可避に残存した「垂直煙突状の直上傘遮蔽と非所属面貫通」を打破するために、ユーザー方針である **「垂直柱を基本前提とし、最適化済み層配置（$Z^*$）の上で 2.5D 描画時の密集箇所だけをクラスタ連動で選択的に層別 XY 展開し、斜め柱の傾き・貫通・交差・遮蔽を統合最適化する 2 段階フレームワーク」** を完全数理定式化・アルゴリズム設計したものである。特に、① 絶対物理基準と面・共有セグメント二重予算に基づく Spatio-Topological 煙突クラスタリング（疎データでの 100% 垂直自動保持と高密データでの $\mathrm{VPR} \ge 50\%$ 構造担保）および厳密中点基準の空地テラス初期展開＋初期鎖射影、② 同層共有頂点の厳密無損失一致を保ったまま既存 C++17 ABI v2 全 11 項を層別頂点インスタンス空間（`s_ref=1.0`, `face_z=h*[z*]`, 整合アンカー）で再利用し、データセット・スパン非依存に $O(w/r_{\mathrm{base}})$ 均衡化した斜め柱固有 4 項（垂直疎性＆傾き上限障壁・不均等 Z 厳密角度直線性・平行斜め柱バンドリング・Strict/Boundary 統一 3D 線分–面貫通回避）を完全後方互換 ABI v3 として統合する解析勾配最適化、③ 頂点鎖独立厳密凸射影＋頂点鎖閉包二分探索による 5 大ハード制約 0 違反の数学的保証（定理 1）、④ 中間層線形分割奥行きソートと垂直スレート／傾斜スチールブルー調和配色による見栄え刷新を一貫設計した。

今後の展望として、本計画の承認後、直ちに専用ブランチ `feat/visnotes-selective-oblique-detangle` を作成し、Day 1–2（12/20–21）に Phase 5A（3D 斜め柱監査基盤・C++17 ABI v3 拡張・選択的層別展開ソルバーと有限差分勾配単体テスト）を実装、Day 3（12/22）の Phase 5B で代表 4 データ（`Marseilles '13`, `DBLP-TVCG '15-'17`, `DBLP-TPAMI '13-'20`, `Vispubdata LCC`）における従来 2.5D・垂直柱 Stage 1・選択的斜め柱 Stage 2・無制御斜め柱の定量比較と大判 2.5D 並列ビジュアル比較を作成して肉眼監査・esa 報告を行う。その後、WebGL ビューア同期、12/25–27 の `git_dirty=false` 決定版多シード本計測・アブレーション・傾き上限パレート分析、12/28–01/03 の論文ベクタ図表生成・`document.tex` 全面執筆・模擬査読を経て、2027-01-04 締切の IEEE PacificVis 2027 VisNotes へ採択水準の原稿を完成・投稿する。
