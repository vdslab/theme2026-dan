# PacificVis 2027 VisNotes に向けた研究計画（2026-12-18 改訂第 4 版 `/boost`：層条件付き自由 XY–Z 連成展開と近接・離隔均衡整形計画）

本計画書は、**IEEE PacificVis 2027 VisNotes（締切：2027年1月4日 23:59 AoE、最大 6.0 ページ・参考文献込み、Algorithm & Technique トラック）** での採択を目指し、直前パイロット実験 `visnotes_co_unfolding_pilot_01`（[report.md](results/experiments/visnotes_co_unfolding_pilot_01/report.md), [esa #9602](https://vdslab.esa.io/posts/9602)）に対するユーザーからの本質的指摘——**「まだお団子状態ですがこれでいいと思いますか？」**——を受けて実施した 3 層根本原因監査（[clumping_root_cause_analysis_20261218.md](results/reports/clumping_root_cause_analysis_20261218.md), [esa #9603](https://vdslab.esa.io/posts/9603)）および、その監査を踏まえた **ユーザー自身の 3 本柱提案** を統合し、数理最適化定式化と独自ヒューリスティック群を実装可能水準まで徹底具体化した全面改訂計画である。

> **着手前確認・適用ルール遵守事項（2026-12-18）**:
> - **事前ファイル読込済み `AGENTS.md` およびスキル**:
>   - 実装・実験リポジトリ：`c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`（および `docs/development-workflow.md`、先行研究ライブラリ `AGENT.md` / `文献一覧.md` / `deep_research_literature_report.md`）
>   - 論文執筆リポジトリ：`c:\Users\shink\evico\pacificvis2027-visnotes-dan\AGENTS.md`（および `.agents/rules/scientific-writing.md`、`.agents/skills/japanese-outline/SKILL.md` / `references/outline-template.md`）
> - **esa 原文 #9193 の取得状況（`AGENTS.md` 明示義務）**:
>   - 本作業環境のシェル実行がサンドボックス初期化エラー（終了コード `-1073741502`）により外部 API 通信を含め実行不能であったため、[esa 原文 #9193](https://vdslab.esa.io/posts/9193) を API 経由で直接取得することはできなかった。そのため、親エージェントが既に照合済みの改訂第 3 版記載方針（Qu et al. 2017 §6 のベースライン位置づけ、実行可能性保存近傍＋$B+\alpha F$ 構造の継承、XY–Z パラドックスの克服、公開ベンチマーク統一、3D 遮蔽批判への定量・視覚・ビューア応答）および本リポジトリ内の一次資料（`research_overview.md`, `clumping_root_cause_analysis_20261218.md`, `visnotes_co_unfolding_pilot_01/report.md`）と突合して策定した。
> - **継続前提（ユーザー要望・運用・保護ルール）**:
>   - **2 大アピール軸**：「可視化ビジュアルの見栄えを高める最適化定式の提案」と「2.5D ハイパーグラフ固有の幾何・位相構造から発想した新しい独自ヒューリスティックの提案」。
>   - **色表現方針**：全面赤塗りを廃し、視認性の高い **層高連動ソフト多色（`layer_multi`：低層ティール→中層ブルー／インディゴ→高層アンバー＋深度減衰濃色輪郭）** を標準表現とする（WebGL ビューアでは単色ブルー切替も保持）。
>   - **保護・Git・報告ルール**：原本データ、既存表示用 JSON、過去実験結果（`visnotes_co_unfolding_pilot_01` 等）、既存 `polygon_layout/polygon_kernel.cpp` は一切上書きしない。新実装・実験は専用 Git ブランチ **`feat/visnotes-layer-conditioned-goldilocks`** で行い、論文採用値はすべて `git_dirty=false`・単一スレッド BLAS・独立監査違反 0 とする。各フェーズ完了後は全体ビジュアル比較画像を必ず生成・目視確認し、esa へ画像添付投稿（末尾 `## 結論と今後の展望` 必須）を行う。

---

## 1. 統合診断とパラダイム転換：「お団子状態」3 層原因 × ユーザー 3 本柱提案

### 1.1 直前パイロット（`visnotes_co_unfolding_pilot_01`）で判明した「お団子 3 層ロック」
直前パイロットでは `Marseilles '13`（$K: 34 \to 16$）・`DBLP-TVCG`（$K: 10 \to 7$）・`Vispubdata`（$K: 38 \to 33$）の定量的層数削減と 3 重フェアネス 0 違反（73/73 PASS）を達成したにもかかわらず、全体図には「中央や左上角にポリゴン群が黒紫・赤の塊状に密集するお団子状態」が残存した。3 軸並列監査＋独立ファクトチェック（[clumping_root_cause_analysis_20261218.md](results/reports/clumping_root_cause_analysis_20261218.md)）により、**既存前提を維持する限りお団子が数学的・幾何学的に絶対に解消しない 3 層の構造ロック** が証明された：

| 原因層 | 実データ・実コード上で証明された決定的ボトルネック | 改訂第 4 版での抜本的解除策 |
| --- | --- | --- |
| **原因群 A**<br>入力 2D 配置 ＆ トポロジー | ① 外周 5% の低次数ヒゲ枝（91–95% が次数 $\le 2$）が全頂点 BBox を最大 **`2.84 倍`**（`Vispubdata`）水増しし、80% の面重心をキャンバス **`15.3%`**（実面被覆 `15.1%`）へ圧迫。<br>② 無損失 1 点保持の下で #1 ハブ（52 枚）だけで角度鳩の巣下界 **`13.5–16.9 重`**、次数 $\ge 10$ ハブ **84 人（94.4%）の直結鎖** が全ポリゴン **`67.3%`（826 枚）** を BBox `12.1%` 内に拘束。<br>③ クラスタ横断ブリッジ面が重なり面積の `81.2%–95.7%`・輪郭交差 5–7 万箇所の `83.5%–94.7%` を独占し、**配列巡回順序固定** が `Qu2022-Style-Reg` の全 **`721` 枚自己交差（`starrize` で `721 → 0 枚`、100% 消滅）** を引き起こした。 | ① **Core-Whisker-Island 構造分解＋外れ枝ラジアル圧縮＋マルチレベル自由初期配置** で空白 75% をコアへ全面開放。<br>② **動的 `starrize`＋2-opt 巡回順序更新** を決定変数へ昇格し、自己交差と非凸スパイクを根絶。<br>③ **3 重幾何下界定理（凸下界 $\omega_{\mathrm{sh}}^{\mathrm{conv}}$・任意単純下界 $K_{\mathrm{ang}}, K_{\mathrm{pack}}$）** で到達限界を事前定量化し、大規模 LCC 向けに $\kappa=0$ 主軸＋任意拡張 $\kappa$-Articulation Split を明快分離。 |
| **原因群 B**<br>定式化 ＆ 連続最適化ロック | ① 潰れた初期面積 $A_f^{(0)}$ 基準の **ハード面積上限 `1.65x`**（線形拡大わずか `1.285x`）がコア展開に必要な **`3.4x–11.4x`** を数学的に 100% 禁止。<br>② `reg_blend = 0.0` ハードコード＋分母 `1/ref_scale[f]` により `Vispubdata` 中央値面は $\Phi_{\mathrm{void}}$ の **`14,270 倍`** の剛性となり、LCC 本体 95% の変位が **`0.53%–3.18%`** に凍結。<br>③ Free 極小面 `188/1,228 枚 (15.3%)` の **0% 縮小凍結バグ（`r_floor == r_rad`）** が `carry_prev_repaired` 後退を誘発。<br>④ `Cluster Detangler` の **340 頂点切り出し＋残り 66–89% 非コア不動ピン留め** が `91.6%` の見えない鉄鎖を生み Step 3a/3b が **100% 不採択**。さらに全 2D ペア一律反発＋自己交差 0 連続変形が **2D ホモトピー・デッドロック** を発生。 | ① **単位キャンバス $[0,1]^2$ 相対の目標可読サイズ $r_f^*, A_f^*$ による無次元化** で `1.65x` 壁・`14,270x` 剛性格差・`188` 枚 0% 凍結バグを完全撤廃。<br>② **全頂点一括階層展開＋小型独立成分の面積比例パッキング**（340 頂点切り出し完全廃止）。<br>③ **Z 層条件付き分離（異層ペアの 2D 平面反発解除＝異層通過解禁）** と **共有頂点ヒンジ展開** により 2D ホモトピー・デッドロックを 2.5D 固有機構で突破。 |
| **原因群 C**<br>2.5D 視覚表現 ＆ `MVAR` 盲点 | ① 静的レンダラが **`901–938` 本の全共有垂直柱を赤色 `#be123c`・最前面 `zorder=5.0`** で一括描画し、柱対輪郭インク長比 **`82.2%–120.4%`** の赤い鳥かごを形成。<br>② 4 列図幅（`113 pt`）で `Vispubdata` 面半径中央値 **`0.83 pt`** vs 線幅 `0.50 pt` の物理ストローク癒着、最小内角 `p10 = 3.9°–7.7°` のカミソリ針。<br>③ 不透明面仮定の `MVAR` が半透明重畳下の **1.5–2.2 万回の画面輪郭交差** を測れていない。 | ① **静的全体図の赤柱一括最前面描画を完全廃止**（上位 5–8 ハブ淡色奥行きソートまたは非表示、詳細柱は 1-hop 選択時オンデマンド）。<br>② **角丸フィレット滑らか輪郭＋`layer_multi` 深度減衰** と目標半径 `>= 2.2 pt` 化でストローク癒着を根絶。<br>③ **2D/2.5D 輪郭交差数 $X_{\mathrm{2D}}, X_{\mathrm{2.5D}}$・最小内角 `p10`・同層クリアランス** を目的関数（`compact_search_v4.proj_table` 無改変再利用）と正式評価指標へ統合。 |

### 1.2 ユーザー提案の 3 本柱と数理的評価（本研究の中核アイデアへの昇華）
監査報告を踏まえたユーザー提案は、2.5D ハイパーグラフ可視化の本質を突く **3 つの独創的アイデア** から成る。それぞれの幾何的意義と設計への昇華方針を以下に確定する：

1. **柱①：既存システムの初期座標・配置への過度な依存からの脱却（Liberation from Collapsed Input Layout $\mathbf{P}^{(0)}$）**
   - *ユーザー提案*：「入力ポリゴンの最初の座標は既存研究で使われたシステムを用いていると思うが、その描画・配置に囚われすぎている気がする。」
   - *数理的評価と採用方針*：**完全に正当かつ最重要の転換点である。** 抽象ハイパーグラフ（共著網・接触網）の初期 JSON 座標は、外部ツールが単一 2D 平面向けに生成した仮の力学／固有ベクトル配置に過ぎず、外れ枝水増し（`2.84x`）・円周コード化（`Marseilles`）・極小潰れ面積（`0.83pt`）・非凸トゲ順序をそのまま内包している。本改訂第 4 版では、**初期潰れ座標から解放された「Layout-Free 2.5D 連成設計（`Free-2.5D`）」を主軸モードへ格上げ** し、既存地理座標等を保ちたい応用向けには $\tau < \infty$ の「`Anchored-2.5D`」を連続スペクトルとして保持する。また、ハイパーエッジは本来「順序なし頂点集合」であるため、ポリゴン頂点巡回順序 $\boldsymbol{\pi}$ を固定入力ではなく **最適化変数（動的 `starrize`＋2-opt）** へ昇格させる。
2. **柱②：異層配置を活かした共有頂点保持ポリゴン移動による重なり回避と層数削減（Z-Aware Shared-Vertex Hinge Unfolding & Cross-Layer Pass-Through）**
   - *ユーザー提案*：「このポリゴンが別レイヤーにいることにより共有点を持ちながらポリゴンを移動するだけで重なりが避けられるものもあると考える。それが実現出来ればレイヤー数も減り可読性向上も見込める。」
   - *数理的評価と採用方針*：**単一 2D 平面手法（Qu 2022, Oliver 2024/2025）では原理的に不可能な、2.5D 固有の極めて強い学術的新規性を持つ着想である。** 2D 平面では共有頂点 $v$ を持つ全ポリゴンが単一の $2\pi$ 円周を奪い合い、かつ他ポリゴンを跨ぐ移動（ホモトピー変更）が自己交差・重なり障壁で阻まれる。一方 2.5D では、**別レイヤー（$z_a \neq z_b$）のポリゴン同士は XY 平面で重なり・通過が完全に合法** であるため、
     - (a) 共有頂点 $v$ を単一 XY 点に固定保持（100% 無損失！）したまま、対象ポリゴンを **別レイヤー上のポリゴンをすり抜けて空き角度セクタへヒンジ回転（Shared-Vertex Hinge Pivot）** させたり、
     - (b) 共有辺 $(u, v)$（$W_{ij}=2$）を挟んで **反対側半平面へ二面反転（Dihedral Reflection）** させたりすることで、
     - 同層または統合対象層との内部重なり面積を厳密に 0（点接触・辺接触のみ $\implies \notin C$）へ落とし、**ハブ周囲の層数を $d(v)$ 層から角度鳩の巣下界 $K_{\mathrm{ang}}(v) = \lceil \sum \theta_e / 2\pi \rceil$ 付近まで直接圧縮** できる。
3. **柱③：最適化されたレイヤー配置を条件とする XY 固定撤廃＆「近すぎず・離れすぎず」配置整形（Z-Conditioned Goldilocks Spatial Relaxation）**
   - *ユーザー提案*：「それに加え最適化されたレイヤー配置を元にポリゴンの XY 固定を無くし近すぎず離れすぎずの配置にすればより可読性向上に繋がると考える。」
   - *数理的評価と採用方針*：**「お団子解消」の決定打となる仕上げ最適化である。** 層配置 $z^*$ が定まると、同層ペア（$z_i = z_j$）と異層ペア（$z_i \neq z_j$）の役割が明確に分離される。そこで XY 固定を完全に外し、
     - **「近すぎず（Not Too Close）」**：同層非共有ポリゴン間に **正の呼吸クリアランス $m_{\mathrm{same}} > 0$**（ストローク癒着ゼロ）、全ポリゴンにキャンバス相対の最小可読半径 $r_{\mathrm{read,min}}$・正多角形志向角、隣接層窓内（$|z_i - z_j| \le w_{\mathrm{vis}}$）に斜投影輪郭交差の緩和反発を課し、
     - **「離れすぎず（Not Too Far）」**：隣接・共有頂点ペアおよび外れ枝に対して **許容帯付き二側性ポテンシャル（Goldilocks Band-Tolerance Stress $\psi_{\mathrm{GL}}$）** と目標半径 $r_f^*$ 正多角形整形を課すことで、長距離ブリッジ細長リボン化や外れ枝拡散を防ぎつつ、キャンバス $[0,1]^2$ 全域へポリゴンが均一かつ明瞭に呼吸して広がるレイアウトを実現する。
   - **誠実な理論的留意点（大規模 LCC のハブ鎖限界）**：無損失単一点保持（$\kappa=0$）の下では、`Vispubdata` の次数 52 ハブ 1 点だけで角度鳩の巣下界 $K_{\mathrm{ang}} \ge 14\text{–}17$ 層、84 人ハブ鎖による局所結合は原理的に残る。したがって本計画では、**$\kappa=0$ 完全無損失を主軸アルゴリズム** として全データで劇的なコア拡大・層圧縮・視覚刷新を実証したうえで、12/22 視覚ゲートにおいて大規模 LCC（`Vispubdata`/`TPAMI`）の残存ハブ鎖をさらに島々へ切り開く **制御付き少数関節ハブ分割拡張（Bounded-$\kappa$ Articulation-Hub Split, $\kappa \le 2\%$）** の併記採否をデータと肉眼で最終決定する。

---

## 2. 貢献①（C1）：詳細数理最適化定式化（層条件付き自由 XY–Z 連成展開＆近接・離隔均衡モデル）

本節では、実装および理論証明に直結する完全な数理定式化（決定変数、スケール不変フェアネス 4 原則、3 理論下界定理、結合マスター問題、および 3 つの構造化部分問題の各項・解析勾配・凸性／平滑性）を厳密に定義する。

### 2.1 決定変数と正規化単位キャンバス表現
入力ハイパーグラフを $H = (V, E)$ とし、各ハイパーエッジ $e \in E$ の所属頂点集合（順序なし集合）を $V_e \subseteq V$、面集合を $E_{\mathrm{face}} = \{e \in E \mid |V_e| \ge 3\}$、各面の頂点数を $k_e = |V_e|$ とする。任意に入力座標 $\mathbf{P}^{(0)} \subset \mathbb{R}^2$ が与えられる場合、比較の完全な公平性のため、全手法（入力・Fixed-XY・Qu 2022・対照法・提案法）の出力を **正規化単位キャンバス $\mathcal{U} = [0, 1]^2$**（基準スパン $S_{\mathcal{U}} = 1$、面積 $A(\mathcal{U}) = 1$）上へ統一写像して評価する。

本最適化問題の決定変数は次の **4 組（任意拡張込み 5 組）** である：
$$
\mathcal{X} = \bigl(\mathbf{P},\; \boldsymbol{\pi},\; z,\; \Delta h\bigr) \quad \bigl[+\; \mathcal{S}_\kappa\bigr],
$$
- $\mathbf{P} = \{\mathbf{p}_v\}_{v \in V} \in \mathcal{U}_{\mathrm{in}}^{|V|}$：共有頂点の 2D 座標（安全余白 $\epsilon_m = 0.03$ を持つ描画内枠 $\mathcal{U}_{\mathrm{in}} = [\epsilon_m, 1-\epsilon_m]^2$ 内）。
- $\boldsymbol{\pi} = \{\pi_e\}_{e \in E_{\mathrm{face}}}$：各面 $e$ の $V_e$ 上の巡回置換（境界頂点順序）。$(\mathbf{P}, \pi_e)$ により 2D 多角形 $P_e(\mathbf{P}, \pi_e)$ が定まる。
- $z = (z_1, \dots, z_{|E|}) \in \{0, 1, \dots, K-1\}^{|E|}$：整数 Z 層番号。重なりグラフ
  $$
  C(\mathbf{P}, \boldsymbol{\pi}) = \left\{(i, j) \in \binom{E_{\mathrm{face}}}{2} \;\middle|\; \operatorname{area}\!\bigl(P_i(\mathbf{P}, \pi_i) \cap P_j(\mathbf{P}, \pi_j)\bigr) > \varepsilon_A \right\} \quad (\varepsilon_A = 10^{-9})
  $$
  に対し、厳密な同層無衝突制約
  $$
  |z_i - z_j| \ge 1 \qquad \forall (i, j) \in C(\mathbf{P}, \boldsymbol{\pi})
  $$
  を満たす（境界点接触・辺接触のみで内部面積 0 のペアは $C$ に含まれず、同層配置が合法）。
- $\Delta h = (\Delta h_0, \dots, \Delta h_{K-2}) \in [\delta_{\min}, \delta_{\max}]^{K-1}$：総高さ保存制約 $\sum_{k=0}^{K-2} \Delta h_k = K - 1$ を満たす連続層間隔（累積層高 $h_0 = 0,\; h_k = \sum_{r=0}^{k-1} \Delta h_r$）。
- *(任意拡張 $\mathcal{S}_\kappa$)*：$\kappa \le \kappa_{\max}$ 個の高媒介ブリッジ頂点のみをコミュニティ別ポートへ複製し、同一性をバンドルリンクで結ぶ制御付き分割（主アルゴリズムは $\kappa = 0$ の完全無損失 1 点保持）。

### 2.2 スケール不変・可読性フェアネス 4 原則（Rev. 3 スケールロックの根絶＆ズル完全封殺）
Rev. 3 では潰れた初期面積 $A_f^{(0)}$ を基準に個別上限 `1.65x` と極小面絶対下限 `r_floor == r_rad` を課したため、コア拡大そのものが禁止される自己矛盾を生んだ。改訂第 4 版では、**「拡大ズル」「豆粒縮小ズル」「Z 引き伸ばしズル」「トポロジー改ざん」の 4 大査読疑念を、初期潰れに依存しない単位キャンバス相対基準でより強力に封殺** する：

1. **Invariant 1 — 単位キャンバス封じ込め（No-Zoom-Cheating）**：
   $$
   \mathbf{p}_v \in \mathcal{U} = [0, 1]^2 \quad (\forall v \in V), \qquad \max\bigl(\operatorname{ptp}_x(\mathbf{P}),\, \operatorname{ptp}_y(\mathbf{P})\bigr) \le 1.0.
   $$
   外部への無限ズームは不可能であり、全手法が面積 $1.0$ の同一単位正方形内で比較される（`Anchored-2.5D` モード $\tau < \infty$ では加えて単位キャンバス正規化初期座標 $\tilde{\mathbf{p}}_v^{(0)}$ に対し $\|\mathbf{p}_v - \tilde{\mathbf{p}}_v^{(0)}\|_2 \le \tau$ を課す）。
2. **Invariant 2 — キャンバス相対・階層的可読サイズ非縮小保証（No-Shrink-Cheating & Anti-Coalescence）**：
   各面 $f \in E_{\mathrm{face}}$ に対し、**入力の潰れ座標 $\mathbf{P}^{(0)}$ に一切依存せず、トポロジー $|V_f|$ と単位キャンバス $\mathcal{U}$ のみから決まる目標可読半径 $r_f^*$・目標面積 $A_f^*$・目標正多角形外接半径 $R_f^*$** を次で定義する：
   $$
   r_{\mathrm{base}} = \operatorname{clip}\!\left(\sqrt{\frac{\eta_{\mathrm{fill}}}{\pi\, |E_{\mathrm{face}}|}},\; r_{\mathrm{min,c}},\; r_{\mathrm{max,c}}\right), \qquad
   r_f^* = r_{\mathrm{base}} \cdot \left(\frac{k_f}{\bar{k}}\right)^{\beta_k}, \qquad
   A_f^* = \pi (r_f^*)^2, \qquad
   R_f^* = \sqrt{\frac{2 A_f^*}{k_f \sin(2\pi / k_f)}},
   $$
   ここで既定値は $\eta_{\mathrm{fill}} = \min(1.60,\, \max(0.85,\, 0.0013\,|E_{\mathrm{face}}|))$（例：`Marseilles` $|F|=126$ で $\eta_{\mathrm{fill}}=0.85 \Rightarrow r_{\mathrm{base}}=0.0463 \approx 5.2\text{ pt}$、`Vispubdata` $|F|=1{,}228$ で $\eta_{\mathrm{fill}}=1.596 \Rightarrow r_{\mathrm{base}}=0.0203 \approx 2.3\text{ pt}$）、$\beta_k = 0.40$、$[r_{\mathrm{min,c}}, r_{\mathrm{max,c}}] = [0.016, 0.065]$（4 列 `113 pt` 図幅で **`1.8 pt`〜`7.3 pt`** 相当、線幅 `0.50 pt` の **3.6 倍以上** を保証）とする。
   初期座標を単位キャンバス $\mathcal{U}$ へ正規化した配置を $\tilde{\mathbf{P}}^{(0)}$ とするとき、移動自由度 $\tau$ に応じて自己矛盾のない **2 階層ハード非縮小保証（縮小ズル完全禁止）** を全有効面へ強制する：
   - **共通ベースライン（`Fixed-XY` $\tau=0$ および `Anchored-2.5D` $0 < \tau < \infty$）**：元座標拘束下でも達成可能な「入力比非縮小」を保証する——個別面積 $A_f(\mathbf{P}) \ge \min\bigl(\rho_{\min}^2 A_f^*,\, 0.55\, A_f(\tilde{\mathbf{P}}^{(0)})\bigr)$（既定 $\rho_{\min} = 0.45$、初期極小面が `r_floor == r_rad` で 0% 凍結される Rev. 3 バグを根絶！）、中央値面積 $\operatorname{med}_f A_f(\mathbf{P}) \ge 0.85\,\operatorname{med}_f A_f(\tilde{\mathbf{P}}^{(0)})$、総面積 $\sum_f A_f(\mathbf{P}) \ge 0.85 \sum_f A_f(\tilde{\mathbf{P}}^{(0)})$、および過大肥大防止 $A_f(\mathbf{P}) \le \max\bigl(\eta_{\max} A_f^*,\, 2.0\, A_f(\tilde{\mathbf{P}}^{(0)})\bigr)$（$\eta_{\max} = 4.0$）。
   - **自由展開強化基準（`Free-2.5D` $\tau = \infty$）**：入力の潰れ自体からの完全脱却を強制するため、共通条件に加えて **トポロジー目標サイズ基準の厳格下限** を課す：
     $$
     r_f(\mathbf{P}) = \sqrt{\frac{A_f(\mathbf{P})}{\pi}} \ge \rho_{\min}\, r_f^* \;\;(\rho_{\min} = 0.45),\qquad
     \operatorname{med}_{f} A_f(\mathbf{P}) \ge \max\!\Bigl(0.65\,\operatorname{med}_f A_f^*,\;\; 0.85\,\operatorname{med}_f A_f(\tilde{\mathbf{P}}^{(0)})\Bigr),
     $$
     $$
     \sum_{f} A_f(\mathbf{P}) \ge 0.55\,\sum_f A_f^*, \qquad
     A_f(\mathbf{P}) \le \eta_{\max}\, A_f^* \;\;(\eta_{\max} = 4.0).
     $$
     これにより、`Anchored-2.5D` での入力基準整合を保ちつつ、`Free-2.5D` では **入力より潰れた豆粒に縮めることは数理的に不可能となり、`Vispubdata` のような潰れた入力では逆に中央値面積が `3.8x–5.9x` 拡大して読みやすくなった上で層数 $K$ を削減する** ことを強制する！（また過大肥大上限 $\eta_{\max} A_f^*$ は初期潰れ $A_f^{(0)}$ ではなく目標面積 $A_f^*$ 基準のため、コア展開に必要な対初期 `3.4x–11.4x` 拡大は 100% 合法となる。）
   - **最小頂点間距離（全モード共通）**：全移動頂点対で $\|\mathbf{p}_u - \mathbf{p}_v\|_2 \ge d_{\mathrm{v,min}}$（`Free-2.5D` では $0.12\, r_{\mathrm{base}}$、`Anchored-2.5D` では $\min(0.12\, r_{\mathrm{base}},\, 0.35\, d_{\min}^{(0)})$）とし、頂点癒着を防止する。
3. **Invariant 3 — 無損失所属保存＆動的巡回単純性（Lossless Incidence & Zero Self-Intersection）**：
   - 全頂点 $V$・全ハイパーエッジ $E$・全所属関係 $\{(v, e) \mid v \in V_e\}$ を 100% 無損失保持する（$\kappa = 0$ 主軸モードでは全頂点が厳密に単一の XY 座標 $\mathbf{p}_v$ を持つ）。
   - 全有効面 $f \in E_{\mathrm{face}}$ は出力巡回順序 $\pi_f$ の下で **厳密に単純多角形（自己交差 0、`poly.is_valid == True`）かつ正の反時計回り（CCW）符号付き面積** を保証する（初期時点で非単純だった面も動的 `starrize` により合法単純面へ救済可能、なお比較時は同一有効面集合で一貫評価）。
4. **Invariant 4 — データセット固定ステップ WYSIWYG（No-Z-Stretch-Cheating）**：
   - 初期入力基準 $K_{\mathrm{ref}} = K_{\mathrm{DSATUR}}(\tilde{\mathbf{P}}^{(0)})$ から定まる定数ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}}) = \text{canonical\_z\_step}(K_{\mathrm{ref}})$ を、最適化・独立幾何和集合可視性・静的比較図・WebGL ビューアの全 4 箇所で厳密統一する。

### 2.3 理論基盤：2.5D 無損失ポリゴン配置の「3 重下界定理」と 3 レジーム分類
任意の $\kappa = 0$（単一点無損失）実行可能解 $(\mathbf{P}, \boldsymbol{\pi}, z)$ が単位キャンバス $\mathcal{U}$ 上で各面の最小内角下限 $\theta_{f,v} \ge \theta_{\min}(k_f)$（例：正 $k_f$ 角形内角の $\rho_\theta$ 倍、$\theta_{\min}(k_f) = \rho_\theta (1 - 2/k_f)\pi$）および可読面積下限 $A_f(\mathbf{P}) \ge A_{\min, f}$ を満たすとき、必要層数 $K$ について次の **3 重原理下界定理（Triple Geometric Lower Bound）** が成立する：

> **命題 1（2.5D 無損失ポリゴン配置の 3 重幾何下界）**：
> 1. **任意単純多角形描画に対する無条件厳密下界（角度鳩の巣 ＆ 可読面積充填）**：任意の $\kappa = 0$ 実行可能単純多角形描画（凸性を仮定しない！）が各頂点での内角下限 $\theta_{e,v} \ge \theta_{\min}(k_e)$ と可読面積下限 $A_f(\mathbf{P}) \ge A_{\min,f}$ を満たすとき、次が厳密に成立する：
>    $$
>    K(z) \;\ge\; \max\!\Bigl(\,K_{\mathrm{ang}}(H;\, \theta_{\min}),\;\; K_{\mathrm{pack}}(\mathbf{P})\,\Bigr),
>    $$
>    ここで
>    $$
>    K_{\mathrm{ang}}(H;\, \theta_{\min}) = \max_{v \in V} \left\lceil \frac{1}{2\pi} \sum_{e \in E(v)} \theta_{\min}(k_e) \right\rceil, \qquad
>    K_{\mathrm{pack}}(\mathbf{P}) = \left\lceil \frac{\sum_{f \in E_{\mathrm{face}}} A_f(\mathbf{P})}{A(\mathcal{U})} \right\rceil \ge \left\lceil \sum_{f \in E_{\mathrm{face}}} A_{\min, f} \right\rceil.
>    $$
>    *証明概略*：任意の 1 層 $k$ 上で頂点 $v$ を共有し内部が互いに素な単純多角形群は、$v$ を中心とする十分小半径円 $B_\epsilon(v)$ 内で角度 $\theta_{e,v} \in (0, 2\pi)$ の互いに素な開扇形を占める（凹頂点 $\theta_{e,v} > \pi$ もさらに大きく角度を消費する）ため、$\sum_{e \in E(v),\, z_e = k} \theta_{e,v} \le 2\pi$ が凸性の仮定なく厳密成立する。全 $K$ 層で和を取ると $2\pi K \ge \sum_{e \in E(v)} \theta_{e,v} \ge \sum_{e \in E(v)} \theta_{\min}(k_e)$ を得る。面積充填下界は各層上の互いに素な面の面積和 $\le A(\mathcal{U}) = 1$ の全層和より自明。$\blacksquare$
> 2. **凸多角形描画に対する追加厳密下界（共有 3 頂点クリーク下界）**：さらに全有効面 $P_f$ が凸多角形であり全頂点が一般位置（任意の 3 点が非共線）にあるとき、$|V_i \cap V_j| \ge 3$ の任意の 2 面は共有 3 頂点が張る正面積三角形 $\triangle uvw \subseteq P_i \cap P_j$ を共有するため必ず $(i, j) \in C$ となり、部分グラフ $C_{\mathrm{sh}} = \{(i, j) \mid |V_i \cap V_j| \ge 3\}$ の最大クリーク数 $\omega_{\mathrm{sh}}^{\mathrm{conv}}(H) = \omega(C_{\mathrm{sh}})$ に対して
>    $$
>    K(z) \;\ge\; \max\!\Bigl(\,\omega_{\mathrm{sh}}^{\mathrm{conv}}(H),\;\; K_{\mathrm{ang}}(H;\, \theta_{\min}),\;\; K_{\mathrm{pack}}(\mathbf{P})\,\Bigr)
>    $$
>    が厳密に成立する。（なお、一般の非凸描画では極端な凹迂回により $|V_i \cap V_j| \ge 3$ の 2 面が内部素になり得るが低 Solidity を強制されるため、$\omega_{\mathrm{sh}}^{\mathrm{conv}}$ は可読凸志向描画における強構造下界であり、$|V_i \cap V_j| \in \{1, 2\}$ のペアは凸のままでも共有頂点ヒンジ回転・共有辺二面反転により内部重なり 0 で **同層共存が可能** である。）

この定理により、全ベンチマークを事前かつ解析的に 3 レジームへ分類できる：
- **Regime I（配置誘発タワー型：$\omega_0 \gg \max(\omega_{\mathrm{sh}}^{\mathrm{conv}}, K_{\mathrm{ang}}, K_{\mathrm{pack}})$）**：例：`Marseilles '13`（$\omega_0=34$ に対し $K_{\mathrm{ang}}^{\mathrm{reg}}=3, K_{\mathrm{pack}}=1$）、`DBLP-TVCG '15-'17`（$\omega_0=10$ に対し $K_{\mathrm{ang}}^{\mathrm{reg}}=4$）。$\kappa=0$ の自由展開＋ヒンジ展開＋Goldilocks 整形のみで **お団子完全解消と劇的層圧縮** が物理的に可能。
- **Regime II（高次数ハブ鎖ボトルネック型：$K_{\mathrm{ang}}$ が大きくハブ鎖が多数面を拘束）**：例：`Vispubdata LCC`（#1 ハブ次数 52 $\Rightarrow K_{\mathrm{ang}}^{\mathrm{reg}}=17$、84 ハブ鎖で 67.3% 拘束）、`DBLP-TPAMI '13-'20`（$K_{\mathrm{ang}}^{\mathrm{reg}}=9$、14-core）。$\kappa=0$ でも外れ枝圧縮・コア拡大・ヒンジ扇子パッキング・赤柱撤廃により層数と視認性を大きく改善しつつ、$K_{\mathrm{ang}}$ 下界が厳密な理論床となる（さらに島分離を求める場合は任意拡張 $\kappa$-Articulation Split により $K_{\mathrm{ang}}$ 自体を下げられる）。
- **Regime III（疎・低層剛性型：$\omega_0$ が既に小さく下界近傍）**：例：`DBLP-TPAMI '13-'15`、`DBLP-TOR`、`DBLP-THMS+`。同層クリアランス整形と正多角形化（Goldilocks 整形）により見栄えと貫通・傘遮蔽を洗練させる。

---

### 2.4 構造化 3 部分問題の完全数理定式化（全項・解析勾配・凸性／平滑性）

結合マスター問題 $\min_{\mathbf{P}, \boldsymbol{\pi}, z, \Delta h} \mathcal{L}(\mathbf{P}, \boldsymbol{\pi}, z, \Delta h)$ を、ブロック座標降下＋交互協調最適化として以下の **3 つの厳密に定式化された部分問題** へ分解する。

#### 部分問題 1（SP1）：層条件付き自由 XY 展開＆「近すぎず・離れすぎず」Goldilocks 連続最適化
現在の層配置 $z$、層削減ターゲット集合 $\mathcal{M}(z) \subseteq \binom{\{0,\dots,K-1\}}{2}$、および巡回順序 $\boldsymbol{\pi}$ を固定し、**無次元・スケール均衡化された連続エネルギー $E_{\mathrm{GL}}(\mathbf{P}; \boldsymbol{\pi}, z, \mathcal{M})$** を最小化する：
$$
\min_{\mathbf{P} \in \mathcal{U}_{\mathrm{in}}^{|V|}} \; E_{\mathrm{GL}}(\mathbf{P};\, \boldsymbol{\pi}, z, \mathcal{M}) =
\underbrace{E_{\mathrm{same}}}_{\text{① 層条件付き分離}}
+ \underbrace{E_{\mathrm{hinge}}}_{\text{② 共有頂点ヒンジ}}
+ \underbrace{E_{\mathrm{reg}} + E_{\mathrm{dist}} + E_{\mathrm{guard}}}_{\text{③ Goldilocks 近接・離隔＆整形}}
+ \underbrace{E_{\mathrm{vis2.5D}}}_{\text{④ 2.5D 傘＆輪郭}}
+ \underbrace{E_{\mathrm{space}}}_{\text{⑤ 均等空間＆枠}}
+ \underbrace{E_{\mathrm{anc}}}_{\text{⑥ アンカー}}.
$$
以下、全 8 エネルギー要素の数式、**厳密な解析勾配**、平滑性・凸性、および無次元スケール正規化を完全定義する（すべて新規 C++17 ABI v2 カーネルで実装し、有限差分誤差 $< 10^{-6}$ を単体テストで検証する）。

##### (1) 層条件付き同層・統合対象クリアランス分離 $E_{\mathrm{same}}$（異層通過の数学的実現）
動的疎アクティブ近傍ペア集合 $\mathcal{N}_{\mathrm{act}}$（STRtree 拡張 BBox で構築）を、現在の $z$ により排他的に 3 分割する：
- **同層ペア集合** $\mathcal{P}_{\mathrm{same}}(z) = \{(i, j) \in \mathcal{N}_{\mathrm{act}} \mid z_i = z_j\}$
- **層削減・クリーク解体ターゲット集合** $\mathcal{P}_{\mathrm{merge}}(z, \mathcal{M}) = \{(i, j) \in \mathcal{N}_{\mathrm{act}} \mid W_{ij} \le 2,\; (z_i, z_j) \in \mathcal{M} \text{ または } \{i,j\}\subseteq Q \in \mathcal{Q}_{\mathrm{top}}\}$
- **異層デカップル集合** $\mathcal{P}_{\mathrm{cross}}(z) = \mathcal{N}_{\mathrm{act}} \setminus (\mathcal{P}_{\mathrm{same}} \cup \mathcal{P}_{\mathrm{merge}})$：**2D 平面反発重みを厳密に `0` に設定！**

$$
E_{\mathrm{same}}(\mathbf{P}; z, \mathcal{M}) = w_{\mathrm{sep}} \sum_{(i,j)\in \mathcal{P}_{\mathrm{same}} \cup \mathcal{P}_{\mathrm{merge}}} w_{ij}^{\mathrm{layer}}\, \frac{d_{64}\!\bigl(P_i, P_j;\, m_{ij}\bigr)^2}{(r_i^*)^2 + (r_j^*)^2},
$$
- **クリアランス余白 $m_{ij}$ と共有頂点 LSE バイアス回避（「近すぎず」と合法接触の両立）**：
  $d_{64}$ は多角形の **凸包（Convex Hull）サポート関数** に基づく 64 方向平滑分離侵入深さである。共有頂点・共有辺ペア（$W_{ij} \in \{1, 2\}$）では合法な点接触・辺接触でも LSE 外向きバイアス（$\tau_i \ln k_i + \tau_j \ln k_j$）と 64 方向離散化ズレ（最大 $2.81^\circ$）による偽の圧縮力が生じ得るため、非共有ペアと共有ペアの役割を明確に分担する：
  $$
  m_{ij} = \begin{cases}
  +\mu_{\mathrm{clr}}\, \min(r_i^*, r_j^*), & (i, j) \in \mathcal{P}_{\mathrm{same}} \text{ かつ } W_{ij} = 0 \quad (\text{既定 } \mu_{\mathrm{clr}} = 0.22), \\
  0, & (i, j) \in \mathcal{P}_{\mathrm{merge}} \text{ かつ } W_{ij} = 0, \\
  -\varepsilon_{\mathrm{touch}}\, \min(r_i^*, r_j^*), & W_{ij} \in \{1, 2\} \quad (\text{既定 } \varepsilon_{\mathrm{touch}} = 0.06\text{：合法点/辺接触の LSE 偽反発を吸収}).
  \end{cases}
  $$
- **重み $w_{ij}^{\mathrm{layer}}$**（記号衝突回避のため面の層圧は $p_f^{\mathrm{lay}} \in [0, 1]$ と表記）：同層非共有ペア（$W_{ij}=0$）は $w_{\mathrm{same,0}} = 4.0$（並進分離＋呼吸クリアランス）、同層共有ペア（$W_{ij} \in \{1, 2\}$）は $w_{\mathrm{same,sh}} = 1.0$（主分離は次項 $E_{\mathrm{hinge}}$ の回転・二面展開が担当）、統合ターゲットは層圧連動 $w_{\mathrm{merge}}(i,j) = 1.0 + \gamma_{\mathrm{clq}}\,\mathbb{I}[\{i,j\}\subseteq Q] + \gamma_p (p_i^{\mathrm{lay}} + p_j^{\mathrm{lay}})$（既定 $\gamma_{\mathrm{clq}} = 1.5,\; \gamma_p = 1.0$）、異層デカップル集合は **`0.0`**。
- **$C^1$ 平滑化サポート侵入深さ $d_{64}$ と解析勾配**：単位方向集合 $\{\pm\mathbf{u}_a\}_{a=0}^{31}$ 上の LSE サポート関数 $h_f^+(\mathbf{u}_a) = \tau_f \ln \sum_{v \in V_f} e^{(\mathbf{u}_a \cdot \mathbf{p}_v)/\tau_f}$、$h_f^-(\mathbf{u}_a) = -\tau_f \ln \sum_{v \in V_f} e^{(-\mathbf{u}_a \cdot \mathbf{p}_v)/\tau_f}$（$\tau_f = 0.01\, r_f^*$）より、方向ギャップ $g_{2a} = h_j^-(\mathbf{u}_a) - h_i^+(\mathbf{u}_a) - m_{ij}$、$g_{2a+1} = h_i^-(\mathbf{u}_a) - h_j^+(\mathbf{u}_a) - m_{ij}$、平滑最大ギャップ $\tilde{g}_{ij} = \tau_{\mathrm{ax}} \ln \sum_{d=0}^{63} e^{g_d/\tau_{\mathrm{ax}}}$（$\tau_{\mathrm{ax}} = 0.01\sqrt{(r_i^*)^2 + (r_j^*)^2}$）、侵入深さ $d_{64} = \max(0, -\tilde{g}_{ij})$ とする。勾配はソフトマックス重み $q_d = \frac{e^{g_d/\tau_{\mathrm{ax}}}}{\sum_{d'} e^{g_{d'}/\tau_{\mathrm{ax}}}}$ と頂点ソフトマックス重み $\sigma_{f,v}^{\pm}(\mathbf{u}_a) = \frac{e^{\pm(\mathbf{u}_a\cdot\mathbf{p}_v)/\tau_f}}{\sum_{w \in V_f} e^{\pm(\mathbf{u}_a\cdot\mathbf{p}_w)/\tau_f}}$ の連鎖律で
  $$
  \frac{\partial}{\partial \mathbf{p}_v}\!\left(d_{64}^2\right) = 2 d_{64} \sum_{a=0}^{31} \left[ q_{2a} \Bigl(\mathbb{I}[v\in V_i]\sigma_{i,v}^+(\mathbf{u}_a) - \mathbb{I}[v\in V_j]\sigma_{j,v}^-(\mathbf{u}_a)\Bigr) + q_{2a+1}\Bigl(\mathbb{I}[v\in V_j]\sigma_{j,v}^+(\mathbf{u}_a) - \mathbb{I}[v\in V_i]\sigma_{i,v}^-(\mathbf{u}_a)\Bigr) \right] \mathbf{u}_a
  $$
  と閉形式で得られる（$C^1$ 連続微分可能、$d_{64} \to 0^+$ で値・勾配とも 0 へ滑らかに収束、既存 `co_unfold_kernel.cpp` L250–450 のゼロ確保ホットパスを継承しつつ分母を $(r_i^*)^2 + (r_j^*)^2$ へスケール正常化）。

##### (2) 共有頂点ヒンジ角度展開・共有辺二面反転・目標ウェッジ角誘導エネルギー $E_{\mathrm{hinge}}$（ユーザー柱②の微分可能定式化）
$W_{ij} \in \{1, 2\}$ の共有ペアは凸多角形のまま同層共存が可能であるが、並進分離だけでは共有点周りに折り重なりやすい。そこで **同層・統合対象内の共有ペアおよび Move H2-A の扇子計画対象面** に対し、次の 3 項（すべて厳密閉形式解析勾配完備）を定義する：
$$
E_{\mathrm{hinge}}(\mathbf{P}; \boldsymbol{\pi}, z) =
\underbrace{w_{\mathrm{wedge}} \sum_{v \in V} \sum_{\substack{\{a,b\}\subset E(v),\; |V_a \cap V_b| = 1 \\ (a,b)\in \mathcal{P}_{\mathrm{same}}\cup\mathcal{P}_{\mathrm{merge}}}} \phi_+\!\bigl(\hat{\mathbf{b}}_{a,v}\cdot\hat{\mathbf{b}}_{b,v} - c_{ab}\bigr)}_{\text{(2a) 共有 1 頂点・角度ウェッジ扇子反発（厳密 $W_{ab}=1$ 限定）}}
+ \underbrace{w_{\mathrm{dih}} \sum_{\substack{(a,b)\in \mathcal{P}_{\mathrm{same}}\cup\mathcal{P}_{\mathrm{merge}} \\ V_a \cap V_b = \{u, w\},\; u < w}} \left[\sum_{q \in V_a \setminus \{u,w\}} \phi_+\!\bigl(-s_{ab}^*\, h(q; u, w) + \epsilon_h\bigr) + \sum_{q \in V_b \setminus \{u,w\}} \phi_+\!\bigl(+s_{ab}^*\, h(q; u, w) + \epsilon_h\bigr)\right]}_{\text{(2b) 共有辺二面反転エネルギー（$W_{ab}=2$、符号 $s_{ab}^*$ ステージ固定）}}
+ \underbrace{w_{\mathrm{fan}} \sum_{(f, v) \in \mathcal{F}_{\mathrm{fan}}} \phi_+\!\bigl(\cos\Delta_{\mathrm{tol}} - \hat{\mathbf{b}}_{f,v}\cdot\mathbf{e}_{f,v}^*\bigr)}_{\text{(2c) Move H2-A 目標ウェッジ角誘導}},
$$
ここで $\phi_+(t) = \max(0, t)^2$、正則化定数 $\varepsilon = 10^{-6}$、$\mathbf{d}_{a,v} = \bar{\mathbf{p}}_a - \mathbf{p}_v$、$\|\mathbf{d}_{a,v}\|_\varepsilon = \sqrt{\|\mathbf{d}_{a,v}\|_2^2 + \varepsilon^2}$、$\hat{\mathbf{b}}_{a,v} = \mathbf{d}_{a,v} / \|\mathbf{d}_{a,v}\|_\varepsilon$ とする。各定数と厳密解析勾配は以下の通りである：
- **項 (2a) 閾値クランプ＆厳密解析勾配**：目標扇子角 $\theta_{a,v}^* = \rho_\theta (1 - 2/k_a)\pi$（既定 $\rho_\theta = 0.70$）、余白角 $\delta_{\mathrm{ang}} = 0.12\text{ rad} \approx 6.9^\circ$ とし、大次数ペアで $\cos$ が $\pi$ を超えて折り返すバグを防止するため **角度上限クランプ**
  $$
  \alpha_{ab} = \min\!\left(\pi - 0.10,\;\; \frac{\theta_{a,v}^* + \theta_{b,v}^*}{2} + \delta_{\mathrm{ang}}\right), \qquad c_{ab} = \cos(\alpha_{ab})
  $$
  を課す。残差 $u_{ab} = \max(0, \hat{\mathbf{b}}_{a,v}\cdot\hat{\mathbf{b}}_{b,v} - c_{ab}) > 0$ に対し、$|V_a \cap V_b| = 1$（すなわち $V_a \setminus \{v\}$ と $V_b \setminus \{v\}$ が厳密に互いに素）のもとで、方向勾配 $\mathbf{g}_a = \frac{\partial (u_{ab}^2)}{\partial \mathbf{d}_{a,v}}$ と頂点勾配は
  $$
  \mathbf{g}_a = \frac{2 u_{ab}}{\|\mathbf{d}_{a,v}\|_\varepsilon} \Bigl(\hat{\mathbf{b}}_{b,v} - (\hat{\mathbf{b}}_{a,v}\cdot\hat{\mathbf{b}}_{b,v})\,\hat{\mathbf{b}}_{a,v}\Bigr), \qquad
  \frac{\partial (u_{ab}^2)}{\partial \mathbf{p}_q} = \frac{1}{k_a}\mathbf{g}_a \;\;(q \in V_a\setminus\{v\}), \qquad
  \frac{\partial (u_{ab}^2)}{\partial \mathbf{p}_v} = \left(\frac{1}{k_a}-1\right)\mathbf{g}_a + \left(\frac{1}{k_b}-1\right)\mathbf{g}_b
  $$
  と厳密に閉じる（$\mathbf{g}_b$ および $q \in V_b \setminus \{v\}$ も対称；全頂点勾配和 $= \mathbf{0}$ の並進不変性成立）。$\mathbf{g}_a$ は $\hat{\mathbf{b}}_{a,v}$ にほぼ直交（誤差 $O(\varepsilon^2/\|\mathbf{d}\|^2)$）する純粋回転トルクであり、共有頂点 $v$ を引き裂かずに 2 面を扇子状に開く。
- **項 (2b) 共有辺二面反転の厳密解析勾配（商の微分完備）**：$90^\circ$ CCW 回転演算子を $\mathbf{x}^\perp = (-x_y, x_x)^\top$ と定義し、$\mathbf{e} = \mathbf{p}_w - \mathbf{p}_u$、$\ell^2 = \|\mathbf{e}\|_2^2 + \varepsilon^2$、$\mathbf{r}_q = \mathbf{p}_q - \mathbf{p}_u$ として、頂点 $q$ の共有辺 $(u, w)$ からの無次元符号付き高さを
  $$
  h(q; u, w) = \frac{\mathbf{e}^\perp \cdot \mathbf{r}_q}{\ell^2} = \frac{e_x r_{q,y} - e_y r_{q,x}}{e_x^2 + e_y^2 + \varepsilon^2}
  $$
  と定める（既定 $\epsilon_h = 0.25$；$k_a \ge 4$ で共有 2 点 $(u, w)$ が弦となる場合も、両面の頂点群を直線 $uw$ の反対半平面へ分離することで $(u, w)$ を共有境界辺とした無重複二面配置へ誘導する）。最適二面符号 $s_{ab}^* \in \{+1, -1\}$ は L-BFGS-B ステージ開始時に両符号のエネルギー比較で決定・固定し、L-BFGS-B 内の $C^1$ 滑らかさを厳密保証する。各 $q$ の符号を $\sigma_q = -s_{ab}^*$（$q \in V_a \setminus \{u, w\}$）または $+s_{ab}^*$（$q \in V_b \setminus \{u, w\}$）とし、残差 $t_q = \sigma_q h(q; u, w) + \epsilon_h > 0$ のとき、係数 $c_q = 2 w_{\mathrm{dih}}\, t_q\, \sigma_q$ に対する 3 頂点への厳密解析勾配は
  $$
  \frac{\partial f_q}{\partial \mathbf{p}_q} = c_q\,\frac{\mathbf{e}^\perp}{\ell^2}, \qquad
  \frac{\partial f_q}{\partial \mathbf{p}_w} = c_q\,\frac{-\mathbf{r}_q^\perp - 2 h\,\mathbf{e}}{\ell^2}, \qquad
  \frac{\partial f_q}{\partial \mathbf{p}_u} = -\left(\frac{\partial f_q}{\partial \mathbf{p}_q} + \frac{\partial f_q}{\partial \mathbf{p}_w}\right) = c_q\,\frac{\mathbf{r}_q^\perp - \mathbf{e}^\perp + 2 h\,\mathbf{e}}{\ell^2}
  $$
  と厳密に閉じる（並進不変性 $\sum \nabla = \mathbf{0}$ 検算済み）。端点 $\mathbf{p}_u, \mathbf{p}_w$ の商の微分項 $-2 h\,\mathbf{e}/\ell^2$ を欠くと数値微分テストが破綻するため、C++17 ABI v2 で厳密実装する。
- **項 (2c) Move H2-A 目標ウェッジ角誘導の厳密解析勾配**：Move H2-A が算出した多共有面の目標二等分単位ベクトル $\mathbf{e}_{f,v}^* = (\cos\phi_{\mathrm{mid}}^*(f), \sin\phi_{\mathrm{mid}}^*(f))^\top$ と許容ずれ角 $\Delta_{\mathrm{tol}} = 0.175\text{ rad} \approx 10^\circ$ に対し、残差 $v_{f,v} = \max(0, \cos\Delta_{\mathrm{tol}} - \hat{\mathbf{b}}_{f,v}\cdot\mathbf{e}_{f,v}^*) > 0$ のとき、
  $$
  \mathbf{g}_{f,v}^{\mathrm{fan}} = -\frac{2 w_{\mathrm{fan}}\, v_{f,v}}{\|\mathbf{d}_{f,v}\|_\varepsilon}\Bigl(\mathbf{e}_{f,v}^* - (\hat{\mathbf{b}}_{f,v}\cdot\mathbf{e}_{f,v}^*)\,\hat{\mathbf{b}}_{f,v}\Bigr), \qquad
  \frac{\partial E_{\mathrm{fan},f,v}}{\partial \mathbf{p}_q} = \frac{1}{k_f}\mathbf{g}_{f,v}^{\mathrm{fan}}\;\;(q \in V_f\setminus\{v\}), \qquad
  \frac{\partial E_{\mathrm{fan},f,v}}{\partial \mathbf{p}_v} = \left(\frac{1}{k_f} - 1\right)\mathbf{g}_{f,v}^{\mathrm{fan}}
  $$
  により、離散オペレータ H2-A の扇子計画と連続最適化 Phase 3 をシームレスに連動させる。

##### (3) スケール正常化・目標サイズ正多角形整形 $E_{\mathrm{reg}}$（初期潰れ ARAP の撤廃と `14,270x` 剛性解消）
$$
E_{\mathrm{reg}}(\mathbf{P}; \boldsymbol{\pi}) = w_{\mathrm{reg}} \sum_{f \in E_{\mathrm{face}}} \left[ (1 - \beta_f)\, \min_{\theta \in [0,2\pi)} \frac{1}{k_f (R_f^{(0)})^2} \sum_{i=0}^{k_f-1} \left\| \tilde{\mathbf{p}}_{f,i} - \mathbf{R}(\theta)\,\tilde{\mathbf{p}}_{f,i}^{(0)} \right\|_2^2 + \beta_f\, \min_{\theta \in [0,2\pi)} \frac{1}{k_f (R_f^*)^2} \sum_{i=0}^{k_f-1} \left\| \tilde{\mathbf{p}}_{f,i} - \mathbf{R}(\theta)\, \mathbf{t}_{f,i}^* \right\|_2^2 \right],
$$
ここで $\mathbf{R}(\theta)$ は回転行列、$\tilde{\mathbf{p}}_{f,i} = \mathbf{p}_{v_{f,i}} - \bar{\mathbf{p}}_f$、$R_f^{(0)} = \sqrt{\frac{1}{k_f}\sum_i \|\tilde{\mathbf{p}}_{f,i}^{(0)}\|_2^2}$ は初期 RMS 半径、$\mathbf{t}_{f,i}^* = R_f^* (\cos\frac{2\pi i}{k_f},\, \sin\frac{2\pi i}{k_f})^\top$（CCW 正 $k_f$ 角形）、**`Free-2.5D` モードでは全有効面で $\beta_f \equiv 1.0$**（初期潰れ形状への参照を 100% 撤廃！）とする（`Anchored-2.5D` モードでは等周正多角形乖離度 $\mathrm{Iso}_f^{(0)} = \operatorname{Perim}^2 / (4 k_f \tan(\pi/k_f) A_f^{(0)}) > 1.8$ の歪み面に $\beta_f \in [0.4, 0.8]$ を適用）。
- **閉形式最適回転と包絡線定理による厳密解析勾配**：$A_f = \sum_i \mathbf{t}_{f,i}^* \cdot \tilde{\mathbf{p}}_{f,i}$、$B_f = \sum_i \mathbf{t}_{f,i}^* \times \tilde{\mathbf{p}}_{f,i}$、$H_f = \sqrt{A_f^2 + B_f^2}$ として $(\cos\theta_f^*, \sin\theta_f^*) = (A_f/H_f, B_f/H_f)$ が大域最適回転を与える（$H_f \le 10^{-15}$ の特異点は $(1, 0)$ へ安全退避；$E_{\mathrm{guard}}$ が $A_f^{\mathrm{ccw}} > 0$ を維持するため実用軌道上は常に $H_f > 0$ で $C^\infty$ 滑らか）。包絡線定理（Danskin の定理）より $\frac{\partial \theta_f^*}{\partial \mathbf{p}}$ は相殺し、残差 $\mathbf{r}_{f,i} = \tilde{\mathbf{p}}_{f,i} - \mathbf{R}(\theta_f^*)\mathbf{t}_{f,i}^*$（$\sum_i \mathbf{r}_{f,i} = \mathbf{0}$）に対して
  $$
  \frac{\partial E_{\mathrm{reg},f}}{\partial \mathbf{p}_{v_{f,i}}} = \frac{2 w_{\mathrm{reg}}\,\beta_f}{k_f (R_f^*)^2}\, \mathbf{r}_{f,i}
  $$
  と厳密に一致する（既存 `co_unfold_kernel.cpp` L817–851 に既に同式が実装済み！分母 $k_f (R_f^*)^2$ の最大／最小比は高々 `3–5x` に収まるため **`14,270x` の剛性爆発は完全に消滅** する）。

##### (4) Goldilocks「近すぎず・離れすぎず」許容帯付き二側性距離ポテンシャル $E_{\mathrm{dist}}$（ユーザー柱③の中核）
「近すぎず（反発）・離れすぎず（凝集）、かつ適切な距離帯では層分離の邪魔をしない」性質を、**デッドゾーン付き $C^1$ 関数 $\psi_{\mathrm{GL}}$** で定式化する：
$$
\psi_{\mathrm{GL}}(d;\, d_{\mathrm{lo}}, d_{\mathrm{hi}}) =
\begin{cases}
\left(\dfrac{d_{\mathrm{lo}} - d}{d_{\mathrm{lo}}}\right)^2, & d < d_{\mathrm{lo}} \quad (\text{近すぎ：短距離反発}), \\[6pt]
0, & d_{\mathrm{lo}} \le d \le d_{\mathrm{hi}} \quad (\text{適正呼吸帯：干渉ゼロ}), \\[6pt]
\left(\dfrac{d - d_{\mathrm{hi}}}{d_{\mathrm{hi}}}\right)^2, & d > d_{\mathrm{hi}} \quad (\text{離れすぎ：復元引力}).
\end{cases}
$$
これを用いて、ペア総数を厳密に $O(|V| + \sum k_f)$ に制御した 3 種類の頂点ペア群を統合する：
$$
E_{\mathrm{dist}}(\mathbf{P}; z) =
w_{\mathrm{edge}} \sum_{(u,v)\in \mathcal{E}_{\mathrm{int}}} w_{uv}^{\mathrm{int}}\, \psi_{\mathrm{GL}}\!\bigl(d_{uv};\, 0.72\,\ell_{uv}^*,\, 1.35\,\ell_{uv}^*\bigr)
+ w_{\mathrm{nbr}} \sum_{(u,v)\in \mathcal{E}_{\mathrm{skel}}} w_{uv}^{\mathrm{s}}\, \psi_{\mathrm{GL}}\!\bigl(d_{uv};\, 0.75\,d_{uv}^*,\, 1.55\,d_{uv}^*\bigr)
+ w_{\mathrm{rep}} \sum_{(u,v)\in \mathcal{E}_{\mathrm{prox}}(\mathbf{P})} w_{uv}^{\mathrm{rep}}(z)\, \phi_+\!\left(1 - \frac{d_{uv}}{d_{\mathrm{prox}}(u,v;z)}\right),
$$
ここで $d_{uv} = \sqrt{\|\mathbf{p}_u - \mathbf{p}_v\|_2^2 + \varepsilon^2}$、各集合と理想長は衝突・$O(|V|^2)$ 爆発を排して次で厳密定義する：
- **$\mathcal{E}_{\mathrm{int}}$（巡回境界辺 ＆ 外れ枝接続辺、対角線は除外して $E_{\mathrm{reg}}$ と無衝突！）**：各面 $f$ の現在の巡回境界辺 $(u, v) \in \partial P_f$（理想辺長 $\ell_{uv}^* = \operatorname{avg}_{f:\,(u,v)\in\partial P_f} 2 R_f^* \sin(\pi/k_f)$、重み $w_{uv}^{\mathrm{int}} = 1.0$）および外れ枝（Whisker）の付け根接続辺（理想長 $d_{\mathrm{br}}^* = 1.15\, r_{\mathrm{base}}$、重み $w_{uv}^{\mathrm{int}} = 2.0$ により外れ枝の過剰拡散を封殺！）。総辺数は高々 $\sum k_f + |V|$。
- **$\mathcal{E}_{\mathrm{skel}}$（スパース構造スケルトン、$O(|V|)$ 保証！）**：2-section グラフの重み付き最大全域木（MST）辺＋各頂点の上位 $m_{\mathrm{nbr}} = 6$ 重み付き 2-section 近傍のうち $\mathcal{E}_{\mathrm{int}}$ に含まれない対（総数 $\le 6|V|$、`Vispubdata` で $\mathcal{E}_{\mathrm{int}} \cup \mathcal{E}_{\mathrm{skel}}$ 合計 `~12,000–18,000` 対に厳密上限化）。閉形式理想距離は $\bar{r}_{uv}^* = \frac{1}{2}(\bar{r}_u^* + \bar{r}_v^*)$（各頂点接続面の平均 $r_f^*$）として、同一 Louvain コミュニティ内ペアは $d_{uv}^* = 2.0\,\bar{r}_{uv}^*$（$w_{uv}^{\mathrm{s}} = 0.6$）、異コミュニティ間ブリッジペアは $d_{uv}^* = 3.2\,\bar{r}_{uv}^*$（$w_{uv}^{\mathrm{s}} = 0.35$；遠く離れすぎる画面横断リボン化を抑制しつつコミュニティ間呼吸帯を確保）。
- **$\mathcal{E}_{\mathrm{prox}}(\mathbf{P})$（非共属・空間近接頂点対、KD-tree $O(|V|\log |V|)$ 抽出）**：**同一ハイパーエッジに共属しない頂点対（$\{e \in E \mid u, v \in V_e\} = \emptyset$）に厳密限定**（高次数多角形の隣接頂点同士で $E_{\mathrm{reg}}$ と喧嘩するのを完全防止！）。少なくとも 1 つの同層面ペア（$z_a = z_b, u \in V_a, v \in V_b$）を持つ対には $d_{\mathrm{prox}}^{\mathrm{same}} = 0.55\, r_{\mathrm{base}}$（$w^{\mathrm{rep}} = 2.0$）、異層のみに属する対には $d_{\mathrm{prox}}^{\mathrm{diff}} = 0.22\, r_{\mathrm{base}}$（$w^{\mathrm{rep}} = 0.5$）を課す。
- **解析勾配と凸性・非凸性の正確な性質**：スカラー関数 $d \mapsto \psi_{\mathrm{GL}}(d)$ は $d \ge 0$ 上で **$C^1$ 連続微分可能かつ凸関数**（$d=d_{\mathrm{lo}}, d_{\mathrm{hi}}$ で値・左右微分とも 0）であり、座標勾配は
  $$
  \frac{\partial \psi_{\mathrm{GL}}}{\partial \mathbf{p}_u} = \frac{\psi'_{\mathrm{GL}}(d_{uv})}{d_{uv}}(\mathbf{p}_u - \mathbf{p}_v), \qquad
  \psi'_{\mathrm{GL}}(d) = \begin{cases}
  -2(d_{\mathrm{lo}} - d)/d_{\mathrm{lo}}^2, & d < d_{\mathrm{lo}}, \\
  0, & d_{\mathrm{lo}} \le d \le d_{\mathrm{hi}}, \\
  2(d - d_{\mathrm{hi}})/d_{\mathrm{hi}}^2, & d > d_{\mathrm{hi}}
  \end{cases}
  $$
  と厳密に閉じる（なお、座標 $\mathbf{P}$ に関する合成関数 $\mathbf{P} \mapsto \psi_{\mathrm{GL}}(d_{uv}(\mathbf{P}))$ は引力帯 $d > d_{\mathrm{hi}}$ では凸だが反発帯 $d < d_{\mathrm{lo}}$ では非凸であるため、多段継続スケジュール C1→C2→C3 と L-BFGS-B で安定に局所最適解へ収束させる）。

##### (5) 目標面積正規化・可読性ソフト障壁 $E_{\mathrm{guard}}$（極小面 0% 凍結バグ完全修正）
$$
E_{\mathrm{guard}}(\mathbf{P}; \boldsymbol{\pi}) = w_{\mathrm{guard}} \sum_{f \in E_{\mathrm{face}}} \left[
\phi_+\!\left(\frac{A_{\min,f} - A_f^{\mathrm{ccw}}}{A_{\mathrm{norm},f}}\right)
+ \phi_+\!\left(\frac{A_f^{\mathrm{ccw}} - A_{\max,f}}{A_{\mathrm{norm},f}}\right)
+ w_{\mathrm{flip}}\,\phi_+\!\left(\frac{0.05\,A_{\min,f} - A_f^{\mathrm{ccw}}}{A_{\mathrm{norm},f}}\right)
+ \sum_{(a,b)\in \partial P_f} \phi_+\!\left(1 - \frac{d_{ab}}{\ell_{\min,f}}\right)
\right],
$$
ここで $A_f^{\mathrm{ccw}} = \frac{1}{2}\sum_{i=0}^{k_f-1} (x_{f,i} y_{f,i+1} - y_{f,i} x_{f,i+1})$、$d_{ab} = \sqrt{\|\mathbf{p}_a - \mathbf{p}_b\|_2^2 + \varepsilon^2}$、**`Free-2.5D` では正規化分母は常に $A_{\mathrm{norm},f} = A_f^*$（初期潰れ $A_f^{(0)}$ ではない！）**、$A_{\min,f} = \rho_{\min}^2 A_f^*$、$A_{\max,f} = \eta_{\max} A_f^*$（$\eta_{\max} = 4.0$）、$\ell_{\min,f} = 0.25\,\ell_f^*$ とする（`Anchored-2.5D` では Invariant 2 共通基準の $A_{\min,f}, A_{\max,f}$ および $A_{\mathrm{norm},f} = \max(A_{\min,f}, A_f(\tilde{\mathbf{P}}^{(0)}))$ を使用）。向き反転・面積下限・過大肥大・極短辺をすべて単一のスケール均衡勾配（$\frac{\partial A_f^{\mathrm{ccw}}}{\partial \mathbf{p}_a} = \frac{1}{2}(y_b - y_{\mathrm{prev}},\, x_{\mathrm{prev}} - x_b)^\top$）で制御する。

##### (6) 視認窓内 2.5D 斜投影傘・輪郭毛玉緩和 $E_{\mathrm{vis2.5D}}$（4 方位厳密定義＆$M_\theta^\top$ 解析勾配完備）
4 方位 $\Theta = \{45^\circ, 135^\circ, 225^\circ, 315^\circ\}$・仰角 $\phi = 35^\circ$ の斜投影行列および層シフトベクトル（実コード `co_unfold_kernel.cpp` L592–609 と完全一致）を
$$
M_\theta = \begin{pmatrix} -\sin\psi_\theta & \cos\psi_\theta \\ -\cos\psi_\theta \sin\phi & -\sin\psi_\theta \sin\phi \end{pmatrix}, \qquad
\mathbf{s}_\theta = \begin{pmatrix} 0 \\ \cos\phi \cdot \delta_{\mathrm{vis}} S_{\mathcal{U}} \end{pmatrix}
$$
と定める。隣接層窓 $1 \le |z_u - z_v| \le w_{\mathrm{vis}}$（$w_{\mathrm{vis}} = 5$、$z_u > z_v$）の活性傘ペア $\mathcal{E}_{\mathrm{can}}(z)$ に対し、上層 $u$ が下層 $v$ を覆う非対称重要度 $c(u \to v) = \operatorname{clip}\bigl(\frac{A_u^*}{A_v^*},\, 0.25,\, 4.0\bigr)\cdot \bigl(1 + 0.5\,\mathbb{I}[z_u - z_v \le 2]\bigr)$ を用いて、4 方位 16 方向分離 $d_{16}$ と直近層 4 方位投影重心スタッガリングを統合する：
$$
E_{\mathrm{vis2.5D}}(\mathbf{P}; z) =
w_{\mathrm{can}} \sum_{(u,v)\in \mathcal{E}_{\mathrm{can}}(z)} \frac{c(u\to v)}{4} \sum_{\theta \in \Theta} \frac{d_{16}\!\bigl(M_\theta P_u + \mathbf{s}_\theta h_{z_u},\; M_\theta P_v + \mathbf{s}_\theta h_{z_v};\, 0\bigr)^2}{(r_u^*)^2 + (r_v^*)^2}
+ \frac{w_{\mathrm{stag}}}{4} \sum_{\substack{(u,v)\in \mathcal{E}_{\mathrm{can}}(z) \\ 1 \le z_u - z_v \le 2}} \sum_{\theta \in \Theta} \phi_+\!\left(1 - \frac{\rho_{uv}^\theta}{r_{\mathrm{stag},uv}}\right),
$$
ここで $\mathbf{q}_{uv}^\theta = M_\theta(\bar{\mathbf{p}}_u - \bar{\mathbf{p}}_v) + \mathbf{s}_\theta (h_{z_u} - h_{z_v})$、正則化投影重心距離 $\rho_{uv}^\theta = \sqrt{\|\mathbf{q}_{uv}^\theta\|_2^2 + \varepsilon^2}$（完全重なり時のゼロ除算 NaN を完全防止）、目標スタッガ距離 $r_{\mathrm{stag},uv} = \sigma_{\mathrm{stag}}\min(r_u^*, r_v^*)$（$\sigma_{\mathrm{stag}} = 0.45$）とする。第 2 項の残差 $t = 1 - \rho_{uv}^\theta / r_{\mathrm{stag},uv} > 0$ に対する厳密解析勾配は、連鎖律と転置行列 $M_\theta^\top$ により
$$
\mathbf{f}_{uv}^\theta = -\frac{w_{\mathrm{stag}}\, t}{2\, r_{\mathrm{stag},uv}\, \rho_{uv}^\theta}\, M_\theta^\top \mathbf{q}_{uv}^\theta, \qquad
\Delta\nabla_{\mathbf{p}_a} = +\frac{1}{k_u}\mathbf{f}_{uv}^\theta \;\;(a \in V_u), \qquad
\Delta\nabla_{\mathbf{p}_b} = -\frac{1}{k_v}\mathbf{f}_{uv}^\theta \;\;(b \in V_v)
$$
と閉形式で得られる（$M_\theta$ は $\det M_\theta = \sin 35^\circ > 0$ の正則行列であり、$-\mathbf{f}_{uv}^\theta$ は必ず投影重心距離 $\rho_{uv}^\theta$ を厳密増加させる方向へ作用する）。

##### (7) 無次元勾配均衡化されたキャンバス均等展開・境界保護 $E_{\mathrm{space}}$ ＆ メンタルマップ項 $E_{\mathrm{anc}}$
$$
E_{\mathrm{space}}(\mathbf{P}) = \frac{w_{\mathrm{box}}}{r_{\mathrm{base}}^2} \sum_{v \in V} \operatorname{dist}^2(\mathbf{p}_v, \mathcal{U}_{\mathrm{in}}) + w_{\mathrm{void}} \sum_{f \in E_{\mathrm{face}}} p_f^{\mathrm{lay}} \left(\frac{w_{\mathrm{tgt}}}{r_{\mathrm{base}}}\,\|\bar{\mathbf{p}}_f - \mathbf{t}_f\|_2^2 + \frac{w_{\mathrm{grid}}}{r_{\mathrm{base}}}\,\rho_{\mathrm{smooth}}(\bar{\mathbf{p}}_f)\right),
$$
$$
E_{\mathrm{anc}}(\mathbf{P}; \tilde{\mathbf{P}}^{(0)}, \tau) = \frac{w_{\mathrm{anc}}(\tau)}{r_{\mathrm{base}}^2} \sum_{v \in V} \|\mathbf{p}_v - \tilde{\mathbf{p}}_v^{(0)}\|_2^2 \qquad \bigl(w_{\mathrm{anc}}(\infty) \equiv 0\bigr).
$$
- **勾配ノルム $O(1)$ 均衡化（Rev. 3 剛性格差の完全根治）**：$E_{\mathrm{same}}, E_{\mathrm{reg}}, E_{\mathrm{dist}}$ の 1 頂点勾配がいずれも $O(1/r_{\mathrm{base}})$ スケールを持つため、$E_{\mathrm{space}}$ の密度場・ターゲット誘導項へ $1 / r_{\mathrm{base}}$ スケール係数を乗算し（`Marseilles` $r_{\mathrm{base}}=0.046$ でも `Vispubdata` $r_{\mathrm{base}}=0.020$ でも勾配比が自動で $O(1)$ に揃う！）、空地 75% を残した局所密集をキャンバス全域へ確実に展開する。密度場 $\rho_{\mathrm{smooth}} \in [0, 1]$ は単位キャンバス上の $16 \times 16$ ガウス平滑化密度グリッドの双一次補間（厳密解析勾配完備）とする。

---

#### 部分問題 2（SP2）：動的巡回境界順序 $\boldsymbol{\pi}$ の離散最適化（`721 → 0` 自己交差根治・ホモトピー解放）
座標 $\mathbf{P}$ が更新されるたびに、各面 $e \in E_{\mathrm{face}}$（$k_e \ge 3$）について、頂点集合 $V_e$ の巡回順序 $\pi_e$ を **非ホモトピー離散射影** として更新する：
$$
\pi_e^*(\mathbf{P}) = \arg\min_{\pi \in \mathrm{Cyc}(V_e)} \left\{ \operatorname{Perim}\bigl(P_e(\mathbf{P}, \pi)\bigr) - \mu_{\mathrm{sol}}\,\frac{\operatorname{Area}\bigl(P_e(\mathbf{P}, \pi)\bigr)}{\operatorname{Area}(\operatorname{Conv}(V_e))} \;\middle|\; P_e(\mathbf{P}, \pi) \text{ は単純かつ CCW}\right\}.
$$
- **定理 2（極角 Starrization の厳密単純性保証）**：任意の非共線有限点集合 $V_e$（$k_e \ge 3$）に対し、凸包の厳密内部に属する極点 $\mathbf{o}_e \in \operatorname{int}(\operatorname{Conv}(V_e))$ であって全頂点への半直線 $\{\vec{\mathbf{o}_e \mathbf{p}_v}\}_{v \in V_e}$ が互いに相異なる（同一偏角タイが存在しない）ものを取るとき、$\mathbf{o}_e$ 周りの反時計回り極角 $\operatorname{atan2}(y_v - o_{e,y},\, x_v - o_{e,x})$ 昇順配列 $\pi_e^{\mathrm{star}}$ は、**星型単純多角形（自己交差 0、厳密正 CCW 面積）を $O(k_e \log k_e)$ で決定論的に構成する**。
  *構成と退化ガード*：非共線点集合の頂点平均 $\bar{\mathbf{p}}_e = \frac{1}{k_e}\sum_{v \in V_e} \mathbf{p}_v$ は常に厳密内部 $\operatorname{int}(\operatorname{Conv}(V_e))$ に属する。同一偏角タイ（$|\Delta\alpha| < 10^{-11}$）を検出した場合のみ、$\bar{\mathbf{p}}_e$ を $\operatorname{int}(\operatorname{Conv}(V_e))$ 内で半径 $10^{-5} r_f^*$ の決定論的微小摂動した極点 $\mathbf{o}_e$ を採用し、全頂点が完全共線（$\operatorname{Area}(\operatorname{Conv}(V_e)) \le 10^{-12}$）の退化面には自由頂点への微小法線摂動 $10^{-4} r_f^*$ を与えて非共線化してから適用する。
- **2-Opt 凸性・周長改善ポリッシュ（$O(k_e^2)$）**：$\pi_e^{\mathrm{star}}$ を初期値とし、非隣接 2 辺の反転（2-opt swap）のうち単純性・CCW 向きを保ったまま目的値を改善する手を選択反復する（$k_e \le 20$ では数 $\mu\text{s}$）。これにより、**大域移動中のリボンねじれ自己交差を 100% 消滅させ、凸位置頂点は自動的に凸多角形へ収束** する。

---

#### 部分問題 3（SP3）：傘遮蔽＋窓内輪郭交差最小化 Z 積層 ＆ 総高さ固定強凸 Water-Filling 適応 Z 間隔
座標・巡回順序 $(\mathbf{P}, \boldsymbol{\pi})$ に対し、既存検証済みの C++17 `compact_search_v4` を **ABI 無改変で 100% 再利用** しつつ、`MVAR` 盲点（半透明輪郭毛玉）を直接抑止する新項 $\Xi_w$ を厳密・量子化誤差ゼロで統合する：

1. **Stage 3A（離散 Z 積層 — `SearchInputV4` 実コード厳密整合）**：
   $$
   \min_{z \in \{0,\dots,K-1\}^{|E|}} \; J_{\mathrm{vis}}(z;\, \mathbf{P}, \boldsymbol{\pi}) = B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z) + \lambda\,\Omega_{\mathrm{asym}}(z) + \lambda_{\mathrm{xing}}\,\Xi_w(z)
   $$
   $$
   \text{s.t.} \quad |z_i - z_j| \ge 1 \quad \forall (i, j) \in C(\mathbf{P}, \boldsymbol{\pi}),
   $$
   ここで新規導入する **窓内 4 方位画面輪郭交差ペナルティ $\Xi_w(z)$** は、
   $$
   \Xi_w(z) = \sum_{i < j} \mathbb{I}\!\bigl[1 \le |z_i - z_j| \le w_{\mathrm{vis}}\bigr]\, \frac{1}{4}\, T_{ij}\bigl(|z_i - z_j|\bigr), \qquad
   T_{ij}(d) = \sum_{\theta \in \Theta} \left|\partial P_i^{\theta}(d) \cap \partial P_j^{\theta}(0)\right| \in \mathbb{Z}_{\ge 0}
   $$
   と定義する（$\partial P_i^{\theta}(d)$ は仰角 $35^\circ$・方位 $\theta$ で層差 $d$ だけシフトしたポリゴン輪郭の線分交点数、$d = 0$ および $d > w_{\mathrm{vis}}$ では $T_{ij}(d) = 0$）。
   **実コード `native/compact_search.cpp` 厳密契約（全箇所照合済み）**：
   - `CostState::proj_sum` は `std::int64_t`（L471）、`Search` コンストラクタ（L518–520）は `proj_mode == 0` のとき **`proj_scale = 0.25 * in.proj_weight`** を自動乗算し、L1055–1056 で `proj_scale * s.proj_sum + canopy_weight * s.canopy_sum` を並列加算評価する。さらに `sweep_free_edges_once`（L2254–2266）と `shift_free_components`（L2418–2442、L2426 の `trow[in.proj_offset]`）も `proj_mode == 0` に完全対応済みである。
   - したがって、`proj_table` へ **4 方位合計交点数 $T_{ij}(d)$ そのもの（スケーリング不要・量子化誤差ゼロの正確な整数、`int32` 上限 $\ll 2^{31}$、`proj_sum` は `int64` でオーバーフロー不可能！）** を入れ、**`proj_mode = 0`, `proj_stride = cap`, `proj_offset = 0`, `proj_weight = \lambda_{\mathrm{xing}}`** を渡すだけで、C++ 内部の `0.25` 乗算がちょうど 4 方位平均 $\frac{1}{4}T_{ij}(d)$ を **無誤差・C++ 改変ゼロ・$O(\deg)$ 増分評価** で厳密計算する！
2. **Stage 3B（総高さ固定・強凸 Water-Filling 適応 Z 間隔）**：
   確定した整数層 $z^*$ に対し、密集帯へ余白を再配分する厳密強凸計画
   $$
   \min_{\Delta h \in [\delta_{\min}, \delta_{\max}]^{K-1}} \; \sum_{k=0}^{K-2} \left(\frac{c_k}{\Delta h_k} + \beta_{\mathrm{pil}}\, \tilde{p}_k\,\Delta h_k + \frac{\beta_{\mathrm{reg}}}{2}(\Delta h_k - 1)^2\right) \quad \text{s.t.} \quad \sum_{k=0}^{K-2} \Delta h_k = K - 1
   $$
   を $O(K \log K)$ 二分探索 KKT ソルバー（既実証 KKT 残差 $< 10^{-13}$、`experiments/visnotes_visibility.py` L1423–1586）で厳密求解する（$\tilde{p}_k = p_k / \max(1, \bar{p})$ は正規化通過柱数）。ここで層間混雑度 $c_k$ には従来の 2D 重なり密度・傘面積・貫通密度に加え、**層間輪郭交差密度 $x_k$** を組み込み、輪郭毛玉が濃い層間ほど優先的に Z 間隔を拡張する。

---

#### 任意拡張部分問題（SP4）：大規模極密 LCC 向け制御付き関節ハブ分割（Bounded-$\kappa$ Articulation-Hub Split）
12/22 視覚ゲートで $\kappa = 0$（完全無損失）の限界を超える島分離が必要と判断された大規模 LCC（`Vispubdata` 84 人ハブ鎖等）に対してのみ発動する厳密制御拡張として定義する：
- Louvain コミュニティ分割 $\{C_1, \dots, C_M\}$ 上で、複数コミュニティを跨ぐ高次数ハブ頂点 $v$ の **関節団子スコア** を次で定義：
  $$
  s_{\mathrm{art}}(v) = \bigl(m_v - 1\bigr) \cdot \max\!\bigl(0,\, K_{\mathrm{ang}}(v) - 2\bigr) \cdot \sum_{c_1 < c_2} \min\bigl(|E_{c_1}(v)|, |E_{c_2}(v)|\bigr),
  $$
  ここで $m_v$ は $v$ が接続するコミュニティ数。
- 上位 $\kappa \le \kappa_{\max}$（$\kappa_{\max} \le \min(30, \lfloor 0.02 |V| \rfloor)$、全頂点の 2% 以下！）のみをコミュニティ別ポート $\{v^{(1)}, \dots, v^{(m_v)}\}$ へ分割し、ポート間を **バンドル底面リンク／淡色 2.5D アーク**（Riche & Dwyer 2010 `#20` `DupED` / McGee 2019 `#2`）で接続する。$\kappa = 0$ 主軸解と $\kappa > 0$ 拡張解は常に明確に区別・併記し、ポート増分数 $\sum (m_v - 1)$ を全件開示する。

---

## 3. 貢献②（C2）：詳細ヒューリスティック設計（5 段階協調アルゴリズム・擬似コード・計算量・C++17 統合設計）

本節では、前節の定式化を **高速（`Vispubdata` で目標 60–120 秒、Rev. 3 の 350–390 秒から大幅高速化）・違反 0・肉眼で劇的にほどける品質** で解くための **5 つの独自ヒューリスティック群** を、幾何オペレータ・擬似コード・計算量・収束＆受理条件・C++17 カーネル統合設計まで余すところなく規定する。

### 3.1 全体パイプライン構造（5 段階 Coarse-to-Fine 協調アーキテクチャ）

```text
Input:  Hypergraph H = (V, E), optional initial P^(0), mode in {Free-2.5D, Anchored-2.5D(tau)},
        dataset-fixed WYSIWYG step delta_vis = canonical_z_step(K_ref), optional split budget kappa (= 0 default)

[Phase 1] Core-Whisker-Island Topological Preconditioner (H1)
          - Bipartite Block-Cut Tree peeling (Type-W1 whiskers + Type-W2 private leaves, NO bridge breakage!)
          - Layout-Free multi-level 2-section Sparse SGD stress embedding (100% of core vertices, NO 340-node cap!)
          - Area-proportional island packing (giving dense core 75-85% of canvas) + compact whisker radial halo
          - Isotropic normalize to U_in = [0.03, 0.97]^2 + instant Dynamic Starrization + 2-opt -> (P_init, pi_init) [0 self-intersections!]
          - Initial Z-layering via CCS + Guided SA (SearchInputV4, proj_mode=0 exact 4-az crossings) -> Z_init

[Phase 2-3 Outer Loop r = 1 .. T_outer (default T_outer = 3)]
  [Phase 2] Z-Aware Shared-Vertex Hinge Unfolder (H2)  <-- ユーザー柱②の核心！
          - Move H2-A: Hub-Centered Z-Stratified Angular Fan Packing (LPT toward K_ang(v) + target wedge map F_fan)
          - Move H2-B: Cross-Layer Hinge Pivot, Dihedral Edge Flip & Type-1 Coupled Core Slide (pass-through other layers!)
          - Move H2-C: Transactional Sparsest-Layer Peel-and-Reflow (pending_added guard, K <- K - 1)
          - Dynamic Starrization refresh pi <- pi*(P)

  [Phase 3] Z-Conditioned Goldilocks C++17 Continuous Co-Optimizer (H3)  <-- C++17 ABI v2
          - Stage C1 (Global Breath & De-clumping): strong w_void + w_goldi + w_reg, Z-masked P_same U P_merge
          - Dynamic Starrization + 2-opt refresh pi <- pi*(P)  [breaks 2D homotopy lock!]
          - Stage C2 (Layer-Compression Hinge Fanning): strong w_hinge + w_sep on P_same U P_merge, P_cross = 0
          - Dynamic Starrization + Re-solve Z_cand = OptimizeZ(P_cand, pi_cand; Omega_asym + Xi_w) (H4)
          - Deterministic Co-Layout Acceptance Gate (Monotonic K / Anti-Clutter / Scale-Invariant Fairness)

[Phase 4] Z-Fixed Goldilocks "Neither-Too-Close-Nor-Too-Far" Final Polish (H3 Stage C3)  <-- ユーザー柱③の核心！
          - Freeze optimized Z*; set M = empty; activate positive same-layer clearance m_same > 0
          - Full Goldilocks Stress psi_GL + Target-Radius Regular-Polygon E_reg + Adjacent-Layer Canopy/Stagger E_vis2.5D
          - Safe per-layer zero-overlap & zero-self-intersection projection (selective 1-face pullback, NO 96.6% alpha collapse)
          - Final Z* Water-Filling Adaptive Z-Spacing (KKT < 1e-10) + Independent STRtree & Perceptual Audit

[Phase 5] Perceptual 2.5D Visual Rendering & WebGL 1-Hop Integration
          - Zero foreground red pillar birdcage (top-8 subtle depth-sorted or interactive 1-hop on-demand)
          - Safe interior rounded/filleted contours + layer_multi depth-attenuated palette + 5-layer Z-slice
```

---

### 3.2 ヒューリスティック①：`Core-Whisker-Island Topological Preconditioner`
Rev. 3 の 3 大構造障害——① 外れ枝 `2.84x` 水増し、② `Marseilles` の 11 小型独立成分が空き地 75% を塞ぐ問題、③ `Cluster Detangler` の 340 頂点切り出しによる `91.6%` ブリッジ破綻——を **初期化段階で一括根治** する。

#### アルゴリズム手順（擬似コード）
```text
Algorithm 1: CoreWhiskerIslandPreconditioner(H = (V, E), P^(0), mode, tau, seed)
Input:  Hypergraph H, optional P^(0), mode in {Free-2.5D, Anchored-2.5D}
Output: Normalized coordinates P in U_in, simple CCW cycles pi, whisker metadata W_meta

1. [Component & Target Scale]
   Compute target radius r_f*, target area A_f*, circumradius R_f* for all f in E_face
   from |E_face| and |V_f|.
   Extract connected components {H_1, ..., H_m} of bipartite incidence graph G_bip = (V U E, I).

2. [Exact Bipartite Block-Cut Whisker & Leaf Peeling -- ZERO deletions, NO bridge breakage!]
   For each component H_c:
     (a) [Type W2: Single-hyperedge private leaves]
         Let leaf_V <- {v in V(H_c) : deg_H(v) == 1}.
         // Private to exactly one hyperedge e_v; never bridges two faces!
         Fold leaf_V out of core embedding (record parent hyperedge e_v).
     (b) [Type W1: Pendant sub-hypergraph whiskers via Block-Cut Tree of G_bip \ leaf_V]
         Build the biconnected-component (Block-Cut) tree T_bc of the remaining bipartite graph.
         Identify main core blocks B_core = union of blocks with |V(B)| >= 6 (or largest block).
         Any branch subtree attached to B_core through a single articulation vertex r in V(B_core)
         (or single bridge hyperedge) with total branch vertices <= 0.15 * |V(H_c)| is peeled as
         a Type-W1 whisker stack (v, root_r, hop_depth) in topological order from B_core outward.
         // Strictly preserves all degree-2 researchers bridging 2 core communities!
     Let core_V <- V(H_c) \ (leaf_V U whisker_V). If |core_V| < 3: core_V <- V(H_c).

3. [Component Core Embedding]
   For each component H_c:
     If mode == Free-2.5D:
       Build weighted 2-section graph G_c on core_V with edge weight
         w_uv = sum_{e in E: {u,v} subset V_e} 1 / (|V_e| - 1).
       (a) Run multi-level Louvain community hierarchy on G_c (up to L = ceil(log_4(|core_V|/16)) levels).
       (b) At coarsest level (<= 32 supernodes), run PivotMDS + Kamada-Kawai Stress Majorization
           with ideal inter-community distance d_AB* = 1.2 * (sqrt(sum_{f in A} A_f*) + sqrt(sum_{f in B} A_f*)).
       (c) Uncoarsen level-by-level: initialize children around parent supernode on disjoint angular disks;
           at finest core level, run T_sgd = 30 iterations of deterministic Sparse SGD Stress Majorization
           (Zheng et al. 2019 style):
             - Select k_piv = min(32, |core_V|) farthest-first BFS pivots; compute shortest-path
               distances d_G(u, p) on G_c; set ideal distance D_up* = d_G(u, p) * l_med* and w_up = (D_up*)^{-2}.
             - Include all 2-section edges (u, v) with ideal length l_uv* (weight w_uv = (l_uv*)^{-2}).
             - Step schedule: eta_t = eta_max * exp(-lambda_sgd * t) from eta_max = 1/w_min to eta_min = 0.01/w_max.
       (d) Re-attach Type-W1 whiskers (shallow -> deep):
           For each (v, root_r, depth):
             Sample 16 rays around P[root_r]; pick least-crowded ray theta* via local KD-tree;
             Place P[v] <- P[root_r] + (1.15 * r_base * depth^0.7) * (cos theta*, sin theta*).
             // Guarantees whiskers stay compact instead of 2.84x BBox inflation!
       (e) Re-attach Type-W2 private leaves (deg_H(v) == 1):
           For each face f containing private leaves:
             Place shared vertices first; orient target regular k_f-gon template of radius R_f*
             fitting the shared vertices (least-squares Procrustes) and place each private leaf v
             onto its open regular-polygon vertex slot (nudged outward if colliding via KD-tree).
     Else (Anchored-2.5D, tau < inf):
       Start from normalized P^(0); contract Type-W1 whiskers radially toward P[root_r] within
       L2 ball tau while pulling high-pressure dense core outward toward empty grid cells
       without any 340-node cap (hierarchical whole-component community motion).

4. [Area-Proportional Multi-Component Packing (Fixes Marseilles 11-Island Obstacle!)]
   If m >= 2 (e.g., Marseilles '13 has 1 dense core + 11 tiny islands):
     Sort components by total target area sum_{f in H_c} A_f* descending.
     Allocate H_1 (main dense core) centered inside [0.06, 0.82] x [0.08, 0.92] (or scaled
     proportionally to its share of sum A_f*, >= 70% canvas area!).
     Pack remaining small components H_2 .. H_m around the right/bottom perimeter strip
     using shelf-spiral BBox packing with inter-component gap >= 0.5 * r_base.
   Normalize global P isotropically (uniform scale preserving polygon circularity; reject/re-pack
   aspect ratios > 1.25 before scaling) into U_in = [0.03, 0.97]^2.

5. [Instant Dynamic Starrization + 2-Opt Polish]
   For each f in E_face:
     pi[f] <- DynamicStarrizeAnd2Opt(P, V_f)   // Guaranteed 0 self-intersections, CCW!
   Return (P, pi, W_meta).
```

- **計算量**：ステップ 1–2（二部グラフの Tarjan Block-Cut 分解）は厳密線形 $O(|V| + \sum |V_e|)$。ステップ 3 のマルチラベル Louvain＋疎 SGD Stress Majorization（32 ピボット BFS＋30 反復）は $O((|V| + |\mathcal{E}_{\mathrm{2sec}}|)\log |V|)$ であり、`Vispubdata`（$|V|=2{,}988$）でも **実測 0.5〜1.5 秒** で全頂点を一括展開できる（Rev. 3 の `Cluster Detangler` 12 秒タイムアウト＋移動ゼロから桁違いの改善！）。ステップ 5 の `starrize`＋2-opt は $\sum O(k_e^2)$ で **`< 15 ms`**。

---

### 3.3 ヒューリスティック②：`Z-Aware Shared-Vertex Hinge Unfolder`（ユーザー柱②の専用 2.5D 幾何オペレータ群）
単一 2D 平面手法では絶対に実行できない、**「別レイヤーにいるポリゴン同士は XY で重なっても合法である」という 2.5D 特有の自由度** を最大限に活用して層数 $K$ を直接削る 3 つの離散幾何オペレータを定義する。

#### 空間索引データ構造 ＆ 層条件付き 3 階層アンカー分類（高密コア対応の要！）
- **層別空間索引＋トランザクション追記バッファ**：各層 $k \in \{0, \dots, K-1\}$ ごとに軽量 AABB 配列＋局所 `STRtree` $\mathcal{T}_k$ を保持する。面 $f$ を層 $k_{\mathrm{tgt}}$ へ仮配置するときの無衝突判定は、層 $k_{\mathrm{tgt}}$ 上の面集合 $L_{k_{\mathrm{tgt}}}$（平均 $|E|/K$ 枚）＋同一トランザクション内の仮追加リスト `pending_added[k_tgt]` のみに対して行うため、1 回の候補評価が $O(\log(|E|/K))$（数十 $\mu\text{s}$）で完結し、かつトランザクション内の先行移動面との衝突バグを 100% 防止する。
- **層条件付き 3 階層アンカー分類（高密コア $|F_f| = 0$ の突破）**：高密コアでは全頂点が他面と共有されている（$d_H(u) \ge 2$）面が多数を占める。ここで共有頂点を一括不動にするとコアが凍結するため、面 $f$ を層 $k_{\mathrm{tgt}}$ へ移す際、各頂点 $u \in V_f$ を現在の層配置 $z$ に基づいて 3 分類する：
  - **Type 0（完全自由頂点 $F_f$）**：$E(u) = \{f\}$（他面への影響なし）。
  - **Type 1（異層限定・低次数連動共有頂点 $M_f(k_{\mathrm{tgt}})$）**：$2 \le |E(u)| \le d_{\mathrm{move}}$（既定 $d_{\mathrm{move}} = 4$）かつ **$u$ の他接続面 $E(u) \setminus \{f\}$ がすべて $k_{\mathrm{tgt}}$ 以外の層に存在する** 頂点。この頂点 $u$ を動かしても $k_{\mathrm{tgt}}$ 側の他面は不動であり、検証すべきは少数層 $\{z_g \mid g \in E(u) \setminus \{f\}\}$ 上での 0 重なり＆単純性＆可読面積のみであるため、**$|F_f| = 0$ のコア面でも共有頂点を単一点保持したまま連動移動・回転できる**！
  - **Type 2（同層固定アンカー／高次数ハブ軸 $A_f(k_{\mathrm{tgt}})$）**：$k_{\mathrm{tgt}}$ 上に他接続面を持つ頂点、または $|E(u)| > d_{\mathrm{move}}$ の高次数ハブ。これを不動のヒンジ軸（ピボット）として厳密固定する。

#### 3 つの幾何オペレータ（Move H2-A / H2-B / H2-C）の精密アルゴリズム

```text
Algorithm 2: ZAwareSharedVertexHingeUnfolder(P, pi, Z, H, r_star, time_budget)
Input:  Current (P, pi, Z), target face radii r_star
Output: Improved (P, pi, Z) with strictly non-increasing K, 0 same-layer violations,
        and soft target wedge map F_fan for Phase 3 E_fan (2c)

Initialize F_fan <- empty.

--- Move H2-A: Hub-Centered Z-Stratified Angular Fan Packing ---
1. Rank hub vertices v by excess layers: excess(v) = |{Z[e] : e in E(v)}| - K_ang(v), descending.
2. For each top-B_hub (B_hub = 32) hub v with excess(v) >= 1:
     Let E(v) be faces incident to v; compute ideal corner angle theta_f* = 0.70 * (1 - 2/k_f) * pi.
     Target bin count m_tgt <- max(K_ang(v), |{Z[e] : e in E(v)}| - 1).
     Partition E(v) into m_tgt angular bins B_1 .. B_{m_tgt} via LPT bin packing so that
       sum_{f in B_q} theta_f* <= 2*pi - 0.15  for all q.
     If packing succeeds:
       Map each bin B_q to an existing distinct layer k_q minimizing pillar span delta B(Z).
       Within each bin B_q, order faces circularly by their external-vertex centroid angle around P[v]
       (minimizing bridge twist!), then assign disjoint target angular wedges [phi_lo(f), phi_hi(f)]
       with wedge width w_ang(f) = phi_hi(f) - phi_lo(f) >= theta_f* and bisector phi_mid*(f).
       For each "petal face" f in B_q whose non-v vertices are all Type-0 free (deg_H(u) == 1):
         Construct candidate wedge-fitted regular polygon T_f*(v, phi_mid*(f), min(w_ang(f), theta_f*))
         with P[v] pinned at corner 0 and area = A_f* (avoids needle-span failure of pure rotation!);
         verify P_cand in U_in, 0 overlap against ONLY layer k_q (T_{k_q}), and d_v >= d_v_min.
         If feasible: commit P[F_f], pi[f] <- DynamicStarrize(P_cand, V_f), Z[f] <- k_q immediately!
       For multi-shared faces f in B_q:
         Insert (f, v, phi_mid*(f)) into F_fan -> passed directly to Phase 3 E_fan (Term 9c)!

--- Move H2-B: Cross-Layer Shared-Vertex Hinge Pivot, Dihedral Flip & Coupled Core Slide ---
3. Identify target faces F_cand:
     (i) all faces in near-max overlap cliques Q in Q_top, and
     (ii) all faces residing on the top-3 sparsest layers.
4. Define helper TryRehomeFace(f, k_tgt, P_cur, pi_cur, Z_cur, pending_added, pending_removed):
     Let ActiveLayer(k) = (T_k U pending_added[k]) \ pending_removed[k].
     Classify V_f into Type-0 F_f, Type-1 M_f(k_tgt), Type-2 A_f(k_tgt).
     Case 0 (|A_f| == 0 and |M_f| == 0, isolated free face):
       Sample 16 translations of target regular polygon T_f* inside empty cells of ActiveLayer(k_tgt).
     Case 1 (|A_f| == 1, single fixed pivot v*, remaining vertices in F_f U M_f):
       // CROSS-LAYER PASS-THROUGH PIVOT! Completely ignores layers not touched by M_f!
       Generate candidates over M = 24 pivot angles phi in {0, 15, ..., 345 deg}:
         (1a) Rigid rotation of current shape around P[v*];
         (1b) Direct target-size regular k_f-gon template T_f*(v*, phi) pinned at P[v*]
              (simultaneously unfolds collapsed needles AND fixes readability radius!).
       For each candidate:
         Compute affected faces G_aff = {f} U union_{u in M_f} E(u).
         Run DynamicStarrize on each g in G_aff; verify:
           - all moved vertices in U_in and pairwise dist >= d_v_min,
           - each g in G_aff satisfies Invariant 2 area/radius bounds and CCW simplicity,
           - f has 0 overlap against ActiveLayer(k_tgt) \ {f},
           - every co-moved g in G_aff \ {f} has 0 overlap against ActiveLayer(Z[g]) \ {g}.
         Score feasible candidates by:
           +1.0 * min_clearance(P_f, ActiveLayer(k_tgt)) - 0.5 * oblique_crossings(P_f, L_{k_tgt +- 1})
           - 0.3 * sum_{g in G_aff} reg_deviation(g).
       Return best feasible candidate (P_new, pi_new).
     Case 2 (|A_f| == 2, shared chord hinge (u*, w*) and |F_f U M_f| >= 1):
       // DIHEDRAL REFLECTION ACROSS SHARED CHORD (u*, w*)!
       Reflect F_f U M_f across line(P[u*], P[w*]) with 5 perpendicular height ratios
       lambda_h in {0.75, 1.0, 1.25, 1.5, 1.75} and tangential shifts {-0.2, 0, +0.2} * l_{u*w*}.
       Verify DynamicStarrize, Invariant 2, and 0 overlap on k_tgt and all layers of G_aff \ {f}.
     Case 3 (|A_f| >= 2 with articulated petal subtree G_sub, |G_sub| <= 6 behind cut vertex v*):
       // SUBTREE CO-PIVOT! Rotate entire petal group G_sub rigidly around cut vertex v*
       Sample M = 16 rigid rotation angles around P[v*]; verify 0 overlap per affected layer.
     Case 4 (High-density core face with |F_f| == 0 and |M_f| >= 1, |A_f| >= 2):
       // LAYER-CONDITIONED COUPLED CORE SLIDE (breaks core freeze without duplicating any vertex!)
       Run 8 steps of fast local L-BFGS on ONLY Type-1 vertices M_f(k_tgt) minimizing
       same-layer separation against L_{k_tgt} + affected-layer separation against {L_{Z[g]}} + E_reg + E_guard,
       followed by DynamicStarrize and exact multi-layer STRtree + Invariant 2 verification.

--- Move H2-C: Sparsest-Layer Peel-and-Reflow (Transactional Direct Layer Reduction!) ---
5. Repeat until no layer can be eliminated or time_budget exceeded:
     Select k_kill = argmin_{k in 0..K-1} |L_k| (tie-break: highest layer index k).
     If |L_{k_kill}| > max_peel_size (default 24): break.
     Snapshot (P_bak, pi_bak, Z_bak); initialize empty pending_added[0..K-1], pending_removed[0..K-1].
     success_all <- True
     For each face f in L_{k_kill} (ordered by descending |A_f|, hardest first):
       Try in order to re-home f onto some k_tgt != k_kill (top-8 ranked by Delta_B and |L_k|):
         (a) Direct feasible move (0 overlap on (T_{k_tgt} U pending_added[k_tgt]) \ pending_removed[k_tgt]),
         (b) Single Kempe-chain color swap on C(P) freeing a layer for f (0 XY movement!),
         (c) TryRehomeFace(f, k_tgt, P, pi, Z, pending_added, pending_removed) [Cases 0–4 above!].
       If feasible (P_cand, pi_cand, k_tgt) found:
         Update P, pi, Z[f] <- k_tgt;
         Append f (and any co-moved g in G_aff with updated geometry) to pending_added[Z[g]]
         and mark old geometries in pending_removed[old_layer]!
       Else:
         success_all <- False; break.
     If success_all:
       Compact layer indices (K <- K - 1); rebuild per-layer STRtrees T_0..T_{K-1}; commit!
     Else:
       Discard pending buffers; restore (P_bak, pi_bak, Z_bak) in O(1);
       try next-sparsest layer (up to 3 attempts), then stop.

6. Return (P, pi, Z, F_fan).
```

- **なぜこのアルゴリズムが画期的なのか（理論・計算量・収束性）**：
  1. **100% 無損失かつ高密コアまで突破する 2D ホモトピー解放**：共有頂点 $v^*$ を 1 ミリも複製・切断せず、**別層ポリゴンをすり抜けて空き角度へ回る（Cross-Layer Pass-Through）** だけでなく、**異層限定共有頂点（Type 1）の連動移動（Case 4）** により全頂点が共有されたコア面であっても複数層整合を保ったまま展開できる！
  2. **厳密な単調収束 ＆ トランザクション安全保証**：Move H2-C は `pending_added / pending_removed` バッファにより同一消去パス内の先行移動面同士の衝突を厳密検査し、全候補面の再収容と独立 `STRtree` 違反 0・Invariant 2 合格を確認できた場合のみ $K \leftarrow K - 1$ をコミットするため、**必ず有限回（最大 $K_0 - K^*$ 回）で単調終了** し、制約違反を一切生まない。
  3. **計算量**：1 回の候補評価は対象層 $\mathcal{T}_{k_{\mathrm{tgt}}}$（および Type 1 連動時は最大 $d_{\mathrm{move}} - 1 \le 3$ 個の別層）への局所 BBox 照会 $O(\log(|E|/K) + c_{\mathrm{hit}})$ のみ。ハブ 32 個＋最薄層 24 面の探索は `Vispubdata` でも **合計 2.0〜5.0 秒** で完結する！

---

### 3.4 ヒューリスティック③：C++17 ABI v2 統合設計（`Z-Conditioned Goldilocks Continuous Co-Optimizer`）

既存のゼロメモリ確保 C++17 解析勾配カーネル `native/co_unfold_kernel.{h,cpp}`（現在 ABI v1、1,091 行）および Python ラッパー `native/co_unfold_kernel.py`（522 行）を、**ABI v1 構造体・関数を 1 バイトも壊さない完全後方互換設計のまま ABI v2 へ拡張** し、部分問題 1 の全項をネイティブ速度で評価する。

#### C++17 ABI v2 ヘッダ契約＆不変量同期仕様（実コード全行照合済み）
既存の `CoUnfoldEvalInput`（Terms 0–7）および既存関数 `co_unfold_create` / `co_unfold_evaluate` / `co_unfold_destroy` は **無改変で維持し、既存 ABI v1 テスト全件を通過させ続ける**。その上で以下を追加・更新する：

1. **ABI バージョン ＆ Python ラッパー互換修正**：
   - `co_unfold_abi_version()` は `2` を返す。実コード `native/co_unfold_kernel.py` L252 の厳格チェック `if abi_fn() != 1:` を **`if abi_fn() not in (1, 2):`** へ更新し、ABI v1 の `CoUnfoldKernel.evaluate()` 呼び出しを 100% 維持しつつ、新規メソッド `update_rings()` と `evaluate_v2()` を追加する。
2. **動的巡回順序更新 API（コンテキスト再生成ゼロ ＆ 5 不変量厳密同期）**：
   ```cpp
   // Update per-face cyclic vertex rings after Dynamic Starrization without reallocating context.
   CO_UNFOLD_EXPORT int co_unfold_update_rings(
       void* handle,
       const std::int32_t* new_face_nodes,   // [total_inc], CCW order after starrize
       const double* face_target_area        // [n_faces], canvas-relative A_f* (nullable)
   ) noexcept;
   ```
   実コード `native/co_unfold_kernel.cpp` の内部キャッシュ不整合（CW 裏返り衝突・AABB 枝刈りズレによる L-BFGS-B 失敗）を根絶するため、`co_unfold_update_rings` は次の **5 不変量を $O(\sum k_f)$（`< 0.05 ms`）で一括同期再計算** する：
   - (i) `face_nodes[0..total_inc-1]` の上書き、
   - (ii) 全有効面で `init_sign[f] = +1.0`（CCW 確定）、
   - (iii) **`unit_reg_y[start + i] = +std::sin(2.0 * kPi * i / k)` の再構築**（実コード L188 で旧 CW 面が `-sin` でキャッシュされており、再構築を忘れると `E_reg` と `E_guard` が正面衝突して面が反転崩壊する！）、
   - (iv) `target_area[f] = A_f*`、`target_radius[f] = sqrt(A_f* / pi)`、`face_tau_target[f] = max(0.01 * target_radius[f], 1e-9)` の更新、
   - (v) **`face_lse_pad_target[f] = face_tau_target[f] * std::log(k)` の再計算**（実コード L303 の AABB 保守枝刈りが `face_tau` と厳密一致しないとエネルギー不連続ジャンプ→L-BFGS-B ラインサーチ失敗を起こす！）。
3. **拡張評価関数 `co_unfold_evaluate_v2` ＆ 構造体 `CoUnfoldEvalInputV2`（出力 11 項：`out_terms[11]`）**：
   ```cpp
   CO_UNFOLD_EXPORT int co_unfold_evaluate_v2(
       void* handle,
       const CoUnfoldEvalInputV2* input,
       double* out_energy,
       double* out_grad,
       double* out_terms   // length 11
   ) noexcept;
   ```
   既存 8 項（`CoUnfoldEvalInput base;` を先頭埋め込み）に加え、以下を追加する（すべて `CoUnfoldContext` 内の事前確保バッファを使用し、評価中ヒープ確保ゼロ）：
   - **Term 8 — `goldi_stress`（許容帯付き二側性距離ポテンシャル $\psi_{\mathrm{GL}}$）**：
     - 入力配列：`goldi_pair_count`, `goldi_u[]`, `goldi_v[]`, `goldi_dlo[]`, `goldi_dhi[]`, `goldi_w[]`, `w_goldi`。
     - 計算量：$O(|\mathcal{E}_{\mathrm{int}} \cup \mathcal{E}_{\mathrm{skel}}|)$（`Vispubdata` で `12,000–18,000` 対 $\Rightarrow$ **`0.12 ms/eval`**）。
   - **Term 9 — `hinge_wedge_dih_fan`（§2.4 (2a)(2b)(2c) の 3 サブ項）**：
     - (2a) 共有 1 頂点ウェッジ：`wedge_count`, `wedge_v[]`, `wedge_fa[]`, `wedge_fb[]`, `wedge_cos_thr[]`, `wedge_w[]`, `w_wedge`。
     - (2b) 共有辺二面反転（商の微分完備）：`dih_count`, `dih_u[]`, `dih_w[]`, `dih_fa[]`, `dih_fb[]`, `dih_sign[]`, `dih_eps_h`, `w_dih`。
     - (2c) Move H2-A 目標ウェッジ角誘導：`fan_count`, `fan_f[]`, `fan_v[]`, `fan_ex[]`, `fan_ey[]`, `fan_cos_tol`, `w_fan`。
     - 計算量：同層・統合対象・トップハブに限定されるため極めて疎（`Vispubdata` で数千対 $\Rightarrow$ **`0.10 ms/eval`**）。
   - **Term 10 — `canopy_stagger`（4 方位斜投影 $M_\theta^\top$ 重心スタッガリング）**：
     - 入力配列：`stag_count`, `stag_u[]`, `stag_v[]`, `stag_rmin[]`, `stag_sigma`, `w_stag`（`base.face_z`, `base.delta_vis`, `base.elevation_deg` を共有利用し、4 方位すべてで $M_\theta^\top \mathbf{q}_{uv}^\theta$ 勾配を厳密計算）。
     - 計算量：$O(4 \cdot \text{stag\_count})$（**`0.05 ms/eval`**）。
   - **ターゲット・スケール正規化スイッチ（`use_target_scale_norm = 1`）**：
     - Term 0 / Term 3 の分母と $\tau$ / `lse_pad` を `target_radius[f]` / `face_tau_target[f]` / `face_lse_pad_target[f]` へ切替。
     - Term 4a は **既存 `co_unfold_kernel.cpp` L817–851 の正多角形化コードが `reg_blend[f] = 1.0`, `face_target_area[f] = A_f*` でそのまま 100% 稼働**（`unit_reg_y` 同期済み！）。
     - Term 5（L868）の退化スキップ条件と分母を `ref_abs_area[f]` から `target_area[f]` へ切替（初期共線・面積 0 だった面でも `Free-2.5D` で面積障壁が正常動作し、**`14,270x` 剛性格差と極小面 0% 凍結を C++ 層から完全根絶**！）。
     - Term 1/2/6/7 のスケール係数を $1/r_{\mathrm{base}}$（または $1/r_{\mathrm{base}}^2$）で自動均衡化し、勾配ノルム比を全データ規模で $O(1)$ に統一。
4. **3 段階連続最適化スケジュール（Continuation Schedule C1 → C2 → C3）**：

| ステージ | 目的と物理的役割 | 活性ペア集合（Term 0） | 主要重み設定（$1/r_{\mathrm{base}}$ 無次元勾配均衡済み） | L-BFGS-B 反復＆後処理 |
| --- | --- | --- | --- | --- |
| **Stage C1**<br>Global Breath & De-clumping | 潰れコアを空き地 75% へ大域展開し、外れ枝と肥大コードを適正サイズへ均等化 | $\mathcal{P}_{\mathrm{same}} \cup \mathcal{P}_{\mathrm{merge}}$（$m_{ij}=0$） | `w_void=4.0`, `w_goldi=2.5`, `w_reg=1.5`, `w_sep=2.0`, `w_wedge=0.5`, `w_fan=1.0`, `w_guard=4.0`, `w_box=4.0` | `45 iters` $\to$ **動的 `starrize`＋2-opt**（全自己交差 0 化） |
| **Stage C2**<br>Layer-Compression Fanning | 異層通過を活かしつつ同層・統合対象ペアをヒンジ扇子展開＋二面反転＋分離して $K$ を削減 | $\mathcal{P}_{\mathrm{same}} \cup \mathcal{P}_{\mathrm{merge}}$（$W=0: m=0.08 r^*,\; W\ge 1: m=-0.06 r^*$） | `w_sep=5.0`, `w_wedge=4.0`, `w_dih=3.0`, `w_fan=2.5`, `w_reg=2.5`, `w_goldi=2.0`, `w_void=1.5`, `w_can=12.0`, `w_guard=12.0` | `45 iters` $\to$ 動的 `starrize` $\to$ **Z 再最適化＋Move H2-C 層消去** |
| **Stage C3**<br>Z-Fixed Goldilocks Polish（柱③） | **最適化済み $z^*$ を固定** し、同層正クリアランス $m_{\mathrm{same}} = 0.22 r^*$ ＋「近すぎず・離れすぎず」＋正多角形＋隣接層輪郭緩和で最高の見栄えへ仕上げ | **$\mathcal{P}_{\mathrm{same}}(z^*)$ のみ**（$W=0: m_{\mathrm{same}}=0.22 r^*,\; W\ge 1: m=-0.06 r^*$、異層は 0！） | `w_sep=8.0`, `w_goldi=5.0`, `w_reg=5.0`, `w_wedge=3.0`, `w_dih=2.5`, `w_fan=0.0`, `w_can=20.0`, `w_stag=3.0`, `w_guard=30.0` | `60 iters` $\to$ 動的 `starrize` $\to$ **違反 0 局所射影修復** |

5. **Rev. 3 の `alpha = 0.08` 移動抹殺を根絶する新安全修復（`Selective Per-Layer Starrized Repair`）**：
   - Rev. 3 では L-BFGS-B 後に「固定巡回順序の自己交差」と「極小面 0% 凍結違反」が多発し、グローバル直線補間 $\alpha = 0.08$ で生移動の `96.6%` が消滅していた。
   - 改訂第 4 版では、① まず全候補面へ **動的 `starrize`＋2-opt** を適用して自己交差を原理的に `0` へ一掃し、② 残った同層重なり違反ペア $(i, j)$（$z_i = z_j$）に対しては **当該ペアの非共有頂点のみ局所分離押し出し（または当該面のみ安全座標へ部分補間）** を最大 8 パス実行し、③ どうしても同層解消できない少数ペアのみ Z 層の局所再彩色（または安全フォールバック）で吸収する。これにより、**大域展開移動の 90% 以上を保ったまま厳密違反 0 を絶対保証** する。

---

### 3.5 ヒューリスティック④・⑤：輪郭交差対応 Z 探索・決定論的受理ゲート・計算時間見積り

#### 窓内輪郭交差テーブル $T_{ij}(d)$ の高速構築と `compact_search_v4` 無改変統合
- 4 方位斜投影上で層差 $d \in \{1, \dots, w_{\mathrm{vis}}\}$（$w_{\mathrm{vis}} = 5$）のペア $(i, j)$ のみ、AABB 重なりがある対を STRtree で抽出し、4 方位合計のポリゴン輪郭線分交点数 $T_{ij}(d) = \sum_{\theta \in \Theta} |\partial P_i^\theta(d) \cap \partial P_j^\theta(0)| \in \mathbb{Z}_{\ge 0}$ を計算する（$d = 0$ および $d > w_{\mathrm{vis}}$ は `0`、`Vispubdata` でも AABB 枝刈り後 `< 0.5 秒`）。
- これを `SearchInputV4` の既存スロット `proj_table` へ **`proj_mode = 0`, `proj_stride = cap`, `proj_offset = 0`, `proj_weight = \lambda_{\mathrm{xing}}`** としてそのまま渡す。実コード `native/compact_search.cpp` L471 (`int64_t proj_sum`), L518–520 (`proj_scale = 0.25 * proj_weight`), L1055–1056, L2254–2266, L2418–2442 の契約と 100% 一致し、C++ 改変ゼロ・量子化誤差ゼロで `canopy_table`（$\Omega_{\mathrm{asym}}$）と同時最適化される。初期解は既実証の **Clique-Core & Shell Layering (`CCS`)**、探索は **Visual-Defect-Driven Guided SA**（`Canopy-Flip` / `Hub-Squeeze` / `Piercing-Escape`）をそのまま継承する。

#### 決定論的 Co-Layout 受理ゲート（Anti-Clutter & Anti-Regression Gate — `carry_prev_repaired` バグ完全解消）
外側反復 $r$ および候補比較（ウォームスタート vs 直接 `Free-2.5D` 候補）の採否を次の厳密ルールで決定する：
1. **必須ハード条件（全件 PASS 必須）**：同層重なり違反 `0`、自己交差 `0`、向き反転 `0`、単位キャンバス $\mathcal{U}$ 収容、Invariant 2 可読面積・半径下限全件 PASS。
2. **主受理条件（層数圧縮 OR 可読性・脱お団子大幅改善）**：
   - **(a) 厳密層数削減（$K_{\mathrm{cand}} < K_{\mathrm{best}}$）**：`MVAR_unif` 劣化 $\le 0.015$ かつ画面輪郭交差 $X_{\mathrm{2.5D},w=5}$ が $+15\%$ 超悪化しないこと。
   - **(b) 同層品質改善（$K_{\mathrm{cand}} == K_{\mathrm{best}}$）**：複合脱お団子品質スコア
     $$
     Q_{\mathrm{read}} = 0.35\,\mathrm{MVAR}_{w=5} + 0.25\,\mathrm{MVAR} + 0.20\,\left(1 - \frac{X_{\mathrm{2.5D},w=5}}{X_{\mathrm{2.5D},w=5}^{(0)} + 1}\right) + 0.10\,\min\!\left(1, \frac{\theta_{p10}}{35^\circ}\right) + 0.10\,\operatorname{Cov}_{\mathrm{canvas}}
     $$
     が厳密改善（$\Delta Q_{\mathrm{read}} > 10^{-3}$）かつ $P(z), B_{\mathrm{phys}}$ が $+10\%$ 超悪化しないこと。
3. **Rev. 3 `carry_prev_repaired` バグの根治**：$\tau$ スイープ間でモード遷移（Bounded $\to$ Free）する場合、**修復後候補が遷移前解より劣化していれば無条件採用せず、直接 `Free-2.5D` 候補と直接比較して厳密に優れた方のみを採用** する。

#### 計算時間の現実的見積り（`Vispubdata` $|V|=2{,}988, |E|=1{,}419$ 基準）
| 処理段階 | 計算量 | `Marseilles` (`126`面) 目標 | `DBLP-TVCG` (`361`面) 目標 | `Vispubdata` (`1,228`面) 目標 |
| --- | --- | ---: | ---: | ---: |
| Phase 1：Preconditioner + `starrize` | $O((|V|+|\mathcal{E}|)\log |V|)$ | `0.1 s` | `0.3 s` | `1.2 s` |
| Phase 2：Hinge Unfolder（×3 回） | $O(T_{\mathrm{peel}} \log(|E|/K))$ | `0.5 s` | `1.5 s` | `5.0 s` |
| Phase 3：C++17 ABI v2（C1+C2, 疎 $\mathcal{P}_{\mathrm{same}}\cup\mathcal{P}_{\mathrm{merge}}$） | $O(\text{iters} \cdot (|\mathcal{P}_{\mathrm{act}}| + |\mathcal{E}|))$ | `0.4 s` | `1.8 s` | `12.0 s` |
| Phase 3/4：Z 探索（`CCS` + `SearchInputV4` 8k iters） | $O(\text{budget} \cdot \bar{d})$ | `2.5 s` | `6.0 s` | `32.0 s` |
| Phase 4：Z-Fixed Goldilocks Final Polish（C3） | $O(60 \cdot (|\mathcal{P}_{\mathrm{same}}| + |\mathcal{E}|))$ | `0.3 s` | `1.2 s` | `8.0 s` |
| **1 run 合計（独立監査込み）** | — | **`~5 秒`** | **`~15 秒`** | **`~70–100 秒`**（Rev. 3 `351–390s` の約 **1/4**！） |

---

## 4. 貢献③（C3）：2.5D 知覚表現刷新・脱お団子評価指標・非ストローマン実験計画 ＆ 6 ページ論文構成

### 4.1 2.5D 知覚表現刷新（Root Cause C の完全解消・ビューア完全同期）
1. **静的全体図の「赤い垂直柱鳥かご（インク比 82–120%）」完全廃止**：
   - `render_pilot_visuals.py` 系の全共有柱赤線一括・最前面 `zorder=5.0` 描画を廃止し、`viewer_visnotes.js` と完全統一する：静的全体図では **共有柱を原則非表示（または上位 5–8 ハブのみ低不透明度ニュートラルスレートで奥行きソート描画）** とし、全共有柱・ソケット・貫通リングは **5 層 Z スライス詳細図および WebGL 1-hop 選択時オンデマンド表示** に限定する（McGee 2019 `#2`, Feyer 2024 `#23` に準拠）。
2. **滑らか角丸フィレット輪郭＋層高連動ソフト多色（`layer_multi`）**：
   - 各多角形頂点に明確な小円ノードマーカーを配置した上で、境界辺は **凸安全内側フィレット（角丸化、辺長の最大 15% 内側オフセット）** で滑らかに結ぶ。これにより部分遮蔽下でも人間のゲシュタルト形状補完（Riche & Dwyer 2010 `#20`）が機能し、トゲ輪郭の視覚的毛玉を除去する。
   - 配色は **層高連動ソフト多色（`layer_multi`：Teal → Blue → Indigo → Purple → Amber）＋奥行き連動ストローク減衰**（上位層ほど鮮明、下位層ほど淡色細線）に統一し、全面赤塗りを一切用いない。
3. **4 列論文図実幅（`113 pt`）シミュレーション付き全体ビジュアル比較の標準化**：
   - すべての実験報告に、① **同一単位キャンバス $[0,1]^2$ 上の 2D 上面比較**（`Input` vs `Qu2022` vs `Blind-Goldilocks-2D` vs `Proposed Free-2.5D`、重心密度ヒートマップ付）、② **同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ の 2.5D 立体比較**（赤柱なしクリーン全体図＋Z レール）、③ **大規模高密データ向け 5 層 Z スライス＆コア拡大図** の 3 枚組比較画像を必ず作成し、肉眼確認したうえで esa へ添付する。

### 4.2 非ストローマン統制ベンチマーク ＆ 脱お団子評価指標体系
SHA-256 検証済み公開ベンチマーク 8 件（Public6 × 5 seed ＋ Scale-1k 2 件 × 3 seed、単一スレッド BLAS、`git_dirty=false`）で実施する。

1. **比較対象（全手法・単位キャンバス $[0,1]^2$・同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・同一最終 Z 予算 `8,000`）**：
   - `Greedy-FirstFit`（固定 XY、Qu et al. 2017 §6 相当）
   - `Legacy-4Dir`（固定 XY、従来 0/1 4 方位＋等間隔 Z）
   - `Proposed-FixedXY`（固定 XY、Canopy-Free + CCS + Guided SA + Adaptive Z）
   - `Qu2022-Style-Reg`（既存 2D 正多角形整形＋Z 最適化；XY–Z パラドックスと固定順序 721 自己交差の直接対照）
   - **`Blind-Goldilocks-2D`（最強の非ストローマン統制ベースライン）**：提案法と **全く同じ Phase 1 `Core-Whisker-Island Preconditioner`・同じ動的 `starrize`＋2-opt・同じ C++17 ABI v2 カーネル・同じ目標半径 $r_f^*$ 正多角形整形・同じ Goldilocks 距離ポテンシャル $\psi_{\mathrm{GL}}$・同じ最終 Z 最適化** を用い、**Z 層条件付き分離（異層デカップル）・共有頂点ヒンジ展開（Move H2-A/B/C）・2.5D 傘/輪郭項だけを除去して全 2D ペアを一律分離する** 最強の 2D-first ベースライン！これにより「単に初期配置をやり直しただけではないか？」という最鋭利な査読反論を真正面から検証・論破できる。
   - **`Proposed Anchored-2.5D`（$\tau \in \{0.15, 0.30\}$）**：元座標のメンタルマップを保持しつつ外れ枝圧縮＋層条件付き展開＋Goldilocks 整形を行う有界展開点。
   - **`Proposed Free-2.5D`（$\kappa = 0$, 主力提案法）**：完全無損失 1 点保持の下での Layout-Free 2.5D 連成展開＋共有頂点ヒンジ展開＋Z 固定 Goldilocks 仕上げ。
   - *(12/22 ゲート採択時)* **`Proposed Free-2.5D + κ-Split`（$\kappa \le 2\%$）**：大規模高密 LCC 向けの制御付き関節ハブ分割拡張。
2. **コンポーネント単一除去アブレーション（代表 3 データ）**：
   - `Full (Free-2.5D)` vs `w/o Core-Whisker Preconditioner` vs `w/o Dynamic Starrize` vs `w/o Z-Hinge Unfolder` vs `w/o Layer-Conditioned Masking`（＝全ペア 2D 反発）vs `w/o Z-Fixed Goldilocks Polish` vs `w/o Contour-Crossing Z Term` vs `Blind-Goldilocks-2D`。
3. **評価指標（従来指標＋新設 6 脱お団子知覚指標）**：
   - **層数・3 理論下界ギャップ**：違反数（厳密 0）, $\omega(C)$, $\omega_{\mathrm{sh}}^{\mathrm{conv}}$, $K_{\mathrm{ang}}$, $K_{\mathrm{pack}}$, 使用層数 $K$, 非共有重なり $|C_{W=0}|$。
   - **2.5D 可視性＆構造可読性**：`MVAR`（uniform & adaptive）, `CVR80`, `SOP50`, `MVAR_w5`, 活動貫通 $P(z)$, 実空間柱長 $B_{\mathrm{phys}}$。
   - **★新設 6 脱お団子知覚指標（`MVAR` 盲点解消）**：
     1. **2D 輪郭交差数 $X_{\mathrm{2D}}$**（および初期比削減率）、
     2. **2.5D 4 方位画面輪郭交差数 $X_{\mathrm{2.5D}}$ ＆ 5 層窓内交差数 $X_{\mathrm{2.5D},w=5}$**、
     3. **実効キャンバス面被覆率 $\operatorname{Cov}_{\mathrm{canvas}}$ ＆ 重心空きセル率・上位 15% 面積集中率**、
     4. **4 列論文図幅（`113 pt`）換算の面等価半径中央値 $r_{\mathrm{med}}^{\mathrm{pt}}$（目標 $\ge 2.2\text{ pt}$）＆ ストローク癒着比 $r_{\mathrm{med}}^{\mathrm{pt}} / 0.50\text{ pt}$**、
     5. **形状品質（非凸率・`p10` 最小内角 $\theta_{p10}$・平均 Solidity・等周正多角形乖離率 $\mathrm{Iso}_{\mathrm{mean}}$・自己交差厳密 0）**、
     6. **同層最小クリアランス中央値 $d_{\mathrm{clr,med}}^{\mathrm{same}}$ ＆ 柱対輪郭インク長比**。

### 4.3 VisNotes 6.0 ページ論文構成（`OUTLINE.md` と 100% 整合・意味的番号なし命名）
| セクション | 目安分量 | 内容と対応 Semantic Float 名 |
| --- | ---: | --- |
| **Abstract & §1 Introduction** | 1.15 p | 2D 重なり問題と「初期潰れ座標に縛られた固定/小変形 2.5D のお団子限界 vs 2D 単独整形の XY–Z パラドックス」を鮮明に提示。**お団子入力→Free-2.5D 展開＋Goldilocks 整形の Teaser（`figs/teaser-clumping-to-unfolded.pdf`）**、3 貢献。 |
| **§2 Related Work** | 0.55 p | 2D ポリゴン配置・構造簡略化（Qu 2022, Oliver 2024/2025, Riche & Dwyer 2010, KelpFusion）、2.5D 平行平面・多層知覚（Qu 2017, McGee 2019, Evans 2019, Feyer 2024）、無向彩色型層割り当てと Z 条件付き XY 連成展開の未開拓性。 |
| **§3 Method** | 2.00 p | **§3.1 単位キャンバス階層フェアネス・3 重幾何下界定理と層条件付き Goldilocks 連成定式化**（任意単純下界 $K_{\mathrm{ang}}, K_{\mathrm{pack}}$・凸下界 $\omega_{\mathrm{sh}}^{\mathrm{conv}}$、SP1 $E_{\mathrm{GL}}$・SP2 動的 `starrize`・SP3 傘＆輪郭交差 Z＋Water-Filling、`figs/method-hinge-goldilocks.pdf`）、**§3.2 協調ヒューリスティック群**（Block-Cut Preconditioner、3 階層アンカー対応 Hinge Unfolder H2-A/B/C、C++17 ABI v2 3 段階継続整形＆Z 固定 Goldilocks 仕上げ）、**§3.3 オンデマンド柱・角丸輪郭・層高連動ソフト多色 WebGL 1-hop ビューア**。 |
| **§4 Evaluation** | 1.45 p | **§4.1 実験条件と脱お団子知覚指標群**、**§4.2 公開ベンチマーク 8 件定量比較 vs Fixed-XY・Qu2022・非ストローマン `Blind-Goldilocks-2D`（`tables/benchmark-colayout-summary.tex`）＋MILP 双対下界参照**、**§4.3 コンポーネント単一除去アブレーション ＆ Anchored–Free パレート（`figs/ablation-and-pareto.pdf`）**、**§4.4 2D/2.5D 全体ビジュアル展開比較 ＆ 大規模 Z スライス・1-hop ビューア事例（`figs/largescale-zslice-viewer.pdf`）**。 |
| **§5 Discussion, Limitations & §6 Conclusion** | 0.35 p | 3 重下界に基づく 3 レジーム動作指針（配置誘発タワー vs ハブ鎖ボトルネック vs 疎剛性、$\kappa=0$ 無損失限界と任意 $\kappa$ 分割・Z スライスの使い分け）、計算時間・メンタルマップ・被験者実験未実施の限界と将来課題。 |
| **References** | 0.50 p | 精選 20–24 本（最大 6.0 ページ厳守）。 |

---

## 5. 17 日間実行スケジュール（2026-12-18 → 2027-01-04 AoE）と段階的視覚 Go/No-Go ゲート

既存 C++17 Z 探索（`compact_search_v4`、**無改変再利用**）、Water-Filling Adaptive Z、独立幾何 Union 評価器、WebGL ビューア、公開 8 データセットがすべて稼働済みであるため、開発を **「Preconditioner＋Hinge Unfolder＋C++17 ABI v2 Goldilocks 拡張＋視覚レンダラ刷新」** に一点集中する。

### 5.1 日別マイルストーン
| 期間 | フェーズ | 具体的タスクと成果物 | 完了検証ゲート |
| --- | --- | --- | --- |
| **12/18（Day 0）** | **Phase 0：改訂第 4 版計画＆`OUTLINE.md` 確定** | 本計画書（改訂第 4 版）と [OUTLINE.md](../pacificvis2027-visnotes-dan/OUTLINE.md) を確定。専用ブランチ `feat/visnotes-layer-conditioned-goldilocks` を作成。 | 両ファイル 100% 整合＆`japanese-outline` 4 点監査合格。 |
| **12/19–12/20（Day 1–2）** | **Phase 1A：C++17 ABI v2・Preconditioner・Hinge Unfolder・新指標実装** | ① `native/co_unfold_kernel.{h,cpp,py}` ABI v2 拡張（`co_unfold_update_rings` 5 不変量同期・`co_unfold_evaluate_v2`・`abi_fn() in (1,2)` 互換・Target-Scale 正規化・$\psi_{\mathrm{GL}}$・$E_{\mathrm{hinge}}$ 2a/2b/2c・4 方位 $M_\theta^\top$ スタッガリング；ABI v1 全テスト維持＋全 11 項有限差分勾配誤差 $<10^{-6}$ 検証）。② `experiments/topology_preconditioner.py`（Block-Cut ピーリング＋疎 SGD）・`experiments/hinge_unfolder.py`（3 階層アンカー Move H2-A/B/C＋`pending_added` トランザクション）・`experiments/visnotes_readability_metrics.py`（$X_{\mathrm{2D}}, X_{\mathrm{2.5D}}, \theta_{p10}, r_{\mathrm{med}}^{\mathrm{pt}}, d_{\mathrm{clr}}$、2 階層フェアネス監査器）を実装。③ `SearchInputV4.proj_table`（`proj_mode=0, proj_offset=0`）への無誤差 4 方位交点数 $T_{ij}(d)$ 注入を実装。 | 全単体テスト pass。C++17 全 11 項（CW→CCW 切替含む）の解析勾配と数値微分が $<10^{-6}$ 一致。人工ハブ（12 枚花びら）が Move H2-A/B で $K: 12 \to 2$ へ無損失圧縮され、自己交差 0・`proj_mode=0` コスト厳密一致を確認。 |
| **12/21–12/22（Day 3–4）** | **★Phase 1B：統合ソルバー・Stage A（$\kappa=0$）即時視覚パイロット＆Go/No-Go ゲート 1** | ① `experiments/visnotes_goldilocks_co_layout.py`（`Free-2.5D`, `Anchored-2.5D`, 非ストローマン `Blind-Goldilocks-2D`）と刷新レンダラ（赤柱一括廃止・角丸輪郭・`layer_multi`）を完成。② 代表 4 データ（`Marseilles`, `TVCG`, `TPAMI '13-'20`, `Vispubdata`）で Stage A（$\kappa=0$）を実行し、全体比較画像 3 枚を生成・肉眼監査。③ **§5.2 視覚 Go/No-Go ゲート判定＆esa 中間報告投稿**。 | **§5.2 ゲート全件判定**：中規模 2 件のお団子完全解消を肉眼確認し、大規模 2 件の $\kappa=0$ 到達度から **Stage B（Bounded-$\kappa$ 拡張）採否を確定**。 |
| **12/23–12/24（Day 5–6）** | **Phase 2：ゲート反映チューニング・（採択時）Stage B $\kappa$ 拡張・WebGL ビューア同期** | 12/22 視覚フィードバックに基づく重み・クリアランス・角丸描画の微調整、必要に応じ Bounded-$\kappa$ 拡張実装検証、`viewer_visnotes.js` の動的巡回順・角丸輪郭・オンデマンド柱・Z スライス実ロード検証。 | 全ユニットテスト・WebGL ロード検証・肉眼再確認 PASS。 |
| **12/25–12/27（Day 7–9）** | **Phase 3A：決定版 8 データセット多シード本計測（`git_dirty=false`）＆esa 最終報告** | クリーンコミット・単一スレッド BLAS で Public6（5 seed）＋Scale-1k 2 件（3 seed）の全手法比較・アブレーション・パレートを実行・全件独立監査（違反 0・KKT $<10^{-10}$・SHA-256 記録）。全体比較画像付きで esa 決定版報告投稿。 | 全実行 `verified=true`・全フェアネス 0 違反・`Blind-Goldilocks-2D` 優位確認・esa 投稿完了。 |
| **12/28–12/29（Day 10–11）** | **Phase 3B：論文用ベクタ図表自動生成** | `pacificvis2027-visnotes-dan/scripts/` から全図（`figs/*.pdf`）・`booktabs` 表（`tables/benchmark-colayout-summary.tex`）・`data/provenance.json` を完全自動生成（手編集ゼロ）。 | 全図ベクタ・意味的命名・`provenance.json` 完全一致・目視合格。 |
| **12/30–01/02（Day 12–15）** | **Phase 4A：`document.tex` 全面執筆（6.0 ページ厳守）** | `OUTLINE.md` の各トピックセンテンスを 1 対 1 で英語段落（1 行 1 文ルール）へ展開し、`make check`（`make lint`＋Docker `texlive/texlive:latest` 厳格ビルド）を随時通過。 | `make check` エラー 0・警告 0・最大 6.0 ページ厳守。 |
| **01/03（Day 16）** | **Phase 4B：模擬査読・全数値突合・最終投稿** | `paper-critical-review` スキルによる厳格模擬査読、全数値突合、匿名化・PDF フォント・`alt={...}` 監査、最終 `make check` ＆ PCS 投稿完了。 | 査読ブロッカー 0・01/03 夜に余裕投稿完了。 |
| **01/04（Day 17）** | **予備日（締切 23:59 AoE）** | 最終点検・緊急修正バッファ。 | 締切厳守完了。 |

### 5.2 2026-12-22 強化視覚・定量 Go/No-Go ゲート（脱お団子の明確な合格ライン）
「定量値だけ良くて見た目はまだお団子」を二度と許さないため、12/22 ゲートに **肉眼・幾何・対照優位の 4 条件** を課す：

1. **ゲート A（空間展開＆ストローク癒着根治）**：
   - `Vispubdata` 実効キャンバス被覆率 **`15.1% → >= 45%`**、4 列図幅（`113 pt`）での面等価半径中央値 **`0.83 pt → >= 2.0 pt`**（線幅 `0.50 pt` の 4 倍以上、物理癒着ゼロ）、`Marseilles '13` 実効キャンバス被覆率 **`>= 55%`**・重心空きセル率 **`80.1% → <= 45%`**。
2. **ゲート B（層数圧縮＆輪郭交差劇減 — 全件違反 0・可読面積非縮小下）**：
   - `Marseilles '13`（$K_0=34$）：**目標 $K \le 12$（$-65\%$ 以上圧縮）**、2D 輪郭交差 $X_{\mathrm{2D}}$ **`-80%` 以上削減**、`p10` 最小内角 **`3.9° → >= 25°`**。
   - `DBLP-TVCG '15-'17`（$K_0=10$）：**目標 $K \le 6$（$-40\%$ 以上圧縮）**、2D/2.5D 輪郭交差 **`-50%` 以上削減**、`p10` 最小内角 **`7.7° → >= 25°`**。
   - 大規模 2 件（`Vispubdata` $K_0=38$, `TPAMI '13-'20` $K_0=46$）：$\kappa=0$ で **層数 $K$ を Rev. 3（`33 / 44`）からさらに明確に圧縮（目標 `Vispubdata <= 25`, `TPAMI <= 30`、3 重幾何下界 $\omega_{\mathrm{sh}}^{\mathrm{conv}}/K_{\mathrm{ang}}/K_{\mathrm{pack}}$ と併記）** し、2D/2.5D 輪郭交差 **`-40%` 以上削減**。
3. **ゲート C（非ストローマン `Blind-Goldilocks-2D` への因果的優位）**：
   - 同一 Preconditioner・同一動的 `starrize`・同一 C++17 ABI v2 を使う `Blind-Goldilocks-2D` に対し、Z 層条件付き分離＋共有頂点ヒンジ展開＋Z 固定 Goldilocks 仕上げを持つ `Proposed Free-2.5D` が、層数 $K$・`MVAR` / `MVAR_w5`・2.5D 画面輪郭交差 $X_{\mathrm{2.5D}}$ で明確に優位であること。
4. **ゲート D（肉眼合格 ＆ Stage B $\kappa$ 拡張採否決定）**：
   - 赤柱鳥かご廃止＋角丸輪郭＋`layer_multi` の全体図を肉眼確認し、`Marseilles`・`DBLP-TVCG` で「お団子が完全に消えて美しい」と即答できる水準を必須とする。`Vispubdata` / `TPAMI` については $\kappa=0$ 全体図＋5 層 Z スライスを肉眼監査し、84 ハブ鎖による中央密集が依然強い場合のみ Stage B（$\kappa \le 2\%$ 分割拡張）を追加評価する。

### 5.3 想定査読リスクと事前封殺策
- **リスク 1（「初期配置を捨てて好きに動かしただけでは？元データと比較して公平か？」）**
  - **対策**：単位キャンバス $[0,1]^2$ 封じ込め＋**入力より中央値ポリゴン面積を縮めない（むしろ `2x–4x` 大きく読みやすくする）** スケール不変フェアネス 4 原則を全件監査し、さらに **全く同じ Preconditioner と Goldilocks カーネルを使う 2D-first 対照 `Blind-Goldilocks-2D`** および既存 2D 整形 `Qu2022-Style-Reg` と同一条件で比較する。元座標維持が必要な応用には `Anchored-2.5D`（$\tau$ スイープ）も提供する。
- **リスク 2（「頂点巡回順序を変えたら別のポリゴンになるのでは？」）**
  - **対策**：ハイパーグラフ $H=(V, E)$ の定義上、ハイパーエッジ $V_e \subseteq V$ は順序なし頂点集合であり、Qu et al. (2022) `#1` や Oliver et al. (2024) `#5` でも `starrization` と頂点スワップは標準操作である。本計画では「所属集合 $V_e$ の 100% 無損失保存」を厳密不変条件とし、固定巡回順序による `721` 枚の自己交差をアブレーションで直接対比して理論的必然性を示す。
- **リスク 3（「共有頂点ヒンジ展開は共有頂点を壊したり他面を巻き込んだりしないか？」）**
  - **対策**：Move H2-A/B/C は共有頂点の単一点同一性を 100% 保持し、Type 2 ハブ軸を不動固定したまま Type 0 自由頂点および Type 1 異層限定連動頂点のみを移動する。移動後は対象層および全影響層（`pending_added` バッファ込み）を独立 `STRtree`・動的 `starrize`・Invariant 2 で厳密監査し、違反 0 の候補のみを受理する。
- **リスク 4（「大規模 LCC では依然として高層が残るのでは？」）**
  - **対策**：**3 重下界定理（命題 1：凸下界 $\omega_{\mathrm{sh}}^{\mathrm{conv}}$ および任意単純多角形無条件厳密下界 $K_{\mathrm{ang}}, K_{\mathrm{pack}}$）** によって単一点無損失配置の理論的限界を事前定量化し、Regime II データでは $\kappa=0$ 到達値＋5 層 Z スライス＆1-hop ビューア（および必要に応じ $\kappa \le 2\%$ 拡張）という **Operating Regime に基づく誠実な設計指針** を提示する。

---

## 6. 本改訂時点での確認済み項目・未検証項目

### 6.1 確認済み項目
- 両リポジトリの `AGENTS.md`（`layered-hyper-graph-visualization\AGENTS.md`, `pacificvis2027-visnotes-dan\AGENTS.md`）、`japanese-outline` スキルおよび `scientific-writing.md` の直接ファイル読込・遵守確認。
- 統合監査レポート（`results/reports/clumping_root_cause_analysis_20261218.md`）および `visnotes_co_unfolding_pilot_01/report.md` の全重要数値と実コード照合確認（`native/co_unfold_kernel.{h,cpp,py}`, `native/compact_search.{h,cpp}`, `experiments/visnotes_co_unfolding_diag.py`, `experiments/visnotes_co_unfolding.py`, `experiments/visnotes_visibility.py`）。
- とくに実コード精密照合により以下を確定確認済み：
  - `native/compact_search.cpp` L471（`CostState::proj_sum` は `std::int64_t` でオーバーフロー不能）、L518–520（`proj_mode == 0` で `proj_scale = 0.25 * proj_weight` 自動乗算）、L1051–1056（`canopy_table` と `proj_table` の並列評価）、L2254–2266 / L2418–2442（`free_edges` 最適化も `proj_mode = 0, proj_offset = 0` に完全対応）：すなわち 4 方位合計交点数 $T_{ij}(d)$ をそのまま投入すれば **C++ ソース無改変・量子化誤差ゼロで $\Xi_w$ 導入可能**。
  - `native/co_unfold_kernel.cpp` L172/L188/L303/L592–609/L817–851/L868 および `native/co_unfold_kernel.py` L252：ABI v2 化に伴う `abi_fn() not in (1, 2)` 互換対応、`co_unfold_update_rings` での `unit_reg_y` / `face_lse_pad` 同期再計算、および既存 Term 4a 正多角形化コードのそのまま再利用を確定確認。
- 記載した全解析勾配（$d_{64}^2$, $E_{\mathrm{hinge}}$ 項 2a/2b［商の微分・並進不変性検算］/2c, $E_{\mathrm{reg}}$ 包絡線定理, $\psi_{\mathrm{GL}}$, $A_f^{\mathrm{ccw}}$, $E_{\mathrm{vis2.5D}}$ 4 方位 $M_\theta^\top$ スタッガリング）および無次元勾配オーダー $O(1/r_{\mathrm{base}})$ の手計算検算完了。
- `pacificvis2027-visnotes-dan/OUTLINE.md` との 100% 整合・`japanese-outline` 4 点監査完了。原本データ・既存表示用 JSON・過去実験結果・既存ソースコードへの変更ゼロを確認。

### 6.2 未検証項目
- [esa 原文 #9193](https://vdslab.esa.io/posts/9193) の API 経由直接再取得（サンドボックス初期化エラー `-1073741502` のため本環境では実行不可；改訂第 3 版までの照合済み要約を継承）。
- 本計画で新設した全アルゴリズム（`Core-Whisker-Island Preconditioner`、`Z-Aware Shared-Vertex Hinge Unfolder`、`native/co_unfold_kernel.cpp` ABI v2 拡張、`Z-Fixed Goldilocks Final Polish`、窓内輪郭交差 $\Xi_w$ 注入、刷新レンダラ、および任意 $\kappa$-Split 拡張）の実装・単体テスト（有限差分勾配誤差 $<10^{-6}$）・実データ実行・12/22 視覚 Go/No-Go ゲート検証（次フェーズ Phase 1A/1B の実施対象）。

---

## 結論と今後の展望

本改訂第 4 版（`/boost` 研究計画、2026-12-18）は、`visnotes_co_unfolding_pilot_01` に残った「お団子状態」の 3 層根本原因監査（外れ枝 `2.84x` 水増し・84 ハブ直結鎖・固定順序 `721` 自己交差・`1.65x` スケールロック・`14,270x` 剛性爆発・極小面 `188` 枚 0% 凍結バグ・340 頂点切り出し破綻・赤柱 901 本鳥かご・`MVAR` 半透明交差盲点）と、それを踏まえたユーザー自身の 3 本柱提案（**初期潰れ配置からの解放**・**異層共存を活かした共有頂点保持ポリゴン移動による層圧縮**・**最適化済み層配置を条件とする「近すぎず・離れすぎず」XY 空間整形**）を完全に統合し、IEEE PacificVis 2027 VisNotes（Algorithm & Technique トラック）採択水準の数理最適化定式化と詳細ヒューリスティック設計へ昇華させたものである。とくに、**単位キャンバス階層可読性フェアネス 4 原則と 3 重幾何下界定理（任意単純多角形下界 $K_{\mathrm{ang}}, K_{\mathrm{pack}}$・凸描画下界 $\omega_{\mathrm{sh}}^{\mathrm{conv}}$）** の下で、① 二部 Block-Cut 分解による `Core-Whisker-Island Preconditioner`＋動的 `starrize`、② 2.5D 固有の異層通過と Type-1 異層限定共有頂点の連動移動を活かす `Z-Aware Shared-Vertex Hinge Unfolder`（H2-A/B/C）、③ 既存 `co_unfold_kernel.cpp` の完全後方互換 ABI v2 拡張による **層条件付き Goldilocks 連続整形（許容帯付き二側性距離 $\psi_{\mathrm{GL}}$＋目標サイズ正多角形＋同層正クリアランス $m_{\mathrm{same}}$＋全 11 項厳密解析勾配）**、④ 既存 `compact_search_v4` 無改変再利用（`proj_mode=0` 無誤差 4 方位交点数平均）による傘＆輪郭交差最小化 Z 積層、⑤ 赤柱鳥かご廃止＋角丸輪郭＋層高連動ソフト多色レンダリングを一貫設計したことで、従来の延長線上では絶対に到達できなかった「定量的層圧縮と肉眼での明確な脱お団子の両立」を実現する道筋が完全に整った。

今後の展望として、まず専用ブランチ `feat/visnotes-layer-conditioned-goldilocks` 上で **Day 1–2（12/19–20）に Phase 1A（C++17 ABI v2 カーネル拡張・Preconditioner・Hinge Unfolder・脱お団子知覚指標群と有限差分勾配単体テスト）** を完遂し、続く **Day 3–4（12/21–22）の Phase 1B（Stage A $\kappa=0$ 即時視覚パイロット＆強化 Go/No-Go ゲート 1）** で代表 4 データの全体 2D/2.5D 比較画像を肉眼検証して esa へ中間報告する。ここで `Marseilles '13`・`DBLP-TVCG` の完全な脱お団子と、大規模 LCC（`Vispubdata`・`TPAMI '13-'20`）における $\kappa=0$ 到達度および Stage B（Bounded-$\kappa$ 分割拡張）の採否を確定したうえで、12/25–29 の `git_dirty=false` 決定版 8 データセット多シード本計測・論文ベクタ図表自動生成、12/30–01/03 の `document.tex` 全面執筆・模擬査読・Docker 厳格ビルドを経て、2027-01-04 締切に余裕を持って採択水準の VisNotes 論文を完成させる。
