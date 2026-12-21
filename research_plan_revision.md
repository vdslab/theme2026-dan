# PacificVis 2027 VisNotes に向けた研究計画（2026-12-17 抜本改訂版：Canopy-Free 2 段見栄え定式＋2 つの新ヒューリスティック）

本計画書は、**IEEE PacificVis 2027 VisNotes（締切：2027年1月4日 23:59 AoE、最大 6.0 ページ・参考文献込み、Algorithm & Technique トラック）** での採択を目指し、既存の C++17 高速探索基盤・公開 6 ベンチマーク・WebGL 1-hop ビューア・図生成パイプラインを土台に、論文の主軸を **「① 可視化ビジュアルの見栄えを直接高める独自 2 段最適化定式（Canopy-Free Layering ＋ Adaptive Z-Spacing）」** と **「② 幾何・視覚構造に特化した 2 つの新しいヒューリスティック（Clique-Core & Shell Layering ＋ Visual-Defect-Driven Guided SA）」** へ抜本的に再構成した実行計画である（[esa 報告 #9563](https://vdslab.esa.io/posts/9563)）。

> **着手前確認・ルール遵守事項（2026-12-17）**:
> - **esa 原文の確認状況**: [esa 原文 #9193](https://vdslab.esa.io/posts/9193) は API 経由で取得・全文確認済みであり、本計画書は同原文の方針・未決事項（Qu et al. 2017 §6 のベースライン位置づけ、根付き木手法からの撤退と実行可能性保存近傍＋$B+\alpha F$＋サンドイッチ定理の採用、XY–Z パラドックスの知見、`masuta.csv` の破損・公開制限懸念による公開データへの統一、3D 遮蔽批判への定量・ビューア応答）および既存資料（[研究概要](research_overview.md)、[スパン上下界の導出](docs/visnotes-span-bound.md)、現行ドラフト [document.tex](file:///c:/Users/shink/evico/pacificvis2027-visnotes-dan/document.tex)）・ユーザーとの確定合意 7 項目と照合のうえ策定している。
> - **締切厳守と既存資産の活用**: 2027-01-04 締切を厳守するため、入力 XY 座標の固定前提と既存の C++17 CSR 探索エンジン（[native/compact_search.cpp](native/compact_search.cpp)）・公開 6 ベンチマーク・WebGL ビューア（[viewer_visnotes.js](viewer_visnotes.js)）・再現可能パイプラインを最大活用し、実現可能な 18 日間工程へ落とし込む。
> - **6 ページ枠の既存要素整理**: 紙面の焦点とインパクトを最大化するため、旧版の **「安全局所 XY 修復（Safe Local XY Repair）」は本編から除外**し、**「強化 MILP（Strengthened MILP）」は評価節内の簡潔な 1 段落補足（既存検証済み双対ギャップの引用）へ圧縮**する。論文の 6.0 ページ全体を **3 本柱【C1：見栄え 2 段定式（Canopy-Free＋Adaptive Z-Spacing）、C2：2 つの新ヒューリスティック、C3：1-hop ビューア＆ビジュアル比較評価】** に集中させる。
> - **原本・過去成果物の保護と再現性**: 原本データ・既存表示用 JSON・過去実験結果は一切上書きしない。新実験は専用 Git ブランチ（例：`feat/visnotes-canopy-adaptive-z`）で実行し、論文採用値はすべて `git_dirty=false`・公開 6 ベンチマーク限定・独立評価器監査済みとする。各フェーズ終了後に [esa への実験報告](.agents/skills/report-experiment-to-esa/SKILL.md) へ報告し、末尾を必ず `## 結論と今後の展望` で締めくくる。

---

## 1. 抜本見直しの動機と先行研究に対するポジショニング

### 1.1 旧ドラフト（2026-12-03 版）の 3 つの構造的弱点
既存の [document.tex](file:///c:/Users/shink/evico/pacificvis2027-visnotes-dan/document.tex) は公開 6 ベンチマーク上で高い定量改善（柱長 $-13.0\%\text{--}65.0\%$、貫通 $-49.8\%\text{--}80.0\%$、4 方位偽交差中央値 $-11.2\%$）を達成している一方、VisNotes 査読で「新規性・視覚的インパクトの決定打」として問われやすい 3 点が残っていた。

1. **視覚的見栄えへの直接最適化が不十分**: 従来の 4 方位斜投影項 $\bar{C}_{\mathrm{fp,4dir}}$ は非共有ペア（$W_{ij}=0$）の 0/1 交差回数カウントに留まり、「巨大ポリゴンが小ポリゴンを上から丸ごと覆い隠す傘遮蔽（canopy occlusion）」と「角のわずかなかすり接触」を区別できていなかった。また、等間隔 Z 積層（$h_k = k$）のままでは、ポリゴンや貫通が密集する層帯が視覚的に潰れる一方、疎な層帯に不要な空白が残る。
2. **アルゴリズムの独自性が標準枠組みに留まる**: 初期化が汎用グラフ彩色の DSATUR、探索が一様ランダムな 4 近傍 SA（`move / kempe / swap / shift`）であり、「2.5D ポリゴンハイパーグラフの幾何・視覚構造から発想した独自のヒューリスティック」としてのアピールが弱かった。
3. **6.0 ページ枠での論点分散**: 強化 MILP と安全局所 XY 修復を並列に盛り込んだ結果、いずれも 1 データ中心の部分実証に紙面を割かれ、肝心の「見栄え向上の仕掛け」の深掘りが薄くなっていた。

### 1.2 先行研究に対する 3 軸差別化
先行研究ライブラリ（[文献一覧](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/文献一覧.md>)）の 3 領域に対し、本改訂版は以下の 3 軸で明確な独自性を確立する。

| 差別化軸 | 主な先行研究 | 先行研究の限界 | 本研究の独自貢献 |
| --- | --- | --- | --- |
| **① 見栄え重視の 2 段 2.5D 定式化（C1）** | Qu et al. (2017 `#7`, 2022 `#1`), Oliver et al. (2024 `#5`, 2025 `#6`), Evans et al. (2019 `#24`), Feyer et al. (2024 `#23`), Wang et al. (2026) | 2D 簡略化は要素統合・削除を伴い、自由 3D 接触凸多角形は一般には構成不能（`#24`）。2.5D 平行平面の既存法（`#7` §6）は単純貪欲かつ等間隔 Z であり、大面が小面を隠す傘遮蔽と密集層の潰れを放置している。 | 入力 XY と全所属を 100% 保持したまま、**全ペア非対称・傘被覆率最小化（Canopy-Free Layering）** でピラミッド積層を創発し、第 2 段 **総高さ固定の強凸 Water-Filling Z-Spacing** で密集・貫通層の余白を厳密最適化する。 |
| **② 幾何・視覚構造特化ヒューリスティック（C2）** | Brélaz (1979 DSATUR), Jin et al. (2017 `#34` MSCP), Jabrayilov et al. (2016 `#30` CGLP), Gansner et al. (1993 `#36`) | 無向重なり制約 $|z_i-z_j|\ge 1$ は全ユニモジュラ性を破り NP 困難。汎用彩色（DSATUR）や無作為近傍探索は「面積階層」「ハブ柱スパン」「貫通トリプル」などの視覚障害構造を活用しない。 | 構築軸 **Clique-Core & Shell Layering**（最大クリーク核の面積降順ピラミッド初期化・核内順列改善＋同心殻展開）と、探索軸 **Visual-Defect-Driven Guided SA**（`Canopy-Flip` / `Hub-Squeeze` / `Piercing-Escape`）を直交設計し、収束速度と最終視覚品質を同時向上する。 |
| **③ 1-hop 対話探索＆客観可視性評価（C3）** | McGee et al. (2019 `#2`), Pavlopoulos et al. (2008 `#14`), De Domenico et al. (2015 `#15`), Alsallakh et al. (2016 `#27`) | 高層スタックでは俯瞰表示だけで局所所属を追いにくく、従来の多層ビューアは等間隔 Z 表示に固定されている。また、遮蔽評価も代理交差カウントに留まる例が多い。 | Global-Z ロック型 WebGL **1-hop ビューアに等間隔 $\leftrightarrow$ 適応間隔の切替表示**を統合し、さらに厳密 Union 投影による **独立可視性指標（$\mathrm{MVAR}$・$\mathrm{SOP}_{50}$・$B_{\mathrm{phys}}$）** と 2×2 アブレーションで効果を厳密実証する。 |

---

## 2. 貢献①（C1）：見栄え重視の 2 段最適化定式化

入力は固定 XY 座標 $\mathbf{p}_v = (x_v, y_v) \in \mathbb{R}^2$ を持つハイパーグラフ $H=(V, E)$ とする。各ハイパーエッジ $e_i \in E$（$|V_i|\ge 3$）は単純多角形 $P_i$（面積 $A_i = \operatorname{area}(P_i) > 10^{-9}$）を成し、無向重なりグラフ $C=(E, E(C))$ は $\operatorname{area}(P_i \cap P_j) > 10^{-9}$ のペアを結ぶ。全頂点・全所属・入力 XY を 100% 保持し、同層重なりゼロ制約 $|z_i - z_j| \ge 1\ (\forall (i,j)\in E(C))$ の下で以下の 2 段階最適化を行う。

### 2.1 第 1 段：全ペア非対称・傘被覆率最小化（Canopy-Free Layering）

既存の構造コンパクト性・貫通抑制項（柱長 $B(z)$、上下界定理 $\frac{1}{2}\sum_v d_v s_v^2 \le F_{\mathrm{shared}}(z) \le \frac{1}{4}\sum_v d_v^2 s_v^2$ を満たす二次凝集 $F_{\mathrm{scaled}}(z)$ [導出](docs/visnotes-span-bound.md)、非所属貫通 $P(z)$）を継承し、従来の 0/1 偽交差カウント $\bar{C}_{\mathrm{fp,4dir}}(z)$ を **全ペア非対称・傘被覆率ペナルティ $\Omega_{\mathrm{asym}}(z)$** へ刷新する：

$$
\min_{z \in \{0,\dots,K-1\}^{|E|}} \; J_{\mathrm{vis}}(z) = B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z) + \lambda \Omega_{\mathrm{asym}}(z)
\quad \text{s.t.}\quad |z_i - z_j| \ge 1 \;\; (\forall (i,j)\in E(C)).
$$

#### (a) 投影面積の厳密正規化
仰角 $\phi = 35^\circ$、対称 4 方位 $\Theta = \{45^\circ, 135^\circ, 225^\circ, 315^\circ\}$ における正規化正射影 $\Pi_\theta(P_i, z_i)$（[solve_layers_compact.py](solve_layers_compact.py#L422-L426) と同一の線形変換 $(u, v) = (-\sin\theta\,x + \cos\theta\,y,\ -\cos\theta\sin\phi\,x - \sin\theta\sin\phi\,y + z_i\delta)$、$\delta = \cos\phi / 100$）を考える。この線形写像のヤコビアン行列式は方位 $\theta$ に依らず定数 $\det J_\theta = \sin\phi$ であるため、ポリゴン $P_v$ の投影面積は $A_v^{\mathrm{proj}} = A_v \sin\phi$ で厳密に一定となる。よって、上層 $u$（$z_u > z_v$）が下層 $v$ を方位 $\theta$ で覆い隠す**被覆面積率**を

$$
\rho_\theta(u \to v;\, z_u - z_v) = \frac{I_\theta(u, v, z_u - z_v)}{A_v^{\mathrm{proj}}} \in [0, 1],
\qquad
I_\theta(u, v, \Delta z) = \operatorname{area}\big(\Pi_\theta(P_u, \Delta z) \cap \Pi_\theta(P_v, 0)\big)
$$

と定義すれば、完全隠蔽が厳密に $1.0$ へ正規化される（元面積 $A_v$ で割った場合の $\sin 35^\circ \approx 0.574$ 頭打ちを防ぐ）。

#### (b) 共有なしペア＋共有ありペアの非対称傘被覆率
共有頂点数 $W_{ij} = |V_i \cap V_j|$ に応じ、任意の順序対 $(u, v)$（$z_u > z_v$、すなわち $u$ が上・$v$ が下）への非対称係数 $c(u \to v)$ を次式で与える：

$$
c(u \to v) =
\begin{cases}
1, & W_{uv} = 0 \quad \text{（共有なしペア：全方位の被覆面積率を全面罰則）},\\[4pt]
\mu\,\kappa(u \to v), & W_{uv} > 0 \quad \text{（共有ありペア：大面が小面を覆う傘遮蔽のみ罰則）},
\end{cases}
\qquad
\kappa(u \to v) = \max\!\left(0,\; 1 - \frac{A_v}{A_u}\right) \in [0, 1).
$$

- **共有なしペア（$W_{uv}=0$）**：分母が下層面 $A_v^{\mathrm{proj}}$ であるため、同じ交差面積でも「大面が小面を丸ごと隠す（$\rho \approx 1.0$）」ほうが「小面が大面の一部をかすめる（$\rho \ll 1.0$）」より遥かに重く罰せられる。
- **共有ありペア（$W_{uv}>0$）**：真の共有関係による自然な近接配置は阻害せず、**上層が下層より大きいとき（$A_u > A_v$）に限って**滑らかな係数 $\kappa(u \to v) = 1 - A_v / A_u$ で傘遮蔽を罰する（小面が上・大面が下なら $\kappa = 0$ で罰則ゼロ）。これにより、探索中から「**大面が下・小面が上のピラミッド積層**」が人為的後処理なしで自然創発する。
- **4 方位非対称傘遮蔽エネルギー**：

$$
\Omega_{\mathrm{asym}}(z) = \sum_{\substack{i \ne j \\ z_i > z_j}} c(i \to j)\;\psi\!\Big(\bar{\rho}(i \to j;\, |z_i - z_j|)\Big),
\qquad
\bar{\rho}(i \to j;\, d) = \frac{\bar{I}_{ij}(d)}{A_j^{\mathrm{proj}}},
\qquad
\bar{I}_{ij}(d) = \frac{1}{4}\sum_{\theta \in \Theta} I_\theta(i, j, z_i - z_j).
$$

ここで $\psi(\rho) = \rho + \eta \rho^2$（$\eta \ge 0$）とする。基本設定は線形 $\eta = 0$（このとき $\psi(\bar{\rho}) = \frac{1}{4}\sum_\theta \rho_\theta$ と厳密一致）とし、重度被覆（$\rho > 0.5$）への集中罰則効果として $\eta = 1.0$ を Phase 1 でアブレーション比較する。ハイパーパラメータ初期候補は $(\alpha, \gamma, \lambda, \mu) = (0.25, 0.25, 1.0, 0.5)$ とし、Phase 1 の感度実験で $\mu \in \{0.25, 0.5, 1.0\}$ と $\lambda$ スケール（0/1 カウントから被覆率和への単位変化の調整）を較正する。

#### (c) 2 軸 180° 反射対称畳み込みと C++17 CSR 差分評価（`SearchInputV4`）
反対方位 $\theta + 180^\circ$ では 2D 正射影が原点反転 $(u, v) \mapsto (-u, -v)$ となるため、面積不変性より任意のペア $(i, j)$ と整数差 $\Delta z$ について

$$
I_{\theta + 180^\circ}(i, j, \Delta z) = I_\theta(i, j, -\Delta z)
$$

が厳密に成り立つ。したがって 4 方位平均の交差面積 $\bar{I}_{ij}(d)$ は $d = |z_i - z_j| \in \{0, \dots, K-1\}$ のみに依存し、2 軸 $(45^\circ, 135^\circ)$ の計算のみで

$$
\bar{I}_{ij}(d) = \frac{1}{4}\Big(I_{45^\circ}(i,j,+d) + I_{45^\circ}(i,j,-d) + I_{135^\circ}(i,j,+d) + I_{135^\circ}(i,j,-d)\Big)
$$

へ畳み込める（テーブル幅を $2K - 1 \to K$ へ半減）。さらに各ペア $(i < j)$ に対して上下別係数

$$
w^+_{ij} = \frac{c(i \to j)}{A_j^{\mathrm{proj}}} \;\;(z_i > z_j \text{ 用}), \qquad
w^-_{ij} = \frac{c(j \to i)}{A_i^{\mathrm{proj}}} \;\;(z_i < z_j \text{ 用})
$$

を 2 個の `double` として保持すれば、$\eta = 0$ 時は単一テーブル参照 $w^\pm_{ij}\cdot \bar{I}_{ij}[|z_i - z_j|]$（$\eta > 0$ 時も $\bar{\rho} = \bar{I}_{ij}[d]/A_{\mathrm{low}}^{\mathrm{proj}}$ から $O(1)$ 算出）で、既存の C++17 CSR 差分評価（[native/compact_search.cpp](native/compact_search.cpp)）の 1 ステップ $O(\deg_{\mathrm{occ}}(u))$ を維持したまま `SearchInputV4` として統合できる。

- **実装上の重要注意点（2 点）**：
  1. **既存 C++ 面積計算の流用**：[native/compact_search.cpp](native/compact_search.cpp#L138-L281) の `simple_poly_overlap_status()` はすでに厳密な交差面積 `inter_area = 0.5 * sum2` を算出している。これを切り出した `compute_oblique_area_table()` をエクスポートすることで、Python/Shapely 呼び出しを最小化し、`DBLP-TPAMI '13–'20`（$|E|=947, |C|=21,127$）級でも前処理を高速に保つ。加えて共有ありペアでは $\max(\kappa(i\to j), \kappa(j\to i)) < 0.05$（ほぼ同面積で傘効果なし）を枝刈りして非ゼロペア数を抑える。
  2. **上下反転対称性の破れ**：$\Omega_{\mathrm{asym}}$ は意図的に上下非対称であるため、探索後の単純反転 `align_layers_z()`（[solve_layers_compact.py](solve_layers_compact.py#L298-L319)）は従来どおりには適用しない（初期解の方向揃えのみに限定し、最終解は目的関数値で厳密評価する）。

---

### 2.2 第 2 段：総高さ固定の強凸 Water-Filling Z-Spacing（Adaptive Z-Spacing）

第 1 段で得た整数層配置 $z \in \{0, \dots, K-1\}^{|E|}$（$K \ge 2$；$K \le 1$ なら自明に間隔最適化なし）に対し、各層の連続高さ $0 = h_0 < h_1 < \dots < h_{K-1} = H_{\mathrm{total}}$ を層間隔ベクトル $\Delta h_k = h_{k+1} - h_k$（$k = 0, \dots, K-2$）で最適化する。**総高さ $H_{\mathrm{total}} = K - 1$ を等間隔配置と完全に同一に固定**することで、「単に全体を縦に引き伸ばしただけ」という不公平比較を構造的に排除する。

#### (a) 実空間柱長の厳密線形恒等式
頂点 $v$ の実空間柱長は $s_v^{\mathrm{phys}}(\Delta h) = h_{M_v} - h_{m_v} = \sum_{k=m_v}^{M_v-1} \Delta h_k$ であるため、全頂点の総実空間柱長はギャップ別の通過柱本数 $T_k = \big|\{v \in V \mid m_v \le k < M_v\}\big|$ を用いて次式で厳密に表される：

$$
B_{\mathrm{phys}}(\Delta h) = \sum_{v \in V} (h_{M_v} - h_{m_v}) = \sum_{k=0}^{K-2} T_k \,\Delta h_k.
$$

#### (b) ギャップ別視覚混雑圧 $C_k > 0$
各ギャップ $k \in \{0, \dots, K-2\}$ に対し、ポリゴン密集層・残存傘遮蔽層・貫通多発層ほど広い余白を要求する混雑圧 $C_k$ を定義する：

$$
C_k = \epsilon_C + w_{\mathrm{occ}}\,\tilde{O}_k + w_{\mathrm{pierce}}\,\tilde{P}_k + w_{\mathrm{dens}}\,\tilde{D}_k.
$$

- **残存遮蔽密度 $\tilde{O}_k$**：ギャップ $k$ を跨ぐ残存傘遮蔽の配分和（$z_j \le k < z_i$ となるペアの $\Omega_{\mathrm{asym}}(i \to j) / (z_i - z_j)$ を平均で正規化）。
- **貫通多発度 $\tilde{P}_k$**：ギャップ $k$ の両側層（$k$ または $k+1$）に非所属貫通面 $f \in N(v)$ が存在し、かつ頂点 $v$ の柱がギャップ $k$ を通過する件数（平均または最大値で正規化）。
- **層密集度 $\tilde{D}_k$**：層 $k$ と層 $k+1$ のポリゴン総面積または面数の幾何平均（全層平均で正規化）。
- 既定値案：$\epsilon_C = 10^{-3}$、$(w_{\mathrm{occ}}, w_{\mathrm{pierce}}, w_{\mathrm{dens}}) = (0.5, 0.3, 0.2)$（Phase 1 で独立可視性指標 $\mathrm{MVAR}$・$\mathrm{SOP}_{50}$・$B_{\mathrm{phys}}$ に対する感度確認を実施）。

#### (c) 強凸 Water-Filling 定式と KKT 厳密解法
等間隔との公平比較と視覚的過度伸縮の防止のため、有界ボックス制約 $\Delta_{\min} \le \Delta h_k \le \Delta_{\max}$（既定 $\Delta_{\min}=0.45, \Delta_{\max}=2.25$；$\Delta_{\min} \le 1 \le \Delta_{\max}$ より必ず実行可能）の下で次を解く：

$$
\min_{\Delta h \in \mathbb{R}^{K-1}} \; \Phi(\Delta h) = \sum_{k=0}^{K-2} \left( \frac{C_k}{\Delta h_k} + \beta_{\mathrm{pil}}\,\tilde{T}_k\,\Delta h_k + \frac{\beta_{\mathrm{reg}}}{2}(\Delta h_k - 1)^2 \right)
\quad \text{s.t.}\quad \sum_{k=0}^{K-2} \Delta h_k = K - 1,\;\; \Delta_{\min} \le \Delta h_k \le \Delta_{\max}.
$$

ここで $\tilde{T}_k = T_k / \max(1, \bar{T})$ は無次元化した通過柱本数、$\beta_{\mathrm{pil}} \ge 0$ は実空間柱長の抑制重み、$\beta_{\mathrm{reg}} \ge 0$ は均一性正則化重みである。

- **強凸性と一意大域最適性**：$\frac{\partial^2 \Phi}{\partial (\Delta h_k)^2} = \frac{2C_k}{\Delta h_k^3} + \beta_{\mathrm{reg}} \ge \frac{2\epsilon_C}{\Delta_{\max}^3} + \beta_{\mathrm{reg}} > 0$ であり、実行可能集合は非空コンパクト凸多面体であるため、**一意な大域最適解 $\Delta h^*$ が必ず存在**する。
- **KKT 条件と $O(K\log(1/\epsilon))$ 厳密アルゴリズム**：等式制約のラグランジュ乗数 $\nu \in \mathbb{R}$ に対し、各ギャップは独立に定常条件 $-\frac{C_k}{\Delta h_k^2} + \beta_{\mathrm{pil}}\tilde{T}_k + \beta_{\mathrm{reg}}(\Delta h_k - 1) + \nu = 0$ を $[\Delta_{\min}, \Delta_{\max}]$ へ射影して解ける。
  - $\beta_{\mathrm{reg}} = 0$ のとき完全な閉形式 Water-Filling 解：
    $$\Delta h_k(\nu) = \operatorname{clip}\!\left(\sqrt{\frac{C_k}{\max(\varepsilon_{\mathrm{num}},\, \beta_{\mathrm{pil}}\tilde{T}_k + \nu)}},\; \Delta_{\min},\; \Delta_{\max}\right).$$
  - $\beta_{\mathrm{reg}} > 0$ のときも左辺は $\Delta h_k > 0$ で狭義単調増加なので、各 $k$ につき数回の Newton 反復で機械精度解が得られ、総和 $S(\nu) = \sum_k \Delta h_k(\nu)$ の単調非増加性から **1 次元二分探索 60 ステップ（$K \le 50$ で $< 0.1\text{ ms}$）** で厳密大域最適解が求まる。
- **境界条件と副作用ガード**：$K \le 2$ では自由度 0 のため $\Delta h = \mathbf{1}$ を返す。また、非均一化により遠距離ペアの斜投影が新たに重なって実可視性が悪化する副作用を防ぐため、適用後に独立 Union 評価器で $\mathrm{MVAR}$・$\mathrm{SOP}_{50}$・$B_{\mathrm{phys}}$ を必ず監査し、$K=3$ の疎データから $K=46$ の極密集データまで挙動を早期検証する。

---

## 3. 貢献②（C2）：2 つの新しいヒューリスティック（構築軸 × 探索軸の直交設計）

第 1 段の離散組合せ最適化問題に対し、**初期構築（Constructive）** と **局所探索（Metaheuristic Search）** の 2 軸それぞれにハイパーグラフ幾何・視覚構造に特化した独自ヒューリスティックを設計し、両者を独立にも統合的にも検証する。

### 3.1 ヒューリスティック A（構築軸）：Clique-Core & Shell Layering（最大クリーク核駆動・同心殻積層）
従来の DSATUR は「飽和度最大の未彩色頂点を最小の空き層番号へ詰める」ため、面積の大小や共有頂点の結合度・傘遮蔽を完全に無視し、初期解の段階で巨大な傘遮蔽と長い柱・貫通を大量発生させていた。これに対し、重なりグラフのボトルネック骨格を面積秩序と共有頂点近接性を両立させて先に据え、同心殻状に視覚コスト最小配置へ広げる独自構築法を提案する。

1. **Step 1 — 最大クリーク核 $Q^*$ の抽出とピラミッド骨格の核内順列改善**：
   - 既存の高速クリーク抽出（[solve_layers_compact.py](solve_layers_compact.py#L252-L274) の多項式時間 `clique_witness` を基本とし、小規模・疎グラフでは [experiments/visnotes_exact.py](experiments/visnotes_exact.py#L27-L47) の Bron–Kerbosch 厳密抽出も併用可）により、重なりグラフ $C$ の最大クリーク核 $Q^*$（サイズ $q^* \approx \omega(C)$）を抽出する。
   - $Q^*$ に属する $q^*$ 個のポリゴンは互いに異層が必須であるため、まず**面積降順 $A_{e_0} \ge A_{e_1} \ge \dots \ge A_{e_{q^*-1}}$**（タイブレークは重なり次数・共有総重み降順）を初期骨格として層 $0, 1, \dots, q^* - 1$ へ仮配置し、「大面が底・小面が頂点」のピラミッド秩序を形成する。
   - ただし、`Marseilles`（$\omega=34$）や `DBLP-TPAMI '13–'20`（$\omega=45$）のような巨大クリーク核では、面積降順のまま固定すると共有頂点を多く持つポリゴンペアが上下に大きく引き離され、柱長 $B$ が悪化するリスクがある。そこで、$Q^*$ 内部の層順列（全対衝突ゆえ任意順列が常に実行可能）に対し、$Q^*$ 誘導部分問題上の目的関数 $J_{\mathrm{vis}}$ を最小化する**軽量な順列局所改善（ペアワイズ swap および短窓幅 $w$ 制限付き 2-opt 区間反転による first-improvement 局所探索、最大 $T_{\mathrm{core}} \le 5$ パスまたは局所最適到達で停止）**を適用してから核の層配置を確定する。これにより、ピラミッド秩序による傘遮蔽抑制と共有頂点近接性（短柱長）を初期骨格の段階で両立できる。
2. **Step 2 — 同心殻（Concentric Shells）の順序付け**：
   - $Q^*$ を殻 $s = 0$ とし、重なりグラフ $C$ および共有グラフ $W$ の和グラフ上で BFS 距離 $s(u) = \operatorname{dist}_{C \cup W}(u, Q^*)$ による同心殻 $S_1, S_2, \dots$ を構成する（未連結成分は各成分内の最大クリーク核から同様に展開）。
   - 各殻 $S_s$ の内部では、動的優先度 $\big(\text{重なり飽和度 } \operatorname{sat}_C(u),\; \text{既配置集合との共有頂点重み和 } \sum_{v \in \text{placed}} W_{uv},\; A_u\big)$ の降順に未配置ポリゴン $u$ を選択する。
3. **Step 3 — 視覚コスト最小の実行可能層選択＋自由辺精密化**：
   - 選択された $u$ に対し、既配置の重なり隣接集合 $N_C(u) \cap \text{placed}$ と衝突しない実行可能層集合 $\mathcal{L}_{\mathrm{feas}}(u) \subseteq \{0, \dots, K_{\mathrm{cur}}-1\}$ を求める（空なら新層 $K_{\mathrm{cur}}$ を追加）。
   - 各候補層 $\ell \in \mathcal{L}_{\mathrm{feas}}(u)$ について、既配置部分解に対する増分目的値 $\Delta J_{\mathrm{vis}}(u \leftarrow \ell) = \Delta B + \alpha \Delta F_{\mathrm{scaled}} + \gamma \Delta P + \lambda \Delta \Omega_{\mathrm{asym}}$ を CSR 参照で評価し、最小値を与える層 $\ell^*$ を割り当てる。
   - 全制約辺の配置完了後、既存の自由辺精密配置（`place_free_edges`）を適用して初期解 $z^{(0)}$ を完成させる。

- **計算量と期待効果**：Step 1 の核内順列改善は、ペアワイズ swap が 1 パス $\binom{q^*}{2}$ 対×各移動の CSR 差分評価 $O(q^* + \bar{d}_V)$ で $O((q^*)^3)$、窓幅 $w$（例：$w \le 8$）制限付き 2-opt 区間反転が 1 パス $O(w^2 (q^*)^2)$ であり、最大 $T_{\mathrm{core}} \le 5$ パス（$q^* \le 45$）で数 ms 以内に収束する。これと Step 2–3 の外殻展開 $O(|E|\cdot K \cdot \bar{d})$ を合わせても、公開 6 ベンチマーク全体で数 ms〜数十 ms 規模で完了する見込みである。DSATUR と同等の層数 $K$（多くで $\omega(C)$）を維持しつつ、反復 0 回目から傘遮蔽・柱長・貫通を大幅に低い水準へ落とす。

### 3.2 ヒューリスティック B（探索軸）：Visual-Defect-Driven Guided SA（視覚障害駆動ガイド付き焼きなまし）
従来の SA（[native/compact_search.cpp](native/compact_search.cpp)）は制約辺から一様ランダムに要素を選んで 4 近傍（`move / kempe / swap / shift`）を提案するため、探索後半になるほど「すでに視覚障害のないポリゴン」を無作為に試して棄却する空打ちが増える。そこで、現在のレイアウトにおける **3 種類の視覚障害ホットスポット** を直接狙い撃ちする専用オペレータ群を C++17 探索ループへ組み込む。

- **ハイブリッド提案スケジュール**：各ステップで確率 $p_{\mathrm{def}}$（既定 $0.50$、Phase 1 で $p_{\mathrm{def}} \in \{0.3, 0.5, 0.7\}$ を検証）で視覚障害駆動オペレータを選択し、残余確率 $1 - p_{\mathrm{def}}$ で従来の 4 近傍（`move / kempe / swap / shift`）を実行する。従来近傍を残すことでマルコフ連鎖のエルゴード性と局所解脱出能力を担保し、全オペレータがハード制約（同層重なりゼロ）を厳密に保存する。
- **3 つの視覚障害駆動オペレータ**：
  1. **`Canopy-Flip`（傘遮蔽逆転）**：
     - 現在の解で $\Omega_{\mathrm{asym}}$ への寄与が大きい「上層大面 $u$・下層小面 $v$（$z_u > z_v$）」の障害ペア上位トップ-$M$（例 $M=64$）から寄与度比例で $(u, v)$ を抽出する。
     - (i) $u$ の層 $z_u$ と $v$ の層 $z_v$ の **2 色 Kempe 鎖交換**（$u$ と $v$ が同じ連結成分に属して逆転しない場合を除き、大面 $u$ を下層・小面 $v$ を上層へ一挙に反転）、または (ii) $u$ を $z_v$ 以下の合法層へ下げる／$v$ を $z_u$ 以上の合法層へ上げる単体移動を提案する。
  2. **`Hub-Squeeze`（ハブ柱圧縮）**：
     - スパンが大きいハブ頂点上位トップ-$M$（スコア $d_v \cdot s_v(z)$ 比例）から頂点 $v$ を抽出し、その最上層端面（$z_e = M_v$）または最下層端面（$z_e = m_v$）に属するポリゴン $e \in I(v)$ を選ぶ。
     - $e$ を内側層区間 $[m_v, M_v]$ 内の合法空き層へ移す単体移動、または内側層との 2 色 Kempe 鎖交換を提案し、ハブの垂直スパンを直接縮める。
  3. **`Piercing-Escape`（貫通ピンポイント脱出）**：
     - 現在 $P(z) > 0$ を引き起こしている貫通イベント集合 $\mathcal{P}_{\mathrm{active}} = \{(v, f) \mid f \in N(v),\ m_v \le z_f \le M_v\}$ から一様抽出し（$\mathcal{P}_{\mathrm{active}} = \varnothing$ のときは `Canopy-Flip` / `Hub-Squeeze` へフォールバック）、
     - (i) 非所属面 $f$ を区間 $[m_v, M_v]$ の外側（$z < m_v$ または $z > M_v$）の合法層へ退避する単体移動／Kempe 鎖交換、または (ii) 頂点 $v$ の端面を $z_f$ の片側へ寄せて区間を縮める移動を提案する。
- **C++17 での高速実装設計（スループット維持）**：障害ホットスポット上位リスト（`Canopy` / `Hub` / `Piercing`）を毎反復再計算せず、既存の定期再同期（1,024 受理ごと）に連動する軽量バケット更新（例：256 受理または 500 反復ごとに $O(|E| + |V| + |\mathcal{P}|)$ でリフレッシュ）で管理する。これにより C++17 探索のサブ秒スループットを損なわず、既存 `record` コールバックを通じて反復数・経過時間ごとの収束曲線をそのまま記録できる。

---

## 4. 貢献③（C3）：評価設計・WebGL 1-hop ビューア拡張・6 ページ構成

### 4.1 公開 6 ベンチマーク統一（完全再現・公開可能）
非公開データ（`cleaned_masuta`, `organ_*`, `original`）は一切使用せず、既存 [data/provenance.json](file:///c:/Users/shink/evico/pacificvis2027-visnotes-dan/data/provenance.json) および [tables/benchmark-summary.tex](file:///c:/Users/shink/evico/pacificvis2027-visnotes-dan/tables/benchmark-summary.tex) と完全に同一の公開 6 ベンチマークへ統一する。

| ベンチマーク | $|V|$ | $|E|$ | 重なり対 $|C|$ | クリーク下界 $\omega$ | 密度帯・評価での役割 |
| --- | ---: | ---: | ---: | ---: | --- |
| `DBLP-TPAMI (2013–2015)` | 314 | 126 | 16 | 3 | 疎・強化 MILP 補足参照（既存ギャップ 1.52%/1.58%） |
| `DBLP-TOR (2013–2020)` | 527 | 232 | 28 | 3 | 疎〜中・低層での Adaptive Z-Spacing 挙動確認 |
| `DBLP-TVCG (2015–2017)` | 1,008 | 429 | 973 | 10 | **中密度主役（3 段階 Teaser・1-hop ビューア事例）** |
| `Marseilles High School (2013)` | 137 | 126 | 2,243 | 34 | **超高クリーク密集（傘遮蔽＆非均一余白の劇的比較）** |
| `DBLP-THMS+ (2013–2023)` | 1,754 | 635 | 1,164 | 17 | 中大規模・貫通多発（既存 $P=55\to 11$）＋Adaptive Z 検証 |
| `DBLP-TPAMI (2013–2020)` | 2,054 | 947 | 21,127 | 45 | 大規模スケーラビリティ・収束曲線・極密集ベンチマーク |

### 4.2 循環論法を排した独立可視性メトリクス＆評価プロトコル
目的関数 $\Omega_{\mathrm{asym}}$ はペアワイズ和の代理評価であるのに対し、評価では **真の 2.5D 幾何遮蔽（複数上層ポリゴンの厳密和集合 Union）** を独立モジュール（新規 `experiments/visnotes_visibility.py`）で算出する。第 2 段 Adaptive Z-Spacing 適用後の実連続高さ $h_{z_i}$ をそのまま斜投影（$\phi = 35^\circ$, $\Theta = \{45^\circ, 135^\circ, 225^\circ, 315^\circ\}$）へ入力することで、等間隔配置と適応間隔配置を完全に公平比較する。

1. **平均可視面積率（$\mathrm{MVAR}$: Mean Visible Area Ratio, $\uparrow$ 高いほど良）**：
   各有効面 $P_j$ に対し、方位 $\theta$ で上層にある全ポリゴン群の投影和集合 $U_{\theta, j} = \bigcup_{z_i > z_j} \Pi_\theta(P_i, h_{z_i})$ を Shapely `unary_union` で構成し、隠されない面積割合
   $$v_\theta(j) = 1 - \frac{\operatorname{area}\big(\Pi_\theta(P_j, h_{z_j}) \cap U_{\theta, j}\big)}{\operatorname{area}\big(\Pi_\theta(P_j, h_{z_j})\big)} \in [0, 1]$$
   を全ポリゴン・4 方位で平均する（全層面積重み付き版と最悪方位 $\mathrm{MVAR}_{\mathrm{worst}}$ も併記録）。
2. **重度被覆ポリゴン数（$\mathrm{SOP}_{50}$: Severely Occluded Polygons, $\downarrow$ 低いほど良）**：
   4 方位平均可視面積率 $\bar{v}(j) < 0.50$（すなわち $>50\%$ 隠蔽）となるポリゴン数（および最悪方位 $< 0.50$ 件数）。「小ポリゴンが傘の下に完全に埋もれる視覚破綻」を直接計測する。
3. **実空間柱長（$B_{\mathrm{phys}} = \sum_v (h_{M_v} - h_{m_v})$, $\downarrow$）**：
   等間隔時は $B(z)$ に一致し、Adaptive Z-Spacing 時は $\sum_k T_k \Delta h_k$ で厳密算出。総高さ $H_{\mathrm{total}} = K - 1$ 固定のもとで、余白再配分が柱の伸びをどれだけ抑えつつ可視性を上げるかを測る。
4. **構造・信頼性・速度指標**：同層重なり違反数（全実行で厳密 $0$）、使用層数 $K$（vs $\omega$）、非所属貫通数 $P(z)$、前処理時間 $t_{\mathrm{pre}}$、探索時間 $t_s$、第 2 段 Z-Spacing 時間 $t_z$。

### 4.3 比較実験・2×2 アブレーション・強化 MILP 簡潔補足
- **主要手法比較（全 6 ベンチマーク・5 seed 中央値＋IQR・単一スレッド BLAS）**：
  1. `Greedy-FirstFit`（Qu 2017 §6 相当・入力順）
  2. `Legacy-4Dir`（旧 VisNotes 手法：DSATUR + Uniform SA + 0/1 4 方位カウント + 等間隔 Z）
  3. `Proposed-Stage1`（Canopy-Free Layering + Clique-Core & Guided SA + 等間隔 Z）
  4. `Proposed-Full`（Canopy-Free Layering + Clique-Core & Guided SA + **Adaptive Z-Spacing**）
- **2×2 構築×探索アブレーション＆収束曲線**：
  同一目的関数 $J_{\mathrm{vis}}$・同一計算予算（イテレーション予算 20,000 および実時間予算）のもとで、以下の 4 セルを比較し、初期値・収束曲線（横軸：反復数 / 経過秒、縦軸：$J_{\mathrm{vis}}$ および $\mathrm{MVAR}$）・最終値を報告する：
  - `(DSATUR, Uniform SA)` vs `(DSATUR, Defect-Driven Guided SA)` vs `(Clique-Core & Shell, Uniform SA)` vs `(Clique-Core & Shell, Defect-Driven Guided SA)`
  - 併せて、オペレータ単体除去（w/o `Canopy-Flip`, w/o `Hub-Squeeze`, w/o `Piercing-Escape`）および定式化アブレーション（共有あり傘罰則 $\mu = 0$ vs $\mu > 0$、線形 $\eta = 0$ vs 二次 $\eta = 1$）を代表 3 データ（`DBLP-TVCG`, `Marseilles`, `DBLP-TPAMI '13–'20`）で検証する。
- **強化 MILP の簡潔補足（評価節内 1 段落・約 0.15 p）**：
  既存の検証済み結果（[tables/runtime-and-milp.tex](file:///c:/Users/shink/evico/pacificvis2027-visnotes-dan/tables/runtime-and-milp.tex) の 3 合成ケース 0.00% 厳密証明、および `DBLP-TPAMI '13–'15` の CGL+Cuts 1.52% / 4 方位線形化 1.58% 双対ギャップ）を、「**基本構造骨格（$B, F_{\mathrm{scaled}}, P$ および 0/1 四方位分離）**に対する整数層探索の近最適性を裏付ける補足エビデンス」として適用範囲を明示したうえで簡潔に圧縮引用する（連続非対称項 $\Omega_{\mathrm{asym}}$ への新規 MILP 拡張には時間を割かず、その境界も誠実に明記する）。

### 4.4 WebGL 1-hop ビューア拡張（Adaptive Z-Spacing 切替表示）
既存のオフライン WebGL ビューア（[viewer_visnotes.html](viewer_visnotes.html)・[viewer_visnotes.js](viewer_visnotes.js)）に対し、既存機能（Global-Z ロック型 1-hop Focus+Context・Okabe–Ito 色固定・貫通警告リング・Z 帯ゴースト・2 画面同期比較・XY ミニマップ）を一切壊さず、以下を最小差分で追加する：

1. **後方互換 JSON スキーマ拡張**：出力 JSON にオプショナル配列 `"layer_heights": [h_0, h_1, ..., h_{K-1}]`（$h_0=0, h_{K-1}=K-1$）および診断情報 `"z_spacing": {"mode": "adaptive", "delta_h": [...], "congestion": [...], "pillars": [...]}` を追加（未記載 JSON は従来どおり等間隔 $h_k = k$ にフォールバック）。
2. **`heightToZ()` の適応間隔対応**：[viewer_visnotes.js](viewer_visnotes.js#L1303-L1312) の `heightToZ(h, stepOverride)` 内で、UI 切替フラグ `this.state.zSpacingMode`（`"uniform"` / `"adaptive"`）に応じて基準高さ `baseH = adaptive ? layerHeights[h] : h` を参照し、既存の `focusBand` Accordion 展開（`expand`）と全体倍率 `step` を連続合成する。
3. **UI トグル＆サイドバイサイド比較**：サイドバーの「レイヤー」セクションに **「Z 間隔：等間隔 / 適応間隔（Uniform / Adaptive）」** 切替ボタンを追加し、2 画面比較（配置 A = 等間隔、配置 B = 適応間隔、または同一ファイルでの即時トグル）と Z 軸上の層ガイド目盛り表示で非均一余白の視覚効果を直感的に確認できるようにする。

### 4.5 3 段階 Teaser と VisNotes 6.0 ページ構成（意味的・番号なし命名）

#### 3 段階 Teaser（`teaser-three-stage.pdf`）
`DBLP-TVCG (2015–2017)`（または高密度領域の視覚対比が最も劇的な代表データ）を同一視点（$\phi = 35^\circ$）・同一総高さで並置する 3 パネル構成＋同一局所領域の拡大コールアウト：
- **(a) 2D 平面（Planar）**：429 ポリゴン・973 重なりが 1 面に潰れ、所属境界と共有頂点が判別不能。
- **(b) 従来 2.5D（Legacy 4-Dir 0/1 + Uniform Z）**：重なりは解消されたが、拡大枠内で **「上層大面が下層小面を覆い隠す傘遮蔽」** と **「ポリゴン・貫通密集層の潰れ」** を赤コールアウトで指摘。
- **(c) 提案法（Canopy-Free + Adaptive Z-Spacing）**：同拡大枠内で **「大面下・小面上のピラミッド積層による小面の可視回復」** と **「密集層のみへ配分された非均一余白（総高さ同一）」** を緑/青コールアウトで対比。

#### ページ配分（全 6.0 ページ厳守・参考文献込み）

| セクション | 目安分量 | 内容と対応図表（Semantic Float Names） |
| --- | ---: | --- |
| **Abstract & §1 Introduction** | 1.15 p | 2D 重なりと従来 2.5D（傘遮蔽・密集潰れ・標準探索）の限界、**3 段階 Teaser（`teaser-three-stage`）**、3 本柱の貢献。 |
| **§2 Related Work** | 0.65 p | 2D ポリゴン・簡略化、2.5D 多平面・知覚研究（Evans 2019, Feyer 2024, Wang 2026）、無向彩色型層割り当て・組合せ最適化。 |
| **§3 Method** | 1.85 p | **§3.1 2 段見栄え定式**（Canopy-Free 非対称傘被覆率＋2 軸畳み込み＋総高さ固定強凸 Water-Filling Z-Spacing、`method-two-stage`）、**§3.2 2 つの新ヒューリスティック**（Clique-Core & Shell Layering＋Visual-Defect-Driven Guided SA）、**§3.3 Adaptive Z 対応 1-hop ビューアと高速実装**。 |
| **§4 Evaluation** | 1.50 p | **§4.1 実験設定・独立可視性指標**、**§4.2 公開 6 ベンチマーク定量比較（`benchmark-visibility` 表）＋強化 MILP 1 段落補足**、**§4.3 2×2 構築×探索アブレーション＆収束曲線（`heuristic-convergence` 図）**、**§4.4 ビジュアル比較＆Adaptive Z 1-hop ビューア事例（`adaptive-z-viewer` 図）**。 |
| **§5 Discussion, Limitations & §6 Conclusion** | 0.35 p | 適用領域（座標固定・無損失リフティング）、Adaptive Z の効果帯（$K \ge 3$）・計算量トレードオフ、被験者実験の限界と将来課題。 |
| **References** | 0.50 p | 精選 20〜24 本（6.0 ページ厳守）。 |

---

## 5. 18 日間実行スケジュール（2026-12-17 → 2027-01-04 厳守）とリスク対策

### 5.1 フェーズ別・日別マイルストーン

| 期間 | フェーズ | 具体的タスクと成果物 | 検証・完了ゲート |
| --- | --- | --- | --- |
| **12/17（Day 0）** | **Phase 0：計画・基盤確定** | 本計画書および [OUTLINE.md](file:///c:/Users/shink/evico/pacificvis2027-visnotes-dan/OUTLINE.md) の確定。実験専用ブランチ `feat/visnotes-canopy-adaptive-z` 作成。 | 両リポジトリの計画整合確認・計画レビュー承認。 |
| **12/18–12/19（Day 1–2）** | **Phase 1A：独立評価器＆第 2 段 Water-Filling** | ①厳密 Union 遮蔽評価器 `experiments/visnotes_visibility.py`（$\mathrm{MVAR}$, $\mathrm{SOP}_{50}$, $B_{\mathrm{phys}}$）実装＋単体テスト。②第 2 段 Water-Filling ソルバー実装＋KKT 最適性・総高さ厳密一致テスト。③既存ベースライン解（`Greedy`, `Legacy-4Dir`）の $\mathrm{MVAR}/\mathrm{SOP}_{50}$ 実測＆Adaptive Z 単体効果の即時確認。 | 単体テスト全 pass。既存解に対する Adaptive Z の副作用有無を早期把握。 |
| **12/20–12/21（Day 3–4）** | **Phase 1B：第 1 段 Canopy-Free（C++17 拡張）** | ①`native/compact_search.cpp` へ `compute_oblique_area_table` と `SearchInputV4`（非対称 $(w^+, w^-)$＋長さ $K$ 面積テーブル CSR 差分評価）を実装。②`solve_layers_compact.py` 連携＋Python/C++ 差分一致テスト。③代表 3 データ（`DBLP-TVCG`, `Marseilles`, `DBLP-TPAMI '13–'20`）で $(\mu, \eta, \lambda)$ 較正・前処理速度検証。 | C++/Python 目的値誤差 $<10^{-9}$、同層違反 $0$、全ペア前処理が実用時間内。 |
| **12/22（Day 5）** | **Phase 1C：2 つの新ヒューリスティック実装** | ①構築軸 **Clique-Core & Shell Layering** 実装＋実行可能性テスト。②探索軸 **Visual-Defect-Driven Guided SA**（`Canopy-Flip` / `Hub-Squeeze` / `Piercing-Escape`）を C++17 へ実装＋差分整合テスト。③代表 3 データで 2×2 パイロット実行＆収束曲線確認。 | 単体テスト全 pass。2×2 比較で構築・探索それぞれの改善を確認。 |
| **★ 12/23（Day 6）** | **Phase 2：中間検証ゲート＆esa 中間報告** | 代表 3 データ＋公開 6 ベンチマークのパイロット結果を集計し、**中間検証ゲート**（下記 5.2）を判定。WebGL ビューアへ `layer_heights` と Uniform/Adaptive 切替を実装して視覚確認。esa へ中間実験報告投稿（末尾 `## 結論と今後の展望`）。 | **ゲート通過確認**（未達時は同日中に重み・オペレータ比率を微調整し再判定）。 |
| **12/24–12/26（Day 7–9）** | **Phase 3A：決定版フルベンチマーク計測** | `git_dirty=false`・単一スレッド BLAS で全 6 ベンチマーク × 全ベースライン・提案法・2×2 アブレーション（5 seed）＋収束ログを実行。独立 `STRtree`＆Union 監査（違反 0 確認）。`data/provenance.json` 更新・esa 最終実験報告投稿。 | 全実行 `verified=true`・違反 $0$・SHA-256 記録完了。 |
| **12/27–12/28（Day 10–11）** | **Phase 3B：図表・Teaser・ビューア撮影** | `scripts/` に再現可能スクリプトを作成し、3 段階 Teaser（`teaser-three-stage.pdf`）・方法図（`method-two-stage.pdf`）・収束曲線（`heuristic-convergence.pdf`）・1-hop ビューア比較図（`adaptive-z-viewer.pdf`）・`booktabs` 表（`benchmark-visibility.tex`）を自動生成。 | 全図ベクタ/高解像度・意味的命名・数値自動生成（手編集ゼロ）。 |
| **12/29–01/01（Day 12–15）** | **Phase 4A：`document.tex` 全面改訂** | 承認済み `OUTLINE.md` に沿い `document.tex` を 1 行 1 文ルールで全面刷新（6.0 ページ厳守）。`make check`（`make lint`＋Docker `texlive/texlive:latest` 厳格ビルド）を毎回通過させる。 | `make check` エラー 0・警告 0・6.0 ページ以内。 |
| **01/02–01/03（Day 16–17）** | **Phase 4B：模擬査読・数値突合・最終調整** | `paper-critical-review` スキルによる厳格模擬査読、本文・表・図と `provenance.json` の全数値突合、匿名化監査、PDF フォント・アクセシビリティ（`alt={...}`）確認、最終 `make check` ＆ PCS 投稿完了。 | 全査読ブロッカー解消・01/03 夜の余裕投稿。 |
| **01/04（Day 18）** | **予備日（締切 23:59 AoE）** | 最終確認・緊急修正用バッファ。 | 締切厳守完了。 |

### 5.2 2026-12-23 中間検証ゲート（品質基準）
1. **独立可視性指標の有意改善**：代表 3 データ（`DBLP-TVCG`, `Marseilles`, `DBLP-TPAMI '13–'20`）で、同層重なり違反 $= 0$・総高さ $K-1$ 同一を保ちつつ、提案 Full が `Legacy-4Dir` に対して **$\mathrm{MVAR}$ 上昇および $\mathrm{SOP}_{50}$ 削減**を達成し、かつ $B_{\mathrm{phys}}$・$P(z)$ の大幅悪化がないこと。
2. **2 つの新ヒューリスティックの実効寄与**：2×2 アブレーションで、**Clique-Core & Shell Layering** が DSATUR より低い初期コスト/傘遮蔽を示し、**Visual-Defect-Driven Guided SA** が同一予算の Uniform SA より速い収束または優れた最終値を示すこと。
3. **視覚的説得力と完走性**：WebGL ビューア上の Uniform vs Adaptive 切替と 3 段階試作図で、肉眼でも「傘遮蔽の解消」と「密集層の余白確保」が確認でき、全 6 ベンチマーク 5 seed 本計測が 12/26 までに完走可能な実行時間であること。

### 5.3 想定査読リスクと事前対策
- **リスク 1（循環論法批判：「自社目的関数で測って勝っただけではないか」）**
  - **対策**：最適化はペアワイズ代理和 $\Omega_{\mathrm{asym}}$ とギャップ圧 $C_k$ を用いる一方、評価指標には複数上層面の厳密幾何和集合に基づく **独立可視性指標（$\mathrm{MVAR}$, $\mathrm{SOP}_{50}$, $B_{\mathrm{phys}}$）** を採用し、目的関数と評価器を厳密分離する。
- **リスク 2（Adaptive Z-Spacing の副作用：疎な層を詰めることで遠距離ペアの斜投影遮蔽が増える可能性）**
  - **対策**：Day 1–2 に独立 Union 評価器で最優先検証し、必要に応じ $C_k$ へ跨ぎ遮蔽配分と $\beta_{\mathrm{reg}}$ を調整する。また、$K=3$ の疎データでは改善余地が小さい（あるいは中立である）事実も隠さず動作領域（operating regime）として誠実に分析する。
- **リスク 3（全ペア斜投影テーブルの前処理計算量増大）**
  - **対策**：既存 C++17 `simple_poly_overlap_status()` の交差面積計算を再利用して `compute_oblique_area_table()` をネイティブ実装し、さらに `STRtree` バウンディングボックス枝刈りと共有ペアの $\kappa < 0.05$ 枝刈りで `DBLP-TPAMI '13–'20`（$|E|=947$）でも数秒級に収める。
- **リスク 4（入力 XY 固定の前提・被験者実験不在への指摘）**
  - **対策**：座標固定は空間・地理データや既存 2D ポリゴン配置のメンタルマップを壊さずに無損失リフティングする重要設定であることを明確化し、自由 XY 変更や構造簡略化との相補関係を Discussion で整理する。また、VisNotes 6 ページ枠の Algorithm & Technique 論文として、客観幾何可視性評価＋WebGL 1-hop 事例監査に焦点を絞り、統制被験者実験は Limitations / Future Work として誠実に位置づける。

---

## 結論と今後の展望

本抜本改訂（2026-12-17）では、esa 原文 #9193 の方針と既存資産の検証結果を踏まえ、PacificVis 2027 VisNotes（6.0 ページ・2027-01-04 締切）に向けた研究の主軸を **① Canopy-Free Layering ＋ 総高さ固定の強凸 Water-Filling Adaptive Z-Spacing（C1）**、**② 核内順列改善付き Clique-Core & Shell Layering ＋ Visual-Defect-Driven Guided SA（C2）**、**③ Adaptive Z 切替対応の 1-hop WebGL ビューアおよび独立幾何和集合可視性評価（C3）** の 3 本柱へ集約した。対象データを公開 6 ベンチマークへ統一し、旧案の安全局所 XY 修復を除外・強化 MILP を 1 段落補足へ圧縮したことで、6.0 ページ枠内で見栄え向上の定式化と独自アルゴリズムの説得力を最大化できる構成が整った。

今後は、専用実験ブランチ `feat/visnotes-canopy-adaptive-z` を作成のうえ、Phase 1A（Day 1–2：独立 Union 評価器と第 2 段 Water-Filling の実装・検証）、Phase 1B–1C（Day 3–5：C++17 `SearchInputV4` と 2 つの新ヒューリスティックの実装・較正）、Phase 2（12/23：中間検証ゲート判定・ビューア拡張・esa 中間報告）を順次実行する。ゲート通過後、12/24–28 に `git_dirty=false` の決定版 6 ベンチマーク本計測と再現可能な図表自動生成を完了し、12/29–01/03 の原稿全面改訂・模擬査読・最終監査を経て、2027-01-04 締切前の余裕ある投稿を目指す。
