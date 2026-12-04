# PacificVis 2027 VisNotes に向けた研究計画（2026-12-03 先行研究統合・全面改訂版）

本計画書は、[#9193](https://vdslab.esa.io/posts/9193)（11/24）、[#9303](https://vdslab.esa.io/posts/9303)（12/01）、[#9315](https://vdslab.esa.io/posts/9315)（12/02）、`visnotes_options_study_01`（[#9330](https://vdslab.esa.io/posts/9330)）、前回の改訂メモ（[#9331](https://vdslab.esa.io/posts/9331)）、および先行研究ライブラリ（38 本の一次論文 Markdown および横断調査レポート）との徹底照合を経て、**IEEE PacificVis 2027 VisNotes（締切：2027年1月4日 23:59 AoE、最大 6 ページ・参考文献込み）** での採択水準を満たすために研究計画を根本から再設計した決定版である（[esa 統合版 #9332](https://vdslab.esa.io/posts/9332)）。 [現行の研究概要](research_overview.md)・[VisNotes 募集要項](https://pacificvis2027.github.io/contribute/short-papers/)

> **全体方針（2026-12-03 確定）**:
> - **目標と厳格ゲート**: 2027-01-04 VisNotes 投稿を目指しつつ、**2026-12-14 に厳格な Go / No-Go 判定**を行う。5 条件のうち 1 項目でも未達の場合は強行投稿を避け、EuroVis 2027 Short Papers または IEEE VIS 2027 Short Papers へ戦略転換する。
> - **スコープの集中**: 残期間で統計的妥当性を確保できない**人間被験者実験（`study/`）および非凸連続 XY–Z 協調最適化は今回の 6 ページ枠から除外**し、**① 多目的 Z 層最適化と厳密下界（C1）、② XY 保持設定・XY–Z パラドックスと安全局所修復（C2）、③ XY 保持型 2.5D インタラクティブビューア（C3）**の 3 本柱に特化する。

---

## 1. 先行研究ライブラリに基づく理論的ポジショニング（なぜ VisNotes に通るのか）

### 仮タイトル案
*Layering Sets in Space: Preserving 2D Mental Maps for Overlapping Hypergraphs via 2.5D Parallel Planes*

### 先行研究から導く「4 重の必然性」と差別化

1. **なぜ「自由な 3D ポリゴン」ではなく「XY 固定の 2.5D 平行平面」なのか（Evans et al., 2019 `#24`）**
   - Evans et al. (GD 2019 / arXiv 2020) は 3D 空間内の接触凸多角形によるハイパーグラフ描画を解析し、**2 つのハイパーエッジが 3 頂点以上を共有すると 3D 空間内で同一平面（coplanar）を強制される**ため、正則・小規模なハイパーグラフであっても 3D 接触表現を持たない例が存在することを証明した。
   - したがって、入力の 2D 座標や意味的配置を保ったまま重なりを逃がすには、頂点を Z 軸方向へ円筒・垂直柱で延長して **平行な 2.5D 平面へ層別化する表現（Qu et al., 2017 `#7` §6）が幾何学的に必然**となる。
2. **なぜ「入力 XY 保持」が PAOH / UpSet / Matrix と競合せず必要とされるのか（`#18`, `#28`, `#29`, `UpSet`）**
   - PAOH (Valdivia et al., 2021 `#18`)、Hyper-Matrix (Fischer et al., 2021 `#28`)、UpSet (Lex et al., 2014) 等の行列・タイムライン表現は既存の 2D 空間配置を破棄する。一方、空間的・解剖学的・既存の埋め込み座標に意味があるハイパーグラフでは、**頂点の 2D 位置関係（2D メンタルマップ）と全所属関係を 100% 保存する**必要がある。
   - また Oliver et al. (2024 `#5`, 2025 `#6`) は 2D 単一平面における「避けられない重なり」を要素統合・削除の**構造簡略化**で回避するのに対し、本研究は**全要素を 100% 保持したまま Z 軸へ展開する相補的解**を提供する。
3. **なぜ「4 方位対称 `proj35_4dir`」を層最適化へ組み込むのか（Qu et al., 2017 `#7` §8・McGee et al., 2019 `#2`・Feyer et al., 2024 `#23`）**
   - Qu et al. (2017) §6 は衝突しない最初の層へ置く単純な greedy first-fit に留まり、同論文 §8 結語で **「3D 多層化は重なり解消に役立つが、良い視点（good viewpoints）の探索が今後の重要課題」** と明記している。
   - McGee et al. (2019) のサーベイおよび Feyer et al. (2024) の 2D/2.5D/3D 実証研究は、2.5D 平行平面における視点操作負荷とタスク依存の遮蔽問題を指摘しており、Ware & Franck (1996) は運動視差（視点回転）による 3D 知覚改善を示した。本研究は **Qu et al. (2017) が残した「視点・遮蔽問題」を、単一視点バイアスを持たない 4 方位対称投影ペナルティ（`proj35_4dir`）として層割り当て目的に直接組み込む**ことで正面から解決する。
4. **なぜ DAG 階層描画（Network Simplex / ELK）ではなく彩色＋SA＋MILP なのか（`#30`〜`#36`, `#38`）**
   - 有向 DAG の階層描画（Sugiyama et al., 1981；Gansner et al., 1993 Network Simplex `#36`；ELK Layered `#31`）は向き制約 $z_u - z_v \ge 1$ の制約行列が全ユニモジュラであるため LP 緩和で厳密解が求まる。対照的に、無向重なりグラフ $C$ の排反制約 $|z_i - z_j| \ge 1$ は全ユニモジュラ性が崩壊し、最小層数自体が彩色数 $\chi(C)$（NP 困難）に帰着する（Jabrayilov et al., 2016 `#30` §3）。
   - 本研究の数理構造は **グラフ彩色（Brélaz, 1979 DSATUR）＋ Minimum Sum Coloring Problem（Jin et al., 2016 `#34`; Wang et al., 2013 `#35`）＋ 彩色制約付き Minimum 2-Sum（Hall, 1970; George & Pothen, 1997）＋ VLSI ネットスパン最小化（およびスパン/ギャップ抑止 ILP：Dobler & Roithinger, 2025 `#32`; Fridman et al., 2022 `#33`）** に直結する。さらに Stratisfimal Layout（Di Bartolomeo et al., 2022 `#38`）にならい、小〜中規模データにおける **厳密 MILP 解をヒューリスティクス評価の黄金基準（baseline）** として位置付ける。

### Related Work の 4 軸差別化マトリクス

| 比較軸 | 主な先行研究 | 先行研究の前提・限界 | 本研究の立ち位置 |
|---|---|---|---|
| **集合・ハイパーグラフ可視化** | Oliver (`#5`, `#6`), PAOH (`#18`), Evans (`#24`), Dobler (`#25`), MetroSets (`#26`), Hyper-Matrix (`#28`), Gisolf (`#29`), UpSet | `#5/#6` は簡略化で元要素を統合；`#18/#28/UpSet` は入力 XY を破棄；`#24` は 3 頂点共有で 3D 同一平面強制。 | **入力 XY・全所属 100% 保持**。`#24` の 3D 不能性を 2.5D 平行平面で回避し、`#5/#6` とは相補的。 |
| **2.5D ネットワーク・多層表現** | Qu (`#7` §6), McGee (`#2`), Feyer (`#23`), Arena3D (`#14`), muxViz (`#15`), Ware & Franck (1996) | `#7` は「good viewpoints」を未解決課題に残した；他は主に 2 項グラフ対象・固定層意味付け。 | 多角形ハイパーグラフへ適用し、**4 方位対称投影偽交差抑制＋1-hop 局所文脈**で視点問題を解決。 |
| **層割り当て・MSCP・ILP** | Jabrayilov (`#30`), ELK (`#31`), Dobler (`#32`), Fridman (`#33`), MSCP (`#34`, `#35`), Network Simplex (`#36`), Stratisfimal (`#38`) | DAG 前提や 1 次元線形配置が中心で、非等号彩色制約＋3D 貫通＋斜投影偽交差を同時最適化する定式化がない。 | 彩色制約付き $B+\alpha F+\gamma P+\lambda \bar{C}_{\mathrm{fp,4dir}}$ 定式化とクリーク二次和カット付き MILP を提示。 |
| **2D ポリゴン配置・整形** | Qu (2022 `#1`), `solve_polygon_layout.py` (`paper` / `scalable` / `arranged`) | 2D 美観の最適化のみを追い、共有 0 重なり爆発で $\omega(C), K$ を倍増させる（XY–Z パラドックス）。 | パラドックス解明＋**$C$・$K$ 不変・悪化 0 面・新規包含 0 組**の 3 制約局所修復を確立。 |

---

## 2. 3 本柱（C1 / C2 / C3）の技術仕様と先行監査に基づく修正要件

### C1：多目的 Z 層最適化と強化 MILP 厳密下界（[solve_layers_compact.py](solve_layers_compact.py)・[compact_search.cpp](native/compact_search.cpp)・[visnotes_exact.py](experiments/visnotes_exact.py)）

重なりグラフ $C=(E, E(C))$ の適正彩色制約 $z_i \ne z_j$（$(i,j)\in E(C)$）の下で、以下を最小化する：

$$
\min_{z \in \{0,\dots,K-1\}^{|E|}} \; B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z) + \lambda \, \bar{C}_{\mathrm{fp, 4dir}}(z)
$$

1. **各目的項の理論根拠と定義の精密化**:
   - $B(z)=\sum_v s_v$（総柱長）の平坦プラトーとハブ犠牲を、$F_{\mathrm{shared}}(z)$ の代数的サンドイッチ定理 $\frac{1}{2}\sum_v d_v s_v^2 \le F_{\mathrm{shared}}(z) \le \frac{1}{4}\sum_v d_v^2 s_v^2$ に基づく $F_{\mathrm{scaled}}(z)$ が解消する（[上下界の導出](docs/visnotes-span-bound.md)）。
   - $P(z)$ は非所属面による垂直柱貫通の視点不変 3D 指標（次期実装では厳密内部貫通 `v_low < fz < v_high` と境界層非所属一致を明示分離）。
   - **$\bar{C}_{\mathrm{fp, 4dir}}(z)$（`proj35_4dir`）**: 仰角 $35^\circ$・4 方位（$45^\circ, 135^\circ, 225^\circ, 315^\circ$）における非共有ポリゴン間の投影誤交差（FP）の 4 方位平均（$0.25 \sum_{\theta}$、実験パラメータ実重みは `weight = 0.5, 1.0`）。180° 反射対称性により Z 反転（$z \mapsto K-1-z$）不変性を保ち、特定方位（例：`az=45°` 改善・`az=225°` 悪化）への過適合を防ぐ。
2. **C++ 移植と計算量設計の是正（ボトルネック対策）**:
   - Python 版で `base_py`（`4.48s`）から `proj35_4dir_w10`（`12.11s`）へ増大した主因は、`ShiftCosts` キャッシュ（$\gamma>0$ の時点で既に無効）ではなく、候補評価ごとのテーブル全走査および [compact_search.cpp](native/compact_search.cpp#L279-L280) の全コスト再評価にある。
   - 移植時は ① 180° 対称性を用いた **2 軸対称畳み込み**（テーブルサイズ半減）、② 非共有ペナルティペアの **CSR（Compressed Sparse Row）隣接リスト化**による移動辺のみの $O(\deg_{\mathrm{non}})$ 差分更新、③ 候補ペア抽出前処理への **`STRtree` 空間索引導入**（`E=947` 級での全ペア 44.8 万組走査回避）を必須とする。
3. **強化 MILP（`visnotes_exact.py`）の根本再設計**:
   - 現行 [visnotes_exact.py](experiments/visnotes_exact.py#L64-L96) は $z_i$ 上の線形制約のため $x_{ik}=1/K$ で root LP 下界が `0` に潰れ（`organ_hematolymphoid` E=24 で gap `94.7%`）、さらに $\gamma P(z)$ も未実装だった。
   - **修正仕様**:
     1. **非零化有効不等式**: 重なりペア $(i,j)\in E(C)$ に対する $\mathrm{square}_{ij} \ge 1$、頂点別クリークスパン下界 $\mathrm{span}_v \ge \omega(C[I(v)]) - 1$、極大クリーク $Q$（$|Q|=q$）に対する二次和カット $\sum_{\{i,j\}\subseteq Q}\mathrm{square}_{ij} \ge \frac{q^2(q^2-1)}{12}$ を導入し、root LP 下界を厳密に非零化する。
     2. **順序・積定式化と $P(z)$ 線形化**: Jabrayilov et al. (2016 `#30` §4.1–4.2) の `EXT` vs `CGL` 順序定式化を参考に累積順序変数でスパンおよび $P(z)$ を線形化する。
     3. **厳密対象の明示**: 3D 核心目的（$B+\alpha F+\gamma P$）に対する大域厳密下界の算出を主軸とし、`proj35_4dir`（$|z_i-z_j|$ 依存項）については小規模例での距離バイナリ $\delta_{ij,d}$ 線形化の計算量可否を検証して範囲を明確にする。
4. **必須ベースライン・アブレーション**:
   - `greedy` 3 順、`dsatur`、**`dsatur+free`（SA 0 回の自由辺座標降下）**、`tree_sa`、`base`（`B+αF+γP`）、`proj35_single`（単視点アブレーション）、`proj35_4dir`（`weight = 0.5, 1.0`）、`per-stage warm-start`（$K+1, K+2$）、`no-shift` を比較する。
   - **TP / FP 分離報告（必須）**: すべての投影表で、共有なし誤交差（**FP**）と共有あり真交差（**TP**）を必ず分離報告し、あわせて 4 方位の**平均・最悪方位 `max_dir`・方位間標準偏差**を提示する。

### C2：XY–Z パラドックスの解明と安全局所修復（退化点分離＋3 制約修復）

1. **XY–Z パラドックスの一次定量（数値修正済み）**:
   - [visnotes_agenda_b_01](results/experiments/visnotes_agenda_b_01/run-02/esa-post.md#L22-L25) の一次計測では、`original`（共有 0/1/2/≥3 重なり = `2,422 / 776 / 425 / 808`, 下界 `39` / DSatur `39`）に対し、2D 正多角形化・配置調整を行うと以下のように偶然重なりが爆発し層数が倍増する：
     - `paper`: `5,940 / 1,006 / 517 / 844`、下界 `76` / DSatur `76`（$B=10{,}402$）
     - `scalable`: `5,420 / 968 / 508 / 838`、下界 `71` / DSatur `72`（$B=9{,}761$）
     - `arranged`: `5,255 / 962 / 508 / 839`、下界 `69` / DSatur `71`（$B=9{,}837$）
2. **Qu et al. (2017 `#7` §4) 4 原則に基づく 3 制約安全局所修復**:
   - 過去の `visnotes_agenda_b_01` では、彩色固定であっても `original` で非所属頂点包含が増加（`3,758 → 3,783`, 悪化 57 面・新規包含 135 組）し、`dblp_tvcg` でも局所悪化 107 面・新規包含 26 組が生じたため不採用となっていた。
   - そこで本改訂では、① **退化点分離**: `cleaned_masuta` の座標衝突（`minimum_node_distance=0.0`）を重なりグラフ $C$ 不変の範囲で最小分離し（原則①）、② **3 制約局所形状修復**: **（i）重なりグラフ $C$ 完全不変、（ii）層数 $K$・既存割当完全不変（新規非所属包含 $=0$ 組、原則②）、（iii）ポリゴン品質の非悪化（悪化 $=0$ 面、`--shape-tolerance 0.0`、原則③）** をハード制約として課し、Z 層を壊さず 2D 可読性のみ改善する安全な境界を実証する。

### C3：XY 保持型 2.5D インタラクティブビューアと 1-hop メンタルマップ保持（[viewer_visnotes.html](viewer_visnotes.html)・[viewer_visnotes.js](viewer_visnotes.js)）

1. **エンジニアリング統一事項（査読・Artifact 対策）**:
   - **パディング統一**: `generate_fig1_teaser.py` L299（`0.15` ハードコード → `72` 辺）と `viewer_visnotes.js` L352 / `option1_focus_context.py` L70（`0.02 * xy_span` → `87` 辺）の不整合を解消し、全スクリプト・ビューアを **`pad = 0.02 * xy_span`** へ統一する。
   - **オフライン再現性**: `viewer_visnotes.html` L10–11 の外部 CDN（`cdn.jsdelivr.net`）読込を廃止し、Three.js モジュールをリポジトリ内にローカル同梱して完全オフライン動作を保証する。
2. **1-hop メンタルマップ指標と反実仮想評価**:
   - 「全層一括表示」や「無最適化 Z（`greedy-input`）」を対照とした反実仮想比較により、提案 2.5D（`proj35_4dir`）＋ 1-hop 抽出が **XY 相対配置 100% 保存・焦点切替時の文脈 Z 層 100% 一致（メンタルマップ保持）・3D 貫通および 4 方位 FP 削減** を両立することを定量・事例・1 分補足動画で示す（あわせて 1-hop 72/87 辺規模でも依然 $\chi=10$ を要することを明示）。

---

## 3. ベンチマーク構成とデータガバナンス規定

1. **主軸ベンチマーク（`masuta.csv` 中心）**:
   - `cleaned_masuta`（375 辺・454 頂点、`minimum_node_distance=0.0` 分離前後比較）および臓器別サブグラフ 3 種（`organ_hematolymphoid` E=24, `organ_urologic` E=31, `organ_gynecologic` E=41）。
   - **データガバナンス・表記規定**: 原本データ非上書き原則に従い、`masuta.csv` / `cleaned_masuta` 内の原本由来タイポ（`"probate"`, `"carcinma"` 等）は処理パイプライン上で追跡記録したまま保持する。公開可否に応じて「実名表記」または「決定論的匿名 ID 表記（例：`V_i`, `E_j`）＋匿名座標／公開データのみ配布」へ統一する。
2. **既存・新規公開ベンチマーク（`dblp_tvcg` ＋ 公開 2〜3 件追加）**:
   - 既設：`dblp_tvcg`（1,008 頂点・429 辺）、`dblp_tpami`、`marseille_fixed`。
   - **新規追加候補（Oliver et al. `#5/#6` 系および公開データから 2〜3 件選定）**: `TOR 2013–2020`、`TPAMI 2013–2020`（`E=947` 規模での `STRtree` スケーリング検証含む）、`Vispubdata`、`WTO RTA` / `Museum` 等から構造特性の異なる 2〜3 件を選定。
   - **固定 XY 座標の調達規約（必須）**: 座標を持たない公開データに対しては、**実験開始前に単一の決定的 2D 配置（既存公開座標または決定論的初期配置）を「固定入力 XY」として凍結保存**し、最適化の都合で後から XY を変更しない（C2 の比較公平性を担保）。

---

## 4. IEEE VGTC 6 ページ構成・図表設計・Go/No-Go 基準・実行計画

### 4.1 ページ配分（全 6.0 ページ厳守・参考文献込み）

| セクション | 分量 | 内容と対応図表 |
|---|---:|---|
| **Abstract & §1 Introduction** | 1.00 p | 2D メンタルマップ保持の必要性、**Fig. 1（Teaser）**、C1–C3 の 3 貢献と仮説。 |
| **§2 Related Work & Design Rationale** | 0.85 p | 4 軸比較表（**Table 1**）、`#24` 3D 同一平面不能性＋`#7/#23` 視点遮蔽問題＋`#30/#34/#38` 最適化位置付け。 |
| **§3 Multi-Objective Layer Optimization (C1)** | 1.35 p | $B/F/P$/`proj35_4dir` 定式化、C++ CSR 差分探索、強化 MILP 下界、**Fig. 2**。 |
| **§4 XY-Preserving Local Repair & XY–Z Paradox (C2)** | 0.80 p | XY–Z パラドックス実証（**Fig. 3**）、`min_distance=0.0` 分離と 3 制約安全局所修復。 |
| **§5 Interactive Viewer & Evaluation (C1–C3)** | 1.40 p | 1-hop 事例・メンタルマップ保持（**Fig. 4**）、全ベンチマーク TP/FP・`max_dir`・アブレーション・MILP ギャップ表（**Table 2** + **Fig. 5**）。 |
| **§6 Limitations, Conclusion & References** | 0.60 p | 高密度限界・将来課題（動的化・被験者評価）＋精選文献（20〜28 本、6.0p 厳守）。 |

### 4.2 2026-12-14 厳格 Go / No-Go 判定基準（全 5 条件）

1. **C1-C++ 達成**: `proj35_4dir` C++ 版（CSR 差分評価＋`STRtree` 前処理）が動作し、`cleaned_masuta` で実用速度（目標 $\le 2\text{s}$ 級）かつ `base` 比で 4 方位最悪 `FP`（`max_dir`）を明確削減し、**TP / FP 分離表**と 4 方位別統計が出力済み。
2. **MILP 強化達成**: 強化版 [visnotes_exact.py](experiments/visnotes_exact.py) が $P(z)$ 線形化と非零化有効不等式（クリーク二次和下界等）を実装し、`organ_hematolymphoid` ($E=24$) 等の小規模群で旧 gap `94.7%` から実効ギャップ（目標：root LP 非零化＋gap $30\%$ 以下、または 600s 以内の厳密解／強下界）へ改善。
3. **公開データ凍結・計測完了**: `dblp_tvcg` に加え新規公開データ 2〜3 件の固定 XY 凍結・`STRtree` 前処理・全手法ベンチマーク計測が完走。
4. **C2 安全性実証完了**: `min_distance=0.0` 分離と 3 制約局所修復で「$C$ 変化 $=0$・$K$ 悪化 $=0$・悪化面 $=0$・新規包含 $=0$」が全対象で独立検証済み。
5. **C3 整合完了**: `pad = 0.02 * xy_span` 統一（`72` vs `87` 齟齬解消）、Three.js ローカル同梱、1-hop 反実仮想メンタルマップ比較図と 1 分動画シナリオが実寸 6p PDF で確認可能。

### 4.3 2026-12-03 → 2027-01-04 実行スケジュール

- **Phase 1（12/03 〜 12/08）**: C++ 版 `proj35_4dir`（2 軸対称畳み込み・CSR 差分）＋`STRtree` 前処理実装、強化 `visnotes_exact.py` 実装・プロトタイプ計測、C2 3 制約修復・`min_distance=0.0` 分離実装、`pad = 0.02 * xy_span` 統一＆Three.js ローカル化、新規公開データ 2〜3 件の固定 XY 凍結。
- **Phase 2（12/09 〜 12/13）**: 決定版統合ベンチマーク（`dsatur+free`, `per-stage warm-start`, `no-shift`, TP/FP・4 方位 `max_dir`, MILP ギャップ, C2, C3 メンタルマップ）全件実行・独立 `STRtree` 検証・esa 実験報告。
- **Phase 3（12/14）**: **Go / No-Go 最終判定**（未達時は EuroVis 2027 Short Papers 等へ即座に切替）。
- **Phase 4（12/15 〜 12/25）**: VisNotes 6p 英語初稿・Fig. 1–5 / Table 1–2 高解像度レンダリング・1 分補足動画収録。あわせて先行研究ライブラリの未確認事項（`#13`〜`#21` 一部 DOI、`#32` Dobler & Roithinger 2025 採録状況、および 2026 年最新会議録の網羅確認）を完了する。
- **Phase 5（12/26 〜 01/04 23:59 AoE）**: 模擬査読・6.0 ページ厳守調整・全数値と保存 JSON の突合・匿名化監査・PCS 投稿（1/3 完了目標）。
