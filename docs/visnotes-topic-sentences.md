# PacificVis 2027 VisNotes 初稿トピックセンテンス案（5章構成・公開データ限定）

> **想定投稿先**: IEEE PacificVis 2027 VisNotes（最大 6.0 ページ・参考文献込み／締切 2027-01-04 23:59 AoE）
> **仮タイトル案**: *Layering Polygons in Space: Multi-Objective 2.5D Layer Optimization for XY-Preserved Hypergraph Visualization*
> **構成方針**: `posts/7439` 準拠の 5 章構成。主軸を **C1（多目的 2.5D 層最適化＋強化 MILP 下界認証）** に一本化し、**C2（XY–Z パラドックス＋3 制約安全局所 XY 修復）** を前段支援、**C3（グローバル Z 共有 1-hop ビューア）** を後段支援として配置。方針 A+・Free-XY 共最適化および未公開ドメインデータ（`masuta.csv`）は本編から外し、Discussion・展望に位置づける。
> **未計測表記**: 公開データ側で追加計測・図表再生成が必要な箇所は `[未計測: ...]` / `[要再生成: ...]` で明示している。

---

## Abstract

### 文1: 背景と重要性
**トピックセンテンス**:
```
ポリゴンベースのハイパーグラフ可視化は多項関係の集合構造と要素数を直感的に表現できるが、
高密度データでは2D平面上のポリゴン重なりにより輪郭・共有頂点・所属関係の判読が困難になる。
```

**内容**:
- ハイパーグラフ可視化（共著ネットワーク、友人・接触ネットワークなど）の重要性
- ポリゴン表現（各ハイパーエッジを閉多角形で描く表現）の利点
- 高密度データにおける2Dポリゴン重なりと非所属頂点の偽包含による可読性破綻

### 文2: 既存手法の問題点
**トピックセンテンス**:
```
既存の構造簡略化や行列系手法は要素の集約・削除や入力XY座標の破棄を伴い、
また2.5D平行平面へ分離するQu et al.の手法は素朴な貪欲配置にとどまるため、
垂直柱の散乱・非所属ポリゴンへの貫通・斜め視点での偽交差が生じる。
```

**内容**:
- 構造簡略化（Oliver et al. 2024, 2025）や行列・路線図系手法との前提の違い（全要素・2Dメンタルマップ保持の必要性）
- 自由3D接触多角形の幾何的不能性（Evans et al. 2019）と2.5D平行平面の必然性
- Qu et al. (2017) §6 の貪欲配置が残した柱散乱・貫通・視点問題（§8 未解決課題）

### 文3: 提案手法の概要
**トピックセンテンス**:
```
本研究では、入力の頂点・所属関係・2D座標を保持したまま、柱長・二次凝集・非所属貫通・
4方位対称斜投影誤交差を同時最小化する多目的2.5D層最適化と強化MILP下界認証を中核とし、
前段の3制約安全局所XY修復と後段のグローバルZ共有1-hopビューアで支える可視化枠組みを提案する。
```

**内容**:
- 主軸（C1）: 無向重なり制約 $|z_i - z_j| \ge 1$ 下での4項複合目的＋CSR増分評価SA＋強化CGL/クリークカットMILP下界認証
- 前段（C2）: XY–Zパラドックスを回避する3制約安全局所XY修復（$\Delta C=0, \Delta K=0$, 悪化0面, 新規包含0）
- 後段（C3）: 大域Z層を固定共有する1-hop Focus+Context 2.5D WebGLビューア

### 文4-5: 実験結果
**トピックセンテンス**:
```
既存研究および簡略化論文で用いられた6種の公開ベンチマーク（最大2,054頂点・947ハイパーエッジ）に対する評価の結果、
提案層最適化は貪欲基準比で総柱長を13.0%–65.0%、非ゼロ貫通数を49.8%–80.0%削減し、
4方位対称投影項により非自明4データで平均偽交差を中央値11.2%、最悪方位偽交差を14.6%さらに低減することを実証した。
```

**内容**:
- 公開6データセットでの定量優位（6件中5件で理論下界 $K=\omega(C)$ に到達、全181実行で独立 `STRtree` 違反0）
- C++ CSR増分探索の高速性（$E \le 635$ で `0.08–0.40s`、旧根付き木SA比121倍〜312倍高速）
- 強化MILPによる厳密下界認証（合成3例 `0.00%` 厳密解、公開 `dblp_tpami` 認証ギャップ `100.0% → 1.52%`、`[未計測: 中層数公開データでのMILPギャップ XX.X%]`）
- C2安全局所修復（公開 `dblp_tvcg` で351/361面改善、平均正多角形比 `-41.9%`、悪化0面・$\Delta C=\Delta K=0$）

### 文6: 応用可能性
**トピックセンテンス**:
```
さらにDBLP共著ネットワークの事例検証と反実仮想評価により、グローバルZ共有1-hopビューアが
ハブ切替時の文脈Z層一致率を43.8%から100.0%へ保ちつつ局所読解を支援することを示し、
2D空間配置と全所属関係の厳密保持が求められるハイパーグラフ分析への実用性を明らかにする。
```

**内容**:
- 公開 `dblp_tvcg`（ハブ `Min_Chen` 等）における1-hopスパン・貫通・視覚コントラスト改善
- 独立1-hop再彩色との反実仮想比較によるメンタルマップ保持の定量実証
- 構造簡略化手法と相補的な厳密2.5D可視化選択肢としての価値

---

## 1. Introduction

### 段落1: 問題の重要性とモチベーション

**トピックセンテンス**:
```
ハイパーグラフは共著関係や社会・接触グループなどの多項関係を自然に表現するデータ構造であり、
ポリゴンベースの可視化は各ハイパーエッジの広がりと要素数を直感的に示す有力な手法である。
```

**書くべき内容（箇条書き）**:
- □ ハイパーグラフ可視化の実用例を2–3例
  - 学術共著ネットワーク（DBLP 論文・著者グループ）
  - 社会・接触ネットワーク（高校内友人クリーク等）
  - 空間・ドメイン固有の多項関係（既存2D配置が意味を持つデータ）
- □ ポリゴン表現（Qu et al. 2017, 2022）の利点
  - 頂点を多角形の角として配置することで集合の広がり・重複・要素数（多角形の次数）を直感的に読める
- □ 高密度データにおける2D平面の限界
  - ポリゴン同士の激しい重なりにより輪郭追跡・共有頂点の識別が困難
  - 非所属頂点が他ポリゴン内部に入り込む「偽包含（False Inclusion）」が発生
- □ 既存解決策との相補性（なぜ全要素＋2D XY座標保持なのか）
  - 行列・タイムライン・路線図系（UpSet, PAOH, Hyper-Matrix, MetroSets）は入力2D座標を破棄
  - 構造簡略化（Oliver et al. 2024, 2025）は要素の統合・削除を伴う
  - 2Dメンタルマップと全所属関係を100%厳密に保ったまま確認したい場面では相補的な解が必要

### 段落2: 既存手法の問題点

**トピックセンテンス**:
```
自由な3D空間での接触多角形表現は3頂点以上を共有する辺対で同一平面を強制されるため一般には不可能であり、
2.5D平行平面へ分離するQu et al.の手法も素朴な貪欲層割り当てにとどまるため、柱の散乱・貫通・視点遮蔽が残る（図1(a)）。
```

**書くべき内容（箇条書き）**:
- □ 自由3Dではなく2.5D平行平面を選ぶ幾何学的必然性（1–2文で簡潔に）
  - Evans et al. (2019)：3頂点以上共有でcoplanar強制 → 自由3D接触多角形表現が不能
  - 頂点を垂直柱で結ぶ2.5D平行平面（Qu et al. 2017 §6）なら構造的に回避可能
- □ 直接先行研究 Qu et al. (2017) §6 の限界（**詳細は書かない、Related Workへ**）
  - 衝突しない最初の層へ置く貪欲法（greedy first-fit）のみ
  - 層数・垂直柱長・非所属ポリゴンへの柱貫通を最適化していない
  - 同論文 §8 自身が「良い視点（good viewpoints）の探索」を未解決課題として明記
- □ 見落とされていた2つの連鎖課題
  - 単一斜め視点のみ最適化すると反対方位の偽交差が悪化する「単視点バイアス」
  - 前処理として2Dポリゴン整形を無制約にかけると偶然重なり（`0-shared`）が増殖し2.5D層数・柱長が悪化する「XY–Zパラドックス」
- □ 図1(a)（Teaser左：`dblp_tvcg` の貪欲2.5Dにおける長い垂直柱と非所属貫通）への参照

### 段落3: 本研究のアプローチ

**トピックセンテンス**:
```
本研究では、無向重なり制約下での多目的2.5D層最適化と厳密下界認証（C1）を主軸とし、
前段の安全局所XY修復（C2）と後段のグローバルZ共有1-hopビューア（C3）で前後を支える一貫パイプラインを提案する（図1(b)）。
```

**書くべき内容（箇条書き）**:
- □ 主軸（C1）の基本アイデア
  - 柱総長 $B$・代数的サンドイッチ定理に裏付けられた二次凝集 $F_{\mathrm{scaled}}$・非所属柱貫通 $P(z)$・180°反射対称4方位斜投影誤交差 $\bar{C}_{\mathrm{fp,4dir}}$ を同時最小化
  - `STRtree` 空間索引＋CSR増分評価によるC++17焼きなまし法（SA）で実時間級探索
  - 強化CGL/クリークカットMILPにより解品質の厳密下界を理論認証
- □ 前段の支え（C2）の基本アイデア
  - XY–Zパラドックスを回避するため、重なりグラフ $C$ 不変・層数 $K$ 不変・品質非悪化（悪化0面・新規包含0）の3ハード制約下で2D多角形形状を安全改善
- □ 後段の支え（C3）の基本アイデア
  - 大域Z層を固定共有したまま局所1-hop Focus+Contextを抽出し、貫通警告リング・Zスライス帯ゴースト・Accordion展開により高層データでもハブ切替時の空間メンタルマップを100%保持
- □ 図1(b)（Teaser右：`dblp_tvcg` ハブ `V103: Min_Chen` でのZスパン圧縮・貫通削減・4方位偽交差抑制）への参照

### 段落4: 本研究の貢献（箇条書き）

**トピックセンテンス**:
```
本研究の貢献は以下の3点である。
```

**書くべき内容（箇条書き形式で）**:
```
本研究の貢献は以下の通りである：

(1) 【主軸 C1】4方位対称・多目的2.5D層最適化と強化MILP下界認証の提案
    無向ポリゴン重なり制約 |z_i - z_j| >= 1 の下で柱長 B・二次凝集 F_scaled
    （代数的サンドイッチ定理付き）・非所属貫通 P(z)・180°反射対称4方位斜投影誤交差
    C_fp,4dir を同時最小化するCSR増分評価SA、および極大クリーク二次和・Fiedlerカットを
    統合した強化CGL MILP定式化を提示する。

(2) 【前段の支え C2】XY–Zパラドックスの分析と3制約安全局所XY修復の確立
    無制約な2Dポリゴン整形が非共有重なりや新規包含・品質悪化を招く構造を整理し、
    重なりグラフ不変・層数不変（新規非所属包含0）・品質非悪化（悪化0面）の3ハード制約下で
    2D可読性を安全改善する局所修復手法とその斜投影トレードオフを明らかにする。

(3) 【後段の支え C3 と公開ベンチマーク評価】グローバルZ共有1-hopビューアと体系的評価
    完全オフラインWebGL 2.5Dビューア（貫通リング・Zゴースト・Accordion）を構築し、
    既存研究・簡略化論文の公開6ベンチマークにおける定量評価・アブレーション・
    DBLP事例検証および反実仮想メンタルマップ監査により有効性と適用境界を実証する。
```

---

## 2. Related Work

### 段落1: 集合・ハイパーグラフ可視化と構造簡略化

**トピックセンテンス**:
```
集合およびハイパーグラフの2D可視化は、領域包絡・行列・路線図・ポリゴン表現へと発展してきたが、
大規模・高密度データに対する既存手法の多くは入力XY座標の破棄または要素の構造簡略化を前提としている。
```

**書くべき内容（箇条書き）**:
- □ 集合可視化の分類体系（Alsallakh et al. 2016）と非ポリゴン表現
  - 包絡線・領域系：Bubble Sets（Collins et al. 2009）、KelpFusion（Meulemans et al. 2013）、Untangling Euler Diagrams（Riche & Dwyer 2010）→ 入力XYを保てるが高密度で2D混雑
  - 行列・タイムライン・路線図系：UpSet（Lex et al. 2014）、PAOH（Valdivia et al. 2021）、Hyper-Matrix（Fischer et al. 2021）、MetroSets（Jacobsen et al. 2021）→ 入力XY座標を破棄して再配置
  - 近年の視覚分析・理論：Gisolf et al. (2026)、HINTs（Lee & Ma 2025）、点線接続表現の複雑性（Dobler et al. 2026）
- □ ポリゴンベース表現と構造簡略化の系譜
  - Qu et al. (2017, 2022)：多項関係を閉多角形で表現し、4つの描画品質原則と自動整形最適化を提案
  - Oliver et al. (2024, 2025)：原子簡略化操作・二部グラフのトポロジカルブロック分解により避けられない重なりを特定・簡略化
- □ 本研究との関係（相補性）
  - 要素を統合・削除せず、入力XY座標と全所属関係を100%保持したままZ軸へ分離する厳密可視化として相補的に機能

### 段落2: 2.5D平行平面可視化と視点・遮蔽問題

**トピックセンテンス**:
```
多層ネットワークや多項関係の空間表現では、自由3D配置に伴う幾何的不能性と遮蔽を避けるため
平行な2D平面を積層する2.5D表現が検討されてきたが、ポリゴンハイパーグラフにおける視点依存の遮蔽最適化は未解決であった。
```

**書くべき内容（箇条書き）**:
- □ 自由3D凸多角形表現の限界
  - Evans et al. (2019)：3頂点以上共有する2つのハイパーエッジは3D空間で同一平面を強制されるため、小規模な正則ハイパーグラフでも接触凸多角形表現が存在しないことを証明
- □ 直接先行研究 Qu et al. (2017) §6/§8
  - 2.5D平行平面と垂直柱のメタファを導入したが、層割り当ては貪欲first-fitのみ
  - §8結語で「良い視点（good viewpoints）の探索」を重要未解決課題と明記したまま、後続研究は2D整形・2D簡略化へ移行
- □ 2.5D多層ネットワークの知覚・遮蔽研究
  - サーベイとツール：McGee et al. (2019)、Arena3D（Pavlopoulos et al. 2008）、muxViz（De Domenico et al. 2015）
  - 認知・視線実証：Ware & Franck (1996) の運動視差効果、Feyer et al. (2024) の2D/2.5D/3Dタスク比較、Wang et al. (2026) の立体視・2.5D視線計測
- □ 本研究の差別化
  - Qu et al. (2017) §8 の視点問題に対し、単視点バイアスを持たない4方位対称斜投影偽交差ペナルティ $\bar{C}_{\mathrm{fp,4dir}}$ を層最適化へ直接組み込み、1-hop Focus+Contextで遮蔽とメンタルマップ問題に応答

### 段落3: 階層描画・グラフ彩色・組合せ最適化

**トピックセンテンス**:
```
有向非巡回グラフ（DAG）の階層描画と異なり、2.5Dポリゴンの無向重なり制約は全ユニモジュラ性が崩壊してNP困難となるため、
グラフ彩色・最小和配置・厳密ILP基準を統合した専用定式化が必要である。
```

**書くべき内容（箇条書き）**:
- □ DAG階層描画との数理的断絶
  - Sugiyama et al. (1981)、Network Simplex（Gansner et al. 1993）：有向制約 $z_u - z_v \ge 1$ は全ユニモジュラ性を持ちLP緩和で多項式時間可解
  - 無向排反制約 $|z_i - z_j| \ge 1$ では全ユニモジュラ性が崩壊し、最小層数決定だけでグラフ彩色数 $\chi(C)$（NP困難）に帰着（Jabrayilov et al. 2016 §3）
- □ 関連する組合せ最適化・ILP研究
  - 彩色・順序最適化：DSATUR（Brélaz 1979）、Minimum Sum Coloring Problem（Jin et al. 2017; Wang et al. 2013）、Minimum 2-Sum（George & Pothen 1997）
  - 階層・スパン最適化ILP：CGL累積順序定式化（Jabrayilov et al. 2016）、スパン/ギャップ抑止ILP（Dobler & Roithinger 2025）、階層ハイパーグラフ直交配線MIP（Fridman et al. 2022）、厳密ILPをヒューリスティクス評価基準に据える Stratisfimal Layout（Di Bartolomeo et al. 2022）
- □ 本研究の差別化
  - 無向彩色制約下で柱スパン・二次凝集・3D貫通・4方位斜投影偽交差を同時定式化し、高速なCSR増分SAと極大クリーク・Fiedler・サンドイッチカット強化CGL MILPを結合
- □ **表1（Table 1: 先行研究との4軸差別化マトリクス）** への参照（①集合・ハイパーグラフ可視化、②2.5D多層・視点遮蔽、③層割り当て・ILP、④2Dポリゴン整形）

---

## 3. Proposed Method

**セクション名の候補**:
- **Proposed Method**（簡潔・無難）
- **Multi-Objective 2.5D Layering and Supporting Pipeline**（構成が明確）

---

### 3.1 Problem Formulation and Pipeline Overview

**トピックセンテンス**:
```
2D座標が与えられたハイパーグラフ H=(V,E) に対し、面積重なりを持つポリゴン対を異なる整数層へ分離する
適正彩色制約の下で、前段の安全局所XY修復（C2）・主軸の多目的Z層最適化（C1）・後段の1-hop可視化（C3）を連結する。
```

**書くべき内容（箇条書き）**:
- □ 入力と幾何定義
  - ハイパーグラフ $H=(V,E)$、各頂点 $v\in V$ の2D座標 $\mathbf{p}_v=(x_v,y_v)$、ハイパーエッジ $e_i \in E$（頂点集合 $V_i \subseteq V$、$|V_i|\ge 3$ の単純多角形 $P_i$）
  - 無向重なりグラフ $C=(E, E(C))$：内部交差面積 $\operatorname{area}(P_i \cap P_j) > 10^{-9}$ の組を辺とする（境界接触のみは同層許容）
- □ 出力とハード制約
  - 整数層割り当て $z_i \in \{0, \dots, K-1\}$
  - 無向重なり排反制約（適正彩色制約）：$|z_i - z_j| \ge 1 \quad (\forall (i,j)\in E(C))$
  - 全頂点・全ハイパーエッジ・全所属関係の100%保持と2Dメンタルマップの保存
- □ 3段階パイプラインの全体像（図2：パイプライン図）
  1. **前段（C2）**: 防御的退化頂点ガード＋3制約安全局所XY修復（$\Delta C=0, \Delta K=0$）
  2. **主軸（C1）**: 多目的2.5D層最適化（CSR増分SA）＋強化CGL/クリークカットMILPによる最適性下界認証
  3. **後段（C3）**: グローバルZ共有型1-hop Focus+ContextオフラインWebGLビューア

---

### 3.2 Multi-Objective 2.5D Layer Optimization (C1: Core)

#### 段落1: 複合目的関数と代数的サンドイッチ定理

**トピックセンテンス**:
```
主軸となる層最適化では、総垂直柱長 B(z)・正規化二次凝集 F_scaled(z)・非所属柱貫通 P(z)・
4方位対称斜投影誤交差 C_fp,4dir(z) の4項複合目的 J(z) を最小化する。
```

**書くべき内容（箇条書き）**:
- □ 複合目的関数の定義
  $$\min_{z} \; J(z) = B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z) + \lambda \bar{C}_{\mathrm{fp,4dir}}(z)$$
  - 標準重み（`proj35_4dir_w10`）：$\alpha = 0.25,\ \gamma = 0.25,\ \lambda = 1.0$
- □ 総垂直柱長 $B(z)$ の定義と単体最適化の構造的欠陥
  - $s_v(z) = \max_{i\in I(v)} z_i - \min_{i\in I(v)} z_i$、$B(z) = \sum_{v\in V} s_v(z)$
  - 欠陥①：最小層・最大層の間にある内部エッジの移動が $\Delta B = 0$ となる「平坦プラトー」
  - 欠陥②：低次数頂点複数個を縮めるために高次数ハブ頂点のスパンが犠牲になる「ハブ犠牲」
- □ 正規化二次凝集 $F_{\mathrm{scaled}}(z)$ と代数的サンドイッチ定理
  - $W_{ij} = |V_i \cap V_j|$、$a_{ij} = W_{ij} + \varepsilon$（$\varepsilon = 10^{-5}$）、重み付きラプラシアン $L = \operatorname{diag}(A\mathbf{1}) - A$、正規化係数 $\sigma = (\max_{i,j}|L_{ij}|)^{-1}$、$F_{\mathrm{scaled}}(z) = 2\sigma \sum_{i<j} a_{ij}(z_i - z_j)^2$
  - 共有重み二次和 $F_{\mathrm{shared}}(z) = \sum_{i<j} W_{ij}(z_i - z_j)^2$ に対する代数的サンドイッチ定理（[visnotes-span-bound.md](visnotes-span-bound.md)）：
    $$\frac{1}{2}\sum_{v\in V} d_v s_v(z)^2 \;\le\; F_{\mathrm{shared}}(z) \;\le\; \frac{1}{4}\sum_{v\in V} d_v^2 s_v(z)^2$$
  - 役割：内部エッジに厳密凸勾配を与えてプラトーを解消し、高次数ハブ（大 $d_v$）ほど強い二乗ペナルティで自動保護

#### 段落2: 非所属柱貫通と180°反射対称4方位斜投影誤交差

**トピックセンテンス**:
```
3D空間での誤読と斜め視点での遮蔽を直接抑えるため、視点不変の非所属柱貫通 P(z) と、
180°反射対称性を活かした4方位斜投影誤交差 C_fp,4dir(z) を目的関数へ組み込む。
```

**書くべき内容（箇条書き）**:
- □ 非所属柱貫通 $P(z)$ の分離定義
  - `STRtree` で前抽出した $N(v) = \{f \notin I(v) \mid (x_v, y_v) \in \operatorname{int}(P_f)\}$ に対し、厳密内部貫通 $P_{\mathrm{strict}}(z) = \sum_v |\{f \in N(v) : m_v < z_f < M_v\}|$ と境界層一致 $P_{\mathrm{bnd}}(z) = \sum_v |\{f \in N(v) : m_v < M_v,\ z_f \in \{m_v, M_v\}\}|$ を分離定義し、包括和 $P(z) = P_{\mathrm{strict}} + P_{\mathrm{bnd}}$ を最小化
- □ 4方位対称斜投影誤交差 $\bar{C}_{\mathrm{fp,4dir}}(z)$ の定義
  - 正規化座標上で仰角 $\phi = 35^\circ$（1層シフト `cos(35°)/100`）、4方位 $\Theta = \{45^\circ, 135^\circ, 225^\circ, 315^\circ\}$ における非共有ペア（$W_{ij}=0$）の投影交差（面積 $>10^{-12}$）の平均：
    $$\bar{C}_{\mathrm{fp,4dir}}(z) = \frac{1}{4}\sum_{\theta\in\Theta}\sum_{\substack{i<j \\ W_{ij}=0}} \chi_\theta(i, j, z_i - z_j)$$
  - 共有ありペアの「真交差（TP）」と非共有ペアの「偽交差（FP）」を厳密に分離（TPは関係共有の正当な視覚的手掛かり、抑えるべきはFPのみ）
- □ 180°反射対称性と2軸対称畳み込み
  - $\chi_{\theta+180^\circ}(i, j, \Delta z) = \chi_\theta(i, j, -\Delta z)$ により、対向方位ペア $(45^\circ, 225^\circ)$ と $(135^\circ, 315^\circ)$ を距離 $|z_i - z_j|$ のみの整数テーブル $T_{ij}[|z_i - z_j|] \in \{0,\dots,4\}$ へ畳み込み
  - 利点：① テーブル容量半減、② Z反転（$z \mapsto K-1-z$）不変性の保証、③ 単一視点最適化による反対方位悪化（単視点過適合）の根本解消

#### 段落3: 実行可能性保存4近傍とCSR増分評価付き焼きなまし法

**トピックセンテンス**:
```
組合せ空間を高速かつ無衝突のまま探索するため、DSATUR初期化と4種の実行可能性保存近傍に
STRtree空間索引とCSR差分更新を組み合わせたC++17焼きなまし法を構築した。
```

**書くべき内容（箇条書き）**:
- □ 空間索引前処理と初期解
  - `STRtree` 空間索引により重なりグラフ $C$・非所属包含集合 $N(v)$・非ゼロ投影テーブルペアを $O(E^2)$ 全走査回避で前抽出
  - `DSATUR` 彩色（Brélaz 1979）で最小に近い実行可能層数 $K = K_{\mathrm{DSatur}}$ を初期化し、重なりグラフの孤立点（自由辺）を最適層へ配置
- □ 4種の実行可能性保存近傍（既定選択重み `40 : 40 : 10 : 10`）
  - `move`（40%）：単一辺の無衝突層移動
  - `kempe`（40%）：2色Kempe鎖反転（厳密彩色数 $K=\chi(C)$ でのクリーク拘束詰まりを打破）
  - `swap`（10%）：2層の全体順序入替
  - `shift`（10%）：連結成分の層平行移動（層挿入シフト）
- □ CSR整数差分更新・状態再同期・自由辺座標降下
  - 非ゼロ投影テーブルを持つペアのみ CSR 隣接リストに格納し、移動辺 $u$ に対して $O(\deg_{\mathrm{non}}(u))$ で整数和 $\Delta \bar{C}_{\mathrm{fp,4dir}}$ を増分更新
  - 浮動小数点二次項 $F_{\mathrm{scaled}}$ の丸め誤差ドリフトを防ぐため1,024受理ごとに状態を全再同期（[compact_search.cpp](../native/compact_search.cpp#L610-L612)）、空層発生時は圧縮評価 `compact()`
  - 100反復ごとの自由辺座標降下と1,000反復ごとの自由連結成分シフト
- □ 自動温度校正・冷却スケジュール（表形式）

| Parameter | Value |
| --- | --- |
| Objective weights $(\alpha, \gamma, \lambda)$ | $0.25,\ 0.25,\ 1.0$ |
| Regularization $\varepsilon$ | $10^{-5}$ |
| Move weights (`move` / `kempe` / `swap` / `shift`) | `40` / `40` / `10` / `10` |
| Initial temperature $T_0$ calibration | 64 uphill samples, target acceptance `0.20` (48-step bisection) |
| Cooling schedule $T(p),\ p\in[0,1]$ | $T_0 \cdot (0.001)^p$ |
| Max iterations / Free-edge sweep interval | `20,000` / `100` |

#### 段落4: 強化CGL/クリークカットMILPによる厳密下界認証

**トピックセンテンス**:
```
ヒューリスティック探索の解品質を理論的に認証するため、累積順序変数（CGL）と極大クリーク二次和・
Fiedlerスペクトルカット・サンドイッチ下界を統合した強化MILP定式化を導入する。
```

**書くべき内容（箇条書き）**:
- □ 素朴な割当型MILPの破綻要因
  - 通常の二値割当変数 $x_{ik}$ のみでは $x_{ik} = 1/K$ の対称LP緩和解により root LP 下界がほぼ `0` に潰れ、最適性ギャップが `100%` 付近に留まる
- □ 5つの強化定式化要素（HiGHS / `scipy.optimize.milp` 実装）
  1. **CGL累積順序変数（Jabrayilov et al. 2016）**：$u_{ik} = \mathbb{I}[z_i \ge k]$（$u_{i,k+1} \le u_{ik}$）から $x_{ik} = u_{i,k-1}-u_{ik},\ z_i = \sum_k u_{ik}$ を誘導
  2. **極大クリーク彩色＆二次和・Fiedlerカット**：Bron–Kerbosch列挙の全極大クリーク $Q$（$|Q|=q$）に対し $\sum_{i\in Q} x_{ik} \le 1$、接線エピグラフ $q_{ij} \ge (z_i - z_j)^2$・$q_{ij} \ge 1$ に加え、最小2-SumクリークカットおよびFiedler固有値重み付きカットを追加（実装 [visnotes_exact.py](../experiments/visnotes_exact.py#L501-L513) 準拠）：
     $$\sum_{\{i,j\}\subseteq Q} q_{ij} \ge \frac{q^2(q^2 - 1)}{12}, \qquad \sum_{\{i,j\}\subseteq Q} a_{ij} q_{ij} \ge \lambda_2(L_Q)\frac{q(q^2 - 1)}{12}$$
  3. **頂点クリークスパン＆サンドイッチカット**：誘導クリーク数 $q_v = \omega(C[I(v)])$ に対し、層区間変数 $l_{vk} \le u_{ik} \le u_{vk}$、スパン下界 $s_v \ge q_v - 1$、区間シフト $l_{vk} \le u_{v,k+q_v-1}$、および $\sum_{\{i,j\}\subseteq I(v)} q_{ij} \ge \frac{d_v}{2} s_v^2$
  4. **$P(z)$ および $\bar{C}_{\mathrm{fp,4dir}}$ の厳密線形化**：$(x_{fk}, l_{vk}, u_{vk})$ による貫通線形化と、小規模・低層数用の距離指標 $\delta_{ij,d}$ による4方位投影線形化（計算量 $O(M_4 K^2)$ の適用範囲も明示）
  5. **Z反転対称性除去**：最大クリーク内の最大次数辺 $e_0$ に $z_{e_0} \le \lfloor(K-1)/2\rfloor$ を課して探索木を半減

---

### 3.3 Pre-Processing: XY–Z Paradox and Three-Constraint Safe Local XY Repair (C2: Upstream Support)

#### 段落1: XY–Zパラドックスの構造的メカニズム

**トピックセンテンス**:
```
2.5D化の前処理として既存の2Dポリゴン整形を無制約に適用すると、多角形の正則化・膨張が
非共有重なり（0-shared）や同層衝突・新規包含を誘発し、2.5D層数や可読性をかえって悪化させる（XY–Zパラドックス）。
```

**書くべき内容（箇条書き）**:
- □ 2D美観最適化と2.5D積層高さのトレードオフ
  - 既存の2Dポリゴン整形（Qu et al. 2022, Oliver et al. 2024）は正多角形比・内角を改善するために多角形を膨張させる
  - 近傍の非共有ポリゴン同士が新たに交差（`0-shared` 重なり増加）し、重なりグラフ $C$ のクリーク数 $\omega(C)$ と必要層数 $K$ を押し上げる
- □ 単純な「彩色固定のみ」の局所整形でも残る欠陥
  - 従来の無制約局所整形では既存層割り当てで同層衝突が発生し、彩色固定のみを課しても一部ポリゴンの形状悪化や新規の非所属頂点包含が発生する（[visnotes_agenda_b_01](../results/experiments/visnotes_agenda_b_01/run-02/esa-post.md#L7-L14) の `dblp_tvcg` 検証知見）

#### 段落2: Qu et al. (2017) §4 に基づく3制約安全局所XY修復

**トピックセンテンス**:
```
このパラドックスを回避しつつ2D多角形品質を改善するため、Qu et al. (2017) §4 の4原則に基づき、
重なり不変・層および包含不変・品質非悪化の3つのハード不変条件を厳守する安全局所XY修復を前段に設ける。
```

**書くべき内容（箇条書き）**:
- □ 防御的入力退化ガード
  - 一致頂点（$d_{\min}(V) = 0$）を含む入力に対しては、重なりグラフ $C$ を変えない最小決定論的分離（$d_{\min} \ge 10^{-4}$）を安全ガードとして備える（※公開6ベンチマークではすべて $d_{\min} \ge 0.0269$ のため非発火）
- □ 3つのハード不変条件（全受理移動および最終大域 `STRtree` 検証で厳守）
  1. **重なりグラフ不変（$\Delta C = 0$）**：全関連ペアの2D内部交差状態（面積 $>10^{-9}$）を追加0・削除0で完全維持
  2. **層および包含不変（$\Delta K = 0$）**：既存層割り当ての無衝突維持（衝突0）かつ `covers` / `contains` 両述語で新規非所属頂点包含0
  3. **品質非悪化（$\tau_{\mathrm{shape}} = 0.0$）**：単純・非退化・面積比 $[0.5, 2.0]$・最小頂点距離下限を守り、正多角形比・最小内角・凸包欠損率の悪化0面
- □ 探索手順
  - `cKDTree` 近傍索引を用いた座標スイープ（標準予算：最大12スイープ / 35秒、軽量設定：最大6スイープ / 15秒）により、3制約をすべて満たし形状を改善する移動のみ受理（入力2Dメンタルマップを高度に維持）

---

### 3.4 Post-Processing: Global-Z 1-Hop Focus+Context 2.5D Viewer (C3: Downstream Support)

#### 段落1: グローバルZ共有型1-hop Focus+Context設計

**トピックセンテンス**:
```
層数が多い高密度データでの局所読解を支援しつつハブ切替時の空間記憶崩壊を防ぐため、
大域的に最適化したZ層を固定共有したまま選択頂点の1-hop近傍を抽出するFocus+Context表示を採用する。
```

**書くべき内容（箇条書き）**:
- □ 全体一括表示 vs 独立1-hop再彩色のジレンマ
  - 10–46層規模の全体表示では背景ポリゴンが視線を遮り、特定ハブの所属辺や共有関係が追いにくい
  - 一方、焦点ハブを切り替えるたびに1-hop部分グラフを独立に再彩色（1-hop DSATUR）すると、共通文脈辺のZ層が大きく跳躍しユーザの空間メンタルマップが崩壊する
- □ グローバルZ共有1-hop抽出
  - 主軸C1で得た大域Z層 $z_i$ を一切変更せず、選択頂点の所属辺（Focus）と、統一パディング `pad = 0.02 * xy_span` 内の空間重複・近傍辺（Context）を抽出
  - 共有文脈辺のZ一致率100%（最大跳躍0層）を構造的に保証

#### 段落2: 視覚エンコーディングと診断インタラクション

**トピックセンテンス**:
```
提案ビューアは完全オフラインWebGL実装上に同期並列比較・色覚多様性パレット・貫通警告リング・
Zスライス帯ゴースト・1-hop Accordion展開を統合し、遮蔽と貫通の視覚的診断を可能にする。
```

**書くべき内容（箇条書き）**:
- □ 視覚エンコーディングと描画機能（`viewer_visnotes.html` / `viewer_visnotes.js`）
  - **Edge-ID色ロック付き12色Okabe–Ito系パレット**（Focus辺を鮮明表示、Context辺を低不透明度スレート `#94a3b8` で背景化）
  - **接地ソケット付き垂直柱**（Crimson `#be123c`、キャンバス `#f8fafc` に対しWCAGコントラスト比 `6.01:1`、白ハロー対比 `6.29:1`）と **貫通警告リング**（非所属ポリゴンとの交点を二重リングで明示）
  - **Zスライス帯ゴースト**（Focus層帯域外のContextを薄化）と **1-hop Accordion展開（2.0×）**（Focus層間隔を局所拡大し重なりを視覚分離）
- □ インタラクションと再現性設計
  - 同期カメラによるA/B並列比較（貪欲2.5D vs 提案最適化）、層範囲・Z間隔スライダ、連動2D XYミニマップ
  - Three.js（`three@0.180.0`）をローカル同梱し外部CDN依存ゼロの完全オフライン動作を保証

---

## 4. Evaluation（約2ページ）

**セクション構成**:
```
4.1 Experimental Setup
4.2 Multi-Objective Layer Optimization & Scalability (C1)
4.3 Upstream XY–Z Paradox & Safe Local Repair Validation (C2)
4.4 Case Study & Interactive 1-Hop Evaluation (C3)
4.5 Discussion
```

### 4.1 Experimental Setup（1段落・箇条書き形式）

**トピックセンテンス**:
```
提案枠組みの有効性と計算スケーラビリティを検証するため、既存研究および簡略化論文で用いられた
6種の公開ベンチマークを用い、統一計算予算と独立幾何検証の下で比較実験を行った。
```

**書くべき内容（箇条書き）**:
- □ **公開データセット（全6種、公開2D座標をそのまま凍結しZ最適化の都合で改変しない）**
  - `dblp_tpami`（TPAMI 2013–2015：$V=314, E=126, |C|=16, \omega=3$；Qu et al. 2022 & Oliver et al. 2024 Table 1、疎・準平面）
  - `dblp_tor_2020`（TOR 2013–2020：$V=527, E=232, |C|=28, \omega=3$；Qu et al. 2022 & Oliver et al. 2024 Table 1、疎・準平面）
  - `dblp_tvcg`（TVCG 2015–2017：$V=1{,}008, E=429, |C|=973, \omega=10$；Oliver et al. 2024 Table 1/Fig. 10 & 2025 Table 1、中規模代表）
  - `marseille_fixed`（Marseilles High School 2013：$V=137, E=126, |C|=2{,}243, \omega=34$；Oliver et al. 2025 Fig. 1 系統の12連結成分4×3格子固定配置、高 `0-shared` 密集）
  - `dblp_thms_2023`（THMS/TLT/TOE/TOH 2013–2023：$V=1{,}754, E=635, |C|=1{,}164, \omega=17$；Oliver et al. 2024 Table 1、中〜大規模）
  - `dblp_tpami_2020`（TPAMI 2013–2020：$V=2{,}054, E=947, |C|=21{,}127, \omega=45$；Oliver et al. 2024 & 2025 Table 1、大規模極密集）
  - （＋強化MILP厳密最適性確認用の合成小規模3例：`four-path` $E=4$, `five-cycle` $E=5$, `six-mixed` $E=6$）
- □ **比較手法・アブレーション**
  - ベースライン：Qu et al. (2017) 準拠の貪欲3順（`greedy-input`, `greedy-size`, `greedy-degree`）、`dsatur`、`dsatur+free`（SA 0回の自由辺座標降下）、旧根付き木SA（`tree_sa`）
  - 提案とアブレーション：`base_3d`（$\lambda=0$）、`proj35_single_w05`（45°単視点のみ、公開3データ）、`proj35_4dir_w05` / `proj35_4dir_w10`（提案標準）、`no_shift`、`warm_plus1_per_stage`（$K+1$ 緩和）
- □ **評価指標と独立検証**
  - 3D幾何：使用層数 $K$（対クリーク下界 $\omega(C)$）、総柱長 $B$、$F_{\mathrm{scaled}}$、貫通数 $P(z)$（Strict / Boundary分離）
  - 視点品質：35° 4方位のTP/FP分離、4方位平均FP、最悪方位 `max_dir` FP、方位間標準偏差 SD
  - 理論・計算：強化MILP認証ギャップ、前処理時間（Brute-force vs `STRtree`）および探索時間 $t_s$
  - 2D形状・1-hop：正多角形比、最小内角、凸包欠損率、非所属包含、Focus厳密可視率・WCAGコントラスト比、ハブ切替Z一致率
  - 全181実行（公開6データ＋`dblp_tvcg_c2_repaired`）に対し独立 Shapely `STRtree` により同層重なり違反 `0` を事後監査
- □ **実行環境**
  - Python 3.11.5、NumPy 2.4.6、SciPy 1.17.1（HiGHS）、Shapely 2.1.2（GEOS 3.13.1）、C++17ネイティブ探索カーネル、単スレッドBLAS固定、SA 5シード中央値（予算20,000反復）

---

### 4.2 Multi-Objective Layer Optimization & Scalability (C1)

#### 段落1: 3D核心指標（層数・総柱長・非所属貫通）の全体比較

**トピックセンテンス**:
```
表2に示すように、提案する多目的層最適化（proj35_4dir_w10）は全6種の公開ベンチマークで
同層重なり違反ゼロを保ちつつ、貪欲基準と比較して総柱長 B を13.0%–65.0%、非ゼロ貫通数 P(z) を49.8%–80.0%削減した。
```

**書くべき内容（箇条書き）**:
- □ 層数 $K$ の最小性
  - 公開6データ中5データで理論最小下界 $\omega(C)$ に厳密到達（`dblp_tpami`: 3, `dblp_tor_2020`: 3, `dblp_tvcg`: 10, `marseille_fixed`: 34, `dblp_thms_2023`: 17）
  - 最大規模 `dblp_tpami_2020` でも `greedy-input` の58層から46層（$\omega+1$）へ12層削減
- □ 総柱長 $B$ と貫通 $P(z)$ の大幅改善（`greedy-input → proj35_4dir_w10` 中央値）
  - `dblp_tvcg`: $B$ `704 → 402 (-42.9%)`、$P(z)$ `81 → 19 (-76.5%)`
  - `marseille_fixed`: $B$ `1,041 → 364 (-65.0%)`（$P=0$ 維持）
  - `dblp_thms_2023`: $B$ `1,006 → 678 (-32.6%)`、$P(z)$ `55 → 11 (-80.0%)`
  - `dblp_tpami_2020`: $B$ `7,345 → 4,563 (-37.9%)`、$P(z)$ `1,949 → 978 (-49.8%)`
  - 疎データ（`dblp_tpami`, `dblp_tor_2020`）でもそれぞれ `-13.0%`, `-14.9%` 改善（`base_3d` では全6件で `13.0%–68.2%` 削減）
- □ アブレーション（`dsatur+free`, `no_shift`, `warm_plus1_per_stage`）
  - `dsatur+free` だけでは連結成分内の柱長・貫通が大きく残る（例：`dblp_tvcg` $B=605, P=61$ → 提案 $B=402, P=19$）
  - `warm_plus1_per_stage`（$K+1$ 緩和）は `dblp_tvcg`・`dblp_thms_2023` でも実効層数 $K$ を増やさずに微差の改善にとどまり、最小層数での探索が十分強力

**ポイント**:
- 表2で全6公開データの $K / B / P(z) / \text{FP}$ を一覧提示し、貪欲3順および `dsatur+free` に対する優位を明確に示す。

#### 段落2: 4方位対称投影誤交差と単視点過適合アブレーション

**トピックセンテンス**:
```
図3に示すように、4方位対称ペナルティ（proj35_4dir_w10）は非自明な公開4データすべてにおいて
base_3d比で平均偽交差を中央値11.2%、最悪方位偽交差を14.6%削減し、単視点最適化が引き起こす反対方位悪化を解消した。
```

**書くべき内容（箇条書き）**:
- □ 非自明公開4データ（`base_mean_fp >= 5.0`）のTP/FP分離結果（`base_3d → proj35_4dir_w10`）
  - `dblp_tvcg`: 平均FP `679.00 → 604.00 (-11.0%)`、`max_dir` `720 → 629 (-12.6%)`、SD `28.24 → 18.45`
  - `marseille_fixed`: 平均FP `649.75 → 581.00 (-10.6%)`、`max_dir` `762 → 636 (-16.5%)`、SD `75.88 → 58.14`
  - `dblp_thms_2023`: 平均FP `481.00 → 376.75 (-21.7%)`、`max_dir` `574 → 450 (-21.6%)`（同時に $P: 14 \to 11$）
  - `dblp_tpami_2020`: 平均FP `12,490.50 → 11,079.00 (-11.3%)`、`max_dir` `13,390 → 11,866 (-11.4%)`（同時に $P: 1,097 \to 978$）
  - 横断中央値：平均FP **`0.8883x`（`-11.2%`）**、`max_dir` **`0.8541x`（`-14.6%`）**（`proj35_4dir_w05` は `0.9317x / 0.9248x`）
- □ 単視点過適合（`proj35_single_w05`、公開3データで計測、`marseille_fixed` は `[未計測]`）の対照結果
  - `dblp_tvcg`: `az45` が `521` に下がる一方 `az225` が `737`（`max_dir` 比 `1.0236x` 悪化）、SD が `28.24 → 76.86` へ2.7倍増
  - `dblp_tpami_2020`: `az45` `10,230` の代償に `az225` が `14,885`（`max_dir` 比 `1.1117x`、`+11.2%` 悪化）、SD が `640.03 → 1,650.75` へ2.6倍増
  - `dblp_thms_2023`: `max_dir` は `545`（`0.9495x`）だが SD が `62.17 → 127.87` へ倍増（提案4方位は `max_dir=450`, SD `62.22`）
- □ TP/FP分離の意義
  - 35°の真交差 TP は保持・増加しつつ（例：`dblp_tpami_2020` TP `974 → 1,002`、`marseille_fixed` `260 → 278`）、非共有の偽交差 FP のみを狙い撃ちで削減

#### 段落3: 計算スケーラビリティと強化MILP厳密下界認証

**トピックセンテンス**:
```
STRtree空間索引とC++17 CSR増分評価により探索時間は中規模データで1秒未満に収まり、
さらに強化CGL/クリークカットMILPは素朴な割当定式化のLP下界崩壊を解消して解品質を理論認証した（図4）。
```

**書くべき内容（箇条書き）**:
- □ `STRtree` 空間索引とC++17 CSR探索のスケーラビリティ
  - 重なり抽出の高速化（対 $O(E^2)$ Brute-force）：`dblp_tor_2020` `0.094 → 0.039s (2.38×)`、`dblp_thms_2023` `1.247 → 0.189s (6.59×)`、`dblp_tpami_2020` `4.201 → 1.514s (2.78×)`
  - C++ CSR探索時間 $t_s$：$E \le 635$ の5公開データすべてで **`0.083s–0.403s`**（最大規模 `dblp_tpami_2020` $E=947, |C|=21{,}127$ でも **`10.093s`**、全20,000反復完走）
  - 旧根付き木SA（`tree_sa`）との比較：`dblp_tvcg` で `29.828s → 0.246s`（**121.1倍高速**、かつ層数 `14→10`, $B$ `559→402`）、`dblp_tor_2020` で `29.906s → 0.096s`（**311.5倍高速**、層数 `4→3`, $B$ `63→57`）
- □ 強化MILPによる厳密下界認証（[visnotes_milp_probe_01](../results/experiments/visnotes_milp_probe_01/summary.json)）
  - 合成小規模3例（`four-path` $E=4$, `five-cycle` $E=5$, `six-mixed` $E=6$）：$\delta_{ij,d}$ 4方位投影線形化込みで `0.01–0.09s`・認証ギャップ **`0.00%`（厳密最適）**、SA解の厳密最適性を確認
  - 公開 `dblp_tpami`（$E=126, K=3$）：旧割当定式化（`legacy_ext_g0`）の `Root LP = 0.000`・認証ギャップ `100.00%`（実行可能解未発見）に対し、強化CGL/クリークカット定式化（`enh_cgl_g025_incl`）は **`Root LP = 22.285`・Dual LB `22.590`（SA UB `22.938` 対比認証ギャップ `1.52%`、60s）** を達成；4方位 $\delta_{ij,d}$ 込み（`enh_cgl_g025_proj4`）でも **`1.58%`**（+54変数/+180制約、45s）
  - `[未計測: 中層数公開データ（例：dblp_tvcg の局所サブグラフや K=6–10 級公開ベンチマーク）に対する強化MILPの Root LP・認証ギャップ XX.X%、および CGL vs EXT 公開データ単体アブレーション]`
  - 計算量境界：$\delta_{ij,d}$ 線形化は $O(M_4 K^2)$ 制約を要するため低層数・小規模の厳密検証に適し、大域下界の主軸は3D核心目的 $B+\alpha F_{\mathrm{scaled}}+\gamma P$ に置く設計妥当性を確認

---

### 4.3 Upstream XY–Z Paradox & Safe Local Repair Validation (C2)

#### 段落1: 無制約整形・彩色固定のみのリスクと3制約安全局所修復の定量検証

**トピックセンテンス**:
```
公開ベンチマークにおいて従来の無制約・彩色固定のみの局所整形が同層衝突や品質悪化・新規包含を招くのに対し、
提案する3制約安全局所修復は ΔC=0・ΔK=0・悪化0面・新規包含0を厳守しつつ2Dポリゴン品質を大幅に改善した（図5）。
```

**書くべき内容（箇条書き）**:
- □ 従来局所整形および全面整形におけるリスク（XY–Zパラドックス）
  - `dblp_tvcg` における先行局所比較（[visnotes_agenda_b_01](../results/experiments/visnotes_agenda_b_01/run-02/esa-post.md#L7-L14)）：無制約局所整形は既存層で `2` 件の同層違反を生じ、彩色固定のみでも **悪化107面・新規非所属包含26組** が発生
  - `[未計測: 公開データ（dblp_tvcg 等）に対する無制約全面2D整形（Qu et al. 2022 paper / Oliver et al. 2024 scalable）適用時の 0-shared 重なり増加および層数 K・柱長 B の悪化量（XY–Zパラドックスの公開データ定量表）]`
- □ 3制約安全局所修復（`visnotes_c2_repair_01`, 12スイープ / 35s）の代表公開データ `dblp_tvcg` 結果
  - 全ハード不変条件を100%厳守：$\Delta C = 0$（追加0/削除0）、$K: 10 \to 10$（衝突0）、**悪化0面**、**新規包含0組**
  - 2D品質の大幅改善：**351 / 361 面改善**（3,524受理移動）、平均正多角形比 **`3.413 → 1.983 (-41.9%)`**、中央値最小内角 **`25.12° → 41.15° (+63.8%)`**、平均凸包欠損率 **`0.092 → 0.025 (-72.5%)`**、非所属包含 **`663 → 574 (-89件, -13.4%)`**
- □ 公開5データ横断の安全修復検証（[visnotes_ab_comparison_01](../results/experiments/visnotes_ab_comparison_01/ab_summary.json) `A1_fixed_l0`, 軽量設定 6スイープ / 15s）
  - 疎データ `dblp_tpami`（平均正多角形比 `1.85 → 1.28`, `<15°: 7→3`, $k\text{-NN}(10)=0.886$）、`dblp_tor_2020`（`2.31 → 1.49`, `<15°: 11→5`, FI `9→8`, $k\text{-NN}(10)=0.884$）
  - 高密度データ `marseille_fixed`（`3.25 → 2.68`, `<15°: 57→50`, $k\text{-NN}(10)=0.969$）、`dblp_tpami_2020`（`3.05 → 2.79`, FI `-9`, $k\text{-NN}(10)=0.997$）
  - いずれも $|C|$・`0-sh` 完全不変・同層違反0・自己交差0を確認（`[未計測: dblp_thms_2023 への C2 修復および公開全6データ統一 12スイープ/35s 予算での完全集計]`）

#### 段落2: C2修復と後段C1層最適化の相互作用（斜投影トレードオフの発見）

**トピックセンテンス**:
```
C2修復後の配置にC1層最適化を適用した場合、層数 K・総柱長 B は不変かつ貫通 P(z) はさらに改善する一方、
多角形幅の拡大が斜投影偽交差をやや押し上げるという新たな幾何トレードオフが明らかになった。
```

**書くべき内容（箇条書き）**:
- □ `dblp_tvcg` vs `dblp_tvcg_c2_repaired` の同一C1条件（`proj35_4dir_w10`）比較（[visnotes_final_bench_01/report.md](../results/experiments/visnotes_final_bench_01/report.md#L311-L317)）
  - 3D核心指標：$K$ `10 → 10`（不変）、$B$ `402 → 401`（同等）、$P(z)$ `19 → 17`（`-10.5%` 改善）
  - 35°斜投影FPの変化：2D正則化により細長いポリゴンの面積・幅が拡大したため（90°重なり画素 `13,246 → 18,954`）、$\Delta C=0$ であっても斜め視点の4方位平均FPは `604.00 → 673.25 (+11.5%)`、`max_dir` FPは `629 → 709 (+12.7%)` へ増加
  - ただし修復後入力に対しても `proj35_4dir_w10` は `base_3d`（平均FP `769.75`、`max_dir` `807`）比でそれぞれ **`-12.5%` / `-12.1%`** 削減しており、C1の4方位抑制機構は一貫して機能
- □ 設計上の示唆
  - 2D多角形形状の明瞭さ（正多角形比 `-41.9%`・内角 `+63.8%`・非所属包含 `-89`）と斜投影投影面積の微小増のトレードオフをユーザ要件に応じて選択可能（完全XY固定 C1単体 vs C2+C1）

---

### 4.4 Case Study & Interactive 1-Hop Evaluation (C3)

#### 段落1: DBLP TVCG 共著ネットワーク事例と1-hop視覚品質

**トピックセンテンス**:
```
図6はDBLP TVCG共著ネットワークの主要ハブ（V103: Min_Chen）に提案ビューアを適用した事例であり、
グローバルZ共有1-hop表示と貫通警告・Accordion展開により高層重なり下でも所属構造を明瞭に読解できる。
```

**書くべき内容（箇条書き）**:
- □ 対象事例：`dblp_tvcg` ハブ `V103 (Min_Chen)`（Focus 12辺 + 1-hop Context 75辺 = 87 / 429辺、`pad = 0.02 * xy_span` 統一、局所彩色数 $\chi=10$）
- □ `greedy-input` vs `proj35_4dir_w10` の並列比較結果（[c3_counterfactual.json](../results/experiments/visnotes_final_bench_01/c3_counterfactual.json)）
  - ハブ `V103` のZスパン：**`9 → 4`（`-55.6%`）**（0〜9層への散乱から2〜6層付近へ凝集）
  - 1-hop内柱長 $B$：`22 → 14`（`-36.4%`）、1-hop内貫通数 $P(z)$：**`24 → 6`（`-75.0%`）**、被貫通ピラー数 **`18 → 5`**
  - 1-hop 4方位 `max_dir` FP：`204 → 183`（`-10.3%`）、Focus内FP **`0`** 維持
- □ 描画エンコーディングの定量視認性検証（[visual_metrics.md](../results/experiments/visnotes_visual_refresh_01/visual_metrics.md#L19-L57) & [visual_eval_summary.md](../results/experiments/visnotes_ab_comparison_01/gallery/visual_eval_summary.md#L45-L94)）
  - `dblp_tvcg_c2` `V68`（同一カメラ2× DPR）：Focus厳密可視率 `95.6% → 98.4%`（Accordion展開時 `98.8%`）、Focus中央WCAGコントラスト比 `1.38:1 → 2.75:1`（展開時 `4.02:1`）、図地コントラスト比 **`1.19× → 2.38×`（展開時 `3.48×`）**
  - 公開3データ代表ハブの `A0_greedy → A1_fixed_l0` 1-hop比較：`dblp_tvcg` `V_38`（貫通 `3→0`, 厳密可視率 `93.4%→96.7%`, Accordion `98.5%`）、`marseille_fixed` `V_871`（`93.7%→97.3%`, Accordion `98.7%`）、`dblp_tpami_2020` `V_1346`（貫通 `1→0`, 厳密可視率 `57.1%→83.1%`）
  - パレットアクセシビリティ：ハブ柱 `#be123c` 対背景 `6.01:1`（WCAG AA+）、7色コアOkabe–Itoの最小色差 $\Delta E_{00}$ は通常色覚 `22.24`・2型色覚 `6.08`・1型色覚 `11.60`

#### 段落2: ハブ切替時の反実仮想メンタルマップ監査

**トピックセンテンス**:
```
焦点ハブを順次切り替える反実仮想比較により、独立な1-hop再彩色では共有文脈辺のZ層一致率が43.8%まで崩壊するのに対し、
大域Z共有アプローチは100.0%の一致率と0層跳躍を保ちつつ局所分離を両立することを実証した。
```

**書くべき内容（箇条書き）**:
- □ 反実仮想実験設定（`dblp_tvcg` 上位6ハブ：`103, 48, 162, 120, 29, 232`、全15切替ペア）
- □ 独立1-hop DSATUR再配置の破綻（[c3_counterfactual.json](../results/experiments/visnotes_final_bench_01/c3_counterfactual.json)）
  - 局所層数は 6/6 ハブで `local_K == clique_lb`（6〜10層）にとどまる一方、共有辺のZ完全一致率は **平均 `43.75%`**（加重 `61.99%`、Context限定 `43.49%`）、Zペアワイズ順序一致率 `74.98%`、平均 $|\Delta z| = 0.826$、**最大跳躍 `5` 層**
- □ 提案「大域共有Z固定＋1-hop抽出」の優位
  - 共有辺Z完全一致率 **`100.00%`**、Zペアワイズ順序一致率 **`100.00%`**、最大跳躍 **`0` 層**
  - `[未計測: 他の公開中〜高層データ（marseille_fixed, dblp_thms_2023, dblp_tpami_2020）での反実仮想ハブ切替Z一致率監査]`

---

### 4.5 Discussion

#### 段落1: 提案手法が有効な条件と構造簡略化との使い分け

**トピックセンテンス**:
```
公開6ベンチマークの評価結果から、提案枠組みは(1) 入力2D配置の保持が必須、(2) 全所属関係の無損失確認が必要、
(3) 疎〜中密度（概ね K<=20）または1-hop局所探索が主目的である分析シナリオで特に高い効果を発揮する。
```

**書くべき内容（箇条書き）**:
- □ 提案手法が最も活きる条件
  - 疎〜中密度データ（`dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `dblp_thms_2023`）：$K = \omega(C) \le 17$、探索 `0.08–0.40s` で柱長 `-13%〜-43%`・貫通 `-76%〜-80%`・4方位FP `-11%〜-22%` を同時達成
  - 既存2Dレイアウトのメンタルマップ保持や全要素の厳密監査が求められる場面
- □ 既存手法との使い分け（相補的ポジション）
  - 全体トポロジの概観が主目的で要素統合が許される場合 → 構造簡略化（Oliver et al. 2024, 2025）
  - 集合交差の量的集計が主目的で空間座標が不要な場合 → UpSet / PAOH / Hyper-Matrix
  - 2D配置と全所属関係を厳密に保ったまま重なりを分離・詳細点検したい場合 → 本提案2.5D枠組み

#### 段落2: 適用境界（固定XYの限界と非空間・極密集データへの拡張）

**トピックセンテンス**:
```
一方で、入力2D座標自体が巨大な非共有重なりクリークを含む極密集データでは、XY固定制約下の層分離だけでは
高層化を解消できないという明確な適用境界が存在する。
```

**書くべき内容（箇条書き）**:
- □ 固定XY制約の幾何学的限界（極密集レジーム：`marseille_fixed`, `dblp_tpami_2020`）
  - `marseille_fixed`（`0-shared = 1,881`, $K=34$）や `dblp_tpami_2020`（`0-shared = 19,859`, $K=46$）では、C1が理論下界付近まで層数を圧縮し柱長・FPを削減しても、入力XYに起因する高層タワー自体が全体俯瞰のボトルネックとして残る
  - 現枠組みではC3の1-hop Focus+Contextで局所読解を救済している
- □ 適用境界を越える将来拡張の方向性（本編外の位置付け）
  - 入力XY保持の厳格度に応じた段階的緩和（剛体成分パッキング＋単調局所修復などの軽微XY緩和）
  - 入力XYに空間的意味がない非空間・破綻データに対する **Free-XY 2.5D 共最適化**（ただし素朴な力学モデル再配置に伴うポリゴン過縮小を防ぐ面積公平制約の導入が重要）
  - C2の斜投影トレードオフを踏まえた、2D品質と35°斜投影FPを同時監視する修復制約への拡張

#### 段落3: 制約と今後の発展課題（ドメイン実応用・厳密最適化・人間評価）

**トピックセンテンス**:
```
本枠組みには、厳密MILPの大規模スケーリング、人間被験者による認知評価の未実施、および
内在的高クリークを持つ実世界ドメインデータへの応用展開という課題が残されている。
```

**書くべき内容（箇条書き）**:
- □ 制約1：強化MILPとSAの計算スケーリング
  - 強化MILPは $K=3$（`dblp_tpami`）で `1.52%` の強下界を得たが、中〜高層数・大規模（$E>130$）および $O(M_4 K^2)$ の4方位投影線形化には遅延カット（lazy callback）や分解手法が必要
  - SAは乱数シード依存の確率探索だが5シード間の分散は小さく、決定的再現にはシード固定で対応可能
- □ 制約2：人間被験者実験（ユーザスタディ）の不在
  - 本研究の評価は幾何指標・WCAG/視認率プロキシ・反実仮想メンタルマップ監査に基づく（Feyer et al. 2024・Wang et al. 2026 の知見と整合）
  - 今後の課題として、2Dポリゴン・貪欲2.5D・提案2.5D（＋1-hop Accordion）を比較する統制被験者実験が必要
- □ 制約3：内在的高クリークを持つドメイン応用（将来展望としての実データ展開）
  - 公開共著・社会ネットワークに加え、病理診断における免疫組織化学マーカーと疾患群の多項関係データ（例：数十頂点に及ぶ巨大ハイパーエッジと高い内在クリーク数を持つドメイン固有データ）のように、全所属関係の厳密保持が不可欠な領域への適用と、巨大面に対する非凸輪郭・動的ハイパーグラフ拡張が今後の重要課題である

**ポイント**:
- ネガティブに偏らず、「適用境界の明確化」と「現実的な発展経路」として整理する。
- 未公開ドメインデータや方針 A+・Free-XY 共最適化は本編の主実験から外し、ここで過不足なく将来の応用・拡張課題として言及する。

---

## 5. Conclusion

**注意**: `posts/7439` に従い、Future Work として独立した小見出しは立てず、2段落で簡潔かつ前向きにまとめる。

### 段落1: 研究の要約

**トピックセンテンス**:
```
本研究では、入力の2D座標と全所属関係を厳密に保持したまま高密度ポリゴンハイパーグラフを可視化するため、
多目的2.5D層最適化と強化MILP下界認証を中核とし、安全局所XY修復とグローバルZ共有1-hopビューアで支える枠組みを提案した。
```

**書くべき内容（箇条書き）**:
- □ 問題の再確認
  - 自由3D接触多角形の幾何的不能性と、既存2.5D貪欲配置の柱散乱・非所属貫通・斜投影偽交差・XY–Zパラドックス
- □ 提案ソリューションの要約
  - 主軸C1：$B+\alpha F_{\mathrm{scaled}}+\gamma P+\lambda \bar{C}_{\mathrm{fp,4dir}}$ 複合目的＋CSR増分SA＋強化CGL/クリークカットMILP下界認証
  - 前段C2：$\Delta C=0, \Delta K=0$・悪化0面・新規包含0の3制約安全局所XY修復
  - 後段C3：大域Z共有1-hop Focus+ContextオフラインWebGLビューア
- □ 公開6ベンチマークでの実証要約
  - 全181実行で同層違反ゼロ、6件中5件で理論下界 $K=\omega(C)$ 到達、総柱長 `-13.0%〜-65.0%`・非ゼロ貫通 `-49.8%〜-80.0%`、非自明4データで4方位平均FP `-11.2%`・最悪方位FP `-14.6%` 削減
  - 中規模データで探索1秒未満（旧根付き木SA比121–312倍高速）、`dblp_tpami` 強化MILPギャップ `1.52%`、`dblp_tvcg` C2修復351/361面改善、ハブ切替Z一致率 `43.8% → 100.0%`

### 段落2: 貢献の再強調と展望

**トピックセンテンス**:
```
本枠組みは、構造簡略化や座標破棄を伴う既存手法とは相補的に、2D空間メンタルマップと
全所属関係の厳密保持が求められるハイパーグラフ可視化に新たな選択肢を提供する。
```

**書くべき内容（箇条書き）**:
- □ 主要貢献の再確認
  - 無向重なり制約下での視点対称・多目的2.5D最適化と厳密下界基準の確立
  - 2D形状修復と2.5D層分離・局所1-hop読解を一貫接続する設計指針の提示
- □ 今後の方向性（簡潔に1–2文）
  - 遅延カットによる大規模厳密最適化、非空間・極密集データ向け面積公平な座標共最適化、統制ユーザスタディおよび病理・空間ドメイン実データへの応用展開
- □ 前向きな結びの一文

---

## References（参考文献）

> 以下の書誌情報は [references.bib](../paper/references.bib)・[literature_audit.md](../paper/literature_audit.md)・[文献一覧.md](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/文献一覧.md>) で DOI 照合済みの文献を中心に精選（PacificVis 6.0p 枠目安：24–28本）。

```
[1] B. Alsallakh, L. Micallef, W. Aigner, H. Hauser, S. Miksch, and P. Rodgers,
    "The State-of-the-Art of Set Visualization," Computer Graphics Forum,
    vol. 35, no. 1, pp. 234–260, 2016. doi: 10.1111/cgf.12722

[2] D. Brélaz, "New Methods to Color the Vertices of a Graph," Communications
    of the ACM, vol. 22, no. 4, pp. 251–256, 1979. doi: 10.1145/359094.359101

[3] C. Collins, G. Penn, and S. Carpendale, "Bubble Sets: Revealing Set
    Relations with Isocontours over Existing Visualizations," IEEE Trans.
    Vis. Comput. Graph., vol. 15, no. 6, pp. 1009–1016, 2009.
    doi: 10.1109/TVCG.2009.122

[4] M. De Domenico, M. A. Porter, and A. Arenas, "muxViz: a tool for multilayer
    analysis and visualization of networks," Journal of Complex Networks,
    vol. 3, no. 2, pp. 159–176, 2015. doi: 10.1093/comnet/cnu038

[5] S. Di Bartolomeo, M. Riedewald, W. Gatterbauer, and C. Dunne,
    "Stratisfimal Layout: A Modular Optimization Model for Laying Out Layered
    Node-Link Network Visualizations," IEEE Trans. Vis. Comput. Graph.,
    vol. 28, no. 1, pp. 324–334, 2022. doi: 10.1109/TVCG.2021.3114756

[6] A. Dobler, S. Kobourov, D. Mondal, and M. Nöllenburg, "Representing
    Hypergraphs by Point-Line Incidences," Discrete Mathematics & Theoretical
    Computer Science, vol. 28, no. 3, pp. 3:1–3:25, 2026.
    doi: 10.46298/dmtcs.15876

[7] A. Dobler and J. Roithinger, "Layered Graph Drawing with Few Gaps and Few
    Crossings," in Proc. 41st European Workshop on Computational Geometry
    (EuroCG 2025), 2025 (arXiv:2502.20896). doi: 10.48550/arXiv.2502.20896

[8] W. Evans, P. Rzążewski, N. Saeedi, C.-S. Shin, and A. Wolff, "Representing
    Graphs and Hypergraphs by Touching Polygons in 3D," in Graph Drawing and
    Network Visualization (GD 2019), LNCS 11904, pp. 18–32, Springer, 2019.
    doi: 10.1007/978-3-030-35802-0_2

[9] S. P. Feyer et al., "2D, 2.5D, or 3D? An Exploratory Study on Multilayer
    Network Visualisations in Virtual Reality," IEEE Trans. Vis. Comput.
    Graph., vol. 30, no. 1, pp. 469–479, 2024. doi: 10.1109/TVCG.2023.3327402

[10] M. T. Fischer, D. Arya, D. Streeb, D. Seebacher, D. A. Keim, and
     M. Worring, "Visual Analytics for Temporal Hypergraph Model Exploration,"
     IEEE Trans. Vis. Comput. Graph., vol. 27, no. 2, pp. 550–560, 2021.
     doi: 10.1109/TVCG.2020.3030408

[11] G. Fridman, Y. Vasiliev, V. Puhkalo, and V. Ryzhov, "A Mixed-Integer
     Program for Drawing Orthogonal Hyperedges in a Hierarchical Hypergraph,"
     Mathematics, vol. 10, no. 5, art. 689, 2022. doi: 10.3390/math10050689

[12] E. R. Gansner, E. Koutsofios, S. C. North, and K.-P. Vo, "A Technique for
     Drawing Directed Graphs," IEEE Trans. Softw. Eng., vol. 19, no. 3,
     pp. 214–230, 1993. doi: 10.1109/32.221135

[13] A. George and A. Pothen, "An Analysis of Spectral Envelope Reduction via
     Quadratic Assignment Problems," SIAM J. Matrix Anal. Appl., vol. 18,
     no. 3, pp. 706–732, 1997. doi: 10.1137/S089547989427470X

[14] F. Gisolf, Z. J. M. H. Geradts, and M. Worring, "Interactive Hypergraph
     Visual Analytics for Exploring Large and Complex Image Collections,"
     Information Visualization, 2026 (online June 2026; arXiv:2510.20050).
     doi: 10.1177/14738716261459480

[15] A. Jabrayilov, S. Mallach, P. Mutzel, U. Rüegg, and R. von Hanxleden,
     "Compact Layered Drawings of General Directed Graphs," in Graph Drawing
     and Network Visualization (GD 2016), LNCS 9801, pp. 209–221, Springer,
     2016. doi: 10.1007/978-3-319-50106-2_17

[16] B. Jacobsen, M. Wallinger, S. Kobourov, and M. Nöllenburg, "MetroSets:
     Visualizing Sets as Metro Maps," IEEE Trans. Vis. Comput. Graph.,
     vol. 27, no. 2, pp. 1257–1267, 2021. doi: 10.1109/TVCG.2020.3030475

[17] Y. Jin, J.-P. Hamiez, and J.-K. Hao, "Algorithms for the Minimum Sum
     Coloring Problem: A Review," Artificial Intelligence Review, vol. 47,
     no. 3, pp. 367–394, 2017. doi: 10.1007/s10462-016-9485-7

[18] S. Y.-T. Lee and K.-L. Ma, "HINTs: Sensemaking on Large Collections of
     Documents With Hypergraph Visualization and INTelligent Agents," IEEE
     Trans. Vis. Comput. Graph., vol. 31, no. 9, pp. 5532–5546, 2025.
     doi: 10.1109/TVCG.2024.3459961

[19] A. Lex, N. Gehlenborg, H. Strobelt, R. Vuillemot, and H. Pfister,
     "UpSet: Visualization of Intersecting Sets," IEEE Trans. Vis. Comput.
     Graph., vol. 20, no. 12, pp. 1983–1992, 2014.
     doi: 10.1109/TVCG.2014.2346248

[20] F. McGee, M. Ghoniem, G. Melançon, B. Otjacques, and B. Pinaud, "The
     State of the Art in Multilayer Network Visualization," Computer Graphics
     Forum, vol. 38, no. 6, pp. 125–149, 2019. doi: 10.1111/cgf.13610

[21] W. Meulemans, N. Henry Riche, B. Speckmann, B. Alper, and T. Dwyer,
     "KelpFusion: A Hybrid Set Visualization Technique," IEEE Trans. Vis.
     Comput. Graph., vol. 19, no. 11, pp. 1846–1858, 2013.
     doi: 10.1109/TVCG.2013.76

[22] P. Oliver, E. Zhang, and Y. Zhang, "Scalable Hypergraph Visualization,"
     IEEE Trans. Vis. Comput. Graph., vol. 30, no. 1, pp. 595–605, 2024.
     doi: 10.1109/TVCG.2023.3326599

[23] P. Oliver, E. Zhang, and Y. Zhang, "Structure-Aware Simplification for
     Hypergraph Visualization," IEEE Trans. Vis. Comput. Graph., vol. 31,
     no. 1, pp. 667–676, 2025. doi: 10.1109/TVCG.2024.3456367

[24] G. A. Pavlopoulos, S. I. O'Donoghue, V. P. Satagopam, T. G. Soldatos,
     E. Pafilis, and R. Schneider, "Arena3D: visualization of biological
     networks in 3D," BMC Systems Biology, vol. 2, art. 104, 2008.
     doi: 10.1186/1752-0509-2-104

[25] B. Qu, P. Kumar, E. Zhang, P. Jaiswal, L. Cooper, J. Elser, and Y. Zhang,
     "Interactive Design and Visualization of N-ary Relationships," in Proc.
     SIGGRAPH Asia 2017 Symposium on Visualization, art. 15, pp. 1–8, ACM,
     2017. doi: 10.1145/3139295.3139314

[26] B. Qu, E. Zhang, and Y. Zhang, "Automatic Polygon Layout for Primal-Dual
     Visualization of Hypergraphs," IEEE Trans. Vis. Comput. Graph., vol. 28,
     no. 1, pp. 633–642, 2022. doi: 10.1109/TVCG.2021.3114759

[27] N. Henry Riche and T. Dwyer, "Untangling Euler Diagrams," IEEE Trans.
     Vis. Comput. Graph., vol. 16, no. 6, pp. 1090–1099, 2010.
     doi: 10.1109/TVCG.2010.210

[28] K. Sugiyama, S. Tagawa, and M. Toda, "Methods for Visual Understanding of
     Hierarchical System Structures," IEEE Trans. Syst., Man, Cybern.,
     vol. 11, no. 2, pp. 109–125, 1981. doi: 10.1109/TSMC.1981.4308636

[29] P. Valdivia, P. Buono, C. Plaisant, N. Dufournaud, and J.-D. Fekete,
     "Analyzing Dynamic Hypergraphs with Parallel Aggregated Ordered
     Hypergraph Visualization," IEEE Trans. Vis. Comput. Graph., vol. 27,
     no. 1, pp. 1–13, 2021. doi: 10.1109/TVCG.2019.2933196

[30] Y. Wang, J.-K. Hao, F. Glover, and Z. Lü, "Solving the Minimum Sum
     Coloring Problem via Binary Quadratic Programming," arXiv:1304.5876,
     2013. doi: 10.48550/arXiv.1304.5876

[31] Y. Wang, L. Zhang, T. Hüttner, Y. Zhang, W. Kerle-Malcharek, K. Klein,
     F. Schreiber, and A. Bulling, "Understanding and Enhancing Stereoscopic
     3D Graph Perception with Eye Tracking," IEEE Trans. Vis. Comput. Graph.,
     pp. 1–12, 2026 (Early Access). doi: 10.1109/TVCG.2026.3746476

[32] C. Ware and G. Franck, "Evaluating Stereo and Motion Cues for Visualizing
     Information Nets in Three Dimensions," ACM Trans. Graph., vol. 15,
     no. 2, pp. 121–140, 1996. doi: 10.1145/234972.234975
```
*(※6.0ページ制限に合わせ、執筆段階で 22–26 本へ最終絞り込み。Marseilles データ原典 Mastrandrea et al. 2015 を追加する場合は 1 本差し替え。)*

---

## 付録 A：公開 6 データセット一次数値再集計（全 181 実行・違反 0 検証済み）

[visnotes_final_bench_01/summary.json](../results/experiments/visnotes_final_bench_01/summary.json) より `masuta` 系・臓器サブグラフを除外して再集計した一次確定値。

| 公開データセット | 先行研究対応 | $V$ | $E$ (面数) | $|C|$ (`0-sh`) | $\omega / K_{\mathrm{prop}}$ | $B$: `greedy-input` → `proj35_4dir_w10` | $P(z)$: `greedy-input` → `proj35_4dir_w10` | 35° 4方位平均 FP: `base_3d` → `proj35_4dir_w10` | 35° `max_dir` FP: `base_3d` → `proj35_4dir_w10` | 探索 $t_s$ |
| --- | --- | ---: | ---: | ---: | :---: | --- | --- | --- | --- | ---: |
| `dblp_tpami` | Qu et al. (2022) & Oliver et al. (2024) Table 1 | 314 | 126 (106) | 16 (0) | 3 / 3 | 23 → 20 (`-13.0%`) | 0 → 0 | 0.00 → 0.00 | 0 → 0 | 0.083 s |
| `dblp_tor_2020` | Qu et al. (2022) & Oliver et al. (2024) Table 1 | 527 | 232 (174) | 28 (0) | 3 / 3 | 67 → 57 (`-14.9%`) | 0 → 0 | 2.50 → 1.75 | 5 → 3 | 0.096 s |
| `dblp_tvcg` | Oliver et al. (2024) Table 1/Fig. 10 & (2025) Table 1 | 1,008 | 429 (361) | 973 (634) | 10 / 10 | 704 → 402 (`-42.9%`) | 81 → 19 (`-76.5%`) | 679.00 → 604.00 (`-11.0%`) | 720 → 629 (`-12.6%`) | 0.246 s |
| `marseille_fixed` | Oliver et al. (2025) Fig. 1 系統 (12成分4×3格子固定) | 137 | 126 (126) | 2,243 (1,881) | 34 / 34 | 1,041 → 364 (`-65.0%`) | 0 → 0 | 649.75 → 581.00 (`-10.6%`) | 762 → 636 (`-16.5%`) | 0.129 s |
| `dblp_thms_2023` | Oliver et al. (2024) Table 1 | 1,754 | 635 (571) | 1,164 (382) | 17 / 17 | 1,006 → 678 (`-32.6%`) | 55 → 11 (`-80.0%`) | 481.00 → 376.75 (`-21.7%`) | 574 → 450 (`-21.6%`) | 0.403 s |
| `dblp_tpami_2020` | Oliver et al. (2024) & (2025) Table 1 | 2,054 | 947 (815) | 21,127 (19,859) | 45 / 46 | 7,345 → 4,563 (`-37.9%`) | 1,949 → 978 (`-49.8%`) | 12,490.50 → 11,079.00 (`-11.3%`) | 13,390 → 11,866 (`-11.4%`) | 10.093 s |

---

## 付録 B：公開データ限定に伴う未計測箇所・要再生成図表の一覧

| 優先度 | 対象箇所 | 未計測／要対応の内容 | 現状の代替・状況 |
| :---: | :--- | :--- | :--- |
| **高** | **§4.2 段落3 (MILP)** | 中層数（$K \approx 6\text{–}17$）の公開データ（または `dblp_tvcg` 1-hop / 連結成分サブグラフ）に対する強化MILPの Root LP・認証ギャップ、および `CGL` vs `EXT` アブレーション | 現状の公開データMILP実測は `dblp_tpami`（$E=126, K=3$, ギャップ `1.52%` / `1.58%`）と合成3例（`0.00%`）のみ |
| **高** | **§4.3 段落1 (XY–Zパラドックス)** | 公開データ（`dblp_tvcg` 等）に対する無制約全面2D整形（`paper` / `scalable`）適用時の `0-shared` 増加・$\omega(C)$・$K$・$B$ 悪化量の直接計測 | 公開 `dblp_tvcg` は局所整形比較（違反2・悪化107面・新規包含26組）のみ既計測 |
| **中** | **§4.3 段落1 (C2 統一予算)** | `dblp_thms_2023` へのC2安全修復、および公開全6データ統一の 12スイープ / 35s 予算でのC2修復＋修復後C1ベンチマーク | `dblp_tvcg` は 12スイープ/35s 既計測。他4公開データは `A1_fixed_l0`（6スイープ/15s）で既計測 |
| **中** | **§4.2 段落2 (単視点比較)** | `marseille_fixed` に対する `proj35_single_w05` の実行 | 非自明4公開データ中3件で既計測 |
| **中** | **§4.4 段落2 (C3 反実仮想)** | `dblp_tvcg` 以外の公開中〜高層データ（`dblp_thms_2023`, `marseille_fixed`, `dblp_tpami_2020`）でのハブ切替Z一致率監査 | `dblp_tvcg` 6ハブ15ペア（`43.75% → 100.0%`）は既計測 |
| **中** | **定量図（MILP・スケーリング）** | 中層数公開データの MILP 補完後に、§4.2 段落3 用の定量図（図4：MILP 認証ギャップ＋`STRtree`/CSR 計算時間）を `masuta` 抜きで生成 | クロームレス描画比較図 6 種（下記付録 C）は公開データ限定で撮影・合成済み（ビューア UI 全体スクリーンショットは先行研究に倣い論文本文に含めず、補足動画で提示） |

---

## 付録 C：論文図版対応表（クロームレス図＋定量グラフのみ）

直接先行研究（Qu et al. 2017/2022, Oliver et al. 2024/2025）およびレイアウト手法系 VisNotes 論文に倣い、論文本文にはビューア UI 全体のスクリーンショットを載せず、クロームレス描画比較図と定量グラフのみを使用する（ビューア UI 操作・同期 2 画面比較は補足動画で紹介）。

| 論文図 | 対応箇所 | 撮影済みクロームレス図（`results/experiments/visnotes_paper_figures_01/composed/`） | 状態 |
| --- | --- | --- | :---: |
| **図 1（Teaser）** | §1 Intro | [fig1_teaser_dblp_v68.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig1_teaser_dblp_v68.pdf)（第一候補：`V68`, 貫通リング 3→0）または [fig1_alt_teaser_dblp_v103.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig1_alt_teaser_dblp_v103.pdf)（代替：無改変 `V103`） | 完了 |
| **図 2（パイプライン）** | §3.1 | C2 → C1（SA + MILP）→ C3 の概念パイプライン図（ベクタ作図） | 執筆時作成 |
| **図 3（4 方位比較）** | §4.2 段落2 | [fig_viewpoint_4dir_comparison.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig_viewpoint_4dir_comparison.pdf)（5 シード定量プロファイル＋`seed-0` クロームレス 2×2） | 完了 |
| **図 4（MILP・時間）** | §4.2 段落3 | 強化 MILP 認証ギャップ＋`STRtree`/CSR スケーリング定量図（公開データ限定版） | 追加計測後作成 |
| **図 5（C2 修復）** | §4.3 | [fig_c2_safe_repair_visual.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig_c2_safe_repair_visual.pdf)（`dblp_tvcg` Hub `V68` Top-Down 2D 修復前後） | 完了 |
| **図 6（C3 事例・診断）** | §4.4 | [fig_c3_diagnostics_zghost_hubswitch.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig_c3_diagnostics_zghost_hubswitch.pdf)（Z-Slice Ghost＋ハブ切替 `V103→V48`）および/または [fig1_alt_teaser_dblp_v103.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig1_alt_teaser_dblp_v103.pdf) | 完了 |
| **（補助 / §4.5）** | §4.5 Discussion | [fig_density_spectrum_gallery.pdf](../results/experiments/visnotes_paper_figures_01/composed/fig_density_spectrum_gallery.pdf)（疎〜極密集 4 公開データの適用境界ギャラリー） | 完了 |
