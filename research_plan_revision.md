# PacificVis 2027 VisNotes に向けた研究計画（2026-12-17 改訂第 3 版 /boost：層圧駆動・大域 XY–Z 連成展開計画）

本計画書は、**IEEE PacificVis 2027 VisNotes（締切：2027年1月4日 23:59 AoE、最大 6.0 ページ・参考文献込み、Algorithm & Technique トラック）** での採択を目指し、これまでの 2.5D 層最適化基盤（`feat/visnotes-canopy-adaptive-z`、公開 13 件完走）および直前実験 `visnotes_z_driven_xy_02`（`feat/visnotes-z-driven-bounded-xy`, [report.md](results/experiments/visnotes_z_driven_xy_02/report.md), [esa #9578](https://vdslab.esa.io/posts/9578)）に対してユーザーから寄せられた本質的指摘——**「XY 駆動にしていますか？？ポリゴンがほとんど動いていないように見えます。」**——へ正面から応えるための全面刷新計画である。

従来の「狭い変位半径と 1 ペア逐次移動による微小調整（実最大変位 `0.65%〜1.95%`）」から脱却し、**「2.5D 空間の層圧（Layer Pressure）・共有頂点コミュニティ構造・面積充填下界の診断を駆動力として、描画キャンバス枠・ポリゴン可読性／面積保存・固定 Z ステップの 3 重フェアネスを厳守したまま、密集ポリゴン群を空き空間へ大胆かつ整合的に大域展開（Co-Unfolding）する」** 統一フレームワーク **層圧駆動・大域 XY–Z 連成展開（Layer-Pressure-Driven Global XY–Z Co-Unfolding）** へと研究を昇華させる。

> **着手前確認・ルール遵守事項（2026-12-17）**:
> - **確認済み `AGENTS.md`（ファイル直接読込済み）**:
>   - 実装・実験リポジトリ：`c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
>   - 論文執筆リポジトリ：`c:\Users\shink\evico\pacificvis2027-visnotes-dan\AGENTS.md`（および `japanese-outline` スキル：`c:\Users\shink\evico\pacificvis2027-visnotes-dan\.agents\skills\japanese-outline\SKILL.md`）
> - **esa 原文 #9193 の確認状況（明示義務）**:
>   - 実行環境のシェル／ネットワーク制約（サンドボックス初期化エラー `-1073741502`）により [esa 原文 #9193](https://vdslab.esa.io/posts/9193) を API 経由で直接取得できなかったため、親エージェントが API 経由で取得・照合済みの前版計画書記載方針（Qu et al. 2017 §6 のベースライン位置づけ、実行可能性保存近傍＋$B+\alpha F$＋サンドイッチ定理の継承、XY–Z パラドックスの克服、公開ベンチマークへの統一、3D 遮蔽批判への定量・視覚・ビューア応答）および本リポジトリ内の関連資料（`research_overview.md`, `docs/experiment-history.md`, [視覚的可読性監査レポート](results/reports/visual_readability_audit_20261217.md), 先行研究ライブラリ `deep_research_literature_report.md` / `文献一覧.md`）と照合して策定した。
> - **研究の 2 大アピール軸の強化**:
>   1. **可視化ビジュアルの見栄えを高める最適化定式の提案**：**3 重フェアネス保証（固定キャンバス枠・面積保存／可読性下限・固定ステップ WYSIWYG）** と **面積充填下界 $K_{\mathrm{pack}}$・共有クリーク下界 $\omega_{\mathrm{sh}}$ による 3 レジーム理論分類** の下で、$\tau=0$（完全固定 XY）→ Bounded 中展開 → $\tau=\infty$（キャンバス内自由展開）までを 1 式で連続制御する **層圧駆動・大域 XY–Z 連成展開定式化**（Canopy-Free Layering ＋ 強凸 Water-Filling Adaptive Z-Spacing 統合）。
>   2. **ハイパーグラフの幾何・位相構造から発想した独自ヒューリスティックの提案**：(i) 共有頂点コミュニティ単位で空き領域へ展開しつつ過長コード多角形を同時コンパクト化する **`Cluster Detangler`**、(ii) 既存カーネルの硬直障壁と $O(|E|^2)$ 爆発を刷新した新規疎 C++17 カーネル（`native/co_unfold_kernel.cpp`）上で動的層圧重み・対称性破れ空き領域ポテンシャル・4 方位斜投影分離・品質適応 ARAP を **Elastic-to-Rigid 剛性アニーリング** で解く **`Layer-Pressure Global Unfolding`**、(iii) 既実証の Z 構築・探索（`CCS`＋`Guided SA`）および局所精密仕上げ（`Clique-Breaker` / `Piercing-Pushout` / `Canopy-Slide`）。
> - **色表現方針の統一（計画・図・ビューアの整合）**:
>   - 全面赤塗りを廃し、ユーザー方針（「単色より多色のほうが可読できる場合多色でも可」）と目視検証に基づき、**層高連動ソフト多色（`layer_multi`：低層ティール→中層ブルー／インディゴ→高層アンバー＋高コントラスト濃色輪郭）** を標準表現として統一する（WebGL ビューアでは単色ブルーモードとの切替も維持）。
> - **運用・保護・報告ルール**:
>   - 原本データ、既存表示用 JSON、過去実験結果（`visnotes_canopy_bench_01`, `visnotes_scale_1k_bench_01`, `visnotes_z_driven_xy_02` 等）および既存 `polygon_layout/polygon_kernel.cpp` は上書き・破壊しない。
>   - 新規実装・実験は専用 Git ブランチ **`feat/visnotes-global-xy-z-unfolding`** を作成して作業し、論文採用値はすべて `git_dirty=false`・単一スレッド BLAS・独立監査済み（違反 0）とする。
>   - 各フェーズ終了後、**固定ステップ WYSIWYG かつ同一キャンバス枠の全体ビジュアル比較画像（2D 上面展開対比＋2.5D 層圧縮対比＋局所 Z スライス）** を必ず生成して本文へ織り込み、`python tools/post_esa_report.py --upload-images ...` で esa へ報告する（末尾は必ず `## 結論と今後の展望`）。

---

## 1. 改訂の動機：なぜ前版（`visnotes_z_driven_xy_02`）ではポリゴンが「動いて見えなかった」のか？

### 1.1 実データ・実コード・実測ログの突き合わせで判明した「8 つの構造的ブレーキ」
直前の実験 `visnotes_z_driven_xy_02`（200 / 200 監査 PASS）は、統制対照 `Blind-XY-Sep` が全 8 データセットで 1 層も減らせない中、Z 診断駆動によって $W_{ij}=0$ 優位な 5 データすべてで中央値層数 $K$ を削減できる因果的メカニズムを実証した。

しかし、生成した全体比較図（`overview_tvcg_4stage.png`, `overview_all6_gallery.png`, `overview_highlayer_compression_zslice.png`）、入力トポロジー実データ（`marseille_fixed.json` 等）、`experiments/visnotes_z_driven_xy.py`、`polygon_layout/polygon_kernel.cpp`、および `blind_xy_sep/seed-0/metrics.json` を直接監査した結果、**提案法・対照法の双方が「見た目ほぼ不動」に縛られていた 8 つの構造的ブレーキ** が特定された：

| 構造的ブレーキ | 実コード・実データ・実測ログ上の根拠 | 視覚・性能上の致命的影響 |
| --- | --- | --- |
| **① 極小変位上界 $\tau^*=0.06$ と実変位の矮小化** | `dataset_summary.csv` の実測最大変位は **`0.65%〜1.95%`**、RMS 変位は **`0.06%〜0.63%`**（`DBLP-TVCG`: max `1.95%` / RMS `0.32%`、`Marseilles '13`: max `1.50%` / RMS `0.43%`、`TPAMI '13–'20`: max `0.92%` / RMS `0.09%`、`Vispubdata`: max `0.65%` / RMS `0.06%`）。 | `Marseilles '13` は画面の約 70% が空き領域、`Vispubdata` も外周の大部分が空き領域なのに、中心・右端の密集タワーからポリゴンが脱出できず、見た目上ほぼ止まって見えた。 |
| **② 1 ペア逐次移動による「交通渋滞（デッドロック）」** | `run_clique_breaker`（`visnotes_z_driven_xy.py` L1166–1358）が 1 回に 1 ペア $(e_a, e_b)$ のみを局所押しする設計。密集核内部では周囲数十枚のポリゴンに包囲されており、1 枚を押すと即座に近傍と衝突・棄却される。 | 全クラスタ・全頂点が空き空間へ向かって協調的に広がる「大域展開運動（Collective Unfolding）」が原理的に発生しない。 |
| **③ 硬直な新規重なり障壁 `w_bar = 4.0`** | $C(\mathbf{P}) \setminus C(\mathbf{P}^{(0)})$ へ一律 4 倍ペナルティ（L112, L808–814）を課し、元の重なり集合外の交差を禁止。 | 「34〜45 層密集核から脱出して 2 層の空き地へ移動する」という最も有益な展開移動すらエネルギー悪化と判定されて遮断された。 |
| **④ 入力トポロジーの極端な空間偏在・円周コード化** | 実データ `marseille_fixed.json` の直接検査により判明：**34 層タワーは複数独立ブロックではなく、約 85 頂点が単位円 $x^2+y^2=1$ の円周上に並ぶ「単一連結成分」であり、約 90 枚のコード三角形が円内を横断して重なり合っている**（一方、約 12 個の小型独立成分は最初から左側の格子上に分離配置済み）。`Vispubdata` や `TPAMI '13–'20` でも、初期点配置のせいで巨大・細長ポリゴンが中心部へ折り重なっている。 | 単純な「独立連結成分の剛体移動」だけでは `Marseilles '13` の 34 層タワーは 1 層も解けない。また、巨大コード三角形の初期面積をそのまま厳守すると、過長辺のせいで展開・整形が阻害される。 |
| **⑤ 既存 `polygon_kernel.cpp` のハードコード硬直障壁と $O(|E|^2)$ 爆発** | `polygon_kernel.cpp` L312–340 に **`guard_weight = 100000.0`、`area_ratio ∈ [0.85, 1.15]`、`mean_ratio <= 1.015`、`hull_deficit +0.015`** がハードコードされ、L239–247 で全 $O(|E|^2)$ ペア（`TVCG '13–'20` で約 87.8 万対）を毎回全走査し、さらに初期無効面マスク（`frozen_nodes`）未対応のため L2641 でスキップ分岐が必要だった。 | `blind_xy_sep/seed-0/metrics.json` の実測では `area_ratio ∈ [0.888, 1.150]` の壁に張り付いて **`max_disp = 0.00014〜0.00166`** に麻痺し、しかも `Vispubdata` ではわずか 25 反復×2 回に約 36 秒を要した。そのまま拡張しても Phase E（弾性展開）が 100% 麻痺する。 |
| **⑥ 面積充填下界（鳩の巣原理）の未診断** | 固定キャンバス面積 $A(\mathcal{D}_{\mathrm{pad}})$ 内で全面積和 $\sum A_i(\mathbf{P})$ を固定すると、原理的に $K \ge K_{\mathrm{pack}}(\mathbf{P}) = \lceil \sum A_i(\mathbf{P}) / A(\mathcal{D}_{\mathrm{pad}}) \rceil$ より下には絶対に行けない。 | 空き領域に余裕がある「空間偏在レジーム」と、初期の肥大コード・細長多角形が全面積和を押し上げている「コード肥大／面積飽和レジーム」を区別せず一律の面積比制約を課すと、物理的に達成不可能な目標を立ててしまう。 |
| **⑦ 狭すぎる受理ゲートと `t_alt = 1`** | `eps_mvar = 0.005`, `max_bphys_increase_ratio = 0.05`（L124–125）の厳格ゲートを `t_alt = 1` 直後に適用。 | 大幅圧縮に至る過渡段階で棄却され、大規模データで即座に凍結された。また `Vispubdata` では `MVAR_uniform` が全 seed で上昇したのに `beta_pil=0.50` の Adaptive Z 後に `MVAR` が微減する相互作用も露呈した。 |
| **⑧ 計画書と実装の色方針の齟齬** | `visnotes_z_driven_xy_02` の図とビューアは視認性の高い層別ソフト多色（`layer_multi`）へ進化していたが、改訂第 2 版計画書・`OUTLINE.md` には旧「青一色統一」記述が残存していた。 | 設計思想・図版・論文記述の整合性を統一し、層高連動ソフト多色の知覚的根拠を明文化する必要がある。 |

### 1.2 「案 1（連続パレート制御）」×「案 2（大域自由 2.5D 同時再配置）」の統一的昇華
2 つの発展方向——(1) 展開半径 $\tau$ による連続トレードオフ制御と、(2) 固定キャンバス内での自由な 2.5D 同時再配置——は対立するものではなく、**単一の「層圧駆動・大域 XY–Z 連成展開（Layer-Pressure-Driven Global XY–Z Co-Unfolding）」枠組みの連続動作スペクトル $\tau \in [0, \infty]$** として完全に統合する：

| 動作レジーム（$\tau$） | 変位自由度と面積・可読性保証 | 想定される応用シナリオと期待される視覚・定量変化 |
| --- | --- | --- |
| **$\tau = 0$（Fixed-XY）** | 完全固定（現行手法を厳密包含） | 地理座標や厳密な 2D 埋め込み座標を 1 ピクセルも動かせない応用。Canopy-Free + Adaptive Z のみで最適化。 |
| **$\tau = 0.06$（Micro-Relax）** | 微小調整・厳密面積保存（前版相当） | 元の配置をほぼ完全保存（$k$-NN $> 95\%$）しつつ微小な層数・貫通改善を得る保守的領域。 |
| **$\tau \in \{0.15, 0.25\}$（Bounded Unfolding）** | **★中展開バランス点（厳密面積保存）**：個別面積比 $[0.55, 1.55]$・全面積比 $\ge 0.85$・固定キャンバス $\le 1.10$ を厳守 | 元の空間配置のメンタルマップを大まかに維持しながら、人間の目で明確に「ほどけて読みやすくなった」差と大幅な層数削減を両立。 |
| **$\tau = \infty$（Free 2.5D Co-Unfolding）** | **★大域自由展開（固定キャンバス枠内＋厳密可読性下限）**：初期位置アンカーを外し、固定キャンバス $\le 1.10$・中央値面積比 $\ge 0.75$・最小等価半径／最小頂点距離・自己交差 0・平均正多角形比非悪化を厳守しつつ、肥大コード多角形のコンパクト化と大域再配置を解放 | Qu et al. (2022) や Oliver et al. (2024) と同様に、抽象ハイパーグラフから最初から最も見やすい 2.5D レイアウトを生成する主目的応用。`Marseilles '13` の円周コード塊や `DBLP-TVCG` / `Vispubdata` の密集核を画面全域のデッドスペースへ劇的に展開する。 |

### 1.3 先行研究との決定的な差別化（なぜ XY–Z パラドックスを起こさずに大域展開できるのか）
先行研究（[文献調査レポート](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/deep_research_literature_report.md>)）の 2D ポリゴン配置手法（Qu et al. 2022 `#1`, Oliver et al. 2024 `#5`, 2025 `#6`）は、単一 2D 平面上での正多角形化・構造簡略化を目的とするため、① 全要素無損失のまま適用すると面の膨張により重なり対と必要層数が激増する **XY–Z パラドックス**（過去実測：重なり対 `4,431 → 8,307`）を引き起こし、② 簡略化は要素の統合・削除による情報欠落を伴う。一方、従来の 2.5D 平行平面手法（Qu et al. 2017 `#7` §6、Feyer et al. 2024 `#23`、McGee et al. `#2`）は入力 XY を固定したまま Z 層のみを扱うため、共有頂点ゼロの偶然重なり（高密度公開データで 65%〜94%）や円周コード配置が作る高層タワーを解体できなかった。

本研究は、**「全頂点・全所属・境界順序の 100% 無損失保持」**、**「3 重フェアネス保証」**、および **「面積充填下界 $K_{\mathrm{pack}}$ と共有クリーク下界 $\omega_{\mathrm{sh}}$ による理論的展開可能性診断」** の下で、**Z 側の組合せ・知覚構造（クリーク層圧・斜投影傘遮蔽・共有頂点柱）を共有コミュニティ展開および疎 C++17 連続展開カーネルへ直接還流する初の 2.5D 大域 XY–Z 連成展開手法** として明確な学術的新規性を確立する。

---

## 2. 貢献①（C1）：3 重フェアネス保証下の「層圧駆動・大域 XY–Z 連成展開」定式化

入力は初期 2D 座標 $\mathbf{P}^{(0)} = \{\mathbf{p}_v^{(0)}\}_{v \in V} \subset \mathbb{R}^2$ を持つハイパーグラフ $H=(V, E)$ とする。基準スパンを $S_{\mathrm{ref}} = \max(\operatorname{ptp}_x(\mathbf{P}^{(0)}), \operatorname{ptp}_y(\mathbf{P}^{(0)}))$、固定描画枠（キャンバス）を初期バウンディングボックスへ緩やかなマージン $\rho_{\mathrm{pad}} = 0.05 S_{\mathrm{ref}}$ を加えた矩形 $\mathcal{D}_{\mathrm{pad}}$（面積 $A(\mathcal{D}_{\mathrm{pad}})$）とする。全頂点・全所属・ポリゴン境界順序を 100% 無損失保存したまま、**(1) 共有頂点 XY 座標 $\mathbf{P}$、(2) 整数層配置 $z \in \{0,\dots,K-1\}^{|E|}$、(3) 総高さ固定の連続層間隔 $\Delta h \in \mathbb{R}^{K-1}$** を連成最適化する。

### 2.1 「3 重フェアネス保証（Triple Fairness Invariant）」と「面積充填下界による 3 レジーム分類」

大域 XY 展開に対する査読者の 3 大疑念——**「画面を無限に拡大しただけ」「ポリゴンを豆粒に縮めただけ」「層が減ったぶん Z 間隔を引き伸ばしただけ」**——を、以下の 3 つのハード不変条件と理論下界診断によって構造的に封殺する：

1. **Invariant 1 — 固定キャンバス枠制約（No-Zoom-Cheating）**：
   $$\mathbf{p}_v \in \mathcal{D}_{\mathrm{pad}} \quad (\forall v \in V), \qquad \frac{\max(\operatorname{ptp}_x(\mathbf{P}), \operatorname{ptp}_y(\mathbf{P}))}{S_{\mathrm{ref}}} \le 1.10.$$
   さらに、$\tau < \infty$ の Bounded モードでは全頂点へ有界変位球 $\|\mathbf{p}_v - \mathbf{p}_v^{(0)}\|_2 \le \tau S_{\mathrm{ref}}$ を同時適用する（$\tau = 0$ は完全固定 XY、$\tau = \infty$ は固定キャンバス枠 $\mathcal{D}_{\mathrm{pad}}$ 内で自由展開）。これにより、**外部へ無限拡散するのではなく、元の描画枠内の空きスペース（デッドスペース）を賢く再配分する** ことを強制する。

2. **Invariant 2 — ポリゴン単純性・面積保存／可読性下限・形状品質保存（No-Shrink-Cheating）**：
   - **位相・単純性絶対保証（全モード共通）**：初期時点で単純かつ面積正のすべての面 $e \in E_{\mathrm{face}}$ は、移動後も **厳密に単純（自己交差ゼロ、`is_valid`）かつ向き不変（符号付き面積の符号保存）** を維持する（初期非単純・縮退面の構成頂点は `frozen_mask` により移動凍結し安全保護）。また移動頂点は最小頂点距離下限（$\max(10^{-4} S_{\mathrm{ref}}, 0.35\, d_{\min}^{(0)})$）を厳守する。
   - **Bounded モード（$\tau < \infty$：厳密面積保存）**：個別面の面積比 $A_i(\mathbf{P}) / A_i(\mathbf{P}^{(0)}) \in [0.55, 1.55]$、かつ **全面積和比 $\sum_i A_i(\mathbf{P}) / \sum_i A_i(\mathbf{P}^{(0)}) \ge 0.85$**・**中央値面積比 $\operatorname{med}_i A_i(\mathbf{P}) / \operatorname{med}_i A_i(\mathbf{P}^{(0)}) \ge 0.85$** を厳守し、縮小による見かけの分離を完全に封じる。
   - **Free モード（$\tau = \infty$：厳密可読性下限＋肥大コード健全化）**：豆粒化を防ぐハード下限として、(a) **全ポリゴン等価半径下限** $r_i(\mathbf{P}) = \sqrt{A_i(\mathbf{P})/\pi} \ge \max(r_{\min,\mathrm{abs}},\, 0.50\, r_i^{\mathrm{cap}})$（ただし $r_i^{\mathrm{cap}} = \min(r_i^{(0)},\, 2.0\,\operatorname{med}_j r_j^{(0)})$ とし、標準サイズの面は縮小禁止の一方、円周コードや画面横断の異常肥大ポリゴンだけは中央値サイズ帯への自然なコンパクト化を許可）、(b) **中央値ポリゴン面積比** $\operatorname{med}_i A_i(\mathbf{P}) / \operatorname{med}_i A_i(\mathbf{P}^{(0)}) \ge 0.75$（個別最大面積比 $\le 1.65$）、(c) **全体平均正多角形乖離率の非悪化（$\le 1.10\times$、望ましくは改善）** を強制し、さらに **全面積和比・中央値面積比・面積充填下界 $K_{\mathrm{pack}}$ のすべてを結果表へ完全開示** する。

3. **Invariant 3 — データセット固定ステップ WYSIWYG（No-Z-Stretch-Cheating）**：
   - 初期入力基準 $K_{\mathrm{ref}} = K_{\mathrm{DSATUR}}(\mathbf{P}^{(0)})$ による定数ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$（`canonical_z_step(K_ref)`）を、最適化・独立 Union 評価・静的比較図・WebGL ビューアの 4 箇所すべてで厳密統一する。層数 $K$ が大幅に減っても 1 層あたりの Z 間隔は水増しされず、**物理総高さ $(K-1)\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ の短縮と真の可視率向上が誇張ゼロで直接可視化** される。

4. **★理論診断：面積充填下界（Area-Packing Lower Bound）と 3 レジーム分類**：
   固定キャンバス $\mathcal{D}_{\mathrm{pad}}$ 内での任意の無衝突層割り当てに対して、鳩の巣原理および共有頂点強制重なりから次の 2 つの原理的下界が成立する：
   $$
   K(z, \mathbf{P}) \ge \max\!\Bigl(\,\omega(C(\mathbf{P})),\; K_{\mathrm{pack}}(\mathbf{P})\Bigr), \qquad
   K_{\mathrm{pack}}(\mathbf{P}) = \left\lceil \frac{\sum_{i \in E_{\mathrm{face}}} A_i(\mathbf{P})}{A(\mathcal{D}_{\mathrm{pad}})} \right\rceil, \qquad
   \omega_{\mathrm{sh}} = \omega(C_{\mathrm{sh}}),
   $$
   ここで $C_{\mathrm{sh}} = \{(i,j) \in C \mid W_{ij} \ge 3\}$（または共有頂点強制隣接部分グラフ）である。これにより、ベンチマークを実行前から 3 つの明確な Operating Regime へ数学的に切り分けられる：
   - **Regime A（空間偏在・展開可能レジーム：$\omega_0 \gg \max(\omega_{\mathrm{sh}}, K_{\mathrm{pack}})$）**：画面に十分な空き領域が存在し、層数高騰の主因が局所集中・円周コード配置にある領域（例：`Marseilles '13`, `DBLP-TVCG`, `Vispubdata`）。厳密なフェアネス下でも大幅な層数圧縮と視覚的展開が物理的に実現可能。
   - **Regime B（コード肥大・面積逼迫レジーム：$K_{\mathrm{pack}}(\mathbf{P}^{(0)})$ が肥大外れ値面により高い）**：入力の異常に細長・巨大なポリゴン群がキャンバス面積を圧迫している領域（例：`DBLP-TPAMI '13–'20`, `DBLP-TVCG '13–'20`）。Bounded モードでは $K_{\mathrm{pack}}$ 付近が厳密天井となる一方、Free モードの肥大コード健全化（中央値面積保護下）により追加の層圧縮と形状改善が得られる。
   - **Regime C（疎・強共有剛性レジーム：$\omega_0 \approx \omega_{\mathrm{sh}}$ または $W_0$ 僅少）**：`DBLP-TPAMI '13–'15`, `DBLP-TOR`, `DBLP-THMS+` 等。不要移動を行わず（または貫通解消のみ行い）固定 XY 品質を完全保存する。

### 2.2 層圧駆動・大域 XY 展開エネルギー $E_{\mathrm{unfold}}(\mathbf{P}; z, \mathbf{P}^{(0)})$（全項・解析勾配定義済み）

#### (a) Z 診断による「面層圧」と「ペア層圧重み」
現在の重なりグラフ $C(\mathbf{P})$、有界近最大クリーク集合 $\mathcal{Q}_{\mathrm{top}}$（上限 128 本）、および Z 層配置 $z$ から、各面 $i$ の **正規化層圧（Face Layer Pressure）** $\pi_i \in [0, 1]$ を次で定義する：
$$
\pi_i(z, \mathbf{P}) = \beta_1 \frac{\left|\{Q \in \mathcal{Q}_{\mathrm{top}} \mid i \in Q\}\right|}{\max(1, |\mathcal{Q}_{\mathrm{top}}|)} + \beta_2 \frac{\deg_C(i)}{\max_k \deg_C(k)} + \beta_3 \left(1 - \bar{v}_i(z, \mathbf{P})\right),
$$
ここで $\bar{v}_i(z, \mathbf{P})$ は面 $i$ の 4 方位斜投影可視率（$\beta_1 + \beta_2 + \beta_3 = 1$, 既定 $(0.50, 0.30, 0.20)$）である。これより、動的アクティブ近傍ペア集合 $\mathcal{N}_{\mathrm{act}}$ 内の 2 面ペア $(i, j)$ に対する **非一様な層圧反発重み** を次で定義する：
$$
w_{\mathrm{pres}}(i, j;\, z) =
\begin{cases}
1 + \gamma_{\mathrm{clq}}\, \mathbb{I}[\exists Q \in \mathcal{Q}_{\mathrm{top}}: \{i,j\}\subseteq Q] + \gamma_{\pi}\, (\pi_i + \pi_j), & W_{ij} = 0 \;\;(\text{非共有ペア}), \\
\eta_{\mathrm{sh}}\, (\pi_i + \pi_j), & W_{ij} \in \{1, 2\} \;\;(\text{弱共有ペア},\; \eta_{\mathrm{sh}} \ll 1), \\
0, & W_{ij} \ge 3.
\end{cases}
$$
**ポイント**：全ペア均等重み `1.0` が密集中央で力の釣り合い（膠着）に陥るのと異なり、$w_{\mathrm{pres}}(i, j; z)$ は **「高層タワーの芯（クリーク核）を形成する $W_{ij}=0$ ペアほど数倍〜十倍強く反発し、低圧な外周ペアは軽く道を譲る」** 圧力勾配を生む。しかも **一律 4 倍の新規重なり禁止障壁を撤廃** することで、高層核（$\pi \approx 1$）の面が低圧域（$\pi \approx 0.1$）へ逃げて最大クリーク $\omega(C)$ を下げる **「層圧平準化（Layer-Pressure Equalization）」** が自然に発現する。

#### (b) 連続展開エネルギー本体（新規 C++17 解析勾配カーネル `native/co_unfold_kernel.cpp`）
全項が区分的解析勾配を持ち、有限差分誤差 $< 10^{-6}$ で単体検証可能な形で定式化する：
$$
\begin{aligned}
E_{\mathrm{unfold}}(\mathbf{P};\, z, \mathbf{P}^{(0)}) &=
\underbrace{\sum_{(i,j)\in \mathcal{N}_{\mathrm{act}}} w_{\mathrm{pres}}(i, j;\, z)\, \frac{d_{64}(P_i, P_j;\, m_{ij})^2}{r_i^2 + r_j^2}}_{\text{(1) 動的疎ペア層圧重み付き 64 方向サポート分離}}
+ \underbrace{w_{\mathrm{void}} \sum_{i \in \mathcal{H}_{\mathrm{hot}}(z)} \pi_i \, \Phi_{\mathrm{void}}(\bar{\mathbf{p}}_i;\, \mathbf{t}_i, \rho_{\mathrm{smooth}})}_{\text{(2) 対称性破れ空き領域ポテンシャル（頂点平均 $\bar{\mathbf{p}}_i$ 駆動）}} \\
&\quad + \underbrace{w_{\mathrm{can}} \sum_{(u,v)\in \mathcal{E}_{\mathrm{can}}(z)} \frac{c(u\to v)}{4} \sum_{\theta \in \Theta} \frac{d_{16}\!\bigl(M_\theta P_u + \mathbf{s}_\theta z_u,\; M_\theta P_v + \mathbf{s}_\theta z_v;\, 0\bigr)^2}{r_u^2 + r_v^2}}_{\text{(3) 4 方位斜投影シフト・サポート分離（解析勾配完備）}} \\
&\quad + \underbrace{w_{\mathrm{rigid}}^{(t)} \sum_{f \in E_{\mathrm{face}}} E_{\mathrm{shape}}^{(t)}(P_f;\, P_f^{(0)}) + w_{\mathrm{guard}}^{(t)} E_{\mathrm{fair\_soft}}(\mathbf{P}; \mathbf{P}^{(0)})}_{\text{(4) 品質適応 ARAP 剛体保存＆パラメータ化ソフト障壁}}
+ \underbrace{w_{\mathrm{box}} \sum_{v \in V} \operatorname{dist}^2(\mathbf{p}_v, \mathcal{D}_{\mathrm{pad}})}_{\text{(5) 固定キャンバス枠障壁}}
+ \underbrace{w_{\mathrm{anc}}(\tau) \sum_{v \in V} \frac{\|\mathbf{p}_v - \mathbf{p}_v^{(0)}\|_2^2}{S_{\mathrm{ref}}^2}}_{\text{(6) 展開自由度アンカー（$\tau=\infty$ で 0）}}.
\end{aligned}
$$
各新規項の数学的・実装的精密化（前版および設計監査で露呈した落とし穴の完全解消）：
- **項 (1) の疎アクティブペア化**：既存 `polygon_kernel.cpp` の全ペア $O(|E|^2)$ 走査（`TVCG '13–'20` で 87.8 万対）を廃し、外側ステージ開始時に STRtree / AABB（探索半径マージン拡張付き）で抽出した **動的アクティブペア $\mathcal{N}_{\mathrm{act}}$**（重なり対＋近傍対＋高圧クリーク対、全体の数％＝数千〜数万対）のみを C++17 へ渡すことで **20〜30 倍の高速化** を達成する。
- **項 (2) の対称性破れ空き領域ポテンシャル $\Phi_{\mathrm{void}}$**：面積重心ではなく **頂点算術平均 $\bar{\mathbf{p}}_i = \frac{1}{|V_i|}\sum_{v\in V_i}\mathbf{p}_v$** を用いることで、ゼロ面積除算のリスクを排除し勾配を $\frac{1}{|V_i|}\nabla\Phi_{\mathrm{void}}(\bar{\mathbf{p}}_i)$ へ簡潔化する。さらに、円周対称な密集核（`Marseilles '13` 等）の中心で局所密度勾配 $\nabla \rho_{\mathrm{smooth}} \approx \mathbf{0}$ となって膠着する対称性トラップを防ぐため、$\Phi_{\mathrm{void}}$ は **(i) `Cluster Detangler` が各コミュニティへ割り当てた空き領域ターゲット $\mathbf{t}_i$ への緩やかな誘導項 $\frac{1}{2}\|\bar{\mathbf{p}}_i - \mathbf{t}_i\|_2^2 / S_{\mathrm{ref}}^2$** と **(ii) 多重スケール平滑化密度場 $\rho_{\mathrm{smooth}}(\bar{\mathbf{p}}_i)$（双一次／ガウス基底の解析勾配付き）** の和として定義する。
- **項 (3) の 4 方位斜投影分離**：未定義なブラックボックス記号を排し、4 方位正射影 $M_\theta \mathbf{p}_v + \mathbf{s}_\theta z_e$（$\mathbf{s}_\theta = (0, \delta_{\mathrm{vis}}\cos 35^\circ)^\top$）上の 16 方向 log-sum-exp サポート重なり深さ $d_{16}$ として明示定義する。これは項 (1) と同一の微分構造を持つため、C++17 で厳密な区分的解析勾配を高速計算できる。
- **項 (4) の品質適応 ARAP とパラメータ化ソフト障壁**：
  - 既存 `polygon_kernel.cpp` のハードコード壁（`guard_weight=100000`, `area ∈ [0.85, 1.15]`, `mean_ratio <= 1.015`）を **完全に廃止** し、全パラメータを外部制御可能とする。
  - **品質適応形状参照 $E_{\mathrm{shape}}^{(t)}$**：初期形状が健全な面（初期正多角形乖離率 $R_f^{(0)} \le 2.0$）には **並進・回転不変 ARAP 剛体残差** を適用して元の美しい形を守り、初期時点で過度に細長・凹・円周コード化している面（$R_f^{(0)} > 2.0$）には **ARAP 重みを弱めて凸性・正多角形近似（等辺・正多角形当てはめ残差）をブレンド** する。これにより、展開の副産物として **歪んだ入力ポリゴンほど綺麗で見やすい多角形へ自然整形** される。
  - **初期無効面保護（`frozen_mask`）**：C++17 カーネルへ頂点ごとの `uint8_t frozen_mask[n]` を渡し、初期非単純・縮退面の頂点勾配を厳密にゼロ固定する。これにより全 8 データセットでスキップなしのネイティブ高速実行が可能となる。

### 2.3 Z 側 2 段階定式化（既存実績の完全継承）
展開された XY 座標 $\mathbf{P}$ に対して、以下の既実証 2 段階 Z 定式化を同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 上で結合する：
1. **Stage 1：Canopy-Free Layering**（$\min_z J_{\mathrm{vis}}(z; \mathbf{P}) = B(z) + \alpha F_{\mathrm{scaled}}(z) + \gamma P(z; \mathbf{P}) + \lambda \Omega_{\mathrm{asym}}(z; \mathbf{P})$ s.t. $|z_i - z_j| \ge 1$ for $(i,j)\in C(\mathbf{P})$、ネイティブ C++17 `SearchInputV4` CSR 差分評価）。
2. **Stage 2：総高さ固定・強凸 Water-Filling Adaptive Z-Spacing**（$\sum_{k=0}^{K-2}\Delta h_k = K - 1$, $\beta_{\mathrm{pil}}=0.50, \beta_{\mathrm{reg}}=0.15, \Delta h_k \in [0.45, 2.25]$, KKT 残差 $< 10^{-13}$）。※なお `Vispubdata` 等で `beta_pil=0.50` が全層俯瞰 `MVAR` と局所 `MVAR_w5` / 柱長 $B_{\mathrm{phys}}$ の間でトレードオフを生じる既知挙動は、統一パラメータ下で両指標（`MVAR_uniform`, `MVAR_adaptive`, `MVAR_w5`, `B_phys`）を併記開示する。

---

## 3. 貢献②（C2）：Z–XY 連成・大域展開ヒューリスティック群（3 層ハイブリッド設計）

前版の局所交通渋滞と、`marseille_fixed.json` の円周コード単一連結成分の実態を踏まえ、**① 離散大域展開（`Cluster Detangler` v2）→ ② 疎 C++17 連続大域展開（`Elastic-to-Rigid Layer-Pressure Unfolding`）→ ③ 離散 Z 最適化＆局所精密仕上げ** の 3 層協調ヒューリスティック群を構築する。

### 3.1 ★独自・離散大域ヒューリスティック①：`Cluster Detangler`（共有コミュニティ展開＋コード・コンパクト化）
ハイパーグラフの密集タワーは **(a) 独立連結成分同士の重なり** と **(b) 単一連結成分内部の円周コード化／局所過密（`Marseilles '13`, `DBLP-TVCG`, `Vispubdata` 等）** の 2 形態を取る。`Cluster Detangler` は双方を統一的にほぐすハイパーグラフ特化ヒューリスティックである：

1. **ステップ 1（共有頂点グラフの 2 階層分解）**：
   - ハイパーエッジ間の共有頂点グラフ $G_{\mathrm{sh}} = (E, \{(i,j) \mid W_{ij} \ge 1\})$ を構築する。
   - **(a) 重なり合う独立連結成分が存在する場合**：重なりクリーク核 $\mathcal{Q}_{\mathrm{top}}$ 内で $W_{ij}=0$ かつ異なる連結成分に属する成分群は、**形状歪みゼロの純粋剛体並進＋最適回転** で空き領域へ再配置する。
   - **(b) 単一連結成分の内部が高層タワー化している場合（`Marseilles '13` 単位円コア・共著ネットワーク群）**：$G_{\mathrm{sh}}$ 上の共有辺重み $W_{ij}$ を用いて、**強共有結合を内部に閉じ込めつつ高圧クリークを分断する共有コミュニティ分割**（重み付き貪欲モジュラリティ／Louvain 風ボトムアップ統合、サイズ上限 $s_{\max}$）を実行する。さらに、各頂点 $v$ を最も強い帰属コミュニティ $c(v)$ へ割り当て、複数コミュニティを跨ぐ頂点を **ブリッジ頂点 $V_{\mathrm{bridge}}$** として識別する。
2. **ステップ 2（空き領域ターゲット配置 — Void-Aware Community Layout）**：
   - キャンバス $\mathcal{D}_{\mathrm{pad}}$ を $16\times 16$ 密度グリッド $\rho_{\mathrm{grid}}$ で評価し、低密度空きセル集合 $\mathcal{V}_{\mathrm{void}}$ を抽出する。
   - 高層圧コミュニティ（平均 $\pi_i$ が高いクラスタ）から順に、① コミュニティ間の **層圧重み付き反発力**、② コミュニティ間の **共有ブリッジ数 $W_{\mathrm{comm}}(c_1, c_2)$ に比例する引力バネ**、③ 空きセル $\mathcal{V}_{\mathrm{void}}$ への **密度勾配引力**、④ 変位上限 $\tau S_{\mathrm{ref}}$（$\tau=\infty$ なら $\mathcal{D}_{\mathrm{pad}}$ 全域）の 4 力が均衡する低次元コミュニティ重心配置 $\{\mathbf{t}_c\}$ を数 ms で計算する。
3. **ステップ 3（コミュニティ展開＋過長コード同時コンパクト化 — Co-Unfold & Chord Compaction）**：
   - **重要設計**：`Marseilles '13` のように同一コミュニティの頂点群が初期時点で単位円の両端に引き離されている場合、コミュニティ全体を単一並進させるだけでは巨大なコード三角形は解消されない。そこで、各コミュニティ $c$ の内部頂点 $v$ に対して次を同時適用する：
     $$\mathbf{p}_v^{\mathrm{prop}} = \mathbf{t}_c + \kappa_{\mathrm{comp}}(\tau) \cdot R(\theta_c)\,(\mathbf{p}_v^{(0)} - \bar{\mathbf{c}}_c),$$
     ここで $\mathbf{t}_c$ は空き領域ターゲット重心、$R(\theta_c)$ はブリッジ張力を最小化する最適回転角、$\kappa_{\mathrm{comp}}(\tau) \in [0.65, 1.0]$ は **Bounded モードでは $1.0$（剛体保存）**、**Free モードかつ過長コード検出時のみ局所コンパクト化係数（$<1.0$、ただし可読性下限厳守）** とする。
   - ブリッジ頂点 $v \in V_{\mathrm{bridge}}$ には隣接コミュニティ目標位置の共有重み付き調和平均（＋1-ring 自己交差回避微調整）を与え、ステップ幅 $\alpha \in \{1.0, 0.75, 0.5, 0.25\}$ のバックトラックで **固定キャンバス枠・全影響面単純性（自己交差 0）・向き保存・可読性／面積下限** を厳密検証する。
   - 受理基準：**$\omega(C)$ または高圧重なり総和 $\sum w_{\mathrm{pres}} A_{\mathrm{ov}}$ が厳密減少する移動** を受理し、ターゲット位置 $\{\mathbf{t}_c\}$ をそのまま次段の連続展開ポテンシャル $\Phi_{\mathrm{void}}$ へ引き渡す（対称性破れの完全連携）。

### 3.2 ★独自・連続大域ヒューリスティック②：疎 C++17 `Elastic-to-Rigid Layer-Pressure Unfolding`
新規ネイティブ C++17 カーネル **`native/co_unfold_kernel.cpp`**（既存 `polygon_kernel.cpp` は無変更保持）上で、**動的疎ペア更新 × 2 段階剛性アニーリング（Elastic-to-Rigid Schedule）** を実行する：

1. **Phase E（Elastic Unfolding — 弾性展開フェーズ）**：
   - ソフト障壁重み $w_{\mathrm{guard}}$ を低値（例：$10.0$、ハードコード `100000` 壁なし）に緩め、$w_{\mathrm{rigid}} \in \{25.0, 8.0\}$ の低剛性設定で、動的層圧重み $w_{\mathrm{pres}}$・対称性破れ空き領域ポテンシャル $w_{\mathrm{void}}$・4 方位斜投影分離 $w_{\mathrm{can}}$ を強く効かせて L-BFGS-B を回す（2 サブステージ、各ステージ開始時に AABB/STRtree で疎アクティブペア $\mathcal{N}_{\mathrm{act}}$ を再構築）。
   - 変位ボックス制約は $\mathcal{D}_{\mathrm{pad}}$ と（$\tau<\infty$ 時）$L_\infty$ 外接箱の積集合とし、共有頂点で絡み合ったポリゴン群が密集核の交通渋滞をすり抜けて空き領域へ一気に展開する。
2. **Phase R（Rigid & Quality Shape Recovery — 剛体・美観回復フェーズ）**：
   - Phase E 後の展開配置を初期値として、$w_{\mathrm{rigid}}$ を段階的に引き上げ（例：$60.0 \to 180.0$）、パラメータ化ソフト障壁 $w_{\mathrm{guard}}$ を Triple Fairness 目標閾値へ整合させて L-BFGS-B で仕上げる（その間も $w_{\mathrm{pres}}$ を中程度に維持し、**せっかく展開したポリゴンが元の密集塊へ逆戻りするのを防ぐヒステリシス** を確保）。
   - 品質適応 ARAP により、健全面は元形状へ綺麗に復帰し、初期歪み面（$R_f^{(0)} > 2.0$）はより整った凸・正多角形寄りの美観へ回復する。
3. **厳密安全射影＆ラインサーチ（違反 0 絶対保証）**：
   - 各フェーズ末に $\mathcal{D}_{\mathrm{pad}}$ への射影および（$\tau<\infty$ 時）$L_2$ 変位球射影を施し、Shapely で **全ポリゴン自己交差 0・向き反転 0・最小距離・面積保存／可読性下限** を厳密監査する。万一違反面が 1 件でも残る場合は、違反面局所修復または安全ステップ幅 $\alpha$ バックトラックにより **違反 0 を絶対保証** する。

### 3.3 既存実証＋精密仕上げ軸＆Coarse-to-Fine 交互協調ループ（決定論的受理ゲート明文化）
大域展開の後に、前版で効果が実証済みの **Z 構築・探索（`CCS` + `Visual-Defect-Driven Guided SA`）** と **局所精密仕上げ（`Clique-Breaker` / `Piercing-Pushout` / `Canopy-Slide` + Post-Z `Piercing-Pushout`）** を結合する：

```text
Input:  初期座標 P^(0), 展開予算 tau in [0, inf], 固定キャンバス D_pad
        基準ステップ delta_vis = canonical_z_step(K_ref),  K_ref = K_DSATUR(P^(0))
Step 0: Z_0 = OptimizeZ(P^(0), delta_vis)         [CCS + Guided SA]
        if tau == 0: goto Step 4                  (完全固定 XY を厳密包含)

Loop r = 1 .. T_alt (既定 T_alt = 2):
  Step 1 (Z 層圧・下界診断):
        Z_{r-1} と C(P^(r-1)) から近最大クリーク群 Q_top、面層圧 pi_i、
        動的疎ペア層圧重み w_pres(i,j)、残存傘遮蔽 E_can、活動貫通 P_active、
        密度グリッド rho_grid、および充填下界 K_pack を計算。
  Step 2 (大域展開: Cluster Detangler + 疎 C++17 Elastic-to-Rigid Unfolding):
        2a. [r == 1 または K 未収束時] Cluster Detangler により高圧共有コミュニティを
            空き領域ターゲット {t_c} へ展開（Free 時は過長コード同時コンパクト化）。
        2b. 疎 C++17 Layer-Pressure Unfolding (Phase E 弾性展開 -> Phase R 剛体・美観回復)
            を {t_c} 連携の空き領域ポテンシャル＆4方位斜投影分離付きで実行。
        2c. 3 重フェアネス厳密監査（固定キャンバス・自己交差 0・面積/可読性下限・変位 <= tau）。
  Step 3 (局所精密仕上げ + Z 再最適化 + 決定論的展開受理ゲート):
        3a. 残存する近最大クリーク・活動貫通・傘遮蔽へ局所 3 オペレータ（CB / PP / CS）を適用。
        3b. Z_cand = OptimizeZ(P_cand, delta_vis) を再求解し、Post-Z Piercing-Pushout を適用。
        3c. 決定論的展開受理ゲート（XY-Z Paradox Guard v2）:
            - [必須条件] overlap_violations == 0 かつ 3重フェアネス全件 PASS。
            - [層数圧縮受理 (K_cand < K_best)]
              DeltaK = K_best - K_cand とし、
                * Bounded (tau < inf):
                    MVAR_unif(cand) >= MVAR_unif(best) - min(0.015, 0.005 * DeltaK)
                    かつ B_phys(cand) <= B_phys(best) * (1.0 + min(0.15, 0.04 * DeltaK))
                * Free (tau = inf):
                    MVAR_unif(cand) >= MVAR_unif(best) - 0.010
                    かつ (K_cand <= K_best - 2 または MVAR_unif(cand) >= MVAR_unif(best))
                    かつ B_phys(cand) <= B_phys(best) * 1.15
            - [同層改善受理 (K_cand == K_best)]
                MVAR_unif(cand) > MVAR_unif(best) + 1e-4 かつ SOP50(cand) <= SOP50(best)
                かつ P(cand) <= P(best) かつ B_phys(cand) <= B_phys(best) * 1.03
                （または P(cand) < P(best) かつ MVAR_unif・SOP50・B_phys 非悪化）
            条件を満たせば (P_best, Z_best) <- (P_cand, Z_cand) を更新。

Step 4 (Stage 2 Adaptive Z-Spacing & 独立厳密監査):
        確定 (P^*, Z^*) へ総高さ固定 Water-Filling Adaptive Z-Spacing (KKT < 1e-10) を適用。
        全ペア STRtree 違反 0・3 重フェアネス 100% 遵守・固定ステップ厳密 Union 可視性を独立監査。
```

- **段階的 $\tau$ ウォームスタートの継承**：$\tau \in \{0.00, 0.06, 0.15, 0.25, 0.40, \infty\}$ のパレートスイープでは、小さい $\tau$ の検証済み最良解からウォームスタートし、**$\tau$ 増大に伴う層数 $K$ の単調非増加（逆戻りゼロ）** を構造的に保証する（なお $\tau = \infty$ では、`tau=0.40` ウォームスタートと初期座標からの直接 `Cluster Detangler` の 2 候補を同一予算内で比較し、ゲートを満たす最良解を採用することで局所解トラップも回避する）。
- **計算時間の現実性（実測裏付け）**：既存 `polygon_kernel.cpp` の $O(|E|^2)$ 全ペア走査（`Vispubdata` で 25 反復×2 回 ≈ 36 秒）から動的疎ペア（$\sim 3\%$ のペア数）へ切り替えることで、1 回評価は約 20〜30 倍高速化され、L-BFGS-B 60〜100 反復でも中規模（$|E| \le 500$）で 0.5〜2 秒、大規模（$|E| \approx 1{,}500$）でも 5〜15 秒級に収まる見込み（Phase 1A で実測確認する）。

---

## 4. 貢献③（C3）：視覚的に一目で伝わる表現設計・厳密統制ベンチマーク＆ 6 ページ論文構成

### 4.1 視覚エンコーディングと「展開＋圧縮が一目で分かる」比較図設計
前版の視覚監査（[visual_readability_audit_20261217.md](results/reports/visual_readability_audit_20261217.md)）およびユーザーフィードバック（「ポリゴンが動いたこと」「明らかに読みやすくなったこと」「多色でも可」）を反映し、以下へ統一する：

1. **層高連動ソフト多色（`layer_multi`）＋高コントラスト濃色輪郭の標準化**：
   - 全面コーラル赤塗りを完全廃止し、全比較図・論文図・WebGL ビューアの既定表現を **層高連動ソフト多色（低層ティール→中層ブルー／インディゴ→高層アンバー、低不透明度塗り＋高コントラスト濃色輪郭）** へ統一する。
   - ランダム多色（混色による偽境界の主因）と異なり、**色相が連続的に層高 $h_k$ と 1 対 1 対応する** ため、同一層内の色衝突を避けつつ「どの層にあるか」「層数 $K$ がどれだけ圧縮されたか」を直感的に知覚できる（WebGL ビューアでは単色ブルー切替も維持）。
2. **「XY 展開＋Z 圧縮」の 2 軸を一発で見せる比較レイアウト**：
   - **2D 上面展開図（Top-Down XY Footprint）**：`初期 2D 入力` vs `Blind-XY-Unfold` vs `Proposed-CoUnfold` を同一固定キャンバス枠 $\mathcal{D}_{\mathrm{pad}}$ で並置し、**円周・中央に固まっていた密集塊が空きスペースへ綺麗に広がった様子（＋主要コミュニティ変位フロー矢印）** を一目で視認させる。
   - **2.5D 固定ステップ立体比較（Same $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$）**：`Legacy-4Dir` → `Proposed-FixedXY (τ=0)` → `Proposed-CoUnfold (Bounded τ=0.25)` → `Proposed-CoUnfold (Free τ=∞)` を同一ステップ・同一視点・Z レール付きで並置し、**スタックの物理高さ短縮と個別ポリゴン・垂直柱の可読性向上** を直接対比する。
   - **高層データ向け Z スライス帯＆1-hop Focus+Context**：展開後も $K \ge 20$ が残る大規模高密データでは、全体での層圧縮対比に加えて最密 5 層 Z スライス帯と WebGL 1-hop ビューア事例を併置し、Operating Regime を誠実に提示する。

### 4.2 ベンチマーク構成・非ストローマン統制比較・評価指標体系
すべて SHA-256 検証済みの公開データセット 8 件（公開 6 件 × 5 seed ＋ Scale-1k 代表 2 件 × 3 seed、単一スレッド BLAS）を用いる。

1. **比較対象（全手法・同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・同一最終 Z 予算 `8,000` 反復）**：
   - `Greedy-FirstFit`（$\tau=0$、Qu et al. 2017 §6 相当）
   - `Legacy-4Dir`（$\tau=0$、従来 0/1 4 方位＋等間隔 Z）
   - `Proposed-FixedXY`（$\tau=0$、Canopy-Free + CCS + Guided SA + Adaptive Z）
   - **`Blind-XY-Unfold`（厳密非ストローマン統制ベースライン）**：提案法と **全く同じ新規疎 C++17 カーネル（`co_unfold_kernel.cpp`）・同じパラメータ化ソフト障壁・同じ `frozen_mask`・同じ Elastic-to-Rigid スケジュール・同じ $\tau$・同じ固定キャンバス枠・同じ最終 Z 最適化** を用い、**Z 診断由来の駆動（層圧重み $w_{\mathrm{pres}}$・`Cluster Detangler`・ホットコア空き領域ポテンシャル・4 方位斜投影分離・局所 Z 3 操作）だけを除いた** 一様 $W_{ij}=0$ 2D 分離（重み定数 `1.0`）。前版で `Blind-XY-Sep` が `polygon_kernel.cpp` のハードコード壁で `0.1%` しか動けなかった欠陥を完全解消し、`Blind-XY-Unfold` の実変位（`max_disp`, `rms_disp`）も並記して **「本当に大きく動かした一様 2D 分離」に対して Z 層圧駆動が勝つ因果性** を厳密検証する。
   - **`Qu2022-Style-Reg`（XY–Z パラドックス実証対照・代表データ）**：既存 `solve_polygon_layout.py` の 2D 正多角形整形後に Z 最適化を適用し、面膨張による重なり・層数・遮蔽悪化（XY–Z パラドックス）と提案法の対比を実証する。
   - **`Proposed-CoUnfold (Bounded, τ_mid)`**（$\tau = 0.25$、メンタルマップ配慮・厳密面積保存の中展開バランス点）
   - **`Proposed-CoUnfold (Free, τ = ∞)`**（固定キャンバス枠内＋可読性下限下の大域自由 2.5D 連成展開）

2. **連続パレート＆コンポーネント別アブレーション**：
   - **連続パレートスイープ**：代表 4 データ（`DBLP-TVCG`, `Marseilles '13`, `DBLP-TPAMI '13–'20`, `Vispubdata`）で $\tau \in \{0.00, 0.06, 0.15, 0.25, 0.40, \infty\}$ をスイープし、メンタルマップ保存（$\mathrm{RMS}_{\mathrm{disp}}$, $k$-NN 保存率）vs 2.5D 可読性（$K, \mathrm{MVAR}, \mathrm{CVR}_{80}, \mathrm{SOP}_{50}, P(z)$）の完全なパレート曲線を描画する。
   - **大域展開アブレーション**：Full vs `w/o Cluster Detangler` vs `w/o Layer-Pressure Weights` vs `w/o Void Potential` vs `w/o Elastic-to-Rigid` vs `w/o Local Polish` vs `Blind-XY-Unfold`。
   - **Z 側参照資産の活用**：既実証の Z 構築×探索 2×2（CCS / DSATUR × Guided / Uniform SA）および強化 MILP 双対下界（合成 3 ケース `0.00%`、`DBLP-TPAMI '13–'15` `1.52%`/`1.58%`）を簡潔に参照し、Z 離散探索の近最適性を裏付ける。

3. **評価指標（循環論法ゼロ・3 重フェアネス完全監査）**：
   - **層数・下界・重なり圧縮**：違反数（厳密 0）, クリーク下界 $\omega(C)$, 面積充填下界 $K_{\mathrm{pack}}$, 使用層数 $K$, 総重なり $|C|$, 非共有重なり $|C_{W=0}|$
   - **独立厳密 Union 可視性（Fixed-Step WYSIWYG）**：$\mathrm{MVAR}$（uniform ＆ adaptive 併記）, $\mathrm{MVAR}_{\mathrm{worst}}$, $\mathrm{MVAR}_{\mathrm{aw}}$, 高可視・非断片化率 $\mathrm{CVR}_{80}$, 重度隠蔽 $\mathrm{SOP}_{50}$ / $\mathrm{SOP}_{50,\mathrm{worst}}$, 5 層 Z スライス窓 $\mathrm{MVAR}_{w=5}$
   - **ハイパーグラフ構造可読性**：活動貫通 $P(z)$, 実空間柱長 $B_{\mathrm{phys}}$
   - **3 重フェアネス＆形状・メンタルマップ監査**：キャンバススパン比 $S(\mathbf{P})/S(\mathbf{P}^{(0)}) \le 1.10$, 全面積和比, 中央値面積比, 個別面積比・最小等価半径比, 自己交差 0, 向き反転 0, 平均正多角形乖離率 $R_{\mathrm{mean}}$, 凸包欠損 $D_{\mathrm{hull}}$, $\max|\Delta\mathbf{p}|/S_{\mathrm{ref}}$, $\mathrm{RMS}_{\mathrm{disp}}$, $k$-NN 保存率（$k=10$）

### 4.3 VisNotes 6.0 ページ構成（意味的・番号なし命名厳守）

| セクション | 目安分量 | 内容と対応図表（Semantic Float Names） |
| --- | ---: | --- |
| **Abstract & §1 Introduction** | 1.15 p | 2D 重なりの限界と「固定 XY の高層タワー天井 vs 無制約 2D 整形の XY–Z パラドックス」の二項対立、**2D 上面展開＋2.5D 固定ステップ層圧縮 Teaser（`figs/teaser-co-unfolding.pdf`）**、3 貢献。 |
| **§2 Related Work** | 0.55 p | 2D ポリゴン自動配置・簡略化（Qu 2022, Oliver 2024/2025）、2.5D 平行平面・知覚研究（Qu 2017, McGee 2019, Evans 2019, Feyer 2024）、無向彩色型層割り当てと XY–Z 連成展開の未開拓性。 |
| **§3 Method** | 1.95 p | **§3.1 3 重フェアネス保証と面積充填下界下の層圧駆動 XY–Z 連成展開定式化**（固定キャンバス・面積保存／可読性下限・固定ステップ WYSIWYG・$K_{\mathrm{pack}}$・層圧エネルギー $E_{\mathrm{unfold}}$・Canopy-Free・強凸 Water-Filling Adaptive Z、`figs/method-pressure-unfolding.pdf`）、**§3.2 3 層協調展開ヒューリスティック**（`Cluster Detangler`＋疎 C++17 `Elastic-to-Rigid Layer-Pressure Unfolding`＋局所精密 3 操作・CCS・Guided SA・決定論的受理ゲート）、**§3.3 層高連動ソフト多色エンコーディングと 1-hop WebGL ビューア**。 |
| **§4 Evaluation** | 1.50 p | **§4.1 実験設定と 3 重フェアネス知覚・メンタルマップ指標**、**§4.2 公開ベンチマーク定量比較（`tables/benchmark-counfold-summary.tex`）＋MILP 双対下界・XY–Z パラドックス対照**、**§4.3 $\tau \in [0,\infty]$ 連続パレート＆コンポーネント別アブレーション（`figs/pareto-and-ablation.pdf`）**、**§4.4 大域展開ビジュアル比較＆Z スライス／WebGL 1-hop 事例（`figs/highlayer-unfolding-and-viewer.pdf`）**。 |
| **§5 Discussion, Limitations & §6 Conclusion** | 0.35 p | 3 レジーム動作指針（空間偏在 vs コード肥大／面積逼迫 vs 強共有剛性、$\tau=0$ vs Bounded vs Free）、計算時間と形状・適応 Z トレードオフ、被験者実験不在の限界と将来課題。 |
| **References** | 0.50 p | 精選 20〜24 本（6.0 ページ厳守）。 |

---

## 5. 18 日間実行スケジュール（2026-12-17 → 2027-01-04 厳守）と強化 Go/No-Go ゲート

既存の C++17 Z 探索（`SearchInputV4`）、Water-Filling Adaptive Z、独立厳密 Union 評価器、層別多色レンダラ、WebGL 1-hop ビューア、公開 8 データセットがすべて稼働済みであるため、新規開発を **「疎 C++17 層圧展開カーネル（`native/co_unfold_kernel.cpp`）＋ `Cluster Detangler` v2 ＋ Elastic-to-Rigid 協調ループ」** に集中し、余裕を持って締切前日投稿を完遂する。

### 5.1 フェーズ別・日別マイルストーン

| 期間 | フェーズ | 具体的タスクと成果物 | 検証・完了ゲート |
| --- | --- | --- | --- |
| **12/17（Day 0）** | **Phase 0：`/boost` 計画＆アウトライン確定** | 本計画書（改訂第 3 版）と [OUTLINE.md](../pacificvis2027-visnotes-dan/OUTLINE.md) を確定。新実験専用ブランチ `feat/visnotes-global-xy-z-unfolding` を `feat/visnotes-z-driven-bounded-xy` から分岐作成。 | 両リポジトリの計画・アウトライン整合＆`japanese-outline` 4 点監査合格。 |
| **12/18–12/19（Day 1–2）** | **Phase 1A：疎 C++17 層圧展開カーネル＆ `Cluster Detangler` v2 実装** | ① 新規 `native/co_unfold_kernel.cpp`（動的疎アクティブペア、`frozen_mask`、パラメータ化ソフト障壁、品質適応 ARAP、対称性破れ $\Phi_{\mathrm{void}}$、4 方位斜投影分離 $d_{16}$）を実装・ビルド（既存 `polygon_kernel.cpp` は無改変）。② Z 層圧・充填下界 $K_{\mathrm{pack}}$ 診断と `Cluster Detangler` v2（独立成分剛体展開＋共有コミュニティ展開＆コード・コンパクト化）を実装。③ 3 重フェアネス監査関数と単体テスト（全項有限差分勾配誤差 $<10^{-6}$、人工円周コードタワー展開テスト、`Vispubdata` 速度ベンチ）を整備。 | 全単体テスト pass。C++17 解析勾配と数値微分が全項一致。`Marseilles '13` 単一連結円周タワーおよび人工タワーが 3 重フェアネス厳守で大幅圧縮され、大規模 1 評価が数十 ms 級に収まることを確認。 |
| **12/20–12/21（Day 3–4）** | **Phase 1B：Elastic-to-Rigid 協調ループ＆非ストローマン `Blind-XY-Unfold` 統合** | ① `experiments/visnotes_co_unfolding.py` を完成（`Cluster Detangler` v2 → 疎 C++17 Elastic-to-Rigid → 局所精密 3 操作 → Z 再最適化 → 決定論的受理ゲート → Water-Filling Adaptive Z）。② 同一 `co_unfold_kernel.cpp`・同一ガード・同一スケジュールの非ストローマン統制対照 `Blind-XY-Unfold` および `Qu2022-Style-Reg` 対照ラッパーを整備。③ `Marseilles '13`・`DBLP-TVCG`・`Vispubdata` スモーク実行＆上面/2.5D 目視確認。 | 全テスト pass。$\tau=0$ で既存解と完全一致、$\tau>0 / \infty$ で 3 重フェアネス 0 違反、`Blind-XY-Unfold` 自体も実際に大きく動く非ストローマン動作を確認し、提案法がそれを上回る明確な大域展開を肉眼確認。 |
| **12/22–12/23（Day 5–6）** | **★Phase 2：パイロット検証・強化 Go/No-Go ゲート＆esa 中間報告** | 代表 4 データ（`DBLP-TVCG`, `Marseilles '13`, `DBLP-TPAMI '13–'20`, `Vispubdata`）で $\tau \in \{0.00, 0.06, 0.15, 0.25, 0.40, \infty\}$ 連続パレート、`Blind-XY-Unfold` 比較、およびコンポーネントアブレーションを実行。2D 上面展開＋2.5D 層圧縮＋Z スライス比較画像を生成し、**強化 Go/No-Go ゲート（§5.2）** を判定して esa 中間報告投稿。 | **§5.2 の定量・肉眼ゲート全件 PASS**（未達項目は同日中に重み・コミュニティ粒度・剛性スケジュールを再調整）。 |
| **12/24–12/26（Day 7–9）** | **Phase 3A：決定版 8 データセット多シード本計測＆esa 最終報告** | ブランチ `feat/visnotes-global-xy-z-unfolding` のクリーンコミット（`git_dirty=false`）・単一スレッド BLAS で、公開 6 件（5 seed）＋大規模 2 件（3 seed）の全手法比較・連続パレート・アブレーション・`Qu2022-Style-Reg` 対照を実行・全件独立監査。全体ビジュアル比較画像付きで esa 決定版報告投稿。 | 全実行 `verified=true`・同層違反 0・3 重フェアネス違反 0・KKT $<10^{-10}$・SHA-256 記録完了。 |
| **12/27–12/28（Day 10–11）** | **Phase 3B：論文用ベクタ図表自動生成** | `pacificvis2027-visnotes-dan/scripts/` に再現可能スクリプトを整備し、`figs/teaser-co-unfolding.pdf`・`figs/method-pressure-unfolding.pdf`・`figs/pareto-and-ablation.pdf`・`figs/highlayer-unfolding-and-viewer.pdf`・`tables/benchmark-counfold-summary.tex` を自動生成（手編集ゼロ、固定ステップ WYSIWYG＋層別多色統一、`data/provenance.json` 同期）。 | 全図ベクタ/高解像度・意味的命名・`data/provenance.json` 完全同期・目視可読性合格。 |
| **12/29–01/01（Day 12–15）** | **Phase 4A：`document.tex` 全面改訂（6.0 ページ厳守）** | 承認済み `OUTLINE.md` に沿い `document.tex` を 1 行 1 文ルールで全面執筆。随時 `make check`（`make lint`＋Docker `texlive/texlive:latest` 厳格ビルド）を通過させ、6.0 ページ以内を厳守。 | `make check` エラー 0・警告 0・6.0 ページ厳守。 |
| **01/02–01/03（Day 16–17）** | **Phase 4B：模擬査読・全数値突合・最終投稿** | `paper-critical-review` スキルによる厳格模擬査読、本文・表・図と `data/provenance.json` の全数値突合、匿名化監査、PDF フォント・`alt={...}` 確認、最終 `make check` ＆ PCS 投稿完了。 | 全査読ブロッカー解消・01/03 夜に余裕投稿完了。 |
| **01/04（Day 18）** | **予備日（締切 23:59 AoE）** | 最終確認・緊急修正用バッファ。 | 締切厳守完了。 |

### 5.2 2026-12-23 強化 Go/No-Go ゲート（視覚的インパクト＆定量飛躍の明確基準）
前版の「1〜3 層減っただけ・見た目ほぼ不変」を二度と繰り返さないため、12/23 ゲートに **肉眼で明確に差が分かる定量的・視覚的ハードル** を設定する：

1. **ゲート 1 — 大幅な層数圧縮＆可視性飛躍（3 重フェアネス厳守下）**：
   - `Marseilles '13`（$K_0=34, W_0=83.9\%$、単一円周コード連結成分）：キャンバス固定・可読性下限・同一 $\delta_{\mathrm{vis}}$ の下で、Free モード（$\tau=\infty$）で **目標 $K \le 18$（$-47\%$ 以上圧縮）**・$\mathrm{MVAR}$ および $\mathrm{CVR}_{80}$ が **`+12 pt` 以上大幅向上**、厳密面積保存 Bounded モード（$\tau=0.25$）でも明確な多層圧縮を達成すること。
   - `DBLP-TVCG '15–'17`（$K_0=10, W_0=65.2\%$）：**目標 $K \le 7$（$-30\%$ 以上圧縮）**、$\mathrm{MVAR}$・$\mathrm{CVR}_{80}$・$P(z)$ の顕著な同時改善を達成すること。
   - 大規模高密データ（`Vispubdata` $K_0=38$, `DBLP-TPAMI '13–'20` $K_0=46$）：面積充填下界 $K_{\mathrm{pack}}$ と突き合わせたうえで、**有意な多層圧縮（目標 $-15\%\sim -35\%$）** と貫通 $P(z)$・柱長 $B_{\mathrm{phys}}$・Z-Slice 可視率 $\mathrm{MVAR}_{w=5}$ の大幅改善を達成すること。
   - かつ、**同一カーネル・同一 $\tau$ で実際に展開動作する非ストローマン統制対照 `Blind-XY-Unfold` を層数 $K$・可視性・貫通の主要指標で明確に上回る** こと。
2. **ゲート 2 — 肉眼での「一発でほどけて読みやすい」視覚合格（最優先）**：
   - 2D 上面展開図および 2.5D 固定ステップ比較図を人間の目で直視し、**「ポリゴンが空き領域へ明確に展開され、密集タワーが大幅に低く見通しが良くなり、かつポリゴンが潰れず綺麗に読める」** と即答できる水準に達していること。
3. **ゲート 3 — 3 レジームの誠実な切り分け＆計算時間の現実性**：
   - 面積充填下界 $K_{\mathrm{pack}}$ や共有結合剛性 $\omega_{\mathrm{sh}}$ により圧縮幅が物理的に制限されるデータ（`DBLP-THMS+`, `DBLP-TVCG '13–'20 Primal` 等）では、無理に形状を壊さず **3 レジーム地図** へ誠実に分類すること。また大規模 1 run が実測 5 分以内を目安に収まること。

### 5.3 想定査読リスクと事前対策
- **リスク 1（「画面を広げただけ・ポリゴンを縮めただけのズルでは？」）**
  - **対策**：**3 重フェアネス不変条件**（固定キャンバススパン比 $\le 1.10$・Bounded 厳密面積保存／Free 中央値面積比 $\ge 0.75$ ＆等価半径下限・データセット固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$）をハード制約＆独立監査項目として全実行で厳守し、全面積和比・中央値面積比・面積充填下界 $K_{\mathrm{pack}}$ を結果表へ全件開示する。
- **リスク 2（「XY を大きく動かすとメンタルマップが壊れるのでは？」）**
  - **対策**：$\tau = 0$（完全保存）→ $\tau = 0.06$ → $0.15$ → $0.25$ → $0.40$ → $\tau = \infty$（自由展開）の **単一モデル連続パレート曲線**（$k$-NN 保存率・$\mathrm{RMS}_{\mathrm{disp}}$ 併記）と変位フロー可視化を提供し、元座標忠実性重視（Bounded）と最適 2.5D 可読性重視（Free）の利用指針を明示する。
- **リスク 3（「統制対照 `Blind-XY-Unfold` が手加減されたストローマンでは？」）**
  - **対策**：前版の `polygon_kernel.cpp` ハードコード壁による麻痺を根絶し、`Blind-XY-Unfold` にも **提案法と全く同じ新規疎 C++17 カーネル・同じパラメータ化ソフト障壁・同じ Elastic-to-Rigid スケジュール** を適用し、実変位 `max_disp` / `rms_disp` を結果表へ明示することで公平な因果比較を担保する。加えて `Qu2022-Style-Reg` 対照により XY–Z パラドックスも直接実証する。
- **リスク 4（「ポリゴンの形が歪んで読めなくなるのでは？」）**
  - **対策**：品質適応 ARAP＋**Elastic-to-Rigid 2 段階剛性回復** により、最終出力で全ポリゴン自己交差 0・向き反転 0・平均正多角形乖離率非悪化（歪み面は改善）を独立監査・報告する。
- **リスク 5（「多色化すると混色して見づらくなるのでは？」）**
  - **対策**：ランダム色割り当てではなく **層高 $h_k$ と 1 対 1 連動する連続ソフト多色（`layer_multi`）＋高コントラスト濃色輪郭** を採用し、同一層内の色相衝突を防ぎつつ層序知覚を強化する（WebGL ビューアでは単色ブルー切替も提供）。

---

## 結論と今後の展望

本改訂第 3 版（`/boost` 計画、2026-12-17）は、直前実験 `visnotes_z_driven_xy_02` に対する「ポリゴンがほとんど動いていないように見える」という指摘を受け、実データ（`marseille_fixed.json` の単一連結円周コード構造）、実コード（`polygon_kernel.cpp` のハードコード `100000` 障壁・`[0.85, 1.15]` 壁・$O(|E|^2)$ 走査）、および面積充填の鳩の巣下界を直接監査して 8 つの構造的ブレーキを根本特定したうえで、研究の中核を **「3 重フェアネス保証と面積充填下界診断に基づく層圧駆動・大域 XY–Z 連成展開（Layer-Pressure-Driven Global XY–Z Co-Unfolding）」** へ全面刷新したものである。とくに、固定キャンバス・面積保存／可読性下限・固定ステップ WYSIWYG の公平性のもとで、**共有コミュニティ展開と過長コード同時コンパクト化を行う `Cluster Detangler` v2** と、**動的疎ペア・`frozen_mask`・対称性破れ空き領域ポテンシャル・4 方位斜投影分離・品質適応 ARAP を備えた新規 C++17 カーネルによる Elastic-to-Rigid 連続展開** を Z 側の Canopy-Free Layering・Adaptive Z-Spacing と連成させることで、$\tau=0$ から Bounded 中展開、さらには $\tau=\infty$（自由 2.5D 同時再配置）までを 1 つの数理モデルで連続制御しつつ、視覚的にも定量的にも一目で伝わるブレークスルーを狙う。

今後は、直ちに専用ブランチ `feat/visnotes-global-xy-z-unfolding` を作成し、**Day 1–2（12/18–19）に Phase 1A（新規疎 C++17 カーネル `native/co_unfold_kernel.cpp`＋`Cluster Detangler` v2＋3 重フェアネス監査＋勾配・速度単体テスト）**、**Day 3–4（12/20–21）に Phase 1B（Elastic-to-Rigid 協調ループ＋非ストローマン `Blind-XY-Unfold` 統合＋目視スモーク）** を完遂する。続く **Day 5–6（12/22–23）の強化 Go/No-Go ゲート** で大幅な層数圧縮と肉眼での明瞭な可読性向上を確認して esa 中間報告を行い、12/24–28 の `git_dirty=false` 決定版 8 データセット本計測・論文ベクタ図表自動生成、12/29–01/03 の `document.tex` 全面執筆・模擬査読・Docker 厳格ビルドを経て、2027-01-04 締切に余裕を持って採択水準の VisNotes 論文を投稿する。
