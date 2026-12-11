# 研究計画 `free_xy_coopt_plan_20261208`：XY固定制約を外した 2.5D-Aware XY–Z 共最適化の研究計画

## 位置づけと基準時点

- **計画 ID**: `free_xy_coopt_plan_20261208`
- **基準時点**: 2026-12-08 時点 `main`（コミット `bb8b4aa` / PR #15 統合後）
- **背景・関連資料**: [esa #9193](https://vdslab.esa.io/posts/9193) §2.4・`research_plan_revision.md`（XY 固定制約下での PacificVis 2027 VisNotes 計画）、および [esa #9406](https://vdslab.esa.io/posts/9406)（`visnotes_xy_constraint_study_01`）の制約スペクトラム検証結果を踏まえ、**XY 固定制約を外した場合の本格研究計画**として整理する。

---

## 1. `#9193` との整合と先行課題 4 点

### (a) 固定 XY 上の $\omega(C_{\ge 1}^{\text{raw}})$ を不変下界とみなす誤認の是正

- 固定 XY 制約下における重なりグラフ $C_{\ge 1}^{\text{raw}}$ のクリーク数 $\omega(C_{\ge 1}^{\text{raw}})$ をグラフ固有の不変下界とみなすことは誤りである。実際、`marseille_fixed` の `L3_free_25d` では既に $K = 8 < 9 = \omega(C_{\ge 1}^{\text{raw}})$ を達成しており、XY 自由化によって理論上の最小層数そのものを下げられることが確認されている。
- 今後の評価では、以下の 3 指標＋構造診断を明確に分離して記録する。
  1. 入力（固定）XY 上の重なりクリーク数 $\omega(C_{\ge 1}^{\text{raw}})$
  2. XY–Z 共最適化後の重なりクリーク数 $\omega(C_{\ge 1}^{\text{after}})$
  3. XY 配置に依存しない凸多角形位相下界 $\omega(C_{\ge 3}^{\text{topo}})$ ＋ Oliver (2024 / 2025) の禁止部分構造（3 頂点共有超辺の強制共面・位相的障害）

### (b) 現行 `experiments/visnotes_xy_constraint_study_01/coopt_25d_prototype.py` の悪化 4 要因

現行プロトタイプ（`experiments/visnotes_xy_constraint_study_01/coopt_25d_prototype.py`）で発生している品質悪化の要因は以下の 4 点に整理される。

1. **終盤 `polish` の重み逆転**: 最適化の後半 20% において `w_shape` を 1.8 倍に引き上げ、`w_same` を 0.45 倍へ引き下げるスケジューリングにより、終盤で同層分離が崩れ重なりが再発する。
2. **`target_radii` 剛体円テンプレートによる膨張**: 各ポリゴンを剛体円テンプレート半径 `target_radii` へ押し広げる設計が過剰膨張を招き、`0-shared`（共有頂点 0 の非所属重なり）と `FI`（False Intersection：斜投影上の偽交差）を増大させている。
3. **事後 `FI` 抑制と `max_pairs=3000` 打切り**: `FI` 抑制を事後的に扱い、さらにペア評価を `max_pairs=3000` で打ち切っているため、大規模・高密度事例で未評価ペアの交差が放置される。
4. **Z ステップのウォームスタート欠如と L2 の `cycle 0` 採用禁止条件**: XY 更新後の Z 再最適化で前回解からのウォームスタートを行っておらず、さらに L2 において `(cycle >= 1 or cfg_eff.free_init)` の採用条件により `cycle 0` の改善解が排除されている。

### (c) `xy_span` 連動の斜投影 Z ステップによる評価交絡

- 現行の `run_constraint_spectrum.py` 等は、`xy_span` による正規化と `z_step_proj = cos(35°) * 0.01` を用いている。このため、`L05_packed` や `L3` のように最適化過程で XY スパンが伸縮する条件では、スパン変動に連動して物理的な層間隔が変化し、`4-Dir FP`（4 方位斜投影の偽交差）比較が歪む評価交絡が生じる。
- 今後は、本質スケール（中央辺長 $l_{\mathrm{med}}$ やコア密度基準）に基づく $\Delta z$ 正規化を分離定義し、XY スパン伸縮と物理的層間隔を独立に評価できるようにする。

### (d) 現行 `main` のテスト・数値突合の整備待ち

- `.venv` 環境（NumPy 2.4.6 / SciPy 1.17.1）において、`tests/test_xy_constraint_redesign.py` L255 の `.ptp()` 呼び出し（NumPy 2.0 での `ndarray.ptp()` 廃止）および `tests/test_viewer_visnotes_offline.py` L51（`viewer_visnotes.js` L323 の `ONE_HOP_PAD = 0.02` 変更に伴う不一致）が失敗しており、`run_audit.py` も `NO_GO` 判定となっている。
- また、`#9406`（`esa_report.md`）掲載の表と `spectrum_summary.{json,csv,md}` との間に存在する数値乖離については、`spectrum_summary.{json,csv,md}` を正値として突合・確定する。

---

## 2. 学術的ポジショニングと投稿トラック

### 学術的ポジショニング

- **中心コンセプト**: 「2D 平面の位相的ボトルネックを要素損失 0 で 2.5D 並列空間へ突破する XY–Z 共設計（**2.5D-Aware XY–Z Co-Optimization**）」
- **既存研究との明確な差別化**:
  1. **2D 簡略化手法との差別化**（Qu 2022, Oliver 2024/2025）: 2D 平面内の不可避な重なりをハイパーエッジの統合・削除によって解消する簡略化アプローチに対し、本研究は**ハイパーエッジおよび所属関係を 100% 保持（要素損失 0）**したまま 2.5D 並列平面へ展開する。
  2. **自由 3D 凸多角形描画との差別化**（Evans 2019）: 3 頂点以上を共有する凸多角形同士に 3D 空間での同一平面（coplanar）を強制する Evans (2019) の位相的障害を、平行な 2.5D 平面への層別化によって回避する。
  3. **Sequential 2D-then-Z 手法との差別化**: 先に 2D 座標を確定してから Z 層を割り当てる逐次方式では、公開 2D 座標である `dblp_tpami_2020` においてすら `0-shared` が 94.0% 残り、必要層数 $K = 46$ が残存する。XY と Z の共最適化により、この逐次分離の限界を打破する。
- **核心メカニズム**:
  - **Selective Overlap Delegation**: 共有頂点のない非所属重なり（`0-shared`）は XY 平面上で積極的に排除し、共有頂点に起因する重なりは無理に 2D で引き離さず Z 層分割へ委譲する。
  - **Mode A/B の連続統一**: 入力 XY へのアンカー強度 $\mu \in [0, \infty)$ により、自由配置（Mode A: $\mu = 0$ 側）からメンタルマップ保持（Mode B: $\mu \to \infty$ 側）までを単一の数理モデルとして連続的に統一する。

### 投稿トラック

| トラック | 条件 | 内容と位置づけ |
| --- | --- | --- |
| **トラック A（二段階展開・推奨）** | 12/14 ゲート通過 | Stage 1（1/4 締切の PacificVis 2027 VisNotes 6p）を XY 固定で投稿し、本計画を Stage 2（EuroVis 2027 Short / IEEE VIS 2027 フル論文・TVCG）として本格実施する。 |
| **トラック B（即ピボット）** | 12/14 ゲート No-Go 時 | VisNotes の強行投稿を見送り、本計画（Free-XY 共最適化）へ全面移行する。 |

---

## 3. 段階的研究計画（Phase 0 〜 Phase 5）

### Phase 0：測定基盤・テスト・評価スケール是正

- 新規実験ブランチを作成して作業を分離する。
- `tests/test_xy_constraint_redesign.py` L255（`np.ptp(...)` 化）、`tests/test_viewer_visnotes_offline.py` L51（`viewer_visnotes.js` L323 の `ONE_HOP_PAD = 0.02` と整合）、および `run_audit.py` を修正し、`.venv`（NumPy 2.4.6 / SciPy 1.17.1）上で全 170 テストの PASS を回復する。
- `bb8b4aa` 統合時の不要混入物を清掃する。
- `xy_span` 依存指標とは独立した、本質スケール（$l_{\mathrm{med}}$ やコア密度基準）に基づく $\Delta z$ 正規化分離指標を併設する。
- `#9406` 表との乖離箇所について `spectrum_summary.{json,csv,md}` を正値として確定する。
- `masuta.csv` のデータ公開可否を確定する。

### Phase 1：数理定式化再設計

共最適化の目的関数を、スケール不変性と事前予防性を備えた以下の項群へ再設計する。

1. **スケール不変な形状項 $\mathcal{E}_{\mathrm{shape}}$**:
   - `polygon_kernel.cpp` の `PR + PA + convexity` を継承しつつ、スケール依存を排除する。
   - 終盤の `polish`（重み逆転）および剛体円テンプレート（`target_radii`）を廃止する。
2. **`PlacementContext` 型多方向 log-sum-exp 分離項 $\mathcal{E}_{\mathrm{sep}}$**:
   - `0-shared` ペアおよび同層ポリゴンペアに対して多方向 log-sum-exp による滑らかな分離力を課す。
   - 異層の共有頂点ペアについては XY 分離を解放し、重心引力によってコンパクトな近接配置を保つ。
3. **侵入前マージン障壁 $\mathcal{E}_{\mathrm{FI+P}}$**:
   - 事後的な交差抑制ではなく、侵入前の安全マージン障壁として斜投影偽交差（`FI`）と垂直柱貫通（`P`）を直接組み込む。
   - 現行の `max_pairs=3000` 打切りを撤廃し、空間索引を用いて全有効候補ペアを漏れなく評価する。
4. **4 方位アフィン射影項 $\mathcal{E}_{\mathrm{proj,4dir}}$**:
   - 4 方位斜投影評価をアフィン射影として微分可能な形で定式化し、単一視点への過適合を防ぐ。
5. **スパン暴走抑止項 $\mathcal{E}_{\mathrm{scale}}$**:
   - XY 配置の無制限な発散・膨張を防ぎ、可読なアスペクト比と密度を維持する。
6. **XY 非依存凸多角形位相下界診断モジュール**:
   - $\omega(C_{\ge 1}^{\text{raw}})$・$\omega(C_{\ge 1}^{\text{after}})$・$\omega(C_{\ge 3}^{\text{topo}})$ および Oliver 2024/2025 禁止部分構造を自動診断するモジュールを整備する。

### Phase 2：マルチレベル初期化 × C++17 共最適化エンジン

- **マルチレベル初期化**:
  - ハイパーグラフの骨格縮約 → 粗配置での `0-shared` 事前分離 → 逆展開というマルチレベル初期化を構築する。
  - `L1` 配置および入力 XY 配置からのウォームスタートを併用し、局所解陥没と構造崩壊を防ぐ。
- **C++17 ネイティブエンジン**:
  - `polygon_kernel.cpp` の解析勾配、`compact_search.cpp` の層探索、および BVH / 空間ハッシュによる高速近傍探索を C++17 ネイティブで統合する。
- **Z ウォームスタートと単調受理**:
  - XY 更新後の Z 再最適化に前回解からのウォームスタートを導入し、`cycle 0` を含む全サイクルで単調受理（悪化を許さない採択基準）を徹底する。
- **性能・品質ターゲット**:
  - `dblp_tpami_2020` における総実行時間 $\le 10\text{s}$
  - `STRtree` 検証での不変条件違反 `0`
  - ポリゴン自己交差 `0`

### Phase 3：ベンチマーク・ベースライン・アブレーション

- **評価データセット**:
  - 公開 5 種: `dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `dblp_thms_2023`, `dblp_tpami_2020`
  - 高密度 2 種: `marseille_fixed`, `cleaned_masuta_separated`
  - 臓器 3 種: 小〜中規模厳密 MILP 解とのギャップ比較用
  - 合成スケーリングデータセット: 頂点数・ハイパーエッジ数・密度の増大に対する計算時間と品質のスケーリング評価用
- **比較対象ベースライン**:
  - **B1**: `sfdp` + greedy 層割り当て
  - **B2-Scratch**: `solve_polygon_layout.py` → C1（Z 最適化）
  - **B2-Published**: `raw_baseline`（公開 2D 座標）→ C1（Z 最適化）
  - **B3**: 制約スペクトラム各水準（`L0` / `L0.5` / `L1`）→ C1（Z 最適化）
- **アブレーション実験**:
  - 各提案要素（$\mathcal{E}_{\mathrm{sep}}$、侵入前 $\mathcal{E}_{\mathrm{FI+P}}$、$\mathcal{E}_{\mathrm{proj,4dir}}$、マルチレベル初期化、Z ウォームスタート＋単調受理）の寄与を切り分ける 5 種のアブレーションを実施する。

### Phase 4：読者評価・ビューア統合

- **被験者実験（`experiments/visnotes_revision_01/study/` の拡張）**:
  - 4×4 ウィリアムズ・ラテン方格デザインを用い、**2D Polygon / Sequential 2D-then-Z / Fixed-XY 2.5D / Joint Free-XY 2.5D** の 4 条件で比較評価を行う。
- **ビューア統合（`viewer_visnotes.html`, `viewer_visnotes.js`）**:
  - Mode A（自由 XY 共最適化）と Mode B（XY 保持型 2.5D）をシームレスに切り替え・比較できるインタラクティブ機能を `viewer_visnotes.{html,js}` へ統合する。

### Phase 5：論文執筆・再現性・esa 報告

- **仮題**: *Co-Designing Space and Layers: Resolving Planar Overlap Bottlenecks in Polygon Hypergraphs via 2.5D XY–Z Co-Optimization*
- **採択ゲート（完了条件）**:
  1. Sequential 2D-then-Z ベースラインに対する、全公開ベンチマークでの**パレート優越**
  2. `STRtree` 違反 `0`・自己交差 `0` の完全達成
  3. `dblp_tpami_2020`（`TPAMI-20`）の計算時間 $\le 10\text{s}$ 達成
  4. ユーザースタディにおける統計的有意差の検証
  5. 出力・入力・スクリプトの SHA-256 ハッシュ固定による再現性担保と、esa への実験・実装報告の完了

---

## 結論と今後の展望

本計画 `free_xy_coopt_plan_20261208` は、`#9193` §2.4 および `#9406`（`visnotes_xy_constraint_study_01`）で明らかになった固定 XY 下界の誤認、現行プロトタイプ `coopt_25d_prototype.py` の悪化 4 要因、`xy_span` 連動評価交絡、ならびに現行 `main`（`bb8b4aa`）のテスト・数値突合課題を体系的に解消し、2.5D-Aware XY–Z 共最適化を学術論文水準へ引き上げるロードマップである。

投稿トラックとしては 12/14 ゲートを通過して Stage 1（PacificVis 2027 VisNotes）を XY 固定で投稿した後に本計画を Stage 2（EuroVis 2027 Short / IEEE VIS 2027 フル論文・TVCG）として展開する二段階展開（トラック A）を基本とし、12/14 No-Go 時には本計画へ即座に全面移行（トラック B）できるよう準備を整える。

まずは **Phase 0 の基盤修復（`test_xy_constraint_redesign.py` L255・`test_viewer_visnotes_offline.py` L51・`run_audit.py` の修正による `.venv` 全 170 テスト PASS 回復、および `spectrum_summary` 正値確定）と、Sequential 比較および $\Delta z$ 正規化分離指標の事前検証** から着手し、Phase 1 以降の数理再設計・C++17 エンジン実装を破綻なく推進する。
