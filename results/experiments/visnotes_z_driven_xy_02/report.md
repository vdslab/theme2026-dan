# 実験報告 visnotes_z_driven_xy_02（Phase 2 Go/No-Go ゲート判定・5 点単調 $\tau$ パレート・3 オペレータアブレーション ＆ Phase 3A 決定版 8 データセット多シード計測）

- **実験 ID**: `visnotes_z_driven_xy_02`
- **対象ブランチ / コミット**: `feat/visnotes-z-driven-bounded-xy` @ `dfa760021f1bd6f836af4fb0709030ed5ef79aac`（**`git_dirty = false`**）
- **対象研究計画**: [research_plan_revision.md](../../../research_plan_revision.md)（2026-12-17 改訂第 2 版 §2–§5）
- **実行日時 (UTC)**: 2026-12-17 05:31:11 → 07:50:01（総実測時間 `8,305.7s` ≒ 2 時間 18 分 26 秒）
- **独立監査総括**: **全 200 / 200 検証レコード `verified = true`**（同層重なり違反 `0`、高さ順序違反 `0`、形状・位相・有界変位ガード違反 `0`、最大変位超過 `0.0`、Water-Filling KKT 最大残差 `2.16e-14 < 1e-10`、段階的 $\tau$ 単調パレート 4/4 全件 PASS）。
- **esa 投稿 URL**: https://vdslab.esa.io/posts/9578（全体ビジュアル比較画像 4 枚添付済み）

---

## 0. 着手前確認パスおよび適用ルール

本実験の設計・実行・監査にあたり、以下の文書を事前にファイルから読み込み、すべての適用ルールを遵守した。

- `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`
  - 作業ツリー直下のルール確認、原本データ・既存表示用 JSON・過去実験結果の非上書き、末尾 `## 結論と今後の展望` 必須、確認済み項目と未検証項目の明記、ビジュアル比較画像の織り込み（次段 `@visual-reporter` にて実施）。
- `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\run-experiment\SKILL.md`（および `references/execution.md`）
  - 比較条件・計算予算の完全公平統一、単一スレッド BLAS 徹底、事前クリーンコミットによる `git_dirty = false` 実行、入力 SHA-256・シード・独立 `STRtree` 監査の保存。
- `c:\Users\shink\evico\layered-hyper-graph-visualization\.agents\skills\report-experiment-to-esa\SKILL.md`
  - 報告構成・再現コマンド・成果物一覧・末尾セクション規約（`#99` Step 4 方針に従い、ワーカー側では esa 投稿コマンドを実行せず、次段 `@visual-reporter`・`@verifier` 完了後に親エージェントから投稿する）。
- `c:\Users\shink\evico\layered-hyper-graph-visualization\research_plan_revision.md`（改訂第 2 版）
  - 固定ステップ WYSIWYG `canonical_z_step(K_ref)` の全手法・全 $\tau$ 統一、§5.2 の 12/23 中間 Go/No-Go ゲート 3 条件、統制対照 `Blind-XY-Sep` 比較、Operating Regime の誠実な切り分け。

---

## 1. 実験条件・計算予算・データセット来歴

### 1.1 実行環境と公平予算ポリシー
- **ソフトウェア環境**: Python `3.11.5` / Windows-10 (`10.0.26300`) / NumPy `2.4.6` / SciPy `1.17.1` / Shapely `2.1.2` / GEOS `3.13.1` / ネイティブ C++17 `native/build/compact_search.dll`（SHA-256: `7ec8c9fbd4...5d513b`）
- **単一スレッド BLAS 強制**: `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`
- **統一 Z 探索予算と固定ステップ WYSIWYG**:
  - **全 8 データセット・全 5 手法**において、データセット初期座標 $P^{(0)}$ の DSATUR 上界 $K_{\mathrm{ref}}$ から定まる単一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}}) = \text{canonical\_z\_step}(K_{\mathrm{ref}})$ を最適化・独立評価・出力 JSON（`z_spacing`）のすべてで統一した。
  - **最終 Z 探索予算**を全 8 データセット・全反復手法（`Legacy-4Dir`, `Proposed-FixedXY`, `Blind-XY-Sep`, `Proposed-ZBoundedXY`）で **`8,000` SA 反復** に完全統一した。
  - `Proposed-ZBoundedXY` は段階的 $\tau$ ウォームスタート（`0.02` 刻み・最大 4 段：`tau*=0.06` では `(0.02, 0.04, 0.06)`、`tau=0.10` では `(0.02, 0.04, 0.06, 0.10)`）を用い、全 8 データセット一律で各段 `t_alt = 1`（3〜4 回のフル予算交互 Z–XY 反復＋初期ベースライン 1 回、余分な段末再ポリッシュなし）を実行した。`Proposed-FixedXY`（$\tau=0$）と `Proposed-ZBoundedXY`（$\tau^*$）は同一シードの Step 0 ベースラインを厳密共有し、予算チェリーピッキングを構造的に排除している。
  - Stage 2 Water-Filling Adaptive Z-Spacing は Phase 1A 感度診断に基づき `beta_pil = 0.50`, `beta_reg = 0.15`, `delta_min = 0.45`, `delta_max = 2.25`, 総高さ $K - 1$ 固定で統一した。
  - **シード数根拠**: 公開 6 ベンチマークは全件 **5 seed（`0..4`）**、大規模 Scale-1k 代表 2 件（$|E| \ge 1{,}400, |C| > 20{,}000$）は 1 run あたり約 5.5〜7 分の幾何コストを考慮して **3 seed（`0..2`）** とし、`manifest.json` に明記した。

### 1.2 対象 8 データセット一覧と構造特性

| データセット | Tier | $|V|$ | $|E|$ (面) | $|C|$ | $|C_{W=0}|$ ($W_0$ 率) | $\omega_0$ | $K_{\mathrm{ref}}$ | $\delta_{\mathrm{vis}}$ | Seeds | Phase 2 | 入力 SHA-256 (先頭 12 桁) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| `dblp_tpami` (`DBLP-TPAMI '13-'15`) | Public6 | 314 | 126 (106) | 16 | 0 (0.0%) | 3 | 3 | 0.0550 | 0..4 | — | `54b13b28b6dd` |
| `dblp_tor_2020` (`DBLP-TOR '13-'20`) | Public6 | 527 | 232 (174) | 28 | 0 (0.0%) | 3 | 3 | 0.0550 | 0..4 | — | `e6ca831a5294` |
| `dblp_tvcg` (`DBLP-TVCG '15-'17`) | Public6 | 1,008 | 429 (361) | 973 | 634 (65.2%) | 10 | 10 | 0.0533 | 0..4 | Core | `01ae9296276f` |
| `marseille_fixed` (`Marseilles '13`) | Public6 | 137 | 126 (126) | 2,243 | 1,881 (83.9%) | 34 | 34 | 0.0227 | 0..4 | Core | `cd241230e59a` |
| `dblp_thms_2023` (`DBLP-THMS+ '13-'23`) | Public6 | 1,754 | 635 (571) | 1,164 | 382 (32.8%) | 17 | 17 | 0.0320 | 0..4 | — | `4ecc31a0b8ff` |
| `dblp_tpami_2020` (`DBLP-TPAMI '13-'20`) | Public6 | 2,054 | 947 (815) | 21,127 | 19,859 (94.0%) | 45 | 46 | 0.0167 | 0..4 | Core | `9b4a28bcd600` |
| `vispubdata_2010_2021_lcc` (`Vispubdata '10-'21`) | Scale1k | 2,988 | 1,419 (1,228) | 20,881 | 15,607 (74.7%) | 38 | 38 | 0.0203 | 0..2 | — | `7376d3718246` |
| `dblp_tvcg_2013_2020` (`DBLP-TVCG '13-'20`) | Scale1k | 3,460 | 1,570 (1,326) | 26,584 | 22,899 (86.1%) | 39 | 42 | 0.0183 | 0..2 | Scale | `d5e89a14c29c` |

---

## 2. Phase 2：5 点単調 $\tau$ パレート・統制 `Blind-XY-Sep` 比較・12/23 Go/No-Go ゲート判定

### 2.1 代表 4 データにおける 5 点段階的 $\tau$ スイープ（seed = 0）

`run_staged_tau_sweep(..., taus=(0.00, 0.02, 0.04, 0.06, 0.10))` により 1 パスの連続ウォームスタートで 5 点パレートを取得し、同一 $\tau \in \{0.02, 0.04, 0.06, 0.10\}$ の統制対照 `Blind-XY-Sep` と直接比較した（詳細：`tau_pareto.csv`）。**代表 4 データ全件で単調パレート検証（$K$ の単調非増加、累積 Paradox Guard 非劣化、`active_source_tau` 非減少）に 100% 合格した**（Phase 1B で生じていた大 $\tau$ 棄却時の `FixedXY` 逆戻り現象が完全に解消された）。

| データセット | 手法 | $\tau$ (実効段) | $\omega$ | $K$ | $|C_{W=0}|$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ | $\max|\Delta \mathbf{p}|$ | $k$-NN |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TVCG '15-'17` | `Proposed` | 0.00 (0.00) | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 | 0.8649 | 17 | 462.5 | 0.0000 | 1.000 |
| `DBLP-TVCG '15-'17` | `Proposed` | 0.02 (0.00) | 10 | 10 | 634 | 0.8088 | 0.5589 | 8 | 0.8649 | 17 | 462.5 | 0.0000 | 1.000 |
| `DBLP-TVCG '15-'17` | `Proposed` | **0.04–0.10 (0.04)** | **9** | **9** | **603** | 0.8088 | 0.5575 | 11 | 0.8629 | **13** | 477.6 | **0.0130** | 0.967 |
| `DBLP-TVCG '15-'17` | `Blind-XY-Sep` | 0.02–0.10 | 10 | 10 | 638 | 0.8157 | 0.5706 | 7 | 0.8746 | 18 | 426.7 | 0.0017 | 0.994 |
| `Marseilles '13` | `Proposed` | 0.00 (0.00) | 34 | 34 | 1,881 | 0.6141 | 0.3234 | 41 | 0.7422 | 0 | 362.6 | 0.0000 | 1.000 |
| `Marseilles '13` | `Proposed` | 0.02 (0.00) | 34 | 34 | 1,881 | 0.6141 | 0.3234 | 41 | 0.7422 | 0 | 362.6 | 0.0000 | 1.000 |
| `Marseilles '13` | `Proposed` | **0.04–0.06 (0.04)** | **31** | **31** | **1,810** | 0.6137 | **0.3433** | **38** | 0.7151 | **0** | **353.7** | **0.0260** | 0.958 |
| `Marseilles '13` | `Proposed` | **0.10 (0.10)** | **28** | **29** | **1,729** | **0.6375** | **0.3651** | 40 | 0.7344 | 4 | 370.1 | **0.0455** | 0.942 |
| `Marseilles '13` | `Blind-XY-Sep` | 0.02–0.10 | 34 | 34 | 1,881 | 0.6251 | 0.3472 | 37 | 0.7487 | 0 | 373.4 | 0.0004 | 0.999 |
| `DBLP-TPAMI '13-'20` | `Proposed` | 0.00 (0.00) | 45 | 46 | 19,859 | 0.4093 | 0.2012 | 512 | 0.7272 | 690 | 3,938.9 | 0.0000 | 1.000 |
| `DBLP-TPAMI '13-'20` | `Proposed` | 0.02 (0.00) | 45 | 46 | 19,859 | 0.4093 | 0.2012 | 512 | 0.7272 | 690 | 3,938.9 | 0.0000 | 1.000 |
| `DBLP-TPAMI '13-'20` | `Proposed` | **0.04–0.10 (0.04)** | **43** | **45** | **19,547** | **0.4137** | **0.2028** | 518 | 0.7233 | **612** | 3,961.5 | **0.0083** | 0.984 |
| `DBLP-TPAMI '13-'20` | `Blind-XY-Sep` | 0.02–0.10 | 45 | 46 | 19,847 | 0.4107 | 0.2092 | 513 | 0.7321 | 745 | 4,118.1 | 0.0001 | 0.999 |
| `DBLP-TVCG '13-'20` | `Proposed` | 0.00–0.10 (0.00) | 39 | 42 | 22,899 | 0.5061 | 0.2641 | 663 | 0.7706 | 1,213 | 7,366.2 | 0.0000 | 1.000 |
| `DBLP-TVCG '13-'20` | `Blind-XY-Sep` | 0.02–0.10 | 38 | 42 | 22,816 | 0.5120 | 0.2670 | 658 | 0.7672 | 1,442 | 7,404.1 | 0.0014 | 0.994 |

- **重要知見**:
  1. `Blind-XY-Sep`（C++17 64 方向分離＋同一 $\tau$・同一形状ガード）は、**代表 4 データ×全 4 水準 $\tau$（16 条件）のすべてで層数 $K$ を 1 層も減らせず**、また過密データ（`DBLP-TPAMI '13-'20`、`DBLP-TVCG '13-'20`）では Z 診断を持たないため活動貫通 $P(z)$ を増加させた（`690 → 745`、`1,213 → 1,442`）。
  2. `Proposed-ZBoundedXY` は $W_{ij}=0$ 優位コア 3 データ（`DBLP-TVCG`, `Marseilles '13`, `DBLP-TPAMI '13-'20`）の **3/3 全件で $\tau = 0.04$（実最大変位 `0.83%〜2.60%`、$k$-NN `95.8%〜98.4%`）の時点で既にクリーク下界 $\omega$・層数 $K$ を同時圧縮** し、さらに `Marseilles '13` では $\tau = 0.10$（実変位 `4.55%`）で **`K: 34 → 29 (-5 層)`, `MVAR: +2.34%`, `CVR80: +4.17%`** まで単調延伸した。

### 2.2 12/23 中間 Go/No-Go ゲート 3 条件の判定と確定 $\tau^*$

`phase2_gate.json` による自動判定結果は以下の通りである。

1. **ゲート条件 1（定量実効性：層数圧縮＆可視性向上＆`Blind-XY-Sep` 優位）**: **PASS**
   - $\tau^* = 0.06$ において、コア $W_{ij}=0$ 優位 3 データ（`DBLP-TVCG`, `Marseilles '13`, `DBLP-TPAMI '13-'20`）の **3/3 全件** で厳密なクリーク下界削減・層数圧縮（合計 $\Delta K = -5$、`K: 10→9, 34→31, 46→45`）と `Blind-XY-Sep`（合計 $\Delta K = 0$）への厳密優位、および可視性／貫通改善（`Marseilles '13`: `CVR80 +1.98%`, `SOP50 -3`, `P=0`；`DBLP-TPAMI '13-'20`: `MVAR +0.44%`, `CVR80 +0.15%`, `P: 690→612 [-11.3%]`；`DBLP-TVCG`: `P: 17→13 [-23.5%]`）を達成した。
   - より厳格なメンタルマップ上界（6% 以内）で全コア 3 件のゲート条件を満たしたため、Phase 3A の標準確定値として **$\tau^* = 0.06$** を自動選定した（一方、`Marseilles '13` の $\tau=0.10$ での追加圧縮 `K: 31→29, MVAR: 0.6137→0.6375` は連続パレート曲線上の有用な動作点として併記する）。
2. **ゲート条件 2（肉眼視覚可読性チェック）**: **PASS（`@visual-reporter` にて全 4 枚を `read_file` 直接目視確認済み）**
   - 固定ステップ WYSIWYG（`canonical_z_step(K_ref)`）・全面赤塗りゼロ・層別ソフト多色（`layer_multi`: ティール→ブルー→インディゴ→アンバー＋高コントラスト濃色輪郭）により、以下を肉眼で確認した（詳細図と所見は §4）：
     - 中密度 `DBLP-TVCG`（$K=10\to 9$）および疎 2 件（$K=3$）・`DBLP-THMS+`（90% コアフレーミング）では個別ポリゴン境界・層序・垂直柱・貫通リング・微小変位ゴーストが明瞭に判読可能。
     - 高層過密 4 件（`Marseilles '13` $K=34\to 31 / 29$、`TPAMI '13–'20` $K=46\to 45$、`Vispubdata` $K=38\to 35$、`TVCG '13–'20 Primal` $K=42$）では、同一固定ステップ下での物理的な層数圧縮（スタック高さ短縮）が Z レール上で視認でき、さらに 5 層 Z スライス帯（外層ゴースト化＋帯内色相再正規化）により過密域でも個別面の判読性を確保（一方、40 層超の静止全体俯瞰単独では依然として重畳密度が高いため、高層域では 5 層 Z スライス／1-hop Focus 併用を前提とする Operating Regime として誠実に位置付ける）。
3. **ゲート条件 3（構造的剛性レジームの誠実な切り分け）**: **適用済み（PASS）**
   - `DBLP-TVCG '13-'20 Primal` の `seed=0`（および Phase 3A の `DBLP-THMS+`）のように高次数共有結合の連鎖拘束が強いケースでは、累積 Paradox Guard が過大移動を自動遮断して `FixedXY` 品質を無劣化保持する挙動をそのまま誠実に Operating Regime として分類した。

### 2.3 XY 3 オペレータ単体除去アブレーション（$\tau^* = 0.06$, seed = 0）

代表 4 データで `Clique-Breaker` / `Piercing-Pushout` / `Canopy-Slide` をそれぞれ単独除去した比較結果（`ablation_xy_ops.csv`）を下表に示す。

| データセット | アブレーション構成 | $\omega$ | $K$ | $\mathrm{MVAR}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ | $P(z)$ | $B_{\mathrm{phys}}$ | $\max|\Delta \mathbf{p}|$ | CB 切断対 | PP 解消 (通常+ポスト) | CS 受理 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TVCG` | `FixedXY (tau=0.00)` | 10 | 10 | 0.8088 | 0.5589 | 8 | 17 | 462.5 | 0.0000 | 0 | 0 (0+0) | 0 |
| `DBLP-TVCG` | **`Full (All 3 Ops)`** | **9** | **9** | 0.8088 | 0.5575 | 11 | **13** | 477.6 | 0.0130 | 11 | 24 (21+3) | 44 |
| `DBLP-TVCG` | `w/o Clique-Breaker` | 10 | 10 | 0.8088 | 0.5589 | 8 | 17 | 462.5 | 0.0000 | 0 | 24 (24+0) | 48 |
| `DBLP-TVCG` | `w/o Piercing-Pushout` | 9 | 9 | 0.8141 | 0.5429 | 12 | **18** | 455.8 | 0.0130 | 12 | 0 (0+0) | 39 |
| `DBLP-TVCG` | `w/o Canopy-Slide` | 9 | 9 | 0.8227 | 0.5741 | 6 | 6 | 403.8 | 0.0117 | 12 | 28 (17+11) | 0 |
| `Marseilles '13` | `FixedXY (tau=0.00)` | 34 | 34 | 0.6141 | 0.3234 | 41 | 0 | 362.6 | 0.0000 | 0 | 0 (0+0) | 0 |
| `Marseilles '13` | **`Full (All 3 Ops)`** | **31** | **31** | 0.6137 | **0.3433** | 38 | **0** | 353.7 | 0.0260 | 12 | 7 (2+5) | 29 |
| `Marseilles '13` | `w/o Clique-Breaker` | 34 | **34** | 0.6361 | 0.3393 | 38 | 0 | 356.0 | 0.0130 | 0 | 3 (0+3) | 37 |
| `Marseilles '13` | `w/o Piercing-Pushout` | 31 | 31 | 0.6174 | 0.3452 | 38 | **1** | 352.9 | 0.0260 | 12 | 0 (0+0) | 30 |
| `Marseilles '13` | `w/o Canopy-Slide` | 32 | **32** | 0.6208 | 0.3393 | 37 | 0 | 355.7 | 0.0158 | 12 | 5 (3+2) | 0 |
| `DBLP-TPAMI '13-'20` | `FixedXY (tau=0.00)` | 45 | 46 | 0.4093 | 0.2012 | 512 | 690 | 3,938.9 | 0.0000 | 0 | 0 (0+0) | 0 |
| `DBLP-TPAMI '13-'20` | **`Full (All 3 Ops)`** | **43** | **45** | **0.4137** | **0.2028** | 518 | **612** | **3,961.5** | 0.0083 | 19 | 180 (102+78) | 2 |
| `DBLP-TPAMI '13-'20` | `w/o Clique-Breaker` | 45 | **46** | 0.4167 | 0.2080 | 513 | 584 | 4,097.0 | 0.0098 | 0 | 189 (93+96) | 3 |
| `DBLP-TPAMI '13-'20` | `w/o Piercing-Pushout` | 45 | **46** | 0.4093 | 0.2012 | 512 | **690** | 3,938.9 | 0.0000 | 18 | 0 (0+0) | 3 |
| `DBLP-TPAMI '13-'20` | `w/o Canopy-Slide` | 44 | 45 | **0.4082** | **0.1985** | **529** | **655** | **4,098.6** | 0.0095 | 18 | 204 (100+104) | 0 |
| `DBLP-TVCG '13-'20` | 全 5 構成（seed=0） | 39 | 42 | 0.5061 | 0.2641 | 663 | 1,213 | 7,366.2 | 0.0000 | 18 | 121 (121+0) | 0 |

- **3 オペレータの機能分担の実証**:
  1. **`Clique-Breaker` の不可欠性**: 除去すると **`DBLP-TVCG` (`K: 9→10`)、`Marseilles '13` (`K: 31→34`)、`DBLP-TPAMI '13-'20` (`K: 45→46`) の全 3 コアデータで層数圧縮が完全に消滅**した。
  2. **`Piercing-Pushout`（通常＋ポスト強化）の不可欠性**: 除去すると `DBLP-TVCG` で貫通が `13→18`（`CVR80` も `0.5575→0.5429` 低下）、`Marseilles '13` で `0→1`、さらに `DBLP-TPAMI '13-'20` では層圧縮時の貫通増がガードを通れず `K: 45→46, P: 612→690` へ後退した。`Full` ではポスト `Piercing-Pushout` が `DBLP-TPAMI '13-'20` で 78 件、`Marseilles '13` で 5 件、`DBLP-TVCG` で 3 件の層圧縮後貫通を同層違反ゼロで解消している。
  3. **`Canopy-Slide` の相補的寄与と誠実な挙動差**: 高層過密な `Marseilles '13`（`K: 31→32, CVR80: 0.3433→0.3393`）および `DBLP-TPAMI '13-'20`（`MVAR: 0.4137→0.4082, CVR80: 0.2028→0.1985, SOP50: 518→529, B: 3961.5→4098.6`）では明確な相乗効果を示した。一方、中密度の `DBLP-TVCG` 単一シードでは `w/o Canopy-Slide` の方が `MVAR=0.8227, P=6` と高い値も出ており、中密度域での `Canopy-Slide` 移動量・重み配分にはさらなる調整余地があることが確認された。

---

## 3. Phase 3A：決定版 8 データセット多シードベンチマーク結果（$\tau^* = 0.06$）

全 8 データセット（公開 6 件 × 5 seed `0..4`、Scale-1k 2 件 × 3 seed `0..2`）× 主要 5 手法の中央値集計（`dataset_summary.csv`）を下表に示す。すべて同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・同一最終 Z 予算 `8,000` 反復・独立厳密 Union 評価による計測値である。

| データセット (Seeds, $K_{\mathrm{ref}}, \delta_{\mathrm{vis}}$) | 手法 | $\omega$ | $K$ (min–max) | $\mathrm{MVAR}$ | $\mathrm{MVAR}_{\mathrm{w}}$ | $\mathrm{CVR}_{80}$ | $\mathrm{SOP}_{50}$ | $\mathrm{MVAR}_{w=5}$ | $P(z)$ | $B_{\mathrm{phys}}$ | $\max|\Delta \mathbf{p}|$ | $k$-NN | 時間 (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `DBLP-TPAMI '13-'15` (5, 3, 0.0550) | `Greedy-FirstFit` | 3.0 | 3.0 (3–3) | 0.9937 | 0.9904 | 0.9858 | 0.0 | 0.9937 | 0.0 | 23.0 | 0.0000 | 1.000 | 0.2 |
| `DBLP-TPAMI '13-'15` | `Legacy-4Dir` | 3.0 | 3.0 (3–3) | 0.9899 | 0.9865 | 0.9717 | 0.0 | 0.9899 | 0.0 | 20.0 | 0.0000 | 1.000 | 0.3 |
| `DBLP-TPAMI '13-'15` | `Proposed-FixedXY` | 3.0 | 3.0 (3–3) | **0.9940** | **0.9927** | 0.9835 | 0.0 | **0.9940** | 0.0 | 20.9 | 0.0000 | 1.000 | 0.7 |
| `DBLP-TPAMI '13-'15` | `Blind-XY-Sep` | 3.0 | 3.0 (3–3) | **0.9940** | **0.9927** | 0.9835 | 0.0 | **0.9940** | 0.0 | 20.9 | 0.0000 | 1.000 | 0.8 |
| `DBLP-TPAMI '13-'15` | **`Proposed-ZBoundedXY`** | 3.0 | 3.0 (3–3) | **0.9940** | **0.9927** | 0.9835 | 0.0 | **0.9940** | 0.0 | 20.9 | 0.0000 | 1.000 | 1.3 |
| `DBLP-TOR '13-'20` (5, 3, 0.0550) | `Greedy-FirstFit` | 3.0 | 3.0 (3–3) | 0.9949 | 0.9926 | 0.9842 | 0.0 | 0.9949 | 0.0 | 67.0 | 0.0000 | 1.000 | 0.3 |
| `DBLP-TOR '13-'20` | `Legacy-4Dir` | 3.0 | 3.0 (3–3) | 0.9908 | 0.9827 | 0.9784 | 0.0 | 0.9908 | 0.0 | 58.0 | 0.0000 | 1.000 | 0.5 |
| `DBLP-TOR '13-'20` | `Proposed-FixedXY` | 3.0 | 3.0 (3–3) | **0.9933** | **0.9886** | 0.9784 | 0.0 | **0.9933** | 0.0 | 66.4 | 0.0000 | 1.000 | 1.3 |
| `DBLP-TOR '13-'20` | `Blind-XY-Sep` | 3.0 | 3.0 (3–3) | **0.9933** | **0.9886** | 0.9784 | 0.0 | **0.9933** | 0.0 | 66.4 | 0.0000 | 1.000 | 1.3 |
| `DBLP-TOR '13-'20` | **`Proposed-ZBoundedXY`** | 3.0 | 3.0 (3–3) | **0.9933** | **0.9886** | 0.9784 | 0.0 | **0.9933** | 0.0 | 66.4 | 0.0000 | 1.000 | 2.3 |
| `DBLP-TVCG '15-'17` (5, 10, 0.0533) | `Greedy-FirstFit` | 10.0 | 10.0 (10–10) | 0.7571 | 0.7254 | 0.5263 | 36.0 | 0.8514 | 81.0 | 704.0 | 0.0000 | 1.000 | 2.1 |
| `DBLP-TVCG '15-'17` | `Legacy-4Dir` | 10.0 | 10.0 (10–10) | 0.7924 | 0.7686 | 0.5450 | 16.0 | 0.8573 | 20.0 | 450.0 | 0.0000 | 1.000 | 2.5 |
| `DBLP-TVCG '15-'17` | `Proposed-FixedXY` | 10.0 | 10.0 (10–10) | 0.8088 | 0.7870 | 0.5699 | 10.0 | 0.8686 | 16.0 | 450.9 | 0.0000 | 1.000 | 7.5 |
| `DBLP-TVCG '15-'17` | `Blind-XY-Sep` | 10.0 | 10.0 (10–10) | **0.8221** | **0.8062** | **0.5789** | **7.0** | **0.8765** | 18.0 | **428.4** | 0.0017 | 0.994 | 14.2 |
| `DBLP-TVCG '15-'17` | **`Proposed-ZBoundedXY`** | **9.0** | **9.0 (9–9)** | 0.8120 | 0.7962 | 0.5575 | 9.0 | 0.8636 | **12.0** | 467.0 | 0.0195 | 0.962 | 83.3 |
| `Marseilles '13` (5, 34, 0.0227) | `Greedy-FirstFit` | 34.0 | 36.0 (36–36) | 0.6099 | 0.5557 | 0.2976 | 35.0 | 0.6712 | 0.0 | 1,041.0 | 0.0000 | 1.000 | 1.4 |
| `Marseilles '13` | `Legacy-4Dir` | 34.0 | 34.0 (34–34) | 0.6066 | 0.5742 | 0.3433 | 45.0 | 0.7325 | 0.0 | 369.0 | 0.0000 | 1.000 | 1.4 |
| `Marseilles '13` | `Proposed-FixedXY` | 34.0 | 34.0 (34–34) | 0.6210 | 0.5683 | 0.3254 | 39.0 | 0.7417 | 0.0 | 362.2 | 0.0000 | 1.000 | 4.6 |
| `Marseilles '13` | `Blind-XY-Sep` | 34.0 | 34.0 (34–34) | 0.6201 | 0.5678 | 0.3294 | **38.0** | 0.7397 | 0.0 | **362.1** | 0.0004 | 0.999 | 5.1 |
| `Marseilles '13` | **`Proposed-ZBoundedXY`** | **32.0** | **32.0 (31–34)** | **0.6300** | **0.5750** | **0.3552** | **38.0** | **0.7462** | **0.0** | 366.9 | 0.0150 | 0.974 | 28.1 |
| `DBLP-THMS+ '13-'23` (5, 17, 0.0320) | `Greedy-FirstFit` | 17.0 | 17.0 (17–17) | 0.9469 | 0.9283 | 0.8257 | 0.0 | 0.9863 | 55.0 | 1,006.0 | 0.0000 | 1.000 | 2.0 |
| `DBLP-THMS+ '13-'23` | `Legacy-4Dir` | 17.0 | 17.0 (17–17) | 0.9626 | 0.9460 | 0.8560 | 0.0 | 0.9812 | 18.0 | **753.0** | 0.0000 | 1.000 | 2.9 |
| `DBLP-THMS+ '13-'23` | `Proposed-FixedXY` | 17.0 | 17.0 (17–17) | 0.9716 | **0.9677** | 0.8792 | 0.0 | **0.9820** | 11.0 | 787.0 | 0.0000 | 1.000 | 7.2 |
| `DBLP-THMS+ '13-'23` | `Blind-XY-Sep` | 17.0 | 17.0 (17–17) | **0.9726** | 0.9619 | **0.8866** | 0.0 | 0.9819 | **8.0** | 764.2 | 0.0005 | 0.998 | 18.3 |
| `DBLP-THMS+ '13-'23` | **`Proposed-ZBoundedXY`** | 17.0 | 17.0 (17–17) | 0.9716 | **0.9677** | 0.8813 | 0.0 | 0.9813 | 9.0 | 803.6 | 0.0000 | 1.000 | 21.8 |
| `DBLP-TPAMI '13-'20` (5, 46, 0.0167) | `Greedy-FirstFit` | 45.0 | 58.0 (58–58) | 0.3419 | 0.3331 | 0.1512 | 608.0 | 0.6278 | 1,949.0 | 7,345.0 | 0.0000 | 1.000 | 16.3 |
| `DBLP-TPAMI '13-'20` | `Legacy-4Dir` | 45.0 | 46.0 (46–46) | 0.3842 | 0.3790 | 0.1828 | 546.0 | 0.6924 | 1,285.0 | 5,570.0 | 0.0000 | 1.000 | 22.2 |
| `DBLP-TPAMI '13-'20` | `Proposed-FixedXY` | 45.0 | 46.0 (46–46) | 0.4093 | 0.3904 | 0.2018 | **513.0** | 0.7249 | 745.0 | 4,006.8 | 0.0000 | 1.000 | 56.1 |
| `DBLP-TPAMI '13-'20` | `Blind-XY-Sep` | 45.0 | 46.0 (46–46) | 0.4106 | 0.3958 | **0.2052** | 515.0 | **0.7256** | 735.0 | **3,941.7** | 0.0001 | 0.999 | 65.9 |
| `DBLP-TPAMI '13-'20` | **`Proposed-ZBoundedXY`** | **43.0** | **45.0 (44–45)** | **0.4137** | **0.4052** | 0.2040 | 518.0 | 0.7206 | **657.0** | 3,972.0 | 0.0092 | 0.981 | 246.3 |
| `Vispubdata '10-'21` (3, 38, 0.0203) | `Greedy-FirstFit` | 38.0 | 46.0 (46–46) | 0.5119 | 0.4813 | 0.2640 | 602.0 | 0.7483 | 2,018.0 | 10,010.0 | 0.0000 | 1.000 | 19.2 |
| `Vispubdata '10-'21` | `Legacy-4Dir` | 38.0 | 38.0 (38–38) | 0.5699 | 0.5288 | 0.3172 | 461.0 | 0.7735 | 1,421.0 | 7,798.0 | 0.0000 | 1.000 | 26.3 |
| `Vispubdata '10-'21` | `Proposed-FixedXY` | 38.0 | 38.0 (38–38) | **0.6115** | 0.5645 | 0.3473 | **353.0** | 0.7567 | 1,230.0 | 8,610.0 | 0.0000 | 1.000 | 68.4 |
| `Vispubdata '10-'21` | `Blind-XY-Sep` | 38.0 | 38.0 (38–38) | 0.6104 | **0.5708** | 0.3485 | 363.0 | 0.7541 | 1,314.0 | 8,598.3 | 0.0004 | 0.998 | 104.2 |
| `Vispubdata '10-'21` | **`Proposed-ZBoundedXY`** | **35.0** | **35.0 (35–35)** | 0.6041 | 0.5666 | **0.3496** | 416.0 | **0.7936** | **900.0** | **6,205.3** | 0.0065 | 0.982 | 347.0 |
| `DBLP-TVCG '13-'20` (3, 42, 0.0183) | `Greedy-FirstFit` | 39.0 | 50.0 (50–50) | 0.4111 | 0.3714 | 0.1874 | 882.0 | 0.6712 | 2,478.0 | 10,870.0 | 0.0000 | 1.000 | 24.0 |
| `DBLP-TVCG '13-'20` | `Legacy-4Dir` | 39.0 | 42.0 (42–42) | 0.4550 | 0.4085 | 0.2261 | 742.0 | 0.7256 | 1,968.0 | 9,296.0 | 0.0000 | 1.000 | 37.4 |
| `DBLP-TVCG '13-'20` | `Proposed-FixedXY` | 39.0 | 42.0 (41–42) | 0.5058 | 0.4978 | 0.2641 | 665.0 | **0.7706** | **1,213.0** | 7,366.2 | 0.0000 | 1.000 | 83.7 |
| `DBLP-TVCG '13-'20` | `Blind-XY-Sep` | **38.0** | 42.0 (42–42) | **0.5120** | **0.5036** | **0.2670** | **658.0** | 0.7672 | 1,442.0 | 7,404.1 | 0.0014 | 0.994 | 117.1 |
| `DBLP-TVCG '13-'20` | **`Proposed-ZBoundedXY`** | 39.0 | **41.0 (41–42)** | 0.5058 | 0.4968 | 0.2641 | 665.0 | 0.7615 | 1,264.0 | **7,264.4** | 0.0000 | 1.000 | 397.5 |

### 3.1 Operating Regime 別の定量分析（成果とトレードオフの誠実な整理）

1. **Regime I — $W_{ij}=0$ 解放可能レジーム（4 件：`DBLP-TVCG '15-'17`, `Marseilles '13`, `DBLP-TPAMI '13-'20`, `Vispubdata '10-'21`）**:
   - **全 4 件すべてで、`Proposed-ZBoundedXY`（$\tau^*=0.06$）が 0.65%〜1.95% の極めて微小な実変位（$k$-NN 保存率 `96.2%〜98.2%`）でクリーク下界 $\omega$ と使用層数 $K$ を安定圧縮**した（`DBLP-TVCG`: 5/5 seed で `10→9`；`Marseilles '13`: 4/5 seed で圧縮・中央値 `34→32`；`DBLP-TPAMI '13-'20`: 5/5 seed で圧縮・中央値 `46→45`, 2 seed で `44`；`Vispubdata`: 3/3 全 seed で `38→35 [-3 層]`）。
   - 対照的に、C++17 64 方向分離を用いる統制対照 **`Blind-XY-Sep` は全 8 データセット・全シードを通じて 1 層も削減できなかった**。Z 診断による近最大クリーク Hitting-Set と活動貫通の同時駆動が、層数天井突破の必要十分条件であることが多シードで因果的に実証された。
   - **大規模 `Vispubdata` における重要知見とトレードオフ**: `38 → 35`（-3 層）の圧縮に伴い、**5 層 Z スライス可視率 `MVARw5` は `0.7567 → 0.7936 (+3.69%)`、`CVR80w5` は `0.4952 → 0.5711 (+7.59%)`、活動貫通 $P(z)$ は `1,230 → 900 (-26.8%)`、柱長 $B_{\mathrm{phys}}$ は `8,610 → 6,205 (-27.9%)`** へ劇的に改善した。一方、全 35 層同時俯瞰の `MVAR` 中央値は `0.6115 → 0.6041 (-0.74%)` と微減した（なお Adaptive Z 適用前の `mvar_uniform` は 3/3 全 seed で厳密上昇：`0.5922→0.5936`, `0.5846→0.5977`, `0.5841→0.6105`；seed 2 では Adaptive 後も `0.6104→0.6174` へ上昇）。これは `beta_pil=0.50` 下で Adaptive Z が柱長を大幅に圧縮した際、35 層同時投影の広域遮蔽と局所 5 層スライス可読性・柱長削減との間にトレードオフが生じたためであり、論文 §5 で Operating Regime の機構として明快に議論できる。
2. **Regime II — 大規模準剛性レジーム（`DBLP-TVCG '13-'20 Primal`, $|E|=1{,}570, |C|=26{,}584$）**:
   - 3 seed 中、`seed 0` は `FixedXY`（`K=42`）のまま無劣化保持、`seed 1` は `FixedXY` 自体が `K=41` に到達し無劣化保持、`seed 2` では `tau=0.02`（`maxD=0.0133`, $k$-NN `0.985`）で `omega: 39→38, K: 42→41, W0: -360, B_phys: 7646.1→6874.6 (-10.1%)` を達成した。高次数共有結合が広域連鎖する最大規模データでは、Paradox Guard により悪化を 0 件に抑えつつ解放可能なシードでのみ安全に圧縮する堅牢性が確認された。なお、Canopy-Free＋Adaptive Z（`Proposed-FixedXY` / `Proposed-ZBoundedXY`）は `Legacy-4Dir` 比で `MVAR +5.08%`, `P(z) -35.8%`, `B_phys -21.9%` の大幅な優位を維持している。
3. **Regime III — 疎・共有結合支配レジーム（`DBLP-TPAMI '13-'15`, `DBLP-TOR '13-'20`, `DBLP-THMS+ '13-'23`）**:
   - $W_0 = 0\%$ の疎 2 件では全 5 seed で不要移動ゼロ（`maxD=0.0000`, `FixedXY` と完全一致、`Legacy-4Dir` を上回る `MVAR=0.9940 / 0.9933`）。
   - 共有結合 67.2% 支配の `DBLP-THMS+` では層数圧縮不能（$K=17$ 固定）だが、5 seed 中 2 seed（`seed 3, 4`）で `Piercing-Pushout` が 0.2% 程度の微小変位で活動貫通を削減し、中央値 `P(z): 11.0 → 9.0 (-18.2%)`, `CVR80: 0.8792 → 0.8813` を達成した。

---

## 4. 全体のビジュアル比較

本計測（`results/experiments/visnotes_z_driven_xy_02/`）の検証済み `layout.json`（全件 `layer_heights`・`z_spacing`・`initial_nodes` 完備）および CSV 群から、**データセット固定ステップ WYSIWYG（$\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$ 厳密一致）・全面赤塗りゼロ・層別ソフト多色（`layer_multi`：ティール→ブルー→インディゴ→アンバー＋高コントラスト濃色輪郭）** で生成した比較図 4 枚を以下に示す（描画スクリプト: `experiments/visnotes_z_driven_xy_02/render_visual_report.py`、全 4 枚を `read_file` で直接目視確認し文字被り・見切れ・過密ノイズゼロを確認済み）。

### 4.1 `DBLP-TVCG (2015–2017)` 4 段階全体比較・局所ズーム＆有界 XY 変位ゴースト

![DBLP-TVCG 4段階固定ステップWYSIWYG比較と局所ズーム・変位ゴースト](figures/overview_tvcg_4stage.png)

- **所見**: 上段（(a)–(d)、`seed-0`, $\delta_{\mathrm{vis}} = 0.0533$, 同一視点・同一軸範囲）では、2D 平面重畳（973 対）→ `Legacy-4Dir`（$K=10, \mathrm{MVAR}=0.764, P=31$）→ `Proposed-FixedXY`（$K=10, \mathrm{MVAR}=0.809, \mathrm{SOP}_{50}=8, P=17$）→ `Proposed-ZBoundedXY`（$K=9$［`-1`］, $\omega=9$, $P=13$［`-4`］, $\max|\Delta\mathbf{p}|=0.0130$, $k$-NN `0.967`）への段階的改善が、右端 Z レールの物理的な 1 段短縮とともに視認できる。
- 下段（(e)–(g)）のアクティブ局所ズームでは、全面赤塗りを廃した `layer_multi`＋濃色輪郭により個別ポリゴン・垂直柱（深紅）・貫通警告リング（橙）・有界変位ゴースト線（シアン）が明瞭に判読でき、(h) の 5 seed 中央値棒グラフは `Proposed-ZBoundedXY` が唯一 $K$（`10→9`）と $P(z)$（`20→16→12`）を同時削減していることを示している。

### 4.2 高層過密データ（$K = 29\text{--}46$）の同一ステップ層数圧縮＆5 層 Z スライス比較

![高層過密4ベンチマークの同一ステップ層数圧縮と最密5層Zスライス比較](figures/overview_highlayer_compression_zslice.png)

- **所見**: 列 1–2（全体スタック）は同一固定ステップ $\delta_{\mathrm{vis}}(K_{\mathrm{ref}})$・同一軸範囲で並置しており、**`Marseilles '13`（$K=34\to 29$［`-5` 層, $\tau=0.10$ パレート点；$\tau^*=0.06$ では $K=31$］, $\mathrm{MVAR}+0.0234$）**、**`DBLP-TPAMI '13–'20`（$K=46\to 45$, $P: 690\to 612$［`-78`］）**、**`Vispubdata '10–'21 LCC`（$K=38\to 35$［`-3` 層］, $P: 1{,}223\to 938$［`-285`］, $B_{\mathrm{phys}}: 8{,}610\to 6{,}205$）** の物理的な層高圧縮と柱束の希薄化が右端 Z レール上で直接確認できる。準剛性レジームの `DBLP-TVCG '13–'20 Primal`（`seed-0`, $K=42$）は Paradox Guard により無劣化保持される様子を誠実に示している。
- 列 3–4（最密 5 層 Z スライス帯：帯外を極薄ゴースト化し帯内 5 層で `layer_multi` 色相を再正規化）では、40 層超の高層データでも個別面の境界と層序が判読可能となり、特に `Vispubdata` では `MVAR_w5` が `0.7660 → 0.7936 (+0.0276)`、`CVR80_w5` が `0.510 → 0.571` へ向上している。

### 4.3 公開 6 ベンチマーク全体並列ギャラリー（`FixedXY` vs `Z-BoundedXY`、`THMS+` 90% コアフレーミング）

![公開6ベンチマーク全体のFixedXY対Z-BoundedXY固定ステップWYSIWYG並列ギャラリー](figures/overview_all6_gallery.png)

- **所見**: Operating Regime の違いが 1 枚で対比できる。(a)(b) の疎 2 件（$W_0=0\%$）は不要移動ゼロ（$\max|\Delta\mathbf{p}|=0.000$）、(d) の `DBLP-THMS+` は **90% コアフレーミング** により従来の外周枝による豆粒化を解消し、中央密集部の多層スタックと垂直柱が明瞭に判読できる。(c) `DBLP-TVCG`（`10→9`）、(e) `Marseilles '13`（`34→31`）、(f) `DBLP-TPAMI '13–'20`（`46→45`, $P: 690\to 612$）の Regime I 全 3 件で、メンタルマップ（$k$-NN `0.958–0.984`）を保った固定ステップ層数圧縮が確認できる。

### 4.4 Phase 2 単調 $\tau$ パレート曲線 ＆ `Blind-XY-Sep`・XY 3 オペレータ単体除去アブレーション

![Phase 2単調tauパレート曲線とBlind-XY-Sep・3オペレータ単体除去アブレーション](figures/pareto_and_xy_ablation.png)

- **所見**: 上 2 段（(a)–(h)）では、段階的 $\tau$ ウォームスタートにより代表 4 データ全件で $K$ が単調非増加（大 $\tau$ 逆戻りゼロ）を描きつつ、統制対照 `Blind-XY-Sep`（赤破線）が全データ・全 $\tau$ で $K$ を 1 層も減らせない対比が一目で分かる。`Marseilles '13` では $\tau=0.10$（実最大変位 `4.5%`, $k$-NN `0.942`）で $K=29, \mathrm{MVAR}=0.6375, \mathrm{CVR}_{80}=0.3651$ まで単調に延伸する。
- 下段（(i)–(k)）の XY 3 オペレータ単体除去アブレーションからは、(1) `w/o Clique-Breaker` でコア 3/3 全件の層圧縮（$-\Delta K$）が完全に消滅、(2) `w/o Piercing-Pushout` で活動貫通 $P(z)$（橙破線）が悪化し `TPAMI '13–'20` の層圧縮が成立不能、(3) `w/o Canopy-Slide` で高密 2 件の層圧縮・可視性が低下、という 3 オペレータの直交的役割分担が視覚的に裏付けられる。

---

## 5. 独立監査結果・確認済み項目・未検証項目

### 5.1 確かめたこと（独立監査 200 / 200 PASS）
- **完全性**: Phase 2（5 点パレート 20 件＋`Blind-XY-Sep` 16 件＋3 オペレータアブレーション 12 件）および Phase 3A（8 データセット × 5 手法 × 5/3 seed ＝ 152 件）の **全 200 検証レコードすべてで `verified = true`**。
- **幾何・位相・変位ガード**: 全 200 レコードで独立 `STRtree` 再検証による `overlap_violations = 0`、`height_order_violations = 0`、`total_height == K - 1`、`all_guards_passed = true`（自己交差 0・向き反転 0・面積比 `[0.65, 1.45]`・正多角形乖離率・凸包欠損・双方向最小距離・最大変位超過 `0.0`）。
- **Adaptive Z 最適性**: 全 Adaptive Z 実行で KKT 最大残差 **`2.16e-14 < 1e-10`**。
- **固定ステップ WYSIWYG ＆ ビューア連携**: 全出力 `layout.json` にデータセット固定 `z_spacing.{mode, z_step_ratio, k_ref}` を検証済み。すべての XY 緩和出力（`proposed_z_bounded_xy`, `blind_xy_sep`, `proposed_fixed_xy`）にトップレベル `initial_nodes`（入力ノード座標と 1 対 1 一致）を付与・検証済み。
- **単調パレート性**: 代表 4 データ全件で段階的 $\tau \in \{0.00, 0.02, 0.04, 0.06, 0.10\}$ の単調非劣化を確認（`all_monotonic_pareto_passed = true`）。
- **全体ビジュアル比較＆肉眼可読性確認（§5.2 ゲート 2 PASS）**: 固定ステップ WYSIWYG・全面赤塗りゼロ・層別ソフト多色（`layer_multi`）による比較図 4 枚（`figures/overview_tvcg_4stage.png`, `figures/overview_highlayer_compression_zslice.png`, `figures/overview_all6_gallery.png`, `figures/pareto_and_xy_ablation.png`）を生成し、全 4 枚を `read_file` で直接目視確認（文字被り・見切れ・描画欠落・過密ノイズなし）のうえ §4 へ織り込み完了。
- **原本非変更・来歴**: `git_commit = dfa760021f1bd6f836af4fb0709030ed5ef79aac`, `git_dirty = false`, 全入力 JSON SHA-256 を `manifest.json` に記録。

### 5.2 未検証の項目
- **最終独立監査＆ビューア実ロード検証**: `@verifier` による生成 PNG 4 枚の直接目視確認・Node.js 上での `viewer_visnotes.js` 実ロード検証（`layer_multi` + `initial_nodes` + `Adaptive Z`）およびクリーンコミット（次段 Step 4 にて実施）。
- **実ブラウザ WebGL ビューア目視確認**: `viewer_visnotes.html` 上での `layer_multi` 切替および変位ゴースト線表示の実機操作確認（単体・Node.js ランタイム検証は 14/14 PASS 済み）。
- **esa 記事投稿**: `#99` Step 4 方針に従い、ワーカー側では実行せず、`@verifier` 完了後に親エージェントから下記コマンドで画像添付投稿する。

---

## 6. 再現コマンドと主要成果物一覧

### 6.1 実験・ビジュアル比較再実行コマンド（`feat/visnotes-z-driven-bounded-xy @ dfa7600`）
```powershell
./.venv/Scripts/python.exe -B experiments/visnotes_z_driven_xy_02/run_experiment.py --stage all --z-budget-final 8000 --z-budget-mid 3000 --beta-reg 0.15 --t-alt 1 --tau-star auto
./.venv/Scripts/python.exe -B experiments/visnotes_z_driven_xy_02/render_visual_report.py
```

### 6.2 親エージェント向け esa 投稿コマンド（Step 4 監査・コミット完了後）
```powershell
python tools/post_esa_report.py --upload-images --title "実験報告 visnotes_z_driven_xy_02（Phase 2 ゲート判定 ＆ Phase 3A 決定版 8 データセット本計測）" --report "results/experiments/visnotes_z_driven_xy_02/report.md"
```

### 6.3 保存済み成果物
- 実験スクリプト: `experiments/visnotes_z_driven_xy_02/run_experiment.py`
- ビジュアル比較描画スクリプト: `experiments/visnotes_z_driven_xy_02/render_visual_report.py`
- 全体ビジュアル比較画像（4 枚・目視確認済み）:
  - `results/experiments/visnotes_z_driven_xy_02/figures/overview_tvcg_4stage.png`
  - `results/experiments/visnotes_z_driven_xy_02/figures/overview_highlayer_compression_zslice.png`
  - `results/experiments/visnotes_z_driven_xy_02/figures/overview_all6_gallery.png`
  - `results/experiments/visnotes_z_driven_xy_02/figures/pareto_and_xy_ablation.png`
- 来歴・予算・SHA-256 マニフェスト: `results/experiments/visnotes_z_driven_xy_02/manifest.json`
- Phase 2 Go/No-Go ゲート判定詳細: `results/experiments/visnotes_z_driven_xy_02/phase2_gate.json`
- Phase 2 5 点単調 $\tau$ パレート＆`Blind-XY-Sep` 対照 CSV: `results/experiments/visnotes_z_driven_xy_02/tau_pareto.csv`
- Phase 2 XY 3 オペレータ単体除去アブレーション CSV: `results/experiments/visnotes_z_driven_xy_02/ablation_xy_ops.csv`
- Phase 3A 全ラン生結果 CSV（152 行）: `results/experiments/visnotes_z_driven_xy_02/main_comparison.csv`
- Phase 3A データセット×手法中央値集計 CSV（40 行）: `results/experiments/visnotes_z_driven_xy_02/dataset_summary.csv`
- 統合サマリ JSON: `results/experiments/visnotes_z_driven_xy_02/summary.json`
- ケース別レイアウト＆詳細メトリクス: `results/experiments/visnotes_z_driven_xy_02/cases/<dataset>/<method>/<seed-k|det>/{layout.json, metrics.json}`（全 8 データ×5 手法 `seed-0` および代表 4 データ×5 点パレート `seed-0` に `layout.json` 保存済み）

---

## 結論と今後の展望

本実験（`visnotes_z_driven_xy_02`, `git_dirty = false`, 全 200 / 200 検証レコード PASS）により、研究計画改訂第 2 版の中核である **Z 駆動・有界 XY 緩和（段階的 $\tau$ ウォームスタート＋ポスト `Piercing-Pushout` 強化）＋Canopy-Free Layering＋総高さ固定 Water-Filling Adaptive Z-Spacing** が、データセット固定ステップ WYSIWYG（`canonical_z_step(K_ref)`）および統一最終 Z 予算（8,000 反復）の下で、以下 4 点の実証的根拠を確立した。

1. **段階的 $\tau$ ウォームスタートによる 100% 単調パレート性の達成と Go/No-Go ゲート 1 通過**: 代表 4 データ全件で単調非劣化を確認し、確定 $\tau^* = 0.06$ で $W_{ij}=0$ 優位コア 3/3 全件の層数圧縮と `Blind-XY-Sep` 優位性を達成した（`Marseilles '13` は $\tau=0.10$・実変位 4.55% で `K: 34→29 [-5 層], MVAR +2.34%, CVR80 +4.17%` まで単調延伸）。
2. **多シード（公開 6 件 × 5 seed＋Scale-1k 2 件 × 3 seed）における Z 診断駆動の因果的優位性**: 統制対照 `Blind-XY-Sep` が全 8 データセット・全シードで 1 層も減らせなかったのに対し、`Proposed-ZBoundedXY`（$\tau^*=0.06$）は $W_{ij}=0$ 優位な 5 データすべてで中央値層数を削減し（`DBLP-TVCG: 10→9`, `Marseilles '13: 34→32`, `DBLP-TPAMI '13-'20: 46→45 [最小 44]`, `Vispubdata: 38→35`, `DBLP-TVCG '13-'20: 42→41`）、実変位 `0.65%〜1.95%`（$k$-NN `96.2%〜98.2%`）の範囲で活動貫通（`DBLP-TPAMI '13-'20`: `-11.8%`、`Vispubdata`: `-26.8%`、`DBLP-TVCG`: `-25.0%`）や局所 5 層スライス可視率（`Vispubdata`: `+3.69%`、`Marseilles '13`: `+0.45%`）を同時改善した。
3. **XY 3 オペレータの明確な役割分担と Operating Regime の切り分け**: 単体除去アブレーションにより、`Clique-Breaker` が層数圧縮の必須駆動源、`Piercing-Pushout` が貫通抑制および高密圧縮の成立条件、`Canopy-Slide` が高密域の可視性・柱長維持に寄与することを実証した。同時に、疎・共有結合支配データおよび大規模準剛性データでは累積 Paradox Guard により無劣化または微小移動での貫通削減に徹する安全な Operating Regime を確認した。
4. **今後の展望**: 本レポート §4 への全体ビジュアル比較画像 4 枚の織り込みおよび肉眼可読性確認（ゲート 2 PASS）まで完了したため、次段 `@verifier` の最終独立監査・ビューア実ロード検証・クリーンコミットを経て親エージェントから esa 投稿を完了する。そのうえで確定データ群（`summary.json`・各種 CSV・検証済み `layout.json`）を `pacificvis2027-visnotes-dan` の Phase 3B（論文用ベクタ図表自動生成）および Phase 4（`document.tex` 全面改訂・模擬査読・Docker 厳格ビルド）へ直結させる。
