# 研究計画書：面積公平・トポロジ対応 2.5D ノード配置共最適化と VisNotes 投稿（2026-12-10）

- **esa 投稿 URL**: https://vdslab.esa.io/posts/9450（`vdslab` / `ゼミ/大学院/dan`）

> **注記**: 本計画は `AGENTS.md` の規定に従い、esa 原文 [#9193](https://vdslab.esa.io/posts/9193)（研究計画見直し方針と未決事項）、`research_plan_revision.md`、`research_overview.md`、esa [#9352](https://vdslab.esa.io/posts/9352)・[#9423](https://vdslab.esa.io/posts/9423)・[#9447](https://vdslab.esa.io/posts/9447)、`results/experiments/free_xy_coopt_01/benchmark_v2/benchmark_summary.md`、`results/experiments/visnotes_ab_comparison_01/ab_decision_summary.md`、および PacificVis 2027 VisNotes 公式日程（締切 **2027-01-04 23:59 AoE**、通知 **2027-02-04**、Camera-Ready **2027-02-18**、6 ページ参考文献込み）の一次確認に基づいて策定した。

---

## 1. 現在地の精密診断（一次データ・コード検算）

### 1.1 リポジトリ 4 系統ブランチの棚卸し

| 系統 / ブランチ | 代表コミット | 主な成果物 | 残課題・未完点 |
|---|---|---|---|
| **Baseline / VisNotes 初稿** (`main` ← `codex/visnotes-options-study-01`) | `bb8b4aa` / `44a9421` | `paper/build/main.pdf`（6.0p, 10 データ 344 runs, 28 文献）、`paper/video/visnotes_supplemental_1min.mp4`（60.0s, 43.44 MiB / 45.56 MB）、esa [#9352](https://vdslab.esa.io/posts/9352) | Phase 3/4 全 5 基準 `GO` 達成済み。`Masuta-Sep` は `experiments/visnotes_revision_01/data/clean_masuta.py` (L7–L9) で `original.json` アンカー座標を継承。 |
| **VisNotes 描画刷新** (`exp/visnotes-visual-refresh-01`) | `840574e` | WP1–WP6 3D ビューア刷新・Fig. 1–5 刷新・audit 21/21 PASS | `main` と分岐中（`paper/` 最終反映の個別突合が未了）。 |
| **Free-XY 共最適化 v2** (`exp/coopt-25d-v2-01`) | `ad6b0a3`（paper 同期 `39aafc6`） | `results/experiments/free_xy_coopt_01/benchmark_v2/benchmark_summary.md`（156 ケース、`dblp_tpami_2020` `solve_s=2.65s` / $K: 46\to 14$）、`paper_free_xy/`（9p PDF, 405 セル 0 mismatch）、esa [#9447](https://vdslab.esa.io/posts/9447)、4 条件読者評価基盤 | リモート push 済。人間被験者実験未実施。 |
| **統一 A/B 比較** (`exp/visnotes-ab-comparison-01`, 現チェックアウト中) | `5583f4a` | `results/experiments/visnotes_ab_comparison_01/ab_decision_summary.md`（120 ケース・全 96 SA `20,000 iters`・120/120 違反 0）、`masuta_from_csv`（`original.json` 依存 0）、貫通リング / Z ゴースト / 2× DPR ギャラリー、ブラインド査読 12 枚 | リモート未 push、esa 報告を本フェーズで実施、ブラインド 12 枚の人間採点未実施。判定は **シナリオ 3（方針 A/A+ 主軸＋4 レジーム適用境界明示）**。 |

### 1.2 全 8 データセット正規化面積検算（縮小バイアス・膨張バイアスの解明）

`results/experiments/visnotes_ab_comparison_01/cases/*/seed-0/layout.json` に対する相似不変指標 `fill = sum_area / bbox_area` および `medA = med_area / diag^2` の実測結果：

| Tier | Dataset | `A1_fixed_l0` (`fill` / `medA`) | `B1_l05_l1` (`fill` / `medA`) | **`B0_sfdp_4dir`** (`fill` / `medA`) | **`B2_coopt_mode_b`** (`fill` / `medA`) | 幾何学的診断 |
|---|---|---:|---:|---:|---:|---|
| R1 | `dblp_tpami` | 0.13 / 0.00039 | 0.10 / 0.00035 | 0.06 / 0.00024 | **0.17 / 0.00064 (+64%)** | `B2` は `multilevel` で **1.6× 膨張**し 3D 劣化 |
| R1 | `dblp_tor_2020` | 0.12 / 0.00024 | 0.10 / 0.00019 | 0.06 / 0.00013 | **0.21 / 0.00046 (+92%)** | `B2` は `multilevel` で **1.9× 膨張**し 3D 劣化 |
| R2 | `dblp_tvcg` | 0.53 / 0.00052 | 0.61 / 0.00067 | 0.39 / 0.00034 | 0.48 / 0.00041 | 面積均衡、`B1`/`B2` 拮抗 |
| R2 | `organ_urologic_from_csv` | 1.14 / 0.01413 | 1.27 / 0.01302 | 0.78 / 0.00814 | 1.43 / 0.01420 | `B2` は面積維持しつつ `0-sh/FP4/Reg` 最良 |
| R2 | `organ_gynecologic_from_csv` | 1.22 / 0.00585 | 0.71 / 0.00360 | 0.77 / 0.00519 | **1.55 / 0.01067 (+82%)** | `B2` は約 2× 見やすく保ちつつ全指標完勝 |
| R3 | `marseille_fixed` | 0.76 / 0.00243 | 0.88 / 0.00294 | **0.20 / 0.00030 (1/8.1)** | 0.23 / 0.00077 (`B0` の 2.6×) | **`B0` が極端な豆粒縮小**、`B2` は `B0` より大きく整う |
| R3 | `dblp_tpami_2020` | 2.16 / 0.00110 | 2.11 / 0.00108 | **0.39 / 0.00015 (1/7.3)** | **0.55 / 0.00019 (1/5.8)** | **`B0` も `B2` も大幅縮小**；`B2` は 1→5 cycles で `0.000275→0.000188` と縮小進行 |
| R4 | `masuta_from_csv` | 0.21 / 0.00056 | **0.97 / 0.00237** | 0.21 / 0.00056 | 0.20 / 0.00049 | `B2` は `multilevel` が初戦敗退し `input_xy` を採用 |

> **最重要の発見 2 点**:
> 1. **最も極端なポリゴン縮小を起こしていたのは対照群 `B0_sfdp_4dir`（素の `sfdp`）自身**（`marseille` 1/8.1、`dblp_tpami_2020` 1/7.3）であり、**等面積（Scale-Fair）比較規約**を導入すれば「R3 削減の大半は素の `sfdp` 由来」という見かけの優位を解体し、共最適化の真の差別化を立証できる。
> 2. **コード上の縮小原因**: `native/coopt_25d_kernel.cpp` (L1731–L1739 の `E_pr`, `E_pa` および L1785–L1812 の `E_conv`) は完全スケール不変であり、`area_floor_frac = 0.20 / 0.06`（`experiments/free_xy_coopt_01/coopt_v2.py` L3579–L3580）が緩い一方、`E_scale`（`native/coopt_25d_kernel.cpp` L2298–L2340）は拡大ペナルティ（`2.4`）が縮小（`1.2`）の 2 倍＋`kRLimit = 0.78` 内向き引力を持ち、`E_edge2`（`native/coopt_25d_kernel.cpp` L2343–L2359）は 2 頂点辺しか長さを保護しない。

### 1.3 `masuta.csv` の 2 層構造の正確な数理診断

`cleaned_masuta_separated`（`original.json` アンカー継承）と `masuta_from_csv`（`sfdp_bipartite` 単独生成）の区別を明確にした上で、共通トポロジ（$V=454, E=375$, 159 ポリゴン面, top-5 面次数 `[75, 73, 64, 64, 63]`, `deg>=30` が 19 面, `deg>=50` が 8 面）の共有グラフを解析した：

- $G_{\ge 3}$（凸多角形で XY 非依存の強制重なり）：755 組、**$\omega \ge 10$**（DSatur $K=11$）
- $G_{\ge 2}$（2 頂点以上共有）：1,234 組、**$\omega \ge 15$**（DSatur $K=15$）
- $G_{\ge 1}$（1 頂点以上共有）：2,331 組、**$\omega \ge 24$**（単一頂点 `90` が 24 面・`181` が 22 面・`190` が 18 面に同時所属）

```mermaid
flowchart LR
    A["masuta.csv 現状: K=37〜40 (0-sh: 約1,860〜1,894 = 51%)"] -->|"第1の壁: ノード配置最適化の改良余地"| B["目標帯: K=20〜28 (大次数面の包摂 FI 脱出 + 大域配置)"]
    B -->|"第2の壁: 幾何・位相限界 (omega_ge3=10, 頂点最大面次数=24)"| C["表現・インタラクション側 (1-hop Focus+Context / Z-Slice / 大次数面輪郭強調)"]
```

- **第 1 の壁（$K: 37\text{–}38 \to 20\text{–}28$）**: 現在の重なりの半分（51%）は位相必須でない `0-shared` 偶然重なりであり、大次数面による小面の飲み込み（`FI = 2,834–3,435`）と、`cleaned_masuta_separated` における共有コア団子化（`fill: 0.84 → 5.38`）および `masuta_from_csv` での `multilevel_init` 初戦敗退が原因。**大域ノード配置最適化の改良対象**。
- **第 2 の壁（$K \le 10\text{–}20$）**: $\omega(G_{\ge 3})=10$・単一頂点面次数 24（花びら展開すると平均内角 $\le 15^\circ$ に破綻）が支配。**1-hop Focus+Context・Z-Slice/Ghost・貫通リング・大次数面視覚設計**の守備範囲。

---

## 2. 提案する研究計画：2 段階トラック戦略（第一推奨）

PacificVis 2027 VisNotes 締切（**2027-01-04 AoE**、残 25 日）に対し、既に全 5 基準 `GO` の VisNotes 資産を確実に仕留める **Stage 1** と、今回の核心課題（面積公平性・トポロジ対応 2.5D ノード配置共最適化 `Co-Opt v3`・人間被験者実験）を本命フル論文へ結実させる **Stage 2** の 2 段階構成を推奨する。

---

### Stage 1（短期：2026-12-10 → 2027-01-04）：IEEE PacificVis 2027 VisNotes（6 ページ）仕上げ・投稿

#### 論文ストーリー（`visnotes_ab_comparison_01` シナリオ 3 準拠）
- **主軸（方針 A / A+）**: 入力 XY メンタルマップと全要素を 100% 保存する 2.5D 平行平面枠組み
  - **C1**: 4 方位対称 `proj35_4dir` C++ CSR 探索＋強化 CGL/クリークカット MILP 下界
  - **C2**: XY–Z パラドックス解明＋3 制約安全局所修復
  - **C3**: グローバル Z 保持 1-hop ビューア＋貫通警告リング / Z ゴースト / Accordion
- **誠実な適用境界（§6 Limitations / Design Guideline）**: 120 ケース統一 A/B 比較の 4 レジーム分岐（R1〜R4）を簡潔に提示し、R3 での Free-XY の有効性と同時に、`B0_sfdp_4dir` や未制約共最適化におけるポリゴン相対縮小・R4 高密度コア限界を明記して Stage 2 へ接続する。

#### 実行スケジュール（残 25 日）

| 期間 | WP | 具体的実施内容・完了ゲート |
|---|---|---|
| **12/10 〜 12/14** | **WP1: ブランチ整理・ブラインド採点・esa 報告・Go 確定** | ① 4 ブランチ棚卸しと VisNotes 投稿用統合ブランチ設計（既存 `paper/`・原本非破壊）。<br>② `results/experiments/visnotes_ab_comparison_01/gallery/blind_review/` 12 枚の人間ブラインド採点実施。<br>③ `visnotes_ab_comparison_01` の結果を esa 投稿（`## 結論と今後の展望` 必須）＋リモート push。<br>④ `paper/` 取り込み範囲（`Masuta-Sep` 維持＋`masuta_from_csv` 来歴注記、WP3–WP6 図版刷新、§6 4 レジーム追記）を確定（6.0p 厳守）。 |
| **12/15 〜 12/22** | **WP2: VisNotes 6p 最終稿・図版・1 分動画同期** | ① 確定範囲のみ `paper/sections/` と Fig. 1–5 / Table 1–2 を更新。<br>② PCS 実画面で補足動画サイズ上限と単/二重盲検規定を確認し、必要なら `paper/video/visnotes_supplemental_1min.mp4`（43.44 MiB）を再エンコード。<br>③ `pdflatex + bibtex` で Overfull 0・6.0p 厳守ビルド検証。 |
| **12/23 〜 12/28** | **WP3: 模擬査読・全数値突合・二重盲検監査** | ① 査読リスク監査（Qu 2017 §6 差分、Munzner 3D 遮蔽批判反論、`B0` 縮小チート含む公平比較、R3/R4 限界の誠実性）。<br>② 本文・表・図・動画字幕の全数値と凍結 JSON の 100% 突合。<br>③ 匿名化監査（著者名・`vdslab`・ローカルパス・`masuta.csv` 実名漏洩ゼロ）。 |
| **12/29 〜 01/03** | **WP4: 最終推敲・PCS 投稿完了** | ① 英語表現・図版視認性・匿名化補足資材の最終確認。<br>② **2027-01-03 中に PCS 投稿完了**（締切 01-04 23:59 AoE に対し 24h バッファ）。 |

---

### Stage 2（中長期：2027-01-05 → 2027-03 / 04）：面積公平・トポロジ対応 2.5D ノード配置共最適化（`Co-Opt v3`）

- **投稿先候補**: **IEEE VIS 2027 Full Papers（例年 3 月末締切）/ Short Papers（例年 4 月末締切）または IEEE TVCG**（先行検証が高速完走すれば EuroVis 2027 Short Papers 2 月中旬も選択肢）。
- **仮題案**: *Scale-Fair and Topology-Aware Node Placement for 2.5D Layered Polygon Hypergraphs*
- **先行研究ライブラリ拡充**（先行研究ライブラリ `先行研究/AGENT.md` 準拠）: Stage 2 冒頭で未収録の **Stress Majorization（Gansner et al., GD 2004）**・**Overlap Removal（Dwyer et al., VPSC/PRISM 2006）** を PDF/Markdown 収録し `先行研究/文献一覧.md` を更新する。

#### 4 つの研究柱（RQ と技術設計）

1. **柱 1：面積公平性（Scale-Fairness）評価規約とエネルギー再設計**（RQ-S2-1）
   - `experiments/free_xy_coopt_01/metrics_and_bounds.py` に相似不変指標（`fill`, `med_area/diag^2`, `p10_area/diag^2`, `min_area/diag^2`, `med_len/diag`, 最小視認面積違反数）と **等面積予算マッチング比較（`B0_fair` 含む）** を導入し、`B0_sfdp_4dir` と `CoOpt` 双方の豆粒縮小チートを排除する。
   - `native/coopt_25d_kernel.cpp` に **二段制御の対称対数面積保存エネルギー** $\sum_e w_{\mathrm{area}}(\log(A_e / A_e^*))^2$（サブリニア目標面積 $A_e^* \propto k_e^{2\beta},\ \beta \in [0.25, 0.35]$ により小面の豆粒化防止と大次数面の XY–Z パラドックス膨張抑止を両立）＋厳格下限バリアを導入し、`E_scale` の `2.4:1.2` 非対称・`kRLimit=0.78` 内向き引力を充填密度正則化（`fill ∈ [0.5, 1.8]`）へ置換する。

2. **柱 2：XY–Z パラドックスを再発させない多段階初期化（`multilevel_init v2`）**（RQ-S2-2）
   - **絶対スケールと相対配置の分離（Core-Aware Packing）**: `target_span=core_span` による絶対圧縮を廃止し、密コアの面総面積に応じた領域を展開した上で外れ枝を周辺パッキングする。
   - **サブリニア目標半径**: 大次数面（$k_e \ge 20$）の膨張を $r_e^* \propto k_e^{\beta}\ (\beta \in [0.25, 0.35])$＋非凸/星型コンパクト配置で抑え、`0-shared` 爆発（esa [#9193](https://vdslab.esa.io/posts/9193) 課題 4 の XY–Z パラドックス）の再発を防ぎつつ小面の飲み込み（`FI`）を初期段階から抑制する。
   - **共有構造 4 区分**: `0-shared`（強い反発＋大次数面外周への小面押し出し）／低面次数ハブ（頂点面次数 $\le 6$）の `1–2 shared`（角度下限付きヒンジ展開）／高面次数ハブ（面次数 $> 6$）の `1–2 shared` と `≥3 shared`（無理な XY 展開による針状劣化を避け Z 層分離へ委譲）。
   - **適応的初期化ゲート**: 入力の `0-shared` 比率と $K / \omega_{\mathrm{topo}}$ 比から R1（疎・準平面）を自動判定し、from-scratch 膨張劣化を根絶する。

3. **柱 3：大域 2.5D Layer-Aware Stress Majorization ＋ 局所 Scale-Fair L-BFGS 共最適化（`Co-Opt v3`）**（RQ-S2-3）
   - 暫定層割り当て $z$ と連動し、同層・近傍層の `0-shared` ペア（特に大次数面と被包摂小面）の理想距離を拡大・異層の共有頂点距離を保持する **Layer-Aware 2.5D Stress Majorization** を大域フェーズとして導入し、連続 L-BFGS のトポロジカル局所解を突破する。
   - 局所仕上げに柱 1 の Scale-Fair C++17 L-BFGS＋C1 4-Dir Z-SA を適用し、`is_medium_graph`/`is_large_graph` の固定反復クランプを収束判定＋時間予算制御へ刷新する。
   - **段階的 Go/No-Go 定量目標**:
     - **R4（`masuta_from_csv` & `cleaned_masuta_separated`）**: `fill ∈ [0.8, 2.0]`・`Out.Exp <= 3.0x` を維持したまま、`0-shared` を **50% 以上削減**し、**第 1 目標 $K \le 28$・理想目標 $K \le 22\text{–}25$**（`B1_l05_l1` の `K=37` を明確突破）。
     - **R3（`dblp_tpami_2020`, `marseille_fixed`）**: `med_area/diag^2`・`p10_area/diag^2` 下限保証の **面積公平条件**で `B0_sfdp_4dir`（および `B0_fair`）に対し $(K, B, P, \text{FP4}_{\text{core}}, \text{FI}, \text{Reg})$ の明確なパレート優位。
     - **R1（`dblp_tpami`, `dblp_tor_2020`）**: 劣化ゼロ（`B1_l05_l1` 同等以上）。
     - **健全性・速度**: 独立 `STRtree` 違反 `0`、自己交差 `0`、`dblp_tpami_2020` `solve_s <= 10s`。

4. **柱 4：「第 2 の壁」の視覚設計 ＋ 4 条件人間被験者実験**（RQ-S2-4）
   - 大次数面（$k \ge 20$）の輪郭強調・低不透明度塗り・1-hop Accordion・Z-Slice/Ghost・貫通リングの併用設計を検証。
   - 既設 `experiments/free_xy_coopt_01/study/`（4×4 ウィリアムズ・ラテン方格）を **① 2D Polygon / ② Sequential (`B0_sfdp_4dir`) / ③ Fixed-XY 2.5D (`A1`/`B1`) / ④ Scale-Fair `Co-Opt v3`** へ更新し、倫理審査・パイロット（$N=3\text{–}4$）・本実験（$N=16\text{–}24$）・統計解析を実施する。

#### Stage 2 実行スケジュール（2027-01-05 〜 2027-03-31）

| フェーズ | 時期目安 | 実験 ID 案・実施内容 | 完了ゲート |
|---|---|---|---|
| **S2-Phase 1** | 01/05 〜 01/18 | `exp_scale_fair_audit_01`：先行研究追加収録（Stress Majorization / Overlap Removal）＋ Scale-Fair 評価規約導入＋既存全手法（`B0` 含む）等面積再評価（esa 報告）。 | 全 8–10 データで相似不変面積分布・等面積比較表が完成し、`B0` 縮小チートを定量実証。 |
| **S2-Phase 2** | 01/19 〜 02/10 | `exp_coopt_v3_node_layout_01`：`multilevel_init v2`＋2.5D Layer-Aware Stress Majorization＋Scale-Fair C++17 L-BFGS 実装・アブレーション（esa 報告）。 | `masuta` `0-sh -50%+`・$K \le 28$（理想 $\le 25$）・`fill <= 2.0`、R3 面積公平で `B0` 超え、R1 劣化 0、違反 0。 |
| **S2-Phase 3** | 02/11 〜 03/05 | `exp_reader_study_v3_01`：4 条件読者評価の設問更新・倫理手続・パイロット・本計測（$N=16\text{–}24$）・統計解析（esa 報告）。 | 精度・応答時間・NASA-TLX 統計解析完了・再現ログ保存。 |
| **S2-Phase 4** | 03/06 〜 03/31 | フル論文（`paper_free_xy/` 改訂版、9–10p IEEE VIS / TVCG 形式）執筆・図版刷新・模擬査読・投稿。 | 全数値 0 mismatch・独立 QA PASS・投稿完了。 |

---

## 3. 代替案比較

| 選択肢 | 概要 | メリット | リスク |
|---|---|---|---|
| **案 1（推奨）：2 段階トラック** | 12/10–01/03 は Stage 1（VisNotes 1/4 投稿）を完遂し、01/05 から Stage 2（Scale-Fair `Co-Opt v3`＋被験者実験）へ移行。 | 完成済みの VisNotes 資産を確実に論文化でき、2 本が「XY 固定＋適用境界」→「面積公平な大域ノード配置共最適化」と綺麗に連続する。 | 残り 25 日間は VisNotes 仕上げに集中する規律が必要。 |
| **案 2：VisNotes 見送り・Stage 2 全振り** | 12/11 から即座に `exp_scale_fair_audit_01`・`Co-Opt v3` 実装に着手し、EuroVis Short（2 月中旬）または IEEE VIS Full（3 月末）を狙う。 | ノード配置最適化・面積公平性へ即着手できる。 | 6p PDF＋1 分動画まで完成した VisNotes 資産の機会損失が大きい。 |
| **案 3：Stage 1 最小凍結投稿＋S2-Phase 1 先行** | 既存 `paper/`（12/04 版）は §6 適用境界追記＋模擬査読の最小修正で 1/4 投稿し、12 月下旬に並行して S2-Phase 1 の評価指標設計のみ先行着手。 | VisNotes の退行リスクを最小化しつつ、1 月初旬の Stage 2 立ち上がりを加速できる。 | 並行タスクによる注意分散リスク。 |

---

## 4. 着手前に確定したい意思決定事項（5 点）

1. **トラック選択**: 案 1（2 段階トラック・推奨）／案 2（Stage 2 全振り）／案 3（Stage 1 最小凍結＋S2 設計先行）のいずれを採るか。
2. **Stage 1（VisNotes 6p）への 12/06–12/10 成果の取り込み範囲**: `paper/` に `B1_l05_l1`・WP3–WP6 描画刷新・4 レジーム適用境界をどこまで反映するか（6.0p 厳守・12/14 最終確定）。
3. **`masuta.csv` の公開可否とデータ来歴統一**（esa [#9193](https://vdslab.esa.io/posts/9193) 来の未決事項）: 病理免疫染色データ `masuta.csv` 原本・実名の公開可否（非公開なら匿名 ID `V_i / E_j` 維持）、および Stage 1 論文で `Masuta-Sep`（`original.json` アンカー継承）を維持するか `masuta_from_csv`（単独生成）へ統一するか。
4. **4 ブランチの整理・統合方針**: `main`・`exp/visnotes-visual-refresh-01`・`exp/coopt-25d-v2-01`・`exp/visnotes-ab-comparison-01` を Stage 1 用・Stage 2 用でどう整理・push・PR 化するか。
5. **Stage 2 の被験者実験体制と投稿先優先度**: $N=16\text{–}24$ の被験者確保・倫理審査の見通し、および EuroVis Short（2 月）vs IEEE VIS Full/Short（3–4 月）vs TVCG の優先順位。

---

## 5. 確認済み事項・未検証事項（`AGENTS.md` 準拠）

- **確認済み**: `AGENTS.md`、esa [#9193](https://vdslab.esa.io/posts/9193)・[#9352](https://vdslab.esa.io/posts/9352)・[#9423](https://vdslab.esa.io/posts/9423)・[#9447](https://vdslab.esa.io/posts/9447)、PacificVis 2027 VisNotes 公式日程、4 ブランチ構成、`visnotes_ab_comparison_01` 全 8 データ × 4 条件の正規化面積検算、`masuta_from_csv` の共有グラフ下界検算、`native/coopt_25d_kernel.cpp` (L2297–L2362) の実コード監査、リポジトリ無改変確認。
- **未検証（次フェーズで要確認）**:
  1. PCS 投稿フォーム実画面上の補足動画サイズ上限および単/二重盲検チェック細則。
  2. `masuta` の面積公平制約下における Layer-Aware 2.5D Stress Majorization の実効到達層数 $K^*$（S2-Phase 2 パイロットで実測）。
  3. 面積予算マッチング版 `B0_fair` の実測挙動（S2-Phase 1 で実測）。
  4. `results/experiments/visnotes_ab_comparison_01/gallery/blind_review/` 12 枚の人間ブラインド視覚採点。
  5. `exp/visnotes-visual-refresh-01`（`840574e`）と `paper/`（`44a9421`）の図版個別突合。

---

## 結論と今後の展望

本計画の一次データ・実コード監査により、① R3 で見かけ上の大幅削減を達成した対照群 `B0_sfdp_4dir` 自身が最大 `1/8.1` の極端なポリゴン豆粒縮小を起こしており、現行 `Co-Opt v2` にも非対称 `E_scale` と内向き引力による縮小バイアスが内在すること、② `masuta.csv` の高層性には大域ノード配置で突破可能な「第 1 の壁（`0-shared` 51%・包摂 `FI`）」と位相・幾何制約が支配する「第 2 の壁（$\omega(G_{\ge 3})=10$・単一頂点面次数 24）」の 2 層構造があることが明確になった。

今後はまず **Stage 1（2026-12-10 〜 2027-01-03）** として、既に全 5 基準 `GO` の VisNotes 6 ページ資産に `visnotes_ab_comparison_01` の 4 レジーム適用境界と描画刷新成果を整理統合し、ブラインド視覚採点・全数値突合・二重盲検監査を経て PacificVis 2027 VisNotes への投稿を確実に完了する。続いて **Stage 2（2027-01-05 〜 2027-03-31）** として、先行研究ライブラリへの Stress Majorization / Overlap Removal 収録を起点に、等面積（Scale-Fair）評価規約、サブリニア目標面積＋対称対数面積保存エネルギー、Core-Aware `multilevel_init v2`、2.5D Layer-Aware Stress Majorization、および 4 条件人間被験者実験を順に完遂し、IEEE VIS / TVCG フル論文へ結実させる。
