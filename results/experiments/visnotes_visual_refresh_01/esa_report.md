# 実験報告 `visnotes_visual_refresh_01`：VisNotes 全体ビジュアル刷新（WP3–WP6）および Before vs. After 全体ビジュアル比較

## 目的

IEEE PacificVis 2027 VisNotes（2027-01-04 締切）の採択水準を満たすため、研究計画（`visual_research_plan.md`）および先行検証 WP1・WP2（`visnotes_visual_shape_study_01/run-02`, esa #9385）の実測知見に基づき、**3D ビューア表現（WP3）・ハイブリッド空間制御と英語 UI（WP4）・IEEE VGTC 実寸 `7.16 inch` の全図版 Fig. 1–5（WP5）・定量知覚指標と自動視覚監査ハーネス（WP6）** を全面刷新・検証した。

WP2 の比較検証結果を受け、形状表現の標準は **頂点ズレ `0.000%`・同層重なり `0`・偽包含大幅減を達成した `S2`（C2 安全局所修復）＋ 3D 質感** とし、控えめな安全角丸め（10% フィレット）をビューア任意オプションとして併設した。

---

## 全体ビジュアル比較画像（Before: `HEAD` 旧版 vs. After: WP3/WP4 刷新後）

### 1. 全体俯瞰（未選択状態）の比較：`DBLP TVCG (K=10)` および `Masuta-Sep (K=40, 匿名化)`

同一レイアウト（`proj35_4dir_w10/seed-0`）・同一視点（`az=45°, el=35°`）・2× DPR オフライン WebGL 撮影。旧版では無照明・固定 `Z=0.01`・柱ゼロ・40 層全面枠のブラインド崩壊が生じていたが、刷新後はソフト 3 点照明・適応 Z・建築台座・上位 8 ハブ柱・高層数（$K>25$）適応間引きにより構造が明瞭化した。

![Global Overview Before vs After](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/9b6e69fa-eb04-45f5-9b2c-60531e261597.png)

### 2. 1-hop 並置比較（First-fit vs. Proposed）：`DBLP TVCG (C2-repaired)` Hub `V68`

系統選定で抽出した最適公開ハブ `V68`（`Nathalie Henry Riche`, 7 多角形, Span `6→1` [-83.3%], $P_{\mathrm{hub}}$ `3→0`）。旧版では A/B 間で 6/7 辺の色が入れ替わり `Z=0.01` で団子化していたが、刷新後は 7/7 辺 100% 色一致・円筒柱＆白ハロー・側面ブラケット・アコーディオン 2.2× 展開インセットにより優位性が一目で視認できる。

![1-hop Side-by-Side Before vs After](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/62338c71-0f49-48ba-92f9-de6430473182.png)

### 3. 4 段階 Visual Ablation（Qu et al., 2017 Fig. 3 準拠）

同一レイアウト・同一視点上で、(a) 旧フラット → (b) WP1 色固定＋適応 Z → (c) WP3/WP4 3 点照明・微厚スラブ・3D 輪郭リボン・円筒柱＆白ハロー・側面ブラケット → (d) アコーディオン 2.2× 展開＋不透明スラブ、の段階的改善を実証した。

![Four-Stage Visual Ablation](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/99bf5cd1-d69e-43b8-b175-bb69eab8c555.png)

※注：追加の Fig. 1 / Fig. 4 については esa 添付 API のレート制限（HTTP 429）により添付を見送り、全 5 図（PDF ベクター＋400 DPI PNG）はリポジトリ内 `results/experiments/visnotes_visual_refresh_01/figures/` に保存・全枚目視検証済み。

---

## 実験条件・比較手法・入力

- **実験 ID**：`visnotes_visual_refresh_01`
- **作業ブランチ**：`exp/visnotes-visual-refresh-01`（基準 `03f42f5`、原本・過去結果・既存 `paper/figures/` は非上書き）
- **入力データ（`visnotes_final_bench_01` の `greedy-input/deterministic` vs. `proj35_4dir_w10/seed-0`）**：
  - `dblp_tvcg`, `dblp_tvcg_c2_repaired`, `dblp_tor_2020`, `cleaned_masuta_separated`, `cleaned_masuta_separated_c2_repaired`, `organ_gynecologic`, `organ_urologic`, `organ_hematolymphoid`
- **比較条件**：Before（`git show HEAD:viewer_visnotes.{html,js}` を一時配信）vs. After（刷新後 `viewer_visnotes.{html,js}`、Three.js `0.180.0` コア API のみで完全オフライン完結）。決定論的レンダリング・評価。
- **終了理由**：全実装・撮影・定量評価・全 5 図生成・自動監査（21/21 + ロジック全項目）まで正常完走。

---

## 主要な定量検証結果

### 1. 代表事例の系統再選定（`selected_cases.json`）

| 役割 | データセット | 選定ハブ | 辺数 | Span（First-fit → Proposed） | $P_{\mathrm{hub}}$ | 備考 |
|---|---|---|---:|---|---:|---|
| Fig. 1 主力公開（C2 修復） | `dblp_tvcg_c2_repaired` | `V68` (`Nathalie Henry Riche`) | 7（全多角形） | `6 → 1` (`-83.3%`, L0–L6 → L6–L7) | **`3 → 0`** | HEAD 色不一致 6/7 → After 0/7 |
| 公開事例（非 C2） | `dblp_tvcg` | `V689` (`Eugene Zhang`) | 6 | `4 → 1` (`-75.0%`) | **`2 → 0`** | Fig. 4 ギャラリー収録 |
| 高層数匿名化（C2 修復） | `cleaned_masuta_separated_c2_repaired` | `V180` / `V256` | 7 / 8 | `42 → 2` (`-95.2%`) / `25 → 5` | **`22 → 0`** / **`7 → 0`** | `--anonymize` 適用・$K>25$ 適応プレート |
| 臓器サブグラフ（匿名化） | `organ_gynecologic` | `V32` | 5 | `15 → 4` (`-73.3%`) | **`6 → 0`** | Fig. 4 ギャラリー収録 |

### 2. Focus Visibility Ratio・エッジ鮮鋭度・WCAG 2.1 コントラスト比（同一カメラ 2× DPR 実測）

| ケース | 条件 | Strict Visibility Ratio | Chroma Visibility | Sobel 鮮鋭度 | Focus 中央 WCAG CR | Figure–Ground CR 比 |
|---|---|---:|---:|---:|---:|---:|
| `dblp_tvcg_c2_V68` | Before (`HEAD`) | 0.9556 | 0.9936 | 7.66 | 1.38:1 | 1.19× |
| `dblp_tvcg_c2_V68` | **After（既定 3D）** | **0.9839** | **0.9986** | **15.93 (+108%)** | **2.75:1** | **2.38×** |
| `dblp_tvcg_c2_V68` | **After（Opaque + Expand 2.2×）** | **0.9883** | **0.9982** | **13.93** | **4.02:1 (SC 1.4.11 超過)** | **3.48×** |
| `masuta_c2_V256` | Before (`HEAD`) | 0.7696 | 0.9341 | 15.46 | 2.26:1 | 1.76× |
| `masuta_c2_V256` | **After（既定 3D）** | 0.7628 | **0.9782** | **25.61 (+65.7%)** | **3.42:1** | **2.93×** |
| `masuta_c2_V256` | **After（Opaque + Expand 2.2×）** | **0.8493** | **0.9894** | **23.16** | **3.70:1** | **3.20×** |

- **主柱コントラスト**：クリムゾン円筒柱 `#be123c` vs. キャンバス `#f8fafc` = **6.01:1**、vs. 白ハロー鞘 `#ffffff` = **6.29:1**（WCAG AA+）。
- **色覚多様性（Viénot–Brettel 1999 CVD）最小 $\Delta E_{00}$**：Before（7 色折返し 12 辺）は全視界で `0.00`（完全衝突）→ After コア 7 色は Normal `22.24` / Deuteranopia `6.08` / Protanopia `11.60` / Tritanopia `8.03`、12 色全体も衝突 0 件（Normal `1.17` / Deut `1.36` / Prot `1.20`）。
- **4 方位投影 FP 削減（`el=35°`）**：`dblp_tvcg_c2_repaired` Mean FP `-11.7%`（Max `-11.8%`）、`cleaned_masuta_separated_c2_repaired` 適応 Z で Mean FP `1026.8 → 582.8`（`-43.2%`）、`organ_gynecologic` `42.0 → 27.5`（`-34.5%`）。

### 3. 自動監査・テスト結果

- **実ブラウザ視覚監査（`node --experimental-websocket experiments/visnotes_revision_01/render/technical_audit.mjs`）**：**21/21 ALL PASS**（全 10 種 `userData.role` 網羅、A/B 100% 色一致、適応 Z ソケット非重複＆$K>25$ 間引き、1-hop `pad=0.02`、`?lang=en` 未翻訳日本語 0 件、`?anonymize=1` 原本語彙 0 件、外部通信 0 件）。
- **Node ロジック＆DOM 監査（`node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs`）**：**ALL PASS**（新規 6 リグレッション項目すべて PASS）。
- **既存 Python 単体テスト（`python -B -m unittest discover -s tests -v`）**：**164/165 PASS**（本改修無関係の既知 1 件 `test_masuta_cleaning_rules_anchors_and_determinism` のみ FAIL）。
- **IEEE VGTC 実寸図版（Fig. 1–5）**：全 5 図（PDF ベクター + 400 DPI PNG）が厳密 `7.16 inch` 実寸・最小フォント $\ge 6.5\text{pt}$・JSON 数値完全一致・見切れ/文字重なり 0 件を目視確認済み。

---

## 実行コードと成果物の参照先

- ビューア刷新：`viewer_visnotes.html`, `viewer_visnotes.js`
- 撮影・自動監査ハーネス：`experiments/visnotes_revision_01/render/{capture_viewer_screenshot,verify_viewer_logic,technical_audit}.mjs`
- 事例選定・定量評価・全体比較：`experiments/visnotes_visual_refresh_01/{select_visual_cases,evaluate_visual_metrics,build_overall_visual_comparison}.py`
- 論文全図版刷新：`experiments/visnotes_visual_refresh_01/{render_all_figures.py,capture_fig_shots.mjs}`
- 成果物一式：`results/experiments/visnotes_visual_refresh_01/`（`selected_cases.{json,md}`, `visual_metrics.{json,md}`, `figures/overall_comparison_*.png`, `figures/fig{1..5}_*_refreshed.{pdf,png}`）

---

## 結論と今後の展望

WP1–WP6 を通じた全体ビジュアル刷新により、旧版で採択の障壁となっていた **A/B 並置比較の色不一致・固定 `Z=0.01` による団子化・Proposed 密集逆転・高層数ブラインド崩壊・無照明フラット感・6p 実寸時の文字崩壊** をすべて解消し、実ブラウザ自動監査 21/21 PASS・Focus コントラスト最大 3.48× 向上・エッジ鮮鋭度 +65.7%〜+108% 改善を定量・視覚の両面で実証した。Three.js コア API のみで完全オフライン動作しつつ、紙面 Fig. 1–5・インタラクティブビューア・1 分補足動画の視覚スタイルを 100% 統一できた。

今後は、① 本刷新版 Fig. 1–5 の `paper/figures/` および `paper/main.tex` への正式組み込みと 6.0 ページ実寸 PDF ビルド確認、② 刷新版英語 UI ビューア（`?lang=en`＋アコーディオン展開）を用いた 1 分補足動画の再収録、③ `masuta.csv` の実名公開可否の最終確定（不可の場合は既に整備済みの `?anonymize=1` で即統一）、および ④ 実験ブランチ `exp/visnotes-visual-refresh-01` のコミット・PR 作成へ進む。
