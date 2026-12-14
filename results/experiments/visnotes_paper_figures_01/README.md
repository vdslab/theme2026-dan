# PacificVis 2027 VisNotes 論文用ビューア画像・UI 整理まとめ

> **前提**: すべて公開ベンチマーク（`dblp_tpami`, `dblp_tvcg`, `dblp_tvcg_c2_repaired`, `dblp_thms_2023`, `marseille_fixed`）のみを使用。未公開データ（`masuta.csv`）および本編外の Free-XY（Mode B）は一切含まない。

---

## 1. 先行研究・PacificVis VisNotes 採択論文の図表調査からの設計指針

### 参照した採択論文・先行研究（PDF・Markdown 照合済み）
- **PacificVis VisNotes 採択論文（2024–2026、手法論文系）**:
  - Misue (PacificVis 2024) / Yoshizaki & Onoue (PacificVis 2026 VisNotes) — 既存レイアウト vs 提案レイアウトのクロームレス並列対比＋定量グラフ（ビューア UI 全体画像は未使用）。
  - Meidiana, Hong & Jing (PacificVis 2025 VisNotes) / Li, Hong & Meidiana (PacificVis 2026 VisNotes Honorable Mention) — 枠組み図＋クロームレス比較描画レイアウト＋定量表・チャート（UI 全体画像は未使用）。
- **直接先行研究（先行研究ライブラリ PDF 照合）**:
  - **Qu et al. (SIGGRAPH Asia 2017 Vis, `PDF/7.pdf` Fig. 1(a)–(d))** — 白背景・UI クロームなし・上部タイトル焼き込みなしの 4 連パネル（2D グラフ → 2D ポリゴン → 2.5D 平行平面 → 半透明/不透明切替）、下部に簡潔な `(a)`–`(d)` のみを配置し詳細説明は `\caption{}` に記載。論文全体を通して UI スクリーンショットなし。
  - **Qu et al. (IEEE TVCG 2022, `PDF/1.pdf` Fig. 1, 10–14)** — 白背景・同一スケールでの Primal/Dual および手法間比較のみ（UI スクリーンショットなし）。
  - **Oliver et al. (IEEE TVCG 2024 `PDF/5.pdf` Fig. 1, 10 / 2025 `PDF/6.pdf` Fig. 1, 8)** — 同一公開データ（DBLP TVCG, Marseilles High School）を 3 連パネルで対比し、各パネル下に短い 1 行サブラベルのみを配置（本編に自ツール UI スクリーンショットなし）。
  - **Feyer et al. (IEEE TVCG 2024 `PDF/23.pdf`)** / **Di Bartolomeo et al. (IEEE TVCG 2022 `PDF/38.pdf`)** — 評価用の描画比較はクロームレス白背景と定量チャートで構成。

### 本論文への適用原則
1. **IEEE VGTC / PacificVis 準拠の無装飾フォーマット**: 図上部に PowerPoint 風の見出し・長文サブタイトルを焼き込まず、全パネル下に簡潔な `(a) ...` ラベル＋一次データ検証済みの最小指標値のみを配置し、詳細説明は LaTeX `\caption{}` へ委ねる。
2. **論文本文はクロームレス図（3× DPR）＋定量グラフのみで構成**: 直接先行研究およびレイアウト手法系 VisNotes 論文に揃え、ビューア UI 全体のスクリーンショットは論文本文に含めない。
3. **ビューア UI の提示先**: 整理したオフライン WebGL ビューアの同期 2 画面比較やインタラクション（スライダ・ハブ切替等）は **補足動画（Supplemental Video）** で示す。
4. **数値の自動裏取り**: `compose_paper_figures.py` が `summary.json` / `c3_counterfactual.json` を直接読み込み、描画対象（例：`seed-0`）と 5 シード集計値を厳密区別して転記ミスを構造的に防止する。

---

## 2. ビューア（`viewer_visnotes.html` / `viewer_visnotes.js`）から削減・整理した UI 一覧

| 削除・整理した UI 要素 | 理由 | URL パラメータ互換 |
| --- | --- | --- |
| `2.5D 最適化モード` セクション全体（`Mode A`, `Mode B · 自由 XY`, `Mode A vs B 比較`, `比較プリセット`, `読込`, `変位・整合ヒント`, `A/B 差分・メンタルマップ` パネル, ペインの `Mode A/B` バッジ）＋関連デッドコード一式 | Free-XY（Mode B）は本編外（Discussion へ移動）。サイドバー最上部を占有し主題と矛盾していたため HTML・JS・I18N から完全削除。 | 廃止 |
| 各ペインヘッダの `描画` ドロップダウン（`#style-a`, `#style-b`） | サイドバーの `表示モード` と機能重複しヘッダを煩雑にしていたため削除。 | `?style=fill\|focus\|outline` |
| `輪郭強調`（`outline`）モードボタン | `2.5D 全体` と `1-hop Focus` の 2 択で十分なため削除。 | `?style=outline` |
| 6 個の補助・デバッグ用チェックボックス（`X-ray 透視`, `2.5D 手掛かり`, `不透明スラブ`, `角丸め (10%)`, `上位ハブ柱`, `匿名化`） | 既定値で十分な項目や論文特殊撮影・非公開データ専用項目を通常 UI から排除。 | `?xray=1`, `?cues=0`, `?opaque=1`, `?fillet=1`, `?hubpillars=0`, `?anonymize=1` |
| 仰角の中間プリセット（`60°`, `75°`）および `フレーミング` ドロップダウン（`全体` / `主コア`） | `2.5D (35°)` と `Top (2D)` の 2 択＋C1 の 4 方位（`45°/135°/225°/315°`）に集約。 | `?el=<deg>`, `?framing=core` |
| 上部ヘッダの `テーマ`（ライト/ダーク）ドロップダウン | 論文・学術用途のライトテーマを標準としヘッダを簡素化。 | `?theme=dark` |
| 空ステータスバーの固定空白帯・未選択時用凡例の常時表示・`#node-details` の所属辺二重リスト | 1440×840 画面で見切れと縦スクロールバーを招き、Focus モード中に無関係な `Edge cardinality (idle)` が居座っていたため、状態連動凡例・空時非表示・Layout A/B コンパクトスパン比較＋折り畳み詳細へ整理。 | 自動最適化 |

### 残した必須 UI（すべて論文 C1・C3 に対応）
- **ヘッダ**: `配置 A を開く` / `配置 B を開く` /（比較時のみ `配置 B を閉じる`）/ `視点を戻す` / `1-hop 拡大` / `言語 (日本語 / English)`
- **サイドバー（4 セクション）**:
  1. **表示モード**: `2.5D 全体` / `1-hop Focus` ＋ C3 診断チップ 2 種（`貫通リング` 既定 ON、`Z 帯ゴースト`）
  2. **視点**: `2.5D (35°)` / `Top (2D)` ＋ C1 の 4 方位プリセット（`45°`, `135°`, `225°`, `315°`）
  3. **レイヤー**: `下限`・`上限`・`全範囲`（1 行集約）、`層の間隔`、`Focus 帯 Z 展開`（Accordion）
  4. **頂点を追跡**: 検索・選択リスト・`解除`・Layout A/B 1 行スパン比較サマリ＋折り畳み所属辺リスト
- **新設（補足動画・比較撮影用）**: `?label_a=...&label_b=...` によるペイン表示名指定。

---

## 3. 撮影した論文用画像一覧（公開データ限定・クロームレス IEEE VGTC 形式）

### 合成済み論文図（`composed/` に PNG 300 DPI と PDF を出力、全 6 種）

| 出力ファイル（`composed/`） | 対応章・用途 | 使用データ・検証済み条件 |
| --- | --- | --- |
| `fig1_teaser_dblp_v68.{png,pdf}` | **Fig. 1（Teaser 第一候補）** — 2D 平面 → 貪欲 2.5D（3 貫通リング）→ 提案 2.5D（スパン 6→1 [-83%]・貫通 0）→ Accordion 2.2×・Opaque Slabs | `dblp_tvcg_c2_repaired` Hub `V68 (N. Henry Riche)`（7 focus + 92 ctx, `seed-0`） |
| `fig1_alt_teaser_dblp_v103.{png,pdf}` | **Fig. 1 代替 / §4.4 事例** — 入力 XY 完全無改変での 2D → 貪欲（Span 9, 1-hop $P=24$）→ 提案（Span 4, 1-hop $P=6$）→ Accordion 2.0× | `dblp_tvcg` Hub `V103 (Min Chen)`（12 focus + 75 ctx, `seed-0`＝5シード中央値 $B=402, P=19$ と完全一致） |
| `fig_viewpoint_4dir_comparison.{png,pdf}` | **§4.2（4方位対称投影 vs 単視点過適合・ハイブリッド図）** — 左: 5 シード中央値＋min–max 帯の 4 方位 FP プロファイル、右: `seed-0` 実ビューア 2×2（実測 FP `534/731` vs `580/640` 厳密一致） | `dblp_tvcg`（`base_3d`, `proj35_single_w05`, `proj35_4dir_w10`, `el=35°`） |
| `fig_c2_safe_repair_visual.{png,pdf}` | **§4.3（C2 安全局所 XY 修復の視覚比較）** — 修復前後の Top-Down 2D ポリゴン形状比較（`ΔC=0, ΔK=0`, 正多角形比 `3.41→1.98`） | `dblp_tvcg` vs `dblp_tvcg_c2_repaired`（Hub `V68`, `el=90°`） |
| `fig_c3_diagnostics_zghost_hubswitch.{png,pdf}` | **§3.4 / §4.4（C3 診断機能）** — `Z-Slice Ghost`（`L2–L4` スライスで `L1, L5` Focus 面がゴースト化）およびハブ切替 `V103 (Min Chen)` → `V48 (Kwan-Liu Ma)`（63 共有辺：独立再彩色 `34.9%`・最大跳躍 5 層に対し Global-Z `100%`・0 層） | `dblp_tvcg`（`proj35_4dir_w10/seed-0`） |
| `fig_density_spectrum_gallery.{png,pdf}` | **§4.5 Discussion（適用境界ギャラリー）** — 疎〜極密集 4 公開データの全体 2.5D 俯瞰（$K=3, 10, 17, 34$） | `dblp_tpami`, `dblp_tvcg`, `dblp_thms_2023`, `marseille_fixed` |

### 個別生キャプチャ（`raw/` に 20 枚、すべて 3× DPR クロームレス）
LaTeX 上で個別にサブ図（`\subcaptionbox` 等）を組む場合は `raw/` 内の 20 枚の PNG をそのまま利用可能。撮影設定は `capture_manifest.json` に完全記録。なお、ビューア UI の全体画面や同期操作デモは論文本文には載せず、補足動画（Supplemental Video）で紹介する方針。
