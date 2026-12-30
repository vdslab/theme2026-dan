# 研究計画 `visnotes_core_readability_01`（中心ポリゴン可読性向上・論文図 2.5× インセット修正・Horizon A/B 計画）

- **実験・計画 ID**: `visnotes_core_readability_01`
- **作成日**: 2026-12-26
- **esa 投稿 URL**: https://vdslab.esa.io/posts/9713（`vdslab` / `ゼミ/大学院/dan`、画像 2 点添付・`esa-mcp` 検証済み）
- **対象会議・締切**: IEEE PacificVis 2027 VisNotes（締切: **`2027-01-04 23:59 AoE`** ＝ `2027-01-05 20:59 JST`、最大 **6 ページ・参考文献込み**）
- **状態**: 調査・計画のみ完了（実装着手前；リポジトリ追跡ファイル・`viewer_visnotes.*`・過去結果非変更）
- **関連先行報告**: `visnotes_fixed_height_final_01` (https://vdslab.esa.io/posts/9706) ／ 承認済み最終統合計画 (https://vdslab.esa.io/posts/9705) ／ `gap_03` (https://vdslab.esa.io/posts/9701), `gap_04` (https://vdslab.esa.io/posts/9702), `gap_05` (https://vdslab.esa.io/posts/9703)
- **確認済み指示・基準資料**:
  - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`（および `research_plan_revision.md`）
  - `.agents/skills/report-experiment-to-esa/SKILL.md`
  - `c:\Users\shink\evico\pacificvis2027-visnotes-dan\AGENTS.md`
  - 先行研究ライブラリ方針（`先行研究/AGENT.md`）
  - `esa #9193` 原文（https://vdslab.esa.io/posts/9193 — 親エージェントが `esa-mcp` 経由で直接照合確認済み：Qu et al. 2017 §6 位置づけ、根付き木撤回、XY–Z パラドックス、データ破損方針と整合。本ワーカーからの再取得は未実施）
- **厳守制約**:
  - 垂直柱 2.5D 同時最適化に限定（斜め柱は保留）
  - 最適化の内部目的は固定高さ `H_ref` 下の `s(K) * B_int(z)`、**論文・主評価指標から総柱長系（`B_phys`, `B_int`, `ink_ratio_35`, `b_unit_h`, `pillar_ink_length_35`）を完全除外**
  - `viewer_visnotes.{html,js}` は凍結（変更しない）
  - `masuta.csv` は論文で使用しない
  - `pacificvis2027-visnotes-dan` では明示指示なしに `git push` / PR 作成しない
  - 既存結果（`visnotes_fixed_height_final_01/` 等）を上書きしない（新実験は専用ブランチで実行）

---

## 1. 計画立案で見つかった重要事実（前段階の診断に対する訂正・新発見）

`DeepInvestigator` による実コード・論文 PDF・全 CSV・36 seed レイアウトの直接検証（および親エージェントによる主要箇所スポットチェック）で、**即座に修正すべき重大バグと新しい知見**が確認された。

| # | 重要発見 | 検証根拠 | 計画への影響 |
| :-: | --- | --- | --- |
| **1** | **論文図の「`2.5×` インセット」が実際は `0.54×–0.55×` の縮小図になっている** | `pacificvis2027-visnotes-dan/scripts/plot_teaser_vertical_colayout.py` (`L60–L165`)・`plot_layering_comparison.py` (`L80–L165`)。`_add_matched_inset` が全高 `H_ref` のまま XY のみ `1/2.5` に切って `0.62×0.70–0.72 in` 枠へ `aspect=equal` 縮小するため、`tpami_2020` で半径 `0.92 pt`（白ハロ `1.13 pt` が半径の `122%`）、`tvcg_2013` で `0.72 pt`（白ハロ `156%`）に潰れている。 | **A-3 最優先修正**（再実験不要）。Z スライス導入で縦横比を直し、**真の `2.5×` 拡大図**に刷新する。 |
| **2** | **5 層 Z スライスは中心コア可視性を劇的に改善する** | 最密 5 層（`az=45°, el=35°`）で `tpami_2020/free`: `0.232→0.592 (+0.360)`、`vispubdata/fixedxy`: `0.496→0.694 (+0.198)`、`tvcg_2013/fixedxy`: `0.228→0.497 (+0.269)`（他帯域でも `0.461–0.848`）。 | 拡大インセットへ `z_band`（5–7 層帯）を適用すれば、**縦横比バグ解消と遮蔽低減の二重効果**が得られる。 |
| **3** | **低仰角 `el=18°` は `cot(18°)/cot(35°) = 2.16×` の高さ伸張と数理的に等価** | `el=18°` で `tpami_2020/free`: `0.433 (+0.201)`、`vispubdata`: `0.758 (+0.262)`、`tvcg_2013`: `0.485 (+0.257)`（代償は `sin(18°)/sin(35°) = 0.54×` の Y 短縮）。 | 「`2.3–3.0× H_ref` 必要」は **`el=35°` 固定時の天井**。Horizon B で仰角×高さの共同設計余地あり。 |
| **4** | **`az=45°` 固定はデータ依存の逆向きバイアスを持つ** | 4 方位 `[45, 135, 225, 315]` `CORE@35°`：`tpami_2020/free` `[0.232, 0.569, 0.441, 0.397]`（`45°` 最悪）、`vispubdata` `[0.496, 0.402, 0.416, 0.320]`（`45°` 最良）、`tvcg_2013` `[0.228, 0.299, 0.261, 0.199]`。 | チェリーピック回避のため論文図は **`az=45°` 標準角維持＋本文で 4 方位レンジ開示**。 |
| **5** | **`vispubdata`・`tvcg_2013` のコア面は実寸 1 pt 前後** | 面積等価半径中央値（論文 main `101 pt/u`）：`vispubdata` `0.69–0.73 pt`（`1.8 in` 換算 `0.89–0.94 pt`）、`tvcg_2013` `1.29–1.31 pt`、`tpami_2020/free` `1.80–1.83 pt`。 | 全層 1 枚図での個別輪郭判別は物理的に困難。スライス拡大との役割分担を論文に明記。 |
| **6** | **`fixedxy` は `greedy` より層偏りを 10 倍以上平坦化済み** | 層負荷（下位 10%/上位 10% `[min,max]`）：`vispubdata` `greedy 141.0/1.2 [1,258]` → `fixedxy 11.2/4.2 [2,58]`、`tvcg_2013` `134.4/2.4 [2,237]` → `13.0/16.0 [8,54]`。`tpami_2020/free` は `uniform 53.3/6.7` → `WF 47.7/8.0`。 | `free` のみ下層重心が残るが WF が悪化させたわけではない。原因帰属を正確に記述。 |
| **7** | **`document.tex` の来歴混在・記述矛盾 4 件（再実験不要で即時修正可）** | ① Teaser（`document.tex` `L39–L40`）の `0.478→0.488` は SA 前 `post`（`seed 0` 最良値）であり `reopt` `0.490` ではない。<br>② `ablation_21_href.csv` / `pareto_tau_18_href.csv` の `source_layout` は `visnotes_goldilocks_bench_01`（旧単一仰角）の再評価。さらに `L261–L263` は `marseille`/`dblp_tvcg` の `wo_starrize`（`+0.0013 / +0.0112`）と `0.0000` 差を未記載。<br>③ `L264` `"matches or improves uniform MVAR@35"` が `dblp_tvcg, tau=0.1`（`0.7653→0.7645`, `-0.0008`）と矛盾。<br>④ `data/viewer-renders/provenance.json` の Fig. 5 撮影元は `goldilocks_bench_01`（`(a)/(b)` `el=18°`, `(c)/(d)` `el=35°`）だが、`scripts/capture_viewer_case_study.py` (`L29`) は `final_01` を指す。 | **A-4 で最優先解消**（Mock PC Review での即 Major 指摘を回避）。 |
| **8** | **`SA P(z)` 回帰 `22/144` の大半は `Blind-2D` 側** | `13/22 (59.1%)` が `blind_goldilocks_2d`（最大 `+62` も `vispubdata/blind_2d/s2`）。採択 `mode_selected` 該当は **`2/36` のみ**（`dblp_tvcg s0: 8→10`, `dblp_thms_2023 s4: 3→7`）。全 `22/22` で `MVAR@35°` は改善。 | Discussion に正確な内訳を明記。 |
| **9** | **全 36 seed `CORE` 集計と `tpami_2020` 逆転の正体** | 中心部崩壊は大規模 3 データ（`tpami_2020`, `vispubdata`, `tvcg_2013`）の全 seed で再現（他 5 データは `CORE=0.731–0.992, SOP_core=0.00–0.08`）。`tpami_2020` の `Blind-2D` `ALL` 勝利は外縁 `OUT` 起因で、**`CORE` では `Free-2.5D` が `3W–1T–1L`（対 `FixedXY` `5/5` 圧勝）**。 | VisNotes Discussion に強力な定量的説明を追加可能。 |
| **10** | **未使用旧図表の残存・公式 CFP 日程** | `figs/` に未使用 16 PDF、`tables/` に未使用 4 `.tex`。CFP 締切 `2027-01-04 23:59 AoE`、通知 `2027-02-04`、Camera-Ready `2027-02-18`、Busan `2027-04-19–22`（single/double-blind 明文と動画容量上限は直接確認が未了）。 | A-0 で誤参照ゼロ確認、A-5 で CFP ブラウザ直接確認。 |

---

## 2. 現状全体ビジュアル比較（検証済み `final_01` ベースライン）

以下は `visnotes_fixed_height_final_01` で検証済みの全体 2.5D 比較画像および描画スタイル Before/After 比較画像である（元保存先 `results/experiments/visnotes_fixed_height_final_01/figures/` から非上書きコピー）。本計画（A-3）では、論文用図の `_add_matched_inset` 縮小バグを解消し、5–7 層 Z スライスを適用した**真の `2.5×` 拡大インセット**とハブ柱細線化を実装する。

### 2.1 `Qu et al. (2017)` → `Before (bench_01, native H)` → `After (final_01, H_ref=0.750)`

![Qu et al. (2017) → Before (bench_01) → After (final_01) 全体2.5D比較](figures/before_after_qu_prev_final_01.png)

### 2.2 同一 `final_01` レイアウトの描画スタイル Before / After

![同一 final_01 レイアウトの描画スタイル Before / After 比較](figures/before_after_render_style_final_01.png)

---

## 3. 全 36 seed 中心コア（`CORE`）vs 外縁（`OUT`）実測サマリ

※`stage1_layouts/` ＋ `post_wf_best`（SA 前）。

| データセット（`mode_selected`） | `n` | `ALL` med | `CORE` med `[min, max]` | `OUT` med | `CORE - OUT` | `SOP_core` |
| --- | :-: | ---: | :---: | ---: | ---: | ---: |
| `dblp_tpami` (`fixedxy`) | 5 | 0.995 | **0.990** `[0.985, 0.991]` | 0.997 | -0.006 | 0.00 |
| `dblp_tor_2020` (`fixedxy`) | 5 | 0.992 | **0.992** `[0.987, 0.995]` | 0.991 | +0.001 | 0.00 |
| `dblp_thms_2023` (`fixedxy`) | 5 | 0.966 | **0.950** `[0.947, 0.951]` | 0.971 | -0.021 | 0.00 |
| `marseille_fixed` (`free`) | 5 | 0.794 | **0.778** `[0.710, 0.799]` | 0.816 | -0.041 | 0.00 |
| `dblp_tvcg` (`fixedxy`) | 5 | 0.800 | **0.731** `[0.720, 0.743]` | 0.824 | -0.094 | 0.08 |
| **`dblp_tpami_2020` (`free`)** | 5 | 0.441 | **0.356** `[0.351, 0.400]` | 0.471 | **-0.117** | **0.77** |
| **`vispubdata_2010_2021_lcc` (`fixedxy`)** | 3 | 0.593 | **0.415** `[0.414, 0.416]` | 0.652 | **-0.237** | **0.74** |
| **`dblp_tvcg_2013_2020` (`fixedxy`)** | 3 | 0.467 | **0.244** `[0.242, 0.244]` | 0.541 | **-0.297** | **0.90** |

### `dblp_tpami_2020` 全 5 seed：`Blind-2D` 逆転の内訳（`post_wf_best`）

| seed | `Blind-2D` (`K`, `ALL`, `CORE`, `OUT`) | `FixedXY` (`K`, `ALL`, `CORE`, `OUT`) | `Free-2.5D` (`K`, `ALL`, `CORE`, `OUT`) | `CORE` 勝敗（`Free` vs `Blind`） |
| :-: | :---: | :---: | :---: | :---: |
| 0 | `42`, `0.466`, `0.322`, `0.515` | `45`, `0.394`, `0.146`, `0.476` | `30`, `0.491`, **`0.400`**, `0.521` | **Free +0.078** |
| 1 | `50`, `0.474`, **`0.370`**, `0.508` | `45`, `0.395`, `0.151`, `0.476` | `40`, `0.430`, `0.351`, `0.456` | Blind +0.019 |
| 2 | `53`, `0.441`, `0.321`, `0.481` | `45`, `0.383`, `0.136`, `0.465` | `33`, `0.465`, **`0.369`**, `0.498` | **Free +0.048** |
| 3 | `58`, `0.447`, `0.355`, `0.478` | `45`, `0.390`, `0.156`, `0.468` | `38`, `0.441`, `0.353`, `0.471` | ほぼ同点 (-0.002) |
| 4 | `45`, `0.470`, `0.337`, `0.514` | `45`, `0.394`, `0.156`, `0.473` | `39`, `0.441`, **`0.356`**, `0.470` | **Free +0.019** |

---

## 4. 二層研究計画（Horizon A：VisNotes 提出 / Horizon B：次期研究）

締切 `2027-01-04 23:59 AoE` まで約 **9.5 日**。**確定ベンチマーク `final_01`（`70d41887`）を再実行せず**、採択率に直結する「図バグ修正・原稿誠実化・中心部診断統合」へ集中する。

```mermaid
flowchart LR
    A0["A-0: 初回ビルド確定<br/>& 未追跡保護 (12/26-27)"] --> A1["A-1: CORE/OUT 再現集計<br/>& 来歴統一 (12/27-28)"]
    A1 --> A2["A-2: 任意 1日パイロット<br/>Core-Aware/WF (12/28)"]
    A1 --> A3["A-3: 真の 2.5x スライス図刷新<br/>& ハブ数珠抑制 (12/29-30)"]
    A2 -.->|"Go 時のみ"| A3
    A3 --> A4["A-4: document.tex 4欠陥修正<br/>& 6p ビルド (12/31-01/01)"]
    A4 --> A5["A-5: 模擬査読・突合<br/>& CFP 確認 (01/02)"]
    A5 --> A6["A-6: 提出 24h前 (01/03)"]
    A6 --> HB["Horizon B: 次期研究<br/>(2027-01-05〜)"]
```

### 4.1 Horizon A：IEEE PacificVis 2027 VisNotes 提出トラック（12/26 〜 01/04 AoE）

| 日程 | フェーズ | 作業内容 | 完了ゲート |
| --- | --- | --- | --- |
| **12/26–12/27** | **A-0: 初回ビルド環境確定 & 未追跡保護** | ① Docker Desktop 起動（規定 `make check`）かローカル `latexmk.exe` 暫定許可を決定し、現行 `document.tex` から `document.pdf` をビルドして頁数測定（`<= 6.00 p`）。② 未使用旧図 16 PDF・旧表 4 `.tex` の誤参照 0 を確認、`final_01` 未追跡出力の退避保護方針を確認。 | `document.pdf` 生成成功・頁数把握・誤参照 0。 |
| **12/27–12/28** | **A-1: 中心部診断 & 4 欠陥の定量固定（read-only）** | `scripts/` に `vv.evaluate_visibility(..., include_per_face=True)` ベースで全 36 seed `CORE`/`OUT`/`SOP_core`、`tpami_2020` 5 seed `CORE` 勝敗、4 方位レンジ、`el=18° vs 35°`、`w=5` Z スライス、`SA P(z)` 回帰内訳（`Blind-2D 13/22`, `Mode-Sel 2/36`）を再現出力するスクリプトを追加（`final_01` 非変更）。4 欠陥の修正表記案を確定。 | CSV/JSON 100% パリティ一致。柱長指標・`masuta` 0 件。 |
| **12/28（任意・厳格 1 日上限）** | **A-2: Core-Aware 軽量パイロット（Go/No-Go）** | *日程・頁に余裕がある場合のみ*、新ブランチ `feat/visnotes-core-readability-pilot`（`70d41887` 基点）で ① WF `beta_reg ∈ {0.5, 1.0, 2.0}`、② `Ω_asym` コア重み / `κ_min > 0` を大規模 3 データ `seed 0` のみ試行。 | 採用：`ALL MVAR@35°` 低下 `<= 0.010` かつ `CORE >= +0.05` or `SOP_core <= -0.10`。未達や 36 seed 再計測過重なら即 Horizon B 送り。 |
| **12/29–12/30** | **A-3: 論文図バグ修正＆中心可読性刷新（`scripts/` のみ）** | ① **最優先：`0.54–0.55×` 縮小インセット修正**（`_add_matched_inset` に最密 5–7 層 `z_band` スライスを適用し縦横比 `~2.1 → ~0.7` に戻して **真の `2.5×` 拡大** を実現）。② ハブ柱の細線・白ハロ抑制（インセット `hub_lw: 0.68→0.32–0.38 pt`、白ハロ `0.45→0.18–0.24 pt`、`hub_dots` 縮小または非表示）。③ 強制 `np.clip` 廃止（`clip_on=True`）、`fillet frac: 0.10→0.04–0.06`、深度適応 `fill_alpha`（実効 `<= 0.45`）と下層濃紺の明度リフト。④ `az=45°` 標準角維持＋本文で 4 方位レンジ開示（`teaser` の `seed 0` 明記 or `seed 3` 中央値近傍への差替検討）。⑤ Fig. 5（`webgl-viewer-case-study.pdf`）は `viewer_visnotes.*` 非変更のまま旧 `goldilocks_bench_01` アーカイブ来歴を明記（必要なら凍結ビューアでの `final_01` `el=35°` 再撮影のみ別途判断）。 | 300 dpi 目視で実効倍率 **`>= 2.0×`（真の `2.5×`）**、5 層スライス内で個別境界判別可、偽壁・数珠バーコード 0、最小文字 `>= 6.5 pt`、`viewer_visnotes.*` 非変更。 |
| **12/31–01/01** | **A-4: `OUTLINE.md` / `document.tex` 修正 & ビルド** | ① Teaser 数値（`post 0.488` vs `reopt 0.490`）と `seed 0` 位置づけを統一。② `ablation`（`marseille`/`dblp_tvcg` `wo_starrize +0.0013/+0.0112`、`0.0000` 差含む）と `tau-sweep`（`dblp_tvcg tau=0.1` `-0.0008` 例外明記）の `goldilocks_bench_01` 来歴を明示。③ `Discussion` に中心 Q1 vs 外周 Q4 非対称、`tpami_2020` `CORE 3W–1T–1L` vs `OUT`、`SA P(z)` 内訳（`Blind 13/22`, `Mode-Sel 2/36`）、`pairwise` 過大計上（`1.39–2.07×`）、`cot(el)·H` 俯角トレードオフ・方位異方性、ユーザー実験未実施を統合。④ `make check` で **厳密 `<= 6.00 p`** 確認。 | `make check` 0 error / 0 warning・全 6 ページ目視 PASS。 |
| **01/02** | **A-5: 模擬査読・突合・CFP 最終確認** | `paper-critical-review` 監査、CSV ⇄ `tables/*.tex` ⇄ 本文 ⇄ 図の 100% 突合、公式 CFP（`https://pacificvis2027.github.io/contribute/short-papers/`）の **single/double-blind 規定・補足動画容量上限**をブラウザ直接確認、最終 `make check`。 | 受理ブロッカー 0・匿名化 PASS。 |
| **01/03** | **A-6: 提出（24h バッファ）** | PCS アップロード・ダウンロード PDF 全頁目視。 | 提出完了。 |
| **01/04** | **緊急予備日（23:59 AoE）** | 体裁修正・差し替え専用。 | 締切厳守完了。 |

### 4.2 Horizon B：次期研究トラック（2027-01-05 以降、EuroVis / IEEE VIS / TVCG 向け）

1. **RQ-B1：Core-Aware / Union 近似 / 公平性目的関数** — `pairwise` の `1.39–2.07×` 過大計上を抑える高速 Union 近似、`CORE`/CVaR 重み付き目的関数、共有頂点 `κ_min > 0`、`P(z)` 回帰抑制ガード、`free` モードの下層偏りを緩める層負荷均衡項、大規模での SA 予算延長（`cpp_v5` `2.16 s/run` なので `16k–24k` も実用内）。
2. **RQ-B2：固定高 WF 正則化解放・Focus+Context Z-Lens** — `beta_reg ∈ {0.1, 0.25, 0.5, 1.0, 2.0}` の再探索と、着目層帯のみを局所展開する **Fisheye Z-Lens**（ビューア凍結解除後）。
3. **RQ-B3：俯角×高さ×局所幾何の共同設計** — `cot(el)·H` 等価性を踏まえた適応仰角提示（`el=18°–35°` と `sin(el)` 短縮の最適バランス）、`free_aref_cap`（`5/5 NO-GO`）を踏まえたコア限定リラクゼーション・スリバー改善、承認解除後の斜め柱再比較（同一 `H_ref`, `CORE/OUT`）。
4. **RQ-B4：知覚表現の統制被験者実験** — 5 層 Z スライス・適応透過度・ハブ柱細線化・低仰角 vs `35°`・運動視差の効果を、所属面同定・共有頂点追跡・貫通検知タスクで検証。

---

## 5. リスクと軽減策

| リスク | 影響 | 軽減策 |
| --- | --- | --- |
| `0.54–0.55×` 縮小インセット未修正のまま提出 | 査読者の第一印象を致命的に毀損 | A-3 最優先（再実験不要、`scripts/` のみで 1–2 日完結） |
| 来歴混在・`teaser` 外れ値・`tau=0.1` 矛盾の指摘 | Mock/本査読で Major / Reject 要因 | A-1 / A-4 で `post` vs `reopt`・`goldilocks` 再評価・`seed 0` 明記・例外開示 |
| `final_01` 未追跡データ破損・旧 16 PDF 誤引用 | 再現性崩壊 | A-0 で退避保護と全参照監査 |
| 7.8 GiB RAM 圧迫・スリープ中断 | パイロット長期化 | A-2 は 1 日タイムボックス、`max_workers=1`, BLAS=1, スリープ抑止 |

---

## 6. 未検証事項・残課題（明示）

1. `document.pdf` は未ビルド（Docker Desktop 起動 vs ローカル `latexmk.exe` 暫定許可の判断待ち）。
2. 公式 CFP の single/double-blind 明文および補足動画容量上限はブラウザ直接確認が未了（A-5 前までに確認）。
3. `vv.evaluate_visibility` と独自 `STRtree` 集計で `tpami_2020/free seed 0` に `0.0033` 差あり（A-1 は公式 `vv.evaluate_visibility(..., include_per_face=True)` に統一）。
4. `stage1_layouts/` の `CORE`/`OUT` 集計は SA 前（`post_wf_best`）であり、`seed 1–4` の SA 後レイアウトは未保存のため未計測。
5. `A-3` の真の `2.5×` ＋ 5 層 Z スライス ＋ 細ハブ柱の新規レンダリング目視検証は未実施。
6. 前ターン `#722`–`#725` の診断と今回の `DeepInvestigator` 検証の定義差（中心 20% `ov_deg` 基準 vs 中心 25% 空間基準）は A-1 の再現スクリプトで明示統一する。

---

## 結論と今後の展望

本計画 **`visnotes_core_readability_01`** は、中心ポリゴン可読性の直接検証で判明した重大事実——特に **① 論文図 `2.5×` インセットが実際は `0.54–0.55×` 縮小図になっていたバグ**、**② 5 層 Z スライスによる中心可視性の大幅改善（`+0.198〜+0.360`）**、**③ `document.tex` の来歴混在・記述矛盾 4 件（Teaser `post/reopt`、ablation/tau 来歴と例外、Fig. 5 provenance）**、**④ `SA P(z)` 回帰 `22/144` の大半が `Blind-2D` 側（採択 `mode_selected` は `2/36` のみ）かつ `tpami_2020` の `CORE` 領域では `Free-2.5D` が `3W–1T–1L`**——を踏まえ、確定ベンチマーク `visnotes_fixed_height_final_01`（`70d41887`）を再実行せずに **Horizon A（PacificVis 2027 VisNotes 締切 `2027-01-04 23:59 AoE` 向け: 図バグ修正・4 欠陥解消・中心診断統合・厳格 6 ページビルド・模擬査読）** を最優先で完遂する方針を定義する。続いて締切後の **Horizon B** では、Core-Aware / Union 近似目的関数、WF 正則化解放・Focus+Context Z-Lens、俯角×高さ×局所幾何の共同設計、および統制被験者実験へ段階的に展開する。まずは A-0（ビルド環境確定・未使用旧図表参照監査・`final_01` 保護）から着手し、各フェーズ完了後に本カテゴリへ検証結果と更新比較画像を報告する。
