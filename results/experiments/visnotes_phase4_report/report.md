# Phase 4 完了＆Go / No-Go 最終閉鎖報告: `visnotes_phase4_report`（6 ページ VisNotes 初稿・文献監査・1 分補足動画・全 5 基準完全達成）

- **実験・フェーズ ID**: `visnotes_phase4_report`
- **esa 報告 URL**: https://vdslab.esa.io/posts/9352
- **対象計画**: [research_plan_revision.md](../../../research_plan_revision.md) §4.1–§4.3（Phase 3 Go/No-Go 最終閉鎖＋Phase 4 論文・文献・補足動画）
- **前提統合ベンチマーク報告**: `visnotes_final_bench_01`（https://vdslab.esa.io/posts/9337 ）・`visnotes_phase3_gate`（https://vdslab.esa.io/posts/9338 ）
- **統合後 Git ブランチ**: `codex/visnotes-options-study-01`（代表コミット `d349c6d`, `1c37cf5`, `2750676`, `205b4af`, `b057d6e`, `f2d9592`）
- **統合後テスト**: `.\.venv\Scripts\python.exe -B -m unittest discover -s tests` → **`Ran 165 tests in 234.427s OK`**
- **Go / No-Go 最終監査（`--require-full-phase4`）**: **`overall_decision = "GO"`（全 5 基準 `PASS`）**

---

## 1. 目的と全体概要

本報告は、IEEE PacificVis 2027 VisNotes 投稿（締切 2027-01-04 23:59 AoE、最大 6 ページ・参考文献込み）に向けて Phase 3・4 で実施した以下の 4 ワークストリームおよび独立検証（`verifier-2`）の結果を総括するものである。

1. **Phase 3 Go / No-Go 完全閉鎖（`phase3-gate` / `d349c6d` + `--require-full-phase4`）**: 全 5 基準をプログラム監査で再検証し、`overall_decision = "GO"` を確定。あわせて `SKILL.md` / `docs/development-workflow.md` / `AGENTS.md` に「esa 実験報告の省略禁止および末尾 `## 結論と今後の展望` 記載」を明文化。
2. **先行研究ライブラリ監査 & BibTeX 構築（`lit-auditor` / `1c37cf5`）**: `#13`〜`#21`・`#25`・`#29`・`#30`・`#32`・`#33`・`#34`・George & Pothen (1997) の書誌/DOI 解消および 2025–2026 年文献（`#39` Lee & Ma 2025, Wang et al. 2026）反映、28 件の IEEE VGTC 用 BibTeX 確定。
3. **IEEE VGTC 6.0 ページ英語初稿（`paper-writer` / `2750676`, `205b4af`）**: 二重盲検 `[review]` 形式での `main.tex`・`sec1..sec6.tex`・ベクトル図版 Fig. 1〜5 統合・6 ページ厳守ビルド・数値突合・視覚検証。
4. **1 分補足デモ動画収録（`video-maker` / `b057d6e`, `f2d9592`）**: 未改変・オフライン同梱 `viewer_visnotes.html` をヘッドレス Chrome WebGL で駆動し、1080p 30fps・60.0 秒の MP4 と字幕・台本・検証キーフレームを生成。

---

## 2. Phase 3 Go / No-Go 5 基準の最終監査結果（`--require-full-phase4`）

`experiments/visnotes_phase3_gate/run_audit.py --require-full-phase4` により、[audit.json](../../../results/experiments/visnotes_phase3_gate/audit.json) の全 5 条件が **PASS**（`overall_decision = "GO"`）と確定した。

| No. | 判定基準（`research_plan_revision.md` §4.2） | 最終判定 | 確定根拠・実測値 |
| --- | --- | --- | --- |
| 1 | **C1-C++ 達成** | **PASS** | `cleaned_masuta_separated` `proj35_4dir_w10` CSR 探索中央値 **`0.858s`**（`<= 2.0s`）、非ゼロ FP 12 入力の `max_dir FP` 比中央値 **`0.8931x`**（`base_mean_fp >= 5.0` の 11 入力で **`0.9000x`**）、全 `344 / 344` ケースで TP / FP 分離と 4 方位統計を出力。 |
| 2 | **MILP 強化達成** | **PASS** | 小規模 3 例 `0.00%` 厳密解、`organ_hematolymphoid` ($E=24$) で `root_lp: 0.001 -> 78.729`, Cert Gap `97.01% -> 17.21%`、`organ_urologic` `30.00%`（`proj4: 29.36%`）、`organ_gynecologic` `27.76%`、`dblp_tpami` `1.52%`。 |
| 3 | **公開データ凍結・計測完了** | **PASS** | `dblp_tvcg`＋CC0 1.0 新規 3 件（`dblp_tor_2020`, `dblp_thms_2023`, `dblp_tpami_2020`）の固定 XY 凍結、`STRtree` 高速化（`2.38x〜6.59x`）、全 13 入力・`344 / 344` ケース違反 0。 |
| 4 | **C2 安全性実証完了** | **PASS** | `visnotes_c2_repair_01` 全 4 対象で $\Delta C = 0$・$\Delta K = 0$・彩色競合 `0`・悪化面 `0`・新規包含 `0`・`min_node_dist > 0`（`0.0 -> 1.0e-4`）。 |
| 5 | **C3 整合完了（6p PDF & 1 分動画含む）** | **PASS** | `pad = 0.02 * xy_span` 統一（`87` 辺）、`three@0.180.0` 同梱、共有 Z 100% 一致・Fig. 1〜5 完備に加え、[paper/build/main.pdf](../../../paper/build/main.pdf)（6p）および [paper/video/visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4)（60.0s）を独立検証済み。 |

---

## 3. 先行研究ライブラリ検証 & BibTeX 構築（`paper/references.bib`）

[literature_audit.md](../../../paper/literature_audit.md) および [references.bib](../../../paper/references.bib) にて、先行研究ライブラリ `#1`〜`#39` および古典基礎文献をクロスチェックし、以下の 28 件を `doi.org` CSL-JSON / Crossref / 公式会議記録で確定した（`bibtex.exe` エラー・警告 0）。

- **未確定 DOI/掲載誌の解消**:
  - `#13`–`#21`: `BioFabric`, `Arena3D`, `muxViz`, `Bubble Sets`, `KelpFusion`, `PAOH`, `HyperStorylines`, `Untangling Euler`, `Zhou et al. 2023` の公式 DOI を確定・追記。
  - 仮キー精査・修正: `#25`（Dobler et al. 2026 *DMTCS*, `Dobler2026PointLine`）と `#26`（Jacobsen et al. 2021 *TVCG* MetroSets, `Jacobsen2021MetroSets`）を分離、`#29`（Gisolf et al. 2026 *InfoVis*, `Gisolf2026Hypergraph`）、`#32`（Dobler & Roithinger 2025 **EuroCG 2025 採録確認**, arXiv:2502.20896）、`#33`（Fridman et al. 2022 *Mathematics*）、`#34`（Jin et al. 2017 *Artif. Intell. Rev.* 47(3)）、George & Pothen (1997) 公式 SIAM DOI `10.1137/S089547989427470X` へ修正。
- **2025–2026 年文献の取り込み**:
  - **`#39` Lee & Ma (2025)** *IEEE TVCG*（HINTs, DOI `10.1109/TVCG.2024.3459961`）：先行研究フォルダへ PDF/Markdown 追加・一覧更新。
  - **Wang et al. (2026)** *IEEE TVCG* Early Access（S3D/多層視線知覚, DOI `10.1109/TVCG.2026.3746476`）：BibTeX 登録＋未取得欄記録。

---

## 4. IEEE VGTC 6.0 ページ英語初稿の執筆・組版・検証（`paper/`）

公式 IEEE VGTC 会議テンプレート（`vgtc.cls [review]`, `abbrv-doi-hyperref-narrow.bst`）を用い、[main.tex](../../../paper/main.tex) および `sec1_intro.tex`〜`sec6_conclusion.tex` を構築して [main.pdf](../../../paper/build/main.pdf) を生成した。

- **組版・検証結果**:
  - **ページ数・サイズ**: 参考文献込み **ちょうど 6 ページ（`884,913 bytes`）**。
  - **コンパイルログ**: `pdflatex + bibtex + pdflatex + pdflatex` で LaTeX エラー `0`・Overfull `\hbox` `0`・未解決引用 `??` / `[?]` `0`（28 件すべて解決）。
  - **二重盲検監査**: `author: anonymous authors`、`Online Submission ID: 0`、TeX/PDF 内の著者名・`vdslab.esa.io`・ローカル Windows パス漏洩 `0` 件。
  - **独立数値突合と修正反映（`verifier-2` → `205b4af`）**: 初回監査で見つかった `sec5_eval.tex` の `base_3d` 対 `greedy-input` 削減率記述（`13.0%–68.2%` / 非ゼロ `P(z): 36.5%–76.5%`、$\omega(C)$ 一致は 10 件中 8 件・`Masuta-Sep`/`TPAMI-20` は $\omega(C)+1$）および Table 2 / 本文の round-half-to-even 統一（`41.2`, `605.2`）を修正し、凍結 JSON と Table 2 全 10 行の一致を再確認済み。

### 4.1 全 6 ページ レンダリング一覧（`page_1.png`〜`page_6.png`）

![Paper Page 1: Title, Fig. 1 Teaser, Abstract, §1 Introduction](../../../paper/build/pages/page_1.png)

![Paper Page 2: Table 1 Positioning, §2 Related Work, §3 Formulation](../../../paper/build/pages/page_2.png)

![Paper Page 3: §3 Algorithm, MILP Bounds, Fig. 2 4-Azimuth Viewpoint](../../../paper/build/pages/page_3.png)

![Paper Page 4: §4 XY-Preserving Local Repair & XY-Z Paradox, Fig. 3, §5 Viewer](../../../paper/build/pages/page_4.png)

![Paper Page 5: Fig. 4 Case Study, Table 2 Main Benchmarks, §6 Conclusion](../../../paper/build/pages/page_5.png)

![Paper Page 6: Fig. 5 Cross-Benchmark/MILP/STRtree & 28 References](../../../paper/build/pages/page_6.png)

---

## 5. 1 分補足デモ動画の収録・検証（`paper/video/`）

未改変のオフライン [viewer_visnotes.html](../../../viewer_visnotes.html)（ローカル同梱 `three@0.180.0`）をヘッドレス Chrome（SwiftShader WebGL + Node CDP）で駆動し、連続 1,446 WebGL フレーム（選択状態ドリフト 0 アサーション付き）をキャプチャして 60.0 秒の補足動画を生成した。

- **動画仕様**: [visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4) — `1920x1080`, `30 fps`, `00:01:00.00`（1,800 フレーム）, `h264 (High)` / `yuv420p` (`-movflags +faststart`), `45,555,176 bytes`（`ffmpeg` デコードエラー 0）。
- **同期台本・字幕**: [storyboard_and_script.md](../../../paper/video/storyboard_and_script.md) / [captions.srt](../../../paper/video/captions.srt)。
- **独立監査での修正反映（`f2d9592`）**: Shot 1 の `dblp_tvcg` 重なり数を `973 overlap pairs` へ修正し、Shot 4 の `Masuta-Sep V90` 指標を全グラフと 1-hop の混在から 1-hop 基準値（`greedy-input`: `P: 2,143`, `max_dir FP: 1,279` → `proj35_4dir_w10`: `P: 1,289 (-39.9%)`, `V90 Span: 40 -> 25 (-37.5%)`）へ統一した上で再エンコードした。

### 5.1 代表キーフレーム確認（`kf_02` / `kf_04` / `kf_06` / `kf_07` / `kf_08` / `kf_09`）

![Keyframe 02 (Shot 1): DBLP TVCG Top-Down 2D vs 2.5D (973 overlap pairs)](../../../paper/video/keyframes/kf_02_shot1_topdown.png)

![Keyframe 04 (Shot 2): Synchronized 4-Azimuth Orbit at 135 deg](../../../paper/video/keyframes/kf_04_shot2_135deg.png)

![Keyframe 06 (Shot 3): V103 1-Hop Focus+Context (Span 9->4, P 24->6, focus_fp=0)](../../../paper/video/keyframes/kf_06_shot3_v103_focus.png)

![Keyframe 07 (Shot 3): Hub-Switch Counterfactual (100% Shared Z vs 43.75%/34.92%)](../../../paper/video/keyframes/kf_07_shot3_hubswitch_v48.png)

![Keyframe 08 (Shot 4): Masuta-Sep V90 1-Hop (0.858s CSR, Span 40->25, P 2,143->1,289)](../../../paper/video/keyframes/kf_08_shot4_masuta_v90.png)

![Keyframe 09 (Shot 4): C2 3-Constraint Repair (0/0/0/0) & MILP Lower Bounds (<=30% Gap)](../../../paper/video/keyframes/kf_09_shot4_c2_milp.png)

---

## 6. 実行コード・成果物・コミット一覧

- **Phase 3 監査**: [experiments/visnotes_phase3_gate/run_audit.py](../../../experiments/visnotes_phase3_gate/run_audit.py), [results/experiments/visnotes_phase3_gate/audit.json](../../../results/experiments/visnotes_phase3_gate/audit.json), [results/experiments/visnotes_phase3_gate/report.md](../../../results/experiments/visnotes_phase3_gate/report.md)
- **先行研究・書誌**: [paper/references.bib](../../../paper/references.bib), [paper/literature_audit.md](../../../paper/literature_audit.md)
- **6p 原稿・図版**: [paper/main.tex](../../../paper/main.tex), [paper/sections/](../../../paper/sections/), [paper/build/main.pdf](../../../paper/build/main.pdf), [paper/build/pages/](../../../paper/build/pages/)
- **1 分補足動画**: [experiments/visnotes_phase4_video/capture_webgl.py](../../../experiments/visnotes_phase4_video/capture_webgl.py), [experiments/visnotes_phase4_video/compose_video.py](../../../experiments/visnotes_phase4_video/compose_video.py), [paper/video/visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4), [paper/video/storyboard_and_script.md](../../../paper/video/storyboard_and_script.md), [paper/video/captions.srt](../../../paper/video/captions.srt), [paper/video/keyframes/](../../../paper/video/keyframes/)
- **ルール文書**: [AGENTS.md](../../../AGENTS.md), [.agents/skills/report-experiment-to-esa/SKILL.md](../../../.agents/skills/report-experiment-to-esa/SKILL.md), [docs/development-workflow.md](../../../docs/development-workflow.md)

---

## 結論と今後の展望

Phase 3 および Phase 4 の実装・独立検証により、**2026-12-14 Go / No-Go 判定の全 5 条件を `--require-full-phase4` 基準で完全達成（`overall_decision = "GO"`）** したと結論付ける。具体的には、28 件の DOI 検証済み BibTeX データベース、二重盲検・Overfull 0・6.0 ページ厳守の IEEE VGTC 英語初稿（[paper/build/main.pdf](../../../paper/build/main.pdf)）、および全 1,446 実 WebGL フレームに基づく 60.0 秒 1080p デモ動画（[paper/video/visnotes_supplemental_1min.mp4](../../../paper/video/visnotes_supplemental_1min.mp4)）が単一ブランチ（`codex/visnotes-options-study-01`）上に統合され、全 165 件の単体・統合テスト（`234.427s OK`）を通過した。さらに数値記述の不整合（§5.1 の `base_3d` 削減率範囲、動画 Shot 1 の重なり数 `973`、Shot 4 の 1-hop `2,143 -> 1,289` 統一）も独立監査を通じて完全に解消された。

今後の展望として、次の Phase 5（2026-12-26 〜 2027-01-04 23:59 AoE）では、① 第三者視点での模擬査読と英語表現・図表視認性の最終ブラッシュアップ、② 全本文・表数値・キャプション・動画音声/字幕の再突合、③ 二重盲検パッケージ（匿名化コードアーカイブ・6p PDF・43.4 MB MP4 の PCS 容量制限確認・圧縮検討）の点検を実施し、PacificVis 2027 VisNotes への投稿完了を目指す。
