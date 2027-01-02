# 実験報告 viewer_perf_and_demo_01（Tier 1 WebGL 高速化・cool_wcag 撮影・60 秒デモ動画）

## 概要

IEEE PacificVis 2027 VisNotes 改定方針（esa `#9742`）に従い、`viewer_visnotes.html` / `viewer_visnotes.js` に対して以下を実施・検証した。

- 英語 UI 既定化（`lang="en"`, `currentLang="en"`, HTML 日本語 `0` 件）および旧斜め柱 UI／コメント文言の清掃（35° 角度計算ロジックは温存）。
- Track C の暗化配色（`COOL_STOPS = ["#0e2a5c", "#1e5aa8", "#3385c6"]`）と完全一致する `cool_wcag` モード（物理高さ着色、`edge_alpha >= 0.72`、輪郭暗化 `0.62 + 0.10 * u` で白背景合成 `CR >= 3.48:1`）。
- Tier 1 WebGL 高速化（`(layer, state)` 頂点カラー `BufferGeometry` バッチ化＋共有マテリアル、`focusGroup` 分離、副共有柱のギャップ単位バッチ化＋ソケット共有、`layerGroup.position.z` O(K) 更新、層昇順 `renderOrder`、`FrontSide + forceSinglePass: true`、頂点ドット `6x4` 化、解析的 K 枚水平平面交差 `hitTestHover()`、画面空間グリッド `pick()`、`preserveDrawingBuffer: false`）。
- 3 大規模データ（`DBLP-TPAMI '13-'20 seed 4`, `Vispubdata LCC seed 0`, `DBLP-TVCG '13-'20`）の単画面・同期 2 画面 WebGL 実測ベンチマーク、Track C 向け `cool_wcag` 高 DPI 撮影 14 枚、および 60.0 秒 H.264 デモ動画（`1280×720`, `yuv420p`, `-map_metadata -1`）の収録。

## ビジュアル比較

![WebGL ビューア性能改善比較](viewer_perf_comparison.png)

（ローカル画像保存先: `results/experiments/viewer_perf_and_demo_01/viewer_perf_comparison.png`）

## 1. Vispubdata LCC 改修前後比較（`a0d560f8` vs Tier 1）

条件: `vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json`（1,419 edges / 2,988 nodes / 39 layers、`cues=1, anonymize=0, spacing=1.0, pierce=1, focuszoom=1`）。

| 指標 | 改修前 (`a0d560f8`) | Tier 1 後 (`cool_wcag`) | 変化 |
| --- | ---: | ---: | --- |
| `drawCalls` (overview) | `4,252` | `269` | **`-93.7%` (15.8× 削減)** |
| `triangles` (overview) | `1,989,251` | `486,442` | **`-75.5%` (4.09× 削減)** |
| `geometries` | `2,741` | `172` | **`-93.7%` (15.9× 削減)** |
| `usedJSHeapMB` | `77.86` | `32.66` | **`-58.1%`** |
| `preserveDrawingBuffer` | `true` | `false` | CDP 非空白・`exportPNG` OK (`456,994 B`) |
| `hoverMs25` / `pickMs25` | `>45 s` timeout | `0.05/0.40 ms` (p50/p95, bench) | `edgeHoverVerified=true (id=784)` |

## 2. 3 大規模データ WebGL 実測ベンチマーク（`bench_after_tier1.json`）

環境: `msedge.exe`（SwiftShader ソフトウェア WebGL）、`1280×800` @ DPR `1`、各 12 フレームの決定論的オービット描画。

| データセット | モード | 辺数 | 層数 | 読込+構築 (ms) | Draw Calls | Triangles | Geometries | Hover p50/p95 (ms) | Pick p50 (ms) | Spacing tick (ms) | 平均 FPS | p95 Frame (ms) | JS Heap (MB) | GPU Buf Est (MB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DBLP-TPAMI '13-'20 (`seed 4`) | single | 947 | 39 | 2,864 | 270 | 284,290 | 173 | 0 / 0.125 | 0 | 42.05 | 29.79 | 92.17 | 29.09 | 1.59 |
| DBLP-TPAMI '13-'20 (`seed 4`) | synced-dual | 947 | 39 | 3,982 | 660 | 706,434 | 425 | 0 / 0.125 | 0 | 97.02 | 15.41 | 100.98 | 53.24 | 3.22 |
| Vispubdata '10-'21 LCC (`seed 0`) | single | 1,419 | 39 | 4,549 | 269 | 486,442 | 172 | 0.05 / 0.4 | 0 | 81.91 | 11.15 | 319.63 | 94.94 | 2.58 |
| Vispubdata '10-'21 LCC (`seed 0`) | synced-dual | 1,419 | 39 | 12,451 | 590 | 1,112,598 | 378 | 0.1 / 0.35 | 0 | 155.12 | 4.34 | 599.7 | 78.18 | 5.18 |
| DBLP-TVCG '13-'20 | single | 1,570 | 41 | 5,994 | 281 | 536,760 | 181 | 0.1 / 0.125 | 0 | 51.6 | 24.52 | 74.26 | 79.98 | 2.82 |
| DBLP-TVCG '13-'20 | synced-dual | 1,570 | 41 | 6,095 | 620 | 1,215,938 | 400 | 0.1 / 0.3 | 0.1 | 115.58 | 7.91 | 162.39 | 68.09 | 5.67 |

※数値は SwiftShader CPU レンダリング下の実測値であり、ハードウェア GPU 環境ではさらに高速に動作する想定（未実測）。

## 3. Final CVD-Safe Clean Story 静止画撮影（`renders/`、`final_cvd_safe_story`）

- 出力先: `results/experiments/viewer_perf_and_demo_01/renders/`（`capture_manifest.json`、`version: "final_cvd_safe_story"`、全相対パス、`0` console error、12/12 枚 `blank=false`）。
- 主な機能・検証項目:
  - **Okabe-Ito 準拠・色覚安全半透明ガラス配色**: `crimson #b0182b` / `cobalt_blue #0068b4` / `amber #e69f00`（`focusalpha=0.38, focussat=0.85`、白背景合成＋背景スレート `#6e85a8 @ alpha=0.15` 比較込み）。Viénot 1999 行列による最小ペア `ΔE76` は **`normal: 18.99` / `protan: 15.27` / `deutan: 18.34` / `tritan: 15.50`**（全 4 色覚 `>= 15.0` PASS、`cvd_palette_audit` 記録済み）。
  - **`TPAMI '13-'20` 等高 `H_ref` ロック**: `z_step_ratio=0.025`, `frustum half=0.96` により、`tpami_qu_uniform_overview` (`347` dc, `Uniform Z`) と `tpami_free_seed4_overview` (`233` dc, `Adaptive Z`, `slice_window_L1_L5`) が `z0_px=1331.97, zTop_px=468.03, maxZ=1.125`（`max_z0_diff_px = 0, max_ztop_diff_px = 0`）。
  - **`S. Yan` クローズアップ（`tpami_free_seed4_closeup_yan.png`）**: `302` dc, `L0–L9`, **`az=118°, el=31°, focusalpha=0.38, focussat=0.85`**。6 本の共有縦柱がハープ弦状に完全分離し、クリムゾン帯・コバルト `Low-Rank`・アンバー `Face Aging` が全色覚で明瞭分離（左端切れ込み無しを元 PNG 画素 `x < 400` で `0` px 確認）。
  - **`H. Pfister` クローズアップ（`vispub_fixedxy_seed0_closeup_pfister.png`）**: `516` dc, **`slice_range: [10, 25]`**（`excluded_lower_branch: "HiPiler (L4), Scalable Insets (L6)"` を manifest に明記）, `az=48°, el=30°`、左端アンカー（`upset_L13_left`, `domino_L20_left`, `lineup_L25_left`, `lstmvis_L15_left`）と右端アンカーを収録。
  - **`Qu ↔ Wu ↔ Liu` 3 枚共有強調・ブラケット無し完全固定カメラ**: `focuszoom=0`・`ctxpillars=0`・`bracket=none`・`highlighted_edges=[1005,1322,934]`（`union_zoom=2.9065`、`786/628/535` dc）で **`max_y_diff_px = 0`**（`L11=1376.328, L25=579.95, L26=527.546` px）。
  - **`Marseilles '13` 等高 `H_ref` 3 パネル**: `az=315°, el=22°`, `z_step_ratio=0.036`, 直交視錐台 `±0.94`, `1.5/1.5/1.45` で `z0_px=1363.88, zTop_px=356.12, maxZ=1.188`（`max_z0_diff_px = 0, max_ztop_diff_px = 0`）。`L0–L4` 5 層被覆率は `Qu ~11%` / `Anchored ~41%` / `Free-2.5D ~52%`。

## 4. Final CVD-Safe T1–T4 60 秒デモ動画収録（匿名化・スタイル完全統一・ホバー優先判定修正済み）

- ファイル: `results/experiments/viewer_perf_and_demo_01/visnotes_interactive_demo_60s.mp4`
- 仕様（`ffprobe` 検証済み）: H.264 (`avc1`, `yuv420p`), `1280×720`, `30 fps` (`1,800` frames; WebGL 実キャプチャ `10 fps` × 補完出力), **`60.000 s`**, **`10,670,740 B` (`10.18 MiB`)**, SHA-256 `267886384b06b83e7ba6ff8ada88c43005eed48d84c710a529a301103aa4b1ba`。
- `hitTestHover()` 修正（`R2-FAIL-1` 解消）: `pass` ループ（`pass 0: focus`, `pass 1: ghost`）を層ループの外側へ移動し、フォーカスモード時は `maxPass = 1` として極薄ゴースト面によるホバー横取りを根絶。
- 構成（最新論文図と完全同一の `cagemode=none`・色覚安全半透明ガラス質感・内部用語ゼロ）:
  - 導入カード (4s) → **T1** 同期 2 画面比較 `Qu uniform (K=58)` vs `Free-2.5D + WF (K=39)` 等高 `H_ref` 連動回転 (10s) → **T2** `TPAMI seed 4` `L0–L38 → L1–L5` スライス (10s) → **T3a** `S. Yan` `L0–L9` クローズアップ＋ライブ論文エッジツールチップ **`Learning to Segment Human by Watching YouTube.` (`ID 273, L1, Size: 7`, `Shuicheng_Yan(285)` 含有確認済み)** (10s) → **T3b** `H. Pfister` `L10–L25` クローズアップ＋ライブ共著頂点ツールチップ **`Miriah D. Meyer` (`ID 1874, Degree: 9, Layers: 8`)** (10s) → **T4** `Qu → Wu → Liu → Qu` `0.00 px` 固定カメラ・`bracket=none`・動的アクティブハブ名表示 (12s) → 終了カード (4s)。
- 匿名性: `-map_metadata -1` でメタデータ除去（`ffprobe` タグは `major_brand` / `minor_version` / `compatible_brands` / `encoder` のみ）。イントロ／アウトロ・JSON・レポートで内部用語・ローカルパス・ユーザー名・大学名の混入ゼロ。

## 再現コマンド

プロジェクトルート（`.worktrees/track-b`）から実行:

```powershell
node experiments/viewer_perf_and_demo_01/benchmark_viewer.mjs --main-repo ..\.. --track-a-root ..\track-a --tag after_tier1 --datasets tpami,vispubdata,tvcg --frames 12 --color cool_wcag
node experiments/viewer_perf_and_demo_01/capture_story_preview.mjs --main-repo ..\.. --track-a-root ..\track-a
..\..\.venv\Scripts\python.exe experiments/viewer_perf_and_demo_01/record_demo_video.py --main-repo ..\.. --track-a-root ..\track-a --capture-fps 10
..\..\.venv\Scripts\python.exe experiments/viewer_perf_and_demo_01/plot_perf_summary.py
```

## 結論と今後の展望

Tier 1 WebGL 高速化により、`Vispubdata LCC`（1,419 辺・39 層）で draw calls を **`4,252` → `269`（-93.7%）**、ジオメトリ数を **`2,741` → `172`（-93.7%）**、三角形数を **`1,989,251` → `486,442`（-75.5%）**、JS ヒープを **`77.86` → `32.66 MB`（-58.1%）** へ削減しつつ、`cool_wcag` 配色・解析的 K 平面エッジホバー・空間グリッド頂点ピックをすべて維持できた。さらに Wave 3 の出版品質改修により、`Uniform Z` / `Adaptive Z` ラベル判定の厳密化、`cagemode=minimal|ruler`＋`cuelabels=0`＋8 色カテゴリ配色による視認性向上、`Qu ↔ Wu ↔ Liu` 0 ジャンプ（`max_y_diff_px = 0`）と `Marseilles '13` `H_ref` 等高（`max_z0_diff_px = 0`, `max_ztop_diff_px = 0`）のピクセル単位検証、および全フレーム `minimal` 統一の 60.0 秒匿名 H.264 デモ動画を欠損なく整備できた。

今後は、① ハードウェア GPU 実機での FPS・応答遅延追試、② `Focus` モード時の `focusGroup` 輪郭リボン／スラブおよび背景層枠の更なるバッチ化、③ `Email-Enron`（85 層）を含む超多層データでの同期 2 画面ベンチ拡張、④ 論文採択後の公開版でのリアルタイム 30–60 FPS 動画差替えと Web 公開ビルドの整備を進める。
