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

## 3. Final Clean Story 静止画撮影（`renders/`、`final_clean_story`）

- 出力先: `results/experiments/viewer_perf_and_demo_01/renders/`（`capture_manifest.json`、`version: "final_clean_story"`、全相対パス、`0` console error、12/12 枚 `blank=false`；60 秒動画は Wave 3 のまま維持・再収録不要）。
- 主な機能・検証項目（既存 `renders/` 内の他非重複 PNG は保持し、一時 `renders_story_preview/` は整理削除済み）:
  - **枠なし白地 & 柱強調パラメータ**: `cagemode=none`・`cuelabels=0`（`Uniform Z` 判定修正・`"pillar_shared_tilted"` 清掃を継続維持）に加え、`?ctxpillars=0`（背景の無関係な縦柱非表示＋共有メンバー柱強調 `r=0.00205, opacity=0.88`）、`?bracket=simple|none`、`?highlightedges=id1,id2,...`（指定辺強調・他フォーカス辺減衰）、`?focusalpha=` / `?focussat=`（半透明ガラス質感＆白寄り明度補正付き彩度調整）、`?outlinescale=` / `?dotscale=` / `?fillboost=`（既定 `1.0`、`edge_alpha >= 0.72` 維持）を実装。
  - `TPAMI '13-'20`: `Qu uniform` (`347` dc, `Uniform Z`) vs `Free seed 4` (`233` dc, `Adaptive Z`, `slice_window_L1_L5`), `L1–L5` 5 層スライス (`233` dc, `hub_yan_285`), `S. Yan` 近接クローズアップ `tpami_free_seed4_closeup_yan.png` (`312` dc, `L0–L9`, `zoom=3.25, az=42°, el=32°, focusalpha=0.34, focussat=0.72`: クリムゾン帯の 6 本共有柱が透過視認できる半透明ガラス質感＋`Low-Rank`/`Face Aging` 花びら)。
  - `Vispubdata LCC`: `L15–L19` 5 層スライス (`233` dc, `hub_pfister_956`), `H. Pfister` 近接クローズアップ `vispub_fixedxy_seed0_closeup_pfister.png` (`516` dc, `L10–L25`, `zoom=2.78, az=48°, el=30°, focusalpha=0.34, focussat=0.72`: `Set/Ranking` 6 本柱束＋`Connectomics`＋`LSTMVis`/`Seq2Seq-Vis`)。
  - **`Qu ↔ Wu ↔ Liu` 3 枚共有強調・ブラケット無し完全固定カメラ**: `focuszoom=0`・`ctxpillars=0`・`bracket=none`・`highlighted_edges=[1005,1322,934]`（`union_zoom=2.9065`、`786/628/535` dc）で **`max_y_diff_px = 0`**（`L11=1376.328, L25=579.95, L26=527.546` px）。
  - **`Marseilles '13` 等高 `H_ref` 3 パネル**: `az=315°, el=22°`, `z_step_ratio=0.036`, 直交視錐台 `±0.94`, `1.5/1.5/1.45` により、`Qu` (`K=36`, `215` dc, `Uniform Z`) / `Anchored seed 2` (`K=11`, `65` dc, `Adaptive Z`) / `Free seed 4` (`K=9`, `53` dc, `Adaptive Z`) すべて `z0_px=1363.88, zTop_px=356.12, maxZ=1.188`（`max_z0_diff_px = 0, max_ztop_diff_px = 0`）。`L0–L4` 5 層被覆率は `Qu ~11%`（`1248.70` px）/ `Anchored ~41%`（`954.13` px）/ `Free-2.5D ~52%`（`836.75` px）。

## 4. Wave 3 60 秒デモ動画収録（匿名化・完全固定カメラ検証済み）

- ファイル: `results/experiments/viewer_perf_and_demo_01/visnotes_interactive_demo_60s.mp4`
- 仕様（`ffprobe` 検証済み）: H.264 (`avc1`, `yuv420p`), `1280×720`, `30 fps` (`1,800` frames; WebGL 実キャプチャ `10 fps` × 補完出力), **`60.000 s`**, **`10,941,206 B` (`10.43 MiB`)**, SHA-256 `58a1db0b2b44b64d747071f748ac074b2ce8d0301c54b81ef4b5dd956351fe44`。
- 構成: 導入カード (4s) → `TPAMI '13-'20 seed 4` 360° オービット (14s, `cagemode=ruler&cuelabels=0`) → `Vispubdata LCC` `L15–L19` 5 層スライス (12s, `cagemode=minimal&cuelabels=0`) → `Shuicheng Yan` 多層束 (7s, カテゴリ配色) → `Hanspeter Pfister` 束 (7s, カテゴリ配色) → `Qu ↔ Wu ↔ Liu` 0 ジャンプ切替 (12s, `focuszoom=0`・方位角 `45.0°` 固定・`lockedUnion` 適用後 `a.choose(initHub)` 再構築で全フレーム統一 `minimal` 表示) → 終了カード (4s)。
- 匿名性: `-map_metadata -1` でメタデータ除去（`ffprobe` タグは `major_brand` / `minor_version` / `compatible_brands` / `encoder` のみ）。全コード・JSON・Markdown でローカル絶対パス・ユーザー名・不採用キャッシュ・大学名の混入ゼロ（正規表現スキャン `0` 件）。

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
