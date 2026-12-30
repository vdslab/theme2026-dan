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

## 3. `cool_wcag` 高 DPI 撮影（Track C 新 Fig. 1–3 連携）

- 出力先: `results/experiments/viewer_perf_and_demo_01/renders/`（`capture_manifest.json`、全相対パス、`0` console error、全 14 枚 `blank=false`）。
- 主な確認項目:
  - `TPAMI '13-'20`: `Qu uniform` (`390` dc) vs `Free seed 4` (`270` dc), `L1–L5` 5 層スライス (`264` dc), `Shuicheng Yan` (`id=285`, `682` dc, 貫通警告リング 2 箇所を目視確認), `Ming-Hsuan Yang` (`id=689`, `545` dc)。
  - `Vispubdata LCC`: 等間隔 vs 適応間隔同期 2 画面 (`3200×1600`, `269` dc/pane), `L15–L19` 5 層スライス (`263` dc), `Hanspeter Pfister` (`id=956`, `824` dc, 貫通 0), `Huamin Qu` ↔ `Yingcai Wu` ↔ `Shixia Liu`（`sharedQW=7, sharedQWL=3, maxJump=0`）。
  - `Marseilles '13` 等高 3 パネル: `Qu` (`K=36`, `251` dc) / `Anchored seed 2` (`K=11`, `119` dc) / `Free seed 4` (`K=9`, `99` dc)。

## 4. 60 秒デモ動画収録（匿名化検証済み）

- ファイル: `results/experiments/viewer_perf_and_demo_01/visnotes_interactive_demo_60s.mp4`
- 仕様（`ffprobe` 検証済み）: H.264 (`avc1`, `yuv420p`), `1280×720`, `30 fps` (`1,800` frames; WebGL 実キャプチャ `10 fps` × 補完出力), **`60.000 s`**, **`16,052,063 B` (`15.31 MiB`)**, SHA-256 `8fea21787db7877ffb10d7c3340d29e7957b138b2d115763a7dd283f79c819a0`。
- 構成: 導入カード (4s) → `TPAMI '13-'20 seed 4` 360° オービット (14s) → `Vispubdata LCC` `L15–L19` 5 層スライス (12s) → `Shuicheng Yan` 多層束 (7s) → `Hanspeter Pfister` 束 (7s) → `Qu ↔ Wu ↔ Liu` 0 ジャンプ切替 (12s) → 終了カード (4s)。
- 匿名性: `-map_metadata -1` でメタデータ除去（`ffprobe` タグは `major_brand` / `minor_version` / `compatible_brands` / `encoder` のみ）。全コード・JSON・Markdown でローカル絶対パス・ユーザー名・不採用キャッシュの混入ゼロ。

## 再現コマンド

プロジェクトルート（`.worktrees/track-b`）から実行:

```powershell
node experiments/viewer_perf_and_demo_01/benchmark_viewer.mjs --main-repo ..\.. --track-a-root ..\track-a --tag after_tier1 --datasets tpami,vispubdata,tvcg --frames 12 --color cool_wcag
node experiments/viewer_perf_and_demo_01/capture_wave2_renders.mjs --main-repo ..\.. --track-a-root ..\track-a
..\..\.venv\Scripts\python.exe experiments/viewer_perf_and_demo_01/record_demo_video.py --main-repo ..\.. --track-a-root ..\track-a --capture-fps 10
..\..\.venv\Scripts\python.exe experiments/viewer_perf_and_demo_01/plot_perf_summary.py
```

## 結論と今後の展望

Tier 1 WebGL 高速化により、`Vispubdata LCC`（1,419 辺・39 層）で draw calls を **`4,252` → `269`（-93.7%）**、ジオメトリ数を **`2,741` → `172`（-93.7%）**、三角形数を **`1,989,251` → `486,442`（-75.5%）**、JS ヒープを **`77.86` → `32.66 MB`（-58.1%）** へ削減しつつ、`cool_wcag` 配色・解析的 K 平面エッジホバー・空間グリッド頂点ピック・`Qu ↔ Wu ↔ Liu` 0 ジャンプ高さ不変性をすべて維持できた。3 大規模データでもソフトウェア WebGL 上で単画面 `11.15–29.79 FPS`・ホバー `p95 <= 0.40 ms`・GPU バッファ `1.59–2.82 MB` に収まり、Track C 向けの `cool_wcag` 高 DPI 撮影 14 枚と 60.0 秒匿名 H.264 デモ動画を欠損なく整備できた。

今後は、① ハードウェア GPU 実機での FPS・応答遅延追試、② `Focus` モード時の `focusGroup` 輪郭リボン／スラブおよび背景層枠の更なるバッチ化、③ `Email-Enron`（85 層）を含む超多層データでの同期 2 画面ベンチ拡張、④ 論文採択後の公開版でのリアルタイム 30–60 FPS 動画差替えと Web 公開ビルドの整備を進める。
