# VisNotes Three.js ビューア・主図刷新 (`experiments/visnotes_revision_01/render/`)

## 変更・追加ファイル

- [viewer_visnotes.html](../../../viewer_visnotes.html) — ライトテーマ既定化（`#f8fafc`〜白背景・ダーク切替）、`#node-results` のみへの `6.55rem` 限定によるドロップダウン巨大化解消、描画モード（塗り＋輪郭 / 輪郭強調 / 1-hop Focus+Context）・X-ray 透視・2.5D 手掛かり・1-hop 拡大 UI の追加。
- [viewer_visnotes.js](../../../viewer_visnotes.js) — 緑濁りを防ぐ知覚均等ブルー/インディゴパレットと Focus 用 Okabe-Ito 離散色＋Context スレートグレー、白縁取り付き単一 Mesh 接地ソケット、層区間 $[z_k, z_{k+1}]$ 分割による自然な柱遮蔽（項目 1 解消）と X-ray トグル、輪郭強調モード選択時の確実な減光（項目 9 解消）、各層水平枠・層番号軸・$z=0$ 射影フットプリント・1-hop 抽出・余白詰め `fit()/resetView()` を実装。
- [audit_fixture.json](audit_fixture.json) — 技術監査 15 項目用の 13 頂点・8 辺フィクスチャ。
- [technical_audit.mjs](technical_audit.mjs) — Headless Chrome + WebGL による 15 項目の自己監査スクリプト。
- [verify_viewer_logic.mjs](verify_viewer_logic.mjs) — Node.js 上でのオフライン構文・DOM・ロジック・DBLP 実データ（1,008 頂点・429 辺）検証スクリプト。
- [generate_fig1_teaser.py](generate_fig1_teaser.py) — DBLP TVCG 注目ハブ `Min Chen (V103)` の 1-hop Focus+Context 比較（Planar 2D vs First-fit vs Proposed）生成スクリプト。
- [fig1_teaser_1hop.png](fig1_teaser_1hop.png) / [fig1_teaser_1hop.pdf](fig1_teaser_1hop.pdf) / [fig1_teaser_metrics.json](fig1_teaser_metrics.json) — 生成された新 Fig. 1 図版と定量メトリクス。
- [capture_viewer_screenshot.mjs](capture_viewer_screenshot.mjs) — 刷新後ビューア（First-fit vs Proposed 並置・Hub 103 1-hop Focus+Context）全画面スクリーンショット撮影スクリプト。

## 検証結果と未検証項目（ブロッカー）

- **オフライン検証（実施済み・PASS）**:
  - `node --check viewer_visnotes.js` および `node --check experiments/visnotes_revision_01/render/technical_audit.mjs`（構文 OK）
  - `node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs`（HTML CSS セレクタ修正、ライトテーマ既定、`renderOrder` 層区間分割・反転遮蔽、X-ray、輪郭モード選択時減光、単一 Mesh ソケット、重複層ゼロ柱防止、DBLP 429 辺 1-hop 抽出と `focusZoom`、404 保持・回復を全通過、[logic_verification_report.json](logic_verification_report.json)）
  - `python -B experiments/visnotes_revision_01/render/generate_fig1_teaser.py`（新 Fig. 1 生成成功、画像目視確認済み）
- **実ブラウザ検証・画面撮影（未実施・ブロッカー）**:
  - `node --experimental-websocket experiments/visnotes_revision_01/render/technical_audit.mjs` は標準サンドボックス内では Chrome 子プロセスが `exit code 4294930433` で起動失敗・CDN 通信不可となり、`BypassSandbox: true` 実行は権限確認プロンプトが 60 秒タイムアウトしたため未実行。
  - 同様の理由により、`capture_viewer_screenshot.mjs` によるブラウザ実画面の全画面スクリーンショットは未撮影。

## ユーザー権限下での再現コマンド

```powershell
node --experimental-websocket experiments/visnotes_revision_01/render/technical_audit.mjs
node --experimental-websocket experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs <output-png-path>
```
