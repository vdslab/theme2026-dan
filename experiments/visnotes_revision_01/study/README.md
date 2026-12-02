# 読者評価実験アプリ（12/14 外部参加者評価向け）

`experiments/visnotes_revision_01/study/` は、従来の幾何学的不良設定・候補の識別困難・距離ハック脆弱性を根本修正した 2D / 層別平面図 / 2.5D 多層ハイパーグラフ読者評価アプリ一式です。

## 従来の欠陥と改修ポイント

1. **共有判定課題（Sharing Task）の幾何学的適正化**:
   - 従来の「柱・接点なしの 35° 斜め投影」では、同一 XY 座標の Z ズレを画面上から一意に判別できませんでした。
   - 2.5D 条件（`first_fit_25d`, `proposed_25d`）では、最下層の**底面 XY 射影フットプリント**、各層の**水平層ガイド（共通 4×4 XY グリッド）**、Z 軸目盛りを組み込みつつ、答えを直接漏らす共有柱・接触ソケット・所属一覧は一切表示しません。
   - **Planar 2D（平面図）**・**Layered 2D（層別平面図対照）**・**First-fit 2.5D**・**Proposed 2.5D** の 4 条件を 4×4 ウィリアムズ・ラテン方格でカウンタバランス比較します。

2. **追跡課題（Tracing Task）の視認性刷新と距離ハック対策**:
   - 起点の紫柱上に**真の所属層のみ白抜き接触ソケット**を描画します（非所属面が柱を横切る中間層にはソケットを打たず、背面〜前面 Z 順で交差を描画します）。
   - 候補 A〜D には色覚多様性対応パレット（Okabe-Ito 準拠）＋ 4 種の異なる線種（実線・破線・点線・一点鎖線）を適用し、非候補背景はライトテーマ上で減光します。
   - すべての設問（本番 8 問＋練習 1 問）に、非所属でありながら柱付近を通過する**近接ディストラクタ（境界頂点〜柱距離 `< 7.5` SVG px、中央値 `~2` px）**を統制し、最接近頂点選択ルールや距離閾値ハックで全問正解できない構成としています。

3. **外部参加者向け実験プロトコル**:
   - 説明・同意 → 練習 2 問（即時フィードバック付き） → 本番 24 問（共有判定 16 問＋追跡 8 問、各問最大 60 秒）。
   - 共有判定（`shared` / `disjoint` / `unknown`）の所要時間 `decisionMs` と、根拠位置のクリック座標 `clickPoint`・誤差 `positionErrorPx`・時間 `positionMs` を分離計測します。
   - `localStorage` による自動途中保存・再開、不明・時間切れ記録、および JSON 書き出しに対応しています。

## ファイル構成

| ファイル | 役割 |
| --- | --- |
| `generate_items.py` | 匿名化データ `data/dblp_tvcg.json` と無情報漏れ設問 `items.json` を生成 |
| `items.json`, `generation_manifest.json`, `data/dblp_tvcg.json` | 生成済み設問データ・来歴マニフェスト・匿名化 DBLP TVCG 配置データ |
| `study.html`, `study.css`, `study.js` | 外部参加者向け Web UI（説明・同意・練習・本番・再開・JSON 書き出し） |
| `study_protocol.js`, `package.json` | 定数、決定論的参加者群割付、4×4 ウィリアムズ・ラテン方格スケジュール |
| `study_render.js` | 2D / 層別平面図 / 2.5D / 追跡課題の SVG レンダラー |
| `analyze_study.py` | ログ検証・独立採点・条件別/参加者別/ペア差分の集計と CSV/JSON 出力 |
| `check_browser.mjs` | Headless Chrome E2E 検証・SVG DOM 監査・スクリーンショット撮影スクリプト |

## 使い方

### 1. 設問データの再生成（必要時）

```powershell
python -B experiments/visnotes_revision_01/study/generate_items.py
```

### 2. アプリの起動（ローカルサーバー）

リポジトリ直下で HTTP サーバーを起動し、ブラウザで開きます。

```powershell
python -m http.server 8080 --bind 127.0.0.1
```

URL: `http://127.0.0.1:8080/experiments/visnotes_revision_01/study/study.html`

### 3. 回答ログの検証・集計

```powershell
python -B experiments/visnotes_revision_01/study/analyze_study.py --output results_analysis_out path/to/logs/
```

### 4. 自動テスト・実ブラウザ検証

```powershell
python -B -m unittest tests.test_visnotes_revision_study
node --experimental-websocket experiments/visnotes_revision_01/study/check_browser.mjs <tmp_log_dir> <screenshot_dir>
```
