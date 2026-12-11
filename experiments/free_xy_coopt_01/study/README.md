# Free-XY Co-Optimization 4条件 読者評価実験 (`experiments/free_xy_coopt_01/study/`)

`experiments/free_xy_coopt_01/study/` は、`experiments/visnotes_revision_01/study/` の無情報漏れ・近接ディストラクタ統制（`< 7.5 px`）・Okabe-Ito 色覚多様性対応パレット＋4 線種プロトコルを継承し、**2D Polygon / Sequential 2D-then-Z / Fixed-XY 2.5D / Joint Free-XY 2.5D** の 4 条件比較および **NASA-TLX** 負荷計測へ拡張した読者評価実験アプリ一式です。

## 比較 4 条件と入力レイアウト

| 条件 ID | 表示・手法 | ソースレイアウト (`dblp_tvcg`) |
| --- | --- | --- |
| `planar_2d` | 2D Polygon（単一平面図） | `results/experiments/free_xy_coopt_01/sequential/dblp_tvcg/B2_scratch_paper/seed-0/layout.json`（XY 座標のみ使用, `z=0`） |
| `sequential_2d_z` | Sequential 2D-then-Z | `results/experiments/free_xy_coopt_01/sequential/dblp_tvcg/B2_scratch_paper/seed-0/layout.json` |
| `fixed_xy_25d` | Fixed-XY 2.5D | `results/experiments/free_xy_coopt_01/sequential/dblp_tvcg/B2_published/seed-0/layout.json` |
| `joint_free_xy_25d` | Joint Free-XY 2.5D | `results/experiments/free_xy_coopt_01/pilot_v2/dblp_tvcg/mode_b_free_25d/layout.json` |

## 実験設計の特徴

1. **4×4 ウィリアムズ・ラテン方格（Sharing 16 問 ＋ Tracing 8 問）**:
   - **Sharing（16 問）**: 4 条件 × 4 問（正例 2・負例 2）。各問で共著者共有判定と根拠位置クリック（`positionErrorPx <= 14.0 px`）を記録します。
   - **Tracing（8 問）**: 4 条件 × 2 問（接続数 `deg=2` 1 問・`deg=3` 1 問）。全 2.5D 条件で境界頂点〜柱距離 `<= 7.5 SVG px` の近接ディストラクタを統制し、距離ハックを排除しています。
   - 参加者表示上の UI ラベルは 2.5D 3 条件で統一（ブラインド化）されています。
2. **NASA-TLX 作業負荷記録・自動保存・JSON 書き出し**:
   - 本番 24 問の完了後に 6 尺度（0〜100）＋ 2D / 2.5D 負荷評価を記録します。
   - `localStorage` による自動保存・中断再開に対応し、完了後または途中でも JSON ログを書き出せます。
3. **独立検証・統計集計 (`analyze_study.py`)**:
   - SHA-256 整合検証、幾何学的独立再採点、条件別統計、対応のある t 検定・Wilcoxon 符号順位検定・Cohen's $d_z$・rank-biserial $r$、NASA-TLX 集計を CSV/JSON へ出力します。

## ファイル構成

| ファイル | 役割 |
| --- | --- |
| `generate_items.py` | 4 条件の匿名化データ `data/dblp_tvcg_conditions.json`、無情報漏れ `items.json`、`generation_manifest.json` を生成 |
| `study_protocol.js`, `package.json` | 定数・4 条件データローダ・4×4 ウィリアムズ・ラテン方格・NASA-TLX 計算 |
| `study_render.js` | 4 条件（2D / 3 種の 2.5D）Sharing & Tracing SVG レンダラー |
| `study.html`, `study.css`, `study.js` | 参加者向け Web UI（同意・練習・本番・NASA-TLX・自動保存・JSON 書き出し） |
| `analyze_study.py` | ログ検証・独立採点・条件別/参加者別/ペア検定/効果量/NASA-TLX 集計 |
| `check_browser.mjs` | Headless Chrome E2E 検証（4 条件描画・模擬回答・NASA-TLX・ログ出力） |

## 使い方

```powershell
# 1. 設問データ生成
.venv\Scripts\python.exe -B experiments/free_xy_coopt_01/study/generate_items.py

# 2. ローカル Web サーバー起動
python -m http.server 8080 --bind 127.0.0.1
# -> http://127.0.0.1:8080/experiments/free_xy_coopt_01/study/study.html

# 3. 単体テスト
.venv\Scripts\python.exe -B -m unittest tests.test_free_xy_study tests.test_visnotes_revision_study -v

# 4. Headless Chrome E2E 検証 & ログ解析
node --experimental-websocket experiments/free_xy_coopt_01/study/check_browser.mjs <out_dir> <shot_dir>
.venv\Scripts\python.exe -B experiments/free_xy_coopt_01/study/analyze_study.py <out_dir> --output <analysis_dir>
```
