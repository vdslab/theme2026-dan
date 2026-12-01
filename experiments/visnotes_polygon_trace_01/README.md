# ポリゴンの輪郭と形状を検証する

実験 ID は `visnotes_polygon_trace_01`。全 `original.json`（627頂点・383辺）と公開 DBLP TVCG（1,008頂点・429辺）を使う。既存の表示用 JSON と過去の結果は保持する。 [研究計画の原文](https://vdslab.esa.io/posts/9193)・[図と採否条件](https://vdslab.esa.io/posts/9282)

## 実行前に固定する条件

- 描画の比較は既存の提案配置 seed 0 を固定し、画角・層・対象ペアを共通にした塗りと輪郭を比べる。配置の比較では入力順 first-fit を再構成し、同じ描画で比較する。計画図の2組ずつを解説に使い、読み取り課題の対象から外す。
- XY は元入力と局所的な整形候補を同じ重なり判定と彩色で比較する。既存4条件・座標と境界順の対照を参照する。形状の試行は決定的とし、1条件90秒を目安、全体12分。局所ビューとデータ準備は最大120秒/入力とし、ソルバーの再探索は行わない。
- 報告には同一カメラの実画面、形状と層の定量図、読み取り画面が正答を伏せて記録できるかの動作確認を載せる。自動入力の記録は人の成績から除き、正答率・所要時間の研究上の評価は研究者本人の試行後に別途実施する。

## 閲覧と再現

リポジトリ直下で `python -m http.server 8080 --bind 127.0.0.1` を実行する。ブラウザで[固定視点の比較](http://127.0.0.1:8080/viewer_polygon_trace.html)、[自由回転の比較](http://127.0.0.1:8080/viewer_visnotes.html?trace=original&compare=style&vertex=198)、[読み取り課題](http://127.0.0.1:8080/reading_polygon_trace.html)を開く。自由回転版のURLを `trace=dblp&compare=style&vertex=48` にすると公開入力で同じ比較を表示する。

再実行の出力先には未使用のパスを指定する。Python 3.11、NumPy、SciPy、Shapely、Matplotlib を使用した。Chromeの自動確認には Node.js とインストール済み Chrome が必要になる。Node 20では `--experimental-websocket` を付ける。自由回転版は Three.js の CDNへ接続する。

```powershell
$trial = Join-Path ([IO.Path]::GetTempPath()) ("polygon-trace-" + [guid]::NewGuid())
python -B experiments/visnotes_polygon_trace_01/run_experiment.py --output $trial
python -B experiments/visnotes_polygon_trace_01/make_reading_items.py --inputs $trial --output "$trial/reading-items.json"
python -B experiments/visnotes_polygon_trace_01/shape_experiment.py --output "$trial/shape"
node --experimental-websocket experiments/visnotes_polygon_trace_01/check_browser.mjs "$trial/browser" --webgl
```

ブラウザの検証はリポジトリに同梱した数値入力と課題を使う。 [整形の条件](shape-conditions.md)・[読み取り課題の条件](reading-protocol.md)
