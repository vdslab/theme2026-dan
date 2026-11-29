# 共有判定と柱からの追跡

`visnotes_agenda_d_01` は [esa #9287](https://vdslab.esa.io/posts/9287) の実験 D。配置を固定した輪郭と背景減光を比較する。既存ビューアのデータと視点を引き継ぎ、各参加者に同じ面対を一度ずつ提示する。

## 手元で試す

リポジトリ直下で `python -m http.server 8080 --bind 127.0.0.1` を起動し、[読み取り課題](http://127.0.0.1:8080/experiments/visnotes_agenda_d_01/reading.html) を開く。手元確認用には参加者コード `pilot-01`、公開 TVCG、群0を使用し、共有判定、位置の確定、追跡、再開と JSON の保存を確認する。内部例の試用に限り、次のコマンドで設問を生成する。毎回新しい出力先を選ぶ。

```powershell
python -B experiments/visnotes_agenda_d_01/run_experiment.py results/experiments/visnotes_agenda_d_01/internal --dataset original
```

公開 TVCG の再生成では、`--dataset dblp` と新しい出力ディレクトリを指定する。設問生成は seed 17、ケースごとに入力と生成コードの SHA-256、Git のコミット、経過時間と終了理由を記録する。既存配置・旧設問・既に保存した試行は上書きしない。

## 提示と評価

- 同じ提案配置、方位45°、仰角35°、700×520の正射影を使用する。配色、着目範囲、枠線、文字、倍率は同一とし、背景線だけを中立色と低い不透明度に変える。
- 共有判定は既存の正例8組、負例8組。元のXYで小さい面の面積の10%以上が重なり、共有点数は1または0。旧設問に紐づく背景を重なり領域からの距離と面IDで整列し最大8面を採る。画面では対象をA・Bと表示し、柱、接点、所属IDを隠す。
- 追跡は別の8問。着目頂点に接続する候補が2面または3面のケースを各4問用意する。残る候補は柱と投影上で交差する非所属面から選ぶ。紫の柱1本と同じ線種・太さの候補A〜Dを示し、選択集合が実際の接続面の集合と一致すると正解とする。
- 割付群0〜3を順番に使う。群0と1で描画を入れ替え、群2と3では各課題内の提示順も反転する。真偽または接続面数ごとに混雑度が近い2問を対にし、各4問に真偽と描画の組合せを一つずつ含める。同じ問を両描画に、各2群で割り付けられる。
- 60秒の制限内で判定を確定すると判定時刻を保存し、位置回答に切り替える。位置で時間切れになっても確定した共有判定は保持する。両時間と表示寸法を別々に記録する。中断中の書き出しは提示済みの問を含める。
- 共有判定の正答率には不明・時間切れを含む全提示を、誤認率には全負例を分母とする。正答時の時間には該当件数を付ける。追跡は別集計とし、正答率には追跡の全提示を使う。参加者単位の比較には、両描画の記録が揃う完了セッションを使う。

Node 20 で、保存したログを配置・設問・割付・採点と照合する。`--mode pilot` では、手元確認を事例として集計する。

```powershell
node --experimental-default-type=module experiments/visnotes_agenda_d_01/analyze.mjs --mode pilot --output results/experiments/visnotes_agenda_d_01/pilot-analysis path/to/download.json
python -B experiments/visnotes_agenda_d_01/plot_results.py results/experiments/visnotes_agenda_d_01/pilot-analysis/analysis.json results/experiments/visnotes_agenda_d_01/pilot-analysis/Fig4.pdf
```

本試行用の `--mode study --plan <json>` は参加人数が判明し、本試行結果を見る前に凍結した計画を使う。JSON には `mode` を `study`、`analysis` を `paired-mean-participant-bootstrap-10000-seed-9287` として、`frozenAt`（ISO 8601）、`dataset`、対象設問の `itemsSha256`、`targetN`、参加者単位の正答率差の最小値 `minAccuracyGain`、誤認率差の許容上限 `maxFalsePositiveIncrease` を記載する。差の単位は0〜1。計画と設問のハッシュ、各セッションの開始時刻を解析時に照合する。

## 動作確認

```powershell
node --experimental-websocket --experimental-default-type=module experiments/visnotes_agenda_d_01/check_browser.mjs results/experiments/visnotes_agenda_d_01/browser-check-new
```

テストは4群の割付と背景数、Chrome で実際に現れる刺激、途中再開、時間切れ、書き出しを照合する。自動入力は検証用で、人の読み取り結果には含めない。 [実験記録](../../results/experiments/visnotes_agenda_d_01/report.md)
