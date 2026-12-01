# C 輪郭と接点の描画、誌面の検証

esa #9287 の実験 C。公開 TVCG の対象面と全 original の密集例を先に固定した。各入力に共有あり・なしを用意し、仰角35°・75°・90°で塗り・輪郭・背景減光の3条件を同じ提案配置と倍率で比べる。比較に使う面、カメラ、パネル寸法、表示順は [cases.json](cases.json) に記録した。 [研究計画](../../docs/visnotes-research-agenda.md)

```powershell
python -B experiments/visnotes_agenda_c_01/run_experiment.py --output results/experiments/visnotes_agenda_c_01/run-reproduction
```

Node 20 と Chrome を使う。`CHROME_BIN` で実行ファイルを指定できる。固定図と Three.js の確認は各120秒、全体300秒。`--mode fixed` は固定図だけ、`--mode technical` は Three.js の15項目だけを再実行する。結果先は新規ディレクトリを使う。`manifest.json` に入力とコードのハッシュ、予算、所要時間、終了理由を残す。

Fig. 1 は同じ TVCG の面を平面・入力順 first-fit・提案の順に示し、2.5D のカメラを揃える。上が全体、下が同じ面対の拡大。背景減光は提案と同じ配置で追加する。説明図の柱と接点は前面に重ねている。WebGL の監査では実画面で奥行き前後の色と描画順を照合する。

`public-blinded-review.pdf` と回答シートを開き、VGTC の本文幅7.125インチ、パネル幅約2.30インチで確認する。1人ずつ独立に、両方の輪郭をたどれたか、中抜き接点と無関係な交差を区別できたか、最初に見失った位置、ラベルの衝突を記録する。2人分の回答を受け取ってから表示条件の対応表と照合する。内部用の同じ手順は `internal-blinded-review.pdf` を使う。掲載判断では、Fig. 1 の同じ二面を平面・first-fit・提案で追い、それぞれどこで追跡が続くかも個別に記録する。

図の独立計測は保存した投影座標から、輪郭と背景の交差、非所属面と柱の交差、ラベルの重なりを計算する。誌面上の輪郭の判別可能な長さは実寸画像の色差を使った近似であり、読み取り成績は独立レビューで確認する。
