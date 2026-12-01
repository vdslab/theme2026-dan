# 実験 A　公開データの層割当を再監査する

[esa #9287](https://vdslab.esa.io/posts/9287) の実験 A。原計画 #9193 の課題2（木探索の対照）と課題3（合計とハブの交換関係）を再監査し、課題5の投影指標を視点別に集計する。 [既報 #9257](https://vdslab.esa.io/posts/9257)

- 保存済みの `public-main` 180件を TVCG、TPAMI、Marseille の3入力で再監査する。first-fit 3順、DSatur、無制約辺配置、近傍追加、7目的の比較を含む。`public-legacy` の14件は追加比較として扱う。入力、XY、順序、交差面積閾値 `1e-9`、正則化 `1e-5` を揃える。
- 同じ3入力で、連続QP・LP、木の二乗目的、直接探索の二乗目的・複合目的を新規に逐次実行する。複合目的は1近傍ずつ外した4条件も計測する。決定的条件は1回、確率条件は seed 0–4。各プロセスの壁時計上限は35秒。探索の内部上限は共通32.2秒で、残りを起動と保存に充てる。直接探索と木の探索には各20,000試行の上限を与え、実試行数を保存する。全体のソルバー・検証予算は4,200秒。
- 木と直接探索の時間比較では二乗目的を揃える。複合目的の結果も記録する。上限内の探索終了とプロセス打切りを区別し、外部上限を超えた保存済みケースを品質監査には使い、時間比較から除く。連続解の異なる高さ数は整数層数から区別する。
- 独立した STRtree 検証で頂点、XY、境界順、重なり集合、配置、評価値を照合する。柱総長・各上位5ハブ・最悪頂点のスパンを出す。方位45度、仰角35・75・90度の正射影で多重被覆画素数、投影面の交差組数、投影柱長を測る。上面の層移動は投影に影響しない。
- 投稿ゲートの first-fit は層数を優先し、同数なら柱総長を優先して3順から選ぶ。5 seed 全件の重なり違反0と first-fit 以下の層数、柱総長中央値の厳密な短縮で各入力を判定する。視覚レビューと人の成績は別途確認する。

## 再実行

`--archive` は #9257 の `inputs/`、`public-main/`、`public-legacy/` を含む保存ディレクトリ。アーカイブは読み取りのみ。`--native-library` には [C++ ビルド手順](../../README.md#cによるレイヤー直接探索) で生成したライブラリーを明示する。公開データのライセンスは保存された `inputs/*.manifest.json` に従う。旧ケースの配置一式は Git に複製しない。

保存ディレクトリは実行時の作業ツリーにあり、現在の作業ツリーと異なる場合は `--archive` に絶対パスを渡す。元の入力準備・計測コードは #9257 の実験ブランチにある。保存結果の監査では、そのとき実際に保存したケースを使う。 [旧実験のコード](https://github.com/vdslab/theme2026-dan/tree/f724b97/experiments/visnotes_public_validation_01)

同一機材でソルバーを一件ずつ起動し、BLAS と OpenMP のスレッドを1に制限する。LP の HiGHS にも `threads=1`、`parallel=False` を渡す。32.2秒の探索内上限から外部上限までの2.8秒は、プロセスの起動、最終検証、保存のための共通枠とする。外部実測と探索内部の打切り理由をそれぞれ記録する。

~~~powershell
$archive = 'results/experiments/visnotes_public_validation_01'
python -B experiments/visnotes_agenda_a_01/run_experiment.py audit --archive $archive --output results/experiments/visnotes_agenda_a_01/audit-retry
python -B experiments/visnotes_agenda_a_01/run_experiment.py measure --archive $archive --native-library native/build/compact_search.dll --output results/experiments/visnotes_agenda_a_01/measure-retry
python -B experiments/visnotes_agenda_a_01/run_experiment.py figure --audit results/experiments/visnotes_agenda_a_01/audit-retry --measurement results/experiments/visnotes_agenda_a_01/measure-retry --output results/experiments/visnotes_agenda_a_01/figure-retry
~~~

`measure --smoke` は最大入力の TVCG と seed 0 で新条件の動作を確認する。中断後は `--input` と `--condition`、`--seed` で残ケースを指定し、新しい出力先を用いる。`audit` は読取りと独立照合に900秒を使う。`audit` と `measure` はケース別の照合値とファイルハッシュ、全ケース一覧 `cases.csv`、方法別集計 `methods.csv`、投稿ゲート `gate.json` を生成する。公開用に作業機材の絶対パスを除いた来歴を `provenance-public.json` に保存する。`figure` は Fig. 3 と図の元数値を保存する。
