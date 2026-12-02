# VisNotes Revision Quantitative Benchmark (`visnotes_revision_bench_01`)

改修後ソルバー (`solve_layers_compact.py` + `native/build/compact_search.dll`) を用いた全8データセット・逐次単一スレッド定量比較実験。

## 対象入力 (計8入力)

- 公開主データ: `dblp_tvcg`, `dblp_tpami`, `marseille_fixed` (`experiments/visnotes_revision_01/data/`)
- クリーン病理・臓器別: `cleaned_masuta`, `organ_hematolymphoid`, `organ_urologic`, `organ_gynecologic` (`experiments/visnotes_revision_01/data/`)
- 内部旧データ参考: `original` (`original.json`)

## 比較条件と共通制約

- 同一入力・XY 座標・境界頂点順序・`reg=1e-5`・単一スレッド (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`)・逐次実行・`native` バックエンド
- ベースライン（決定的各1回）: `greedy-input`, `greedy-size`, `greedy-degree`, `dsatur`
- 提案法 (`anneal`, seeds `0..4`, `max_iterations=20000`, `wall_budget=45s`, `alpha=0.25`, `--z-align`):
  - `proposed_gamma0` (`gamma=0.0`)
  - `proposed_gamma025` (`gamma=0.25`)
  - `proposed_gamma10` (`gamma=1.0`)
- 追加対照 (`--include-extras`):
  - `proposed_alpha1_gamma025` (`dblp_tvcg`, seeds `0..4`, `alpha=1.0, gamma=0.25`, `--z-align`)
  - `tree_sa` (`solve_layers_tree.py`, `dblp_tvcg`, seeds `0..2`, `max_iterations=20000`, `--time-budget 30.0`, `wall_budget=34s`)

## 実行コマンド

```powershell
# スモークテスト（1〜2入力・軽量確認）
C:/Users/shink/evico/layered-hyper-graph-visualization/.venv/Scripts/python.exe -B experiments/visnotes_revision_bench_01/run_experiment.py --smoke --include-extras --output <scratch_dir>

# 本計測（全8入力・コア条件＋追加対照、35°/75°/90° 投影計測含む）
C:/Users/shink/evico/layered-hyper-graph-visualization/.venv/Scripts/python.exe -B experiments/visnotes_revision_bench_01/run_experiment.py --include-extras
```

## 出力構成 (`results/experiments/visnotes_revision_bench_01/`)

- `manifest.json`: 実験条件・入力ハッシュ・ソースコードハッシュ・実行環境
- `summary.json`: 全ケース指標、集計 (`aggregated`: median / min / max)、35°/75°/90° 投影指標
- `summary.csv`: 全ケースのフラット集計表
- `cases/<input>/<condition>/<seed_or_det>/`: `layout.json`, `report.json`, `run.log`, `case.json`
