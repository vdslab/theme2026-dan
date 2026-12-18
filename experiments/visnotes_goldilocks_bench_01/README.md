# visnotes_goldilocks_bench_01（Phase 3A 決定版 8 データセット多シードベンチマーク）

`research_plan_revision.md`（改訂第 4 版 §4.2, §5.1）および `.agents/skills/run-experiment/SKILL.md` に準拠する Phase 3A 決定版ベンチマーク用ランナー。

## 対象構成

1. **主比較（`--stage main`）**: 公開 8 データセット × 7 手法
   - Public6（5 seeds: `0, 1, 2, 3, 4`）: `dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `marseille_fixed`, `dblp_thms_2023`, `dblp_tpami_2020`
   - Scale-1k（3 seeds: `0, 1, 2`）: `vispubdata_2010_2021_lcc`, `dblp_tvcg_2013_2020`
   - 手法: `Greedy-FirstFit`（完全決定論のため `seed=0` のみ実計算）, `Legacy-4Dir`, `Proposed-FixedXY`, `Qu2022-Style-Reg`（`dupV==0` 決定論 XY メモ化＋全シード独立 Z 最適化・`elapsed_sec = xy_time_sec + z_time_sec` 正直計上）, `Blind-Goldilocks-2D`, `Proposed Anchored-2.5D (0.25)`, `Proposed Free-2.5D`
2. **単一除去アブレーション（`--stage ablation`）**: 代表 3 データ（`marseille_fixed`, `dblp_tvcg`, `dblp_tpami_2020`）× 7 構成（`seed=0`、`full` は `main` の `proposed_free` をミラー再利用）
3. **Anchored-to-Free パレートスイープ（`--stage pareto`）**: 代表 3 データ × 6 点 $\tau \in \{0.00, 0.10, 0.15, 0.25, 0.35, \infty\}$（`seed=0`、`0.00`/`0.25`/`inf` は `main` を再利用）

## 主なコマンド

```powershell
# 事前計画・SHA-256・総推定時間・4 バケットシャード計画確認（実行なし）
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --dry-run --allow-dirty

# 単一プロセス逐次本計測（git_dirty=false 必須・原子的チェックポイント自動再開）
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --resume --z-budget-final 8000 --t-outer 3

# 無競合 4 バケット並列シャード実行（各バケット内は単一スレッド BLAS・同一データセット全 7 手法逐次）
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --resume --no-aggregate --datasets dblp_tvcg_2013_2020
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --resume --no-aggregate --datasets dblp_tpami_2020
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --resume --no-aggregate --datasets vispubdata_2010_2021_lcc
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --resume --no-aggregate --datasets dblp_tpami dblp_tor_2020 marseille_fixed dblp_tvcg dblp_thms_2023

# 全バケット完了後、決定論的一括統合（CSV / manifest / audit_summary / report.md 生成）
./.venv/Scripts/python.exe -B experiments/visnotes_goldilocks_bench_01/run_experiment.py --aggregate-only
```

## 出力先（`results/experiments/visnotes_goldilocks_bench_01/`）

- `runs/<dataset>/<case>_seed<S>.json`: ラン単位原子的チェックポイント（`verified=true` で自動スキップ）
- `layouts/<dataset>/<case>_seed0.json`: 代表 `seed=0` ビューア対応レイアウト JSON（`initial_nodes`・`layer_heights`・`z_spacing` 完備）
- `cache/qu2022_xy/<dataset>.json`: `dupV==0` 決定論 XY 出力キャッシュ（`xy_time_sec` 記録付き）
- `manifest.json`, `audit_summary.json`, `bench_summary_per_run.csv`, `bench_summary_agg.csv`, `ablation_components.csv`, `pareto_tau.csv`, `report.md`
