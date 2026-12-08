# 実験・実装報告 `free_xy_coopt_01`（Phase 0-1）：テスト復旧・基準分離指標・Co-Opt v2 プロトタイプ検証

## 1. 目的と背景

本報告は、研究計画 `free_xy_coopt_plan_20261208`（[esa #9423](https://vdslab.esa.io/posts/9423)）に基づき実施した **Phase 0（測定基盤・テスト復旧）** および **Phase 1（$\Delta z$ 分離評価指標・位相下界・Sequential ベースライン・`coopt_v2` プロトタイプ）** の実装・統合・独立検証の結果をまとめたものである。

- **基準ブランチ / 統合ブランチ**: `exp/coopt-25d-v2-01`（基点: `main` / `bb8b4aa`）
- **対象コミット履歴**:
  - `b90e2f8`: Phase 0 基盤修復（`tests/test_xy_constraint_redesign.py`, `tests/test_viewer_visnotes_offline.py`, `experiments/visnotes_phase3_gate/run_audit.py` 修正および `bb8b4aa` 混入物除去）
  - `9abc53d`: `experiments/free_xy_coopt_01/{__init__,metrics_and_bounds,run_sequential_baseline}.py`, `tests/test_free_xy_metrics.py`, Sequential スモーク結果追加
  - `f563948`: `experiments/free_xy_coopt_01/coopt_v2.py`, `tests/test_free_xy_coopt_v2.py`, `pilot_v2` パイロット実測追加
  - `8dc6f46`: 研究計画ドキュメント `results/reports/free_xy_research_plan_20261208.md`（[esa #9423](https://vdslab.esa.io/posts/9423)）追加
- **変更制約の確認**: 原本データ、凍結済み `results/experiments/visnotes_phase3_gate/audit.json`、および過去の `results/` 配下への改変は行われていない。

---

## 2. Phase 0：テスト復旧と Phase 3 Gate 監査

`.venv` 環境（NumPy 2.4.6 / SciPy 1.17.1）における既存テスト失敗と `run_audit.py` の `NO_GO` 判定を解消するため、以下の修正を実施した。

1. `tests/test_xy_constraint_redesign.py` L255 付近: NumPy 2.x で削除された `ndarray.ptp()` を `np.ptp(arr_b[:, 0])` / `np.ptp(arr_b[:, 1])` へ修正。
2. `tests/test_viewer_visnotes_offline.py` L51 付近: `viewer_visnotes.js`（L323 `const ONE_HOP_PAD = 0.02;`、L1080 `const pad = ONE_HOP_PAD;`）と整合するようアサーションを更新（`viewer_visnotes.js` 本体は未変更）。
3. `experiments/visnotes_phase3_gate/run_audit.py` L528 付近: `pad_002_xy_span_unified` 判定が `ONE_HOP_PAD = 0.02` + `const pad = ONE_HOP_PAD` でも PASS するよう更新（凍結済み `audit.json` および `criterion_4_c2_safety` は未改変）。
4. `bb8b4aa` 統合時に誤って追跡混入した `error.log` および `__pycache__/*.pyc`（`solve_layers_dsatur_l1.cpython-311.pyc`, `solve_layers_dummy.cpython-311.pyc`, `solve_polygon_layout.cpython-311.pyc`）を `git rm` で除去。

### 統合後の全体検証結果

統合ブランチ `exp/coopt-25d-v2-01` における独立検証結果は以下の通りすべて通過した。

- `.venv\Scripts\python.exe -B -m unittest discover -s tests -v`:
  - **`Ran 183 tests in 114.440s` / `OK`**（スキップ 0・失敗 0・エラー 0）
- `.venv\Scripts\python.exe experiments/visnotes_phase3_gate/run_audit.py --require-full-phase4 --output "$env:TEMP\verify_audit.json"`:
  - **exit 0 / `overall_decision: "GO"`**（`criterion_1_c1_cpp` 〜 `criterion_5_c3_consistency` 全 5 項目 `PASS`）

---

## 3. Phase 1a：$\Delta z$ 分離指標・位相下界・Sequential ベースライン

### 実装モジュールと単体テスト

- `experiments/free_xy_coopt_01/metrics_and_bounds.py`:
  - **Z ステップ正規化を分離した 4 方位斜投影 FP/TP 評価**: 従来の `xy_span` 基準（`span`）に加え、外れ値やスパン伸縮に影響されない構造固有スケールとして **中央辺長基準（`median_edge`）** および **5–95% コア密度基準（`core_q5_95`）** の固定 $\Delta z$ による `4-Dir FP/TP` を併設実装（`compute_xy_scales`, `compute_4dir_fp_tp_for_z_step`, `compute_4dir_fp_tp_multi`）。
  - **3 種の重なり/下界診断の分離算出**: ①現 XY 上の重なりクリーク数 $\omega(C_{\ge 1})$ と DSatur 上界 $K_{\mathrm{DS}}$、②3 頂点以上共有ペアのみの XY 非依存凸多角形位相下界 $\omega(C_{\ge 3}^{\text{topo}})$、③2-adjacent バンドル下界（同 2 頂点を共有する $q$ 本以上の超辺から導かれる $\lceil q/2 \rceil$ 等、Oliver 2024/2025 禁止構造由来）を分離算出（`exact_or_bounded_clique`, `diagnose_overlaps_and_bounds`, `evaluate_layout_unified`）。
- `experiments/free_xy_coopt_01/run_sequential_baseline.py`:
  - `B2_published`（公開/入力 XY → `solve_layers_compact.py` `proj35_4dir_w10`）、`B2_scratch_paper`（`solve_polygon_layout.py` `paper` → C1）、`B2_scratch_scalable`（`solve_polygon_layout.py` `scalable` → C1）を統一フォーマットで計測・`STRtree` 検証し出力する CLI スクリプト（`sfdp` 自動検出＋未導入時 `circular` フォールバック＋`--strict-sfdp` 対応、`compact_search.dll` 自動検出対応）。
- `tests/test_free_xy_metrics.py`: **`Ran 7 tests in 4.927s` / `OK`**（剛体スケーリング/並進/90°回転不変性、外れ値追加/膨張に対する `median_edge` / `core_q5_95` 不変性、$\omega(C_{\ge 3}^{\text{topo}})$、2-adjacent バンドル下界 $\lceil q/2 \rceil$ 等を確認）。

### Sequential ベースライン スモーク実測結果

- **実行コマンド**: `run_sequential_baseline.py --datasets marseille_fixed dblp_tvcg --smoke --overwrite`
- **実行条件**: `seed=0`、`C:\Program Files (x86)\Graphviz\bin\sfdp.exe` + `compact_search.dll` 使用
- **成果物**: `results/experiments/free_xy_coopt_01/sequential/sequential_summary.{json,csv,md}`

| Dataset | Method | Init | Time(s) | K | B | P(z) | 0-Sh | $\omega(C_{\ge 1})/K_{\mathrm{DS}}$ | $\omega_{\mathrm{topo}}(\ge 3)$ | $\mathrm{Bnd}_{\mathrm{LB}}$ | 4Dir FP (Span / MedEdge / Core) | Reg | FI | Valid |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | --- | ---: | ---: | :---: |
| `marseille_fixed` | `B2_published` | `input_published` | 1.56 | 34 | 389 | 0 | 1881 | 9/9 | 3 | 4 | 635.5 / 556.2 / 685.5 | 3.251 | 0 | PASS |
| `marseille_fixed` | `B2_scratch_paper` | `hu-clique` | 3.55 | 6 | 105 | 3 | 55 | 5/5 | 3 | 4 | 47.0 / 52.2 / 50.0 | 1.150 | 25 | PASS |
| `marseille_fixed` | `B2_scratch_scalable` | `hu-bipartite` | 6.91 | 7 | 106 | 1 | 33 | 6/6 | 3 | 4 | 31.5 / 33.5 / 33.5 | 1.126 | 22 | PASS |
| `dblp_tvcg` | `B2_published` | `input_published` | 1.58 | 10 | 457 | 24 | 634 | 7/7 | 3 | 3 | 616.8 / 626.8 / 638.2 | 3.413 | 663 | PASS |
| `dblp_tvcg` | `B2_scratch_paper` | `hu-clique` | 11.20 | 14 | 787 | 123 | 1767 | 8/8 | 3 | 3 | 1691.0 / 1692.8 / 1694.5 | 1.040 | 2929 | PASS |
| `dblp_tvcg` | `B2_scratch_scalable` | `hu-bipartite` | 27.23 | 13 | 802 | 140 | 1790 | 8/8 | 3 | 3 | 1799.2 / 1797.0 / 1801.0 | 1.036 | 2903 | PASS |

`dblp_tvcg` では、従来の 2D ポリゴン最適化を先行する `B2_scratch_paper` / `B2_scratch_scalable` において `0-shared` 重なり（`1767` / `1790`）と `4Dir FP`（`1691.0` / `1799.2`）・`FI`（`2929` / `2903`）が `B2_published` よりも大幅に悪化しており、2D-then-Z 逐次設計の限界が定量的に裏付けられた。

---

## 4. Phase 1b：`coopt_v2` プロトタイプ設計とパイロット検証

### 設計要点と単体テスト

- `experiments/free_xy_coopt_01/coopt_v2.py`:
  - 現行 `coopt_25d_prototype.py` の 4 欠陥（終盤 `polish` の重み逆転、`target_radii` 剛体円テンプレート膨張、`max_pairs=3000` 打切りと事後 `FI` 抑制、Z ウォームスタート欠如および L2 `cycle 0` 除外）をすべて解消した統一モデル（Mode A: $\mu > 0$、Mode B: $\mu = 0$）。
  - スケール不変な形状項 $\mathcal{E}_{\mathrm{shape}}$（`PR + PA + convexity`）、0-shared＋同層対象・異層共有解放＋重心引力の多方向 log-sum-exp 凸包分離 $\mathcal{E}_{\mathrm{sep}}$、空間索引抽出による全対象侵入前マージン障壁 $\mathcal{E}_{\mathrm{FI+P}}$、4 方位アフィン射影 $\mathcal{E}_{\mathrm{proj,4dir}}$＋スパン抑制 $\mathcal{E}_{\mathrm{scale}}$ を統合。
  - 厳密な自己交差防止ラインサーチ、前回層配列からの Z ウォームスタート比較、および `cycle 0` を含む厳格な単調受理を実装。
- `tests/test_free_xy_coopt_v2.py`: **`Ran 6 tests in 1.977s` / `OK`**（スケール不変性＆有限差分勾配、LSE 分離勾配、`cycle 0` 含む悪化拒否・単調受理、合成 2.5D Mode A/B、`marseille_fixed` 30 辺スライス、`STRtree` 違反 `0/0`・所属保存を検証）。

### パイロット実行条件と予算

- **入力データ**: `marseille_fixed`（Mode B / Mode A `mu_mid`, `mu_low`）、`dblp_tvcg`（Mode B / Mode A `mu_mid`）
  - なお、`mode_a_mu_mid` / `mode_a_mu_low` の初期入力には `results/experiments/visnotes_xy_constraint_study_01/levels/.../L05_packed/input_packed.json` を使用し、メンタルマップ評価の参照には入力座標および `raw_input_path` を併用。
- **計算予算・設定**: `seed=0`, `outer_cycles=4`, `inner_steps=80`（`mode_a_mu_mid` は `75`）, `inter_z_budget=1.4s`（`3500 iters`）, `final_z_budget=8.0s`（`20000 iters`）, バックエンド `compact_search.dll`
- **成果物**: `results/experiments/free_xy_coopt_01/pilot_v2/<dataset>/<mode>/{layout,report}.json`

### パイロット実測結果と従来（`visnotes_xy_constraint_study_01`）との比較

全 5 ケースで `invalid_faces=0`, `degenerate_faces=0`, `same_layer_overlap_violations=0`（`STRtree` 検証 PASS）を達成し、実行時間は `8.01s 〜 24.89s` であった。参考比較として、`results/experiments/visnotes_xy_constraint_study_01/spectrum_summary.md` に記録されている従来法（`L3_free_25d`, `L2_coopt_mu_mid`, `L2_coopt_mu_low`）の数値を併記する（実行予算・正規化基準の細部が異なるため参考対比として示す）。

#### `marseille_fixed`

| 手法 / モード | Time(s) | K | B | P(z) | 4-Dir FP (Span) | 0-Sh / Total Ov | Mean Reg | FI (Cov) | k-NN(5) / Disp(norm) |
| --- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | --- |
| 従来 `L3_free_25d` (`spectrum_summary`) | — | 8 | 115 | 0 | 39.8 | 42 / — | 1.15 | 28 | 0.203 / 0.408 |
| **`coopt_v2` `mode_b_free_25d`** ($\mu=0$) | 8.01 | **8** | **111** | **0** | **24.25** | **25 / 182** | 1.410 | **7** | 0.245 / 0.407 (vs input) |
| 従来 `L2_coopt_mu_mid` (`spectrum_summary`) | — | 18 | 253 | 23 | 502.2 | 759 / — | 1.42 | 325 | 0.304 / 0.312 |
| **`coopt_v2` `mode_a_mu_mid`** ($\mu=2.5$) | 11.55 | 22 | 295 | **6** | **374.0** | 1082 / 1431 | 2.734 | **106** | 0.489 / 0.0435 (vs input) |
| 従来 `L2_coopt_mu_low` (`spectrum_summary`) | — | 13 | 200 | 6 | 261.5 | 278 / — | 1.29 | 112 | 0.234 / 0.341 |
| **`coopt_v2` `mode_a_mu_low`** ($\mu=0.25$) | 11.08 | 32 | 292 | **1** | **237.25** | 1082 / 1437 | 2.466 | **55** | 0.483 / 0.0499 (vs input) |

#### `dblp_tvcg`

| 手法 / モード | Time(s) | K | B | P(z) | 4-Dir FP (Span) | 0-Sh / Total Ov | Mean Reg | FI (Cov) | k-NN(5) / Disp(norm) |
| --- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | --- |
| 従来 `L3_free_25d` (`spectrum_summary`) | — | 12 | 514 | 28 | 766.2 | 725 / — | 1.49 | 1299 | 0.263 / 0.197 |
| **`coopt_v2` `mode_b_free_25d`** ($\mu=0$) | 21.59 | **9** | **480** | **19** | **670.75** | **586 / 1115** | 1.796 | **605** | 0.286 / 0.197 (vs input) |
| 従来 `L2_coopt_mu_mid` (`spectrum_summary`) | — | 10 | 436 | 27 | 718.0 | 787 / — | 1.45 | 1054 | 0.669 / 0.010 |
| **`coopt_v2` `mode_a_mu_mid`** ($\mu=2.5$) | 24.89 | **8** | **392** | **10** | **578.25** | **576 / 902** | 2.406 | **303** | 0.626 / 0.0128 (vs input) |

- **顕著な改善点**:
  - `marseille_fixed` の `mode_b_free_25d` では旧 `L3_free_25d` と比べ `K=8` を維持しつつ `4-Dir FP` が `39.8 → 24.25`（-39%）、`0-shared` が `42 → 25`（-40%）、`FI(Cov)` が `28 → 7`（-75%）へ大幅に削減された。
  - `dblp_tvcg` の `mode_b_free_25d` では `K` が `12 → 9`、さらに `mode_a_mu_mid` では `K` が `10 → 8` へ低下し、`P(z)`（`28→19`, `27→10`）・`4-Dir FP`（`766.2→670.75`, `718.0→578.25`）・`FI(Cov)`（`1299→605`, `1054→303`）がいずれも大きく改善した。
  - 一方、`marseille_fixed` の Mode A（`mu_mid`, `mu_low`）では `P(z)`・`FI`・`4-Dir FP`・`k-NN(5)` は改善したものの、`L05_packed` 入力に対するアンカー制約の強さ等から `0-shared`（`1082`）および `K`（`22`, `32`）の削減余地が残っており、Mode A 側の分離圧・アンカー配分の調整が今後の論点となる。

### 独立再評価と敵対的境界チェック（Phase 2 以降の堅牢化事項）

独立検証担当により、`pilot_v2` 全 5 ケースおよび `sequential` 全 6 ケースを `metrics_and_bounds.evaluate_layout_unified` / `solve_polygon_layout.assert_preserved` / `solve_layers_compact.extract_overlaps_strtree` で再計算し、`all_valid=True`, `assert_preserved=OK`, および各 `report.json` / `sequential_summary.json` との数値完全一致が確認された（例：`marseille_fixed/mode_b_free_25d` の `4-Dir FP (Span / MedEdge / Core)` = `24.25 / 36.25 / 25.75`、`omega_ge1=8`, `omega_topo=3`, `Bnd_LB=4`）。

同時に、敵対的境界チェックによって以下の堅牢化事項が検出された（通常規模ベンチマークでは実害なし）。

1. **ワールド座標固定の `AREA_TOLERANCE = 1e-9` による極小スケール重なり通過**（`coopt_v2.py` L85, L2281 / `metrics_and_bounds.py` L37, L548, L590）:
   - 一辺 `1e-5`（面積 `1e-10`）の完全重複や一辺 `1e-4`（重なり面積 `5e-10 < 1e-9`）の部分重複同層ペアが `verify_same_layer_zero_overlaps` / `evaluate_layout_unified` を通過する。スパン基準の相対面積閾値の併用を推奨する。
2. **隣接頂点座標一致の退化四角形（ピンチ）の通過**（`coopt_v2.py` L2246-2266, L2571, L2718-2721 / `metrics_and_bounds.py` L539-550）:
   - `[(0,0),(1,0),(1,1),(0,0)]` に対し Shapely の `Polygon.is_valid` が `True` を返し、`edge_ring_coords` も連続同座標を圧縮するため `all_valid=True` として通過する。元頂点列の重複座標・実効頂点数の明示検査が必要。
3. **空ノード入力 `nodes=[]` の挙動差**（`metrics_and_bounds.py` L860）:
   - `diagnose_overlaps_and_bounds` は `0` を返却するが、`evaluate_layout_unified` は `PolygonProblem` 初期化で `ValueError` を送出する。境界仕様の統一が望ましい。

### 終了理由と未検証項目

- **終了理由**: Phase 0 基盤修復と Phase 1 プロトタイプ・評価基盤がスモークおよびパイロット規模で動作し、全 183 単体テストおよび Phase 3 Gate 監査（`GO`）を通過したため、計画通りのマイルストーンとして区切りを付けた。
- **未検証項目**:
  - `dblp_tpami_2020`, `cleaned_masuta_separated`, 公開ベンチマーク残余（`dblp_tpami`, `dblp_tor_2020`, `dblp_thms_2023`）、臓器 3 種、合成スケーリングデータセットでのフル予算計測
  - マルチレベル初期化と C++17 ネイティブ実装（目標：`dblp_tpami_2020` $\le 10\text{s}$）

---

## 結論と今後の展望

Phase 0 の基盤修復により `.venv`（NumPy 2.4.6 / SciPy 1.17.1）上で全 183 テスト PASS および `run_audit.py` の `GO` 判定を回復し、Phase 1 として評価スケール分離指標（`span` / `median_edge` / `core_q5_95`）・位相下界診断・Sequential ベースライン・および 4 欠陥を是正した `coopt_v2` プロトタイプを確立した。`marseille_fixed` および `dblp_tvcg` におけるパイロット実測では、特に自由 XY 共最適化（Mode B）や `dblp_tvcg` の Mode A で `K`・`P(z)`・`4-Dir FP`・`FI(Cov)` の大幅改善（`STRtree` 違反 0・自己交差 0）が確認された。

今後は Phase 2 に進み、①敵対的境界チェックで判明した極小スケール・退化ピンチ四角形・空ノード入力のバリデーション強化、②`marseille_fixed` Mode A（`L05_packed` 出発時）の分離圧・アンカー強度チューニング、③マルチレベル初期化と `polygon_kernel.cpp` + `compact_search.cpp` + BVH/空間ハッシュを統合した **C++17 ネイティブ共最適化エンジン** の構築を進め、Phase 3 の公開ベンチマーク群（`dblp_tpami_2020` $\le 10\text{s}$ 目標を含む）での全面評価へと展開する。
