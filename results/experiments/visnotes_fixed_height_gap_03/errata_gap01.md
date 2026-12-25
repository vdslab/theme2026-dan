# Errata for `visnotes_fixed_height_gap_01` (esa #9696)

- **Created by**: `wf-rob-runner` (`visnotes_fixed_height_gap_03`)
- **Date**: 2026-12-25
- **Source verified (read-only)**:
  - `results/experiments/visnotes_fixed_height_gap_01/report.md`
  - `results/experiments/visnotes_fixed_height_gap_01/exp_a_per_case.csv`
  - `results/experiments/visnotes_fixed_height_gap_01/exp_a_wf_grid.csv`
  - `results/experiments/visnotes_fixed_height_gap_01/exp_a_sweep.csv`
  - `results/experiments/visnotes_goldilocks_bench_01/bench_summary_per_run.csv`
  - `results/experiments/visnotes_goldilocks_bench_01/manifest.json`
- **Policy**: Original `gap_01` and `goldilocks_bench_01` artifacts are untouched (read-only). This errata records exact factual corrections verified directly from the raw CSVs and JSON manifests.

---

## 1. Baseline Mixing in `report.md` L283–286 (Win/Loss vs `greedy_firstfit`)

`report.md` L283–286 compares proposed methods under **`normalized_fh_wf_deff @ H_ref`** against **`greedy_firstfit` under `fixed_step_uniform @ native`** (without `H_ref` height-fixing or WF), inflating proposed win rates. Recomputing strictly under **same-condition** pairs from `exp_a_per_case.csv`:

| Regime @ Ref | Method | Same-Condition (`MVAR@35°` / `MVAR@18°` / `X_2.5D`) | Mixed vs `greedy` `fixed_step@native` (`MVAR@35°` / `X_2.5D`) — old L283–286 |
| --- | --- | :---: | :---: |
| `cross_layout_fixed_height_uniform @ H_ref` | `proposed_fixedxy` | **6/8** / 7/8 / **6/8** | 6/8 / 5/8 |
| `cross_layout_fixed_height_uniform @ H_ref` | `proposed_anchored_025` | **6/8** / 5/8 / **4/8** | 4/8 / 3/8 |
| `cross_layout_fixed_height_uniform @ H_ref` | `proposed_free` | **2/8** / 2/8 / **3/8** | 2/8 / 2/8 |
| `normalized_fh_wf_deff @ H_ref` | `proposed_fixedxy` | **5/8** / 4/8 / **4/8** | 6/8 / 6/8 |
| `normalized_fh_wf_deff @ H_ref` | `proposed_anchored_025` | **3/8** / 2/8 / **4/8** | 5/8 / 5/8 |
| `normalized_fh_wf_deff @ H_ref` | `proposed_free` | **2/8** / 2/8 / **2/8** | 2/8 / 3/8 |
| `normalized_fh_wf_deff @ H_floor` | `proposed_fixedxy` | **4/8** / 3/8 / **4/8** | 8/8 / 7/8 |
| `normalized_fh_wf_deff @ H_floor` | `proposed_anchored_025` | **2/8** / 2/8 / **4/8** | 6/8 / 5/8 |
| `normalized_fh_wf_deff @ H_floor` | `proposed_free` | **2/8** / 2/8 / **2/8** | 2/8 / 3/8 |
| `fixed_step_uniform @ native` | `proposed_fixedxy` | **6/8** / 7/8 / **5/8** | 6/8 / 5/8 |
| `fixed_step_uniform @ native` | `proposed_anchored_025` | **3/8** / 3/8 / **3/8** | 3/8 / 3/8 |
| `fixed_step_uniform @ native` | `proposed_free` | **2/8** / 1/8 / **2/8** | 2/8 / 2/8 |

- **Specific corrections**:
  - `proposed_fixedxy` (`WF_deff @ H_ref`) vs same-condition `greedy_firstfit` (`WF_deff @ H_ref`) loses on **3 datasets** (not 2): `dblp_thms_2023` (`-0.00505`), `marseille_fixed` (`-0.00265`), and `dblp_tpami` (`-0.00235`). On `MVAR@18°`, `fixedxy` is `4/8`; on `X_2.5D`, `4/8`.
  - `proposed_free` (`WF_deff @ H_ref`) vs same-condition `greedy_firstfit` (`WF_deff @ H_ref`) on `X_2.5D` is **`2/8` (6 losses)**, not `3/8` (`dblp_tvcg_2013_2020`: Uniform `-1291.0` flips to WF **`+1534.0`**).
  - `proposed_anchored_025` (`WF_deff @ H_ref`) vs same-condition `greedy_firstfit` (`WF_deff @ H_ref`) is **`3/8`**, not `5/8` (`X_2.5D` is `4/8`, not `5/8`).

---

## 2. `ink_ratio_35` Exact Proportionality to `B_phys` (Same-XY Exclusion)

Within any fixed `(dataset, method)` (same XY coordinates, varying height regime or `s`), `ink_ratio_35 = B_phys * cos(35°) / contour_ink_35` is strictly proportional to `B_phys`:

| Dataset / Method | `B_phys / ink_ratio_35` min | max | max-min spread |
| --- | ---: | ---: | ---: |
| `marseille_fixed / proposed_free` | `52.143416` | `52.143416` | `1.42e-14` |
| `dblp_tpami_2020 / proposed_free` | `181.857172` | `181.857172` | `5.68e-14` |
| `dblp_tvcg_2013_2020 / proposed_free` | `254.281837` | `254.281837` | `2.84e-14` |

- **Errata / Policy action**: Because `B_phys` is excluded from paper evaluation metrics (used only inside fixed-height optimization), `ink_ratio_35` is a strict linear proxy of `B_phys` on same-XY comparisons and MUST also be excluded from primary evaluation tables in `visnotes_fixed_height_gap_03`.

---

## 3. `marseille_fixed` (`H_ref`) WF Regularization Delta (`proposed_free` vs `proposed_anchored_025`)

From `exp_a_wf_grid.csv` (`normalized_fh_wf_deff @ H_ref`), changing `(beta_pil, beta_reg)` from `(0.25, 0.0)` to `(0.25, 1.0)` does NOT hurt both methods equally (and `marseille_fixed` behaves oppositely for `free` vs `anchored_025`):

- `proposed_free`: `(0.25, 0.0) = 0.83013` → `(0.25, 1.0) = 0.82980` (**`-0.00033`**, approx. **`-0.0003`**)
- `proposed_anchored_025`: `(0.25, 0.0) = 0.84997` → `(0.25, 1.0) = 0.85160` (**`+0.00163`**, approx. **`+0.0016`**)

---

## 4. `exp_a_sweep.csv` Non-Monotonicity Scope Error (`report.md` L343–344)

`report.md` L343 states that `MVAR@35°` and `MVAR@18°` are monotonically increasing across all 8 datasets (`proposed_free` only). Auditing **all 4 methods** across both `uniform` and `normalized_wf_1x` in `exp_a_sweep.csv` reveals **46 total local decreases** (`diff < -1e-12`):

| Metric | Total Drops | By Dataset | Worst Drop |
| --- | ---: | --- | --- |
| `mvar_35` | **20** | `dblp_tor_2020: 16`, `dblp_tpami: 4` | `-0.00650` (`dblp_tor_2020 / greedy_firstfit / uniform`, `s=1.25→1.50`) |
| `mvar_18` | **12** | `dblp_tpami: 6`, `dblp_tor_2020: 5`, `marseille_fixed: 1` | `-0.00637` (`dblp_tpami / proposed_anchored_025 / normalized_wf_1x`, `s=0.667→0.750`) |
| `cvr80_35` | **14** | `dblp_tor_2020: 9`, `dblp_tpami: 2`, `marseille_fixed: 2`, `dblp_tvcg_2013_2020: 1` | `-0.01437` (`dblp_tor_2020 / greedy_firstfit / uniform`, `s=1.25→1.50`) |

---

## 5. Actual `visnotes_goldilocks_bench_01` Seed Counts & Missing Saved Layouts

From `results/experiments/visnotes_goldilocks_bench_01/bench_summary_per_run.csv` and `manifest.json`:

- **Actual seed counts in `bench_summary_per_run.csv`**:
  - `proposed_fixedxy`, `proposed_anchored_025`, `proposed_free`: **`n=5`** (`seed 0..4`) on 6 datasets (`dblp_tpami`, `dblp_tor_2020`, `dblp_tvcg`, `marseille_fixed`, `dblp_thms_2023`, `dblp_tpami_2020`); **`n=3`** (`seed 0..2`) on the 2 large datasets (`dblp_tvcg_2013_2020`, `vispubdata_2010_2021_lcc`).
  - `greedy_firstfit`: **`n=1`** (`seed 0`) on all 8 datasets (deterministic).
- **Proposed-free `K` distributions (`bench_summary_per_run.csv`)**:
  - `dblp_thms_2023 (n=5)`: `K=[20, 25, 23, 25, 28]`, `MVAR=[0.595, 0.6648, 0.5947, 0.6616, 0.6694]` (`seed0` is min `K` and worst-side `MVAR`)
  - `dblp_tor_2020 (n=5)`: `K=[8, 8, 7, 8, 7]`, `MVAR=[0.7002, 0.6873, 0.6607, 0.6626, 0.6737]`
  - `dblp_tpami (n=5)`: `K=[4, 5, 5, 5, 5]`, `MVAR=[0.738, 0.7209, 0.7441, 0.7645, 0.7316]`
  - `dblp_tpami_2020 (n=5)`: `K=[30, 38, 33, 38, 39]`, `MVAR=[0.4166, 0.4185, 0.4144, 0.4184, 0.427]` (`seed0` is min `K` outlier; median `K=38`)
  - `dblp_tvcg (n=5)`: `K=[9, 9, 9, 9, 9]`
  - `dblp_tvcg_2013_2020 (n=3)`: `K=[41, 41, 41]`
  - `marseille_fixed (n=5)`: `K=[8, 10, 8, 9, 9]`, `MVAR=[0.6544, 0.6163, 0.6479, 0.5902, 0.632]`
  - `vispubdata_2010_2021_lcc (n=3)`: `K=[43, 43, 43]`
- **Saved-layout caveat discovered in `gap_03`**: `results/experiments/visnotes_goldilocks_bench_01/manifest.json` recorded `"save_all_layouts": false`, so `results/experiments/visnotes_goldilocks_bench_01/layouts/` contains **`seed0` only** (95 JSON files total); `runs/` contains summary metric dicts without `nodes`/`hyperedges`. Meanwhile `results/experiments/visnotes_rev6_final_01/stage1_cache/` is from a **different commit (`09002e25` vs `db66102b`)**, lacks `seed3`/`seed4`, and produces different `K` (`dblp_tpami_2020/free seed1`: `40` vs `38`; `dblp_thms_2023/free seed1`: `23` vs `25`), so it MUST NOT be mixed. `git diff db66102b` on `experiments/visnotes_goldilocks_co_layout.py` and `experiments/visnotes_goldilocks_bench_01/` is empty, enabling exact deterministic regeneration of `seed 1..4` layouts if approved.

---

## 6. WF KKT Residual Stopping Condition (`exp_a_wf_grid.csv`)

Two duplicate-condition rows (`dblp_thms_2023 / proposed_anchored_025 / {H_ref, H_greedy}`, `beta_pil=2.0, beta_reg=0.0, s=1.0`) yielded `kkt_u = kkt_dh = 1.078e-12 > 1e-12` due to the coarse bisection termination tolerance `1e-15 * max(1.0, abs(nu_mid))` in `experiments/visnotes_visibility.py` `solve_water_filling`. Fixed in `visnotes_fixed_height_gap_03` via `4.0 * math.ulp(max(abs(nu_lo), abs(nu_hi)))`.
