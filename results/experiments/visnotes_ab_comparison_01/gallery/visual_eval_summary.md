# Visual Readability & Global Layout Aesthetics Summary (`visnotes_ab_comparison_01`)

- Generated (UTC): `2026-12-10T13:48:29.735166+00:00`
- Source directory: `C:\Users\shink\evico\layered-hyper-graph-visualization\results\experiments\visnotes_ab_comparison_01`

## 1. Global Overview Aesthetics & Hairball/Outlier Detection

| Dataset | Condition | K | Hull Occ. | BB Occ. | Outlier Exp. (`span/q5-95`) | Screen H/W | Sobel | FG WCAG CR | Flags |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `dblp_tvcg` | `A0_greedy` | 10 | 40.3% | 57.0% | 1.49x | 0.66 | 40.37 | 1.53:1 | OK |
| `dblp_tvcg` | `A1_fixed_l0` | 10 | 40.0% | 56.4% | 1.49x | 0.66 | 38.47 | 1.52:1 | OK |
| `dblp_tvcg` | `B1_l05_l1` | 9 | 46.1% | 69.0% | 1.44x | 0.76 | 36.87 | 1.52:1 | OK |
| `dblp_tvcg` | `B0_sfdp_4dir` | 8 | 45.8% | 71.4% | 1.47x | 0.72 | 40.24 | 1.57:1 | OK |
| `dblp_tvcg` | `B2_coopt_mode_b` | 8 | 38.8% | 56.9% | 1.48x | 0.57 | 36.96 | 1.50:1 | OK |
| `organ_urologic_from_csv` | `A0_greedy` | 11 | 40.7% | 61.4% | 1.46x | 0.79 | 15.70 | 1.32:1 | OK |
| `organ_urologic_from_csv` | `A1_fixed_l0` | 10 | 44.8% | 66.9% | 1.35x | 0.84 | 13.04 | 1.27:1 | OK |
| `organ_urologic_from_csv` | `B1_l05_l1` | 7 | 40.4% | 61.8% | 1.36x | 0.63 | 14.26 | 1.50:1 | OK |
| `organ_urologic_from_csv` | `B0_sfdp_4dir` | 6 | 37.8% | 62.0% | 1.22x | 0.58 | 15.99 | 1.31:1 | OK |
| `organ_urologic_from_csv` | `B2_coopt_mode_b` | 7 | 45.3% | 70.7% | 1.14x | 0.69 | 13.27 | 1.51:1 | OK |
| `organ_gynecologic_from_csv` | `A0_greedy` | 14 | 36.0% | 54.1% | 1.58x | 0.64 | 21.06 | 1.50:1 | OK |
| `organ_gynecologic_from_csv` | `A1_fixed_l0` | 13 | 37.0% | 56.1% | 1.16x | 0.66 | 17.12 | 1.64:1 | OK |
| `organ_gynecologic_from_csv` | `B1_l05_l1` | 10 | 46.6% | 69.1% | 1.52x | 0.82 | 19.01 | 1.50:1 | OK |
| `organ_gynecologic_from_csv` | `B0_sfdp_4dir` | 10 | 38.7% | 54.7% | 1.65x | 0.70 | 19.53 | 1.42:1 | OK |
| `organ_gynecologic_from_csv` | `B2_coopt_mode_b` | 10 | 42.2% | 60.5% | 1.26x | 0.66 | 14.95 | 1.57:1 | OK |
| `marseille_fixed` | `A0_greedy` | 36 | 26.2% | 48.6% | 1.10x | 0.80 | 24.45 | 1.36:1 | OK |
| `marseille_fixed` | `A1_fixed_l0` | 34 | 30.0% | 48.5% | 1.11x | 0.79 | 23.75 | 1.43:1 | OK |
| `marseille_fixed` | `B1_l05_l1` | 34 | 29.8% | 47.3% | 1.28x | 0.70 | 20.19 | 1.42:1 | OK |
| `marseille_fixed` | `B0_sfdp_4dir` | 6 | 45.5% | 73.7% | 1.15x | 0.67 | 21.22 | 1.27:1 | OK |
| `marseille_fixed` | `B2_coopt_mode_b` | 7 | 47.7% | 74.6% | 1.13x | 0.70 | 25.93 | 1.27:1 | OK |
| `dblp_tpami_2020` | `A0_greedy` | 58 | 30.7% | 46.0% | 1.66x | 0.80 | 34.37 | 2.91:1 | OK |
| `dblp_tpami_2020` | `A1_fixed_l0` | 46 | 36.1% | 57.8% | 1.66x | 0.86 | 34.87 | 2.60:1 | OK |
| `dblp_tpami_2020` | `B1_l05_l1` | 44 | 36.2% | 53.7% | 1.64x | 0.79 | 35.40 | 2.47:1 | OK |
| `dblp_tpami_2020` | `B0_sfdp_4dir` | 15 | 37.8% | 55.7% | 1.60x | 0.63 | 47.89 | 2.46:1 | OK |
| `dblp_tpami_2020` | `B2_coopt_mode_b` | 13 | 37.7% | 57.0% | 1.49x | 0.64 | 45.85 | 2.04:1 | OK |
| `masuta_from_csv` | `A0_greedy` | 43 | 25.8% | 47.5% | 5.35x | 0.71 | 39.72 | 3.44:1 | outlier_branch |
| `masuta_from_csv` | `A1_fixed_l0` | 38 | 32.9% | 48.1% | 5.35x | 0.72 | 39.64 | 3.44:1 | outlier_branch |
| `masuta_from_csv` | `B1_l05_l1` | 36 | 32.1% | 48.3% | 3.08x | 0.82 | 36.15 | 2.53:1 | outlier_branch |
| `masuta_from_csv` | `B0_sfdp_4dir` | 38 | 32.9% | 48.1% | 5.35x | 0.72 | 39.76 | 3.44:1 | outlier_branch |
| `masuta_from_csv` | `B2_coopt_mode_b` | 38 | 31.4% | 47.5% | 5.46x | 0.70 | 38.70 | 3.44:1 | outlier_branch |

## 2. 1-Hop Perceptual Visibility, Contrast & Pierce Diagnostics

| Dataset | Condition | Variant | Hub | Pierces | Strict Vis. | Chroma Vis. | Sobel | Focus CR | FG/BG CR | Hull Occ. |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tvcg` | `A0_greedy` | `pierce_zghost` | `V_38` | 3 | 0.934 | 0.985 | 37.84 | 4.12:1 | 3.57x | 33.5% |
| `dblp_tvcg` | `A0_greedy` | `accordion_opaque` | `V_38` | 3 | 0.956 | 0.991 | 66.93 | 4.41:1 | 3.83x | 22.9% |
| `dblp_tvcg` | `A1_fixed_l0` | `pierce_zghost` | `V_38` | 0 | 0.967 | 0.999 | 21.55 | 4.13:1 | 3.84x | 89.2% |
| `dblp_tvcg` | `A1_fixed_l0` | `accordion_opaque` | `V_38` | 0 | 0.985 | 0.999 | 28.95 | 4.29:1 | 3.99x | 76.6% |
| `dblp_tvcg` | `B1_l05_l1` | `pierce_zghost` | `V_38` | 2 | 0.952 | 0.997 | 32.60 | 4.12:1 | 3.57x | 61.3% |
| `dblp_tvcg` | `B1_l05_l1` | `accordion_opaque` | `V_38` | 2 | 0.973 | 0.998 | 48.91 | 4.43:1 | 3.84x | 45.9% |
| `dblp_tvcg` | `B0_sfdp_4dir` | `pierce_zghost` | `V_38` | 0 | 0.991 | 1.000 | 23.05 | 4.48:1 | 3.74x | 76.9% |
| `dblp_tvcg` | `B0_sfdp_4dir` | `accordion_opaque` | `V_38` | 0 | 0.994 | 1.000 | 29.30 | 4.93:1 | 4.26x | 66.7% |
| `dblp_tvcg` | `B2_coopt_mode_b` | `pierce_zghost` | `V_38` | 0 | 0.945 | 0.999 | 29.37 | 4.04:1 | 3.72x | 76.7% |
| `dblp_tvcg` | `B2_coopt_mode_b` | `accordion_opaque` | `V_38` | 0 | 0.988 | 1.000 | 38.90 | 4.75:1 | 4.22x | 62.1% |
| `organ_urologic_from_csv` | `A0_greedy` | `pierce_zghost` | `V_38` | 2 | 0.931 | 0.996 | 15.91 | 3.82:1 | 3.48x | 41.2% |
| `organ_urologic_from_csv` | `A0_greedy` | `accordion_opaque` | `V_38` | 2 | 0.939 | 0.998 | 21.44 | 4.47:1 | 4.07x | 48.5% |
| `organ_urologic_from_csv` | `A1_fixed_l0` | `pierce_zghost` | `V_38` | 0 | 0.995 | 1.000 | 10.39 | 4.10:1 | 3.82x | 44.3% |
| `organ_urologic_from_csv` | `A1_fixed_l0` | `accordion_opaque` | `V_38` | 0 | 0.996 | 1.000 | 11.74 | 4.57:1 | 4.25x | 52.0% |
| `organ_urologic_from_csv` | `B1_l05_l1` | `pierce_zghost` | `V_38` | 1 | 0.937 | 0.997 | 10.31 | 4.03:1 | 3.71x | 43.9% |
| `organ_urologic_from_csv` | `B1_l05_l1` | `accordion_opaque` | `V_38` | 1 | 0.947 | 0.999 | 12.39 | 4.75:1 | 4.37x | 46.1% |
| `organ_urologic_from_csv` | `B0_sfdp_4dir` | `pierce_zghost` | `V_38` | 1 | 0.965 | 0.998 | 10.57 | 3.78:1 | 3.44x | 48.1% |
| `organ_urologic_from_csv` | `B0_sfdp_4dir` | `accordion_opaque` | `V_38` | 1 | 0.959 | 0.999 | 15.45 | 4.43:1 | 4.03x | 41.9% |
| `organ_urologic_from_csv` | `B2_coopt_mode_b` | `pierce_zghost` | `V_38` | 1 | 0.959 | 0.999 | 7.95 | 4.15:1 | 3.64x | 52.3% |
| `organ_urologic_from_csv` | `B2_coopt_mode_b` | `accordion_opaque` | `V_38` | 1 | 0.990 | 1.000 | 9.28 | 4.93:1 | 4.48x | 52.0% |
| `organ_gynecologic_from_csv` | `A0_greedy` | `pierce_zghost` | `V_31` | 3 | 0.937 | 0.992 | 20.96 | 4.48:1 | 3.94x | 40.0% |
| `organ_gynecologic_from_csv` | `A0_greedy` | `accordion_opaque` | `V_31` | 3 | 0.935 | 0.992 | 31.24 | 5.05:1 | 4.41x | 33.1% |
| `organ_gynecologic_from_csv` | `A1_fixed_l0` | `pierce_zghost` | `V_31` | 0 | 0.959 | 1.000 | 10.96 | 4.49:1 | 4.10x | 61.4% |
| `organ_gynecologic_from_csv` | `A1_fixed_l0` | `accordion_opaque` | `V_31` | 0 | 0.898 | 0.999 | 14.23 | 4.93:1 | 4.50x | 51.3% |
| `organ_gynecologic_from_csv` | `B1_l05_l1` | `pierce_zghost` | `V_31` | 0 | 0.878 | 0.999 | 12.44 | 4.10:1 | 3.78x | 52.1% |
| `organ_gynecologic_from_csv` | `B1_l05_l1` | `accordion_opaque` | `V_31` | 0 | 0.972 | 0.999 | 19.06 | 4.96:1 | 4.60x | 40.1% |
| `organ_gynecologic_from_csv` | `B0_sfdp_4dir` | `pierce_zghost` | `V_31` | 0 | 0.801 | 0.998 | 13.13 | 4.12:1 | 3.76x | 48.6% |
| `organ_gynecologic_from_csv` | `B0_sfdp_4dir` | `accordion_opaque` | `V_31` | 0 | 0.963 | 0.999 | 18.70 | 5.45:1 | 4.85x | 38.6% |
| `organ_gynecologic_from_csv` | `B2_coopt_mode_b` | `pierce_zghost` | `V_31` | 0 | 0.990 | 1.000 | 10.07 | 4.46:1 | 4.07x | 62.3% |
| `organ_gynecologic_from_csv` | `B2_coopt_mode_b` | `accordion_opaque` | `V_31` | 0 | 0.994 | 1.000 | 13.00 | 4.93:1 | 4.50x | 53.4% |
| `marseille_fixed` | `A0_greedy` | `pierce_zghost` | `V_871` | 0 | 0.937 | 0.995 | 25.77 | 3.52:1 | 3.16x | 25.0% |
| `marseille_fixed` | `A0_greedy` | `accordion_opaque` | `V_871` | 0 | 0.979 | 0.995 | 48.83 | 4.43:1 | 3.94x | 16.2% |
| `marseille_fixed` | `A1_fixed_l0` | `pierce_zghost` | `V_871` | 0 | 0.973 | 0.999 | 10.07 | 3.66:1 | 3.41x | 63.3% |
| `marseille_fixed` | `A1_fixed_l0` | `accordion_opaque` | `V_871` | 0 | 0.987 | 0.999 | 13.89 | 4.43:1 | 4.12x | 61.8% |
| `marseille_fixed` | `B1_l05_l1` | `pierce_zghost` | `V_871` | 0 | 0.969 | 0.997 | 8.35 | 3.82:1 | 3.52x | 59.6% |
| `marseille_fixed` | `B1_l05_l1` | `accordion_opaque` | `V_871` | 0 | 0.986 | 0.997 | 12.10 | 4.16:1 | 3.85x | 47.5% |
| `marseille_fixed` | `B0_sfdp_4dir` | `pierce_zghost` | `V_871` | 0 | 0.971 | 0.998 | 21.53 | 5.60:1 | 4.63x | 51.5% |
| `marseille_fixed` | `B0_sfdp_4dir` | `accordion_opaque` | `V_871` | 0 | 0.983 | 0.998 | 26.00 | 5.76:1 | 4.89x | 45.7% |
| `marseille_fixed` | `B2_coopt_mode_b` | `pierce_zghost` | `V_871` | 0 | 0.941 | 0.999 | 17.76 | 4.12:1 | 3.60x | 42.4% |
| `marseille_fixed` | `B2_coopt_mode_b` | `accordion_opaque` | `V_871` | 0 | 0.969 | 0.999 | 27.34 | 4.93:1 | 4.38x | 31.9% |
| `dblp_tpami_2020` | `A0_greedy` | `pierce_zghost` | `V_1346` | 1 | 0.571 | 0.971 | 36.45 | 3.31:1 | 2.80x | 48.9% |
| `dblp_tpami_2020` | `A0_greedy` | `accordion_opaque` | `V_1346` | 1 | 0.748 | 0.988 | 58.52 | 3.70:1 | 3.25x | 34.1% |
| `dblp_tpami_2020` | `A1_fixed_l0` | `pierce_zghost` | `V_1346` | 0 | 0.831 | 0.997 | 26.61 | 3.52:1 | 3.16x | 88.8% |
| `dblp_tpami_2020` | `A1_fixed_l0` | `accordion_opaque` | `V_1346` | 0 | 0.801 | 0.998 | 31.98 | 3.84:1 | 3.48x | 83.3% |
| `dblp_tpami_2020` | `B1_l05_l1` | `pierce_zghost` | `V_1346` | 0 | 0.840 | 0.997 | 26.70 | 3.52:1 | 3.17x | 78.3% |
| `dblp_tpami_2020` | `B1_l05_l1` | `accordion_opaque` | `V_1346` | 0 | 0.828 | 0.998 | 29.65 | 3.79:1 | 3.44x | 76.8% |
| `dblp_tpami_2020` | `B0_sfdp_4dir` | `pierce_zghost` | `V_1346` | 0 | 0.968 | 0.999 | 27.03 | 4.27:1 | 3.70x | 70.0% |
| `dblp_tpami_2020` | `B0_sfdp_4dir` | `accordion_opaque` | `V_1346` | 0 | 0.964 | 0.999 | 32.31 | 4.93:1 | 4.34x | 66.6% |
| `dblp_tpami_2020` | `B2_coopt_mode_b` | `pierce_zghost` | `V_1346` | 0 | 0.947 | 0.999 | 40.53 | 4.42:1 | 4.00x | 88.2% |
| `dblp_tpami_2020` | `B2_coopt_mode_b` | `accordion_opaque` | `V_1346` | 0 | 0.970 | 0.999 | 50.89 | 4.96:1 | 4.52x | 74.8% |
| `masuta_from_csv` | `A0_greedy` | `pierce_zghost` | `V_179` | 7 | 0.772 | 0.971 | 45.70 | 4.20:1 | 3.47x | 23.0% |
| `masuta_from_csv` | `A0_greedy` | `accordion_opaque` | `V_179` | 7 | 0.877 | 0.986 | 68.49 | 3.97:1 | 3.43x | 14.3% |
| `masuta_from_csv` | `A1_fixed_l0` | `pierce_zghost` | `V_179` | 0 | 0.781 | 0.973 | 22.44 | 4.05:1 | 3.70x | 62.1% |
| `masuta_from_csv` | `A1_fixed_l0` | `accordion_opaque` | `V_179` | 0 | 0.886 | 0.979 | 28.77 | 4.25:1 | 3.88x | 46.3% |
| `masuta_from_csv` | `B1_l05_l1` | `pierce_zghost` | `V_179` | 6 | 0.730 | 0.968 | 26.91 | 3.68:1 | 3.09x | 42.5% |
| `masuta_from_csv` | `B1_l05_l1` | `accordion_opaque` | `V_179` | 6 | 0.860 | 0.980 | 40.27 | 3.88:1 | 3.33x | 29.1% |
| `masuta_from_csv` | `B0_sfdp_4dir` | `pierce_zghost` | `V_179` | 0 | 0.781 | 0.972 | 22.44 | 4.05:1 | 3.70x | 62.1% |
| `masuta_from_csv` | `B0_sfdp_4dir` | `accordion_opaque` | `V_179` | 0 | 0.886 | 0.979 | 28.78 | 4.25:1 | 3.88x | 46.3% |
| `masuta_from_csv` | `B2_coopt_mode_b` | `pierce_zghost` | `V_179` | 8 | 0.729 | 0.961 | 40.61 | 4.21:1 | 3.48x | 29.1% |
| `masuta_from_csv` | `B2_coopt_mode_b` | `accordion_opaque` | `V_179` | 8 | 0.861 | 0.981 | 59.52 | 4.41:1 | 3.82x | 17.9% |

## 3. Palette CVD CIEDE2000 & WCAG 2.1 Reference (12-Color Okabe-Ito)

- Crimson Pillar vs. `#f8fafc`: **6.01:1** (vs. white halo: **6.29:1**)
- `normal`: min $\Delta E_{00}$ = **1.17**, median $\Delta E_{00}$ = 44.26
- `deuteranopia`: min $\Delta E_{00}$ = **1.36**, median $\Delta E_{00}$ = 30.34
- `protanopia`: min $\Delta E_{00}$ = **1.20**, median $\Delta E_{00}$ = 37.59
- `tritanopia`: min $\Delta E_{00}$ = **0.57**, median $\Delta E_{00}$ = 34.56
- `grayscale`: min $\Delta E_{00}$ = **0.01**, median $\Delta E_{00}$ = 10.27

